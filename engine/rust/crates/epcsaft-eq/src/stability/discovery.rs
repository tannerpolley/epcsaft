//! Explicit bounded discovery. The candidate survives an incomplete search.
mod ensemble;
use super::{addition, trials::*};
use crate::{
    compile::{CompiledModel, CompiledSystem, compile_declared},
    declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology, resolve_feed},
    driver::{
        DriverLimits, EquilibriumResult, SolveOrigin, StartPoint, TopologyEvent, try_solve_compiled,
    },
    nlp::NlpBackend,
    problem::*,
};
use epcsaft_props::HelmholtzModel;

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub enum DiscoveryTermination {
    NoAdmittedSplit,
    AdmittedSplit,
    Constrained,
    #[default]
    Incomplete,
}
#[derive(Default)]
pub struct DiscoveryResult {
    pub candidate: Option<EquilibriumResult>,
    pub declarations: Vec<EquilibriumResult>,
    pub declaration_roles: Vec<&'static str>,
    pub failures: Vec<String>,
    pub unsearched: Vec<&'static str>,
    pub descent_after_split: bool,
    pub declaration_attempt_coordinates: Vec<Vec<f64>>,
    pub rounds: Vec<StabilityReport>,
    /// All attempted outer points (K, Pa), including rejected and failed points.
    pub outer_points: Vec<[f64; 2]>,
    /// Full check on the exact returned original-cell coordinates, if attempted.
    pub final_round: Option<usize>,
    /// (Failed declaration, surviving-parent search) indices in this record.
    pub vanished_rounds: Vec<(usize, usize)>,
    pub termination: DiscoveryTermination,
    pub message: String,
    pub declaration_invocations: usize,
    pub trial_invocations: usize,
}
impl DiscoveryResult {
    pub fn completed(&self) -> bool {
        self.termination != DiscoveryTermination::Incomplete
    }
    /// Reuse a completed topology with the solved compositions and packing
    /// fractions as guesses. An incomplete candidate stays diagnostic only.
    pub fn declaration(&self) -> Result<DeclaredProblem> {
        require(
            self.completed(),
            "incomplete discovery has no accepted declaration",
        )?;
        let best = self
            .candidate
            .as_ref()
            .ok_or_else(|| invalid("no discovery candidate"))?;
        let at = best
            .state
            .as_ref()
            .ok_or_else(|| invalid("missing discovery state"))?;
        let mut phases = best.compiled.phases().to_vec();
        for (p, f) in phases.iter_mut().zip(&at.phases) {
            p.composition_guess = p.support.iter().map(|&i| f.composition[i]).collect();
            p.packing_guess = Some(f.eta);
        }
        let first = phases.remove(0);
        DeclaredProblem::new(
            DeclaredTopology::new(first, phases)?,
            best.compiled.problem().unwrap().inputs().clone(),
        )?
        .with_solid_calorics(best.compiled.solid_calorics().to_vec())
    }
    fn fast_split(mut self, best: EquilibriumResult) -> Self {
        self.termination = DiscoveryTermination::AdmittedSplit;
        self.finish(
            Some(best),
            "locally admitted two-phase state; post-flash stability unsearched",
        )
    }
    fn finish(mut self, best: Option<EquilibriumResult>, message: &str) -> Self {
        self.candidate = best;
        self.message = message.into();
        self
    }
}
// A zero declaration budget has no driver attempt to copy. Keep the
// compiled declaration for diagnostics without manufacturing a solve.
fn unavailable(c: &CompiledSystem, message: &str) -> EquilibriumResult {
    EquilibriumResult {
        failure: Some(DeclaredError::InvalidInput(message.into())),
        ..EquilibriumResult::empty(c)
    }
}
struct Controller<'a> {
    backend: &'a mut dyn NlpBackend,
    work: &'a mut DriverLimits,
    cap: usize,
    calls: usize,
    record: DiscoveryResult,
}
impl Controller<'_> {
    fn solve(
        &mut self,
        c: &CompiledSystem,
        start: &StartPoint,
        role: &'static str,
    ) -> Result<Option<EquilibriumResult>> {
        if self.calls >= self.cap || self.work.exhausted() {
            return Ok(None);
        }
        self.calls += 1;
        self.record.declaration_invocations += 1;
        let mut seed = start.clone();
        seed.origin = SolveOrigin::Discovery;
        match try_solve_compiled(c, &seed, self.backend, self.work) {
            Err(e @ DeclaredError::DriverDefect(_)) => Err(e),
            Err(e) => {
                self.record.failures.push(format!("{role}: {e:?}"));
                Ok(None)
            }
            Ok(s) => {
                self.record
                    .declaration_attempt_coordinates
                    .push(seed.coordinates);
                self.record.declarations.push(s.clone());
                self.record.declaration_roles.push(role);
                Ok(Some(s))
            }
        }
    }
}
/// Discover the closed-system assemblage with no separate crystal records.
pub fn discover_phases(
    backend: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    input: &DeclaredInputs,
    options: &StabilityOptions,
    work: &mut DriverLimits,
) -> Result<DiscoveryResult> {
    discover_with_solid_calorics(
        backend,
        m,
        input,
        &vec![vec![]; input.solids.len()],
        options,
        work,
    )
}
/// Ordered records correspond to the solid declarations, including zero pins.
pub fn discover_with_solid_calorics(
    backend: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    input: &DeclaredInputs,
    records: &[Vec<epcsaft_props::ideal::Interval>],
    options: &StabilityOptions,
    work: &mut DriverLimits,
) -> Result<DiscoveryResult> {
    require(
        !input.solids.iter().any(|s| s.cage.is_some()),
        "cage hydrate discovery is unsupported",
    )?;
    let feed = resolve_feed(&input.species, &input.feed, &input.policy.tolerances)?;
    let s = (0..feed.len())
        .filter(|&i| {
            feed[i] > 0.
                || input
                    .reactions
                    .iter()
                    .any(|r| r.stoichiometry.get(i).is_some_and(|v| *v != 0.))
        })
        .collect();
    let mut liquid = phase(PhaseKind::Liquid, s, "L1");
    if !input.reactions.is_empty() {
        let base = reconstruct(
            &liquid,
            &m.parameters().fixed.charge_number,
            &vec![1.; feed.len()],
            false,
        )?;
        liquid.composition_guess = liquid.support.iter().map(|&i| base[i]).collect();
    }
    let problem = DeclaredProblem::new(DeclaredTopology::new(liquid, vec![])?, input.clone())?
        .with_solid_calorics(records.to_vec())?;
    let c = compile_declared(&CompiledModel::Helmholtz(m.clone()), &problem)?;
    discover_from(backend, &c, None, options, work)
}
/// Mole fraction of the feed in the vapor, including bubble and dew limits.
pub fn discover_quality(
    backend: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    input: &DeclaredInputs,
    beta: f64,
    options: &StabilityOptions,
    work: &mut DriverLimits,
) -> Result<DiscoveryResult> {
    require(
        matches!(
            input.specification.pair(),
            Some(FlashPair::Px | FlashPair::Tx)
        ) && (0. ..=1.).contains(&beta),
        "quality requires fixed T or P and vapor fraction in [0,1]",
    )?;
    let mut liquid = phase(PhaseKind::Liquid, (0..input.species.len()).collect(), "L1");
    let mut vapor = phase(
        PhaseKind::Vapor,
        input
            .species
            .iter()
            .enumerate()
            .filter_map(|(i, s)| (s.charge == 0).then_some(i))
            .collect(),
        "V1",
    );
    if beta == 1. {
        liquid.amount = AmountKind::Pinned(0.)
    } else {
        vapor.amount = AmountKind::Pinned(beta)
    }
    let problem = DeclaredProblem::new(DeclaredTopology::new(liquid, vec![vapor])?, input.clone())?;
    let c = compile_declared(&CompiledModel::Helmholtz(m.clone()), &problem)?;
    discover_from(backend, &c, None, options, work)
}

fn addition_order(a: &StabilityTrial, b: &StabilityTrial) -> std::cmp::Ordering {
    retained(a).cmp(&retained(b)).then_with(|| {
        a.quantities["donor_slope_over_rt"].total_cmp(&b.quantities["donor_slope_over_rt"])
    })
}

fn lower(s: &EquilibriumResult, parent: &EquilibriumResult, margin: f64) -> bool {
    s.success
        && s.residual_norm <= parent.compiled.inputs().policy.tolerances.row
        && s.objective < parent.objective - margin
}
/// Resume from an admitted declaration or solve its initial topology.
pub fn discover_from(
    backend: &mut dyn NlpBackend,
    c: &CompiledSystem,
    initial: Option<&EquilibriumResult>,
    o: &StabilityOptions,
    work: &mut DriverLimits,
) -> Result<DiscoveryResult> {
    if let Some(d) = &work.first_defect {
        return Err(DeclaredError::DriverDefect(d.clone()));
    }
    require(
        !c.inputs().solids.iter().any(|s| s.cage.is_some()),
        "cage hydrate discovery is unsupported",
    )?;
    require(
        !c.augmented() && initial.is_none_or(|r| !r.compiled.augmented()),
        "discovery excludes titrants and compartments",
    )?;
    if c.inputs().specification.pair() != Some(FlashPair::Tp) {
        return ensemble::discover(backend, c, initial, o, work);
    }
    fixed_round(backend, c, initial, o, work)
}

fn fixed_round(
    backend: &mut dyn NlpBackend,
    c: &CompiledSystem,
    initial: Option<&EquilibriumResult>,
    o: &StabilityOptions,
    work: &mut DriverLimits,
) -> Result<DiscoveryResult> {
    let a = c.inputs();
    require(
        !a.specification.temperature.is_free()
            && !a.specification.pressure.is_free()
            && a.specification.targets.is_empty()
            && c.phases().iter().all(|p| p.amount == AmountKind::Free)
            && c.condition().is_none()
            && a.loading.is_none()
            && a.prescribed_liquid_composition.is_none(),
        "discovery requires free fluid phases at fixed positive T/P",
    )?;
    let fast = matches!(
        o.mode,
        StabilitySearchMode::Fast | StabilitySearchMode::FastTested
    );
    require(
        (o.mode == StabilitySearchMode::Full
            || fast && a.reactions.is_empty() && a.solids.is_empty() && o.trials.is_none())
            && o.grid.is_none(),
        "invalid discovery trial schedule",
    )?;
    supports(c, o)?;
    let rank = c.layout().amount_rank();
    let mut ctrl = Controller {
        backend,
        work,
        cap: o.declaration_budget.unwrap_or(2 * rank),
        calls: 0,
        record: DiscoveryResult::default(),
    };
    if fast {
        ctrl.record.unsearched = vec![
            "alternative descending additions",
            "post-flash stability",
            "three-or-more-phase topologies",
        ];
    }
    let mut candidate = if let Some(s) = initial {
        Parent::new(c, s, &mut StabilityReport::default())?;
        Some(s.clone())
    } else {
        ctrl.solve(c, &StartPoint::default(), "initial")?
            .filter(|s| s.success)
    };
    let liquid = candidate
        .as_ref()
        .and_then(|s| s.state.as_ref())
        .map(|s| s.phases[0].volume.recip());
    let mut vapor = None;
    let neutral = c.phases()[0]
        .support
        .iter()
        .all(|&i| a.species[i].charge == 0);
    if initial.is_none()
        && c.phases().len() == 1
        && c.phases()[0].kind == PhaseKind::Liquid
        && neutral
        && a.solids.is_empty()
        && ctrl.calls < ctrl.cap
    {
        let mut v = c.phases()[0].clone();
        v.kind = PhaseKind::Vapor;
        v.name = "V1".into();
        v.packing_guess = None;
        let (vap, _) = addition::declaration(c, vec![v], vec![], &[])?;
        if let Some(s) = ctrl
            .solve(&vap, &StartPoint::default(), "initial")?
            .filter(|s| s.success)
        {
            vapor = s.state.as_ref().map(|s| s.phases[0].volume.recip());
            if candidate.as_ref().is_none_or(|l| s.objective < l.objective) {
                candidate = Some(s);
            }
        }
    }
    let Some(mut best) = candidate else {
        if fast {
            ctrl.record.unsearched.push("entire trial search (positive-neutral-base, near-pure Liquid/Vapor, ideal-gas Vapor starts)");
        }
        let message = if ctrl.cap == 0 {
            "declaration budget exhausted"
        } else {
            "discovery has no accepted initial candidate"
        };
        let failed = ctrl
            .record
            .declarations
            .first()
            .cloned()
            .unwrap_or_else(|| unavailable(c, message));
        return Ok(ctrl.record.finish(Some(failed), message));
    };
    let mut seeded = false;
    if initial.is_none()
        && neutral
        && rank > 1
        && c.phases().len() == 1
        && a.reactions.is_empty()
        && a.solids.is_empty()
        && o.trials.is_none()
        && o.trial_budget.is_none()
        && o.declaration_budget.is_none()
        && let Some(rho) = liquid
    {
        match addition::k_seed(&best.compiled, rho, vapor) {
            Ok((next, start)) => {
                let mut r = StabilityReport::default();
                Parent::new(&best.compiled, &best, &mut r)?;
                if let Some(s) = ctrl.solve(&next, &start, "k-seed")? {
                    if lower(&s, &best, addition::margin(&r)) {
                        best = s;
                        seeded = true;
                    } else {
                        ctrl.record
                            .failures
                            .push("k-seed did not establish an admitted lower Gibbs energy".into());
                    }
                }
            }
            Err(e) => ctrl.record.failures.push(format!("k-seed: {e:?}")),
        }
    }
    if seeded && o.mode == StabilitySearchMode::Fast {
        return Ok(ctrl.record.fast_split(best));
    }
    let mut check_only = seeded && o.mode == StabilitySearchMode::FastTested;
    let mut removed = vec![];
    for _ in usize::from(seeded)..2 * rank + 1 {
        let search = StabilityOptions {
            mode: if fast && !check_only {
                StabilitySearchMode::Fast
            } else {
                StabilitySearchMode::Full
            },
            trial_budget: o
                .trial_budget
                .map(|v| v.saturating_sub(ctrl.record.trial_invocations)),
            ..o.clone()
        };
        let mut r = run(
            ctrl.backend,
            &best.compiled,
            &best,
            &search,
            ctrl.work,
            Some(&removed),
            None,
        )?;
        ctrl.record.trial_invocations += r.trial_invocations;
        let mut ids = select_witnesses(&r.trials);
        let stopped_on_descent = fast && !check_only && !ids.is_empty();
        if let Some(trial) = r.trials.iter().find(|t| {
            t.evidence == "indeterminate"
                && !t.quantities.contains_key("donor_slope_over_rt")
                && t.quantities.get("tpd_over_rt").is_some_and(|v| *v < 0.)
        }) {
            r.completed = false;
            r.message = format!("unresolved donor transfer: {}", trial.message);
        }
        let indeterminate = r.trials.iter().any(|t| {
            let q = &t.quantities;
            t.evidence == "indeterminate"
                && q.get("tpd_over_rt")
                    .is_some_and(|v| v.is_finite() && *v < 0.)
                && q.get("donor_slope_over_rt")
                    .zip(q.get("descent_error_estimate_over_rt"))
                    .is_some_and(|(&slope, &error)| {
                        slope.is_finite() && error.is_finite() && error >= 0. && slope < -error
                    })
        });
        if !r.completed
            && (!stopped_on_descent || r.trials.iter().any(|t| t.evidence == "indeterminate"))
        {
            let message = r.message.clone();
            ctrl.record.rounds.push(r);
            return Ok(ctrl.record.finish(Some(best), &message));
        }
        if check_only {
            if !ids.is_empty() || indeterminate {
                let best_is_split = best.compiled.phases().len() > 1;
                ctrl.record.descent_after_split = true;
                ctrl.record.rounds.push(r);
                return Ok(ctrl.record.finish(
                    Some(best),
                    if best_is_split {
                        "descent at the fast admitted split"
                    } else {
                        "descent at the fast single-phase candidate"
                    },
                ));
            }
            ctrl.record
                .unsearched
                .retain(|&s| s != "post-flash stability");
        } else if ids.is_empty() && o.mode == StabilitySearchMode::FastTested {
            ctrl.record.rounds.push(r);
            check_only = true;
            continue;
        }
        if ids.is_empty() {
            // A completed Full search can admit the candidate even with
            // unresolved starts. Preserve those starts and the report's
            // undecided descent instead of claiming a no-witness result.
            if !indeterminate && (!fast || check_only || r.no_descent_in_trial_set) {
                ctrl.record.termination = if o.trials.is_some()
                    || a.solids.iter().any(|s| s.amount != AmountKind::Free)
                {
                    DiscoveryTermination::Constrained
                } else if best.compiled.phases().len() > 1 {
                    DiscoveryTermination::AdmittedSplit
                } else {
                    DiscoveryTermination::NoAdmittedSplit
                };
            }
            if !fast || check_only {
                ctrl.record.final_round = Some(ctrl.record.rounds.len());
            }
            let message = if indeterminate {
                "unresolved descending trial".into()
            } else {
                r.message.clone()
            };
            ctrl.record.rounds.push(r);
            return Ok(ctrl.record.finish(Some(best), &message));
        }
        ids.sort_by(|&i, &j| addition_order(&r.trials[i], &r.trials[j]));
        let margin = addition::margin(&r);
        let mut next = None;
        // Using the last declaration on the last witness is not a budget stop.
        let mut blocked_by_budget = false;
        let mut attempted = vec![];
        'witness: for i in ids {
            r.trials[i]
                .quantities
                .insert("addition_gibbs_estimate_over_rt_mol".into(), margin);
            let t = &r.trials[i];
            for reduced in [true, false] {
                if reduced && t.reduced_split_coordinates.is_empty() {
                    continue;
                }
                if ctrl.calls >= ctrl.cap || ctrl.work.exhausted() {
                    blocked_by_budget = true;
                    break 'witness;
                }
                let (new, start) = match addition::add(&best, &r, t, reduced) {
                    Ok(v) => v,
                    Err(e) => {
                        ctrl.record
                            .failures
                            .push(format!("addition refused: {e:?}"));
                        continue;
                    }
                };
                let key = (new.phases().to_vec(), start.coordinates.clone());
                if attempted.contains(&key) {
                    continue;
                }
                attempted.push(key);
                let role = if best.compiled.phases().len()
                    + best.active_solids.iter().filter(|&&p| p).count()
                    >= rank
                {
                    "replacement"
                } else {
                    "addition"
                };
                let Some(mut s) = ctrl.solve(&new, &start, role)? else {
                    continue;
                };
                while !fast
                    && !reduced
                    && !s.success
                    && matches!(
                        s.topology_event,
                        TopologyEvent::PhaseDisappearance(_) | TopologyEvent::Coalescence(_, _)
                    )
                {
                    if let Some(j) = reservoir_liquid(&s) {
                        if ctrl.calls >= ctrl.cap {
                            blocked_by_budget = true;
                            break 'witness;
                        }
                        ctrl.record.rounds.push(r);
                        return ctrl.finish_reservoir(best, &s, j, &mut removed, o, margin);
                    }
                    let (new, start) = match addition::remove(&s, &mut removed) {
                        Ok(v) => v,
                        Err(e) => {
                            ctrl.record.failures.push(format!("removal refused: {e:?}"));
                            break;
                        }
                    };
                    if ctrl.calls >= ctrl.cap {
                        blocked_by_budget = true;
                        break 'witness;
                    }
                    let Some(solved) = ctrl.solve(&new, &start, "removal")? else {
                        break;
                    };
                    s = solved;
                }
                if lower(&s, &best, margin) && (!reduced || addition::omission_admitted(&s, t)) {
                    let anchors = match addition::liquid_anchors(&s) {
                        Ok(anchors) => anchors,
                        Err(e) => {
                            ctrl.record
                                .failures
                                .push(format!("addition anchoring refused: {e:?}"));
                            continue;
                        }
                    };
                    r.trials[i].quantities.extend(anchors);
                    next = Some(s);
                    break 'witness;
                }
            }
        }
        ctrl.record.rounds.push(r);
        if let Some(s) = next {
            best = s;
            if o.mode == StabilitySearchMode::Fast {
                return Ok(ctrl.record.fast_split(best));
            }
            check_only = o.mode == StabilitySearchMode::FastTested;
        } else {
            let cause = if blocked_by_budget || ctrl.work.exhausted() {
                "resolved descent with declaration budget or work allowance exhausted"
            } else {
                "resolved descent without admitted lower-G declaration"
            };
            return Ok(ctrl.record.finish(Some(best), cause));
        }
    }
    Ok(ctrl
        .record
        .finish(Some(best), "trial-round budget exhausted"))
}

fn reservoir_liquid(s: &EquilibriumResult) -> Option<usize> {
    let TopologyEvent::PhaseDisappearance(j) = s.topology_event else {
        return None;
    };
    reservoir_applicable(&s.compiled, j).then_some(j)
}
pub(crate) fn reservoir_applicable(c: &CompiledSystem, j: usize) -> bool {
    let charged = |p: &PhaseSpec| p.support.iter().any(|&i| c.inputs().species[i].charge != 0);
    !c.inputs().reactions.is_empty()
        && c.phases().len() == 2
        && c.solids().is_empty()
        && c.phases()[j].kind == PhaseKind::Liquid
        && charged(&c.phases()[j])
        && c.phases()[1 - j].kind == PhaseKind::Vapor
        && !charged(&c.phases()[1 - j])
}
impl Controller<'_> {
    // A surviving vapor is provisional until both the vanished support
    // and the remaining trial families have excluded a descending split.
    fn finish_reservoir(
        mut self,
        best: EquilibriumResult,
        failed: &EquilibriumResult,
        phase: usize,
        removed: &mut Vec<Removed>,
        options: &StabilityOptions,
        margin: f64,
    ) -> Result<DiscoveryResult> {
        let declaration = self.record.declarations.len() - 1;
        let round = self.record.rounds.len();
        let outcome = self.reservoir(failed, phase, removed, options);
        if self.record.rounds.len() > round {
            self.record.vanished_rounds.push((declaration, round));
        }
        let vapor = match outcome {
            Ok(v) if v.compiled.phases().len() == 1 => v,
            Err(e @ DeclaredError::DriverDefect(_)) => return Err(e),
            other => {
                let reason = if let Some(r) = self.record.rounds.get(round) {
                    r.message.clone()
                } else if let Err(e) = other {
                    crate::driver::description(&e)
                } else {
                    "unresolved vapor reservoir liquid test".into()
                };
                return Ok(self.record.finish(Some(best), &reason));
            }
        };
        let vanished = &failed.compiled.phases()[phase];
        let mut families = supports(&best.compiled, options)?;
        families.retain(|p| p.kind != vanished.kind || p.support != vanished.support);
        if !families.is_empty() {
            let remaining = StabilityOptions {
                trials: Some(families),
                trial_budget: options
                    .trial_budget
                    .map(|n| n.saturating_sub(self.record.trial_invocations)),
                ..options.clone()
            };
            let checked = run(
                self.backend,
                &vapor.compiled,
                &vapor,
                &remaining,
                self.work,
                Some(removed),
                None,
            )?;
            self.record.trial_invocations += checked.trial_invocations;
            let clear = checked.no_descent_in_trial_set;
            let reason = checked.message.clone();
            self.record.rounds.push(checked);
            if !clear {
                return Ok(self.record.finish(Some(best), &reason));
            }
        }
        if !lower(&vapor, &best, margin) {
            return Ok(self.record.finish(
                Some(best),
                "vapor reservoir Gibbs decrease does not exceed the admission margin",
            ));
        }
        self.record.termination = DiscoveryTermination::NoAdmittedSplit;
        Ok(self
            .record
            .finish(Some(vapor), "no admitted split in the recorded trial set"))
    }

    fn reservoir(
        &mut self,
        failed: &EquilibriumResult,
        j: usize,
        removed: &mut Vec<Removed>,
        options: &StabilityOptions,
    ) -> Result<EquilibriumResult> {
        let c = &failed.compiled;
        let liquid = &c.phases()[j];
        let spec = c.phases()[1 - j].clone();
        let mut a = c.inputs().clone();
        require(
            a.reactions.iter().all(|r| {
                r.stoichiometry
                    .iter()
                    .enumerate()
                    .any(|(i, &v)| v != 0. && !spec.support.contains(&i))
            }),
            "retained vapor reaction unresolved",
        )?;
        require(
            c.n_feed()
                .iter()
                .enumerate()
                .all(|(i, &v)| v == 0. || spec.support.contains(&i)),
            "feed outside vapor reservoir",
        )?;
        a.reactions.clear();
        a.source_reference = None;
        a.standard_gibbs_j_per_mol = c.standard_gibbs().to_vec();
        let problem = DeclaredProblem::new(DeclaredTopology::new(spec, vec![])?, a)?;
        let vapor = compile_declared(c.model(), &problem)?;
        let parent = self
            .solve(&vapor, &StartPoint::default(), "vapor-reservoir")?
            .filter(|s| s.success && s.requested_tolerance_met)
            .ok_or_else(|| invalid("vapor reservoir declaration unresolved"))?;
        if removed.is_empty()
            && let Some(at) = &failed.state
        {
            removed.push((liquid.clone(), at.phases[j].composition.clone()));
        }
        if let Some((_, _, x)) = &failed.vanished_phase
            && x.len() == c.b().cols()
            && !removed.iter().any(|(_, v)| v == x)
        {
            removed.push((liquid.clone(), x.clone()));
        }
        let mut o = options.clone();
        o.trial_budget = o
            .trial_budget
            .map(|b| b.saturating_sub(self.record.trial_invocations));
        let mut test = reservoir_test(self.backend, c, &parent, liquid, removed, &o, self.work)?;
        self.record.trial_invocations += test.trial_invocations;
        let mut restart = None;
        for trial in test.trials.iter_mut().filter(|t| t.resolved_descent) {
            let mut seed = trial.split_coordinates.clone();
            if j == 0 {
                seed.rotate_right(liquid.support.len() + 2);
            }
            seed.resize(c.layout().unknown_count(), 0.);
            let start = StartPoint {
                positive_liquid_restart: true,
                ..StartPoint::coordinates(seed)
            };
            let Some(s) = self.solve(c, &start, "liquid-restart")? else {
                test.completed = false;
                break;
            };
            trial
                .quantities
                .insert("restart_residual".into(), s.residual_norm);
            trial
                .quantities
                .insert("restart_g_over_rt_mol".into(), s.objective);
            if s.success && s.requested_tolerance_met {
                let mut end = StabilityReport::default();
                let at = Parent::new(c, &s, &mut end)?;
                let delta = s.objective - parent.objective;
                let error = addition::margin(&end)
                    + at.feasibility
                    + test.present_phases[0]["amount_mol"]
                        * test.present_phases[0]["energy_error_over_rt"]
                    + test.present_phases[0]["feasibility_estimate_over_rt"];
                trial
                    .quantities
                    .insert("restart_delta_g_over_rt_mol".into(), delta);
                trial
                    .quantities
                    .insert("restart_error_over_rt_mol".into(), error);
                let f = &at.at.phases[j];
                // The published amount belongs to the solved endpoint.
                // Only the plane comparison uses repaired inventories.
                let amount = s
                    .state
                    .as_ref()
                    .ok_or_else(|| invalid("missing restart endpoint"))?
                    .phases[j]
                    .amount;
                trial
                    .quantities
                    .insert("restart_liquid_amount_mol".into(), amount);
                trial.quantities.insert(
                    "restart_liquid_tpd_over_rt".into(),
                    end.present_phases[j]["g_over_rt"] - dot(&f.composition, &test.plane_over_rt),
                );
                if delta < -error {
                    test.completed = false;
                    restart = Some(s);
                    break;
                }
            }
        }
        let clear = test.completed && test.no_descent_in_trial_set;
        self.record.rounds.push(test);
        if let Some(s) = restart {
            return Ok(s);
        }
        require(clear, "unresolved vapor reservoir liquid test")?;
        Ok(parent)
    }
}

/// Probe a coalesced fixed-TP declaration before source recovery. Both
/// single-phase starts and the complete search draw from the caller's limits.
pub fn recovery_stability(
    backend: &mut dyn NlpBackend,
    c: &CompiledSystem,
    work: &mut DriverLimits,
) -> Result<StabilityReport> {
    let mut attempts = Controller {
        backend,
        work,
        cap: 2,
        calls: 0,
        record: DiscoveryResult::default(),
    };
    let mut best: Option<EquilibriumResult> = None;
    let support: Vec<_> = c
        .n_feed()
        .iter()
        .enumerate()
        .filter_map(|(i, &n)| (n > 0.).then_some(i))
        .collect();
    for (kind, name) in [(PhaseKind::Liquid, "L1"), (PhaseKind::Vapor, "V1")] {
        let spec = phase(kind, support.clone(), name);
        let (parent, start) = addition::declaration(c, vec![spec], vec![], &[])?;
        if let Some(s) = attempts.solve(&parent, &start, "initial")?
            && s.success
            && best.as_ref().is_none_or(|old| s.objective < old.objective)
        {
            best = Some(s);
        }
    }
    let mut report = if let Some(best) = best {
        let mut test = stability_test(
            attempts.backend,
            &best.compiled,
            &best,
            &Default::default(),
            attempts.work,
        )?;
        test.message = format!(
            "tangent-plane search before recovery from single-phase {}, {} trials: {}",
            best.compiled.phases()[0].name,
            test.trials.len(),
            test.message
        );
        test
    } else {
        StabilityReport {
            message: "tangent-plane search before recovery: no single-phase candidate".into(),
            ..Default::default()
        }
    };
    report.record_parents(&attempts.record.declarations);
    Ok(report)
}

/// Resolve the parent without the vanished phase. Only an admitted
/// positive-amount restart can replace the failed declaration.
pub fn vanished_phase_stability(
    backend: &mut dyn NlpBackend,
    failed: &EquilibriumResult,
    phase_index: usize,
    work: &mut DriverLimits,
) -> Result<(StabilityReport, Option<EquilibriumResult>)> {
    vanished_phase_stability_from(backend, failed, phase_index, None, work)
}
pub(crate) fn vanished_phase_stability_from(
    backend: &mut dyn NlpBackend,
    failed: &EquilibriumResult,
    phase_index: usize,
    first_vanished: Option<&[f64]>,
    work: &mut DriverLimits,
) -> Result<(StabilityReport, Option<EquilibriumResult>)> {
    let c = &failed.compiled;
    require(
        c.phases().len() > 1 && phase_index < c.phases().len(),
        "invalid vanished phase",
    )?;
    let mut ctrl = Controller {
        backend,
        work,
        calls: 0,
        cap: usize::MAX,
        record: DiscoveryResult::default(),
    };
    if reservoir_applicable(c, phase_index) {
        let mut removed = first_vanished
            .into_iter()
            .map(|x| (c.phases()[phase_index].clone(), x.to_vec()))
            .collect();
        let outcome = ctrl.reservoir(failed, phase_index, &mut removed, &Default::default());
        if let Err(e @ DeclaredError::DriverDefect(_)) = outcome {
            return Err(e);
        }
        let mut report = ctrl.record.rounds.pop().unwrap_or_default();
        if let Err(err) = &outcome {
            let prefix = if report.trials.is_empty() {
                "surviving declaration unresolved"
            } else {
                "liquid trial search unresolved"
            };
            report.message = format!("{prefix}: {}", crate::driver::description(err));
        }
        report.record_parents(&ctrl.record.declarations);
        return Ok((
            report,
            outcome
                .ok()
                .filter(|s| s.compiled.phases().len() == c.phases().len()),
        ));
    }
    let mut phases = c.phases().to_vec();
    let vanished = phases.remove(phase_index);
    let kind = if vanished.kind == PhaseKind::Liquid {
        "liquid"
    } else {
        "vapor"
    };
    let (survivor, start) = addition::declaration(c, phases, vec![], &[])?;
    let mut report = if let Some(parent) = ctrl
        .solve(&survivor, &start, "survivor")?
        .filter(|s| s.success)
    {
        let options = StabilityOptions {
            trials: Some(vec![vanished]),
            ..Default::default()
        };
        let mut r = stability_test(ctrl.backend, &survivor, &parent, &options, ctrl.work)?;
        if r.no_descent_in_trial_set {
            r.message = format!(
                "no descent against {kind} trials in this finite search; not a stability certificate"
            );
        }
        r
    } else {
        StabilityReport {
            message: "surviving declaration unresolved".into(),
            ..Default::default()
        }
    };
    report.record_parents(&ctrl.record.declarations);
    Ok((report, None))
}

// Match addition::add. Without a known side, coincident starts can lead
// to different branch admission decisions at the solved composition.
fn declaration_kind(trial: &StabilityTrial) -> PhaseKind {
    match trial.quantities.get("density_side") {
        Some(&side) if side > 0. => PhaseKind::Liquid,
        Some(&side) if side < 0. => PhaseKind::Vapor,
        _ => trial.phase.kind,
    }
}

fn select_witnesses(trials: &[StabilityTrial]) -> Vec<usize> {
    let mut ids = Vec::<usize>::new();
    for (j, t) in trials.iter().enumerate() {
        if !t.resolved_descent {
            continue;
        }
        if let Some(index) = ids.iter().position(|&i| {
            coincident(&trials[i], t)
                && trials[i].phase.support == t.phase.support
                && declaration_kind(&trials[i]) == declaration_kind(t)
        }) {
            // Prefer an ordinary endpoint, then the matching density branch.
            if prefer_witness(t, &trials[ids[index]]) {
                ids[index] = j;
            }
        } else {
            ids.push(j);
        }
    }
    ids
}

fn prefer_witness(candidate: &StabilityTrial, existing: &StabilityTrial) -> bool {
    let on_branch = |trial: &StabilityTrial| {
        matches!(
            (trial.phase.kind, trial.quantities.get("density_side")),
            (PhaseKind::Liquid, Some(&1.)) | (PhaseKind::Vapor, Some(&-1.))
        )
    };
    (retained(candidate), !on_branch(candidate)) < (retained(existing), !on_branch(existing))
}

#[cfg(test)]
mod tests {
    use super::*;
    use PhaseKind::{Liquid, Vapor};

    fn witness(kind: PhaseKind, side: f64) -> StabilityTrial {
        let mut trial = blank(phase(kind, vec![0, 1], "trial"), "s".into());
        trial.resolved_descent = true;
        trial.composition = vec![0.4, 0.6];
        trial.quantities.insert("volume_m3_per_mol".into(), 1e-3);
        trial.quantities.insert("density_side".into(), side);
        trial
    }

    #[test]
    fn coincident_witnesses_follow_the_added_declaration() {
        for (first, second, expected) in [
            ((Liquid, 0.), (Vapor, 0.), vec![0, 1]),
            ((Vapor, 1.), (Liquid, 1.), vec![1]),
            ((Liquid, -1.), (Vapor, -1.), vec![1]),
            ((Liquid, 0.), (Liquid, 0.), vec![0]),
            ((Liquid, 0.), (Liquid, 1.), vec![1]),
        ] {
            let trials = [witness(first.0, first.1), witness(second.0, second.1)];
            assert_eq!(select_witnesses(&trials), expected, "{first:?} {second:?}");
        }
    }

    #[test]
    fn ordinary_witness_precedes_retained_within_and_across_groups() {
        let mut retained = witness(Liquid, 1.);
        retained.quantities.insert("retained_iterate".into(), 1.);
        assert_eq!(
            select_witnesses(&[retained.clone(), witness(Vapor, 1.)]),
            [1]
        );
        retained
            .quantities
            .insert("donor_slope_over_rt".into(), -2.);
        let mut vapor = witness(Vapor, 0.);
        vapor.quantities.insert("donor_slope_over_rt".into(), -1.);
        assert!(addition_order(&vapor, &retained).is_lt());
    }
}
