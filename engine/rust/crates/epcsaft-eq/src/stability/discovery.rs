//! Explicit bounded discovery. The candidate survives an incomplete search.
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
    pub rounds: Vec<StabilityReport>,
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
            best.compiled.inputs().clone(),
        )
    }
    fn finish(mut self, best: Option<EquilibriumResult>, message: &str) -> Self {
        self.candidate = best;
        self.message = message.into();
        self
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
                self.record.declarations.push(s.clone());
                self.record.declaration_roles.push(role);
                Ok(Some(s))
            }
        }
    }
}
/// Discover free fluid phases at fixed T/P, retaining the driver’s S6 solid face.
pub fn discover_phases(
    backend: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    input: &DeclaredInputs,
    options: &StabilityOptions,
    work: &mut DriverLimits,
) -> Result<DiscoveryResult> {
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
    let problem = DeclaredProblem::new(DeclaredTopology::new(liquid, vec![])?, input.clone())?;
    let c = compile_declared(&CompiledModel::Helmholtz(m.clone()), &problem)?;
    discover_from(backend, &c, None, options, work)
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
    let a = c.inputs();
    require(
        !a.specification.temperature.is_free()
            && !a.specification.pressure.is_free()
            && a.specification.targets.is_empty()
            && c.phases().iter().all(|p| p.amount == AmountKind::Free)
            && c.condition().is_none()
            && a.loading.is_none()
            && a.prescribed_liquid_composition.is_none(),
        "discovery requires free fluid phases at fixed T and P",
    )?;
    require(
        o.mode == StabilitySearchMode::Full && o.grid.is_none(),
        "discovery requires full search",
    )?;
    supports(c, o)?;
    let rank = c.rank();
    let mut ctrl = Controller {
        backend,
        work,
        cap: o.declaration_budget.unwrap_or(2 * rank),
        calls: 0,
        record: DiscoveryResult::default(),
    };
    let mut candidate = if let Some(s) = initial {
        Parent::new(c, s, &mut StabilityReport::default())?;
        Some(s.clone())
    } else {
        ctrl.solve(c, &StartPoint::default(), "initial-liquid")?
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
            .solve(&vap, &StartPoint::default(), "initial-vapor")?
            .filter(|s| s.success)
        {
            vapor = s.state.as_ref().map(|s| s.phases[0].volume.recip());
            if candidate.as_ref().is_none_or(|l| s.objective < l.objective) {
                candidate = Some(s);
            }
        }
    }
    let Some(mut best) = candidate else {
        return Ok(ctrl
            .record
            .finish(None, "no admitted initial declaration within budget"));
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
        let before = ctrl.calls;
        match addition::k_seed(&best.compiled, rho, vapor) {
            Ok((next, start)) => {
                let mut r = StabilityReport::default();
                Parent::new(&best.compiled, &best, &mut r)?;
                if let Some(s) = ctrl.solve(&next, &start, "k-seed")?
                    && lower(&s, &best, addition::margin(&r))
                {
                    best = s;
                    seeded = true;
                }
            }
            Err(e) => ctrl.record.failures.push(format!("k-seed: {e:?}")),
        }
        if !seeded {
            ctrl.calls = before;
        }
    }
    let mut removed = vec![];
    for _ in usize::from(seeded)..2 * rank + 1 {
        let search = StabilityOptions {
            trial_budget: o
                .trial_budget
                .map(|v| v.saturating_sub(ctrl.record.trial_invocations)),
            ..o.clone()
        };
        let mut search = search;
        if !a.reactions.is_empty() && best.compiled.inputs().reactions.is_empty() {
            let neutral: Vec<_> = supports(c, o)?
                .into_iter()
                .filter(|p| p.support.iter().all(|&i| a.species[i].charge == 0))
                .collect();
            if neutral.is_empty() {
                ctrl.record.termination = DiscoveryTermination::Constrained;
                return Ok(ctrl
                    .record
                    .finish(Some(best), "no remaining admitted neutral supports"));
            }
            search.trials = Some(neutral);
        }
        let mut r = run(
            ctrl.backend,
            &best.compiled,
            &best,
            &search,
            ctrl.work,
            &removed,
            None,
        )?;
        ctrl.record.trial_invocations += r.trial_invocations;
        let mut ids = Vec::<usize>::new();
        for (j, t) in r.trials.iter().enumerate() {
            if t.resolved_descent
                && !ids.iter().any(|&i| {
                    coincident(&r.trials[i], t) && r.trials[i].phase.support == t.phase.support
                })
            {
                ids.push(j);
            }
        }
        if !r.completed
            || r.trials.iter().any(|t| {
                t.evidence == "indeterminate" && !t.quantities.contains_key("donor_slope_over_rt")
            })
        {
            let message = if r.completed {
                "unresolved donor transfer".into()
            } else {
                r.message.clone()
            };
            ctrl.record.rounds.push(r);
            return Ok(ctrl.record.finish(Some(best), &message));
        }
        if ids.is_empty() {
            if r.no_descent_in_trial_set {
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
            let message = r.message.clone();
            ctrl.record.rounds.push(r);
            return Ok(ctrl.record.finish(Some(best), &message));
        }
        ids.sort_by(|&i, &j| {
            r.trials[i].quantities["donor_slope_over_rt"]
                .total_cmp(&r.trials[j].quantities["donor_slope_over_rt"])
        });
        let margin = addition::margin(&r);
        let mut next = None;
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
                let role = if best.compiled.phases().len() >= rank {
                    "replacement"
                } else {
                    "addition"
                };
                let Some(mut s) = ctrl.solve(&new, &start, role)? else {
                    continue;
                };
                while !reduced
                    && !s.success
                    && matches!(
                        s.topology_event,
                        TopologyEvent::PhaseDisappearance(_) | TopologyEvent::Coalescence(_, _)
                    )
                    && ctrl.calls < ctrl.cap
                {
                    if let Some(j) = reservoir_liquid(&s) {
                        match ctrl.reservoir(&s, j, &mut removed, o) {
                            Ok(v) => s = v,
                            Err(e @ DeclaredError::DriverDefect(_)) => return Err(e),
                            Err(e) => ctrl
                                .record
                                .failures
                                .push(format!("reservoir refused: {e:?}")),
                        }
                        break;
                    }
                    let (new, start) = match addition::remove(&s, &mut removed) {
                        Ok(v) => v,
                        Err(e) => {
                            ctrl.record.failures.push(format!("removal refused: {e:?}"));
                            break;
                        }
                    };
                    let Some(solved) = ctrl.solve(&new, &start, "removal")? else {
                        break;
                    };
                    s = solved;
                }
                if lower(&s, &best, margin) && (!reduced || addition::omission_admitted(&s, t)) {
                    next = Some(s);
                    break 'witness;
                }
            }
        }
        ctrl.record.rounds.push(r);
        if let Some(s) = next {
            best = s;
        } else {
            let cause = if ctrl.calls >= ctrl.cap || ctrl.work.exhausted() {
                "resolved descent with exhausted declaration or work budget"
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
    let c = &s.compiled;
    let charged = |p: &PhaseSpec| p.support.iter().any(|&i| c.inputs().species[i].charge != 0);
    (!c.inputs().reactions.is_empty()
        && c.phases().len() == 2
        && c.solids().is_empty()
        && c.phases()[j].kind == PhaseKind::Liquid
        && charged(&c.phases()[j])
        && c.phases()[1 - j].kind == PhaseKind::Vapor
        && !charged(&c.phases()[1 - j]))
    .then_some(j)
}
impl Controller<'_> {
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
        if let Some(at) = &failed.state {
            removed.push((liquid.clone(), at.phases[j].composition.clone()));
        }
        if let Some((_, _, x)) = &failed.vanished_phase
            && x.len() == c.b().cols()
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
            let Some(s) = self.solve(c, &StartPoint::coordinates(seed), "liquid-restart")? else {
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
                if delta < -error {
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
