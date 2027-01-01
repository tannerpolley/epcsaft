//! Finite, explicitly requested stationary trial monitoring.
use crate::{
    boundary::{densities, refused},
    compile::CompiledSystem,
    continuation::arclength::{ArcLimit, Operation, Record, Run, point},
    driver::EquilibriumResult,
    problem::*,
    stability::{self, StabilityOptions, StabilityReport, StabilitySearchMode, StabilityTrial},
};
use epcsaft_core::numerical_policy as policy;

#[derive(Clone, Debug)]
pub struct MonitorOptions {
    pub cadence: usize,
    pub searches: usize,
    pub trials: usize,
    pub phases: Option<Vec<PhaseSpec>>,
}
#[derive(Clone, Debug)]
pub struct Minimum {
    pub lineage: usize,
    pub trial: StabilityTrial,
    pub distance: f64,
    pub error: f64,
}
/// The stationary phase removed at a solved junction.
pub(super) struct Removed {
    kind: PhaseKind,
    composition: Vec<f64>,
    density: f64,
}
impl Removed {
    pub(super) fn new(pin: &EquilibriumResult, i: usize) -> Self {
        Self {
            kind: pin.compiled.phases()[i].kind,
            composition: point(pin).phases[i].composition.clone(),
            density: densities(point(pin))[i],
        }
    }
    pub(super) fn matches(&self, m: &Minimum) -> bool {
        // Compare in the same dimensionless coordinates as a returned
        // trial. Cap the propagated uncertainty at phase coincidence.
        let error = m.error.min(policy::PHASE_COINCIDENCE_DISTANCE.value);
        let matched = |x: f64, y: f64| crate::phase_diagram::close(x, y) || (x - y).abs() <= error;
        let t = &m.trial;
        t.phase.kind == self.kind
            && matched(t.quantities["molar_density_mol_m3"] / self.density, 1.)
            && self
                .composition
                .iter()
                .zip(&t.composition)
                .all(|(&x, &y)| matched(x, y))
    }
    fn unresolved(&self, m: &Minimum) -> bool {
        let t = &m.trial;
        t.evidence == "indeterminate"
            && !t.resolved_descent
            && m.distance.abs() <= m.error
            && !t.split_checks.is_empty()
            && t.split_checks
                .iter()
                .all(|c| c.get("admitted") == Some(&1.))
            && self.matches(m)
    }
}

pub struct Scan {
    pub state: Record,
    pub lineage: Option<usize>,
    pub report: StabilityReport,
}
/// Matched stationary distances for the diagram-specific endpoint solve.
#[derive(Clone)]
pub(crate) struct AppearanceWitness {
    pub(crate) bracket: [Record; 2],
    pub(crate) lineage: usize,
    pub(crate) positive: Minimum,
    pub(crate) negative: Minimum,
}
#[cfg(test)]
type TrialControl = Box<dyn FnMut(Record, Option<&Minimum>, &mut StabilityReport)>;
#[derive(Default)]
pub struct MonitorEvidence {
    pub(super) removed: Option<Removed>,
    pub scans: Vec<Scan>,
    pub retired: Vec<(Record, usize)>,
    pub minima: Vec<(Record, Minimum)>,
    pub(crate) appearance: Option<AppearanceWitness>,
    #[cfg(test)]
    pub(super) control: Option<TrialControl>,
    next: usize,
    trials: usize,
}
fn side(t: &StabilityTrial) -> f64 {
    t.quantities.get("density_side").copied().unwrap_or(0.)
}
// Follow the known root; the lineage keeps its search label.
fn branch_seed(c: &CompiledSystem, old: &StabilityTrial) -> StabilityTrial {
    let mut seed = old.clone();
    if seed
        .phase
        .support
        .iter()
        .all(|&i| c.inputs().species[i].charge == 0)
    {
        seed.phase.kind = stability::declaration_kind(old);
    }
    seed
}
fn same(a: &StabilityTrial, b: &StabilityTrial) -> bool {
    a.phase.kind == b.phase.kind && a.phase.support == b.phase.support
}
fn displacement(a: &StabilityTrial, b: &StabilityTrial) -> (f64, f64) {
    let density = |t: &StabilityTrial| t.quantities["molar_density_mol_m3"];
    let dx = a
        .composition
        .iter()
        .zip(&b.composition)
        .map(|(x, y)| (x - y).abs())
        .fold(0., f64::max);
    (dx, (density(a) / density(b)).ln().abs())
}
fn separation(a: &StabilityTrial, b: &StabilityTrial) -> f64 {
    let (dx, drho) = displacement(a, b);
    dx.max(drho)
}
pub(super) fn same_minimum(a: &StabilityTrial, b: &StabilityTrial) -> bool {
    same(a, b) && separation(a, b) <= policy::PHASE_COINCIDENCE_DISTANCE.value
}
fn returned(t: &StabilityTrial) -> bool {
    t.disposition == TrialDisposition::ReturnedToParent
        && t.quantities.get("optimizer_success") == Some(&1.)
        && !t.resolved_descent
}

fn minimum(t: &StabilityTrial, tol: f64, lineage: usize) -> Option<Minimum> {
    let q = &t.quantities;
    let distance = *q.get("tpd_over_rt")?;
    let error =
        q.get("tpd_error_estimate_over_rt")? + q.get("plane_value_error_estimate_over_rt")?;
    (t.disposition == TrialDisposition::Distinct
        && t.evidence != "unresolved"
        && q.get("optimizer_success") == Some(&1.)
        && q.get("reconstructed_stationarity_residual")?.abs() <= tol
        && q.get("charge_residual")?.abs() <= tol
        && q.get("normalization_residual")?.abs() <= tol
        && !t.present_phase_comparisons.is_empty()
        && positive(*q.get("molar_density_mol_m3")?)
        && t.present_phase_comparisons.iter().all(|p| {
            p.volume_log_distance.max(p.composition_max_distance)
                > policy::PHASE_COINCIDENCE_DISTANCE.value
        })
        && distance.is_finite()
        && error.is_finite())
    .then(|| Minimum {
        lineage,
        trial: t.clone(),
        distance,
        error,
    })
}

impl MonitorEvidence {
    pub(super) fn fresh_lineage(&mut self) -> usize {
        let lineage = self.next;
        self.next += 1;
        lineage
    }
    /// A tracked trial that moved too far to keep its lineage can still be a
    /// resolved descent at its own section. Return it under a new lineage. It
    /// shows only that this section is descending, never a bracket.
    pub(super) fn relocated(&mut self, id: Record, old: &Minimum, tol: f64) -> Option<Minimum> {
        let scan = self
            .scans
            .iter()
            .rev()
            .find(|s| s.state == id && s.lineage == Some(old.lineage))?;
        let trial = scan.report.trials.first()?;
        let mut m = minimum(trial, tol, 0)?;
        // Reserve relocation for large density jumps after local matching fails.
        if !(trial.resolved_descent
            && m.distance < -m.error
            && trial.phase.support == old.trial.phase.support
            && side(&old.trial) * side(trial) >= 0.
            && displacement(&old.trial, trial).1 > std::f64::consts::LN_2)
        {
            return None;
        }
        m.lineage = self.fresh_lineage();
        self.minima.push((id, m.clone()));
        Some(m)
    }

    pub(super) fn departing(&mut self, pin: &EquilibriumResult, ordinal: usize) -> Result<Minimum> {
        let trial = stability::removed_seed(pin, ordinal)?;
        Ok(Minimum {
            lineage: self.fresh_lineage(),
            trial,
            distance: 0.,
            error: pin.residual_norm,
        })
    }
    pub(super) fn relabel(&mut self, from: Record, to: Record) {
        for scan in self.scans.iter_mut().filter(|s| s.state == from) {
            scan.state = to;
        }
        for (r, _) in self.minima.iter_mut().filter(|(r, _)| *r == from) {
            *r = to;
        }
        for (r, _) in self.retired.iter_mut().filter(|(r, _)| *r == from) {
            *r = to;
        }
        if let Some(a) = &mut self.appearance {
            for id in &mut a.bracket {
                if *id == from {
                    *id = to;
                }
            }
        }
    }
    fn scan(
        &mut self,
        run: &mut Run<'_>,
        o: &MonitorOptions,
        id: Record,
        r: &EquilibriumResult,
        old: Option<&Minimum>,
    ) -> Result<&StabilityReport> {
        run.check()?;
        if self.scans.len() >= o.searches || self.trials >= o.trials {
            run.out.arc.exhausted = Some(if self.trials >= o.trials {
                ArcLimit::Trials
            } else {
                ArcLimit::Searches
            });
            return Err(DeclaredError::Budget(None));
        }
        let before = run.w.budget_spent();
        // The parent replay evaluates defining rows for the current state.
        run.charge(false)?;
        let result = if let Some(m) = old {
            stability::minimize_stationary_trial(
                run.b,
                r,
                &branch_seed(&r.compiled, &m.trial),
                run.w,
            )
        } else {
            stability::stability_test(
                run.b,
                &r.compiled,
                r,
                &StabilityOptions {
                    mode: StabilitySearchMode::Full,
                    trials: o.phases.clone(),
                    trial_budget: Some(o.trials - self.trials),
                    ..Default::default()
                },
                run.w,
            )
        };
        let log = run.log(
            if old.is_some() {
                Operation::Trial
            } else {
                Operation::Search
            },
            r.coordinates()[r.compiled.layout().column(run.o.initial_axis).unwrap()],
            r.coordinates().to_vec(),
            before,
        );
        log.result = Some(id);
        log.searches = 1;
        log.failure = result.as_ref().err().cloned();
        let report = result?;
        log.trials = report.trial_invocations;
        log.factorizations = report
            .trials
            .iter()
            .filter_map(|t| t.quantities.get("tangent_plane_factorizations"))
            .map(|v| *v as usize)
            .sum();
        self.trials += log.trials;
        self.scans.push(Scan {
            state: id,
            lineage: old.map(|m| m.lineage),
            report,
        });
        #[cfg(test)]
        if let Some(control) = &mut self.control {
            control(id, old, &mut self.scans.last_mut().unwrap().report);
        }
        let report = &self.scans.last().unwrap().report;
        if run.w.exhausted() || (!report.completed && self.trials >= o.trials) {
            run.out.arc.exhausted = Some(if run.w.exhausted() {
                ArcLimit::Driver(run.w.work_limit())
            } else {
                ArcLimit::Trials
            });
            return Err(DeclaredError::Budget(None));
        }
        require(report.completed, "incomplete stationary search")?;
        Ok(report)
    }

    pub(super) fn update(
        &mut self,
        run: &mut Run<'_>,
        o: &MonitorOptions,
        id: Record,
        r: &EquilibriumResult,
        previous: &[Minimum],
        mut full: bool,
    ) -> Result<Vec<Minimum>> {
        let tol = r.compiled.inputs().policy.tolerances.row;
        let mut next = vec![];
        for old in previous {
            let report = self.scan(run, o, id, r, Some(old))?;
            let trial = &report.trials[0];
            if returned(trial) && old.distance > old.error {
                self.retired.push((id, old.lineage));
                full = true;
                continue;
            }
            let mut m =
                minimum(trial, tol, old.lineage).ok_or_else(|| refused("unresolved_trial"))?;
            require(
                trial.phase.support == old.trial.phase.support
                    && side(&old.trial) * side(trial) >= 0.,
                "ambiguous minimum identity: kind or support changed",
            )?;
            m.trial.phase.kind = old.trial.phase.kind;
            let trial = &m.trial;
            let (dx, drho) = displacement(&old.trial, trial);
            let distance = dx.max(drho);
            let window = policy::DENSITY_ANCHOR_LOG_WINDOW.value;
            if !distance.is_finite() || distance > window {
                return Err(DeclaredError::InvalidInput(format!(
                    "ambiguous minimum identity: displacement Δx={dx:e}, Δlnρ={drho:e} exceeds {window:e}"
                )));
            }
            require(
                !previous.iter().any(|p| {
                    p.lineage != old.lineage
                        && same(&p.trial, trial)
                        && separation(&p.trial, trial) <= distance
                }),
                "ambiguous minimum identity: equally close or closer previous lineage",
            )?;
            require(
                !next.iter().any(|p: &Minimum| same_minimum(&p.trial, trial)),
                "ambiguous minimum identity: duplicate assigned minimum",
            )?;
            next.push(m);
        }
        if full {
            self.scan(run, o, id, r, None)?;
            let report = &self.scans.last().unwrap().report;
            let launch = self.removed.as_ref().filter(|_| id == Record::Accepted(0));
            // A completed search may contain an unconverged finite-split
            // witness or an unresolved neutral minimization. Neither permits
            // admission. A resolved negative stationary distance still brackets
            // an onset independently of the finite-split classification.
            let mut trials = vec![];
            let undecided = report.undecided();
            for (i, t) in report.trials.iter().enumerate() {
                if returned(t) || (!t.resolved_descent && t.evidence == "no_liquid_root") {
                    continue;
                }
                let m = minimum(t, tol, 0).ok_or_else(|| refused("unresolved full trial"))?;
                require(
                    (!t.resolved_descent && !undecided.contains(&i))
                        || m.distance < -m.error
                        || launch.is_some_and(|p| p.unresolved(&m)),
                    "unresolved descent witness",
                )?;
                trials.push(m);
            }
            for mut m in trials {
                if let Some(tracked) = next.iter().find(|p| same_minimum(&p.trial, &m.trial)) {
                    require(
                        m.distance >= -m.error || tracked.distance < -tracked.error,
                        "unresolved minimum sign",
                    )?;
                } else {
                    m.lineage = self.fresh_lineage();
                    next.push(m);
                }
            }
        }
        self.minima.extend(next.iter().map(|m| (id, m.clone())));
        Ok(next)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        boundary::{boundary_start, correct},
        compile::compile_declared,
        continuation::ArclengthRequest,
        declared::{CompiledModel, DeclaredInputs, DeclaredProblem, DeclaredTopology},
        driver::DriverLimits,
        layout::Coordinate::Temperature,
        nlp::PounceBackend,
    };
    use AmountKind::{Free, Pinned};
    use PhaseKind::{Liquid, Vapor};
    use epcsaft_props::HelmholtzModel;

    #[allow(dead_code)]
    mod fixture {
        include!("../../tests/common/gibbs.rs");
    }

    fn pin() -> EquilibriumResult {
        let m = fixture::model(&[0, 0]);
        let mut inputs = fixture::inputs(&m, vec![0.5, 0.5]);
        inputs.specification.temperature = Intensive::Free(Some(120.));
        inputs.specification.pressure = Intensive::Fixed(1e5);
        let c = fixture::compile(&m, fixture::vle(2, Pinned(0.)), inputs);
        correct(
            &mut PounceBackend,
            &c,
            &boundary_start(&c).unwrap(),
            &mut DriverLimits::default(),
        )
        .unwrap()
    }

    #[test]
    fn departing_uses_declared_kind_without_a_side() {
        let r = pin();
        let m = MonitorEvidence::default().departing(&r, 1).unwrap();
        assert!(!m.trial.quantities.contains_key("density_side"));
        assert_eq!(branch_seed(&r.compiled, &m.trial).phase.kind, Vapor);
    }

    #[test]
    fn only_neutral_seeds_follow_density_side() {
        use epcsaft_core::parameters::PermittivityForm::*;
        let r = pin();
        let mut t = MonitorEvidence::default().departing(&r, 1).unwrap().trial;
        for label in [Liquid, Vapor] {
            t.phase.kind = label;
            t.quantities.remove("density_side");
            assert_eq!(branch_seed(&r.compiled, &t).phase.kind, label);
            for (s, expected) in [(-1., Vapor), (0., label), (1., Liquid)] {
                t.quantities.insert("density_side".into(), s);
                assert_eq!(branch_seed(&r.compiled, &t).phase.kind, expected);
            }
        }
        for form in [DipolarPerturbation, DensityTemperature, IonSuppression] {
            let mut model = if form == IonSuppression {
                fixture::model(&[0, 0, 1, -1])
            } else {
                fixture::model(&[0, 1, -1])
            };
            if form == DipolarPerturbation {
                let mut p = model.parameters().clone();
                let f = std::sync::Arc::make_mut(&mut p.fixed);
                f.permittivity_form = form.into();
                f.dipole_scaling_dipole_unit2 = vec![1., 0., 0.];
                f.polarizability_scaling_angstrom3 = vec![1.; 3];
                f.correlation_integral_parameter = vec![1.; 3];
                model = HelmholtzModel::new(p, vec![]).unwrap();
            }
            assert!(model.parameters().fixed.permittivity_form.is(form));
            let n = model.parameters().component_count();
            let c = fixture::compile(
                &model,
                fixture::one(n),
                fixture::inputs(&model, vec![1.; n]),
            );
            for (kind, s) in [(Liquid, -1.), (Vapor, 1.)] {
                t.phase = fixture::phase(kind, Free, &(0..n).collect::<Vec<_>>());
                t.quantities.insert("density_side".into(), s);
                assert_eq!(branch_seed(&c, &t).phase.kind, kind);
            }
        }
    }

    fn tracked(r: &EquilibriumResult, kind: PhaseKind, s: f64, lineage: usize) -> Minimum {
        let mut m = MonitorEvidence::default().departing(r, 1).unwrap();
        m.lineage = lineage;
        m.distance = -0.1;
        let t = &mut m.trial;
        t.phase.kind = kind;
        t.phase.amount = Free;
        t.disposition = TrialDisposition::Distinct;
        t.evidence = "evaluated".into();
        t.present_phase_comparisons.push(StabilityPhaseComparison {
            phase: 0,
            added_species: vec![],
            missing_species: vec![],
            volume_log_distance: 1.,
            composition_max_distance: 0.1,
        });
        for key in [
            "reconstructed_stationarity_residual",
            "charge_residual",
            "normalization_residual",
            "tpd_error_estimate_over_rt",
            "plane_value_error_estimate_over_rt",
        ] {
            t.quantities.insert(key.into(), 0.);
        }
        t.quantities.insert("density_side".into(), s);
        t.quantities.insert("optimizer_success".into(), 1.);
        t.quantities.insert("tpd_over_rt".into(), m.distance);
        m
    }

    #[test]
    fn relocated_requires_a_resolved_distant_descent_on_the_tracked_side() {
        let mut evidence = MonitorEvidence::default();
        let old = tracked(&pin(), Vapor, -1., evidence.fresh_lineage());
        let id = Record::Accepted(1);
        let mut trial = old.trial.clone();
        trial.resolved_descent = true;
        let density = "molar_density_mol_m3";
        let rho = trial.quantities[density];
        trial.quantities.insert(density.into(), rho * 2_f64.exp());
        let mut report = StabilityReport::default();
        report.trials.push(trial.clone());
        evidence.scans.push(Scan {
            state: id,
            lineage: Some(old.lineage),
            report,
        });
        let tol = 1e-10;
        assert!(
            evidence.relocated(Record::Accepted(2), &old, tol).is_none(),
            "section"
        );
        let mut other = old.clone();
        other.lineage = evidence.fresh_lineage();
        assert!(evidence.relocated(id, &other, tol).is_none(), "lineage");

        let mut refused = |reason: &str, t| {
            evidence.scans[0].report.trials[0] = t;
            assert!(evidence.relocated(id, &old, tol).is_none(), "{reason}");
        };
        let mut unresolved = trial.clone();
        unresolved.resolved_descent = false;
        refused("unresolved", unresolved);
        let mut different = trial.clone();
        different.phase.support.pop();
        refused("support", different);
        for (reason, key, value) in [
            ("positive", "tpd_over_rt", 0.1),
            ("within error", "tpd_error_estimate_over_rt", 0.1),
            ("opposite side", "density_side", 1.),
            ("nearby", density, 1.5 * rho),
            ("boundary", density, 2. * rho),
        ] {
            let mut changed = trial.clone();
            changed.quantities.insert(key.into(), value);
            refused(reason, changed);
        }
        assert!(evidence.minima.is_empty());
        evidence.scans[0].report.trials[0] = trial;
        let moved = evidence.relocated(id, &old, tol).unwrap();
        assert_ne!(moved.lineage, old.lineage);
        assert_eq!(evidence.scans[0].lineage, Some(old.lineage));
        assert_eq!(evidence.minima.len(), 1);
        assert_eq!(evidence.minima[0].0, id);
        assert_eq!(evidence.minima[0].1.lineage, moved.lineage);
    }

    // Keep the real scan's requested kind, controlling only the stationary result.
    fn update(
        r: &EquilibriumResult,
        previous: &[Minimum],
        change: impl Fn(usize, &mut StabilityTrial) + 'static,
    ) -> Result<Vec<Minimum>> {
        let mut evidence = MonitorEvidence {
            control: Some(Box::new(move |_, old, report| {
                let m = old.unwrap();
                let mut t = m.trial.clone();
                t.phase.kind = report.trials[0].phase.kind;
                change(m.lineage, &mut t);
                report.trials = vec![t];
                report.completed = true;
            })),
            ..Default::default()
        };
        let arc = ArclengthRequest {
            options: Default::default(),
            maximum_step: 0.01,
            resolution: 1e-6,
            max_refinements: 32,
            initial_axis: Temperature,
            sign: 1.,
            temperature: [100., 1000.],
            pressure: [1., 2e8],
            target: None,
            straddle: false,
        };
        let mut run = Run {
            b: &mut PounceBackend,
            w: &mut DriverLimits::default(),
            o: &arc,
            out: Default::default(),
        };
        let options = MonitorOptions {
            cadence: 1,
            searches: 10,
            trials: 10,
            phases: None,
        };
        let next = evidence.update(&mut run, &options, Record::Accepted(1), r, previous, false)?;
        for (scan, m) in evidence.scans.iter().zip(previous) {
            assert_eq!(
                scan.report.trials[0].phase.kind,
                branch_seed(&r.compiled, &m.trial).phase.kind
            );
        }
        Ok(next)
    }

    #[test]
    fn coincident_lineages_keep_both_labels() {
        let r = pin();
        for (from, to) in [(-1., -1.), (0., -1.), (0., 1.)] {
            let old = [tracked(&r, Liquid, from, 0), tracked(&r, Vapor, from, 1)];
            let next = update(&r, &old, move |_, t| {
                t.quantities.insert("density_side".into(), to);
            })
            .unwrap();
            assert_eq!(next.len(), 2);
            for (m, p) in next.iter().zip(old) {
                assert_eq!(
                    (m.lineage, m.trial.phase.kind, side(&m.trial)),
                    (p.lineage, p.trial.phase.kind, to)
                );
            }
        }
    }

    #[test]
    fn identity_requires_same_support_and_no_resolved_flip() {
        let r = pin();
        let check = |e| {
            assert!(
                matches!(e, DeclaredError::InvalidInput(s) if s == "ambiguous minimum identity: kind or support changed")
            )
        };
        check(
            update(&r, &[tracked(&r, Liquid, 1., 0)], |_, t| {
                t.phase.support.pop();
            })
            .unwrap_err(),
        );
        for from in [-1., 1.] {
            let old = [tracked(&r, Liquid, from, 0)];
            for to in [-from, f64::NAN] {
                check(
                    update(&r, &old, move |_, t| {
                        t.quantities.insert("density_side".into(), to);
                    })
                    .unwrap_err(),
                );
            }
            let next = update(&r, &old, |_, t| {
                t.quantities.insert("density_side".into(), 0.);
            })
            .unwrap();
            assert_eq!(side(&next[0].trial), 0.);
        }
    }

    #[test]
    fn motion_rival_duplicate_and_negative_retirement_guards() {
        let r = pin();
        let a = tracked(&r, Liquid, -1., 0);
        let mut b = tracked(&r, Liquid, -1., 1);
        let shift = |t: &mut StabilityTrial, dx: f64| {
            t.composition[0] -= dx;
            t.composition[1] += dx;
        };
        let first = std::slice::from_ref(&a);
        let err = update(&r, first, move |_, t| shift(t, 0.02)).unwrap_err();
        assert!(matches!(err, DeclaredError::InvalidInput(s) if s.contains("displacement")));
        let err = update(&r, first, |_, t| {
            t.disposition = TrialDisposition::ReturnedToParent
        })
        .unwrap_err();
        assert!(
            matches!(err, DeclaredError::RefusedOperation { detail, .. } if detail.contains("unresolved_trial"))
        );
        shift(&mut b.trial, 0.002);
        let err = update(&r, &[a.clone(), b.clone()], move |_, t| shift(t, 0.002)).unwrap_err();
        assert!(
            matches!(err, DeclaredError::InvalidInput(s) if s.contains("closer previous lineage"))
        );
        // Two different assignments on opposite sides of the midpoint, within coincidence.
        let delta = policy::PHASE_COINCIDENCE_DISTANCE.value / 4.;
        let err = update(&r, &[a, b], move |i, t| {
            shift(
                t,
                if i == 0 {
                    0.001 - delta
                } else {
                    -0.001 + delta
                },
            )
        })
        .unwrap_err();
        assert!(
            matches!(err, DeclaredError::InvalidInput(s) if s.contains("duplicate assigned minimum"))
        );
    }
}
