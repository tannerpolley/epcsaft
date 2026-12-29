//! Finite, explicitly requested stationary trial monitoring.
use crate::{
    boundary::refused,
    continuation::arclength::{ArcLimit, Operation, Record, Run},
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
    pub scans: Vec<Scan>,
    pub retired: Vec<(Record, usize)>,
    pub minima: Vec<(Record, Minimum)>,
    pub(crate) appearance: Option<AppearanceWitness>,
    #[cfg(test)]
    pub(super) control: Option<TrialControl>,
    next: usize,
    trials: usize,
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
            stability::minimize_stationary_trial(run.b, r, &m.trial, run.w)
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
            let m = minimum(trial, tol, old.lineage).ok_or_else(|| refused("unresolved_trial"))?;
            require(
                same(&old.trial, trial),
                "ambiguous minimum identity: kind or support changed",
            )?;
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
            let report = self.scan(run, o, id, r, None)?;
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
                    (!t.resolved_descent && !undecided.contains(&i)) || m.distance < -m.error,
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
