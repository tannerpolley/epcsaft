//! Finite tangent-plane searches at the accepted parent T and P.
use super::{Schedule, TangentPlane, TpdPoint, grid, split};
use crate::{
    compile::{CompiledSystem, lu_controls},
    declared::{DeclaredProblem, DeclaredTopology},
    driver::{DriverLimits, EquilibriumResult, StartPoint, Work, try_solve_compiled},
    layout::Coordinate,
    math::{Matrix, PivotedQr},
    nlp::NlpBackend,
    problem::*,
    rows::{self, PhasePoint},
    sensitivity::{QualifiedState, equilibrium_numerical_estimates, project_numerical_estimate},
};
use epcsaft_core::{numerical_policy as policy, physical_constants::GAS_CONSTANT_J_PER_MOL_K as R};
use epcsaft_props::{
    DerivativeOrder, HelmholtzModel,
    density::{DensityBranch, DensityRequest, DensityRoot, DensitySide},
};
use std::collections::BTreeMap;

pub(super) type Values = BTreeMap<String, f64>;
pub(super) type Removed = (PhaseSpec, Vec<f64>);

#[derive(Default, Clone, Copy, Debug, PartialEq, Eq)]
pub enum StabilitySearchMode {
    #[default]
    Full,
    Fast,
    FastTested,
    Optimize,
    Refine,
    Supplied,
    Fitting,
}
#[derive(Clone, Debug, PartialEq)]
pub struct GridOptions {
    pub denominator: u64,
    pub ceiling: u64,
    pub refine: bool,
}
#[derive(Default, Clone, Debug, PartialEq)]
pub struct StabilityOptions {
    pub mode: StabilitySearchMode,
    pub trials: Option<Vec<PhaseSpec>>,
    pub declaration_budget: Option<usize>,
    pub trial_budget: Option<usize>,
    pub standard_uncertainty_over_rt: Vec<f64>,
    pub grid: Option<GridOptions>,
}
/// Only the full optimized schedule is representable on the observation seam.
#[derive(Default, Clone, Debug, PartialEq)]
pub struct ObservationTrials {
    pub trials: Option<Vec<PhaseSpec>>,
    pub trial_budget: Option<usize>,
    pub standard_uncertainty_over_rt: Vec<f64>,
}
pub fn same_stability_options(a: &ObservationTrials, b: &ObservationTrials) -> bool {
    a == b
}

#[derive(Clone)]
pub struct PreparedSuppliedTrials {
    pub(super) model: HelmholtzModel,
    pub(super) temperature: f64,
    pub(super) trials: Vec<PhaseSpec>,
    pub(super) points: Vec<Result<Vec<f64>>>,
}
impl PreparedSuppliedTrials {
    pub fn len(&self) -> usize {
        self.trials.len()
    }
    pub fn is_empty(&self) -> bool {
        self.trials.is_empty()
    }
}
#[derive(Default)]
pub(super) struct TrialSolves(BTreeMap<usize, EquilibriumResult>);
impl TrialSolves {
    pub(super) fn get(&self, index: usize) -> Option<&EquilibriumResult> {
        self.0.get(&index)
    }
    pub(super) fn insert(&mut self, index: usize, solve: EquilibriumResult) {
        self.0.insert(index, solve);
    }
    pub(super) fn take(&mut self, index: usize) -> Option<EquilibriumResult> {
        self.0.remove(&index)
    }
}
impl std::fmt::Debug for TrialSolves {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_set().entries(self.0.keys()).finish()
    }
}

#[derive(Default, Debug)]
pub struct StabilityReport {
    pub(super) optimizers: TrialSolves,
    pub completed: bool,
    pub no_descent_in_trial_set: bool,
    pub message: String,
    pub trials: Vec<StabilityTrial>,
    pub candidate_coordinates: Vec<f64>,
    /// Unrepaired original-cell point used to define the supporting plane.
    pub parent_coordinates: Vec<f64>,
    pub standard_over_rt: Vec<f64>,
    pub plane_over_rt: Vec<f64>,
    pub present_phases: Vec<Values>,
    pub trial_invocations: usize,
    pub parent_declarations: usize,
    pub parent_work: Work,
    /// Indices reference the shared raw schedule. An unvisited suffix is
    /// absent from trials when a budget ends a grid search early.
    pub grid_rows: Vec<grid::RowEvidence>,
    pub refinements: Vec<(usize, usize)>,
    pub projection_failure: Option<String>,
    pub plane_uncertainty_over_rt: Vec<f64>,
    /// Positive affinities of pinned-absent solids cannot authorize precipitation.
    pub prevented_precipitation: Vec<usize>,
    /// Same declaration order, classified face and uncertainties as the driver.
    pub solid_candidate: Option<crate::solids::SolidCandidate>,
    pub saturation_indices: Vec<f64>,
}
impl StabilityReport {
    /// Only shared-driver trials have a native equilibrium endpoint.
    pub fn optimizer(&self, trial: usize) -> Option<&EquilibriumResult> {
        self.optimizers.get(trial)
    }
    pub fn split_refinements(&mut self, index: usize) -> Self {
        let optimizers = self
            .optimizers
            .0
            .split_off(&index)
            .into_iter()
            .map(|(i, r)| (i - index, r))
            .collect();
        let trials = self.trials.split_off(index);
        self.trial_invocations = self.trial_invocations.saturating_sub(trials.len());
        Self {
            completed: self.completed,
            trial_invocations: trials.len(),
            trials,
            optimizers: TrialSolves(optimizers),
            ..Default::default()
        }
    }
    pub(super) fn record_parents(&mut self, parents: &[EquilibriumResult]) {
        self.parent_declarations = parents.len();
        for r in parents {
            self.parent_work.attempts += r.work_consumed.attempts;
            self.parent_work.iterations += r.work_consumed.iterations;
            self.parent_work.evaluations += r.work_consumed.evaluations;
            self.parent_work.hessian_calls += r.work_consumed.hessian_calls;
        }
    }
    pub fn descent(&self) -> StabilityDescent {
        if self.trials.iter().any(|t| t.resolved_descent) {
            StabilityDescent::ResolvedDescent
        } else if self.no_descent_in_trial_set {
            StabilityDescent::NoWitness
        } else {
            StabilityDescent::Undecided
        }
    }
    pub fn witnesses(&self) -> impl Iterator<Item = &StabilityTrial> {
        self.trials.iter().filter(|t| t.resolved_descent)
    }
    fn record_trial(&mut self, t: StabilityTrial, mode: StabilitySearchMode) {
        self.completed &= t.evidence != "budget_exhausted"
            && !(mode == StabilitySearchMode::Fast && t.resolved_descent);
        self.trials.push(t);
    }
    pub fn undecided(&self) -> Vec<usize> {
        self.trials
            .iter()
            .enumerate()
            .filter_map(|(j, t)| {
                (!t.resolved_descent
                    && t.disposition != TrialDisposition::ReturnedToParent
                    && t.evidence != "evaluated"
                    && t.evidence != "no_liquid_root"
                    && !(t.evidence == "no_resolved_descent"
                        && (t.seed == "grid"
                            || t.quantities.get("optimizer_success") == Some(&1.0))))
                .then_some(j)
            })
            .collect()
    }
    pub fn unresolved_reasons(&self) -> BTreeMap<String, usize> {
        let mut counts = BTreeMap::new();
        for i in self.undecided() {
            let t = &self.trials[i];
            let reason = [
                t.diagnostic_cause.trim(),
                t.message.trim(),
                t.evidence.trim(),
            ]
            .into_iter()
            .find(|s| !s.is_empty())
            .unwrap_or("unresolved");
            *counts.entry(reason.to_owned()).or_default() += 1;
        }
        counts
    }
    /// True only when the complete caller bank has evaluated evidence.
    pub fn supplied_available(&self, expected: usize) -> bool {
        self.completed
            && expected != 0
            && self.trials.len() == expected
            && self.trials.iter().all(|t| t.evidence == "evaluated")
    }
    pub fn supplied_minima(&self) -> Vec<&StabilityTrial> {
        let mut best = BTreeMap::<i32, &StabilityTrial>::new();
        for t in self.trials.iter().filter(|t| t.evidence == "evaluated") {
            let side = t
                .quantities
                .get("density_side")
                .copied()
                .unwrap_or_default() as i32;
            let b = best.entry(side).or_insert(t);
            if t.quantities["tpd_over_rt"] < b.quantities["tpd_over_rt"] {
                *b = t
            }
        }
        best.into_values().collect()
    }
}
#[derive(Default, Debug)]
pub struct StabilityMeasure {
    pub report: StabilityReport,
    pub options: ObservationTrials,
    pub raw_minimum: Option<f64>,
    pub value: Option<f64>,
    pub uncertainty: Option<f64>,
    pub minimizing_trial: Option<usize>,
    pub minima: Vec<usize>,
    pub cause: String,
    pub event: String,
    pub available: bool,
    pub coincident_supports: bool,
}
pub(super) fn invalid(e: impl std::fmt::Debug) -> DeclaredError {
    DeclaredError::InvalidInput(format!("{e:?}"))
}
pub(super) fn model(c: &CompiledSystem) -> Result<&HelmholtzModel> {
    c.model()
        .helmholtz()
        .filter(|m| !m.parameters().fixed.ideal_gas)
        .ok_or_else(|| invalid("stability requires a nonideal Helmholtz model"))
}
pub(super) fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}
pub(super) fn charge(x: &[f64], z: &[i32]) -> f64 {
    x.iter().zip(z).map(|(a, b)| a * f64::from(*b)).sum()
}
pub(super) fn norm(x: &[f64]) -> f64 {
    x.iter().map(|v| v.abs()).fold(0., f64::max)
}
pub(super) fn difference(x: &[f64], y: &[f64]) -> f64 {
    x.iter()
        .zip(y)
        .map(|(a, b)| (a - b).abs())
        .fold(0., f64::max)
}
pub(crate) fn declaration_kind(trial: &StabilityTrial) -> PhaseKind {
    match trial.quantities.get("density_side") {
        Some(&side) if side > 0. => PhaseKind::Liquid,
        Some(&side) if side < 0. => PhaseKind::Vapor,
        _ => trial.phase.kind,
    }
}

pub(super) fn coincident(a: &StabilityTrial, b: &StabilityTrial) -> bool {
    let tol = policy::PHASE_COINCIDENCE_DISTANCE.value;
    difference(&a.composition, &b.composition) <= tol
        && (a.quantities["volume_m3_per_mol"] / b.quantities["volume_m3_per_mol"])
            .ln()
            .abs()
            <= tol
}
pub(super) fn phase(kind: PhaseKind, support: Vec<usize>, name: &str) -> PhaseSpec {
    PhaseSpec {
        name: name.into(),
        kind,
        support,
        amount: AmountKind::Free,
        composition_guess: vec![],
        packing_guess: None,
    }
}
pub(super) fn supports(c: &CompiledSystem, o: &StabilityOptions) -> Result<Vec<PhaseSpec>> {
    let z = &model(c)?.parameters().fixed.charge_number;
    let all: Vec<_> = (0..z.len())
        .filter(|i| {
            !c.removed_species().contains(i)
                && (c.n_feed().get(*i).is_some_and(|v| *v > 0.)
                    || c.inputs()
                        .reactions
                        .iter()
                        .any(|r| r.stoichiometry[*i] != 0.))
        })
        .collect();
    let neutral: Vec<_> = all.iter().copied().filter(|&i| z[i] == 0).collect();
    let mut list = vec![phase(PhaseKind::Liquid, all.clone(), "trial-liquid")];
    if !neutral.is_empty() {
        list.push(phase(PhaseKind::Liquid, neutral.clone(), "trial-liquid"));
        list.push(phase(PhaseKind::Vapor, neutral, "trial-vapor"));
    }
    let mut out = Vec::<PhaseSpec>::new();
    for mut p in o.trials.clone().unwrap_or(list) {
        p.amount = AmountKind::Free;
        if p.support.is_empty() && o.mode != StabilitySearchMode::Supplied {
            p.support = all
                .iter()
                .copied()
                .filter(|&i| p.kind == PhaseKind::Liquid || z[i] == 0)
                .collect();
        }
        require(
            !p.support.is_empty()
                && p.support
                    .iter()
                    .enumerate()
                    .all(|(j, i)| *i < z.len() && !p.support[..j].contains(i)),
            "invalid trial support",
        )?;
        require(
            o.mode == StabilitySearchMode::Supplied || p.support.iter().all(|i| all.contains(i)),
            "trial outside feasible inventory",
        )?;
        let pos = p.support.iter().any(|&i| z[i] > 0);
        require(
            pos == p.support.iter().any(|&i| z[i] < 0)
                && (!pos || p.kind == PhaseKind::Liquid || c.model().admits_charged_vapor()),
            "inadmissible charged trial",
        )?;
        if o.mode == StabilitySearchMode::Supplied
            || !out
                .iter()
                .any(|q| q.kind == p.kind && q.support == p.support)
        {
            out.push(p)
        }
    }
    require(!out.is_empty(), "empty trial family")?;
    Ok(out)
}
pub(super) fn reconstruct(
    p: &PhaseSpec,
    z: &[i32],
    seed: &[f64],
    keep_charge: bool,
) -> Result<Vec<f64>> {
    let s = &p.support;
    require(
        !s.is_empty()
            && seed.len() == z.len()
            && s.iter().all(|&i| i < z.len() && positive(seed[i])),
        "invalid trial composition",
    )?;
    let mut x = vec![0.; z.len()];
    let (mut pos, mut neg) = (0., 0.);
    for &i in s {
        x[i] = seed[i];
        let q = x[i] * f64::from(z[i]);
        pos += q.max(0.);
        neg -= q.min(0.);
    }
    require((pos > 0.) == (neg > 0.), "one-sign trial support")?;
    let tol = policy::COMPOSITION_SUM_TOLERANCE.value;
    let close = pos > 0.
        && (!keep_charge || charge(&x, z).abs() > tol * x.iter().sum::<f64>())
        && (p.kind == PhaseKind::Vapor
            || !epcsaft_core::identity::exact_zero_dot(
                &z.iter().map(|&v| f64::from(v)).collect::<Vec<_>>(),
                &x,
            )
            .map_err(invalid)?);
    if close {
        let shift = 0.5 * (neg.ln() - pos.ln());
        for &i in s {
            if z[i] != 0 {
                x[i] = if p.kind == PhaseKind::Vapor {
                    (x[i].ln() + f64::from(z[i].signum()) * shift).exp()
                } else if z[i] > 0 {
                    x[i] * (neg / pos).sqrt()
                } else {
                    x[i] / (neg / pos).sqrt()
                };
            }
        }
    }
    let normalize = |x: &mut [f64]| {
        let n = x.iter().sum::<f64>();
        for &i in s {
            x[i] /= n;
        }
    };
    normalize(&mut x);
    let q = charge(&x, z);
    if close && p.kind == PhaseKind::Liquid && q != 0. {
        let i = *s
            .iter()
            .filter(|&&i| f64::from(z[i]) * q < 0.)
            .max_by(|&&i, &&j| x[i].total_cmp(&x[j]))
            .ok_or_else(|| invalid("charge pivot"))?;
        x[i] -= q / f64::from(z[i]);
        normalize(&mut x);
    } else if pos == 0. {
        let i = *s.iter().max_by(|&&i, &&j| x[i].total_cmp(&x[j])).unwrap();
        x[i] += 1. - x.iter().sum::<f64>();
    }
    require(
        s.iter().all(|&i| positive(x[i]))
            && charge(&x, z).abs() <= tol
            && (x.iter().sum::<f64>() - 1.).abs() <= tol,
        "trial reconstruction residual",
    )?;
    Ok(x)
}
pub(super) fn root(
    m: &HelmholtzModel,
    t: f64,
    p: f64,
    x: &[f64],
    kind: PhaseKind,
) -> Result<DensityRoot> {
    counted_root(m, t, p, x, kind, &mut 0)
}
pub(super) fn counted_root(
    m: &HelmholtzModel,
    t: f64,
    p: f64,
    x: &[f64],
    kind: PhaseKind,
    evaluations: &mut usize,
) -> Result<DensityRoot> {
    let branch = match kind {
        PhaseKind::Liquid => DensityBranch::Liquid,
        PhaseKind::Vapor => DensityBranch::Vapor,
    };
    let r = epcsaft_props::workspace::with_workspace_result(m, |ws| {
        ws.density.evaluations = 0;
        let result = m.density_root_with_workspace(
            t,
            p,
            x,
            DensityRequest {
                branch,
                ..Default::default()
            },
            ws,
        );
        *evaluations += ws.density.evaluations;
        result
    })
    .map_err(invalid)?;
    require(r.regular(), "unresolved pressure root")?;
    Ok(r)
}
pub(super) fn energy(
    m: &HelmholtzModel,
    t: f64,
    p: f64,
    x: &[f64],
    v: f64,
    std: &[f64],
) -> Result<(Values, Vec<f64>)> {
    let d = m
        .evaluate(t, v, x, DerivativeOrder::IsothermalPhaseGradient)
        .map_err(invalid)?;
    let pv = p * v / (R * t);
    let ideal = epcsaft_props::ideal::mechanical(x, v, 1., true).map_err(invalid)?;
    let g = d.value + ideal + pv + dot(x, std);
    let mut magnitude = d.value.abs();
    let mut euler = v * d.gradient[1];
    let mut mu = vec![0.; x.len()];
    for (i, &w) in x.iter().enumerate().filter(|(_, w)| **w > 0.) {
        let a = (w / v).ln() + std[i];
        mu[i] = a + d.gradient[2 + i];
        magnitude += (w * (a - 1.)).abs();
        euler += w * d.gradient[i + 2];
    }
    require(g.is_finite(), "nonfinite phase Gibbs energy")?;
    let eps = (2 * x.len() + 4) as f64 * f64::EPSILON;
    let association = (1. + v.abs()) * d.gradient_floor;
    let defect = (d.value - euler).abs();
    let sum = eps / (1. - eps) * (magnitude + pv.abs());
    Ok((
        Values::from([
            ("g_over_rt".into(), g),
            ("volume_m3_per_mol".into(), v),
            (
                "pressure_row".into(),
                v * (v.recip() - d.gradient[1] - p / (R * t)),
            ),
            ("association_energy_estimate_over_rt".into(), association),
            ("euler_defect_over_rt".into(), defect),
            ("summation_estimate_over_rt".into(), sum),
            ("energy_error_over_rt".into(), association + defect + sum),
        ]),
        mu,
    ))
}

pub(super) struct Parent<'a> {
    pub c: &'a CompiledSystem,
    pub model: &'a HelmholtzModel,
    pub at: PhasePoint,
    pub mu: Vec<Vec<f64>>,
    pub errors: Vec<f64>,
    pub repair_error: f64,
    pub feasibility: f64,
    row_residual: f64,
    critical_mode: Option<Vec<f64>>,
    pub shift: Vec<f64>,
    pub reservoir: Option<(&'a CompiledSystem, Matrix)>,
}
fn projected_errors(c: &CompiledSystem, r: &EquilibriumResult) -> Result<Vec<f64>> {
    let mut state = QualifiedState::new(c, r.coordinates());
    state.active_solids = r.active_solids.clone();
    state.ties = r.tie_groups().to_vec();
    state.classified_residual_norm = r.residual_norm;
    state.clamped_rows = r
        .state
        .as_ref()
        .unwrap()
        .clamped
        .iter()
        .enumerate()
        .filter_map(|(j, v)| v.map(|_| j))
        .collect();
    let mut e = equilibrium_numerical_estimates(&state).map_err(invalid)?;
    // The accepted parent owns the defining residual. Thermal replay for
    // the action Jacobian can otherwise introduce a different rounding error.
    e.residual.clone_from(&r.raw_residuals);
    let start = c.layout().primal_size();
    let standard = &r.state.as_ref().unwrap().standard;
    require(
        !c.inputs().specification.temperature.is_free()
            || standard
                .derivative
                .get(1)
                .is_some_and(|d| d.len() == c.b().cols()),
        "temperature derivative of standard unavailable",
    )?;
    require(
        !c.inputs().specification.pressure.is_free()
            || standard.pressure_derivative.len() == c.b().cols(),
        "pressure derivative of standard unavailable",
    )?;
    let g = Matrix::from_fn(c.b().cols(), r.coordinates().len(), |i, j| {
        match c.layout().columns()[j] {
            Coordinate::Temperature => standard.derivative[1][i],
            Coordinate::Pressure => standard.pressure_derivative[i],
            Coordinate::MoietyDual(_) if (start..start + c.rank()).contains(&j) => {
                -c.b()[(j - start, i)]
            }
            _ => 0.,
        }
    });
    Ok(project_numerical_estimate(&e, &g).map_err(invalid)?.radius)
}
impl<'a> Parent<'a> {
    // On the one-mole fixed-volume basis of M, only the admitted null
    // direction loses both the quadratic and cubic restoring terms. Test
    // its quartic scale against numerical TPD uncertainty, while retaining
    // ordinary phase coincidence in all transverse directions.
    fn critical_copy(&self, x: &[f64], volume: f64, error: f64) -> bool {
        let Some(u) = &self.critical_mode else {
            return false;
        };
        let f = &self.at.phases[0];
        let ratio = f.volume / volume;
        let delta: Vec<_> = f
            .composition
            .iter()
            .zip(x)
            .map(|(p, q)| (ratio * q - p) / p.sqrt())
            .collect();
        let a = crate::critical::dot(&delta, u);
        a.powi(4) <= error
            && delta
                .iter()
                .zip(u)
                .all(|(d, w)| (d - a * w).abs() <= policy::PHASE_COINCIDENCE_DISTANCE.value)
    }

    pub(super) fn new(
        c: &'a CompiledSystem,
        r: &EquilibriumResult,
        report: &mut StabilityReport,
    ) -> Result<Self> {
        let m = model(c)?;
        require(
            r.success
                && (c.problem().is_some()
                    || c.condition().is_some()
                    || c.path
                        .as_ref()
                        .is_some_and(|p| p.composition_floor.is_some()))
                && c.problem() == r.compiled.problem()
                && c.condition() == r.compiled.condition()
                && c.topology() == r.compiled.topology()
                && c.inputs() == r.compiled.inputs()
                && c.layout().columns() == r.compiled.layout().columns()
                && c.path == r.compiled.path
                && std::ptr::eq(m.parameters(), model(&r.compiled)?.parameters()),
            "accepted parent declaration or model mismatch",
        )?;
        let mut at = r
            .state
            .clone()
            .ok_or_else(|| invalid("missing solved state"))?;
        require(
            at.phases.len() == c.phases().len()
                && at.point.len() == c.layout().unknown_count()
                && !c.n_feed().is_empty(),
            "missing parent inventory",
        )?;
        let replay = rows::prepare_point(
            c,
            &at.point,
            rows::PrepareOptions {
                clamped_rows: at
                    .clamped
                    .iter()
                    .enumerate()
                    .filter_map(|(j, v)| v.map(|_| j))
                    .collect(),
                solid_present: Some(at.present.clone()),
                ..Default::default()
            },
        )?;
        require(
            rows::evaluate_at(c, &replay)?.values == r.raw_residuals
                && at.temperature == replay.temperature
                && at.pressure == replay.pressure
                && at.feed == replay.feed
                && at.feed_total == replay.feed_total
                && at.standard.derivative[0] == replay.standard.derivative[0]
                && at.phases.iter().zip(&replay.phases).all(|(f, g)| {
                    f.composition == g.composition && f.amount == g.amount && f.volume == g.volume
                }),
            "parent residual or phase identity mismatch",
        )?;
        at = replay;
        report.parent_coordinates.clone_from(&at.point);
        if let Some(solids) = &r.solid_candidate {
            report.solid_candidate = Some(solids.clone());
            report.saturation_indices = solids
                .rows
                .iter()
                .map(|s| s.affinity / std::f64::consts::LN_10)
                .collect();
            for (j, row) in solids.rows.iter().enumerate() {
                if c.solids()[j].column.is_none() && row.affinity > solids.margins[j] {
                    report.prevented_precipitation.push(j);
                }
            }
        }
        let n = c.b().cols();
        report.standard_over_rt = at.standard.derivative[0].clone();
        let lambda = &at.point[c.layout().primal_size()..];
        report.plane_over_rt = (0..n).map(|i| dot(&c.b().column(i), lambda)).collect();
        let shift = report
            .standard_over_rt
            .iter()
            .zip(&report.plane_over_rt)
            .map(|(a, b)| a - b)
            .collect();
        let errors = projected_errors(c, r).unwrap_or_else(|e| {
            report.projection_failure = Some(format!("{e:?}"));
            vec![f64::INFINITY; n]
        });
        report.plane_uncertainty_over_rt = errors.clone();
        // Solve for relative amount corrections on positive donor cells only.
        let z = &m.parameters().fixed.charge_number;
        let cells: Vec<_> = c
            .phases()
            .iter()
            .enumerate()
            .filter(|(j, _)| at.phases[*j].amount > 0.)
            .flat_map(|(j, p)| p.support.iter().map(move |&i| (j, i)))
            .collect();
        let mut target = if c.path.is_some() {
            (0..c.rank()).map(|i| dot(c.b().row(i), &at.feed)).collect()
        } else {
            c.balance().to_vec()
        };
        for solid in c.solids() {
            if let Some(j) = solid.column {
                for (b, &v) in target.iter_mut().zip(&solid.balance) {
                    *b -= at.point[j] * v;
                }
            }
        }
        target.resize(c.rank() + at.phases.len(), 0.);
        let amounts: Vec<_> = cells
            .iter()
            .map(|&(j, i)| at.phases[j].amount * at.phases[j].composition[i])
            .collect();
        let a = Matrix::from_fn(target.len(), cells.len(), |k, l| {
            let (j, i) = cells[l];
            if k < c.rank() {
                c.b()[(k, i)]
            } else if k == c.rank() + j {
                f64::from(z[i])
            } else {
                0.
            }
        });
        let mut scaled = Matrix::from_fn(a.rows(), a.cols(), |i, j| a[(i, j)] * amounts[j]);
        let mut rhs = target.clone();
        for (k, b) in rhs.iter_mut().enumerate() {
            *b -= dot(a.row(k), &amounts);
            let scale = norm(scaled.row(k));
            if scale > 0. {
                *b /= scale;
                for j in 0..a.cols() {
                    scaled[(k, j)] /= scale;
                }
            }
        }
        let correction = PivotedQr::factor(&scaled, lu_controls(&scaled))
            .and_then(|qr| qr.minimum_norm(&rhs))
            .map_err(invalid)?;
        let mut repaired = amounts.clone();
        for (j, w) in repaired.iter_mut().enumerate() {
            let (p, i) = cells[j];
            *w += amounts[j] * correction[j];
            if *w <= 0. {
                *w = amounts[j] * correction[j].exp();
            }
            require(positive(*w), "inventory repair destroys support")?;
            at.phases[p].composition[i] = *w;
        }
        let mut mu = vec![];
        let mut repair_error = 0.;
        let mut feasibility = 0.;
        let mut l1 = 0.;
        for (j, f) in at.phases.iter_mut().enumerate() {
            if f.amount > 0. {
                f.amount = f.composition.iter().sum();
                for w in &mut f.composition {
                    *w /= f.amount;
                }
            } else {
                let total = f.composition.iter().sum::<f64>();
                f.composition = f.normalized_composition()?;
                f.volume /= total;
            }
            let (mut q, u) = energy(
                m,
                at.temperature,
                at.pressure,
                &f.composition,
                f.volume,
                &report.standard_over_rt,
            )?;
            let tpd = q["g_over_rt"] - dot(&f.composition, &report.plane_over_rt);
            let contraction = f
                .composition
                .iter()
                .enumerate()
                .map(|(i, v)| v * (u[i] - report.plane_over_rt[i]))
                .sum::<f64>();
            q.insert(
                "present_identity_defect_over_rt".into(),
                tpd - contraction + q["pressure_row"],
            );
            q.insert("tpd_over_rt".into(), tpd);
            q.insert("amount_mol".into(), f.amount);
            q.insert("charge_residual".into(), charge(&f.composition, z));
            q.insert(
                "normalization_residual".into(),
                f.composition.iter().sum::<f64>() - 1.,
            );
            f.eta = m
                .packing_fraction_coefficient(at.temperature, &f.composition)
                .map_err(invalid)?
                / f.volume;
            split::append(
                &mut report.candidate_coordinates,
                &c.phases()[j],
                &f.composition,
                f.amount,
                f.eta,
            );
            mu.push(u);
            report.present_phases.push(q);
        }
        for (j, &(p, i)) in cells.iter().enumerate() {
            let f = &at.phases[p];
            let logged = f.amount * f.composition[i].ln().exp();
            let applied = repaired[j] - amounts[j];
            let rounding = (logged - repaired[j]).abs();
            l1 += applied.abs() + rounding;
            feasibility +=
                (applied.abs() + (amounts[j] * correction[j] - applied).abs() + rounding)
                    * mu[p][i].abs();
            repair_error += (applied * (mu[p][i] - report.plane_over_rt[i])).abs();
            for (k, b) in target.iter_mut().enumerate() {
                *b -= a[(k, j)] * logged;
            }
        }
        require(
            norm(&target) <= policy::ADDITION_MATERIAL_BALANCE.value * at.feed_total.max(1.),
            "parent material correction failed",
        )?;
        for q in &mut report.present_phases {
            q.insert("correction_l1_mol".into(), l1);
            q.insert("feasibility_estimate_over_rt".into(), feasibility);
        }
        Ok(Self {
            c,
            model: m,
            at,
            mu,
            errors,
            repair_error,
            feasibility,
            row_residual: r.residual_norm,
            critical_mode: match &r.null_mode {
                Some(crate::driver::NullMode::Critical(record))
                    if record.accepted() && c.path.is_some() =>
                {
                    Some(record.diagnostics.mode.clone())
                }
                _ => None,
            },
            shift,
            reservoir: None,
        })
    }
}

fn seeds(
    parent: &Parent<'_>,
    p: &PhaseSpec,
    removed: &[Removed],
    mode: StabilitySearchMode,
) -> Result<Vec<(String, Vec<f64>)>> {
    let z = &parent.model.parameters().fixed.charge_number;
    let s = &p.support;
    let base = reconstruct(p, z, &vec![1.; z.len()], false)?;
    let mut center = base.clone();
    if let Some(f) = parent
        .at
        .phases
        .iter()
        .find(|f| s.iter().all(|&i| f.composition[i] > 0.))
    {
        center = reconstruct(p, z, &f.composition, false)?;
    }
    let mut seeds = vec![];
    for (old, x) in removed {
        if old.kind == p.kind && old.support == *s {
            seeds.push(("removed-phase".into(), x.clone()));
        }
    }
    if parent.reservoir.is_some() && !p.composition_guess.is_empty() {
        let x = explicit_seed(p, z)?;
        seeds.push(("declared-liquid".into(), x));
    }
    let fast = mode == StabilitySearchMode::Fast;
    if !fast || s.iter().any(|&i| z[i] != 0) {
        seeds.push(("positive-neutral-base".into(), base.clone()));
    } else if p.kind == PhaseKind::Liquid && s.len() == 1 {
        seeds.push((format!("near-pure-{}", s[0]), base.clone()));
    }
    if s.len() > 1 && !(fast && p.kind == PhaseKind::Vapor) {
        for &j in s.iter().filter(|&&i| z[i] == 0) {
            let rest = s
                .iter()
                .filter(|&&i| i != j)
                .map(|&i| center[i])
                .sum::<f64>();
            let mut x = center.clone();
            for &i in s {
                x[i] = if i == j { 0.99 } else { 0.01 * x[i] / rest };
            }
            seeds.push((format!("near-pure-{j}"), x));
        }
    }
    if p.kind == PhaseKind::Vapor {
        let pivot = s
            .iter()
            .map(|&i| parent.shift[i])
            .fold(f64::INFINITY, f64::min);
        let mut x = base;
        for &i in s {
            x[i] = (pivot - parent.shift[i]).exp();
        }
        seeds.push(("ideal-gas".into(), x));
    } else if matches!(
        mode,
        StabilitySearchMode::Full | StabilitySearchMode::Fitting
    ) && s.iter().any(|&i| z[i] == 0)
        && s.iter().any(|&i| z[i] > 0)
    {
        let q = |i: usize| f64::from(z[i]) * center[i];
        let a = *s.iter().max_by(|&&i, &&j| q(i).total_cmp(&q(j))).unwrap();
        let b = *s.iter().min_by(|&&i, &&j| q(i).total_cmp(&q(j))).unwrap();
        let diff = f64::from(z[a]) - f64::from(z[b]);
        for w in &mut center {
            *w *= 0.5;
        }
        center[a] -= 0.5 * f64::from(z[b]) / diff;
        center[b] += 0.5 * f64::from(z[a]) / diff;
        seeds.push(("dominant-charge-pair-midpoint".into(), center));
    }
    Ok(seeds)
}
pub(super) fn explicit_seed(p: &PhaseSpec, z: &[i32]) -> Result<Vec<f64>> {
    let mut x = vec![0.; z.len()];
    if p.composition_guess.len() == z.len() {
        x.clone_from(&p.composition_guess);
        require(
            x.iter()
                .enumerate()
                .all(|(i, &v)| v == 0. || p.support.contains(&i)),
            "supplied composition outside support",
        )?;
    } else {
        require(
            p.composition_guess.len() == p.support.len(),
            "supplied trial composition size",
        )?;
        for (&i, &v) in p.support.iter().zip(&p.composition_guess) {
            *x.get_mut(i).ok_or_else(|| invalid("trial index"))? = v;
        }
    }
    reconstruct(p, z, &x, false)
}

// The compiler obtains conserved rows as the null space of the declared
// directions. Span ker([1; z]) exactly with integer pivot differences, so
// normalization and electroneutrality are the only trial constraints.
fn trial_system(parent: &Parent<'_>, p: &PhaseSpec, x: &[f64], eta: f64) -> Result<CompiledSystem> {
    let mut a = parent.c.inputs().clone();
    let t = parent.at.temperature;
    a.specification = Specification {
        temperature: Intensive::Fixed(t),
        pressure: Intensive::Fixed(parent.at.pressure),
        targets: vec![],
    };
    a.feed = Feed {
        kind: FeedKind::Amounts,
        values: x.to_vec(),
        solvent: vec![],
        solvent_mass_kg: 1.,
    };
    a.loading = None;
    a.source_reference = None;
    a.prescribed_liquid_composition = None;
    a.reactions.clear();
    a.solids.clear();
    a.standard_gibbs_j_per_mol = parent.shift.iter().map(|v| v * R * t).collect();
    let z = &parent.model.parameters().fixed.charge_number;
    // Match complete pivoting on [1; z] while keeping the directions
    // integral so that their charge cancellation is exact.
    let first = p
        .support
        .iter()
        .copied()
        .reduce(|a, b| {
            if z[b].unsigned_abs() > z[a].unsigned_abs().max(1) {
                b
            } else {
                a
            }
        })
        .unwrap();
    let second = p
        .support
        .iter()
        .copied()
        .filter(|&i| z[i] != z[first])
        .reduce(|a, b| {
            if z[b].abs_diff(z[first]) > z[a].abs_diff(z[first]) {
                b
            } else {
                a
            }
        });
    for &i in p
        .support
        .iter()
        .filter(|&&i| i != first && Some(i) != second)
    {
        let mut nu = vec![0.; x.len()];
        if let Some(j) = second {
            nu[i] = f64::from(z[j]) - f64::from(z[first]);
            nu[first] = f64::from(z[i]) - f64::from(z[j]);
            nu[j] = f64::from(z[first]) - f64::from(z[i]);
        } else {
            nu[i] = 1.;
            nu[first] = -1.;
        }
        a.reactions.push(ReactionSpec {
            name: format!("trial-{i}"),
            law: ReactionLaw::AffinityJPerMol(dot(&nu, &a.standard_gibbs_j_per_mol)),
            stoichiometry: nu,
            reference: None,
        });
    }
    let mut spec = p.clone();
    spec.composition_guess = spec.support.iter().map(|&i| x[i]).collect();
    spec.packing_guess = Some(eta);
    let problem = DeclaredProblem::new(DeclaredTopology::new(spec, vec![])?, a)?;
    crate::compile::compile_stability_trial(parent.c.model(), &problem)
}
fn retain_basis(t: &mut StabilityTrial, system: &CompiledSystem) {
    t.basis = (0..system.rank())
        .map(|k| system.b().row(k).to_vec())
        .collect();
    t.row_transformation = t
        .basis
        .iter()
        .map(|b| {
            let i = t.phase.support[0];
            let z = &system
                .model()
                .helmholtz()
                .unwrap()
                .parameters()
                .fixed
                .charge_number;
            let slope = t
                .phase
                .support
                .iter()
                .find(|&&j| z[i] != z[j])
                .map_or(0., |&j| (b[j] - b[i]) / (f64::from(z[j]) - f64::from(z[i])));
            vec![b[i] - slope * f64::from(z[i]), slope]
        })
        .collect();
}
pub(super) fn blank(p: PhaseSpec, name: String) -> StabilityTrial {
    StabilityTrial {
        disposition: TrialDisposition::Distinct,
        phase: p,
        seed: name,
        evidence: "unresolved".into(),
        message: String::new(),
        optimizer: None,
        raw_coordinates: vec![],
        raw_residuals: vec![],
        composition: vec![],
        split_coordinates: vec![],
        reduced_split_coordinates: vec![],
        basis: vec![],
        row_transformation: vec![],
        quantities: Values::new(),
        split_checks: vec![],
        present_phase_comparisons: vec![],
        diagnostic_cause: String::new(),
        donor: None,
        resolved_descent: false,
        pivot_only: false,
    }
}
pub(super) fn retained(t: &StabilityTrial) -> bool {
    t.quantities.get("retained_iterate") == Some(&1.)
}

struct TrialPoint {
    composition: Vec<f64>,
    packing: f64,
    dual: Option<f64>,
    sole_start: Option<f64>,
    path_fallback: bool,
}

pub(super) struct Search<'a, 'b> {
    pub(super) explicit_search: bool,
    pub parent: &'a Parent<'b>,
    pub options: &'a StabilityOptions,
    pub backend: &'a mut dyn NlpBackend,
    pub work: &'a mut DriverLimits,
    pub(super) optimizers: TrialSolves,
}
impl Search<'_, '_> {
    fn optimize(
        &mut self,
        t: &mut StabilityTrial,
        index: usize,
        x: &[f64],
        eta: f64,
        retained: &mut Option<TpdPoint>,
        path_fallback: &mut bool,
    ) -> Result<(Vec<f64>, f64, f64, f64)> {
        let a = self.parent;
        let at = &a.at;
        if self.options.mode != StabilitySearchMode::Refine
            && a.c.inputs().reactions.is_empty()
            && !a
                .c
                .phases()
                .iter()
                .flat_map(|p| &p.support)
                .any(|&i| a.c.inputs().species[i].charge != 0)
            && a.reservoir.is_none()
        {
            let plane = TangentPlane {
                model: a.model,
                temperature: at.temperature,
                pressure: at.pressure,
                kind: t.phase.kind,
                d: a.shift.clone(),
            };
            let rho = eta
                / a.model
                    .packing_fraction_coefficient(at.temperature, x)
                    .map_err(invalid)?;
            let search = epcsaft_props::workspace::with_trace_span("tangent_plane_trial", || {
                Ok(plane.minimize_shifted(x, rho, a.c.path.as_ref().map(|_| &*self.work)))
            })
            .map_err(invalid)?;
            t.quantities
                .insert("tangent_plane_iterations".into(), search.iterations as f64);
            t.quantities.insert(
                "tangent_plane_evaluations".into(),
                search.evaluations as f64,
            );
            t.quantities.insert(
                "tangent_plane_hessian_calls".into(),
                search.hessian_calls as f64,
            );
            if a.c.path.is_some() {
                t.quantities.insert(
                    "tangent_plane_shifted_steps".into(),
                    search.shifted_steps as f64,
                );
                t.quantities.insert(
                    "tangent_plane_step_reductions".into(),
                    search.step_reductions as f64,
                );
                t.quantities.insert(
                    "tangent_plane_factorizations".into(),
                    search.factorizations as f64,
                );
            }
            if let Some(failure) = &search.first_numerical_failure {
                t.diagnostic_cause = format!("{failure:?}");
            }
            self.work.charge(Work {
                evaluations: search.evaluations,
                iterations: search.iterations,
                hessian_calls: search.hessian_calls,
                ..Default::default()
            });
            if self.work.exhausted() || matches!(search.error, Some(super::tpd::TpdError::Budget)) {
                return Err(DeclaredError::Budget(None));
            }
            if search.converged() {
                let point = search.point.unwrap();
                let residual = point.residual();
                let eta = a
                    .model
                    .packing_fraction_coefficient(at.temperature, &point.x)
                    .map_err(invalid)?
                    * point.density;
                t.raw_residuals = point.gradient;
                split::append(&mut t.raw_coordinates, &t.phase, &point.x, 1., eta);
                let dual = -point.w.iter().sum::<f64>().ln();
                return Ok((point.x, eta, dual, residual));
            }
            if a.c.path.is_some() {
                if let Some(point) = &search.point {
                    t.raw_residuals.clone_from(&point.gradient);
                    t.quantities
                        .insert("tangent_plane_residual".into(), point.residual());
                }
                if t.seed == "path-minimum" {
                    return Err(invalid((
                        "unresolved minimizing trial",
                        search.error,
                        search.first_factor_error,
                    )));
                }
                *path_fallback = true;
            }
            t.message = format!(
                "Michelsen start unresolved after {} iterations: {:?}",
                search.iterations, search.error
            );
            if a.c.path.is_none()
                && self.options.mode == StabilitySearchMode::Full
                && t.seed != "path-minimum"
            {
                *retained = search.retained();
            }
        }
        let system = trial_system(a, &t.phase, x, eta)?;
        retain_basis(t, &system);
        // Trial directions span the simplex. Speciating them as physical
        // reactions would replace the requested seed before minimization.
        let mut coordinates = Vec::new();
        split::append(&mut coordinates, &t.phase, x, 1., eta);
        coordinates.resize(system.layout().unknown_count(), 0.);
        let result = try_solve_compiled(
            &system,
            &StartPoint {
                coordinates,
                trial: true,
                ..Default::default()
            },
            self.backend,
            self.work,
        );
        let r = match result {
            Err(e @ DeclaredError::DriverDefect(_)) => return Err(e),
            _ if *path_fallback && self.work.exhausted() => {
                return Err(DeclaredError::Budget(None));
            }
            Err(e) if *path_fallback => {
                return Err(invalid(("unresolved minimizing trial", "driver", e)));
            }
            other => other?,
        };
        t.raw_coordinates = r.coordinates().to_vec();
        t.raw_residuals = r.raw_residuals.clone();
        t.optimizer = r.optimizer_outcome.clone();
        let r = self.optimizers.0.entry(index).or_insert(r);
        if *path_fallback && !r.success {
            return Err(invalid((
                "unresolved minimizing trial",
                "driver",
                &r.failure,
                r.residual_norm,
            )));
        }
        if !r.success && !matches!(r.failure, Some(DeclaredError::NumericalStop(_))) {
            return Err(r
                .failure
                .clone()
                .unwrap_or_else(|| invalid(format!("trial solve residual {}", r.residual_norm))));
        }
        let end = r
            .state
            .as_ref()
            .ok_or_else(|| invalid("trial state unavailable"))?;
        let dual = dot(
            system.balance(),
            &end.point[system.layout().primal_size()..],
        );
        let f = &end.phases[0];
        for &species in &r.trial_bound_species {
            t.quantities
                .insert(format!("clamped_{species}"), f.composition[species]);
        }
        // A nonfatal point can prove descent by a finite transfer even
        // when its stationarity test failed. It cannot exclude descent.
        t.quantities
            .insert("optimizer_success".into(), f64::from(r.success));
        if let Some(error) = &r.failure {
            t.message = crate::driver::description(error);
        }
        Ok((f.composition.clone(), f.eta, dual, r.residual_norm))
    }
    fn evaluate(
        &mut self,
        r: &StabilityReport,
        t: &mut StabilityTrial,
        x: Vec<f64>,
        grid: bool,
        retained: &mut Option<TpdPoint>,
    ) -> Result<()> {
        let a = self.parent;
        let z = &a.model.parameters().fixed.charge_number;
        let (temp, p) = (a.at.temperature, a.at.pressure);
        let supplied = self.options.mode == StabilitySearchMode::Supplied;
        if grid {
            t.composition.clone_from(&x);
        }
        let (charged, condensed) = self.domain(t);
        let mut sole_start = None;
        let mut eta = if (supplied || t.seed == "path-minimum")
            && let Some(value) = t.phase.packing_guess
        {
            value
        } else {
            let density = root(a.model, temp, p, &x, t.phase.kind)?;
            // The liquid request may return the only stable root. A complete
            // enumeration with no liquid-side root excludes this start from
            // the condensed domain. A missing count or a failed search cannot.
            if charged
                && t.phase.kind == PhaseKind::Liquid
                && self.options.mode == StabilitySearchMode::Full
                && !grid
                && a.reservoir.is_none()
                && density.stable_root_count == Some(1)
                && density.first_numerical_failure.is_none()
                && matches!(
                    density.density_side(),
                    DensitySide::Vapor | DensitySide::NoLoopEvidence
                )
            {
                sole_start = Some(density.molar_density);
                if condensed {
                    t.composition = x;
                    t.quantities
                        .insert("sole_start_density_mol_m3".into(), density.molar_density);
                    t.evidence = "no_liquid_root".into();
                    t.message = "sole stable start root outside the condensed domain".into();
                    return Ok(());
                }
            }
            if condensed {
                require(
                    density.density_side() == DensitySide::Liquid,
                    if grid {
                        "stability density branch unresolved"
                    } else {
                        "trial start outside condensed domain"
                    },
                )?;
            }
            density.molar_density
                * a.model
                    .packing_fraction_coefficient(temp, &x)
                    .map_err(invalid)?
        };
        let mut dual = None;
        let mut path_fallback = false;
        let mut x = x;
        if !supplied && !grid {
            let (w, e, d, residual) =
                self.optimize(t, r.trials.len(), &x, eta, retained, &mut path_fallback)?;
            eta = e;
            dual = Some(d);
            t.quantities.entry("optimizer_success".into()).or_insert(1.);
            t.quantities
                .insert("reconstructed_stationarity_residual".into(), residual);
            let fitting = self.options.mode == StabilitySearchMode::Fitting;
            x = match reconstruct(&t.phase, z, &w, fitting) {
                Err(_)
                    if !fitting
                        && t.phase.kind == PhaseKind::Liquid
                        && (w.iter().sum::<f64>() - 1.).abs()
                            <= policy::COMPOSITION_SUM_TOLERANCE.value
                        && charge(&w, z).abs() <= policy::COMPOSITION_SUM_TOLERANCE.value =>
                {
                    t.pivot_only = true;
                    reconstruct(&t.phase, z, &w, true)?
                }
                other => other?,
            };
        }
        self.admit(
            r,
            t,
            TrialPoint {
                composition: x,
                packing: eta,
                dual,
                sole_start,
                path_fallback,
            },
            grid,
        )
    }

    fn domain(&self, t: &StabilityTrial) -> (bool, bool) {
        let a = self.parent;
        let z = &a.model.parameters().fixed.charge_number;
        let charged = t.phase.support.iter().any(|&i| z[i] != 0);
        let condensed = charged
            && epcsaft_core::parameters::condensed_only_permittivity(
                a.model.parameters().fixed.permittivity_form,
            );
        (charged, condensed)
    }

    /// Close `x` on the cold root of `kind`. A volume beyond the anchor window
    /// has left that branch, so an eligible trial closes on the opposite one.
    /// The caller still checks the returned root against the trial volume.
    fn cold_root(
        &self,
        x: &[f64],
        v: f64,
        kind: PhaseKind,
        migrates: bool,
    ) -> Result<(DensityRoot, bool)> {
        let a = self.parent;
        let close = |kind| root(a.model, a.at.temperature, a.at.pressure, x, kind);
        let declared = close(kind)?;
        if !migrates
            || (declared.molar_density * v).ln().abs() <= policy::DENSITY_ANCHOR_LOG_WINDOW.value
        {
            return Ok((declared, false));
        }
        let opposite = match kind {
            PhaseKind::Liquid => PhaseKind::Vapor,
            PhaseKind::Vapor => PhaseKind::Liquid,
        };
        Ok((close(opposite)?, true))
    }

    fn fallback_root(
        &mut self,
        t: &mut StabilityTrial,
        x: &[f64],
        v: f64,
        kind: PhaseKind,
    ) -> Result<DensityRoot> {
        let a = self.parent;
        let plane = TangentPlane {
            model: a.model,
            temperature: a.at.temperature,
            pressure: a.at.pressure,
            kind,
            d: a.shift.clone(),
        };
        if self.work.exhausted() {
            return Err(DeclaredError::Budget(None));
        }
        self.work.evaluate()?;
        let cold = root(a.model, plane.temperature, plane.pressure, x, kind)
            .map_err(|e| invalid(("unresolved minimizing trial", "cold pressure root", e)))?;
        let shift = (cold.molar_density * v).ln().abs();
        t.quantities
            .insert("cold_root_log_displacement".into(), shift);
        if shift > policy::DENSITY_ANCHOR_LOG_WINDOW.value {
            return Err(invalid((
                "unresolved minimizing trial",
                "cold root displacement",
                shift,
            )));
        }
        let point = plane
            .shifted_stationarity(x, cold.molar_density)
            .map_err(|e| invalid(("unresolved minimizing trial", "cold residual", e)))?;
        let residual = point.residual();
        t.quantities
            .insert("cold_stationarity_residual".into(), residual);
        if residual > policy::EQUILIBRIUM_ROW_RESIDUAL.value {
            return Err(invalid((
                "unresolved minimizing trial",
                "cold residual",
                residual,
                "root displacement",
                shift,
            )));
        }
        if self.work.exhausted() {
            return Err(DeclaredError::Budget(None));
        }
        self.work.charge(Work {
            evaluations: 1,
            hessian_calls: 1,
            ..Default::default()
        });
        let mut check = super::TpdSearch::default();
        let curvature = plane.curvature(&point, &mut check);
        *t.quantities
            .entry("tangent_plane_factorizations".into())
            .or_default() += check.factorizations as f64;
        curvature.map_err(|e| {
            invalid((
                "unresolved minimizing trial",
                "unshifted curvature",
                e,
                check.first_factor_error,
            ))
        })?;
        Ok(cold)
    }

    fn admit(
        &mut self,
        r: &StabilityReport,
        t: &mut StabilityTrial,
        at: TrialPoint,
        grid: bool,
    ) -> Result<()> {
        let TrialPoint {
            composition: x,
            packing: mut eta,
            dual,
            sole_start,
            path_fallback,
        } = at;
        let a = self.parent;
        let z = &a.model.parameters().fixed.charge_number;
        let (temp, p) = (a.at.temperature, a.at.pressure);
        let supplied = self.options.mode == StabilitySearchMode::Supplied;
        let (charged, condensed) = self.domain(t);
        let policy = &a.c.inputs().policy;
        require(
            positive(eta) && (policy.packing_floor..=policy.packing_ceiling).contains(&eta),
            "trial outside packing domain",
        )?;
        if supplied {
            split::append(&mut t.raw_coordinates, &t.phase, &x, 1., eta);
            let l1 = if t.phase.composition_guess.len() == x.len() {
                x.iter()
                    .zip(&t.phase.composition_guess)
                    .map(|(a, b)| (a - b).abs())
                    .sum()
            } else {
                t.phase
                    .support
                    .iter()
                    .zip(&t.phase.composition_guess)
                    .map(|(&i, b)| (x[i] - b).abs())
                    .sum()
            };
            t.quantities.insert("input_reconstruction_l1".into(), l1);
            // A charged vapor cannot serve as the compiler's omitted charge
            // balance. Its supplied point needs no optimizer coordinates.
            if t.phase.kind != PhaseKind::Vapor || t.phase.support.iter().all(|&i| z[i] == 0) {
                let system = trial_system(a, &t.phase, &x, eta)?;
                retain_basis(t, &system);
                t.raw_coordinates
                    .resize(system.layout().unknown_count(), 0.);
                t.raw_residuals = rows::evaluate(&system, &t.raw_coordinates)?.values;
            }
        }
        let coefficient = a
            .model
            .packing_fraction_coefficient(temp, &x)
            .map_err(invalid)?;
        let mut v = coefficient / eta;
        let constrained = !supplied
            && (!a.c.inputs().specification.targets.is_empty()
                || a.c
                    .phases()
                    .iter()
                    .any(|p| matches!(p.amount, AmountKind::Pinned(_))));
        let present_branch = |support: &[usize], composition: &[f64], volume: f64| {
            a.at.phases.iter().enumerate().position(|(j, f)| {
                a.c.phases()[j].support == support
                    && difference(&f.composition, composition).max((volume / f.volume).ln().abs())
                        <= policy::PHASE_COINCIDENCE_DISTANCE.value
            })
        };
        // A neutral Michelsen search can migrate from its starting branch
        // onto the other present phase. Reclose on that phase's cold root
        // and require the original volume tolerance for distinct minima.
        let optimized_volume = v;
        let mut displaced = false;
        let kind = if (constrained || a.c.path.is_some())
            && let Some(j) = present_branch(&t.phase.support, &x, v)
        {
            a.c.phases()[j].kind
        } else {
            t.phase.kind
        };
        let migrates = !supplied
            && !grid
            && self.options.mode != StabilitySearchMode::Refine
            && a.c.path.is_none()
            && !charged
            && a.reservoir.is_none();
        let mut migrated = false;
        let mut cold = if path_fallback {
            Some(self.fallback_root(t, &x, v, kind)?)
        } else {
            None
        };
        if x.len() == 2 && dual.is_some() && (t.optimizer.is_none() || path_fallback) {
            let root = match cold.take() {
                Some(root) => root,
                None => {
                    let (root, moved) =
                        self.cold_root(&x, v, kind, migrates || a.critical_mode.is_some())?;
                    migrated = moved;
                    root
                }
            };
            let shift = (root.molar_density * v).ln().abs();
            displaced = shift > policy.tolerances.row || (migrated && a.critical_mode.is_some());
            // Near a pure critical limit the pressure slope tends to zero.
            // Reclose on the regular cold root, but a displaced trial may
            // only be retired as a verified critical copy below. It can
            // never be promoted to a distinct stationary minimum.
            require(
                !displaced
                    || (a.critical_mode.is_some()
                        && shift <= policy::PHASE_COINCIDENCE_DISTANCE.value),
                &format!(
                    "trial stationary point left the cold density root: log displacement {shift:e}"
                ),
            )?;
            v = root.molar_density.recip();
            eta = coefficient * root.molar_density;
            cold = Some(root);
        }
        if a.reservoir.is_some() {
            let parent = &a.at.phases[0];
            if difference(&parent.composition, &x).max((v / parent.volume).ln().abs())
                <= policy::PHASE_COINCIDENCE_DISTANCE.value
            {
                t.disposition = TrialDisposition::ReturnedToParent;
                t.composition = x;
                t.quantities.insert("volume_m3_per_mol".into(), v);
                return Ok(());
            }
        }
        let (mut q, _) = energy(a.model, temp, p, &x, v, &r.standard_over_rt)?;
        if !supplied || t.phase.packing_guess.is_none() || charged {
            let density = match cold {
                Some(density) => density,
                None => self.cold_root(&x, v, t.phase.kind, migrates)?.0,
            };
            let side = density.density_side();
            let distance = (density.molar_density * v).ln().abs();
            let anchored = distance <= policy::DENSITY_ANCHOR_LOG_WINDOW.value;
            if condensed {
                t.quantities.insert(
                    "condensed_root_residual".into(),
                    density.convergence.residual,
                );
                t.quantities
                    .insert("condensed_root_log_displacement".into(), distance);
                if let Some(rho) = density.density_loop.negative_slope_density {
                    t.quantities
                        .insert("negative_slope_density_mol_m3".into(), rho);
                }
                require(
                    anchored && side == DensitySide::Liquid,
                    "charged trial outside the condensed domain of density-independent permittivity",
                )?;
            }
            if a.reservoir.is_some() {
                t.quantities
                    .insert("liquid_root_residual".into(), density.convergence.residual);
                t.quantities
                    .insert("liquid_root_log_displacement".into(), distance);
            }
            // With a vacuum-limit permittivity the sole seed root can still
            // lead to an admitted minimum. Keep that result. Only a converged
            // migration onto a verified, distinct vapor root establishes that
            // the liquid start supplied no liquid branch. Off-root or
            // ambiguous endpoints remain undecided.
            if !anchored
                && let Some(rho) = sole_start
                && t.quantities.get("optimizer_success") == Some(&1.)
                && density.stable_root_count == Some(2)
                && density.first_numerical_failure.is_none()
                && side == DensitySide::Liquid
            {
                let vapor = root(a.model, temp, p, &x, PhaseKind::Vapor)?;
                let displacement = (vapor.molar_density * v).ln().abs();
                if vapor.stable_root_count == Some(2)
                    && vapor.first_numerical_failure.is_none()
                    && vapor.density_side() == DensitySide::Vapor
                    && displacement <= policy::DENSITY_ANCHOR_LOG_WINDOW.value
                {
                    t.composition = x;
                    t.quantities.insert("sole_start_density_mol_m3".into(), rho);
                    t.quantities
                        .insert("vapor_root_log_displacement".into(), displacement);
                    t.quantities
                        .insert("liquid_root_log_displacement".into(), distance);
                    t.evidence = "no_liquid_root".into();
                    t.message = "sole stable start root led to the vapor branch".into();
                    return Ok(());
                }
            }
            require(anchored, "trial outside pressure-root window")?;
            // A charged fitting trial must stay on its declared branch even
            // when the compiler omitted the dependent charge balance.
            if charged && self.options.mode == StabilitySearchMode::Fitting {
                require(
                    !matches!(
                        (side, t.phase.kind),
                        (DensitySide::Vapor, PhaseKind::Liquid)
                            | (DensitySide::Liquid, PhaseKind::Vapor)
                    ),
                    "density side mismatch",
                )?;
            }
            require(
                !grid
                    || matches!(
                        (side, t.phase.kind),
                        (DensitySide::Liquid, PhaseKind::Liquid)
                            | (DensitySide::Vapor, PhaseKind::Vapor)
                    ),
                "grid density side unresolved",
            )?;
            let code = match side {
                DensitySide::Liquid => 1.,
                DensitySide::Vapor => -1.,
                _ => 0.,
            };
            q.insert("density_side".into(), code);
            q.insert("root_density_side".into(), code);
        }
        let tpd = q["g_over_rt"] - dot(&x, &r.plane_over_rt);
        require(tpd.is_finite(), "nonfinite tangent plane")?;
        let mag = x
            .iter()
            .zip(&r.plane_over_rt)
            .map(|(w, v)| (w * v).abs())
            .sum::<f64>()
            + q["g_over_rt"].abs();
        q.insert("tpd_over_rt".into(), tpd);
        q.insert(
            "tpd_error_estimate_over_rt".into(),
            q["energy_error_over_rt"] + (2 * x.len() + 2) as f64 * f64::EPSILON * mag,
        );
        if let Some(d) = dual {
            let d = if t.basis.is_empty() {
                d - q["pressure_row"]
            } else {
                d
            };
            q.insert("trial_identity_defect_over_rt".into(), tpd - d);
            if let Some(v) = t.quantities.get_mut("reconstructed_stationarity_residual") {
                *v = v.max(q["pressure_row"].abs());
            }
        }
        q.insert("packing_fraction".into(), eta);
        q.insert("molar_density_mol_m3".into(), v.recip());
        q.insert("normalization_residual".into(), x.iter().sum::<f64>() - 1.);
        q.insert("charge_residual".into(), charge(&x, z));
        for (j, f) in a.at.phases.iter().enumerate() {
            let s = &a.c.phases()[j].support;
            t.present_phase_comparisons.push(StabilityPhaseComparison {
                phase: j,
                added_species: t
                    .phase
                    .support
                    .iter()
                    .copied()
                    .filter(|i| !s.contains(i))
                    .collect(),
                missing_species: s
                    .iter()
                    .copied()
                    .filter(|i| !t.phase.support.contains(i))
                    .collect(),
                composition_max_distance: difference(&f.composition, &x),
                volume_log_distance: (v / f.volume).ln().abs(),
            });
        }
        t.composition = x;
        t.quantities.append(&mut q);
        t.evidence = if supplied {
            "evaluated"
        } else {
            "no_resolved_descent"
        }
        .into();
        // A copy of a present branch cannot release a target or amount pin.
        // Its apparent TPD can include the parent's unclosed stationarity row
        // as well as the uncertainty in the projected plane.
        // Contraction onto the plane combines the chemical and pressure
        // rows, so its residual can exceed either individual row.
        if (constrained || a.c.path.is_some())
            && let Some(j) = present_branch(&t.phase.support, &t.composition, v)
            && a.errors.iter().all(|e| e.is_finite())
            && a.feasibility.is_finite()
            && a.row_residual.is_finite()
            && tpd.abs()
                <= t.quantities["tpd_error_estimate_over_rt"]
                    + dot(&t.composition, &a.errors)
                    + a.feasibility
                    + a.row_residual.max(r.present_phases[j]["tpd_over_rt"].abs())
        {
            t.disposition = TrialDisposition::ReturnedToParent;
        } else if supplied || tpd < 0. || a.reservoir.is_some() {
            split::verify(self, r, t)?;
        }
        let q = &mut t.quantities;
        let numerical = q["energy_error_over_rt"]
            + t.composition
                .iter()
                .enumerate()
                .filter(|(_, w)| **w > 0.)
                .map(|(i, w)| w * (a.errors[i] + f64::EPSILON * r.plane_over_rt[i].abs()))
                .sum::<f64>()
            + q.get("donor_correction_over_rt")
                .copied()
                .unwrap_or_default()
                .abs()
            + a.feasibility;
        q.insert("numerical_plane_value_error_over_rt".into(), numerical);
        q.insert(
            "plane_value_error_estimate_over_rt".into(),
            numerical + dot(&t.composition, &self.options.standard_uncertainty_over_rt),
        );
        if a.critical_mode.is_some() {
            let error = q["tpd_error_estimate_over_rt"] + numerical;
            let copy = !t.resolved_descent
                && t.phase.support == a.c.phases()[0].support
                && q.get("optimizer_success") == Some(&1.)
                && q.get("reconstructed_stationarity_residual")
                    .is_some_and(|x| x.abs() <= policy.tolerances.row)
                && error.is_finite()
                && tpd.abs() <= error
                && a.critical_copy(&t.composition, optimized_volume, error)
                && a.critical_copy(&t.composition, v, error);
            if displaced && !copy {
                t.disposition = TrialDisposition::Distinct;
                t.evidence = "unresolved".into();
                t.resolved_descent = false;
                let cause = if migrated {
                    "trial migrated to a distinct cold density root"
                } else {
                    "trial stationary point left the cold density root"
                };
                return Err(invalid((
                    cause,
                    "log displacement",
                    (optimized_volume / v).ln().abs(),
                )));
            }
            if copy {
                t.disposition = TrialDisposition::ReturnedToParent;
            }
        }
        Ok(())
    }
    fn verify_retained(
        &mut self,
        r: &StabilityReport,
        t: &mut StabilityTrial,
        point: TpdPoint,
    ) -> Result<()> {
        // Raw optimizer rows belong to the failed attempt. In particular, its
        // clamped species cannot authorize a reduced split at another point.
        let mut candidate = blank(t.phase.clone(), t.seed.clone());
        let a = self.parent;
        let admission = (|| {
            let z = &a.model.parameters().fixed.charge_number;
            let composition = reconstruct(&t.phase, z, &point.x, false)?;
            let packing = point.density
                * a.model
                    .packing_fraction_coefficient(a.at.temperature, &composition)
                    .map_err(invalid)?;
            self.admit(
                r,
                &mut candidate,
                TrialPoint {
                    composition,
                    packing,
                    dual: None,
                    sole_start: None,
                    path_fallback: false,
                },
                false,
            )
        })();
        let cause = match admission {
            Err(e @ (DeclaredError::DriverDefect(_) | DeclaredError::Budget(_))) => return Err(e),
            Err(e) => format!("{e:?}"),
            Ok(()) if candidate.resolved_descent => {
                candidate.optimizer = t.optimizer.take();
                candidate.raw_coordinates = std::mem::take(&mut t.raw_coordinates);
                candidate.raw_residuals = std::mem::take(&mut t.raw_residuals);
                candidate.basis = std::mem::take(&mut t.basis);
                candidate.row_transformation = std::mem::take(&mut t.row_transformation);
                candidate.diagnostic_cause = std::mem::take(&mut t.diagnostic_cause);
                let q = &mut candidate.quantities;
                q.extend(
                    t.quantities
                        .iter()
                        .filter(|(k, _)| k.starts_with("tangent_plane_"))
                        .map(|(k, v)| (k.clone(), *v)),
                );
                q.insert("optimizer_success".into(), 0.);
                q.insert("retained_iterate".into(), 1.);
                q.insert(
                    "reconstructed_stationarity_residual".into(),
                    point.residual().max(q["pressure_row"].abs()),
                );
                candidate.message = format!(
                    "{}; retained feasible iterate verified by a conserving finite split",
                    t.message
                );
                *t = candidate;
                return Ok(());
            }
            Ok(()) if !candidate.split_checks.is_empty() => format!(
                "no resolved decrease in {} finite splits{}",
                candidate.split_checks.len(),
                candidate.message
            ),
            Ok(()) if !candidate.message.is_empty() => candidate.message,
            Ok(()) => candidate.evidence,
        };
        t.evidence = "unresolved".into();
        t.resolved_descent = false;
        t.quantities.insert(
            "retained_tpd_over_rt".into(),
            candidate
                .quantities
                .get("tpd_over_rt")
                .copied()
                .unwrap_or(point.tpd),
        );
        for key in ["donor_slope_over_rt", "descent_error_estimate_over_rt"] {
            if let Some(&value) = candidate.quantities.get(key) {
                t.quantities.insert(format!("retained_{key}"), value);
            }
        }
        t.message += &format!("; retained iterate not verified: {cause}");
        Ok(())
    }

    // A deadline during a split is trial evidence. Returning Budget from
    // visit would discard the attempted trial and its optimizer diagnostics.
    fn check_retained(
        &mut self,
        r: &StabilityReport,
        t: &mut StabilityTrial,
        point: TpdPoint,
    ) -> Result<()> {
        match self.verify_retained(r, t, point) {
            Err(e @ DeclaredError::DriverDefect(_)) => return Err(e),
            Err(e @ DeclaredError::Budget(_)) => {
                t.evidence = "budget_exhausted".into();
                t.message += &format!(" {e:?}");
            }
            Ok(()) | Err(_) => {}
        }
        Ok(())
    }

    fn visit(
        &mut self,
        r: &StabilityReport,
        p: PhaseSpec,
        name: String,
        seed: Result<Vec<f64>>,
        grid: bool,
    ) -> Result<StabilityTrial> {
        let mut t = blank(p, name);
        let mut retained = None;
        match seed.and_then(|x| self.evaluate(r, &mut t, x, grid, &mut retained)) {
            Err(e @ DeclaredError::DriverDefect(_)) => return Err(e),
            Err(e @ DeclaredError::Budget(_)) => {
                t.evidence = "budget_exhausted".into();
                t.message += &format!(" {e:?}");
            }
            Err(e) => {
                let detail = match e {
                    DeclaredError::InvalidInput(message) => message,
                    other => format!("{other:?}"),
                };
                if !t.message.is_empty() {
                    t.message.push_str("; ");
                }
                t.message.push_str(&detail);
                if t.evidence == "evaluated" || t.evidence == "no_resolved_descent" {
                    t.evidence = "unresolved".into();
                }
                if !t.quantities.contains_key("tpd_over_rt")
                    && !self.work.exhausted()
                    && let Some(point) = retained.take()
                {
                    self.check_retained(r, &mut t, point)?;
                }
            }
            Ok(()) => {}
        }
        // An admitted endpoint always takes precedence, even after a later error.
        if let Some(point) = retained
            && t.evidence != "budget_exhausted"
        {
            t.quantities
                .entry("retained_tpd_over_rt".into())
                .or_insert(point.tpd);
        }
        Ok(t)
    }
}
/// Search a finite family on the frozen parent plane. NoWitness only
/// describes this family and does not certify global stability.
pub fn stability_test(
    backend: &mut dyn NlpBackend,
    c: &CompiledSystem,
    result: &EquilibriumResult,
    o: &StabilityOptions,
    work: &mut DriverLimits,
) -> Result<StabilityReport> {
    if !c.topology().titrants().is_empty() {
        require(
            c.problem() == result.compiled.problem()
                && std::ptr::eq(
                    model(c)?.parameters(),
                    model(&result.compiled)?.parameters(),
                ),
            "open parent mismatch",
        )?;
        let closed = result.closed_inventory()?;
        return run(backend, &closed.compiled, &closed, o, work, None, None);
    }
    run(backend, c, result, o, work, None, None)
}
pub(super) fn run(
    backend: &mut dyn NlpBackend,
    c: &CompiledSystem,
    result: &EquilibriumResult,
    o: &StabilityOptions,
    work: &mut DriverLimits,
    discovery_seeds: Option<&[Removed]>,
    prepared: Option<&PreparedSuppliedTrials>,
) -> Result<StabilityReport> {
    require(
        !c.inputs().solids.iter().any(|s| s.cage.is_some()),
        "cage hydrate stability tests are unsupported",
    )?;
    if let Some(d) = &work.first_defect {
        return Err(DeclaredError::DriverDefect(d.clone()));
    }
    require(
        !c.augmented(),
        "common-pressure stability requires closed, unrestricted inventory",
    )?;
    let supplied = o.mode == StabilitySearchMode::Supplied;
    require(
        !supplied || (o.trials.is_some() && o.grid.is_none()),
        "supplied evaluation requires explicit bank",
    )?;
    let u = &o.standard_uncertainty_over_rt;
    require(
        u.is_empty() || (u.len() == c.b().cols() && u.iter().copied().all(nonnegative)),
        "invalid standard uncertainty",
    )?;
    let phases = supports(c, o)?;
    let z = &model(c)?.parameters().fixed.charge_number;
    let mut r = StabilityReport {
        completed: true,
        ..Default::default()
    };
    let parent = Parent::new(c, result, &mut r)?;
    let refine;
    let removed = discovery_seeds.unwrap_or_default();
    let mut search = Search {
        explicit_search: discovery_seeds.is_none(),
        parent: &parent,
        options: o,
        backend,
        work,
        optimizers: TrialSolves::default(),
    };
    let budget = o.trial_budget.unwrap_or(usize::MAX);
    if let Some(g) = &o.grid {
        let supports: Vec<_> = phases
            .iter()
            .map(|p| (p.kind, p.support.as_slice()))
            .collect();
        let schedule = Schedule::new(z, &supports, g.denominator, g.ceiling).map_err(invalid)?;
        let mut stop = None;
        let evidence = schedule.search(
            budget,
            |kind, x| {
                if stop.is_some() || search.work.exhausted() {
                    return None;
                }
                let s = (0..x.len()).filter(|&i| x[i] > 0.).collect();
                match search.visit(
                    &r,
                    phase(kind, s, "grid"),
                    "grid".into(),
                    Ok(x.to_vec()),
                    true,
                ) {
                    Ok(t) => Some(t),
                    Err(e) => {
                        stop = Some(e);
                        None
                    }
                }
            },
            |v| v.as_ref()?.quantities.get("tpd_over_rt").copied(),
            None,
        );
        if let Some(e @ DeclaredError::DriverDefect(_)) = stop {
            return Err(e);
        }
        r.grid_rows = evidence.rows;
        r.completed = evidence.trials.iter().all(|t| matches!(t, Some(Some(_))));
        r.trials = evidence.trials.into_iter().flatten().flatten().collect();
        r.trial_invocations = r.trials.len();
        r.completed &= !r.trials.iter().any(|t| t.evidence == "budget_exhausted");
        if g.refine && r.completed {
            refine = StabilityOptions {
                mode: StabilitySearchMode::Refine,
                ..o.clone()
            };
            search.options = &refine;
            for i in r.grid_rows.iter().filter_map(|row| row.best) {
                if r.trial_invocations >= budget || search.work.exhausted() {
                    r.completed = false;
                    break;
                }
                let raw = &r.trials[i];
                let t = match search.visit(
                    &r,
                    raw.phase.clone(),
                    "grid-refine".into(),
                    Ok(raw.composition.clone()),
                    false,
                ) {
                    Err(DeclaredError::Budget(_)) => {
                        r.completed = false;
                        break;
                    }
                    v => v?,
                };
                r.refinements.push((i, r.trials.len()));
                r.completed &= t.evidence != "budget_exhausted";
                r.trials.push(t);
                r.trial_invocations += 1;
                if !r.completed {
                    break;
                }
            }
        }
    } else {
        let mut starts = vec![];
        for (k, p) in phases.iter().enumerate() {
            if supplied {
                let x = prepared.map_or_else(|| explicit_seed(p, z), |bank| bank.points[k].clone());
                starts.push((k, "supplied-composition".into(), x));
            } else {
                let mut seen = vec![];
                for (name, x) in seeds(&parent, p, removed, o.mode)? {
                    let w = reconstruct(p, z, &x, false);
                    if let Ok(v) = &w {
                        if seen.contains(v) {
                            continue;
                        }
                        seen.push(v.clone());
                    }
                    starts.push((k, name, w));
                }
            }
        }
        starts.sort_by_key(|(_, name, _)| name == "dominant-charge-pair-midpoint");
        for (k, name, x) in starts {
            if r.trial_invocations >= budget || search.work.exhausted() {
                r.completed = false;
                break;
            }
            let p = phases[k].clone();
            if supplied && p.support.iter().any(|i| c.removed_species().contains(i)) {
                let mut t = blank(p, name);
                t.evidence = "not_applicable".into();
                t.message = "trial outside feasible inventory".into();
                r.trials.push(t);
                continue;
            }
            r.trial_invocations += 1;
            match search.visit(&r, p, name, x, false) {
                Ok(t) => {
                    r.record_trial(t, o.mode);
                    if !r.completed {
                        break;
                    }
                }
                Err(DeclaredError::Budget(_)) => {
                    r.completed = false;
                    break;
                }
                Err(e) => return Err(e),
            }
        }
    }
    r.optimizers = search.optimizers;
    r.no_descent_in_trial_set = !supplied
        && r.completed
        && !r.trials.is_empty()
        && r.witnesses().next().is_none()
        && r.undecided().is_empty();
    r.message = if !r.completed {
        if r.witnesses().next().is_some() && o.mode == StabilitySearchMode::Fast {
            "fast search stopped at a resolved descending split".into()
        } else if r.trial_invocations >= budget {
            "trial budget exhausted".into()
        } else {
            "work budget exhausted".into()
        }
    } else if r.witnesses().next().is_some() {
        "numerically resolved descending split with estimated uncertainty".into()
    } else {
        format!(
            "no witness in the recorded trial set; unresolved trials {}; not a global stability certificate: a split outside this finite trial set is not excluded",
            r.undecided().len()
        )
    };
    Ok(r)
}

/// A vanished ionic liquid can draw a signed, charge-neutral transfer from
/// the surviving vapor only if its conserved columns span that direction.
pub(super) fn reservoir_test(
    backend: &mut dyn NlpBackend,
    original: &CompiledSystem,
    vapor: &EquilibriumResult,
    liquid: &PhaseSpec,
    removed: &[Removed],
    o: &StabilityOptions,
    work: &mut DriverLimits,
) -> Result<StabilityReport> {
    let mut r = StabilityReport {
        completed: true,
        ..Default::default()
    };
    let mut parent = Parent::new(&vapor.compiled, vapor, &mut r)?;
    let s = &vapor.compiled.phases()[0].support;
    let z = &parent.model.parameters().fixed.charge_number;
    let n = z.len();
    let b = original.b();
    let scaled = Matrix::from_fn(b.rows(), n, |i, j| b[(i, j)] / norm(b.row(i)));
    let columns = Matrix::from_fn(b.rows(), s.len(), |i, j| scaled[(i, s[j])]);
    let qr = PivotedQr::factor(&columns, lu_controls(&columns)).map_err(invalid)?;
    require(qr.rank == s.len(), "underdetermined vapor inventory")?;
    let mut transfer = Matrix::from_fn(n, n, |_, _| 0.);
    for j in 0..n {
        let x = qr.minimum_norm(&scaled.column(j)).map_err(invalid)?;
        for (&i, v) in s.iter().zip(x) {
            transfer[(i, j)] = v;
        }
    }
    let charge: Vec<_> = (0..n)
        .map(|i| {
            if liquid.support.contains(&i) {
                f64::from(z[i])
            } else {
                0.
            }
        })
        .collect();
    let mut reach = 0_f64;
    let mut inventory_error = 0_f64;
    for k in 0..b.rows() {
        let defect: Vec<_> = (0..n)
            .map(|j| dot(scaled.row(k), &transfer.column(j)) - scaled[(k, j)])
            .collect();
        let gauge = dot(&charge, &defect) / dot(&charge, &charge);
        for &i in &liquid.support {
            reach = reach.max((defect[i] - charge[i] * gauge).abs());
        }
        let f = &parent.at.phases[0];
        inventory_error = inventory_error
            .max((f.amount * dot(b.row(k), &f.composition) - original.balance()[k]).abs());
        require(
            inventory_error
                <= policy::ADDITION_MATERIAL_BALANCE.value * original.feed_total().max(1.),
            "vapor fails original inventory",
        )?;
    }
    r.present_phases[0].insert("reservoir_reachability_residual".into(), reach);
    require(
        reach <= policy::ADDITION_MATERIAL_BALANCE.value,
        "liquid outside vapor inventory span",
    )?;
    r.plane_over_rt = (0..n)
        .map(|i| dot(&transfer.column(i), &parent.mu[0]))
        .collect();
    let residual = s
        .iter()
        .map(|&i| (r.plane_over_rt[i] - parent.mu[0][i]).abs())
        .fold(0., f64::max);
    r.present_phases[0].insert("reservoir_plane_residual_over_rt".into(), residual);
    r.present_phases[0].insert("reservoir_inventory_error_mol".into(), inventory_error);
    require(
        residual <= original.inputs().policy.tolerances.row,
        "vapor reservoir plane residual",
    )?;
    parent.shift = r
        .standard_over_rt
        .iter()
        .zip(&r.plane_over_rt)
        .map(|(a, b)| a - b)
        .collect();
    parent.reservoir = Some((original, transfer));
    let mut search = Search {
        explicit_search: false,
        parent: &parent,
        backend,
        work,
        optimizers: TrialSolves::default(),
        options: o,
    };
    let mut seen = vec![];
    for (mut name, x) in seeds(&parent, liquid, removed, StabilitySearchMode::Optimize)? {
        let x = reconstruct(liquid, z, &x, false)?;
        if seen.contains(&x) {
            continue;
        }
        seen.push(x.clone());
        if name == "removed-phase" && seen.len() > 1 {
            name = "physical-mol-liquid".into();
        }
        if search.work.exhausted() || o.trial_budget.is_some_and(|b| r.trial_invocations >= b) {
            r.completed = false;
            break;
        }
        r.trial_invocations += 1;
        let t = match search.visit(&r, liquid.clone(), name, Ok(x), false) {
            Err(DeclaredError::Budget(_)) => {
                r.completed = false;
                break;
            }
            v => v?,
        };
        r.completed &= t.evidence != "budget_exhausted";
        r.trials.push(t);
        if !r.completed {
            break;
        }
    }
    r.optimizers = search.optimizers;
    r.no_descent_in_trial_set = r.completed
        && !r.trials.is_empty()
        && r.witnesses().next().is_none()
        && r.undecided().is_empty();
    r.message = if !r.completed && o.trial_budget.is_some_and(|b| r.trial_invocations >= b) {
        "trial budget exhausted".into()
    } else {
        match r.descent() {
            StabilityDescent::ResolvedDescent => "a liquid trial descends from the surviving vapor",
            StabilityDescent::NoWitness => "no descent against liquid trials in this finite search",
            StabilityDescent::Undecided => "liquid trial search unresolved",
        }
        .into()
    };
    Ok(r)
}

/// An exactly zero, stationary phase supplies the removed phase's first
/// composition and density on the outgoing chart.
pub(crate) fn removed_seed(r: &EquilibriumResult, p: usize) -> Result<StabilityTrial> {
    let at = r
        .state
        .as_ref()
        .ok_or_else(|| invalid("missing pin state"))?;
    let spec = r
        .compiled
        .phases()
        .get(p)
        .ok_or_else(|| invalid("unknown pin"))?;
    require(
        r.success && spec.amount == AmountKind::Pinned(0.) && at.phases[p].amount == 0.,
        "expected located phase pin",
    )?;
    let mut trial = blank(spec.clone(), "removed-phase".into());
    trial.composition.clone_from(&at.phases[p].composition);
    trial
        .quantities
        .insert("molar_density_mol_m3".into(), at.phases[p].volume.recip());
    Ok(trial)
}

/// Minimize once from the previous stationary composition and density.
/// The signed distance and the finite conserved-split test are independent.
pub fn minimize_stationary_trial(
    backend: &mut dyn NlpBackend,
    result: &EquilibriumResult,
    previous: &StabilityTrial,
    work: &mut DriverLimits,
) -> Result<StabilityReport> {
    if work.exhausted() {
        return Err(DeclaredError::Budget(None));
    }
    let c = &result.compiled;
    let mut report = StabilityReport::default();
    let parent = Parent::new(c, result, &mut report)?;
    let options = StabilityOptions {
        trials: Some(vec![previous.phase.clone()]),
        ..Default::default()
    };
    let mut phase = supports(c, &options)?.remove(0);
    let density = previous
        .quantities
        .get("molar_density_mol_m3")
        .copied()
        .filter(|v| positive(*v))
        .ok_or_else(|| invalid("missing stationary density"))?;
    phase.composition_guess = previous.composition.clone();
    let x = explicit_seed(&phase, &parent.model.parameters().fixed.charge_number)?;
    phase.packing_guess = Some(
        density
            * parent
                .model
                .packing_fraction_coefficient(parent.at.temperature, &x)
                .map_err(invalid)?,
    );
    let mut search = Search {
        explicit_search: true,
        parent: &parent,
        options: &options,
        backend,
        work,
        optimizers: TrialSolves::default(),
    };
    let trial = search.visit(&report, phase, "path-minimum".into(), Ok(x), false)?;
    report.completed = trial.evidence != "budget_exhausted";
    report.trial_invocations = 1;
    report.trials.push(trial);
    report.optimizers = search.optimizers;
    Ok(report)
}

#[cfg(test)]
pub(super) mod fold_tests {
    use super::*;
    use crate::{
        compile::{CompiledModel, compile_declared},
        declared::DeclaredInputs,
        driver::solve_compiled,
        nlp::PounceBackend,
    };
    use AmountKind::Free;
    use PhaseKind::{Liquid, Vapor};

    #[allow(dead_code)]
    mod gibbs {
        include!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/common/gibbs.rs"
        ));
    }

    // Take the converged methane/pentane minimum through admission with
    // and without a path. Only the critical-mode flag and volume vary.
    fn refused_migration(path: bool, critical: bool, log_shift: f64) -> (StabilityTrial, String) {
        use crate::continuation::{path_start, release_intensive};

        let mut p = gibbs::model(&[0, 0]).parameters().clone();
        p.segment_count[1] = 2.6896;
        p.sigma_constant[1] = 3.7729;
        p.dispersion_energy_over_k[1] = 231.2;
        let m = HelmholtzModel::new(p, vec![]).unwrap();
        let mut input = gibbs::inputs(&m, vec![0.7, 1. - 0.7]);
        input.specification.temperature = Intensive::Fixed(116.);
        input.specification.pressure = Intensive::Fixed(240000.);
        let c = gibbs::compile(&m, gibbs::one(2), input);
        let mut r = solve_compiled(&c).unwrap();
        assert!(r.success, "{:?}", r.failure);
        if path {
            let released = release_intensive(&c, Coordinate::Temperature).unwrap();
            let start = path_start(&released, &c, r.coordinates()).unwrap();
            r = try_solve_compiled(
                &released,
                &start,
                &mut PounceBackend,
                &mut DriverLimits::default(),
            )
            .unwrap();
            assert!(r.success, "{:?}", r.failure);
        }
        let mut report = StabilityReport::default();
        let mut a = Parent::new(&r.compiled, &r, &mut report).unwrap();
        assert_eq!(a.c.path.is_some(), path);
        if critical {
            a.critical_mode = Some(vec![1., 0.]);
        }
        let mut search = Search {
            explicit_search: true,
            parent: &a,
            backend: &mut PounceBackend,
            options: &Default::default(),
            work: &mut DriverLimits::default(),
            optimizers: Default::default(),
        };
        let mut t = blank(gibbs::phase(Vapor, Free, &[0, 1]), "near-pure-1".into());
        let seed = [0.01, 0.99];
        let (temp, pressure) = (a.at.temperature, a.at.pressure);
        let packing = |x: &[f64], kind| {
            root(&m, temp, pressure, x, kind).unwrap().molar_density
                * m.packing_fraction_coefficient(temp, x).unwrap()
        };
        let mut fallback = false;
        let (x, eta, dual, residual) = search
            .optimize(
                &mut t,
                0,
                &seed,
                packing(&seed, Vapor),
                &mut None,
                &mut fallback,
            )
            .unwrap();
        assert!(!fallback && residual <= a.c.inputs().policy.tolerances.row);
        let liquid = packing(&x, Liquid);
        let vapor = packing(&x, Vapor);
        eprintln!(
            "x={x:?}, regular liquid and vapor packing {liquid} {vapor}, residual {residual:e}"
        );
        assert!((liquid / eta).ln().abs() <= a.c.inputs().policy.tolerances.row);
        assert!((liquid / vapor).ln() > policy::DENSITY_ANCHOR_LOG_WINDOW.value);
        t.quantities.insert("optimizer_success".into(), 1.);
        t.quantities
            .insert("reconstructed_stationarity_residual".into(), residual);
        let err = search
            .admit(
                &report,
                &mut t,
                TrialPoint {
                    composition: x,
                    packing: eta * (-log_shift).exp(),
                    dual: Some(dual),
                    sole_start: None,
                    path_fallback: false,
                },
                false,
            )
            .unwrap_err();
        (t, format!("{err:?}"))
    }

    #[test]
    fn critical_migration_keeps_split_evidence_but_refuses_distinct_witness() {
        let (t, cause) = refused_migration(true, true, 0.);
        assert!(
            t.split_checks
                .iter()
                .any(|q| q["delta_g_over_rt"] < -q["error_estimate_over_rt"]),
            "{cause}"
        );
        assert!(
            cause.contains("trial migrated to a distinct cold density root")
                && cause.contains("log displacement"),
            "{cause}"
        );
        assert!(!t.resolved_descent);
        assert_eq!(t.evidence, "unresolved");
        assert_eq!(t.disposition, TrialDisposition::Distinct);
        let mut report = StabilityReport::default();
        report.record_trial(t, StabilitySearchMode::Full);
        assert_eq!(report.witnesses().count(), 0);
        assert_eq!(report.undecided(), [0]);
        assert_eq!(report.descent(), StabilityDescent::Undecided);
    }

    #[test]
    fn noncritical_path_refuses_distinct_migration() {
        let (_, cause) = refused_migration(true, false, 0.);
        assert!(
            cause.contains("trial stationary point left the cold density root"),
            "{cause}"
        );
    }

    #[test]
    fn off_root_volume_still_fails_the_binary_row_check() {
        // Between the row and coincidence distances, away from a critical copy.
        for path in [false, true] {
            let (_, cause) = refused_migration(path, false, 1e-8);
            assert!(
                cause.contains("trial stationary point left the cold density root"),
                "{cause}"
            );
        }
    }

    #[test]
    fn unresolved_reason_precedence() {
        let mut report = StabilityReport::default();
        for (cause, message) in [(" cause ", "ignored"), (" ", " message "), ("", " ")] {
            let mut t = blank(gibbs::phase(Liquid, Free, &[0, 1]), "seed".into());
            t.diagnostic_cause = cause.into();
            t.message = message.into();
            t.evidence = " evidence ".into();
            report.trials.push(t);
        }
        assert_eq!(
            report.unresolved_reasons(),
            [
                ("cause".into(), 1),
                ("message".into(), 1),
                ("evidence".into(), 1)
            ]
            .into()
        );
    }

    // The two-liquid control from stability_global_certified gives a
    // regular cold root and a descending direction away from the parent.
    pub(crate) fn parent() -> EquilibriumResult {
        let mut p = gibbs::model(&[0, 0]).parameters().clone();
        p.k_ij[1] = 0.5;
        p.k_ij[2] = 0.5;
        let m = HelmholtzModel::new(p, vec![]).unwrap();
        let mut a = gibbs::inputs(&m, vec![1., 1.]);
        a.specification.temperature = Intensive::Fixed(135.);
        solve_compiled(&gibbs::compile(&m, gibbs::one(2), a)).unwrap()
    }

    pub(crate) fn point(a: &Parent<'_>) -> TpdPoint {
        let f = &a.at.phases[0];
        let plane = TangentPlane::from_feed(
            a.model,
            a.at.temperature,
            a.at.pressure,
            Liquid,
            &f.composition,
            Liquid,
        )
        .unwrap();
        let p = plane.evaluate(&[0.95, 0.05]).unwrap();
        assert!(p.tpd < 0.);
        p
    }

    #[test]
    fn lowest_finite_negative_point_prefers_latest_tie() {
        let r = parent();
        let a = Parent::new(&r.compiled, &r, &mut Default::default()).unwrap();
        let select = |first, last| {
            let mut old = point(&a);
            old.tpd = first;
            let mut end = point(&a);
            end.tpd = last;
            end.density *= 2.;
            let d = old.density;
            super::super::TpdSearch {
                lowest: Some(old),
                point: Some(end),
                ..Default::default()
            }
            .retained()
            .map(|p| p.density / d)
        };
        assert_eq!(select(0., 1.), None);
        assert_eq!(select(f64::NEG_INFINITY, f64::NAN), None);
        assert_eq!(select(-2., -1.), Some(1.));
        assert_eq!(select(-1., -2.), Some(2.));
        assert_eq!(select(-1., -1.), Some(2.));
    }

    #[test]
    fn retained_admission_rechecks_root_packing_split_and_deadline() {
        let r = parent();
        let mut report = StabilityReport {
            completed: true,
            ..Default::default()
        };
        let a = Parent::new(&r.compiled, &r, &mut report).unwrap();
        let mut search = Search {
            explicit_search: true,
            parent: &a,
            backend: &mut PounceBackend,
            options: &Default::default(),
            work: &mut DriverLimits::default(),
            optimizers: Default::default(),
        };
        let trial = || blank(r.compiled.phases()[0].clone(), "test".into());
        let mut t = trial();
        t.quantities.insert("clamped_0".into(), 0.);
        search.verify_retained(&report, &mut t, point(&a)).unwrap();
        assert!(retained(&t) && !t.quantities.contains_key("clamped_0"));
        let eta = t.quantities["packing_fraction"];
        for (scale, cause) in [
            (
                1.01 * a.c.inputs().policy.packing_ceiling / eta,
                "trial outside packing domain",
            ),
            (
                (-2. * policy::DENSITY_ANCHOR_LOG_WINDOW.value).exp(),
                "trial outside pressure-root window",
            ),
        ] {
            let mut p = point(&a);
            p.density *= scale;
            let mut t = trial();
            t.quantities.insert("optimizer_success".into(), 1.);
            search.verify_retained(&report, &mut t, p).unwrap();
            assert!(t.message.contains(cause), "{}", t.message);
            assert_eq!(t.evidence, "unresolved");
            assert_eq!(t.quantities["optimizer_success"], 1.);
            assert!(!t.resolved_descent && !retained(&t));
            report.trials.push(t);
        }
        // Alter only the before-split energy. Slope still resolves, but
        // every finite extensive comparison must now increase G.
        *report.present_phases[0].get_mut("g_over_rt").unwrap() -= 10.;
        let mut failed = trial();
        search
            .admit(
                &report,
                &mut failed,
                TrialPoint {
                    composition: t.composition,
                    packing: eta,
                    dual: None,
                    sole_start: None,
                    path_fallback: false,
                },
                false,
            )
            .unwrap();
        assert_eq!(failed.split_checks.len(), 9);
        assert!(
            failed
                .split_checks
                .iter()
                .all(|q| q["delta_g_over_rt"] > 0.)
        );
        let mut t = trial();
        search.verify_retained(&report, &mut t, point(&a)).unwrap();
        assert!(
            t.message
                .contains("no resolved decrease in 9 finite splits"),
            "{}",
            t.message
        );
        assert_eq!(t.evidence, "unresolved");
        report.trials.push(t);
        assert_eq!(report.undecided(), [0, 1, 2]);
        assert_eq!(report.descent(), StabilityDescent::Undecided);

        // Expire immediately after the pre-verification budget check.
        search.work.deadline = Some(std::time::Instant::now());
        let mut t = trial();
        search.check_retained(&report, &mut t, point(&a)).unwrap();
        report.record_trial(t, StabilitySearchMode::Full);
        assert_eq!(report.trials[3].evidence, "budget_exhausted");
        assert!(!report.completed);

        // Fast mode must not retain Case 17's negative [0.5, 0.5] seed when scheduled directly,
        // whereas Full mode retains and verifies the exact same seed.
        let mut p17 = gibbs::model(&[0, 0]).parameters().clone();
        p17.segment_count = vec![2.0729, 5.6877];
        p17.sigma_constant = vec![2.7852, 3.9143];
        p17.dispersion_energy_over_k = vec![169.21, 249.78];
        std::sync::Arc::make_mut(&mut p17.fixed).molar_mass_kg_per_mol = vec![0.04401, 0.184365];
        let m17 = HelmholtzModel::new(p17, vec![]).unwrap();
        let mut a17 = gibbs::inputs(&m17, vec![0.8, 0.2]);
        a17.specification.temperature = Intensive::Fixed(120.);
        a17.specification.pressure = Intensive::Fixed(200e6);
        let r17 = solve_compiled(&gibbs::compile(
            &m17,
            DeclaredTopology::new(gibbs::phase(Vapor, Free, &[0, 1]), vec![]).unwrap(),
            a17,
        ))
        .unwrap();
        let liquid = phase(Liquid, vec![0, 1], "L");
        let seed = [(liquid.clone(), vec![0.5, 0.5])];
        let fast = run(
            &mut PounceBackend,
            &r17.compiled,
            &r17,
            &StabilityOptions {
                mode: StabilitySearchMode::Fast,
                trials: Some(vec![liquid.clone()]),
                trial_budget: Some(1),
                ..Default::default()
            },
            &mut DriverLimits::default(),
            Some(&seed),
            None,
        )
        .unwrap();
        assert_eq!(fast.trials.len(), 1);
        assert_eq!(fast.trials[0].seed, "removed-phase");
        assert!(!fast.trials[0].resolved_descent);
        assert_eq!(fast.trials[0].evidence, "unresolved");
        assert!(!retained(&fast.trials[0]));
        assert!(
            !fast.trials[0]
                .quantities
                .contains_key("retained_tpd_over_rt")
        );

        let full = run(
            &mut PounceBackend,
            &r17.compiled,
            &r17,
            &StabilityOptions {
                mode: StabilitySearchMode::Full,
                trials: Some(vec![liquid]),
                trial_budget: Some(1),
                ..Default::default()
            },
            &mut DriverLimits::default(),
            Some(&seed),
            None,
        )
        .unwrap();
        assert_eq!(full.trials.len(), 1);
        assert_eq!(full.trials[0].seed, "removed-phase");
        assert!(full.trials[0].resolved_descent && retained(&full.trials[0]));
    }
}

#[cfg(test)]
#[path = "path_tests.rs"]
mod path_tests;
