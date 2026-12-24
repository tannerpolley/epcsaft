//! One declared neutral stationary trial on a frozen pressure-chart plane.
//! Its sign concerns only this support and basin, never global stability.
use super::tpd::{TangentPlane, TpdError};
use crate::{
    math::{MathError, Matrix},
    problem::PhaseKind,
    sensitivity::{EquilibratedFactor, SensitivityError, admission::policy_for},
};
use epcsaft_core::{
    Failure,
    numerical_policy::{
        EQUILIBRIUM_ACTION_FORWARD_ERROR, EQUILIBRIUM_ROW_RESIDUAL, PHASE_COINCIDENCE_DISTANCE,
    },
};
use epcsaft_props::{
    HelmholtzModel,
    actions::{
        PressureActionDirection as Direction, PropertyActionBatch, PropertyActionStatus as Status,
        PropertyObservable::LogFugacityCoefficient, classify_action_failure,
    },
    density::{DensityBranch, DensityRoot, reported_density_branch},
};
use std::sync::{Arc, OnceLock};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MarginRefusal {
    InvalidSupport,
    ChargedTrialSupport,
    InvalidInput,
    ParentSupportAbsent,
    ParentDensityUnavailable,
    ParentBranchMismatch,
    TrialDensityUnavailable,
    TrialSupportLost,
    TrialUnconverged,
    TrialBranchMismatch,
    ReturnedToParent,
    TrialSaddle,
    InactiveSupport,
    SupportChange,
    IonicInsertion,
    AssociationSingular,
    AssociationIllConditioned,
    AssociationResidual,
    PressureSingular,
    EnergyOrderUnavailable,
    Nonfinite,
    PropertyUnavailable,
    RankDeficient,
    IllConditioned,
    LinearSolveResidual,
}
use MarginRefusal::*;

impl MarginRefusal {
    pub fn status(self) -> &'static str {
        match self {
            InvalidSupport => "invalid_support",
            ChargedTrialSupport => "charged_trial_support",
            InvalidInput => "invalid_input",
            ParentSupportAbsent => "parent_support_absent",
            ParentDensityUnavailable => "parent_density_unavailable",
            ParentBranchMismatch => "parent_branch_mismatch",
            TrialDensityUnavailable => "trial_density_unavailable",
            TrialSupportLost => "trial_support_lost",
            TrialUnconverged => "trial_unconverged",
            TrialBranchMismatch => "trial_branch_mismatch",
            ReturnedToParent => "returned_to_parent",
            TrialSaddle => "trial_saddle",
            InactiveSupport => "inactive_support",
            SupportChange => "support_change",
            IonicInsertion => "ionic_insertion",
            AssociationSingular => "association_singular",
            AssociationIllConditioned => "association_ill_conditioned",
            AssociationResidual => "association_residual",
            PressureSingular => "pressure_singular",
            EnergyOrderUnavailable => "energy_order_unavailable",
            Nonfinite => "nonfinite",
            PropertyUnavailable => "property_unavailable",
            RankDeficient => "rank_deficient",
            IllConditioned => "ill_conditioned",
            LinearSolveResidual => "linear_solve_residual",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MarginPhase {
    Parent,
    Trial,
    None,
}
use MarginPhase::{Parent, Trial};

#[derive(Clone, Debug)]
pub struct MarginError {
    pub refusal: MarginRefusal,
    pub phase: MarginPhase,
    pub cause: String,
}
type Result<T> = std::result::Result<T, MarginError>;

impl MarginError {
    pub fn new(refusal: MarginRefusal, phase: MarginPhase, cause: impl Into<String>) -> Self {
        Self {
            refusal,
            phase,
            cause: cause.into(),
        }
    }
    pub fn message(&self, selector: usize) -> String {
        let phase = match self.phase {
            Parent => "parent",
            Trial => "trial",
            MarginPhase::None => "none",
        };
        format!(
            "epcsaft_phase_margin:{}:{selector}:{phase}: {}",
            self.refusal.status(),
            self.cause
        )
    }
    fn property(status: Status, phase: MarginPhase, cause: impl Into<String>) -> Self {
        let refusal = match status {
            Status::SupportChange => SupportChange,
            Status::IonicInsertion => IonicInsertion,
            Status::AssociationSingular => AssociationSingular,
            Status::AssociationIllConditioned => AssociationIllConditioned,
            Status::AssociationResidual => AssociationResidual,
            Status::DensityUnavailable if phase == Parent => ParentDensityUnavailable,
            Status::DensityUnavailable => TrialDensityUnavailable,
            Status::PressureSingular => PressureSingular,
            Status::EnergyOrderUnavailable => EnergyOrderUnavailable,
            Status::Nonfinite => Nonfinite,
            Status::Available
            | Status::MissingThermochemistry
            | Status::OutsideInterval
            | Status::ThermalBoundary
            | Status::CentralPropertyUnavailable
            | Status::MissingMolarMass
            | Status::UnlikeEnergyRoot => PropertyUnavailable,
        };
        Self::new(refusal, phase, cause)
    }
    fn model(e: Failure, phase: MarginPhase) -> Self {
        let cause = e.to_string();
        Self::property(classify_action_failure(e), phase, cause)
    }
}
impl From<TpdError> for MarginError {
    fn from(e: TpdError) -> Self {
        let refusal = match e {
            TpdError::Model(f) => return Self::model(f, Trial),
            TpdError::Density(d) => {
                return Self::new(TrialDensityUnavailable, Trial, d.to_string());
            }
            TpdError::NonFinite => Nonfinite,
            TpdError::InvalidAmounts => TrialSupportLost,
            TpdError::InvalidPlane => PropertyUnavailable,
            TpdError::ChargedSupport => ChargedTrialSupport,
            TpdError::Budget => TrialUnconverged,
        };
        Self::new(refusal, Trial, format!("{e:?}"))
    }
}
impl From<SensitivityError> for MarginError {
    fn from(e: SensitivityError) -> Self {
        use SensitivityError as S;
        let refusal = match e {
            S::RankDeficient { .. } | S::Math(MathError::Singular) => RankDeficient,
            S::IllConditioned { .. } => IllConditioned,
            S::BackwardErrorExceeded(_) | S::Math(MathError::Residual) => LinearSolveResidual,
            S::Overflow | S::Math(MathError::NonFinite) => Nonfinite,
            S::HigherOrder { cause, .. } => return (*cause).into(),
            S::Dimension
            | S::InvalidInput
            | S::ClampDependent(_)
            | S::ClampedSolventRatio { .. }
            | S::Math(
                MathError::Dimension
                | MathError::InvalidInput
                | MathError::IterationLimit
                | MathError::NotPositiveDefinite,
            ) => InvalidInput,
        };
        Self::new(refusal, MarginPhase::None, format!("{e:?}"))
    }
}

#[derive(Debug)]
struct Center {
    phase: MarginPhase,
    x: Vec<f64>,
    root: DensityRoot,
}
impl Center {
    fn new(chart: &Chart, phase: MarginPhase, kind: PhaseKind, x: Vec<f64>) -> Result<Self> {
        let branch = match kind {
            PhaseKind::Liquid => DensityBranch::Liquid,
            PhaseKind::Vapor => DensityBranch::Vapor,
        };
        let root = chart
            .model
            .pressure_center(chart.t, chart.p, &x, branch, None)
            .map_err(|e| MarginError::property(Status::DensityUnavailable, phase, e.to_string()))?;
        if !root.regular() {
            return Err(MarginError::property(
                Status::DensityUnavailable,
                phase,
                format!("irregular density root: {:?}", root.convergence),
            ));
        }
        Ok(Self { phase, x, root })
    }
    fn check_branch(&self) -> Result<()> {
        let returned = reported_density_branch(self.root.density_side());
        let requested = self.root.requested_branch;
        if returned != DensityBranch::Unspecified && returned != requested {
            return Err(MarginError::new(
                if self.phase == Parent {
                    ParentBranchMismatch
                } else {
                    TrialBranchMismatch
                },
                self.phase,
                format!("requested={requested:?}, returned={returned:?}"),
            ));
        }
        Ok(())
    }
}

#[derive(Debug)]
struct Chart {
    model: HelmholtzModel,
    t: f64,
    p: f64,
    support: Vec<usize>,
}

impl Chart {
    fn rows(&self, center: &Center, batch: &PropertyActionBatch, value: bool) -> Result<Vec<f64>> {
        self.support
            .iter()
            .map(|&i| {
                let row = &batch.results[i];
                let v = if value { row.value } else { row.action };
                if row.status != Status::Available || v.is_none() {
                    return Err(MarginError::property(
                        row.status,
                        center.phase,
                        format!(
                            "ln phi[{i}]: {:?} {}",
                            row.status,
                            row.diagnostic.unwrap_or(&batch.density_message)
                        ),
                    ));
                }
                let v = v.unwrap();
                if !v.is_finite() {
                    return Err(MarginError::new(
                        Nonfinite,
                        center.phase,
                        format!("ln phi[{i}]"),
                    ));
                }
                Ok(v)
            })
            .collect()
    }
    fn phi(&self, center: &Center, directions: &[Direction]) -> Result<Vec<f64>> {
        let batch = self
            .model
            .pressure_actions_at_root(
                self.t,
                self.p,
                &center.x,
                &[LogFugacityCoefficient],
                directions,
                &center.root,
            )
            .map_err(|e| MarginError::model(e, center.phase))?;
        self.rows(center, &batch, directions.is_empty())
    }
    fn first(&self, center: &Center, directions: &[Direction]) -> Result<Vec<Vec<f64>>> {
        self.model
            .pressure_first_actions_at_root(
                self.t,
                self.p,
                &center.x,
                &[LogFugacityCoefficient],
                directions,
                &center.root,
            )
            .map_err(|e| MarginError::model(e, center.phase))?
            .iter()
            .map(|b| self.rows(center, b, false))
            .collect()
    }
}

/// Components in the original model order. The chart uses normalized,
/// charge-balanced compositions. Raw weight curvature belongs to the caller.
#[derive(Debug)]
pub struct PhaseMargin {
    chart: Chart,
    parent: Center,
    trial: Center,
    tau: f64,
    border: OnceLock<Result<Arc<Border>>>,
}
impl PhaseMargin {
    /// Validate a declaration before inspecting any pressure-chart inputs.
    pub fn trial_seed(
        model: &HelmholtzModel,
        support: &[usize],
        start: &[f64],
    ) -> Result<Vec<f64>> {
        let charges = &model.parameters().fixed.charge_number;
        let mut seed = vec![0.; charges.len()];
        if support.is_empty()
            || support.len() != start.len()
            || !start.iter().sum::<f64>().is_finite()
        {
            return Err(MarginError::new(
                InvalidSupport,
                Trial,
                "invalid support or start size/total",
            ));
        }
        for (&i, &a) in support.iter().zip(start) {
            if i >= seed.len() || seed[i] != 0. || a <= 0. || !a.is_finite() {
                return Err(MarginError::new(
                    InvalidSupport,
                    Trial,
                    format!("invalid support or amount at component {i}"),
                ));
            }
            seed[i] = a;
        }
        if support.iter().any(|&i| charges[i] != 0) {
            return Err(MarginError::new(
                ChargedTrialSupport,
                Trial,
                "trial support contains ions",
            ));
        }
        Ok(seed)
    }

    /// Positive starting amounts in the order of the declared neutral support.
    #[allow(clippy::too_many_arguments)]
    pub fn evaluate(
        model: &HelmholtzModel,
        t: f64,
        p: f64,
        x: &[f64],
        parent: PhaseKind,
        trial: PhaseKind,
        support: &[usize],
        start: &[f64],
    ) -> Result<Self> {
        let seed = Self::trial_seed(model, support, start)?;
        if !t.is_finite() || !p.is_finite() || t <= 0. || p <= 0. {
            return Err(MarginError::new(
                InvalidInput,
                MarginPhase::None,
                "expected positive finite T and P",
            ));
        }
        model
            .validate_electroneutrality(x)
            .map_err(|e| MarginError::new(InvalidInput, Parent, e.to_string()))?;
        if let Some(i) = support.iter().find(|&&i| x[i] == 0.) {
            return Err(MarginError::new(
                ParentSupportAbsent,
                Parent,
                format!("zero parent fraction at component {i}"),
            ));
        }
        let chart = Chart {
            model: model.clone(),
            t,
            p,
            support: support.to_vec(),
        };
        let parent = Center::new(&chart, Parent, parent, x.to_vec())?;
        parent.check_branch()?;
        let mut d = vec![f64::NEG_INFINITY; x.len()];
        for (&i, phi) in support.iter().zip(chart.phi(&parent, &[])?) {
            d[i] = x[i].ln() + phi;
        }
        let plane = TangentPlane {
            model,
            temperature: t,
            pressure: p,
            kind: trial,
            d,
        };
        let minimum = plane.minimize_margin(&seed)?;
        let point = minimum.point;
        let mut residual = point.residual();
        let trial = Center::new(&chart, Trial, trial, point.x)?;
        if support.iter().any(|&i| trial.x[i] <= 0.) {
            return Err(MarginError::new(
                TrialSupportLost,
                Trial,
                "normalized trial lost a component",
            ));
        }
        let mut tau = 0.;
        for (&i, phi) in support.iter().zip(chart.phi(&trial, &[])?) {
            tau += trial.x[i] * (trial.x[i].ln() + phi - plane.d[i]);
            residual = residual.max((point.w[i].ln() + phi - plane.d[i]).abs());
        }
        if residual > EQUILIBRIUM_ROW_RESIDUAL.value {
            return Err(MarginError::new(
                TrialUnconverged,
                Trial,
                format!(
                    "stationarity residual {residual:e}, first factor error {:?}",
                    minimum.first_factor_error
                ),
            ));
        }
        trial.check_branch()?;
        let distance = (trial.root.molar_density / parent.root.molar_density)
            .ln()
            .abs();
        let distance = trial
            .x
            .iter()
            .zip(x)
            .fold(distance, |d, (w, x)| d.max((w - x).abs()));
        if distance <= PHASE_COINCIDENCE_DISTANCE.value {
            return Err(MarginError::new(
                ReturnedToParent,
                Trial,
                format!("parent distance {distance:e}"),
            ));
        }
        if minimum.saddle {
            return Err(MarginError::new(TrialSaddle, Trial, "NotPositiveDefinite"));
        }
        Ok(Self {
            chart,
            parent,
            trial,
            tau,
            border: OnceLock::new(),
        })
    }
    pub fn tau(&self) -> f64 {
        self.tau
    }
    pub fn composition(&self) -> &[f64] {
        &self.trial.x
    }
    pub fn value(&self, selector: usize) -> Result<f64> {
        if selector == 0 {
            return Ok(self.tau);
        }
        if !self.chart.support.contains(&(selector - 1)) {
            return Err(MarginError::new(
                InactiveSupport,
                Trial,
                format!("component {} outside declared support", selector - 1),
            ));
        }
        Ok(self.trial.x[selector - 1])
    }
}

#[derive(Debug)]
struct Border {
    j: Matrix,
    factor: EquilibratedFactor,
    eta_floor: f64,
    weights: Vec<f64>,
}
#[derive(Debug)]
struct Response {
    tau: f64,
    shift: Vec<f64>,
    dw: Vec<f64>,
    bordered_tau: f64,
}
impl Border {
    fn new(weights: Vec<f64>, j: Matrix) -> Result<Self> {
        let m = weights.len();
        let matrix = Matrix::from_fn(m + 1, m + 1, |i, k| match (i == m, k == m) {
            (true, true) => 0.,
            (true, false) => weights[k],
            (false, true) => -1.,
            (false, false) => f64::from(i == k) + j[(i, k)] * weights[k],
        });
        let factor = EquilibratedFactor::new(&matrix, policy_for(m + 1))?;
        let mut defect = 0_f64;
        for k in 0..m {
            let mut sum = 0.;
            for i in 0..m {
                sum += weights[i] * j[(i, k)];
                defect =
                    defect.max((weights[i] * weights[k]).sqrt() * (j[(i, k)] - j[(k, i)]).abs());
            }
            defect = defect.max(sum.abs());
        }
        let eta_floor =
            ((m + 1) as f64 * f64::EPSILON).max(defect / factor.diagnostics().matrix_norm);
        Ok(Self {
            j,
            factor,
            eta_floor,
            weights,
        })
    }
    // Both orders have the same system: (E, w y) or (F, w c).
    fn solve(&self, delta: &[f64], weighted: &[f64]) -> Result<Response> {
        let m = self.weights.len();
        let mut rhs = Vec::with_capacity(m + 1);
        let mut tau = 0.;
        for (i, &d) in delta.iter().enumerate() {
            rhs.push(-d - (0..m).map(|k| self.j[(i, k)] * weighted[k]).sum::<f64>());
            tau += self.weights[i] * d - weighted[i];
        }
        rhs.push(-weighted.iter().sum::<f64>());
        let sol = self.factor.solve(&rhs)?;
        let condition = self
            .factor
            .diagnostics()
            .condition
            .expect("full-rank solve");
        const FORWARD_FACTOR: f64 = 2.;
        let eta = self.eta_floor.max(sol.diagnostics.backward_error);
        if FORWARD_FACTOR * condition * eta > EQUILIBRIUM_ACTION_FORWARD_ERROR.value {
            return Err(MarginError::new(
                IllConditioned,
                MarginPhase::None,
                format!("condition={condition:e}, eta={eta:e}"),
            ));
        }
        let mut shift = sol.value;
        let bordered_tau = shift.pop().unwrap();
        let dw = if m == 1 {
            vec![0.]
        } else {
            (0..m)
                .map(|i| self.weights[i].mul_add(shift[i], weighted[i]))
                .collect()
        };
        if !tau.is_finite() || dw.iter().any(|v| !v.is_finite()) {
            return Err(MarginError::new(
                Nonfinite,
                MarginPhase::None,
                "nonfinite margin action",
            ));
        }
        Ok(Response {
            tau,
            shift,
            dw,
            bordered_tau,
        })
    }
}

/// Directional response of the dimensionless margin and normalized trial.
#[derive(Debug)]
pub struct MarginAction {
    pub tau: f64,
    pub composition: Vec<f64>,
    /// Independent linear-system estimate for comparison with the envelope.
    pub bordered_tau: f64,
}

#[derive(Debug)]
pub struct MarginFirst {
    action: MarginAction,
    border: Arc<Border>,
    parent: Direction,
    k: Vec<f64>,
    wy: Vec<f64>,
}

impl MarginFirst {
    pub fn action(&self) -> &MarginAction {
        &self.action
    }
}

impl PhaseMargin {
    fn border(&self) -> Result<&Arc<Border>> {
        self.border
            .get_or_init(|| {
                let s = &self.chart.support;
                let w = &self.trial.x;
                let j = if s.len() == 1 {
                    Matrix::from_fn(1, 1, |_, _| 0.)
                } else {
                    let directions = s
                        .iter()
                        .map(|&i| {
                            let mut composition = w.iter().map(|x| -x).collect::<Vec<_>>();
                            composition[i] += 1.;
                            Direction {
                                composition,
                                ..Default::default()
                            }
                        })
                        .collect::<Vec<_>>();
                    let columns = self.chart.first(&self.trial, &directions)?;
                    Matrix::from_fn(s.len(), s.len(), |i, k| columns[k][i])
                };
                Border::new(s.iter().map(|&i| w[i]).collect(), j).map(Arc::new)
            })
            .as_ref()
            .map_err(Clone::clone)
    }
    fn unpack(&self, response: &Response) -> MarginAction {
        let mut composition = vec![0.; self.trial.x.len()];
        for (&i, &v) in self.chart.support.iter().zip(&response.dw) {
            composition[i] = v;
        }
        MarginAction {
            tau: response.tau,
            composition,
            bordered_tau: response.bordered_tau,
        }
    }
    /// Straight-line pressure-chart direction. Keep the result for mixed pairs.
    pub fn first(&self, a: &Direction) -> Result<MarginFirst> {
        let parent = self.chart.first(&self.parent, std::slice::from_ref(a))?;
        let fixed = Direction {
            composition: vec![0.; self.trial.x.len()],
            ..a.clone()
        };
        let trial = self.chart.first(&self.trial, &[fixed])?;
        let delta = difference(&trial[0], &parent[0]);
        let wy = self
            .chart
            .support
            .iter()
            .map(|&i| self.trial.x[i] / self.parent.x[i] * a.composition[i])
            .collect::<Vec<_>>();
        let border = self.border()?;
        let response = border.solve(&delta, &wy)?;
        Ok(MarginFirst {
            action: self.unpack(&response),
            border: Arc::clone(border),
            parent: a.clone(),
            k: response.shift,
            wy,
        })
    }

    /// Mixed action using two first actions from this same point.
    pub fn second(&self, a: &MarginFirst, b: &MarginFirst) -> Result<MarginAction> {
        let border = self.border()?;
        if !Arc::ptr_eq(border, &a.border) || !Arc::ptr_eq(border, &b.border) {
            return Err(MarginError::new(
                InvalidInput,
                MarginPhase::None,
                "first actions belong to a different margin point",
            ));
        }
        let parent = self
            .chart
            .phi(&self.parent, &[a.parent.clone(), b.parent.clone()])?;
        let composite = |d: &MarginFirst| Direction {
            composition: d.action.composition.clone(),
            ..d.parent.clone()
        };
        let trial = self.chart.phi(&self.trial, &[composite(a), composite(b)])?;
        // w c = k_a w_b + (w y_a) k_b avoids subtracting two O(x^-2) terms.
        let wc = self
            .chart
            .support
            .iter()
            .enumerate()
            .map(|(j, &i)| a.k[j] * b.action.composition[i] + a.wy[j] * b.k[j])
            .collect::<Vec<_>>();
        Ok(self.unpack(&border.solve(&difference(&trial, &parent), &wc)?))
    }
}

fn difference(trial: &[f64], parent: &[f64]) -> Vec<f64> {
    trial.iter().zip(parent).map(|(t, p)| t - p).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn regular_solution_near_spinodal() {
        // g^E/RT = 2 u (1-u); tangent stiffness 1-4u(1-u) is
        // strictly positive but too small to qualify actions.
        let u = 0.5 + 3e-6;
        let w = vec![u, 1. - u];
        let v = [1. - u, -u];
        let j = Matrix::from_fn(2, 2, |i, k| -4. * v[i] * v[k]);
        let border = Border::new(w, j).unwrap();
        let e = border.solve(&[1., 0.], &[0., 0.]).unwrap_err();
        eprintln!("regular solution {e:?}");
        assert_eq!(e.refusal, IllConditioned);
    }

    #[test]
    fn property_and_linear_refusals() {
        for (cause, status) in [
            ("AssociationSingular", AssociationSingular),
            ("AssociationIllConditioned", AssociationIllConditioned),
            ("association_action_residual: site 2", AssociationResidual),
            ("SupportChange", SupportChange),
            ("IonicInsertion", IonicInsertion),
            ("EnergyOrderUnavailable", EnergyOrderUnavailable),
            ("UnlikeEnergyRoot", PropertyUnavailable),
            ("unknown", PropertyUnavailable),
        ] {
            let e = MarginError::from(TpdError::Model(Failure::Unavailable {
                order: 0,
                cause: cause.into(),
            }));
            assert_eq!(e.refusal, status);
            assert!(e.message(2).ends_with(cause));
        }
        let e = MarginError::property(Status::PressureSingular, Parent, "vanishing pressure slope");
        assert_eq!(
            e.message(0),
            "epcsaft_phase_margin:pressure_singular:0:parent: vanishing pressure slope"
        );
        for status in [
            Status::MissingThermochemistry,
            Status::MissingMolarMass,
            Status::ThermalBoundary,
            Status::OutsideInterval,
        ] {
            assert_eq!(
                MarginError::property(status, Parent, "missing").refusal,
                PropertyUnavailable
            );
        }
        let failed = MarginError::from(TpdError::Model(Failure::Arithmetic("overflow")));
        assert_eq!(failed.refusal, Nonfinite);
        use SensitivityError as S;
        for (error, expected) in [
            (S::RankDeficient { rank: 1 }, RankDeficient),
            (S::Math(MathError::Singular), RankDeficient),
            (S::IllConditioned { condition: 1e12 }, IllConditioned),
            (
                S::BackwardErrorExceeded(crate::sensitivity::SolveDiagnostics {
                    residual: vec![1.],
                    backward_error: 1.,
                }),
                LinearSolveResidual,
            ),
            (S::Math(MathError::Residual), LinearSolveResidual),
            (S::Math(MathError::NonFinite), Nonfinite),
            (S::Overflow, Nonfinite),
        ] {
            assert_eq!(MarginError::from(error).refusal, expected);
        }
    }
}
