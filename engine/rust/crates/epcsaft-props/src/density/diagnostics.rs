//! Bounded diagnostics preserve the declared mesh independently of adaptive
//! samples. Unavailable cells never connect neighboring pressure brackets.
use super::search::{Crossing, DENSE, Isotherm, SECONDARY, nodes};
use super::*;
use epcsaft_core::convergence::Stop;
use epcsaft_eos::{State, energy};
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum DensityEvaluationOrder {
    Gradient,
    #[default]
    PressureSlope,
    Hessian,
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum DensityBranchScreening {
    #[default]
    Unclassified,
    Eligible,
    ScreenedSecondary,
    MechanicallyUnstable,
    Unresolved,
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum DensityDiagnosticCoverage {
    #[default]
    Incomplete,
    Complete,
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum DensitySpinodalSentinel {
    #[default]
    OutsideDeclaredGrid,
    NoSecondaryPairSampled,
    SecondaryPairResolved,
    Unresolved,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DensityLoopKind {
    Primary,
    Secondary,
}
#[derive(Clone, Debug)]
pub struct DensityLoopPair {
    pub downward_fold: usize,
    pub upward_fold: usize,
    pub kind: DensityLoopKind,
}
#[derive(Clone, Debug)]
pub struct DensityDiagnosticBracket {
    pub lower: f64,
    pub upper: f64,
    pub lower_residual: f64,
    pub upper_residual: f64,
}
#[derive(Clone, Debug)]
pub struct DensityDiagnosticPoint {
    pub molar_density: f64,
    pub lower: f64,
    pub upper: f64,
    pub packing_fraction: f64,
    pub pressure: f64,
    pub pressure_density_derivative: f64,
    pub residual: f64,
    pub mechanical_sign: i8,
    pub linked: bool,
    pub declared: bool,
    pub cause: String,
    pub stop: String,
    pub slope_sign_below: i8,
    pub slope_sign_above: i8,
    pub pressure_density_curvature: f64,
    pub screening: DensityBranchScreening,
    pub screening_cause: String,
}
impl Default for DensityDiagnosticPoint {
    fn default() -> Self {
        Self {
            molar_density: 0.,
            lower: 0.,
            upper: 0.,
            packing_fraction: f64::NAN,
            pressure: f64::NAN,
            pressure_density_derivative: f64::NAN,
            residual: f64::NAN,
            mechanical_sign: 0,
            linked: false,
            declared: true,
            cause: String::new(),
            stop: String::new(),
            slope_sign_below: 0,
            slope_sign_above: 0,
            pressure_density_curvature: f64::NAN,
            screening: Default::default(),
            screening_cause: String::new(),
        }
    }
}
#[derive(Clone, Debug)]
pub struct DensityDiagnosticRequest {
    pub nodes: Vec<f64>,
    pub density_tolerance: f64,
    pub log_tolerance: f64,
    pub finite_upper: f64,
    pub max_evaluations: usize,
    pub max_seconds: Option<f64>,
    pub finite_anchor: Option<f64>,
    pub refine: bool,
    pub adaptive: bool,
    pub evaluation_order: DensityEvaluationOrder,
}
impl Default for DensityDiagnosticRequest {
    fn default() -> Self {
        Self {
            nodes: vec![],
            density_tolerance: policy::DENSITY_DIAGNOSTIC_ABSOLUTE_WIDTH.value,
            log_tolerance: policy::DENSITY_DIAGNOSTIC_LOG_WIDTH.value,
            finite_upper: 0.,
            max_evaluations: policy::DENSITY_DIAGNOSTIC_MAX_EVALUATIONS.value as usize,
            max_seconds: Some(policy::DENSITY_DIAGNOSTIC_MAX_SECONDS.value),
            finite_anchor: None,
            refine: true,
            adaptive: true,
            evaluation_order: Default::default(),
        }
    }
}
#[derive(Clone, Debug, Default)]
pub struct DensityDiagnostics {
    pub solver_options: SolverOptions,
    pub samples: Vec<DensityDiagnosticPoint>,
    pub pressure_roots: Vec<DensityDiagnosticPoint>,
    pub spinodals: Vec<DensityDiagnosticPoint>,
    pub declared_brackets: Vec<DensityDiagnosticBracket>,
    pub unresolved: Vec<DensityDiagnosticPoint>,
    pub finite_domain: Option<DensityDiagnosticPoint>,
    pub evaluation_order: DensityEvaluationOrder,
    pub geometric_cap: f64,
    pub declared_crossings: usize,
    pub evaluations: usize,
    pub stop: String,
    pub first_numerical_failure: Option<Convergence>,
    pub high_density_spinodals: Vec<usize>,
    pub loop_pairs: Vec<DensityLoopPair>,
    pub coverage: DensityDiagnosticCoverage,
    pub sentinel: DensitySpinodalSentinel,
    pub screening_cause: String,
}
fn diagnostic_cause(e: &Failure) -> String {
    match e {
        Failure::Convergence(c) if budget(e) => c.cause.clone(),
        _ => e.to_string(),
    }
}
fn budget(e: &Failure) -> bool {
    matches!(e,Failure::Convergence(c) if c.stop==Stop::BudgetExhausted&&c.criterion.is_none())
}
impl Isotherm<'_> {
    pub(super) fn row(
        &self,
        p: Sample,
        lower: f64,
        upper: f64,
        fold: bool,
    ) -> DensityDiagnosticPoint {
        DensityDiagnosticPoint {
            molar_density: p.rho,
            lower,
            upper,
            packing_fraction: p.rho * self.domain.packing_coefficient,
            pressure: p.pressure,
            pressure_density_derivative: p.slope,
            pressure_density_curvature: p.curvature,
            residual: if fold {
                p.slope / self.rt
            } else {
                p.gap(self.target)
            },
            mechanical_sign: if fold { 0 } else { sign(p.slope) },
            ..Default::default()
        }
    }
    fn publish(&mut self, a: Sample, b: Sample, fold: bool) -> Result<Crossing, Failure> {
        let q = self
            .crossing(a, b, fold, self.request.refine, true)
            .inspect_err(|e| {
                let mut row = self.row(a, a.rho, b.rho, fold);
                row.stop = "unresolved_bracket".into();
                row.cause = diagnostic_cause(e);
                self.report.unresolved.push(row)
            })?;
        let mut row = self.row(q.best, q.lo.rho, q.hi.rho, fold);
        row.stop = if row.residual == 0. {
            "exact_numerical_zero"
        } else {
            "bracket_tolerance"
        }
        .into();
        if fold {
            row.slope_sign_below = sign(a.slope);
            row.slope_sign_above = sign(b.slope);
            self.report.spinodals.push(row)
        } else {
            self.report.pressure_roots.push(row)
        }
        Ok(q)
    }
    fn sign_cross(&mut self, a: Sample, b: Sample) -> Result<(), Failure> {
        if sign(a.gap(self.target)) * sign(b.gap(self.target)) < 0 {
            self.publish(a, b, false)?;
        }
        Ok(())
    }
    fn diagnostic_cell(&mut self, a: Sample, b: Sample) -> Result<(), Failure> {
        self.polar(a.rho, b.rho).inspect_err(|e| {
            self.report.unresolved.push(DensityDiagnosticPoint {
                lower: a.rho,
                upper: b.rho,
                cause: diagnostic_cause(e),
                stop: "unresolved_bracket".into(),
                ..Default::default()
            })
        })?;
        if a.slope * b.slope < 0. {
            let q = self.publish(a, b, true)?;
            if self.request.refine && self.request.adaptive {
                self.sign_cross(a, q.best)?;
                return self.sign_cross(q.best, b);
            }
        }
        self.sign_cross(a, b)
    }
    fn diagnostic_scan(&mut self, grid: &[f64]) -> Result<(), Failure> {
        let mut last: Option<Sample> = None;
        for &r in grid {
            let q = match self.at(r) {
                Ok(q) => q,
                Err(e) if budget(&e) => return Err(e),
                Err(e) => {
                    self.report.samples.push(DensityDiagnosticPoint {
                        molar_density: r,
                        lower: r,
                        upper: r,
                        cause: e.to_string(),
                        ..Default::default()
                    });
                    last = None;
                    continue;
                }
            };
            let mut row = self.row(q, r, r, false);
            if let Some(a) = last
                && !self.p.contact_distance_angstrom.is_empty()
                && !self
                    .domain
                    .intervals
                    .iter()
                    .any(|d| d.contains(a.rho) && d.contains(r))
            {
                self.report.unresolved.push(DensityDiagnosticPoint {
                    lower: a.rho,
                    upper: r,
                    cause: "disconnected ion-pair domain".into(),
                    stop: "unavailable_cell".into(),
                    ..Default::default()
                });
                last = None
            }
            row.linked = last.is_some();
            self.report.samples.push(row);
            if let Some(a) = last
                && sign(a.gap(self.target)) * sign(q.gap(self.target)) < 0
            {
                self.report
                    .declared_brackets
                    .push(DensityDiagnosticBracket {
                        lower: a.rho,
                        upper: r,
                        lower_residual: a.gap(self.target),
                        upper_residual: q.gap(self.target),
                    })
            }
            if q.slope == 0. {
                self.publish(q, q, true)?;
            }
            if q.gap(self.target) == 0. {
                self.publish(q, q, false)?;
            }
            if let Some(a) = last {
                self.diagnostic_cell(a, q)?
            }
            last = Some(q)
        }
        if self.request.adaptive {
            let mut minima: [Option<(f64, f64, f64)>; 2] = [None, None];
            for v in self.report.samples.windows(3) {
                let s = v[1].pressure_density_derivative;
                let slot = &mut minima[usize::from(v[1].packing_fraction >= DENSE[0])];
                if v[1].linked
                    && v[2].linked
                    && s > 0.
                    && s <= v[0]
                        .pressure_density_derivative
                        .min(v[2].pressure_density_derivative)
                    && slot.is_none_or(|(prior, _, _)| s < prior)
                {
                    *slot = Some((s, v[0].molar_density, v[2].molar_density))
                }
            }
            for (_, lo, hi) in minima.into_iter().flatten() {
                let a = self.at(lo)?;
                let b = self.at(hi)?;
                if a.curvature < 0.
                    && b.curvature > 0.
                    && let Some(m) = self.reversal(a, b, false, true).inspect_err(|e| {
                        self.report.unresolved.push(DensityDiagnosticPoint {
                            lower: lo,
                            upper: hi,
                            cause: diagnostic_cause(e),
                            stop: "unresolved_slope_search".into(),
                            ..Default::default()
                        })
                    })?
                {
                    self.diagnostic_cell(a, m)?;
                    self.diagnostic_cell(m, b)?
                }
            }
        }
        Ok(())
    }
    fn finite_at(&mut self, r: f64) -> Result<(), Failure> {
        if r >= self.domain.geometric_cap {
            return Err(Failure::Domain("geometric domain exit".into()));
        }
        if self.request.evaluation_order == DensityEvaluationOrder::PressureSlope {
            return self.at(r).map(|_| ());
        }
        self.charge()?;
        let axes: Vec<_> = [self.t, 1. / r]
            .into_iter()
            .chain(self.x.iter().copied())
            .collect();
        let p2 = constants(self.p);
        let p4 = constants(self.p);
        for i in 0..axes.len() {
            let e = |k: usize| f64::from(i == k);
            if self.request.evaluation_order == DensityEvaluationOrder::Gradient {
                let v: Vec<_> = axes
                    .iter()
                    .enumerate()
                    .map(|(k, &v)| Jet::seed(v, &[e(k)]))
                    .collect();
                self.ws.gradient.association.request_sweep(&p2.fixed, false);
                energy(
                    &State::new(v[0], v[1], v[2..].to_vec()),
                    &p2,
                    &mut self.ws.gradient,
                )?;
            } else {
                for j in 0..=i {
                    let v: Vec<_> = axes
                        .iter()
                        .enumerate()
                        .map(|(k, &v)| Jet::seed(v, &[e(k), f64::from(k == j)]))
                        .collect();
                    self.ws.hessian.association.request_sweep(&p4.fixed, false);
                    energy(
                        &State::new(v[0], v[1], v[2..].to_vec()),
                        &p4,
                        &mut self.ws.hessian,
                    )?;
                }
            }
        }
        Ok(())
    }
    fn finite_domain(&mut self, mut lo: f64) -> Result<(), Failure> {
        self.finite_at(lo)?;
        let upper = self.request.finite_upper.min(self.domain.geometric_cap);
        let mut hi = lo;
        let mut cause = String::new();
        while lo < upper {
            hi = (2. * lo).min(upper);
            match self.finite_at(hi) {
                Ok(()) => lo = hi,
                Err(e) if budget(&e) => return Err(e),
                Err(e) => {
                    cause = e.to_string();
                    break;
                }
            }
        }
        while lo < hi {
            let m = mid(lo, hi);
            if m == lo || m == hi {
                break;
            }
            match self.finite_at(m) {
                Ok(()) => lo = m,
                Err(e) if budget(&e) => return Err(e),
                Err(e) => {
                    cause = e.to_string();
                    hi = m
                }
            }
        }
        self.report.finite_domain = Some(DensityDiagnosticPoint {
            lower: lo,
            molar_density: lo,
            upper: hi,
            stop: if cause.is_empty() {
                "declared_interval_finite"
            } else {
                "finite_to_unavailable"
            }
            .into(),
            cause,
            ..Default::default()
        });
        Ok(())
    }
}

impl DensityDiagnostics {
    fn screen(&mut self) {
        use DensityDiagnosticCoverage::*;
        use DensitySpinodalSentinel::*;
        self.spinodals
            .sort_by(|a, b| a.molar_density.total_cmp(&b.molar_density));
        let failed = |lo, hi| {
            self.samples
                .iter()
                .any(|s| !s.cause.is_empty() && s.molar_density >= lo && s.molar_density <= hi)
                || self
                    .unresolved
                    .iter()
                    .any(|s| s.upper >= lo && s.lower <= hi)
        };
        let mut previous: Option<usize> = None;
        let mut secondary = None;
        for i in 0..self.spinodals.len() {
            let up = &mut self.spinodals[i];
            if up.pressure_density_derivative == 0.
                && up.slope_sign_below == 0
                && up.slope_sign_above == 0
                && let Some(v) = self.samples.windows(3).find(|v| {
                    v[1].declared
                        && v[1].linked
                        && v[2].linked
                        && v[1].molar_density == up.molar_density
                })
            {
                up.slope_sign_below = v[0].mechanical_sign;
                up.slope_sign_above = v[2].mechanical_sign
            }
            if up.packing_fraction >= DENSE[0] {
                self.high_density_spinodals.push(i)
            }
            if i == 0 {
                continue;
            }
            let (down, up) = (&self.spinodals[i - 1], &self.spinodals[i]);
            if (
                down.slope_sign_below,
                down.slope_sign_above,
                up.slope_sign_below,
                up.slope_sign_above,
            ) != (1, -1, -1, 1)
                || down.upper >= up.lower
                || failed(down.lower, up.upper)
            {
                continue;
            }
            let kind = if previous.is_none() && down.packing_fraction < DENSE[0] {
                DensityLoopKind::Primary
            } else if previous.is_some_and(|j| !failed(self.spinodals[j].upper, down.lower))
                && down.packing_fraction >= DENSE[0]
            {
                secondary.get_or_insert(up.molar_density);
                DensityLoopKind::Secondary
            } else {
                continue;
            };
            self.loop_pairs.push(DensityLoopPair {
                downward_fold: i - 1,
                upward_fold: i,
                kind,
            });
            previous = Some(i)
        }
        if failed(0., f64::MAX) {
            self.coverage = Incomplete
        }
        self.sentinel = if secondary.is_some() {
            self.screening_cause = SECONDARY.into();
            SecondaryPairResolved
        } else if !self.high_density_spinodals.is_empty() || self.coverage == Incomplete {
            self.coverage = Incomplete;
            self.screening_cause = "declared scan has unpaired folds or unavailable cells".into();
            Unresolved
        } else if self
            .samples
            .iter()
            .any(|s| s.packing_fraction >= DENSE[0] && s.cause.is_empty())
        {
            NoSecondaryPairSampled
        } else {
            OutsideDeclaredGrid
        };
        for q in &mut self.pressure_roots {
            q.screening = if q.mechanical_sign < 0 {
                DensityBranchScreening::MechanicallyUnstable
            } else if q.mechanical_sign == 0 {
                q.screening_cause = "pressure crossing with zero measured slope".into();
                DensityBranchScreening::Unresolved
            } else if secondary.is_some_and(|r| q.molar_density > r) {
                q.screening_cause = SECONDARY.into();
                DensityBranchScreening::ScreenedSecondary
            } else if self.sentinel == Unresolved {
                q.screening_cause = self.screening_cause.clone();
                DensityBranchScreening::Unresolved
            } else {
                DensityBranchScreening::Eligible
            }
        }
    }
}
pub fn density_diagnostics(
    p: &Parameters,
    options: &SolverOptions,
    t: f64,
    target: f64,
    x: &[f64],
    request: &DensityDiagnosticRequest,
    ws: &mut DensityWorkspace,
) -> Result<DensityDiagnostics, Failure> {
    let mut iso = Isotherm::new(p, options, t, target, x, ws)?;
    let cap = iso.domain.geometric_cap;
    let default;
    let grid = if request.nodes.is_empty() {
        default = nodes(
            policy::DENSITY_DIAGNOSTIC_LOWER.value,
            iso.domain.offered.upper,
            policy::DENSITY_DIAGNOSTIC_NODES.value as usize - 1,
        );
        &default
    } else {
        &request.nodes
    };
    if !positive(request.density_tolerance)
        || !positive(request.log_tolerance)
        || request.max_seconds.is_some_and(|v| !positive(v))
        || request.max_evaluations == 0
        || grid.len() < 2
        || grid.iter().any(|&v| !positive(v) || v >= cap)
        || grid.windows(2).any(|v| v[1] <= v[0])
        || request.finite_anchor.is_some_and(|r| {
            !positive(r)
                || r >= cap
                || !request.finite_upper.is_finite()
                || request.finite_upper <= r
        })
    {
        return Err(Failure::Declaration(
            "invalid density diagnostic inputs or budget".into(),
            None,
        ));
    }
    iso.request = request.clone();
    iso.report.solver_options = options.clone();
    iso.report.geometric_cap = cap;
    iso.report.evaluation_order = request.evaluation_order;
    let result = iso.diagnostic_scan(grid).and_then(|()| {
        if let Some(lo) = request.finite_anchor {
            iso.finite_domain(lo)
        } else {
            Ok(())
        }
    });
    let mut report = iso.report;
    report.stop = match result {
        Err(e) => diagnostic_cause(&e),
        Ok(()) => {
            report.coverage = DensityDiagnosticCoverage::Complete;
            if report
                .spinodals
                .iter()
                .any(|q| (q.pressure - target).abs() <= iso.tol * q.molar_density * iso.rt)
            {
                "unresolved_tangent_pressure_root"
            } else if report.pressure_roots.is_empty() {
                "no_sampled_crossing"
            } else {
                "resolved_crossings"
            }
            .into()
        }
    };
    report.first_numerical_failure = iso.first;
    report.evaluations = iso.ws.evaluations;
    report.declared_crossings = report.declared_brackets.len();
    report.screen();
    Ok(report)
}
