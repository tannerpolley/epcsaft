//! Keller continuation on the complete defining system, including duals.
use super::*;
use crate::{
    declared::{AffineLever, Section},
    math::PivotedQr,
};
use Coordinate::*;
const WINDOW: f64 = p::DENSITY_ANCHOR_LOG_WINDOW.value;

#[derive(Debug, Clone)]
pub struct ArclengthRequest {
    pub options: ContinuationOptions,
    pub maximum_step: f64,
    pub resolution: f64,
    pub max_refinements: usize,
    pub initial_axis: Coordinate,
    pub sign: f64,
    /// Bounds also set the physical metric. Lever widths come from their declarations.
    pub temperature: [f64; 2],
    pub pressure: [f64; 2],
    pub target: Option<(Coordinate, f64)>,
    /// A pinned neutral VLE envelope may straddle its critical point.
    pub straddle: bool,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Operation {
    Seed,
    Step,
    Bound,
    Target,
    Locate,
    CriticalSeed,
    Critical,
    Tangent,
    Curvature,
    Search,
    Trial,
    Boundary,
    Handoff,
    Indicator,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Record {
    Accepted(usize),
    Rejected(usize),
    Auxiliary(usize),
    Critical(usize),
}
#[derive(Debug)]
pub struct ArcAttempt {
    pub operation: Operation,
    pub seed: Vec<f64>,
    pub coordinate: f64,
    /// Links to all classified residuals, numerical cause and driver attempts.
    pub result: Option<Record>,
    pub status: Option<Status>,
    pub scaled_residual: Option<f64>,
    pub failure: Option<DeclaredError>,
    pub work: Work,
    /// Linear factorizations performed by the continuation layer.
    pub factorizations: usize,
    pub searches: usize,
    pub trials: usize,
    /// Unmonitored fluid paths never enumerate solid subsets.
    pub subsets: usize,
    pub rank: Option<usize>,
    pub condition: Option<f64>,
    pub active_bounds: Vec<Coordinate>,
}
#[derive(Clone, Debug)]
pub struct ArcTangent {
    pub direction: Vec<f64>,
    pub metric: Vec<f64>,
    pub pivot: Option<Coordinate>,
    pub rank: usize,
    pub backward_error: f64,
    /// First-order component errors from the equilibrated solve.
    pub uncertainty: Vec<f64>,
    pub(crate) density: Vec<f64>,
    pub(crate) jac: Vec<f64>,
}
#[derive(Clone, Debug, PartialEq)]
pub enum ArcLimit {
    Driver(WorkLimit),
    Steps,
    Retries,
    Refinements,
    Searches,
    Trials,
    Branches,
    Subsets,
}
#[derive(Default)]
pub struct ArcEvidence {
    pub distance: Vec<f64>,
    pub tangents: Vec<ArcTangent>,
    pub turns: Vec<TurningPoint>,
    pub auxiliary: Vec<EquilibriumResult>,
    pub log: Vec<ArcAttempt>,
    pub exhausted: Option<ArcLimit>,
    pub bracket: Option<[Record; 2]>,
    pub kernel: Vec<Vec<f64>>,
    /// Only a corrected point with two independent kernel directions.
    pub branch_point: Option<Record>,
    pub lost_minimum: Option<Record>,
    pub unlocated: bool,
}
impl ContinuationResult {
    pub fn result(&self, r: Record) -> &EquilibriumResult {
        match r {
            Record::Accepted(i) => &self.states[i],
            Record::Rejected(i) => &self.rejected[i],
            Record::Auxiliary(i) => &self.arc.auxiliary[i],
            Record::Critical(i) => &self.critical_points[i],
        }
    }
}

fn axis(n: usize, j: usize, value: f64, scale: f64) -> Section {
    let mut eq = Section {
        normal: vec![0.; n],
        origin: vec![0.; n],
    };
    eq.normal[j] = 1. / scale;
    eq.origin[j] = value;
    eq
}
/// Release a fixed intensive, retaining its original value as the seed section.
pub fn release_intensive(c: &CompiledSystem, col: Coordinate) -> Result<CompiledSystem> {
    let v = match col {
        Temperature => c.seed_temperature(),
        Pressure => c.seed_pressure(),
        _ => return Err(refused("expected intensive")),
    };
    c.path_cell(
        vec![],
        &[col],
        vec![],
        axis(
            c.layout().unknown_count() + 1,
            c.layout().primal_size(),
            v,
            v,
        ),
    )
}
/// Build a straight segment from compatible physical declarations. Parameter
/// paths remain exclusive to natural continuation.
pub fn straight_cell(
    a: &CompiledSystem,
    b: &CompiledSystem,
    parameters: &[f64],
) -> Result<CompiledSystem> {
    require(
        parameters.is_empty()
            && !a.augmented()
            && !b.augmented()
            && a.path.is_none()
            && b.path.is_none()
            && !matches!(
                a.condition(),
                Some(Condition::Spinodal { .. } | Condition::Envelope { .. })
            ),
        "invalid arclength endpoints",
    )?;
    if let (Some(x), Some(y)) = (
        &a.inputs().prescribed_liquid_composition,
        &b.inputs().prescribed_liquid_composition,
    ) {
        let mut right = b.inputs().clone();
        right.prescribed_liquid_composition = Some(x.clone());
        require(
            compatible(a, b)
                && &right == a.inputs()
                && matches!((a.model().helmholtz(), b.model().helmholtz()), (Some(l), Some(r))
                    if l.parameters() == r.parameters()
                    && l.solver_options() == r.solver_options()
                    && l.active_parameters() == r.active_parameters()),
            "different prescribed declarations",
        )?;
        return a.path_cell(
            vec![AffineLever {
                direction: y.iter().zip(x).map(|(y, x)| y - x).collect(),
                bounds: [0., 1.],
                composition: true,
            }],
            &[],
            vec![],
            axis(
                a.layout().unknown_count() + 1,
                a.layout().primal_size(),
                0.,
                1.,
            ),
        );
    }
    let (_, d) = interpolate(a, b, 1., parameters)?;
    let levers = vec![AffineLever {
        direction: d[2..2 + a.n_feed().len()].to_vec(),
        bounds: [0., 1.],
        composition: false,
    }];
    let q = a.layout().primal_size();
    let changed: Vec<_> = [
        (Temperature, a.seed_temperature(), d[0]),
        (Pressure, a.seed_pressure(), d[1]),
    ]
    .into_iter()
    .filter(|v| v.2 != 0.)
    .collect();
    let n = a.layout().unknown_count() + 1 + changed.len();
    let release: Vec<_> = changed.iter().map(|t| t.0).collect();
    let ties = changed
        .iter()
        .enumerate()
        .map(|(i, &(_, v, delta))| {
            let mut tie = axis(n, q + 1 + i, v, v);
            tie.normal[q] = -delta / v;
            tie
        })
        .collect();
    let mut c = a.path_cell(levers, &release, ties, axis(n, q, 0., 1.))?;
    c.path.as_mut().unwrap().targets = a
        .inputs()
        .specification
        .targets
        .iter()
        .map(|&(k, _)| (k, d[rows::target_control(a, k)]))
        .collect();
    Ok(c)
}
/// Map an admitted physical state or a boundary start by coordinate identity.
pub fn path_start(c: &CompiledSystem, source: &CompiledSystem, y: &[f64]) -> Result<StartPoint> {
    require(
        c.path.is_some()
            && y.len() == source.layout().unknown_count()
            && c.phases().len() == source.phases().len()
            && c.phases().iter().zip(source.phases()).all(|(a, b)| {
                a.kind == b.kind
                    && a.name == b.name
                    && a.support == b.support
                    && (a.amount == b.amount
                        || matches!((a.amount,b.amount),
                        (AmountKind::Free, AmountKind::Pinned(x)) if x>0.))
            }),
        "incompatible path seed",
    )?;
    let mut point = vec![];
    for &col in c.layout().columns() {
        point.push(match source.layout().column(col).and_then(|j| y.get(j)) {
            Some(&x) => x,
            None => match col {
                Temperature => source.seed_temperature(),
                Pressure => source.seed_pressure(),
                Lever(_) => 0.,
                Amount(i) => match source.phases()[i].amount {
                    AmountKind::Pinned(x) => x,
                    _ => return Err(refused("missing amount")),
                },
                MoietyDual(_) | ChargeDual(_) => 0.,
                _ => return Err(refused("missing path seed coordinate")),
            },
        });
    }
    Ok(StartPoint::coordinates(point))
}

impl ArclengthRequest {
    pub(crate) fn bounds(&self, c: &CompiledSystem, col: Coordinate) -> Option<[f64; 2]> {
        match col {
            Temperature => Some(self.temperature),
            Pressure => Some(self.pressure),
            Lever(i) => Some(c.path.as_ref()?.levers.get(i)?.bounds),
            // Ternary levers independently bound x1 and x2. The remaining
            // edge is a physical log-x3 section of the inventory phase.
            LogMoleFraction {
                phase: 0,
                species: 2,
            } if c.rank() == 3 => {
                let floor = c.path.as_ref()?.composition_floor?;
                Some([floor.ln(), (1. - 2. * floor).ln()])
            }
            _ => None,
        }
    }
    /// First control bound or requested section along this predictor.
    pub(crate) fn step_limit(
        &self,
        c: &CompiledSystem,
        at: &PhasePoint,
        t: &ArcTangent,
        step: f64,
    ) -> (f64, Option<(usize, f64, Operation)>) {
        let l = c.layout();
        let mut h = step;
        let mut hit = None;
        for (i, &col) in l.columns().iter().enumerate() {
            if let Some([lo, hi]) = self.bounds(c, col) {
                let d = t.direction[i];
                let bound = if d > 0. { hi } else { lo };
                let delta = (bound - at.point[i]) / d;
                // A corrected seed can already lie on the outgoing section.
                // Do not request a zero-progress corrector there.
                if d.abs() > t.uncertainty[i]
                    && (bound - at.point[i]).abs() <= c.inputs().policy.tolerances.row * (hi - lo)
                {
                    return (0., Some((i, bound, Operation::Bound)));
                }
                if delta > 0. && delta <= h {
                    h = delta;
                    hit = Some((i, bound, Operation::Bound));
                }
                if let Some((axis, value)) = self.target
                    && axis == col
                {
                    let gap = (value - at.point[i]) / d;
                    if (value - at.point[i]).abs() <= c.inputs().policy.tolerances.row * (hi - lo) {
                        continue;
                    }
                    if gap > 0. && gap <= h {
                        h = gap;
                        hit = Some((i, value, Operation::Target));
                    }
                }
            }
        }
        (h, hit)
    }
    /// First section crossed by the corrected chord, including curved
    /// overshoots missed by the predictor.
    pub(crate) fn crossing(
        &self,
        c: &CompiledSystem,
        at: &PhasePoint,
        pt: &PhasePoint,
    ) -> Option<(f64, usize, f64, Operation)> {
        let mut crossing = None;
        for (i, &col) in c.layout().columns().iter().enumerate() {
            if let Some([lo, hi]) = self.bounds(c, col) {
                let mut consider = |value: f64, kind| {
                    let delta = pt.point[i] - at.point[i];
                    let f = (value - at.point[i]) / delta;
                    if (value - at.point[i]).abs() > c.inputs().policy.tolerances.row * (hi - lo)
                        && f > 0.
                        && f <= 1.
                        && crossing.is_none_or(|(prior, _, _, _)| f <= prior)
                    {
                        crossing = Some((f, i, value, kind));
                    }
                };
                consider(lo, Operation::Bound);
                consider(hi, Operation::Bound);
                if let Some((axis, value)) = self.target
                    && axis == col
                {
                    consider(value, Operation::Target);
                }
            }
        }
        crossing
    }
    pub fn metric(&self, c: &CompiledSystem, at: &PhasePoint) -> Vec<f64> {
        c.layout()
            .columns()
            .iter()
            .map(|&col| match col {
                LogMoleFraction { .. } | LogRelativeAmount(_) | LogDensity(_) | LogPacking(_) => 1.,
                Amount(_) | SolidAmount(_) => at.feed_total.powi(-2),
                _ => self.bounds(c, col).map_or(0., |[l, h]| (h - l).powi(-2)),
            })
            .collect()
    }
}
pub(crate) fn border(t: &ArcTangent) -> Vec<f64> {
    t.direction
        .iter()
        .zip(&t.metric)
        .map(|(x, w)| x * w)
        .collect()
}
pub(crate) fn project(x: &[f64], origin: &[f64], b: &[f64]) -> f64 {
    x.iter()
        .zip(origin)
        .zip(b)
        .map(|((x, y), v)| (x - y) * v)
        .sum()
}
pub(crate) fn kernel(jac: &[f64], n: usize) -> Result<Vec<Vec<f64>>> {
    let mut scale = vec![0_f64; n];
    for row in jac.chunks_exact(n) {
        for (s, x) in scale.iter_mut().zip(row) {
            *s = s.max(x.abs())
        }
    }
    for s in &mut scale {
        if *s > 0. { *s = 1. / *s } else { *s = 1. }
    }
    let mut a = Matrix::from_fn(n, n - 1, |i, j| jac[j * n + i] * scale[i]);
    for j in 0..n - 1 {
        let norm = a.column(j).iter().map(|x| x.abs()).fold(0., f64::max);
        if norm > 0. {
            for i in 0..n {
                a[(i, j)] /= norm;
            }
        }
    }
    let qr = PivotedQr::factor(&a, lu_controls(&a)).map_err(refused)?;
    Ok((qr.rank..n)
        .map(|j| (0..n).map(|i| scale[i] * qr.q[(i, j)]).collect())
        .collect())
}

pub(crate) struct Run<'a> {
    pub b: &'a mut dyn NlpBackend,
    pub w: &'a mut DriverLimits,
    pub o: &'a ArclengthRequest,
    pub out: ContinuationResult,
}
impl Run<'_> {
    pub fn check(&mut self) -> Result<()> {
        if self.w.exhausted() {
            self.out.arc.exhausted = Some(ArcLimit::Driver(self.w.work_limit()));
            return Err(DeclaredError::Budget(None));
        }
        Ok(())
    }
    pub fn charge(&mut self, hessian: bool) -> Result<()> {
        self.check()?;
        self.w.charge(Work {
            evaluations: 1,
            hessian_calls: usize::from(hessian),
            ..Default::default()
        });
        Ok(())
    }
    pub fn log(&mut self, op: Operation, q: f64, seed: Vec<f64>, before: Work) -> &mut ArcAttempt {
        let w = self.w.budget_spent();
        self.out.arc.log.push(ArcAttempt {
            operation: op,
            coordinate: q,
            seed,
            result: None,
            status: None,
            scaled_residual: None,
            failure: None,
            rank: None,
            condition: None,
            active_bounds: vec![],
            factorizations: 0,
            searches: 0,
            trials: 0,
            subsets: 0,
            work: Work {
                attempts: w.attempts - before.attempts,
                iterations: w.iterations - before.iterations,
                evaluations: w.evaluations - before.evaluations,
                hessian_calls: w.hessian_calls - before.hessian_calls,
            },
        });
        self.out.arc.log.last_mut().unwrap()
    }
    pub fn correct(
        &mut self,
        c: &CompiledSystem,
        start: &StartPoint,
        op: Operation,
        q: f64,
    ) -> Result<EquilibriumResult> {
        self.check()?;
        let before = self.w.budget_spent();
        // A critical section changes only the border of the previous cell.
        // A zero multiplier on that row is invariant under its rotation.
        let predicted;
        let start = if matches!(op, Operation::Step | Operation::Bound | Operation::Target)
            && matches!(c.condition(), Some(Condition::Critical { .. }))
            && let Some(prev) = self.out.states.last()
            && admitted(prev)
            && compatible(&prev.compiled, c)
            && let (Some(old), Some(new)) = (&prev.compiled.path, &c.path)
            && old.levers == new.levers
            && let Some(d) = prev.warm_start().warm
            && d.z_l.len() == c.layout().optimizer_size()
            && d.z_u.len() == d.z_l.len()
            && d.lambda.len() == c.layout().constraint_rows().count()
            && c.layout()
                .section_row()
                .is_some_and(|j| d.lambda.get(j) == Some(&0.))
        {
            predicted = StartPoint {
                warm: Some(d),
                ..start.clone()
            };
            &predicted
        } else {
            start
        };
        let mut result = correct(self.b, c, start, self.w);
        if let Ok(r) = &mut result
            && r.success
            && r.null_mode.is_some()
            && let Some(last) = self.out.states.last()
            && let Some(j) = last.compiled.layout().column(Coordinate::Mode(0))
            && let Err(e) =
                crate::driver::orient_result(r, Some(&last.coordinates()[j..j + c.rank()]))
        {
            r.success = false;
            r.failure = Some(e);
        }
        self.out.attempts += 1;
        let log = self.log(op, q, start.coordinates.clone(), before);
        log.failure = match &result {
            Ok(r) => r.failure.clone().or_else(|| r.first_failure.clone()),
            Err(e) => Some(e.clone()),
        };
        if let Ok(r) = &result {
            log.status = r.optimizer_outcome.as_ref().map(|s| s.status);
            log.scaled_residual = r.state.as_ref().map(|_| r.residual_norm);
            for report in [&r.recovery_stability, &r.vanished_phase_stability]
                .into_iter()
                .flatten()
            {
                log.searches += 1;
                log.trials += report.trial_invocations;
            }
        }
        if let Ok(r) = &result
            && let Some(at) = &r.state
        {
            let mut bounds = vec![];
            for (&col, &x) in c.layout().columns().iter().zip(&at.point) {
                if let Some([l, h]) = self.o.bounds(c, col)
                    && (x <= l || x >= h)
                {
                    bounds.push(col)
                }
            }
            self.out.arc.log.last_mut().unwrap().active_bounds = bounds;
        }
        result
    }
    pub fn reject(&mut self, q: f64, result: Result<EquilibriumResult>) -> Result<Stop> {
        let Some(log) = self.out.arc.log.last_mut() else {
            return self.out.reject(q, result);
        };
        if let Ok(r) = &result {
            log.failure = r.failure.clone().or_else(|| log.failure.clone());
            log.result = Some(Record::Rejected(self.out.rejected.len()));
        }
        let needs_reason = result.is_ok() && log.failure.is_none();
        let stop = self.out.reject(q, result)?;
        if needs_reason {
            self.out.arc.log.last_mut().unwrap().failure = Some(refused(stop));
        }
        // A corrector may reach its own iteration cap with driver work left.
        // Keep its Budget failure in the attempt and allow a smaller step.
        if stop == Stop::BudgetExhausted && !self.w.exhausted() {
            self.out.cause = Some(Stop::Stalled);
            return Ok(Stop::Stalled);
        }
        Ok(stop)
    }
    // Only the bordered solve or its rank analysis can establish this cause.
    pub(super) fn jacobian<T>(&mut self, result: Result<T>) -> Result<T> {
        result.inspect_err(|_| self.out.cause = Some(Stop::SingularJacobian))
    }
    pub fn tangent(
        &mut self,
        r: &EquilibriumResult,
        old: Option<&ArcTangent>,
    ) -> Result<ArcTangent> {
        self.tangent_at(&r.compiled, point(r), old)
    }
    pub(crate) fn tangent_at(
        &mut self,
        c: &CompiledSystem,
        at: &PhasePoint,
        old: Option<&ArcTangent>,
    ) -> Result<ArcTangent> {
        let n = at.point.len();
        let before = self.w.budget_spent();
        self.charge(false)?;
        let q = at.point[c.layout().column(self.o.initial_axis).unwrap()];
        let id = self.out.arc.log.last().and_then(|l| l.result);
        self.log(Operation::Tangent, q, at.point.clone(), before)
            .result = id;
        let mut jac = rows::jacobian_at(c, at, false)?;
        let row = c.layout().section_row().unwrap();
        jac.drain(row * n..(row + 1) * n);
        let metric = self.o.metric(c, at);
        let normal = if let Some(t) = old {
            t.direction
                .iter()
                .zip(&metric)
                .map(|(v, w)| v * w)
                .collect()
        } else {
            let mut b = vec![0.; n];
            b[c.layout().column(self.o.initial_axis).unwrap()] = self.o.sign;
            b
        };
        let mut rhs = vec![0.; n];
        rhs[n - 1] = 1.;
        let mut pivot = None;
        let mut square = jac.clone();
        square.extend_from_slice(&normal);
        self.out.arc.log.last_mut().unwrap().factorizations = 1;
        let mut factor = self.jacobian(factor_linear(square, n))?;
        self.out.arc.log.last_mut().unwrap().condition = factor.diagnostics().condition;
        let mut v = match factor.solve(&rhs).map_err(refused) {
            Ok(v) => v.value,
            Err(e) => {
                self.out.arc.log.last_mut().unwrap().factorizations += 1;
                let mut basis = self.jacobian(kernel(&jac, n))?;
                self.out.arc.log.last_mut().unwrap().rank = Some(n - basis.len());
                if basis.len() != 1 || old.is_some() || factor.diagnostics().rank == n {
                    if basis.len() == 2
                        && self.out.arc.bracket.is_some()
                        && matches!(id, Some(Record::Auxiliary(_)))
                    {
                        self.out.arc.branch_point = id;
                    }
                    self.out.arc.kernel = basis;
                    self.out.cause = Some(Stop::SingularJacobian);
                    return Err(e);
                }
                let v = basis.remove(0);
                let i = (0..n)
                    .max_by(|&i, &j| {
                        (v[i].abs() * metric[i].sqrt()).total_cmp(&(v[j].abs() * metric[j].sqrt()))
                    })
                    .unwrap();
                pivot = Some(c.layout().columns()[i]);
                require(
                    positive(v[i].abs() * metric[i].sqrt()),
                    "zero physical tangent",
                )?;
                // Refine the QR direction with a nonsingular border. Its
                // conditioning, unlike that of the original singular border,
                // gives a meaningful componentwise error estimate.
                let mut matrix = jac.clone();
                matrix.resize(n * n, 0.);
                matrix[(n - 1) * n + i] = self.o.sign;
                self.out.arc.log.last_mut().unwrap().factorizations += 1;
                factor = self.jacobian(factor_linear(matrix, n))?;
                self.out.arc.log.last_mut().unwrap().condition = factor.diagnostics().condition;
                self.jacobian(factor.solve(&rhs).map_err(refused))?.value
            }
        };
        let length = v
            .iter()
            .zip(&metric)
            .map(|(x, w)| x * x * w)
            .sum::<f64>()
            .sqrt();
        require(positive(length), "zero physical tangent")?;
        for x in &mut v {
            *x /= length;
        }
        require(pivot.is_some() || dot(&v, &normal) > 0., "reversed tangent")?;
        // Normwise backward error in the same equilibrated coordinates
        // as the bordered solve. A constant balance may have zero velocity.
        let info = factor.diagnostics();
        let magnitude = v
            .iter()
            .zip(&info.column)
            .map(|(x, s)| (x / s).abs())
            .fold(0., f64::max);
        let error = jac
            .chunks_exact(n)
            .zip(&info.row)
            .map(|(row, w)| w * dot(row, &v).abs())
            .fold(0., f64::max)
            / (info.matrix_norm * magnitude);
        require(
            error <= p::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value,
            "tangent backward error",
        )?;
        let uncertainty = info
            .column
            .iter()
            .map(|scale| {
                2. * info.condition.unwrap_or(1.) * error.max(f64::EPSILON) * magnitude * scale
            })
            .collect();
        self.charge(false)?;
        self.out.arc.log.last_mut().unwrap().work.evaluations += 1;
        let s = rows::evaluate_row_series(
            c,
            at,
            &[at.point.clone(), v.clone()],
            &vec![0.; rows::control_width(c)],
        )?;
        if let Some((_, e)) = s.unavailable {
            return Err(e);
        }
        let density = at
            .phases
            .iter()
            .zip(&s.phase[1])
            .map(|(f, d)| {
                d[2..2 + f.composition.len()].iter().sum::<f64>()
                    / f.composition.iter().sum::<f64>()
                    - d[1] / f.volume
            })
            .collect();
        let log = self.out.arc.log.last_mut().unwrap();
        log.rank = Some(n - 1);
        Ok(ArcTangent {
            direction: v,
            metric,
            pivot,
            rank: n - 1,
            backward_error: error,
            uncertainty,
            density,
            jac,
        })
    }
}

pub(crate) fn admitted(r: &EquilibriumResult) -> bool {
    r.success
        && !r.unstable
        && !r.branch_refused
        && r.requested_tolerance_met
        && r.clamped_species.is_empty()
        && r.topology_event == TopologyEvent::None
}
pub(crate) fn point(r: &EquilibriumResult) -> &PhasePoint {
    r.state.as_ref().unwrap()
}
pub(crate) fn projected(at: &PhasePoint, t: &ArcTangent, h: f64) -> StartPoint {
    predict(
        at,
        &t.direction,
        h,
        densities(at)
            .iter()
            .zip(&t.density)
            .map(|(rho, d)| rho * (h * d).exp())
            .collect(),
    )
}

/// A three-phase line whose phase pairs are all still resolved. A step
/// refused from here can have crossed a critical endpoint, not lost the line.
pub(crate) fn three_phase_resolved(r: &EquilibriumResult, straddle: f64) -> Result<bool> {
    let phases = r.compiled.phases();
    if phases.len() < 3
        || phases[1..]
            .iter()
            .any(|p| p.amount != AmountKind::Pinned(0.))
    {
        return Ok(false);
    }
    let p = crate::phase_diagram::DiagramSeed::from_result(r)?.phases;
    Ok((0..p.len()).all(|i| p[i + 1..].iter().all(|b| p[i].separation(b) > straddle)))
}

impl Run<'_> {
    fn enters_coalescence(&self, last: &EquilibriumResult, r: &EquilibriumResult) -> Result<bool> {
        let phases = last.compiled.phases();
        if self.o.straddle
            || last.compiled.condition().is_some()
            || phases.len() != 2
            || phases[1].amount != AmountKind::Pinned(0.)
        {
            return Ok(false);
        }
        let separation = |state: &EquilibriumResult| -> Result<f64> {
            let pair = crate::phase_diagram::DiagramSeed::from_result(state)?.phases;
            Ok(pair[0].separation(&pair[1]))
        };
        let limit = self.o.options.envelope_straddle;
        Ok(separation(last)? > limit && separation(r)? <= limit)
    }

    pub(crate) fn halves_unstable(
        &self,
        last: &EquilibriumResult,
        r: &EquilibriumResult,
        retries_left: bool,
        h: f64,
    ) -> Result<bool> {
        let half_step = h / 2.;
        Ok(r.unstable
            && r.converged
            && r.clamped_species.is_empty()
            && retries_left
            && half_step >= self.o.options.minimum_step
            && (three_phase_resolved(last, self.o.options.envelope_straddle)?
                || self.enters_coalescence(last, r)?))
    }

    pub(crate) fn accept(&mut self, r: EquilibriumResult, s: f64) -> Result<()> {
        let q = point(&r).point[r.compiled.layout().column(self.o.initial_axis).unwrap()];
        let id = Record::Accepted(self.out.states.len());
        self.out.arc.log.last_mut().unwrap().result = Some(id);
        self.out.accept(q, r.clone());
        self.out.arc.distance.push(s);
        let prev = self.out.arc.tangents.last().cloned();
        let t = self.tangent(&r, prev.as_ref())?;
        self.out.arc.log.last_mut().unwrap().result = Some(id);
        self.out.arc.tangents.push(t);
        Ok(())
    }
    fn critical(&mut self, r: &EquilibriumResult, other: &PhasePoint) -> Result<bool> {
        let c = &r.compiled;
        let at = point(r);
        let rho = densities(at);
        let old = densities(other);
        let pin = usize::from(c.phases()[0].amount == AmountKind::Free);
        let seed = [
            at.temperature.midpoint(other.temperature),
            at.pressure.midpoint(other.pressure),
            (rho[0] + rho[1] + old[0] + old[1]) / 4.,
        ];
        self.out.critical_seeds.push(seed);
        let mut inputs = c.inputs().clone();
        inputs.specification.temperature = Intensive::Free(Some(seed[0]));
        inputs.specification.pressure = Intensive::Free(Some(seed[1]));
        let mode_guess = c
            .feed_composition()
            .iter()
            .enumerate()
            .map(|(i, x)| {
                (rho[pin] * at.phases[pin].composition[i]
                    - rho[1 - pin] * at.phases[1 - pin].composition[i])
                    / x.sqrt()
            })
            .collect();
        let top = crate::declared::DeclaredTopology::new(c.phases()[1 - pin].clone(), vec![])?;
        let cell = compile_special(
            c.model(),
            &top,
            &inputs,
            &Condition::Critical {
                density_guess: seed[2],
                mode_guess,
            },
        )?;
        // The critical start evaluates the Helmholtz Hessian for its mode.
        let before = self.w.budget_spent();
        self.charge(true)?;
        self.log(Operation::CriticalSeed, seed[0], seed.to_vec(), before);
        let start = crate::boundary::boundary_start(&cell)?;
        let critical = self.correct(&cell, &start, Operation::Critical, seed[0])?;
        let ok = admitted(&critical);
        self.out.arc.log.last_mut().unwrap().result =
            Some(Record::Critical(self.out.critical_points.len()));
        self.out.critical_points.push(critical);
        Ok(ok)
    }
    pub(super) fn failure_stop(&self, e: &DeclaredError) -> Stop {
        if matches!(e, DeclaredError::Budget(_))
            && (self.w.exhausted() || self.out.arc.exhausted.is_some())
        {
            Stop::BudgetExhausted
        } else if self.out.cause == Some(Stop::SingularJacobian) {
            Stop::SingularJacobian
        } else {
            Stop::Stalled
        }
    }
    pub(super) fn retry(&mut self, retry: usize, h: f64, step: &mut f64) -> Option<Stop> {
        if self.w.exhausted() {
            self.out.arc.exhausted = Some(ArcLimit::Driver(self.w.work_limit()));
            return Some(Stop::BudgetExhausted);
        }
        if retry == self.o.options.max_retries_per_step {
            self.out.arc.exhausted = Some(ArcLimit::Retries);
            return Some(Stop::BudgetExhausted);
        }
        *step = h / 2.;
        if *step < self.o.options.minimum_step {
            return Some(Stop::StepTooSmall);
        }
        self.out.arc.bracket = None;
        self.out.arc.unlocated = false;
        self.out.retries += 1;
        None
    }
    fn trace(&mut self, c: &CompiledSystem, start: &StartPoint) -> Result<Stop> {
        let o = self.o;
        let options = o.options;
        let j = c.layout().column(o.initial_axis).unwrap();
        let q = start.coordinates[j];
        let mut seed = self.correct(c, start, Operation::Seed, q);
        if let Ok(r) = &mut seed
            && admitted(r)
        {
            let at = point(r);
            if ![(at.temperature, o.temperature), (at.pressure, o.pressure)]
                .iter()
                .all(|(v, [lo, hi])| (*lo..=*hi).contains(v))
            {
                r.failure = Some(refused("initial state outside arclength bounds"));
                r.success = false;
            }
        }
        if !seed.as_ref().is_ok_and(admitted) {
            return self.reject(q, seed);
        }
        self.accept(seed?, 0.)?;
        let speed = self.out.arc.tangents[0]
            .density
            .iter()
            .map(|v| v.abs())
            .fold(0., f64::max);
        let mut step = options.initial_step.min(o.maximum_step);
        if speed > 0. {
            step = step.min(0.9 * WINDOW / speed);
        }
        let mut passed = false;
        'path: for _ in 0..options.max_steps {
            self.check()?;
            let prev = self.out.states.last().unwrap().clone();
            let at = point(&prev);
            let c = &prev.compiled;
            let t = self.out.arc.tangents.last().unwrap().clone();
            let normal = border(&t);
            let l = c.layout();
            for retry in 0..=options.max_retries_per_step {
                let (mut h, mut hit) = o.step_limit(c, at, &t, step);
                if h == 0. {
                    return Ok(Stop::LeftDomain);
                }
                let mut straddle = false;
                let mut special = None;
                if o.straddle && !passed && hit.is_none() {
                    let [a, b] = l.phases() else {
                        return Err(refused("two phases required"));
                    };
                    let (i, k) = a
                        .composition
                        .clone()
                        .zip(b.composition.clone())
                        .max_by(|&(i, k), &(u, v)| {
                            (t.direction[i] - t.direction[k])
                                .abs()
                                .total_cmp(&(t.direction[u] - t.direction[v]).abs())
                        })
                        .unwrap();
                    let gap = at.point[i] - at.point[k];
                    let rate = t.direction[i] - t.direction[k];
                    if gap * rate < 0.
                        && (gap.abs() <= options.envelope_straddle
                            || gap.abs() - h * rate.abs() <= options.envelope_straddle)
                    {
                        straddle = gap.abs()
                            <= options.envelope_straddle * (1. + c.inputs().policy.tolerances.row);
                        let to = if straddle {
                            -gap
                        } else {
                            options.envelope_straddle.copysign(gap)
                        };
                        h = (to - gap) / rate;
                        let mut eq = axis(at.point.len(), i, to, 1.);
                        eq.normal[k] = -1.;
                        special = Some(eq);
                    }
                }
                let mut start = projected(at, &t, h);
                let mut op = Operation::Step;
                let section = if let Some((i, value, kind)) = hit {
                    op = kind;
                    let eq = axis(at.point.len(), i, value, t.metric[i].sqrt().recip());
                    start.coordinates = projected(at, &t, h / 2.).coordinates;
                    eq
                } else {
                    special.unwrap_or_else(|| Section {
                        normal: normal.clone(),
                        origin: start.coordinates.clone(),
                    })
                };
                let mut next = c.with_section(section)?;
                if straddle {
                    next.switch_vle()?;
                }
                let q = at.point[j] + h * t.direction[j];
                let mut result = self.correct(&next, &start, op, q);
                // A curved branch may cross a section before the linear
                // prediction does. Keep the overshoot as auxiliary evidence.
                if hit.is_none()
                    && !straddle
                    && let Ok(r) = &result
                    && admitted(r)
                {
                    let pt = point(r);
                    let crossing = o.crossing(c, at, pt);
                    if let Some((f, i, value, kind)) = crossing {
                        let id = Record::Auxiliary(self.out.arc.auxiliary.len());
                        self.out.arc.auxiliary.push(r.clone());
                        self.out.arc.log.last_mut().unwrap().result = Some(id);
                        self.out.arc.bracket =
                            Some([Record::Accepted(self.out.states.len() - 1), id]);
                        op = kind;
                        hit = Some((i, value, kind));
                        next = c.with_section(axis(
                            at.point.len(),
                            i,
                            value,
                            t.metric[i].sqrt().recip(),
                        ))?;
                        h *= f;
                        start = projected(at, &t, h);
                        result = self.correct(&next, &start, op, value);
                    }
                }
                if let Ok(r) = &result
                    && admitted(r)
                {
                    let pt = point(r);
                    let progress = project(&pt.point, &at.point, &normal);
                    let moved = swapped(at, pt);
                    let valid = l.columns().iter().zip(&pt.point).all(|(&col, &x)| {
                        o.bounds(c, col).is_none_or(|[lo, hi]| {
                            x >= lo && x <= hi
                                || hit.is_some_and(|(i, v, _)| {
                                    l.columns()[i] == col
                                        && (x - v).abs()
                                            <= (hi - lo) * c.inputs().policy.tolerances.row
                                })
                        })
                    });
                    if valid
                        && moved == straddle
                        && progress > 0.
                        // A corrected hit must be nearer its predicted section
                        // than that prediction was to the starting point.
                        && (hit.is_none() || (progress - h).abs() <= h)
                    {
                        let error = densities(pt)
                            .iter()
                            .zip(&start.anchors)
                            .map(|(r, a)| (r / a).ln().abs())
                            .fold(0., f64::max);
                        let s = self.out.arc.distance.last().unwrap() + progress;
                        let r = result?;
                        self.accept(r.clone(), s)?;
                        if straddle {
                            passed = self.critical(&r, at)?;
                            if !passed {
                                return Ok(Stop::Stalled);
                            }
                        } else {
                            match self.try_events() {
                                Ok(()) => {}
                                Err(LocateError::Retry(_)) => {
                                    if let Some(stop) = self.retry(retry, h, &mut step) {
                                        return Ok(stop);
                                    }
                                    continue;
                                }
                                Err(LocateError::Terminal(e)) => return Err(e),
                            }
                        }
                        if hit.is_some() {
                            self.out.arc.bracket = None;
                            return Ok(if op == Operation::Target {
                                Stop::ReachedTarget
                            } else {
                                Stop::LeftDomain
                            });
                        }
                        step = o.maximum_step.min(
                            h * if error == 0. {
                                2.
                            } else {
                                2_f64.min((WINDOW / (2. * error)).sqrt())
                            },
                        );
                        continue 'path;
                    }
                    let r = result.as_mut().unwrap();
                    r.failure = Some(refused((
                        "path progress, bounds or identity",
                        progress,
                        valid,
                        moved,
                    )));
                    r.success = false;
                }
                let unstable = result.as_ref().is_ok_and(|r| {
                    r.unstable || r.reduced_hessian_equilibrated.is_some() && !r.reduced_hessian_ok
                });
                let halve = match &result {
                    Ok(r) => {
                        self.halves_unstable(&prev, r, retry < options.max_retries_per_step, h)?
                    }
                    Err(_) => false,
                };
                let stop = self.reject(q, result)?;
                if unstable && !halve {
                    self.out.arc.lost_minimum = Some(Record::Rejected(self.out.rejected.len() - 1));
                    return Ok(Stop::BranchLost);
                }
                if matches!(
                    stop,
                    Stop::BudgetExhausted
                        | Stop::SingularJacobian
                        | Stop::PhaseDisappeared
                        | Stop::SpeciesConstraint
                ) || straddle
                {
                    return Ok(stop);
                }
                if let Some(stop) = self.retry(retry, h, &mut step) {
                    return Ok(stop);
                }
            }
        }
        self.out.arc.exhausted = Some(ArcLimit::Steps);
        Ok(Stop::BudgetExhausted)
    }
}
pub fn trace_arclength(
    b: &mut dyn NlpBackend,
    c: &CompiledSystem,
    start: &StartPoint,
    o: &ArclengthRequest,
    w: &mut DriverLimits,
) -> Result<ContinuationResult> {
    let mut result = ContinuationResult::default();
    trace_arclength_into(b, c, start, o, w, &mut result)?;
    Ok(result)
}
/// Retain the prefix and attempted operation even on a hard driver defect.
pub fn trace_arclength_into(
    b: &mut dyn NlpBackend,
    c: &CompiledSystem,
    start: &StartPoint,
    o: &ArclengthRequest,
    w: &mut DriverLimits,
    result: &mut ContinuationResult,
) -> Result<()> {
    validate_request(c, start, o)?;
    let mut run = Run {
        b,
        w,
        o,
        out: Default::default(),
    };
    run.out.stop = match run.trace(c, start) {
        Ok(stop) => stop,
        Err(e @ DeclaredError::DriverDefect(_)) => {
            run.out.failure = Some(e.clone());
            *result = run.out;
            return Err(e);
        }
        Err(e) => {
            let stop = run.failure_stop(&e);
            if !matches!(e, DeclaredError::Budget(_))
                && let Some(log) = run.out.arc.log.last_mut()
            {
                log.failure.get_or_insert_with(|| e.clone());
            }
            run.out.failure = Some(e);
            stop
        }
    };
    if run.out.stop == Stop::BudgetExhausted && run.out.arc.exhausted.is_none() && run.w.exhausted()
    {
        run.out.arc.exhausted = Some(ArcLimit::Driver(run.w.work_limit()));
    }
    *result = run.out;
    Ok(())
}

pub(crate) fn validate_request(
    c: &CompiledSystem,
    start: &StartPoint,
    o: &ArclengthRequest,
) -> Result<()> {
    let opt = o.options;
    require(
        c.path.is_some()
            && c.layout().section_row().is_some()
            && start.coordinates.len() == c.layout().unknown_count()
            && c.layout().column(o.initial_axis).is_some()
            && o.bounds(c, o.initial_axis).is_some()
            && o.sign.abs() == 1.
            && positive(opt.minimum_step)
            && positive(opt.initial_step)
            && positive(o.maximum_step)
            && opt.minimum_step <= o.maximum_step
            && opt.initial_step >= opt.minimum_step
            && opt.max_steps > 0
            && positive(o.resolution)
            && o.max_refinements > 0
            && [o.temperature, o.pressure]
                .iter()
                .all(|[lo, hi]| positive(*lo) && positive(hi - lo))
            && o.target.is_none_or(|(axis, x)| {
                c.layout().column(axis).is_some()
                    && o.bounds(c, axis)
                        .is_some_and(|[lo, hi]| (lo..=hi).contains(&x))
            }),
        "arclength request",
    )?;
    if o.straddle {
        require(
            positive(opt.envelope_straddle)
                && c.phases().len() == 2
                && c.phases()[0].kind != c.phases()[1].kind
                && c.phases()
                    .iter()
                    .any(|p| p.amount == AmountKind::Pinned(0.))
                && c.phases()[0].support == c.phases()[1].support
                && c.n_feed().iter().copied().all(positive)
                && c.inputs().reactions.is_empty()
                && c.inputs().species.iter().all(|s| s.charge == 0)
                && c.path.as_ref().unwrap().levers.is_empty(),
            "critical passage requires neutral pinned VLE",
        )?;
    }
    Ok(())
}
