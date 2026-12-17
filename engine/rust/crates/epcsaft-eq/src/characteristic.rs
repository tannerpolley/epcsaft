//! ALG-CHARACTERISTIC. Trace a fixed-composition level in scaled T, density coordinates.
use CharacteristicCause as Cause;
use CharacteristicPoint as Point;
use ContinuationStop as Stop;
use epcsaft_core::{
    Failure, Parameters, Taylor,
    convergence::{Convergence, classify},
    numerical_policy::{
        DENSITY_MAX_ITERATIONS, DENSITY_STRUCTURE_ROUNDOFF, EQUILIBRIUM_ROW_RESIDUAL,
    },
    physical_constants::GAS_CONSTANT_J_PER_MOL_K,
};
use epcsaft_props::{DerivativeOrder, HelmholtzModel};
pub type CurvePair = [f64; 2];
use CurvePair as Pair;
pub type CurveBracket = [Point; 2];
const LIMIT: usize = DENSITY_MAX_ITERATIONS.value as usize;

#[derive(Debug, Clone, Copy, Default)]
pub struct ContinuationOptions {
    pub initial_step: f64,
    pub minimum_step: f64,
    pub max_steps: usize,
    pub max_retries_per_step: usize,
    pub envelope_max_log_step: f64,
    pub envelope_straddle: f64,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ContinuationStop {
    ReachedTarget,
    #[default]
    InitialFailure,
    InvalidPath,
    SingularJacobian,
    BranchLost,
    PhaseDisappeared,
    PhasesCoalesced,
    LeftDomain,
    Infeasible,
    Nonfinite,
    Stalled,
    StepTooSmall,
    BudgetExhausted,
    CriticalEndpoint,
    TurningPoint,
    SpeciesConstraint,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum CharacteristicCurve {
    #[default]
    Zeno,
    Boyle,
    Amagat,
    JouleThomson,
}
impl CharacteristicCurve {
    /// Charles is the Joule-Thomson inversion curve.
    #[allow(non_upper_case_globals)]
    pub const Charles: Self = Self::JouleThomson;
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum CharacteristicCause {
    Bound,
    MechanicalLimit,
    Unstable,
    Singular,
    NonIsolated,
    #[default]
    NoBracket,
    Transversality,
    Domain,
    Evaluation,
    Resolution,
    StepBudget,
}
#[derive(Debug, Clone)]
pub struct CharacteristicRequest {
    pub curve: CharacteristicCurve,
    pub composition: Vec<f64>,
    /// Scales, bounds and seed section in K and mol/m³. Equal endpoints specify a seed.
    pub scales: Pair,
    pub lower: Pair,
    pub upper: Pair,
    pub start: Pair,
    pub end: Pair,
    /// Orientation in scaled coordinates.
    pub direction: Pair,
    pub options: ContinuationOptions,
    pub tolerance: f64,
}
impl Default for CharacteristicRequest {
    fn default() -> Self {
        Self {
            curve: Default::default(),
            composition: vec![],
            scales: [0.; 2],
            lower: [0.; 2],
            upper: [0.; 2],
            start: [0.; 2],
            end: [0.; 2],
            direction: [0.; 2],
            options: Default::default(),
            tolerance: EQUILIBRIUM_ROW_RESIDUAL.value,
        }
    }
}
#[derive(Debug, Clone, Copy, Default)]
pub struct CharacteristicLevel {
    /// Pa
    pub pressure: f64,
    pub residual: f64,
    pub residual_error: f64,
    pub gradient: Pair,
    pub gradient_error: Pair,
    /// (∂P/∂ρ) at fixed T and composition, divided by RT.
    pub mechanical_slope: f64,
    pub mechanical_error: f64,
}
#[derive(Debug, Clone, Copy)]
pub struct CharacteristicPoint {
    pub temperature: f64,
    pub molar_density: f64,
    pub level: CharacteristicLevel,
    pub projected_error: f64,
}
#[derive(Debug, Clone, Default)]
pub struct CharacteristicTrace {
    pub request: CharacteristicRequest,
    pub stop: Stop,
    pub cause: Cause,
    pub message: String,
    pub points: Vec<Point>,
    pub rejected: Vec<Point>,
    pub last_finite: Option<Point>,
    pub invalid_trials: Vec<Pair>,
    pub first_numerical_failure: Option<Convergence>,
    pub brackets: Vec<CurveBracket>,
    pub mechanical_bracket: Option<CurveBracket>,
    pub first_failure: Option<Cause>,
    pub first_message: String,
    pub attempts: usize,
    pub accepted_steps: usize,
    pub retries: usize,
    pub evaluations: usize,
}

// Accumulate absolute errors before cancellation in the density transformation.
#[derive(Clone, Copy, Default)]
struct Term(f64, f64);
impl Term {
    fn new(x: f64) -> Self {
        Self(x, DENSITY_STRUCTURE_ROUNDOFF.value * x.abs())
    }
}
impl std::ops::Add for Term {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        let x = self.0 + b.0;
        Self(x, self.1 + b.1 + f64::EPSILON * x.abs())
    }
}
impl std::ops::Mul<f64> for Term {
    type Output = Self;
    fn mul(self, b: f64) -> Self {
        let x = self.0 * b;
        Self(x, self.1 * b.abs() + f64::EPSILON * x.abs())
    }
}
impl std::ops::Sub for Term {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        self + b * (-1.)
    }
}

/// Evaluate the scaled residual Helmholtz derivatives at T [K], rho [mol/m³].
pub fn characteristic_level(
    model: &HelmholtzModel,
    request: &CharacteristicRequest,
    t: f64,
    rho: f64,
) -> Result<CharacteristicLevel, Failure> {
    use CharacteristicCurve::*;
    let x = &request.composition;
    let [st, sr] = request.scales;
    let r = rho / sr;
    let curve = request.curve;
    let thermal = matches!(curve, Amagat | JouleThomson);
    model.validate_composition(x)?;
    if !(t > 0.
        && rho >= 0.
        && st > 0.
        && sr > 0.
        && [t, rho, st, sr].into_iter().all(f64::is_finite))
        || model
            .parameters()
            .fixed
            .charge_number
            .iter()
            .any(|&z| z != 0)
    {
        return Err(Failure::Shape(
            "invalid characteristic coordinates or charged model",
        ));
    }
    let zero = Term::default();
    let (ar, arr, art, arrr, arrt, artt) = if rho == 0. {
        let v = model.virial_coefficient_actions(t, x, t, &[])?;
        if thermal && !model.parameters().fixed.ideal_gas {
            return Err(Failure::Unavailable {
                order: 2,
                cause: "thermal vacuum gradient requires the second temperature action of B".into(),
            });
        }
        (
            Term::new(v.second) * sr,
            Term::new(v.third) * (sr * sr),
            Term::new(v.second_action) * sr,
            zero,
            Term::new(v.third_action) * (sr * sr),
            zero,
        )
    } else {
        let volume = 1. / rho;
        let center = model.evaluate(t, volume, x, DerivativeOrder::Gradient)?;
        let order = if curve == Zeno { 2 } else { 3 };
        let mut point = vec![t, volume];
        point.extend(x);
        point.extend(model.active_parameter_values());
        let lane = |dt: f64, dv: f64| -> Result<[Term; 4], Failure> {
            let mut path = vec![vec![0.; point.len()]; order + 1];
            path[0].clone_from(&point);
            path[1][0] = dt * t;
            path[1][1] = dv * volume;
            let errors = model.residual_coefficient_errors(&path, &center.site_fractions)?;
            let mut result = [zero; 4];
            let dirs = [path[1].as_slice(); 3];
            for k in 1..=order {
                let d = model.residual_contraction(t, volume, x, &dirs[..k])?;
                result[k] = Term::new(d / [1., 1., 2., 6.][k]);
                result[k].1 += errors[k];
            }
            Ok(result)
        };
        let v = lane(0., 1.)?;
        let plus = lane(1., 1.)?;
        let minus = lane(-1., 1.)?;
        let u = v[1];
        let w = v[2] * 2.;
        let p = (plus[2] - minus[2]) * 0.5;
        let k = if order == 3 {
            plus[3] - minus[3] - lane(1., 0.)?[3] * 2.
        } else {
            zero
        };
        (
            u * (-1. / r),
            (w + u * 2.) * (1. / (r * r)),
            p * (-1. / r),
            (v[3] + w + u) * (-6. / (r * r * r)),
            (k + p * 2.) * (1. / (r * r)),
            (plus[3] + minus[3] - v[3] * 2.) * (-1. / r),
        )
    };
    let boyle = ar + arr * r;
    let row = |z, b, a| match curve {
        Zeno => z,
        Boyle => b,
        Amagat => a,
        JouleThomson => a - b,
    };
    let f = row(ar, boyle, art);
    let gt = row(art, art + arrt * r, art + artt) * (st / t);
    let gr = row(arr, arr * 2. + arrr * r, arrt);
    let m = Term(1., 0.) + (ar + boyle) * r;
    let pressure = rho * GAS_CONSTANT_J_PER_MOL_K * t * (1. + r * ar.0);
    if ![pressure, f.0, f.1, gt.0, gt.1, gr.0, gr.1, m.0, m.1]
        .into_iter()
        .all(f64::is_finite)
    {
        return Err(Failure::Arithmetic(
            "nonfinite characteristic level or required derivative",
        ));
    }
    Ok(CharacteristicLevel {
        pressure,
        residual: f.0,
        residual_error: f.1,
        gradient: [gt.0, gr.0],
        gradient_error: [gt.1, gr.1],
        mechanical_slope: m.0,
        mechanical_error: m.1,
    })
}

fn admitted(p: &Parameters, a: f64, b: f64) -> bool {
    let f = &p.fixed;
    if a == b {
        return true;
    }
    for &[kind, _, law] in &f.temperature_law_slot {
        let series = |t: f64, end: f64| {
            let temp = Taylor::<f64, 3>::seed(t, end - t);
            let reference = f.temperature_law_reference_k[law as usize];
            let c = |v| Taylor::seed(v, 0.);
            let dt = temp - c(reference);
            let mut y = c(0.);
            for (i, &l) in f.temperature_law_term_law.iter().enumerate() {
                if l != law {
                    continue;
                }
                let basis = match f.temperature_law_term_power[i] {
                    -1 => c(1.) / temp - c(1. / reference),
                    0 => c(1.),
                    1 => dt,
                    2 => dt * dt,
                    _ => dt * dt * dt,
                };
                y += c(p.temperature_law_coefficient[i]) * basis;
            }
            *y.coefficients()
        };
        let l = series(a, b);
        let r = series(b, a);
        let controls = [
            l[0] + a * l[1] / (3. * a + b),
            l[0] + ((2. * a + b) * l[1] + a * l[2]) / (3. * (a + b)),
            r[0] + b * r[1] / (3. * b + a),
        ];
        if !controls.into_iter().all(|v| {
            v.is_finite()
                && match kind {
                    2 => v < 1.,
                    3 | 4 => v >= 0.,
                    _ => true,
                }
        }) {
            return false;
        }
    }
    true
}
fn dot(a: Pair, b: Pair) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}
fn norm(a: Pair) -> f64 {
    a[0].hypot(a[1])
}
fn unit(a: Pair) -> Pair {
    let d = norm(a);
    a.map(|x| x / d)
}
fn diff(a: Pair, b: Pair) -> Pair {
    [a[0] - b[0], a[1] - b[1]]
}
fn shift(a: Pair, b: Pair, h: f64) -> Pair {
    [a[0] + h * b[0], a[1] + h * b[1]]
}
fn resolved(x: f64, e: f64) -> i8 {
    i8::from(x > e) - i8::from(x < -e)
}
impl CharacteristicLevel {
    fn error(self, n: Pair) -> f64 {
        (0..2)
            .map(|j| {
                n[j].abs() * (self.gradient_error[j] + 2. * f64::EPSILON * self.gradient[j].abs())
            })
            .sum()
    }
}
impl Point {
    fn at(self) -> Pair {
        [self.temperature, self.molar_density]
    }
    fn residual(self) -> f64 {
        self.level.residual.abs() + self.level.residual_error
    }
    fn sign(self) -> i8 {
        resolved(self.level.residual, self.level.residual_error)
    }
    fn positive(self) -> bool {
        self.level.mechanical_slope > self.level.mechanical_error
    }
    fn project(mut self, n: Pair) -> Self {
        let slope = dot(self.level.gradient, n).abs() - self.level.error(n);
        self.projected_error = if slope > 0. {
            self.residual() / slope
        } else {
            f64::INFINITY
        };
        self
    }
}
#[derive(Clone, Copy)]
struct Section {
    origin: Pair,
    axis: Pair,
    lo: f64,
    hi: f64,
}
impl Section {
    fn clip(&mut self, x: f64, dx: f64, l: f64, u: f64) -> bool {
        if dx == 0. {
            return x >= l && x <= u;
        }
        let a = (l - x) / dx;
        let b = (u - x) / dx;
        self.lo = self.lo.max(a.min(b));
        self.hi = self.hi.min(a.max(b));
        self.hi >= self.lo
    }
    fn at(self, s: f64) -> Pair {
        shift(self.origin, self.axis, s)
    }
}
struct Edge {
    line: Section,
    fixed: usize,
    start: f64,
    rate: f64,
    samples: Vec<Point>,
}
impl Edge {
    fn at(&self, d: f64) -> Pair {
        self.line
            .at(((d - self.start) / self.rate).clamp(self.line.lo, self.line.hi))
    }
    fn key(&self, p: Point) -> f64 {
        let j = 1 - self.fixed;
        self.line.axis[j] * p.at()[j]
    }
    fn insert(&mut self, p: Point) {
        let k = self.key(p);
        let i = self.samples.partition_point(|&x| self.key(x) < k);
        if self.samples.get(i).is_none_or(|&x| self.key(x) != k) {
            self.samples.insert(i, p.project(self.line.axis))
        }
    }
}
fn proposal(a: f64, b: f64, [lo, hi]: CurveBracket, n: Pair) -> f64 {
    let (s, l) = if lo.residual() <= hi.residual() {
        (a, lo.level)
    } else {
        (b, hi.level)
    };
    let x = s - l.residual / dot(l.gradient, n);
    if x > a && x < b { x } else { a + (b - a) / 2. }
}
#[derive(Clone, Copy)]
struct Frame {
    q: Pair,
    v: Pair,
    n: Pair,
    h: f64,
}
#[derive(Clone, Copy, PartialEq)]
enum Interval {
    Clear,
    Bracket,
    Split,
}
struct Decision {
    kind: Interval,
    pair: CurveBracket,
    candidate: Option<Point>,
}
struct Tracer<'a> {
    r: &'a CharacteristicRequest,
    evaluate: &'a mut dyn FnMut(f64, f64) -> Result<CharacteristicLevel, Failure>,
    parameters: Option<&'a Parameters>,
    out: CharacteristicTrace,
    lower: Pair,
    upper: Pair,
    edges: Vec<Edge>,
    refinements: usize,
}
type Attempt<T> = Result<T, ()>;
impl Tracer<'_> {
    fn scale(&self, q: Pair) -> Pair {
        [q[0] / self.r.scales[0], q[1] / self.r.scales[1]]
    }
    fn pos(&self, p: Point) -> Pair {
        self.scale(p.at())
    }
    fn fail<T>(&mut self, cause: Cause, message: impl Into<String>) -> Attempt<T> {
        self.out.cause = cause;
        self.out.message = message.into();
        Err(())
    }
    fn unresolved<T>(&mut self, msg: &str, error: f64, k: usize, count: usize) -> Attempt<T> {
        let mut criterion = EQUILIBRIUM_ROW_RESIDUAL;
        criterion.value = self.r.tolerance;
        self.out
            .first_numerical_failure
            .get_or_insert_with(|| Convergence {
                residual: error,
                iterations: k,
                evaluations: count,
                stop: classify(error, &criterion, None, None, k == LIMIT, None, false),
                criterion: Some(criterion),
                cause: msg.into(),
                ..Default::default()
            });
        self.fail(Cause::Resolution, msg)
    }
    fn sample(&mut self, q: Pair, mut n: Pair) -> Attempt<Point> {
        self.out.evaluations += 1;
        let physical = |j: usize| {
            if q[j] <= self.lower[j] {
                self.r.lower[j]
            } else if q[j] >= self.upper[j] {
                self.r.upper[j]
            } else {
                q[j] * self.r.scales[j]
            }
        };
        let t = physical(0);
        let rho = physical(1);
        let l = match (self.evaluate)(t, rho) {
            Ok(l) => l,
            Err(e) => {
                self.out.invalid_trials.push([t, rho]);
                if let Failure::Convergence(c) | Failure::Declaration(_, Some(c)) = &e {
                    self.out
                        .first_numerical_failure
                        .get_or_insert_with(|| *c.clone());
                }
                return self.fail(
                    if matches!(e, Failure::Domain(_)) {
                        Cause::Domain
                    } else {
                        Cause::Evaluation
                    },
                    e.to_string(),
                );
            }
        };
        let size = norm(l.gradient);
        if norm(n) == 0. && size > 0. {
            n = unit(l.gradient)
        }
        let p = Point {
            temperature: t,
            molar_density: rho,
            level: l,
            projected_error: f64::INFINITY,
        }
        .project(n);
        for edge in &mut self.edges {
            let j = edge.fixed;
            if p.at()[j]
                == (if edge.line.origin[j] == self.lower[j] {
                    self.r.lower[j]
                } else {
                    self.r.upper[j]
                })
            {
                edge.insert(p)
            }
        }
        self.out.last_finite = Some(p);
        if size <= norm(l.gradient_error) && p.residual() <= self.r.tolerance {
            return self.fail(
                if norm(l.gradient_error) == 0. {
                    Cause::Singular
                } else {
                    Cause::Resolution
                },
                "level gradient not resolved at root",
            );
        }
        Ok(p)
    }
    fn root(&self, p: Point) -> bool {
        p.residual() <= self.r.tolerance && p.projected_error <= self.r.tolerance
    }
    fn subdivide(&mut self) -> Attempt<()> {
        if self.refinements == LIMIT {
            return self.fail(Cause::Resolution, "event subdivision budget");
        }
        self.refinements += 1;
        Ok(())
    }
    fn connected(&mut self, a: Point, b: Point) -> Attempt<()> {
        if self
            .parameters
            .is_none_or(|p| admitted(p, a.temperature, b.temperature))
        {
            return Ok(());
        }
        self.subdivide()?;
        let q = self.pos(a);
        let mid = self.sample(shift(q, diff(self.pos(b), q), 0.5), [0.; 2])?;
        self.connected(a, mid)?;
        self.connected(mid, b)
    }
    fn correct(&mut self, line: Section, distance: Option<f64>) -> Attempt<Point> {
        let before = self.out.evaluations;
        let at = |this: &mut Self, s: f64| {
            if let Some(d) = distance
                && (s == line.lo || s == line.hi)
            {
                for edge in &this.edges {
                    let j = edge.fixed;
                    if edge.rate > 0. && s == (edge.line.origin[j] - line.origin[j]) / line.axis[j]
                    {
                        return this.sample(edge.at(d), line.axis);
                    }
                }
            }
            this.sample(line.at(s), line.axis)
        };
        let (mut a, mut b) = (line.lo, line.hi);
        let mut lo = at(self, a)?;
        if a == b {
            if self.root(lo) {
                return Ok(lo);
            }
            if lo.level.residual.abs() <= self.r.tolerance + lo.level.residual_error {
                return self.unresolved(
                    "seed outside projected error budget",
                    lo.residual().max(lo.projected_error),
                    0,
                    1,
                );
            }
            return self.fail(Cause::NoBracket, "unverified seed");
        }
        let mut hi = at(self, b)?;
        let index = self.out.brackets.len();
        self.out.brackets.push([lo, hi]);
        self.connected(lo, hi)?;
        let slope = |p: Point| dot(p.level.gradient, line.axis);
        let orientation = if distance.is_some() || slope(lo) > 0. {
            1
        } else {
            -1
        };
        let transverse = |p: Point| f64::from(orientation) * slope(p) > p.level.error(line.axis);
        if !transverse(lo) || !transverse(hi) {
            if lo.sign() == hi.sign() && lo.sign() != 0 && slope(lo) == 0. && slope(hi) == 0. {
                return self.fail(Cause::NoBracket, "constant nonzero section");
            }
            return self.fail(
                Cause::Transversality,
                "unresolved or reversing transverse derivative",
            );
        }
        if distance.is_some() && a < 0. && b > 0. {
            let p = at(self, 0.)?;
            if !transverse(p) {
                return self.fail(Cause::Transversality, "ambiguous predictor");
            }
            if self.root(p) {
                return Ok(p);
            }
            match p.sign() {
                -1 => {
                    a = 0.;
                    lo = p
                }
                1 => {
                    b = 0.;
                    hi = p
                }
                _ => return self.fail(Cause::Resolution, "predictor sign unresolved"),
            }
            self.out.brackets[index] = [lo, hi];
        }
        for p in [lo, hi] {
            if self.root(p) {
                return Ok(p);
            }
        }
        if lo.sign() == 0 || hi.sign() == 0 {
            return self.fail(Cause::Resolution, "uncertain section endpoint sign");
        }
        if orientation * lo.sign() >= 0 || orientation * hi.sign() <= 0 {
            return self.fail(Cause::NoBracket, "no resolved sign bracket");
        }
        let mut k = 0;
        while k < LIMIT {
            let s = proposal(a, b, [lo, hi], line.axis);
            if !(a < s && s < b) {
                break;
            }
            k += 1;
            let p = at(self, s)?;
            if !transverse(p) {
                return self.fail(Cause::Transversality, "lost transverse derivative");
            }
            if self.root(p) {
                return Ok(p);
            }
            if p.sign() == 0 {
                break;
            }
            if p.sign() == lo.sign() {
                a = s;
                lo = p
            } else {
                b = s;
                hi = p
            }
            self.out.brackets[index] = [lo, hi];
        }
        let last = self.out.last_finite.unwrap();
        self.unresolved(
            "section uncertainty or refinement budget",
            last.residual().max(last.projected_error),
            k,
            self.out.evaluations - before,
        )
    }
    fn section(&mut self, f: Frame, d: f64) -> Attempt<Point> {
        let mut line = Section {
            origin: shift(f.q, f.v, d),
            axis: f.n,
            lo: -f.h,
            hi: f.h,
        };
        for j in 0..2 {
            if !line.clip(line.origin[j], f.n[j], self.lower[j], self.upper[j]) {
                return self.fail(Cause::NoBracket, "section outside bounds");
            }
        }
        self.correct(line, Some(d))
    }
    fn classify_pair(&self, a: Point, b: Point, n: Pair) -> Interval {
        use Interval::*;
        let (x, y) = (a.level, b.level);
        let rounding = f64::EPSILON * (x.residual.abs() + y.residual.abs());
        let change = resolved(
            y.residual - x.residual,
            x.residual_error + y.residual_error + rounding,
        );
        let (dx, dy) = (dot(x.gradient, n), dot(y.gradient, n));
        let (ex, ey) = (x.error(n), y.error(n));
        let (left, right) = (resolved(dx, ex), resolved(dy, ey));
        let same = a.sign() != 0 && a.sign() == b.sign();
        if same {
            if left == a.sign() && right == -left {
                return Clear;
            }
            if left == -a.sign()
                && right == -left
                && norm(diff(self.pos(a), self.pos(b))) <= self.r.tolerance
            {
                return Clear;
            }
            let flat_l = dx == 0. && ex == 0.;
            let flat_r = dy == 0. && ey == 0.;
            if flat_l && flat_r && x.residual == y.residual {
                return Clear;
            }
            if change != 0 && ((flat_l && right == change) || (flat_r && left == change)) {
                return Clear;
            }
        }
        if left == 0 || left != right || (a.at() != b.at() && change != left) {
            return Split;
        }
        if self.pos(a) == self.pos(*self.out.points.last().unwrap())
            || (same && !self.root(a) && !self.root(b))
        {
            Clear
        } else {
            Bracket
        }
    }
    // Revisit the observed prefix, including samples introduced by clipped normals.
    fn order(&self, i: usize, through: f64) -> Option<Decision> {
        let edge = &self.edges[i];
        let mut a = edge.samples[0];
        let end = edge.samples.partition_point(|&p| edge.key(p) < through);
        for &b in &edge.samples[1.min(end)..=end] {
            let kind = self.classify_pair(a, b, edge.line.axis);
            if kind != Interval::Clear {
                let pair = [a, b];
                let candidate = pair
                    .into_iter()
                    .find(|&p| kind == Interval::Bracket && self.root(p));
                return Some(Decision {
                    kind,
                    pair,
                    candidate,
                });
            }
            a = b;
        }
        None
    }
    fn width(&self, i: usize, [a, b]: CurveBracket) -> f64 {
        let e = &self.edges[i];
        (e.key(b) - e.key(a)) / self.r.scales[1 - e.fixed]
    }
    fn correct_face(&mut self, i: usize, through: f64) -> Attempt<Option<Decision>> {
        let before = self.out.evaluations;
        let mut k = 0;
        while let Some(d) = self.order(i, through) {
            self.out.brackets.push(d.pair);
            if d.kind == Interval::Split {
                return Ok(Some(d));
            }
            let count = self.edges[i].samples.len();
            let [a, b] = d.pair;
            self.connected(a, b)?;
            if self.edges[i].samples.len() != count {
                continue;
            }
            if d.candidate.is_some() {
                return Ok(Some(d));
            }
            if a.sign() == 0 || b.sign() == 0 {
                return self.fail(Cause::Resolution, "uncertain face endpoint sign");
            }
            let width = self.width(i, d.pair);
            let axis = self.edges[i].line.axis;
            let s = proposal(0., width, d.pair, axis);
            if k == LIMIT || !(s > 0. && s < width) {
                let p = self.out.last_finite.unwrap();
                return self.unresolved(
                    "face uncertainty or refinement budget",
                    p.residual().max(p.projected_error),
                    k,
                    self.out.evaluations - before,
                );
            }
            k += 1;
            self.sample(shift(self.pos(a), axis, s), axis)?;
            if self.edges[i].samples.len() == count {
                return self.fail(Cause::Resolution, "no resolved face refinement");
            }
        }
        Ok(None)
    }
    fn mechanical(&mut self, f: Frame, mut left: Point, mut right: Point) -> Attempt<Point> {
        let mut a = dot(diff(self.pos(left), f.q), f.v);
        let mut b = dot(diff(self.pos(right), f.q), f.v);
        let before = self.out.evaluations;
        for k in 0.. {
            self.out.mechanical_bracket = Some([left, right]);
            let m = right.level;
            let error = m.mechanical_slope.abs() + m.mechanical_error;
            if error <= self.r.tolerance
                || (m.mechanical_slope < -m.mechanical_error
                    && norm(diff(self.pos(left), self.pos(right)))
                        + left.projected_error
                        + right.projected_error
                        <= self.r.tolerance)
            {
                self.out.rejected.push(right);
                return Ok(left);
            }
            if m.mechanical_slope >= -m.mechanical_error || self.subdivide().is_err() {
                return self.unresolved(
                    "unresolved mechanical crossing",
                    error,
                    k,
                    self.out.evaluations - before,
                );
            }
            let mid = a + (b - a) / 2.;
            let trial = self.section(f, mid)?;
            self.connected(left, trial)?;
            if trial.positive() {
                left = trial;
                a = mid
            } else {
                right = trial;
                b = mid
            }
        }
        unreachable!()
    }
    fn follow(&mut self, f: Frame, left: &mut Point, p: Point) -> Attempt<Option<Point>> {
        if self.connected(*left, p).is_err() {
            self.out.rejected.push(p);
            return Err(());
        }
        let distance = |p| dot(diff(self.pos(p), f.q), f.v);
        if distance(p) - distance(*left) <= left.projected_error + p.projected_error {
            self.out.rejected.push(p);
            return self.fail(Cause::Resolution, "no resolved forward progress");
        }
        if !p.positive() {
            return self.mechanical(f, *left, p).map(Some);
        }
        *left = p;
        Ok(None)
    }
    fn halves(
        &mut self,
        f: Frame,
        left: &mut Point,
        a: f64,
        d: f64,
        b: f64,
    ) -> Attempt<(Point, Option<Cause>)> {
        if !(a < d && d < b) {
            return self.fail(Cause::Resolution, "unresolved section order");
        }
        self.subdivide()?;
        let result = self.visit(f, left, a, d)?;
        if result.1.is_some() {
            Ok(result)
        } else {
            self.visit(f, left, d, b)
        }
    }
    fn visit(
        &mut self,
        f: Frame,
        left: &mut Point,
        a: f64,
        b: f64,
    ) -> Attempt<(Point, Option<Cause>)> {
        let mut scans = vec![];
        let mut split = f64::INFINITY;
        let mut first = f64::INFINITY;
        let mut hit: Option<Point> = None;
        for i in 0..self.edges.len() {
            let edge = &self.edges[i];
            let mut line = edge.line;
            let end = b.min(first).min(split);
            if !line.clip(edge.start, edge.rate, a, end) {
                continue;
            }
            let from = a.max(edge.start + edge.rate * edge.line.lo);
            let to = end.min(edge.start + edge.rate * edge.line.hi);
            let mid = if edge.rate > 0. {
                edge.at(from + (to - from) / 2.)
            } else {
                line.at(line.lo + (line.hi - line.lo) / 2.)
            };
            self.sample(line.at(line.lo), line.axis)?;
            self.sample(mid, line.axis)?;
            let p = self.sample(line.at(line.hi), line.axis)?;
            let through = self.edges[i].key(p);
            let decision = self.correct_face(i, through)?;
            let edge = &self.edges[i];
            let distance = |p| dot(diff(self.pos(p), f.q), f.v);
            if let Some(Decision {
                kind: Interval::Split,
                pair,
                ..
            }) = decision
            {
                let width = self.width(i, pair);
                let d = distance(pair[0]) + edge.rate * width / 2.;
                if !(a < d && d < b) || width <= self.r.tolerance {
                    return self.fail(Cause::Transversality, "unresolved face order or derivative");
                }
                split = split.min(d);
                continue;
            }
            let candidate = decision.and_then(|d| d.candidate);
            scans.push((i, through, candidate.map(Point::at)));
            let Some(p) = candidate else { continue };
            let d = distance(p);
            let j = edge.fixed;
            let outward = if line.origin[j] == self.upper[j] {
                1.
            } else {
                -1.
            };
            let l = p.level;
            let tangent = (f.v[j] * f.n[1 - j] - f.v[1 - j] * f.n[j]) * l.gradient[1 - j];
            if !(d > a
                && dot(l.gradient, f.n) > l.error(f.n)
                && outward * tangent > l.error(line.axis))
            {
                self.out.rejected.push(p);
                return self.fail(Cause::Transversality, "face root lost outward orientation");
            }
            if let Some(old) = hit
                && (d - first).abs() <= p.projected_error + old.projected_error
                && self.pos(old) != self.pos(p)
            {
                self.out.rejected.extend([old, p]);
                return self.fail(Cause::Resolution, "unresolved face order");
            }
            if d < first {
                self.out.rejected.extend(hit);
                first = d;
                hit = Some(p)
            }
        }
        if split.is_finite() {
            self.out.rejected.extend(hit);
            return self.halves(f, left, a, split, b);
        }
        let previous = *left;
        let mid = a + (b.min(first) - a) / 2.;
        let bound = hit.is_some();
        let mut p = match hit {
            Some(p) => p,
            None => match self.section(f, b) {
                Ok(p) => p,
                Err(()) if !scans.is_empty() && self.out.cause == Cause::NoBracket => {
                    return self.halves(f, left, a, mid, b);
                }
                Err(()) => return Err(()),
            },
        };
        let mut event = None;
        if !scans.is_empty() {
            let probe = match self.section(f, mid) {
                Ok(x) => x,
                Err(()) => {
                    self.out.rejected.push(p);
                    return if self.out.cause == Cause::NoBracket {
                        self.halves(f, left, a, mid, b)
                    } else {
                        Err(())
                    };
                }
            };
            event = self
                .follow(f, left, probe)
                .inspect_err(|_| self.out.rejected.push(p))?;
            if event.is_some() {
                self.out.rejected.push(p)
            }
        }
        if event.is_none() {
            event = self.follow(f, left, p)?
        }
        if let Some(end) = event {
            p = end
        }
        for (i, through, candidate) in scans {
            let current = self.order(i, through);
            if current.is_none() && candidate.is_none()
                || candidate.is_some()
                    && current.as_ref().and_then(|d| d.candidate).map(Point::at) == candidate
            {
                continue;
            }
            if let Some(d) = current {
                self.out.brackets.push(d.pair)
            }
            self.out.rejected.push(p);
            *left = previous;
            return self.halves(f, left, a, mid, b);
        }
        Ok((
            p,
            if event.is_some() {
                Some(Cause::MechanicalLimit)
            } else {
                bound.then_some(Cause::Bound)
            },
        ))
    }
    fn advance(&mut self, f: Frame) -> Attempt<(Point, Option<Cause>)> {
        let Frame { q, v, n, h } = f;
        self.edges.clear();
        for j in 0..2 {
            for bound in [self.lower[j], self.upper[j]] {
                let k = 1 - j;
                let mut origin = q;
                origin[j] = bound;
                let mut axis = [0.; 2];
                axis[k] = if v[k] < 0. { -1. } else { 1. };
                let offset = diff(origin, q);
                let start = dot(offset, v);
                let rate = v[k].abs();
                let mut line = Section {
                    origin,
                    axis,
                    lo: -f64::INFINITY,
                    hi: f64::INFINITY,
                };
                if line.clip(q[k], axis[k], self.lower[k], self.upper[k])
                    && line.clip(start, rate, 0., h)
                    && line.clip(dot(offset, n), dot(axis, n), -h, h)
                    && start + rate * line.hi > 0.
                {
                    self.edges.push(Edge {
                        line,
                        fixed: j,
                        start,
                        rate,
                        samples: vec![],
                    })
                }
            }
        }
        self.edges.sort_by(|a, b| {
            (a.start + a.rate * a.line.lo).total_cmp(&(b.start + b.rate * b.line.lo))
        });
        let mut left = *self.out.points.last().unwrap();
        self.visit(f, &mut left, 0., h)
    }
    fn run(&mut self) -> Attempt<()> {
        let r = self.r;
        let o = r.options;
        self.lower = self.scale(r.lower);
        self.upper = self.scale(r.upper);
        let origin = self.scale(r.start);
        let delta = diff(self.scale(r.end), origin);
        let hi = norm(delta);
        let axis = if hi > 0. { unit(delta) } else { [0.; 2] };
        let p = self
            .correct(
                Section {
                    origin,
                    axis,
                    lo: 0.,
                    hi,
                },
                None,
            )
            .inspect_err(|_| self.out.rejected.extend(self.out.last_finite))?;
        if !p.positive() {
            self.out.rejected.push(p);
            return self.fail(
                if p.level.mechanical_slope < -p.level.mechanical_error {
                    Cause::Unstable
                } else {
                    Cause::Resolution
                },
                "initial mechanical slope not resolved positive",
            );
        }
        self.out.points.push(p);
        let mut h = o.initial_step;
        let mut previous = unit(r.direction);
        while self.out.accepted_steps < o.max_steps {
            let p = *self.out.points.last().unwrap();
            let q = self.pos(p);
            let l = p.level;
            let n = unit(l.gradient);
            let mut v = [n[1], -n[0]];
            if dot(previous, v) < 0. {
                v = v.map(|x| -x)
            }
            if dot(previous, v) * norm(l.gradient) <= l.error([-previous[1], previous[0]]) {
                self.out.stop = Stop::SingularJacobian;
                return self.fail(Cause::Transversality, "ambiguous tangent orientation");
            }
            for j in 0..2 {
                if q[j] != self.lower[j] && q[j] != self.upper[j] {
                    continue;
                }
                if l.gradient[1 - j].abs() <= l.gradient_error[1 - j] {
                    self.out.stop = Stop::SingularJacobian;
                    return self.fail(Cause::Transversality, "unresolved tangent on starting face");
                }
                if q[j] == self.lower[j] && v[j] < 0. || q[j] == self.upper[j] && v[j] > 0. {
                    self.out.stop = Stop::ReachedTarget;
                    self.out.cause = Cause::Bound;
                    return Ok(());
                }
            }
            for retry in 0.. {
                self.out.attempts += 1;
                self.refinements = 0;
                let before = self.out.evaluations;
                if let Ok((next, event)) = self.advance(Frame { q, v, n, h }) {
                    if self.pos(next) != q {
                        self.out.points.push(next);
                        self.out.accepted_steps += 1
                    }
                    previous = v;
                    self.out.message.clear();
                    if let Some(cause) = event {
                        self.out.cause = cause;
                        self.out.stop = if cause == Cause::MechanicalLimit {
                            Stop::BranchLost
                        } else {
                            Stop::ReachedTarget
                        };
                        return Ok(());
                    }
                    break;
                }
                let out = &mut self.out;
                if out.first_failure.is_none() {
                    out.first_failure = Some(out.cause);
                    out.first_message.clone_from(&out.message)
                }
                if out.evaluations > before
                    && !matches!(out.cause, Cause::Domain | Cause::Evaluation)
                {
                    out.rejected.extend(out.last_finite)
                }
                h /= 2.;
                if retry >= o.max_retries_per_step || h < o.minimum_step {
                    out.stop = if h < o.minimum_step {
                        Stop::StepTooSmall
                    } else {
                        Stop::BudgetExhausted
                    };
                    return Err(());
                }
                out.retries += 1;
            }
        }
        self.out.stop = Stop::BudgetExhausted;
        self.fail(Cause::StepBudget, "accepted step budget")
    }
}
fn trace(
    r: &CharacteristicRequest,
    mut evaluate: impl FnMut(f64, f64) -> Result<CharacteristicLevel, Failure>,
    parameters: Option<&Parameters>,
) -> Result<CharacteristicTrace, Failure> {
    let o = r.options;
    if !([r.scales, r.lower, r.upper, r.start, r.end, r.direction]
        .into_iter()
        .flatten()
        .all(f64::is_finite)
        && norm(r.direction) > 0.
        && norm(r.direction).is_finite()
        && r.lower[0] > 0.
        && r.lower[1] >= 0.
        && r.tolerance > 0.
        && r.tolerance.is_finite()
        && o.initial_step >= o.minimum_step
        && o.initial_step.is_finite()
        && o.minimum_step > 0.
        && o.max_steps > 0)
    {
        return Err(Failure::Shape(
            "invalid characteristic bounds, orientation, tolerance or step controls",
        ));
    }
    for j in 0..2 {
        if !(r.scales[j] > 0.
            && r.lower[j] < r.upper[j]
            && r.lower[j] <= r.start[j].min(r.end[j])
            && r.upper[j] >= r.start[j].max(r.end[j])
            && (r.upper[j] / r.scales[j]).is_finite())
        {
            return Err(Failure::Shape(
                "invalid characteristic scale, bound or seed",
            ));
        }
    }
    let mut tracer = Tracer {
        r,
        evaluate: &mut evaluate,
        parameters,
        out: CharacteristicTrace {
            request: r.clone(),
            ..Default::default()
        },
        lower: [0.; 2],
        upper: [0.; 2],
        edges: vec![],
        refinements: 0,
    };
    let _ = tracer.run();
    Ok(tracer.out)
}
/// Trace a supplied level. The callback receives SI coordinates and returns scaled gradients.
pub fn trace_level(
    r: &CharacteristicRequest,
    evaluate: impl FnMut(f64, f64) -> Result<CharacteristicLevel, Failure>,
) -> Result<CharacteristicTrace, Failure> {
    trace(r, evaluate, None)
}
pub fn trace_characteristic(
    model: &HelmholtzModel,
    r: &CharacteristicRequest,
) -> Result<CharacteristicTrace, Failure> {
    let mut out = trace(
        r,
        |t, rho| characteristic_level(model, r, t, rho),
        Some(model.parameters()),
    )?;
    if model.parameters().fixed.ideal_gas && out.cause == Cause::Singular {
        out.cause = Cause::NonIsolated;
        out.message = "ideal-gas level vanishes identically".into()
    }
    Ok(out)
}
