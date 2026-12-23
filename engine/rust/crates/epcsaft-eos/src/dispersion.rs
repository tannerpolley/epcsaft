//! Dispersion integrals and the sparse molality correction.
use crate::geometry::{
    Geometry, ThermalAxis, fixed, fixed_segments, law_value_ref, live, local_support,
    molecular_ion, projected_correction, segment_view,
};
use epcsaft_core::{
    Base, Failure, Jet, Parameters, Scalar,
    implicit::Lanes,
    jet::{FirstJet, StateJet},
    parameters::{IonMixingKernel, IonicDispersion, TemperatureLaw},
    physical_constants::PI,
};

const A0: [f64; 7] = [
    0.9105631445,
    0.6361281449,
    2.6861347891,
    -26.547362491,
    97.759208784,
    -159.59154087,
    91.297774084,
];
const A1: [f64; 7] = [
    -0.3084016918,
    0.1860531159,
    -2.5030047259,
    21.419793629,
    -65.255885330,
    83.318680481,
    -33.746922930,
];
const A2: [f64; 7] = [
    -0.0906148351,
    0.4527842806,
    0.5962700728,
    -1.7241829131,
    -4.1302112531,
    13.776631870,
    -8.6728470368,
];
const B0: [f64; 7] = [
    0.7240946941,
    2.2382791861,
    -4.0025849485,
    -21.003576815,
    26.855641363,
    206.55133841,
    -355.60235612,
];
const B1: [f64; 7] = [
    -0.5755498075,
    0.6995095521,
    3.8925673390,
    -17.215471648,
    192.67226447,
    -161.82646165,
    -165.20769346,
];
const B2: [f64; 7] = [
    0.0976883116,
    -0.2557574982,
    -9.1558561530,
    20.642075974,
    -38.804430052,
    93.626774077,
    -29.666905585,
];
#[derive(Debug, Clone, Copy)]
pub struct DispersionTerms<S> {
    pub i1: S,
    pub i2: S,
    pub c1: S,
    pub first: S,
    pub second: S,
    pub energy: S,
}
fn factors<S: Scalar>(m: S) -> (S, S) {
    let f = (m - S::ONE) / m;
    (f, f * (m - S::from_f64(2.)) / m)
}
fn tables<S>(entry: impl Fn(f64, f64, f64) -> S) -> ([S; 7], [S; 7]) {
    let table =
        |a: [f64; 7], b: [f64; 7], d: [f64; 7]| std::array::from_fn(|i| entry(a[i], b[i], d[i]));
    (table(A0, A1, A2), table(B0, B1, B2))
}
pub fn coefficients<S: Scalar>(m: S) -> ([S; 7], [S; 7]) {
    let (f, h) = factors(m);
    let c = S::from_f64;
    tables(|a, b, d| c(a) + f * c(b) + h * c(d))
}
pub fn geometric_energy<S: Lanes>(a: S, b: S, like: bool) -> Result<S, Failure> {
    if a.center() == S::Real::ZERO || b.center() == S::Real::ZERO {
        if like {
            return Ok(a);
        }
        if !live(a) || !live(b) {
            return Ok(S::ZERO);
        }
        return Err(Failure::Unavailable {
            order: S::DEGREE,
            cause: "singular unlike geometric energy".into(),
        });
    }
    Ok((a * b).sqrt())
}
pub fn excluded<S>(p: &Parameters<S>, i: usize, j: usize) -> bool {
    let z = &p.fixed.charge_number;
    p.fixed
        .ionic_dispersion
        .is(IonicDispersion::ExcludeSameSign)
        && i64::from(z[i]) * i64::from(z[j]) > 0
        && !(molecular_ion(p, i) && molecular_ion(p, j))
}
#[inline]
pub fn correction<S: Scalar>(
    t: S,
    p: &Parameters<S>,
    g: &Geometry<S>,
    i: usize,
    j: usize,
) -> Result<S, Failure> {
    correction_ref(&t, p, g, i, j, |v| *v)
}
#[inline]
fn correction_ref<P: Scalar, S: Scalar>(
    t: &P,
    p: &Parameters<P>,
    g: &Geometry<P>,
    i: usize,
    j: usize,
    project: impl Fn(&P) -> S + Copy,
) -> Result<S, Failure> {
    let k = projected_correction(TemperatureLaw::Kij, i, j, t, p, &g.laws, project)?;
    let n = p.component_count();
    if let Some([a, b]) = &g.pathway_weights
        && let Some(other) = law_value_ref(
            TemperatureLaw::KijComplement,
            i.min(j) * n + i.max(j),
            n,
            &g.laws,
            p,
            t,
        )?
    {
        return Ok(project(a) * k + project(b) * project(&other));
    }
    Ok(k)
}
// Only the packed chart's compact thermal jet is needed. Keep the
// contraction buffers warm across state changes.
pub(crate) struct Scratch<S: Scalar> {
    first: Option<Box<Local<S::Real, 2>>>,
    second: Option<Box<Local<S::Real, 4>>>,
    pub(crate) integrals: [S; 3],
    centers: Vec<Option<[S::Real; 2]>>,
    reverse: Vec<Option<[S; 2]>>,
}
type LocalPair<B, const N: usize> = ([Jet<B, N>; 2], [B; 2]);
struct Local<B: Base, const N: usize> {
    reverse: Vec<Option<LocalPair<B, N>>>,
    grad: Vec<[Jet<B, N>; 2]>,
    hessian: Vec<[B; 2]>,
    row: Vec<[B; 2]>,
    jacobian: Vec<B>,
}
impl<B: Base, const N: usize> Default for Local<B, N> {
    fn default() -> Self {
        Self {
            reverse: vec![],
            grad: vec![],
            hessian: vec![],
            row: vec![],
            jacobian: vec![],
        }
    }
}
impl<S: Scalar> Default for Scratch<S> {
    fn default() -> Self {
        Self {
            integrals: [S::ZERO; 3],
            centers: vec![],
            reverse: vec![],
            first: None,
            second: None,
        }
    }
}

pub fn moments<S: Lanes>(
    t: S,
    x: &[S],
    p: &Parameters<S>,
    g: &Geometry<S>,
) -> Result<[S; 2], Failure> {
    moments_into(
        &t,
        x,
        p,
        g,
        &mut Scratch::default(),
        ThermalAxis::of(&t, x, p),
    )
}

fn moments_into<S: Lanes>(
    t: &S,
    x: &[S],
    p: &Parameters<S>,
    g: &Geometry<S>,
    scratch: &mut Scratch<S>,
    axis: Option<ThermalAxis>,
) -> Result<[S; 2], Failure> {
    // Density sweeps do not perturb the pair inputs. Project only after
    // checking the actual geometry (including any pathway and law actions).
    if S::DEGREE > 0
        && fixed(std::slice::from_ref(t))
        && fixed(x)
        && fixed(&p.segment_count)
        && fixed(&p.dispersion_energy_over_k)
        && fixed(&p.k_ij)
        && fixed(&p.l_ij)
        && fixed(&p.k_ij_reciprocal_temperature_slope)
        && fixed(&g.sigma)
        && fixed(&g.laws)
        && g.pathway_weights.as_ref().is_none_or(|w| fixed(w))
        && (t.center() * t.center()).is_finite()
    {
        let sums = visit_pairs(
            t,
            p,
            g,
            PairInputs::Fixed,
            |v| v.get(0),
            &mut scratch.centers,
            |a, b, step| match step {
                Step::Replay(value) => (*value, None),
                Step::New(pair, save) => {
                    let xx = x[a].get(0) * x[b].get(0);
                    let forward = pair.scaled(xx);
                    let reverse = save.then(|| {
                        if pair.counts[0] == pair.counts[1] {
                            forward
                        } else {
                            pair.reversed().scaled(xx)
                        }
                    });
                    (forward, reverse)
                }
            },
        )?;
        if sums.iter().all(|v| v.is_finite()) {
            return Ok(sums.map(S::constant));
        }
    }
    if let Some(axis) = axis
        && fixed_segments(p)
        && fixed(&p.k_ij)
        && fixed(&p.l_ij)
        && fixed(&p.k_ij_reciprocal_temperature_slope)
        && fixed(&p.temperature_law_coefficient)
        && g.pathway_weights.is_none()
        && p.pathway_weight.is_empty()
        && g.sigma.iter().chain(&g.laws).all(|v| axis.contains(v))
    {
        let local = if S::DEGREE == 1 {
            local_moments(axis, t, x, p, g, scratch.first.get_or_insert_default())
        } else {
            local_moments(axis, t, x, p, g, scratch.second.get_or_insert_default())
        };
        if let Ok(result) = local
            && result.iter().all(|v| v.is_finite())
        {
            return Ok(result);
        }
        // Unweighted coefficients can exceed the range even for finite
        // weighted pairs. Replay in the original order, including errors.
    }
    general_moments(t, x, p, g, &mut scratch.reverse)
}

fn general_moments<S: Lanes>(
    t: &S,
    x: &[S],
    p: &Parameters<S>,
    g: &Geometry<S>,
    reverse: &mut Vec<Option<[S; 2]>>,
) -> Result<[S; 2], Failure> {
    let fixed_counts = fixed(&p.segment_count);
    // Parameter sweeps leave both the composition and the temperature
    // unchanged. Most pairs then have no action, even with an active k_ij.
    let per_lane = (S::DEGREE == 1 || (S::AXES == 0 && S::DEGREE > 1)) && fixed_counts;
    let isothermal = per_lane && fixed(std::slice::from_ref(t));
    let constant_state = isothermal && fixed(x);
    let identity = |v: &S| *v;
    let fixed_energy = fixed(&p.dispersion_energy_over_k);
    // An absent component can still carry an insertion derivative. Only a
    // wholly inactive input annihilates every product lane. Validate the
    // pair first, and keep the ordered arithmetic for nonfinite factors or
    // a squared temperature outside the representable range.
    let sparse = S::AXES != 0
        && x.iter().any(|v| v.get(0) == S::Real::ZERO)
        && x.iter().all(|v| v.is_finite())
        && t.is_finite()
        && t.center() != S::Real::ZERO;
    let scale = |a: usize, b: usize, pair: &Pair<S>| {
        // StateJet already specializes products with stationary factors.
        if per_lane
            && fixed(std::slice::from_ref(&pair.sigma))
            && fixed(std::slice::from_ref(&pair.energy))
        {
            // A fixed coefficient scales each labelled action independently.
            // Keep every multiplication and division in its original order.
            let counts = pair.counts.map(Scalar::center);
            let s = pair.sigma.center();
            let e = pair.energy.center();
            if constant_state {
                let w = weighted(x[a].get(0) * x[b].get(0), counts, s, e);
                let a = w / t.center();
                let b = w * e / pair.t2.center();
                if a.is_finite() && b.is_finite() && pair.t2.center().is_finite() {
                    return [S::constant(a), S::constant(b)];
                }
            }
            let xx = x[a] * x[b];
            let mut first = S::ZERO;
            let mut second = S::ZERO;
            for lane in 0..S::COUNT {
                let w = weighted(xx.get(lane), counts, s, e);
                first.set(lane, w);
                second.set(lane, w * e);
            }
            // Division by a constant has no lower-lane coupling unless
            // a nonfinite quotient enters a zero product. Replay those cases.
            if isothermal && pair.t2.center().is_finite() {
                let mut a = S::ZERO;
                let mut b = S::ZERO;
                for k in 0..S::COUNT {
                    a.set(k, first.get(k) / t.get(0));
                    b.set(k, second.get(k) / pair.t2.get(0));
                }
                if a.is_finite() && b.is_finite() {
                    return [a, b];
                }
            }
            [first / *pair.t, second / *pair.t2]
        } else {
            pair.scaled(x[a] * x[b])
        }
    };
    visit_pairs(
        t,
        p,
        g,
        PairInputs::General { fixed_energy },
        identity,
        reverse,
        |a, b, step| match step {
            Step::Replay(value) => (*value, None),
            Step::New(pair, _)
                if sparse
                    && (!live(x[a]) || !live(x[b]))
                    && pair.t2.center() != S::Real::ZERO
                    && pair.t2.is_finite()
                    && pair.sigma.is_finite()
                    && pair.energy.is_finite()
                    && pair.counts.iter().all(|v| v.is_finite()) =>
            {
                ([S::ZERO; 2], None)
            }
            Step::New(pair, save) => {
                let value = scale(a, b, pair);
                let reverse = save.then(|| {
                    if constant_state && pair.counts[0].get(0) == pair.counts[1].get(0) {
                        value
                    } else {
                        scale(b, a, &pair.reversed())
                    }
                });
                (value, reverse)
            }
        },
    )
}

struct Pair<'a, S> {
    counts: [S; 2],
    sigma: S,
    energy: S,
    t: &'a S,
    t2: &'a S,
}

#[inline]
fn weighted<S: Scalar>(xx: S, [mi, mj]: [S; 2], s: S, energy: S) -> S {
    xx * mi * mj * s * s * s * energy
}

impl<S: Scalar> Pair<'_, S> {
    #[inline]
    fn reversed(&self) -> Self {
        Self {
            counts: [self.counts[1], self.counts[0]],
            ..*self
        }
    }

    #[inline]
    fn scaled(&self, xx: S) -> [S; 2] {
        let w = weighted(xx, self.counts, self.sigma, self.energy);
        [w / *self.t, w * self.energy / *self.t2]
    }

    #[inline(always)]
    fn scaled_center(&self, xx: S::Real, fixed_pair: bool, isothermal: bool) -> [S; 2] {
        if !fixed_pair {
            return self.scaled(S::constant(xx));
        }
        let e = self.energy.center();
        let w = weighted(xx, self.counts.map(Scalar::center), self.sigma.center(), e);
        if isothermal {
            [
                S::constant(w / self.t.center()),
                S::constant(w * e / self.t2.center()),
            ]
        } else {
            [S::constant(w) / *self.t, S::constant(w * e) / *self.t2]
        }
    }
}
// Law slots and group pairs are canonical. The fallback matrices, including
// seeded parameter actions and reciprocal slopes, need not be symmetric.
fn symmetric<P: Lanes>(p: &Parameters<P>, lanes: usize) -> bool {
    if p.fixed.groups.is_some() {
        return true;
    }
    let n = p.segment_count.len();
    let refs = &p.fixed.k_ij_reference_temperature_k;
    for i in 0..n {
        for j in i + 1..n {
            let (a, b) = (i * n + j, j * n + i);
            let same = |values: &[P]| match (values.get(a), values.get(b)) {
                (Some(u), Some(v)) => (0..lanes).all(|k| u.get(k) == v.get(k)),
                _ => false,
            };
            if !same(&p.k_ij)
                || !same(&p.l_ij)
                || refs.get(a) != refs.get(b)
                || (refs.get(a).is_some_and(|&t| t > 0.)
                    && !same(&p.k_ij_reciprocal_temperature_slope))
            {
                return false;
            }
        }
    }
    true
}

enum PairInputs {
    // Density and thermal projections have already checked all parameter
    // actions. Symmetry then needs only the matrix centers.
    Fixed,
    General { fixed_energy: bool },
}

enum Step<'a, S, R> {
    New(&'a Pair<'a, S>, bool),
    Replay(&'a R),
}

// A symmetric pair contributes twice, but adding 2*term changes the pressure
// rounding. Save the second contribution for its original position in the
// row-major sum. The count factors also need their original order.
fn visit_pairs<P: Lanes, S: Scalar<Real = P::Real>, R>(
    input_t: &P,
    p: &Parameters<P>,
    g: &Geometry<P>,
    inputs: PairInputs,
    project: impl Fn(&P) -> S + Copy,
    reverse: &mut Vec<Option<R>>,
    mut visit: impl FnMut(usize, usize, Step<'_, S, R>) -> ([S; 2], Option<R>),
) -> Result<[S; 2], Failure> {
    let t = project(input_t);
    let t2 = t * t;
    let rows = segment_view(p);
    let c = S::from_f64;
    let count = |i| {
        if rows.grouped() {
            project(&rows.count(i))
        } else {
            project(&p.segment_count[i])
        }
    };
    let n = rows.size();
    // An active geometric mean convolves its two energy jets in label order.
    // Keep the ordered path for it. All other pair inputs are additive
    // or are canonical functions of the unordered pair.
    let (fixed_energy, lanes) = match inputs {
        PairInputs::Fixed => (true, 1),
        PairInputs::General { fixed_energy } => (fixed_energy, P::COUNT),
    };
    let triangular = fixed_energy && symmetric(p, lanes);
    reverse.clear();
    if triangular {
        reverse.reserve(n * n.saturating_sub(1) / 2);
    }
    let mut sums = [S::ZERO; 2];
    let mut add = |v: &[S; 2]| {
        sums[0] += v[0];
        sums[1] += v[1];
    };
    for i in 0..n {
        let a = rows.owner(i);
        let mi = count(i);
        let start = if triangular { i } else { 0 };
        for j in 0..start {
            if let Some(saved) = &reverse[j * n - j * (j + 1) / 2 + i - j - 1] {
                add(&visit(a, rows.owner(j), Step::Replay(saved)).0);
            }
        }
        for j in start..n {
            let save = triangular && i != j;
            let b = rows.owner(j);
            let (l, energy) = if let Some(groups) = &p.fixed.groups {
                if excluded(p, a, b) {
                    if save {
                        reverse.push(None);
                    }
                    continue;
                }
                let pair = groups.pair(i, j);
                if S::Real::ENCLOSURE {
                    let mut e = (c(groups.rows[i].epsilon) * c(groups.rows[j].epsilon)).sqrt()
                        * (S::ONE - c(pair.k));
                    if !groups.phi.is_empty() {
                        e *= (c(groups.phi[a]) * c(groups.phi[b])).sqrt();
                    }
                    (c(pair.l), e)
                } else {
                    let mut e =
                        geometric_energy(groups.rows[i].epsilon, groups.rows[j].epsilon, i == j)?
                            * (1. - pair.k);
                    if !groups.phi.is_empty() {
                        e *= (groups.phi[a] * groups.phi[b]).sqrt()
                    }
                    (c(pair.l), c(e))
                }
            } else {
                let l =
                    projected_correction(TemperatureLaw::Lij, i, j, input_t, p, &g.laws, project)?;
                let k = correction_ref(input_t, p, g, i, j, project)?;
                (
                    l,
                    if excluded(p, i, j) {
                        S::ZERO
                    } else {
                        // Preserve the root's range failures for active energy columns.
                        let ei = &p.dispersion_energy_over_k[i];
                        let ej = &p.dispersion_energy_over_k[j];
                        let fixed_i = fixed_energy || fixed(std::slice::from_ref(ei));
                        let e = if fixed_i
                            && i != j
                            && ei.center() != S::Real::ZERO
                            && ej.center() != S::Real::ZERO
                            && (fixed_energy || fixed(std::slice::from_ref(ej)))
                        {
                            S::constant((ei.center() * ej.center()).sqrt())
                        } else if i == j
                            && ei.center() > S::Real::ZERO
                            && fixed_i
                            && (ei.center() * ei.center()).is_finite()
                            && ei.center() * ei.center() >= S::Real::from_f64(f64::MIN_POSITIVE)
                        {
                            project(ei)
                        } else {
                            project(&geometric_energy(*ei, *ej, i == j)?)
                        };
                        e * (S::ONE - k)
                    },
                )
            };
            let mut s = c(0.5) * (project(&g.sigma[i]) + project(&g.sigma[j]));
            if l.constant_value() != Some(S::Real::ZERO) {
                s *= S::ONE - l;
            }

            let (value, saved) = visit(
                a,
                b,
                Step::New(
                    &Pair {
                        counts: [mi, count(j)],
                        sigma: s,
                        energy,
                        t: &t,
                        t2: &t2,
                    },
                    save,
                ),
            );
            add(&value);
            if save {
                reverse.push(saved);
            }
        }
    }
    Ok(sums)
}

/// Differentiate the coefficient table only in the thermal direction. The
/// two labels on that direction give raw second derivatives, including for
/// temperature laws evaluated upstream. x already carries normalization.
fn local_moments<S: Lanes, const N: usize>(
    axis: ThermalAxis,
    t: &S,
    x: &[S],
    input: &Parameters<S>,
    geometry: &Geometry<S>,
    scratch: &mut Local<S::Real, N>,
) -> Result<[S; 2], Failure> {
    let Local {
        reverse,
        grad,
        hessian,
        row,
        jacobian,
    } = scratch;
    let n = x.len();
    let mut lost_range = false;
    grad.clear();
    grad.resize(n, [Jet::ZERO; 2]);
    hessian.clear();
    if N == 4 {
        hessian.resize(n * n, [S::Real::ZERO; 2]);
    }
    let project = |v: &S| axis.project::<S, N>(v);
    let thermal = project(t);
    let isothermal = fixed(std::slice::from_ref(&thermal));
    let mode = PairInputs::Fixed;
    let value = visit_pairs(t, input, geometry, mode, project, reverse, |a, b, step| {
        let xa = x[a].center();
        let xb = x[b].center();
        let xx = xa * xb;
        // Replay the reverse gradient in row order. Doubling it in
        // place changes cancellation in trace composition solves.
        let ((c, centers), saved) = match step {
            Step::Replay(saved) => (*saved, None),
            Step::New(pair, save) => {
                let fixed_pair = fixed(std::slice::from_ref(&pair.sigma))
                    && fixed(std::slice::from_ref(&pair.energy));
                let c = pair.scaled_center(S::Real::ONE, fixed_pair, isothermal);
                let e = pair.energy.center();
                let mut center = |counts| {
                    let w = weighted(xx, counts, pair.sigma.center(), e);
                    let centers = [w / thermal.center(), w * e / pair.t2.center()];
                    // Separating x from the coefficient changes where gradual
                    // underflow occurs. Keep trace products on the ordered path.
                    let tiny = S::Real::from_f64(f64::MIN_POSITIVE);
                    if xa != S::Real::ZERO && xb != S::Real::ZERO && e != S::Real::ZERO {
                        lost_range |= xx.abs() < tiny || centers.iter().any(|v| v.abs() < tiny);
                    }
                    centers
                };
                let [mi, mj] = pair.counts.map(Scalar::center);
                ((c, center([mi, mj])), save.then(|| (c, center([mj, mi]))))
            }
        };
        let mut value = [Jet::ZERO; 2];
        for k in 0..2 {
            value[k].set(0, centers[k]);
            for lane in 1..N {
                value[k].set(lane, c[k].get(lane) * xx);
            }
            // Multiplication by the center composition scales each
            // thermal lane independently, including the mixed lane.
            grad[a][k] += Jet::from_lanes(c[k].lanes().map(|v| v * xb));
            grad[b][k] += Jet::from_lanes(c[k].lanes().map(|v| v * xa));
            if N == 4 {
                hessian[a * n + b][k] += c[k].center();
                hessian[b * n + a][k] += c[k].center();
            }
        }
        (value, saved)
    })?;
    if lost_range {
        return Err(Failure::Arithmetic("dispersion pair underflow"));
    }
    // J^T grad and sum grad_i H(x_i), including both T-x cross terms.
    let mut out = value.map(|v| axis.expand::<S, N>(v));
    for (a, &xa) in x.iter().enumerate() {
        let dx = xa - S::constant(xa.center());
        for k in 0..2 {
            out[k] += axis.product(&dx, &grad[a][k]);
        }
    }
    if N == 4 {
        // J^T (C+C^T) J. Extract the compact composition Jacobian once,
        // keeping full state jets out of the dense matrix product.
        jacobian.clear();
        jacobian.reserve(n * S::AXES);
        for v in x {
            jacobian.extend((0..S::AXES).map(|j| v.get(S::first_lane(j))));
        }
        row.resize(S::AXES, [S::Real::ZERO; 2]);
        for (a, xa) in jacobian.chunks_exact(S::AXES).enumerate() {
            row.fill([S::Real::ZERO; 2]);
            for (b, xb) in jacobian.chunks_exact(S::AXES).enumerate() {
                for (r, &dx) in row.iter_mut().zip(xb) {
                    for k in 0..2 {
                        r[k] += hessian[a * n + b][k] * dx;
                    }
                }
            }
            S::pairs(|lane, i, j| {
                let dx = xa[i];
                for k in 0..2 {
                    out[k].set(lane, out[k].get(lane) + dx * row[j][k]);
                }
            });
        }
    }
    Ok(out)
}
pub fn evaluate<S: Lanes>(
    t: S,
    x: &[S],
    p: &Parameters<S>,
    g: &Geometry<S>,
) -> Result<DispersionTerms<S>, Failure> {
    Fixed::new(&t, x, p, g, &mut Scratch::default())?.evaluate(g)
}

type Table<B> = ([B; 7], [B; 7]);

// Only constant coefficients are reused along a volume path. Stream
// varying coefficients into Horner so no full-chart table is materialized.
fn integrals<S: Lanes>(e: S, m: S, table: Option<&Table<S::Real>>, out: &mut [S; 3]) {
    let c = S::from_f64;
    let (f, h) = if table.is_none() {
        factors(m)
    } else {
        (S::ZERO, S::ZERO)
    };
    let affine = f.is_finite() && h.is_finite();
    let entry = |a: f64, b: f64, d: f64| {
        if !affine {
            return c(a) + f * c(b) + h * c(d);
        }
        let (b, d) = (S::Real::from_f64(b), S::Real::from_f64(d));
        let mut v = S::constant(S::Real::from_f64(a) + f.get(0) * b + h.get(0) * d);
        for k in 1..S::COUNT {
            v.set(k, S::Real::ZERO + f.get(k) * b + h.get(k) * d);
        }
        v
    };
    let (mut i1, mut i2);
    if let Some((a, b)) = table {
        // Only eta varies on a density sweep. Keep the zero additions in
        // derivative lanes for the sign of a cancelling zero.
        i1 = S::constant(a[6]);
        i2 = S::constant(b[6]);
        for k in (0..6).rev() {
            i1 *= e;
            i2 *= e;
            i1 += S::constant(a[k]);
            i2 += S::constant(b[k]);
        }
    } else {
        i1 = entry(A0[6], A1[6], A2[6]);
        i2 = entry(B0[6], B1[6], B2[6]);
        for k in (0..6).rev() {
            i1 = i1 * e + entry(A0[k], A1[k], A2[k]);
            i2 = i2 * e + entry(B0[k], B1[k], B2[k]);
        }
    }
    let e2 = e * e;
    let e3 = e2 * e;
    let e4 = e3 * e;
    let w = S::ONE - e;
    let d = w * (c(2.) - e);
    // For wide packing boxes, write the same denominator as
    // 1 + B + m(A-B). Both numerators are nonnegative for 0 <= e < 1.
    let c1 = if S::Real::ENCLOSURE {
        let w2 = w * w;
        let b = e * (c(3.) + w * (c(9.) + w * (c(6.) + c(2.) * w))) / (d * d);
        let difference = e * (c(6.) + w * (c(14.) - w2 * w * (c(6.) + c(2.) * w)) + c(7.) * w2 * e)
            / (w2 * d * d);
        S::ONE / (S::ONE + b + m * difference)
    } else {
        S::ONE
            / (S::ONE
                + m * (c(8.) * e - c(2.) * e2) / (w * w * w * w)
                + (S::ONE - m) * (c(20.) * e - c(27.) * e2 + c(12.) * e3 - c(2.) * e4) / (d * d))
    };
    out[0] = i1;
    out[1] = i2;
    out[2] = c1;
}

// The local chart has raw first derivatives (eta, m) and, at order two,
// the lower triangle (eta-eta, m-eta, m-m). Include curvature of each
// input as well as the pullback of the local Hessian.
fn lift<S: Lanes, L: Lanes<Real = S::Real>>(v: &L, e: &S, m: &S, out: &mut S) {
    let (de, dm) = (v.get(1), v.get(2));
    out.set(0, v.get(0));
    let first = |k| de * e.get(k) + dm * m.get(k);
    let second = |k, a, b| {
        first(k)
            + (v.get(3) * e.get(a) + v.get(4) * m.get(a)) * e.get(b)
            + (v.get(4) * e.get(a) + v.get(5) * m.get(a)) * m.get(b)
    };
    if S::LABELS != 0 {
        for k in 1..S::COUNT {
            let a = k & k.wrapping_neg();
            out.set(
                k,
                if a == k {
                    first(k)
                } else {
                    second(k, a, k ^ a)
                },
            );
        }
    } else {
        for i in 0..S::AXES {
            let k = S::first_lane(i);
            out.set(k, first(k));
        }
        S::pairs(|k, i, j| out.set(k, second(k, S::first_lane(i), S::first_lane(j))));
    }
}

fn local_integrals<S: Lanes>(g: &Geometry<S>, result: &mut [S; 3]) -> bool {
    let (e, m) = (&g.eta, &g.mean_count);
    if !e.is_finite() || !m.is_finite() {
        return false;
    }
    // A Hessian suffices for a labelled sweep only if the union of
    // active input labels has at most two bits. A genuine third action
    // (and every factorial series) uses the full Horner convolution.
    if S::LABELS > 2 {
        let mut active = 0usize;
        for k in 1..S::COUNT {
            if e.get(k) != S::Real::ZERO || m.get(k) != S::Real::ZERO {
                active |= k;
                if active.count_ones() > 2 {
                    return false;
                }
            }
        }
    }
    if S::DEGREE == 1 {
        let mut local = [FirstJet::<_, 3>::ZERO; 3];
        integrals(
            FirstJet::seed(e.get(0), 0),
            FirstJet::seed(m.get(0), 1),
            None,
            &mut local,
        );
        for (v, out) in local.iter().zip(result.iter_mut()) {
            lift(v, e, m, out);
        }
    } else {
        let mut local = [StateJet::<_, 6>::ZERO; 3];
        integrals(
            StateJet::seed(e.get(0), 0),
            StateJet::seed(m.get(0), 1),
            None,
            &mut local,
        );
        for (v, out) in local.iter().zip(result.iter_mut()) {
            lift(v, e, m, out);
        }
    }
    // Pressure and enthalpy use the V and T tangents at fixed composition.
    // Keep Horner and C1 division order on both: tiny endpoint differences
    // are amplified when computing apparent properties by subtraction.
    for axis in 0..S::AXES + S::LABELS {
        let k = if S::LABELS == 0 {
            S::first_lane(axis)
        } else {
            1 << axis
        };
        if e.get(k) != S::Real::ZERO
            && m.get(k) == S::Real::ZERO
            && g.x.iter().all(|x| x.get(k) == S::Real::ZERO)
        {
            let tangent = |v: &S| Jet::from_lanes([v.get(0), v.get(k)]);
            let mut ordered = [Jet::ZERO; 3];
            integrals(tangent(e), tangent(m), None, &mut ordered);
            for (v, d) in result.iter_mut().zip(ordered) {
                v.set(k, d.get(1));
            }
        }
    }
    result.iter().all(|v| v.is_finite())
}

pub(crate) struct Fixed<S: Scalar> {
    constant: Option<Table<S::Real>>,
    local: bool,
    moments: [S; 2],
}
impl<S: Lanes> Fixed<S> {
    pub(crate) fn new(
        t: &S,
        x: &[S],
        p: &Parameters<S>,
        g: &Geometry<S>,
        scratch: &mut Scratch<S>,
    ) -> Result<Self, Failure> {
        let axis = ThermalAxis::of(t, x, p);
        Ok(Self {
            constant: fixed(std::slice::from_ref(&g.mean_count))
                .then(|| coefficients(g.mean_count.get(0))),
            local: axis.is_some() || (S::LABELS >= 2 && local_support(x, p)),
            moments: moments_into(t, x, p, g, scratch, axis)?,
        })
    }
    pub(crate) fn energy_into(
        &self,
        g: &Geometry<S>,
        values: &mut [S; 3],
        energy: &mut S,
    ) -> Result<(), Failure> {
        if self.constant.is_some() || !self.local || !local_integrals(g, values) {
            integrals(g.eta, g.mean_count, self.constant.as_ref(), values);
        }
        let [i1, i2, c1] = values;
        *energy = S::from_f64(-2. * PI) * g.r * *i1 * self.moments[0]
            - S::from_f64(PI) * g.r * g.mean_count * *c1 * *i2 * self.moments[1];
        if !energy.is_finite() {
            return Err(Failure::Arithmetic("nonfinite dispersion"));
        }
        Ok(())
    }

    fn evaluate(&self, g: &Geometry<S>) -> Result<DispersionTerms<S>, Failure> {
        let mut values = [S::ZERO; 3];
        let mut energy = S::ZERO;
        self.energy_into(g, &mut values, &mut energy)?;
        let [i1, i2, c1] = values;
        let [first, second] = self.moments;
        Ok(DispersionTerms {
            i1,
            i2,
            c1,
            first,
            second,
            energy,
        })
    }
}
pub fn cation_mixing<S: Lanes>(
    _t: S,
    x: &[S],
    p: &Parameters<S>,
    g: &Geometry<S>,
    mut nonlegacy: impl FnMut(usize, usize, S) -> Result<S, Failure>,
    mut unequal_increment: impl FnMut(usize, S, S) -> Result<S, Failure>,
) -> Result<S, Failure> {
    let f = &p.fixed;
    let z = &f.charge_number;
    let c = S::from_f64;
    let mut offset = 0;
    let mut result = S::ZERO;
    for (r, record) in f.cation_mixing.iter().enumerate() {
        let [s, i, j, k] = record.participants.map(|a| a as usize);
        let first = offset;
        offset += record.triple_count();
        let legacy = record.kernel == IonMixingKernel::Legacy;
        if legacy
            && record.dry(x)
            && (x[i].center() == S::Real::ZERO || x[j].center() == S::Real::ZERO)
        {
            if [i, j]
                .iter()
                .any(|&a| x[a].center() == S::Real::ZERO && live(x[a]))
            {
                return Err(Failure::Unavailable {
                    order: S::DEGREE,
                    cause: "dry cation mixing transverse action".into(),
                });
            }
            continue;
        }
        let solvent = |a: usize| c(f.molar_mass_kg_per_mol[a]) * x[a];
        let mut mass = solvent(s);
        for &a in &record.additional_solvents {
            mass += solvent(a as usize)
        }
        if !legacy {
            result += nonlegacy(r, first, mass)?;
            continue;
        }
        if mass.center() <= S::Real::ZERO || !mass.is_finite() {
            return Err(Failure::Domain(
                "cation mixing requires positive solvent mass".into(),
            ));
        }
        let mut theta = p.cation_pair_mixing[r];
        if record.unsymmetrical(z) {
            let slope = *g
                .laws
                .get(record.slope_law as usize)
                .ok_or(Failure::Shape("mixing slope law"))?;
            let mut ionic = S::ZERO;
            for (&x, &z) in x.iter().zip(z) {
                if z != 0 {
                    ionic += x * c(f64::from(z) * f64::from(z))
                }
            }
            if ionic.center() > S::Real::ZERO {
                theta += unequal_increment(r, slope, ionic / (c(2.) * mass))?
            }
        }
        result += c(2.) * theta * x[i] * x[j] / mass
            + p.cation_triple_mixing[first] * x[i] * x[j] * x[k] / (mass * mass);
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use epcsaft_core::{
        Jet,
        parameters::{SegmentGroups, SegmentPair, SegmentRow},
    };
    use std::sync::Arc;

    type J = Jet<f64, 8>;

    // Original ordered, individually temperature-scaled sums.
    fn ordered(t: J, x: &[J], p: &Parameters<J>, g: &Geometry<J>) -> [J; 2] {
        let rows = segment_view(p);
        let mut sums = [J::ZERO; 2];
        for i in 0..rows.size() {
            for j in 0..rows.size() {
                let (a, b) = (rows.owner(i), rows.owner(j));
                if excluded(p, a, b) {
                    continue;
                }
                let (l, e) = if let Some(groups) = &p.fixed.groups {
                    let pair = groups.pair(i, j);
                    (
                        J::constant(pair.l),
                        J::constant(
                            (groups.rows[i].epsilon * groups.rows[j].epsilon).sqrt()
                                * (1. - pair.k)
                                * (groups.phi[a] * groups.phi[b]).sqrt(),
                        ),
                    )
                } else {
                    (
                        crate::geometry::pair_correction(TemperatureLaw::Lij, i, j, t, p, &g.laws)
                            .unwrap(),
                        geometric_energy(rows.energy(i), rows.energy(j), i == j).unwrap()
                            * (J::ONE - correction(t, p, g, i, j).unwrap()),
                    )
                };
                let s = J::constant(0.5) * (g.sigma[i] + g.sigma[j]) * (J::ONE - l);
                let w = x[a] * x[b] * rows.count(i) * rows.count(j) * s * s * s;
                sums[0] += w * e / t;
                sums[1] += w * e * e / (t * t);
            }
        }
        sums
    }

    #[test]
    fn finite_scaled_sum_beyond_unscaled_range() {
        let mut p = Parameters {
            segment_count: vec![1.; 2],
            dispersion_energy_over_k: vec![10.; 2],
            k_ij: vec![0.; 4],
            l_ij: vec![0.; 4],
            ..Default::default()
        };
        Arc::make_mut(&mut p.fixed).charge_number = vec![0; 2];
        let g = Geometry {
            sigma: vec![1.3e102; 2],
            ..Default::default()
        };
        let [_, second] = moments(100., &[0.5; 2], &p, &g).unwrap();
        assert!((second / 2.197e304 - 1.).abs() < 1e-12);
    }

    #[test]
    fn absent_species_keeps_curvature_and_nonfinite_pair_failures() {
        type S = StateJet<f64, 21>;
        let mut p = Parameters {
            segment_count: vec![S::ONE; 2],
            dispersion_energy_over_k: vec![S::constant(100.); 2],
            k_ij: vec![S::ZERO; 4],
            l_ij: vec![S::ZERO; 4],
            ..Default::default()
        };
        Arc::make_mut(&mut p.fixed).charge_number = vec![0, 1];
        let g = Geometry {
            sigma: vec![S::ONE; 2],
            ..Default::default()
        };
        let t = S::constant(200.);
        let mut x = [S::ONE, S::ZERO];
        let lane = S::pair_lane(2, 1).unwrap();
        x[1].set(lane, 1.);
        // Both ordered cross pairs contribute epsilon/T to this action.
        assert_eq!(moments(t, &x, &p, &g).unwrap()[0].get(lane), 1.);
        x[1] = S::ZERO;
        p.k_ij[1] = S::constant(f64::MAX);
        assert!(!moments(t, &x, &p, &g).unwrap()[0].is_finite());
    }

    #[test]
    fn ordered_pair_actions() {
        let c = J::constant;
        let t = J::seed(310., &[1., 0., 0.]);
        let seed = J::seed(0., &[0., 1., 0.]);
        let mut p = Parameters {
            segment_count: vec![c(1.37), c(2.), c(1.2)],
            dispersion_energy_over_k: vec![c(150.) + seed, c(220.), c(180.)],
            k_ij: vec![c(0.05); 9],
            l_ij: vec![J::ZERO; 9],
            k_ij_reciprocal_temperature_slope: vec![c(12.); 9],
            ..Default::default()
        };
        let f = Arc::make_mut(&mut p.fixed);
        f.charge_number = vec![0, 1, 1];
        f.ionic_dispersion = IonicDispersion::ExcludeSameSign.into();
        f.k_ij_reference_temperature_k = vec![300.; 9];
        let mut g = Geometry {
            sigma: vec![c(3.), c(4.), c(3.5)],
            ..Default::default()
        };
        let check = |p: &Parameters<J>, g: &Geometry<J>| {
            for fraction in [1e-14, 0.3, 0.43] {
                let y = J::seed(fraction, &[0., 0., 1.]);
                let x = [c(0.8) - y, y, c(0.2)];
                let actual = moments(t, &x, p, g).unwrap();
                for (a, b) in actual.into_iter().zip(ordered(t, &x, p, g)) {
                    for (&v, &r) in a.lanes().iter().zip(b.lanes()) {
                        assert_eq!(v.to_bits(), r.to_bits(), "{v} vs {r}");
                    }
                }
            }
        };
        // With fixed T and x only pairs incident to the seeded energy
        // contribute derivatives. Unseeded pairs must still contribute values.
        let x = [c(0.5), c(0.3), c(0.2)];
        let iso = c(310.);
        for (a, b) in moments(iso, &x, &p, &g)
            .unwrap()
            .into_iter()
            .zip(ordered(iso, &x, &p, &g))
        {
            assert_eq!(a.lanes(), b.lanes());
        }
        p.l_ij[1] = seed;
        p.l_ij[3] = seed;
        check(&p, &g);
        p.l_ij[3] = J::ZERO;
        p.k_ij[3] += seed;
        p.k_ij_reciprocal_temperature_slope[6] += seed;
        check(&p, &g);
        p.k_ij[3] += c(0.1);
        Arc::make_mut(&mut p.fixed).temperature_law_slot = vec![[TemperatureLaw::Lij as i32, 2, 0]];
        g.laws = vec![seed + (t - c(310.)) / c(100.)];
        check(&p, &g);
        g.laws[0] = J::ONE;
        assert!(matches!(
            moments(t, &[c(0.3); 3], &p, &g),
            Err(Failure::Domain(_))
        ));
        g.laws[0] = seed;
        p.dispersion_energy_over_k[0] = seed;
        assert!(matches!(
            moments(t, &[c(0.3); 3], &p, &g),
            Err(Failure::Unavailable { order: 3, .. })
        ));
        Arc::make_mut(&mut p.fixed).groups = Some(Arc::new(SegmentGroups {
            rows: (0..3)
                .map(|component| SegmentRow {
                    component,
                    m: 1.,
                    epsilon: 150. + component as f64,
                    ..Default::default()
                })
                .collect(),
            pairs: [((0, 1), SegmentPair { k: 0.2, l: 0.1 })].into(),
            phi: vec![1., 0.9, 0.8],
            ..Default::default()
        }));
        check(&p, &g);
    }

    #[test]
    fn symmetric_composition_gradient_retains_ordered_rounding() {
        // Unit pair coefficients make dM/dx1 the ordered sum of the
        // other factor in each product. Doubling first loses one ulp.
        type S = FirstJet<f64, 2>;
        let mut p = Parameters {
            segment_count: vec![S::ONE; 4],
            dispersion_energy_over_k: vec![S::constant(300.); 4],
            k_ij: vec![S::ZERO; 16],
            l_ij: vec![S::ZERO; 16],
            ..Default::default()
        };
        Arc::make_mut(&mut p.fixed).charge_number = vec![0, 0, 1, -1];
        let g = Geometry {
            sigma: vec![S::ONE; 4],
            ..Default::default()
        };
        let mut x = [0.1, 0.2, 0.3, 0.4].map(S::constant);
        x[1].set(1, 1.);
        let expected: f64 = [0, 0, 1, 1, 2, 3, 2, 3]
            .iter()
            .map(|&i| x[i].center())
            .sum();
        for m in moments(S::constant(300.), &x, &p, &g).unwrap() {
            assert_eq!(m.get(1).to_bits(), expected.to_bits());
        }
    }

    #[test]
    fn thermal_tangent_preserves_direct_horner_rounding() {
        // Simultaneous T and composition columns trigger the two-axis
        // contraction. A T-only sweep has the original fixed-m table.
        type S = FirstJet<f64, 3>;
        let g = Geometry {
            t: S::seed(293.15, 0),
            eta: S::from_lanes([0.42, -0.0001, 0.2]),
            mean_count: S::seed(1.3, 1),
            ..Default::default()
        };
        let mut packed = [S::ZERO; 3];
        assert!(local_integrals(&g, &mut packed));
        let mut direct = [Jet::ZERO; 3];
        integrals(
            Jet::from_lanes([g.eta.get(0), g.eta.get(1)]),
            Jet::constant(g.mean_count.center()),
            Some(&coefficients(g.mean_count.center())),
            &mut direct,
        );
        for (a, b) in packed.iter().zip(direct) {
            assert_eq!(a.get(1), b.get(1));
        }
    }

    #[test]
    fn density_projection_preserves_order_and_detects_directed_actions() {
        let c = J::constant;
        let mut p = Parameters {
            segment_count: [1.37, 1.2, 2.43].map(c).into(),
            dispersion_energy_over_k: [170., 220., 130.].map(c).into(),
            k_ij: vec![c(0.03); 9],
            l_ij: vec![J::ZERO; 9],
            k_ij_reciprocal_temperature_slope: vec![c(12.); 9],
            ..Default::default()
        };
        let f = Arc::make_mut(&mut p.fixed);
        f.charge_number = vec![0; 3];
        f.k_ij_reference_temperature_k = vec![300.; 9];
        let g = Geometry {
            sigma: [3., 3.4, 4.1].map(c).into(),
            ..Default::default()
        };
        let t = c(310.);
        let x = [0.1, 0.35, 0.55].map(c);
        let check = |p: &Parameters<J>| {
            for (actual, expected) in moments(t, &x, p, &g)
                .unwrap()
                .into_iter()
                .zip(ordered(t, &x, p, &g))
            {
                assert_eq!(
                    actual.lanes().map(f64::to_bits),
                    expected.lanes().map(f64::to_bits)
                );
            }
        };
        check(&p);
        Arc::make_mut(&mut p.fixed).k_ij_reference_temperature_k[6] = 280.;
        check(&p);
        Arc::make_mut(&mut p.fixed).k_ij_reference_temperature_k[6] = 300.;
        p.k_ij_reciprocal_temperature_slope[6].set(7, 1.);
        check(&p);
    }

    #[test]
    fn nonadjacent_labels_include_input_curvature_and_preserve_third_actions() {
        let mut g = Geometry {
            eta: J::from_lanes([0.17, 0.11, 0., 0., 0.04, -0.02, 0., 0.]),
            mean_count: J::from_lanes([1.8, 0.3, 0., 0., -0.1, 0.12, 0., 0.]),
            ..Default::default()
        };
        let mut actual = [J::ZERO; 3];
        assert!(local_integrals(&g, &mut actual));
        let mut expected = [J::ZERO; 3];
        integrals(g.eta, g.mean_count, None, &mut expected);
        for (a, b) in actual.iter().zip(expected) {
            for (&v, &r) in a.lanes().iter().zip(b.lanes()) {
                assert!((v - r).abs() <= 1e-12 * v.abs().max(r.abs()), "{v} vs {r}");
            }
        }
        g.eta.set(2, 1.);
        let fixed = Fixed {
            moments: [J::ONE; 2],
            constant: None,
            local: true,
        };
        let terms = fixed.evaluate(&g).unwrap();
        integrals(g.eta, g.mean_count, None, &mut expected);
        assert_ne!(expected[2].mixed(), 0.);
        assert_eq!(terms.c1.mixed(), expected[2].mixed());
    }

    #[test]
    fn isothermal_mixed_actions_match_ordered_pairs_and_full_coefficients() {
        let c = J::constant;
        let mut p = Parameters {
            segment_count: vec![c(1.37), c(2.)],
            dispersion_energy_over_k: vec![c(150.), c(220.)],
            k_ij: vec![c(0.05); 4],
            l_ij: vec![J::ZERO; 4],
            ..Default::default()
        };
        Arc::make_mut(&mut p.fixed).charge_number = vec![0; 2];
        let t = c(310.);
        let y = J::from_lanes([0.4, 0.1, -0.2, 0.03, 0.4, -0.1, 0.2, -0.]);
        let x = [J::ONE - y, y];
        let g = Geometry {
            sigma: vec![c(3.), c(4.)],
            eta: y * c(0.3),
            mean_count: x[0] * p.segment_count[0] + x[1] * p.segment_count[1],
            ..Default::default()
        };
        let fixed = Fixed::new(&t, &x, &p, &g, &mut Scratch::default()).unwrap();
        let (a, b) = coefficients(g.mean_count);
        let actual = fixed.evaluate(&g).unwrap();
        let horner = |v: [J; 7]| (0..6).rev().fold(v[6], |sum, i| sum * g.eta + v[i]);
        for (got, expected) in fixed.moments.into_iter().chain([actual.i1, actual.i2]).zip(
            ordered(t, &x, &p, &g)
                .into_iter()
                .chain([horner(a), horner(b)]),
        ) {
            assert_eq!(
                got.lanes().map(f64::to_bits),
                expected.lanes().map(f64::to_bits)
            );
        }
    }

    fn actions<S: Lanes>(
        [t, v, a, b, c, d, e]: [S; 7],
        grouped: bool,
        scratch: &mut Scratch<S>,
    ) -> [S; 10] {
        use crate::{geometry, hard_chain};
        use epcsaft_core::parameters::SegmentBond;
        let f = S::from_f64;
        let mut p = Parameters {
            segment_count: vec![f(1.37), f(1.2), f(1.3), f(1.1), f(1.2)],
            sigma_constant: vec![f(3.2), f(3.), f(3.4), f(3.3), f(2.9)],
            sigma_term_amplitude: vec![f(0.15)],
            dispersion_energy_over_k: vec![f(180.), f(140.), f(230.), f(110.), f(155.)],
            packing_diameter_angstrom: vec![f(3.), f(2.7), f(3.1), f(3.), f(2.8)],
            k_ij: (0..25).map(|i| f(0.01 * i as f64)).collect(),
            l_ij: (0..25).map(|i| f(0.005 * i as f64)).collect(),
            k_ij_reciprocal_temperature_slope: (0..25).map(|i| f(10. + i as f64)).collect(),
            ..Default::default()
        };
        let fixed = Arc::make_mut(&mut p.fixed);
        fixed.charge_number = vec![0, 1, 1, -1, 0];
        fixed.ionic_dispersion = IonicDispersion::ExcludeSameSign.into();
        fixed.k_ij_reference_temperature_k = vec![290.; 25];
        fixed.sigma_term_component = vec![0];
        fixed.sigma_term_exponent = vec![-0.002];
        if grouped {
            fixed.groups = Some(Arc::new(SegmentGroups {
                rows: [0, 0, 1, 2, 3, 4]
                    .into_iter()
                    .enumerate()
                    .map(|(i, component)| SegmentRow {
                        component,
                        m: if i < 2 { 0.7 } else { 1.1 },
                        sigma: 3. + 0.1 * i as f64,
                        epsilon: 170. + 10. * i as f64,
                        ..Default::default()
                    })
                    .collect(),
                bonds: vec![SegmentBond {
                    first: 0,
                    second: 1,
                    count: 0.4,
                }],
                pairs: [((0, 2), SegmentPair { k: 0.2, l: 0.1 })].into(),
                phi: vec![1., 0.95, 0.85, 1., 0.9],
                ..Default::default()
            }));
        }
        let total = a + b + c + d + e;
        let x = [a / total, b / total, c / total, d / total, e / total];
        let mut g = Geometry::default();
        geometry::prepare(t, total / v, &x, &p, geometry::Mode::Physical, &mut g).unwrap();
        let d = Fixed::new(&t, &x, &p, &g, scratch)
            .unwrap()
            .evaluate(&g)
            .unwrap();
        let h = hard_chain::evaluate(&x, &p, &g).unwrap();
        let [m0, m1, m2, m3] = g.m_moments;
        [
            m0,
            m1,
            m2,
            m3,
            g.eta,
            d.first,
            d.second,
            d.energy,
            h.chain,
            total * (d.energy + h.chain),
        ]
    }

    fn check_chart<S: Lanes>() {
        let f = S::from_f64;
        // Reuse across changes to the table shape, grouping and support.
        let mut scratch = Scratch::default();
        for (rho, grouped, last) in [
            (1e-12, false, 0.125),
            (45000., false, 0.125),
            (45000., true, 0.125),
            (45000., false, 0.),
        ] {
            // Axis 1 scales V and every n together at fixed T. The last
            // component retains a transverse direction even at zero amount.
            let mut point = [
                f(310.),
                f(1. / rho),
                f(0.5 - last),
                f(0.125),
                f(0.125),
                f(0.25),
                f(last),
            ];
            point[0].set(S::first_lane(0), S::Real::ONE);
            for y in &mut point[1..] {
                y.set(S::first_lane(1), y.center());
            }
            for i in 2..S::AXES {
                if i == 3 {
                    point[1].set(S::first_lane(i), S::Real::ONE);
                } else {
                    point[6 - (i - 2) % 5].set(S::first_lane(i), S::Real::from_f64(i as f64));
                }
            }
            let actual = actions(point, grouped, &mut scratch);
            let close = |a: S::Real, b: S::Real| {
                let scale = if a.abs() > b.abs() { a.abs() } else { b.abs() };
                assert!(
                    (a - b).abs() <= S::Real::from_f64(1e-12) * scale,
                    "{a:?} vs {b:?}"
                );
            };
            for y in &actual[..9] {
                assert_eq!(y.get(S::first_lane(1)), S::Real::ZERO);
            }
            close(actual[9].get(S::first_lane(1)), actual[9].center());
            for i in 0..S::AXES {
                for j in 0..=i {
                    let k = S::pair_lane(i, j);
                    if i != j && k.is_none() {
                        continue;
                    }
                    // Reverse the labels relative to packed storage.
                    let reference = actions(
                        point.map(|a| {
                            Jet::from_lanes([
                                a.center(),
                                a.get(S::first_lane(j)),
                                a.get(S::first_lane(i)),
                                S::Real::ZERO,
                            ])
                        }),
                        grouped,
                        &mut Scratch::default(),
                    );
                    if i == 3 {
                        // Pressure uses the pure V derivative, including for
                        // labelled parameter sweeps at the same state.
                        assert_eq!(actual[9].get(S::first_lane(i)), reference[9].get(2));
                    }
                    for (obs, (&y, r)) in actual.iter().zip(reference).enumerate() {
                        close(y.center(), r.center());
                        close(y.get(S::first_lane(i)), r.get(2));
                        if let Some(k) = k {
                            if obs == 9 && j == 1 {
                                // Euler's identity: the extensive Hessian annihilates
                                // (V,n). Scale this zero by the cancelling first action.
                                let limit = S::Real::from_f64(1e-12) * r.get(2).abs();
                                assert!(y.get(k).abs() <= limit && r.get(3).abs() <= limit);
                            } else {
                                close(y.get(k), r.get(3));
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn packed_moments_and_extensive_actions_against_labels() {
        use epcsaft_core::{
            WiderFloat,
            jet::{FirstJet, StateJet},
        };
        check_chart::<FirstJet<f64, 11>>();
        check_chart::<StateJet<f64, 9>>();
        check_chart::<StateJet<f64, 10>>();
        check_chart::<StateJet<f64, 12>>();
        check_chart::<StateJet<f64, 15>>();
        check_chart::<StateJet<f64, 21>>();
        check_chart::<StateJet<f64, 28>>();
        check_chart::<StateJet<f64, 36>>();
        check_chart::<StateJet<f64, 66>>();
        check_chart::<StateJet<WiderFloat, 10>>();
    }

    #[test]
    fn unrepresentable_local_partial_keeps_finite_fixed_count_actions() {
        type S = StateJet<f64, 10>;
        // h is O(m^-2) and finite, but its unused m partial is O(m^-3).
        let m = 1e-110;
        let g = Geometry {
            eta: S::seed(0.15, 0),
            mean_count: S::constant(m),
            r: S::ONE,
            ..Default::default()
        };
        let prepared = Fixed {
            constant: Some(coefficients(m)),
            local: true,
            moments: [S::ONE; 2],
        };
        assert!(!local_integrals(&g, &mut [S::ZERO; 3]));
        let value = prepared.evaluate(&g).unwrap();
        assert!(value.energy.is_finite());
        assert_ne!(value.energy.get(S::pair_lane(0, 0).unwrap()), 0.);
    }

    #[test]
    fn packed_parameter_variations_retain_the_full_ordered_path() {
        use epcsaft_core::jet::StateJet;
        type S = StateJet<f64, 10>;
        let mut p = Parameters {
            segment_count: vec![S::ONE; 4],
            dispersion_energy_over_k: vec![S::constant(10.); 4],
            k_ij: vec![S::ZERO; 16],
            l_ij: vec![S::ZERO; 16],
            k_ij_reciprocal_temperature_slope: vec![S::ZERO; 16],
            ..Default::default()
        };
        let f = Arc::make_mut(&mut p.fixed);
        f.charge_number = vec![0, 0, 0, -1];
        f.k_ij_reference_temperature_k = vec![300.; 16];
        let t = S::seed(310., 0);
        let g = Geometry {
            sigma: vec![S::constant(3.); 4],
            ..Default::default()
        };
        let x = [S::constant(0.25); 4];
        // Scaling the second term after summation would overflow. The
        // unweighted coefficient also overflows, requiring ordered replay.
        let large = Geometry {
            sigma: vec![S::constant(1.3e102); 4],
            ..Default::default()
        };
        let high = moments(t, &x, &p, &large).unwrap();
        for (a, b) in high
            .into_iter()
            .zip(general_moments(&t, &x, &p, &large, &mut vec![]).unwrap())
        {
            assert!(a.is_finite());
            assert_eq!(a.lanes(), b.lanes());
        }
        for i in 0..4 {
            let mut p = p.clone();
            let mut seed = S::ZERO;
            let lane = if i == 3 {
                S::pair_lane(2, 2).unwrap()
            } else {
                S::first_lane(2)
            };
            seed.set(lane, 1.);
            match i {
                0 => p.k_ij[1] = seed,
                1 => p.l_ij[2] = seed,
                2 => p.k_ij_reciprocal_temperature_slope[1] = seed,
                _ => p.segment_count[1] += seed,
            }
            let actual = moments(t, &x, &p, &g).unwrap();
            let reference = general_moments(&t, &x, &p, &g, &mut vec![]).unwrap();
            for (a, b) in actual.into_iter().zip(reference) {
                assert_ne!(a.get(lane), 0.);
                assert_eq!(a.lanes(), b.lanes());
            }
        }
    }
}
