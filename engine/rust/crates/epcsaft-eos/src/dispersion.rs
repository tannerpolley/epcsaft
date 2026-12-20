//! Dispersion integrals and the sparse molality correction.
use crate::geometry::{
    Geometry, ThermalAxis, fixed, fixed_segments, law_value_ref, live, molecular_ion,
    projected_correction, segment_view,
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
pub(crate) struct Scratch<B: Base> {
    first: Option<Box<Local<B, 2>>>,
    second: Option<Box<Local<B, 4>>>,
}
struct Local<B: Base, const N: usize> {
    grad: Vec<[Jet<B, N>; 2]>,
    hessian: Vec<[B; 2]>,
    row: Vec<[B; 2]>,
    jacobian: Vec<B>,
}
impl<B: Base, const N: usize> Default for Local<B, N> {
    fn default() -> Self {
        Self {
            grad: vec![],
            hessian: vec![],
            row: vec![],
            jacobian: vec![],
        }
    }
}
impl<B: Base> Default for Scratch<B> {
    fn default() -> Self {
        Self {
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
    scratch: &mut Scratch<S::Real>,
    axis: Option<ThermalAxis>,
) -> Result<[S; 2], Failure> {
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
    general_moments(t, x, p, g)
}

fn general_moments<S: Lanes>(
    t: &S,
    x: &[S],
    p: &Parameters<S>,
    g: &Geometry<S>,
) -> Result<[S; 2], Failure> {
    let mut sums = [S::ZERO; 2];
    let fixed_counts = fixed(&p.segment_count);
    // Parameter sweeps leave both the composition and the temperature
    // unchanged. Most pairs then have no action, even with an active k_ij.
    let per_lane = (S::DEGREE == 1 || (S::AXES == 0 && S::DEGREE > 1)) && fixed_counts;
    let isothermal = per_lane && fixed(std::slice::from_ref(t));
    let constant_state = isothermal && fixed(x);
    let identity = |v: &S| *v;
    let fixed_energy = fixed(&p.dispersion_energy_over_k);
    visit_pairs(t, p, g, fixed_energy, identity, |a, b, pair| {
        // StateJet already specializes products with stationary factors.
        let terms = if per_lane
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
                    sums[0].set(0, sums[0].center() + a);
                    sums[1].set(0, sums[1].center() + b);
                    return;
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
                    sums[0] += a;
                    sums[1] += b;
                    return;
                }
            }
            [first / *pair.t, second / *pair.t2]
        } else {
            pair.scaled(x[a] * x[b])
        };
        sums[0] += terms[0];
        sums[1] += terms[1];
    })?;
    Ok(sums)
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
// Keep one owner for ordered corrections, exclusions and per-pair scaling.
fn visit_pairs<P: Lanes, S: Lanes>(
    input_t: &P,
    p: &Parameters<P>,
    g: &Geometry<P>,
    fixed_energy: bool,
    project: impl Fn(&P) -> S + Copy,
    mut visit: impl FnMut(usize, usize, &Pair<S>),
) -> Result<(), Failure> {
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
    for i in 0..rows.size() {
        let a = rows.owner(i);
        let mi = count(i);
        // Fallback corrections (including parameter seeds) are ordered.
        for j in 0..rows.size() {
            let b = rows.owner(j);
            let (l, energy) = if let Some(groups) = &p.fixed.groups {
                if excluded(p, a, b) {
                    continue;
                }
                let pair = groups.pair(i, j);
                let mut e =
                    geometric_energy(groups.rows[i].epsilon, groups.rows[j].epsilon, i == j)?
                        * (1. - pair.k);
                if !groups.phi.is_empty() {
                    e *= (groups.phi[a] * groups.phi[b]).sqrt()
                }
                (c(pair.l), c(e))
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
                        let ei = project(&p.dispersion_energy_over_k[i]);
                        let ej = project(&p.dispersion_energy_over_k[j]);
                        let fixed_i = fixed_energy || fixed(std::slice::from_ref(&ei));
                        let e = if fixed_i
                            && i != j
                            && ei.center() != S::Real::ZERO
                            && ej.center() != S::Real::ZERO
                            && (fixed_energy || fixed(std::slice::from_ref(&ej)))
                        {
                            S::constant((ei.center() * ej.center()).sqrt())
                        } else if i == j
                            && ei.center() > S::Real::ZERO
                            && fixed_i
                            && (ei.center() * ei.center()).is_finite()
                            && ei.center() * ei.center() >= S::Real::from_f64(f64::MIN_POSITIVE)
                        {
                            ei
                        } else {
                            geometric_energy(ei, ej, i == j)?
                        };
                        e * (S::ONE - k)
                    },
                )
            };
            let mut s = c(0.5) * (project(&g.sigma[i]) + project(&g.sigma[j]));
            if live(l) {
                s *= S::ONE - l;
            }

            visit(
                a,
                b,
                &Pair {
                    counts: [mi, count(j)],
                    sigma: s,
                    energy,
                    t: &t,
                    t2: &t2,
                },
            );
        }
    }
    Ok(())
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
        grad,
        hessian,
        row,
        jacobian,
    } = scratch;
    let n = x.len();
    let mut value = [Jet::ZERO; 2];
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
    visit_pairs(t, input, geometry, true, project, |a, b, pair| {
        let xa = x[a].center();
        let xb = x[b].center();
        let xx = xa * xb;
        let fixed_pair =
            fixed(std::slice::from_ref(&pair.sigma)) && fixed(std::slice::from_ref(&pair.energy));
        let c = pair.scaled_center(S::Real::ONE, fixed_pair, isothermal);
        // Pressure must agree bitwise with labelled sweeps. Keep the
        // original scalar multiplication order at the center only.
        let e = pair.energy.center();
        let w = weighted(xx, pair.counts.map(Scalar::center), pair.sigma.center(), e);
        let centers = [w / thermal.center(), w * e / pair.t2.center()];
        // Separating x from the coefficient changes where gradual
        // underflow occurs. Keep trace products on the ordered path.
        let tiny = S::Real::from_f64(f64::MIN_POSITIVE);
        if xa != S::Real::ZERO && xb != S::Real::ZERO && pair.energy.center() != S::Real::ZERO {
            lost_range |= xx.abs() < tiny || centers.iter().any(|v| v.abs() < tiny);
        }
        for k in 0..2 {
            value[k].set(0, value[k].get(0) + centers[k]);
            for lane in 1..N {
                value[k].set(lane, value[k].get(lane) + c[k].get(lane) * xx);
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
fn integrals<S: Lanes>(e: S, m: S, table: Option<&Table<S::Real>>) -> [S; 3] {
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
    let pair = |k: usize| match table {
        Some((a, b)) => (S::constant(a[k]), S::constant(b[k])),
        None => (entry(A0[k], A1[k], A2[k]), entry(B0[k], B1[k], B2[k])),
    };
    let (mut i1, mut i2) = pair(6);
    for k in (0..6).rev() {
        let (a, b) = pair(k);
        i1 = i1 * e + a;
        i2 = i2 * e + b;
    }
    let e2 = e * e;
    let e3 = e2 * e;
    let e4 = e3 * e;
    let w = S::ONE - e;
    let d = w * (c(2.) - e);
    let c1 = S::ONE
        / (S::ONE
            + m * (c(8.) * e - c(2.) * e2) / (w * w * w * w)
            + (S::ONE - m) * (c(20.) * e - c(27.) * e2 + c(12.) * e3 - c(2.) * e4) / (d * d));
    [i1, i2, c1]
}

// The local chart has raw first derivatives (eta, m) and, at order two,
// the lower triangle (eta-eta, m-eta, m-m). Include curvature of each
// input as well as the pullback of the local Hessian.
fn lift<S: Lanes, L: Lanes<Real = S::Real>>(v: L, e: &S, m: &S) -> S {
    let mut out = S::constant(v.get(0));
    let (de, dm) = (v.get(1), v.get(2));
    for i in 0..S::AXES {
        let k = S::first_lane(i);
        out.set(k, de * e.get(k) + dm * m.get(k));
    }
    S::pairs(|k, i, j| {
        let (a, b) = (S::first_lane(i), S::first_lane(j));
        out.set(
            k,
            de * e.get(k)
                + dm * m.get(k)
                + (v.get(3) * e.get(a) + v.get(4) * m.get(a)) * e.get(b)
                + (v.get(4) * e.get(a) + v.get(5) * m.get(a)) * m.get(b),
        );
    });
    out
}

fn local_integrals<S: Lanes>(g: &Geometry<S>) -> Option<[S; 3]> {
    let (e, m) = (&g.eta, &g.mean_count);
    if !e.is_finite() || !m.is_finite() {
        return None;
    }
    let mut result = if S::DEGREE == 1 {
        integrals(
            FirstJet::<_, 3>::seed(e.get(0), 0),
            FirstJet::seed(m.get(0), 1),
            None,
        )
        .map(|v| lift(v, e, m))
    } else {
        integrals(
            StateJet::<_, 6>::seed(e.get(0), 0),
            StateJet::seed(m.get(0), 1),
            None,
        )
        .map(|v| lift(v, e, m))
    };
    // The pressure tangent must round exactly as in a labelled volume
    // sweep, including the divisions in C1 and Horner accumulation.
    if let Some(k) = (0..S::AXES).map(S::first_lane).find(|&k| {
        e.get(k) != S::Real::ZERO
            && m.get(k) == S::Real::ZERO
            && g.t.get(k) == S::Real::ZERO
            && g.x.iter().all(|x| x.get(k) == S::Real::ZERO)
    }) {
        let density = |v: &S| Jet::from_lanes([v.get(0), v.get(k)]);
        for (v, ordered) in result
            .iter_mut()
            .zip(integrals(density(e), density(m), None))
        {
            v.set(k, ordered.get(1));
        }
    }
    result.iter().all(|v| v.is_finite()).then_some(result)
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
        scratch: &mut Scratch<S::Real>,
    ) -> Result<Self, Failure> {
        let axis = ThermalAxis::of(t, x, p);
        Ok(Self {
            constant: fixed(std::slice::from_ref(&g.mean_count))
                .then(|| coefficients(g.mean_count.get(0))),
            // Use the same packed-chart and support guards as local moments.
            // Scalar and labelled jets already fit in at most four lanes
            // through order two. Taylor coefficients are factorial-scaled.
            local: axis.is_some(),
            moments: moments_into(t, x, p, g, scratch, axis)?,
        })
    }
    pub(crate) fn evaluate(&self, g: &Geometry<S>) -> Result<DispersionTerms<S>, Failure> {
        let c = S::from_f64;
        let m = g.mean_count;
        let [i1, i2, c1] = if S::AXES != 0
            && self.local
            && let Some(v) = local_integrals(g)
        {
            v
        } else {
            integrals(g.eta, m, self.constant.as_ref())
        };
        let [first, second] = self.moments;
        let energy = c(-2. * PI) * g.r * i1 * first - c(PI) * g.r * m * c1 * i2 * second;
        if !energy.is_finite() {
            return Err(Failure::Arithmetic("nonfinite dispersion"));
        }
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
        scratch: &mut Scratch<S::Real>,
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
        assert!(local_integrals(&g).is_none());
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
            .zip(general_moments(&t, &x, &p, &large).unwrap())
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
            let reference = general_moments(&t, &x, &p, &g).unwrap();
            for (a, b) in actual.into_iter().zip(reference) {
                assert_ne!(a.get(lane), 0.);
                assert_eq!(a.lanes(), b.lanes());
            }
        }
    }
}
