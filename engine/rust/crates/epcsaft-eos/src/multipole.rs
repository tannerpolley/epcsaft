//! Neutral DD, QQ and ordered DQ35 contributions.
//! Table digits follow Gross & Vrabec (2006), Gross (2005), and the
//! transposed DQ35 convention in FeOs 0.10.1 (ADR 0014).
use crate::{
    dispersion::geometric_energy,
    geometry::{Geometry, live},
};
use epcsaft_core::{
    Failure, Parameters, Scalar,
    implicit::Lanes,
    physical_constants::{DIPOLE_UNIT_SQUARED_J_ANGSTROM3, PARTICLE_THERMAL_ENERGY_J_PER_K, PI},
};
type Table = [[f64; 5]; 3];
const DIPOLE_A: Table = [
    [0.3043504, -0.1358588, 1.4493329, 0.3556977, -2.0653308],
    [0.9534641, -1.8396383, 2.0131180, -7.3724958, 8.2374135],
    [-1.1610080, 4.5258607, 0.9751222, -12.281038, 5.9397575],
];
const DIPOLE_B: Table = [
    [0.2187939, -1.1896431, 1.1626889, 0.0, 0.0],
    [-0.5873164, 1.2489132, -0.5085280, 0.0, 0.0],
    [3.4869576, -14.915974, 15.372022, 0.0, 0.0],
];
const DIPOLE_C: Table = [
    [-0.0646774, 0.1975882, -0.8087562, 0.6902849, 0.0],
    [-0.9520876, 2.9924258, -2.3802636, -0.2701261, 0.0],
    [-0.6260979, 1.2924686, 1.6542783, -3.4396744, 0.0],
];
const QUADRUPOLE_A: Table = [
    [1.2378308, 2.4355031, 1.6330905, -1.6118152, 6.9771185],
    [1.2854109, -11.465615, 22.086893, 7.4691383, -17.197772],
    [1.7942954, 0.7695103, 7.2647923, 94.486699, -77.148458],
];
const QUADRUPOLE_B: Table = [
    [0.4542718, -4.5016264, 3.5858868, 0.0, 0.0],
    [-0.8137340, 10.064030, -10.876631, 0.0, 0.0],
    [6.8682675, -5.1732238, -17.240207, 0.0, 0.0],
];
const QUADRUPOLE_C: Table = [
    [-0.5000437, 6.5318692, -16.014780, 14.425970, 0.0],
    [2.0002094, -6.7838658, 20.383246, -10.895984, 0.0],
    [3.1358271, 7.2475888, 3.0759478, 0.0, 0.0],
];
const DQ_A: Table = [
    [0.697094963, -0.633554144, 2.945509028, -1.467027314, 0.],
    [-0.673459279, -1.425899106, 4.19441392, 1.0266216, 0.],
    [0.670340770, -4.338471826, 7.234168360, 0., 0.],
];
const DQ_B: Table = [
    [-0.484038322, 1.970405465, -2.118572671, 0., 0.],
    [0.67651011, -3.013867512, 0.46742656, 0., 0.],
    [-1.167560146, 2.13488432, 0., 0., 0.],
];
const DQ_C: Table = [
    [0.795009692, 3.386863396, 0.475106328, 0., 0.],
    [-2.099579397, -5.941376392, -0.178820384, 0., 0.],
    [0., 0., 0., 0., 0.],
];
#[derive(Debug, Clone, Copy)]
pub struct PolarTerm<S> {
    pub a2: S,
    pub a3: S,
    pub value: S,
}
impl<S: Scalar> Default for PolarTerm<S> {
    fn default() -> Self {
        Self {
            a2: S::ZERO,
            a3: S::ZERO,
            value: S::ZERO,
        }
    }
}
#[derive(Debug, Clone, Copy)]
pub struct PolarTerms<S> {
    pub dd: PolarTerm<S>,
    pub qq: PolarTerm<S>,
    pub dq: PolarTerm<S>,
}
impl<S: Scalar> PolarTerms<S> {
    pub fn total(&self) -> S {
        self.dd.value + self.qq.value + self.dq.value
    }
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GuardCause {
    SimultaneousZero,
    Pole,
    UnresolvedVirial,
}
#[derive(Debug, Clone)]
pub struct Guard<S> {
    pub family: &'static str,
    pub entrant: Option<usize>,
    pub occupied: bool,
    pub t: S,
    pub rho: S,
    pub a2: S,
    pub a3: S,
    pub denominator: S,
    pub cause: Option<GuardCause>,
}
#[derive(Debug, Clone)]
struct Moments<S> {
    carriers: Vec<usize>,
    reduced: Vec<S>,
    occupied: bool,
}
impl<S> Default for Moments<S> {
    fn default() -> Self {
        Self {
            carriers: vec![],
            reduced: vec![],
            occupied: false,
        }
    }
}
#[derive(Debug, Clone)]
pub struct PolarWork<S> {
    d: Moments<S>,
    q: Moments<S>,
    m: Vec<S>,
    sums: Vec<[S; 2]>,
    pub guards: Vec<Guard<S>>,
    pub support: Vec<bool>,
}
impl<S> Default for PolarWork<S> {
    fn default() -> Self {
        Self {
            d: Moments::default(),
            q: Moments::default(),
            m: vec![],
            sums: vec![],
            guards: vec![],
            support: vec![],
        }
    }
}
// Equality belongs to the capped value branch. A direction moving across
// that corner has no two-sided derivative on occupied support.
fn cap_tie<S: Lanes>(v: S, cap: S, cause: &str) -> Result<(), Failure> {
    if v.center() == cap.center() && (1..S::COUNT).any(|i| v.get(i) != S::Real::ZERO) {
        return Err(Failure::Unavailable {
            order: S::DEGREE,
            cause: cause.into(),
        });
    }
    Ok(())
}
fn times<S: Scalar>(mut v: S, f: S, n: usize) -> S {
    for _ in 0..n {
        v *= f
    }
    v
}
fn coefficients<S: Scalar>(a: &Table, b: Option<&Table>, m: S, e: S) -> [S; 5] {
    let c = S::from_f64;
    let f = (m - S::ONE) / m;
    let h = f * (m - c(2.)) / m;
    std::array::from_fn(|n| {
        let interpolate = |a: &Table| c(a[0][n]) + f * c(a[1][n]) + h * c(a[2][n]);
        let mut k = interpolate(a);
        if let Some(b) = b {
            k += interpolate(b) * e
        }
        k
    })
}
fn polynomial<S: Scalar>(coeff: &[S; 5], eta: S) -> S {
    let mut sum = S::ZERO;
    for &k in coeff.iter().rev() {
        sum *= eta;
        sum += k;
    }
    sum
}
fn integral<S: Scalar>(a: &Table, b: Option<&Table>, m: S, e: S, eta: S) -> S {
    polynomial(&coefficients(a, b, m, e), eta)
}

// One carrier needs one pair and one triplet. Keep these density-independent
// factors along an isotherm without storing cubic tables for large mixtures.
pub(crate) struct Like<S> {
    pair: (S, [S; 5], Option<S>),
    triple: (S, [S; 5]),
}
impl<S: Scalar> Like<S> {
    fn sums(&self, eta: S) -> [S; 2] {
        let mut second = self.pair.0 * polynomial(&self.pair.1, eta);
        if let Some(correction) = self.pair.2 {
            second *= correction;
        }
        [second, self.triple.0 * polynomial(&self.triple.1, eta)]
    }
}
struct State<'a, S> {
    t: S,
    x: &'a [S],
    p: &'a Parameters<S>,
    g: &'a Geometry<S>,
    sigma: &'a [S],
}
impl<S: Lanes> State<'_, S> {
    fn moments(
        &self,
        moments: &mut Moments<S>,
        moment: &[S],
        count: &[f64],
        power: usize,
    ) -> Result<(), Failure> {
        moments.carriers.clear();
        moments.reduced.clear();
        moments.occupied = false;
        if moment.is_empty() {
            return Ok(());
        }
        if count.len() != self.x.len() || moment.len() != self.x.len() {
            return Err(Failure::Shape("polar moment count"));
        }
        let scale = S::from_f64(DIPOLE_UNIT_SQUARED_J_ANGSTROM3)
            / S::from_f64(PARTICLE_THERMAL_ENERGY_J_PER_K);
        moments.reduced.resize(self.x.len(), S::ZERO);
        for (i, &v) in moment.iter().enumerate() {
            if count[i] == 0. || !live(v) {
                continue;
            }
            moments.carriers.push(i);
            moments.occupied |= self.x[i].center() > S::Real::ZERO;
            moments.reduced[i] = S::from_f64(count[i]) * v * v * scale
                / times(self.t * self.p.segment_count[i], self.sigma[i], power);
        }
        Ok(())
    }
    fn energy(&self, i: usize, j: usize) -> Result<S, Failure> {
        let e = &self.p.dispersion_energy_over_k;
        Ok(geometric_energy(e[i], e[j], i == j)? / self.t)
    }
    fn resum(
        &self,
        family: &'static str,
        entrant: Option<usize>,
        occupied: bool,
        [b, c]: [S; 2],
        [second, third]: [S; 2],
        guards: &mut Vec<Guard<S>>,
    ) -> Result<PolarTerm<S>, Failure> {
        let r = self.g.r;
        let a2 = b * r * second;
        let a3 = c * r * r * third;
        let vacuum = r.center() == S::Real::ZERO;
        let u = b * second;
        let v = c * third;
        let denominator = if vacuum { u - r * v } else { a2 - a3 };
        let cause = if !occupied || denominator.center() != S::Real::ZERO {
            None
        } else if vacuum {
            Some(GuardCause::UnresolvedVirial)
        } else if a2.center() == S::Real::ZERO {
            Some(GuardCause::SimultaneousZero)
        } else {
            Some(GuardCause::Pole)
        };
        guards.push(Guard {
            family,
            entrant,
            occupied,
            t: self.t,
            rho: self.g.rho,
            a2,
            a3,
            denominator,
            cause,
        });
        if let Some(cause) = cause {
            let detail = format!(
                "{family} {cause:?} entrant={entrant:?} T={:?} rho={:?} a2={:?} a3={:?}",
                self.t.center(),
                self.g.rho.center(),
                a2.center(),
                a3.center()
            );
            return Err(if vacuum || entrant.is_some() {
                Failure::Unavailable {
                    order: S::DEGREE,
                    cause: detail,
                }
            } else {
                Failure::Domain(detail)
            });
        }
        let value = match (vacuum, occupied) {
            (true, false) => r * (u + r * v),
            (true, true) => r * u * u / denominator,
            (false, false) => a2,
            (false, true) => a2 * a2 / denominator,
        };
        if !value.is_finite() {
            return Err(Failure::Arithmetic("nonfinite polar energy"));
        }
        Ok(PolarTerm { a2, a3, value })
    }
    fn like(
        &self,
        moments: &Moments<S>,
        quad: bool,
        cached: Option<&mut Option<Like<S>>>,
        guards: &mut Vec<Guard<S>>,
    ) -> Result<PolarTerm<S>, Failure> {
        if moments.carriers.is_empty() {
            return Ok(PolarTerm::default());
        }
        let (a, b, d, power) = if quad {
            (&QUADRUPOLE_A, &QUADRUPOLE_B, &QUADRUPOLE_C, 5)
        } else {
            (&DIPOLE_A, &DIPOLE_B, &DIPOLE_C, 3)
        };
        let c = S::from_f64;
        let two = S::ONE + S::ONE;
        let half = c(0.5);
        let pi = c(PI);
        let (family, factors) = if quad {
            ("QQ", [c(-9.) * pi / c(16.), c(9.) * pi * pi / c(16.)])
        } else {
            ("DD", [-pi, c(-4.) * pi * pi / c(3.)])
        };
        if let Some(Some(prepared)) = cached.as_deref() {
            return self.resum(
                family,
                None,
                moments.occupied,
                factors,
                prepared.sums(self.g.eta),
                guards,
            );
        }
        let mut cached = cached.filter(|_| moments.carriers.len() == 1);
        let m = &self.p.segment_count;
        let s = self.sigma;
        let x = self.x;
        let q = &moments.reduced;
        let mut second = S::ZERO;
        let mut third = S::ZERO;
        for &i in &moments.carriers {
            let vi = times(s[i], s[i], power - 1);
            for &j in &moments.carriers {
                let vj = times(s[j], s[j], power - 1);
                let ij = half * (s[i] + s[j]);
                let pair = m[i] * m[j];
                if !quad && live(x[i]) && live(x[j]) {
                    cap_tie(pair, two * two, "DD chain cap at pair")?;
                }
                let length = if quad || pair.center() < (two * two).center() {
                    pair.sqrt()
                } else {
                    two
                };
                let j2 = coefficients(a, Some(b), length, self.energy(i, j)?);
                let weight = x[i] * x[j] * vi * vj / times(ij, ij, 2 * power - 4) * q[i] * q[j];
                let mut term = weight * polynomial(&j2, self.g.eta);
                let slot = i * x.len() + j;
                let correction = (quad
                    && self
                        .p
                        .fixed
                        .k_ij_qq_declared
                        .get(slot)
                        .is_some_and(|&v| v != 0))
                .then(|| S::ONE - self.p.k_ij_qq[slot]);
                if let Some(correction) = correction {
                    term *= correction;
                }
                second += term;
                for &k in &moments.carriers {
                    let product = pair * m[k];
                    if !quad && live(x[i]) && live(x[j]) && live(x[k]) {
                        cap_tie(product, two * two * two, "DD chain cap at triplet")?;
                    }
                    let mean = if quad || product.center() < (two * two * two).center() {
                        (product.log() / c(3.)).exp()
                    } else {
                        two
                    };
                    let j3 = coefficients(d, None, mean, S::ZERO);
                    let triplet = ij * half * (s[i] + s[k]) * half * (s[j] + s[k]);
                    let scale = times(x[i] * x[j] * x[k] * vi * vj, s[k], power)
                        / times(triplet, triplet, power - 3)
                        * q[i]
                        * q[j]
                        * q[k];
                    third += scale * polynomial(&j3, self.g.eta);
                    if let Some(slot) = cached.take() {
                        *slot = Some(Like {
                            pair: (weight, j2, correction),
                            triple: (scale, j3),
                        });
                    }
                }
            }
        }
        self.resum(
            family,
            None,
            moments.occupied,
            factors,
            [second, third],
            guards,
        )
    }
    fn cross(&self, w: &mut PolarWork<S>) -> Result<PolarTerm<S>, Failure> {
        let PolarWork {
            d,
            q,
            m,
            sums,
            guards,
            ..
        } = w;
        let mut result = PolarTerm::default();
        if d.carriers.is_empty() || q.carriers.is_empty() {
            return Ok(result);
        }
        let x = self.x;
        let n = x.len();
        let s = self.sigma;
        let p = self.p;
        let c = S::from_f64;
        let face = d.occupied != q.occupied && self.g.r.center() != S::Real::ZERO;
        let entrants = if d.occupied { &q.carriers } else { &d.carriers };
        if face {
            match entrants.iter().filter(|&&i| live(x[i])).count() {
                0 => return Ok(result),
                1 => {}
                _ => {
                    return Err(Failure::Unavailable {
                        order: S::DEGREE,
                        cause: "multiple entering carriers".into(),
                    });
                }
            }
        }
        let two = S::ONE + S::ONE;
        m.clear();
        m.extend(
            p.segment_count
                .iter()
                .map(|&v| if v.center() < two.center() { v } else { two }),
        );
        sums.clear();
        sums.resize(if face { n } else { 1 }, [S::ZERO; 2]);
        for &i in &d.carriers {
            for &k in &q.carriers {
                let (slot, weight) = if !face {
                    (0, x[i] * x[k])
                } else if d.occupied {
                    (k, x[i])
                } else {
                    (i, x[k])
                };
                let ik = c(0.5) * (s[i] + s[k]);
                let j2 = integral(
                    &DQ_A,
                    Some(&DQ_B),
                    (m[i] * m[k]).sqrt(),
                    self.energy(i, k)?,
                    self.g.eta,
                );
                let roles = weight * d.reduced[i] * q.reduced[k];
                let mut pair =
                    roles * times(s[i], s[i], 2) * times(s[k], s[k], 4) / times(ik, ik, 4) * j2;
                let index = i * n + k;
                if p.fixed
                    .k_ij_mu_q_declared
                    .get(index)
                    .is_some_and(|&v| v != 0)
                {
                    pair *= S::ONE - p.k_ij_mu_q[index]
                }
                sums[slot][0] += pair;
                for j in 0..n {
                    if p.fixed.dipole_count[j] == 0. && p.fixed.quadrupole_count[j] == 0. {
                        continue;
                    }
                    let middle = d.reduced[j] + c(1.1937350) * q.reduced[j];
                    let length = ((m[i] * m[j] * m[k]).log() / c(3.)).exp();
                    let j3 = integral(&DQ_C, None, length, S::ZERO, self.g.eta);
                    let sizes = s[i] * s[j] * s[k];
                    let mixed = ik * (c(0.5) * (s[i] + s[j])) * (c(0.5) * (s[j] + s[k]));
                    sums[slot][1] +=
                        roles * x[j] * middle * times(sizes, sizes, 3) / (mixed * mixed) * j3;
                }
            }
        }
        let factors = [c(-9.) * c(PI) / c(4.), c(PI) * c(PI)];
        if !face {
            return self.resum(
                "DQ",
                None,
                d.occupied && q.occupied,
                factors,
                sums[0],
                guards,
            );
        }
        for &i in entrants {
            if !live(x[i]) {
                continue;
            }
            let term = self.resum("DQ", Some(i), true, factors, sums[i], guards)?;
            result.a2 += x[i] * term.a2;
            result.a3 += x[i] * term.a3;
            result.value += x[i] * term.value;
        }
        Ok(result)
    }
}
/// Fixed mole fractions for the independent density-interval pole checks.
pub struct PolarPath<S> {
    p: Parameters<S>,
    t: S,
    x: Vec<S>,
    g: Geometry<S>,
    work: PolarWork<S>,
    fixed: [Option<Like<S>>; 2],
    ready: bool,
}
impl<S: Lanes> PolarPath<S> {
    pub fn new(t: S, x: Vec<S>, p: Parameters<S>) -> Self {
        Self {
            p,
            t,
            x,
            g: Default::default(),
            work: Default::default(),
            fixed: [None, None],
            ready: false,
        }
    }
    pub fn at(&mut self, rho: S) -> Result<(PolarTerms<S>, S), Failure> {
        if self.ready {
            crate::geometry::update_density(rho, &mut self.g)?;
        } else {
            crate::geometry::prepare(
                self.t,
                rho,
                &self.x,
                &self.p,
                crate::geometry::Mode::Physical,
                &mut self.g,
            )?;
            self.ready = true;
        }
        Ok((
            evaluate_path(
                self.t,
                &self.x,
                &self.p,
                &self.g,
                &mut self.work,
                Some(&mut self.fixed),
            )?,
            self.g.r,
        ))
    }
}
pub fn evaluate<S: Lanes>(
    t: S,
    x: &[S],
    p: &Parameters<S>,
    g: &Geometry<S>,
    w: &mut PolarWork<S>,
) -> Result<PolarTerms<S>, Failure> {
    evaluate_path(t, x, p, g, w, None)
}

pub(crate) fn record_support<S: Scalar>(x: &[S], w: &mut PolarWork<S>) {
    w.guards.clear();
    w.support.clear();
    w.support
        .extend(x.iter().map(|v| v.center() > S::Real::ZERO));
}

pub(crate) fn evaluate_path<S: Lanes>(
    t: S,
    x: &[S],
    p: &Parameters<S>,
    g: &Geometry<S>,
    w: &mut PolarWork<S>,
    mut fixed: Option<&mut [Option<Like<S>>; 2]>,
) -> Result<PolarTerms<S>, Failure> {
    record_support(x, w);
    let sigma = if p.fixed.groups.is_some() {
        &p.sigma_constant
    } else {
        &g.sigma
    };
    if p.fixed.dipole_chain_policy == epcsaft_core::parameters::DipoleChainPolicy::RequireAtMostTwo
        && p.dipole_moment_dipole_unit
            .iter()
            .zip(&p.fixed.dipole_count)
            .zip(&p.segment_count)
            .any(|((&v, &count), &m)| {
                count > 0. && live(v) && m.center() > S::Real::ONE + S::Real::ONE
            })
    {
        return Err(Failure::Declaration(
            "dipole requires segment count at most two".into(),
            None,
        ));
    }
    let state = State { t, x, p, g, sigma };
    // A stored pair implies the fixed carrier moments and caps for both
    // families have already been prepared on this path.
    if !fixed
        .as_ref()
        .is_some_and(|pair| pair.iter().any(Option::is_some))
    {
        state.moments(
            &mut w.d,
            &p.dipole_moment_dipole_unit,
            &p.fixed.dipole_count,
            3,
        )?;
        state.moments(
            &mut w.q,
            &p.quadrupole_moment_dipole_unit_angstrom,
            &p.fixed.quadrupole_count,
            5,
        )?;
        // A DQ carrier at two also touches its DD self-pair cap. Classify
        // the carrier corner first, as for the public parameter chart.
        if w.d.carriers.iter().any(|&i| live(x[i])) && w.q.carriers.iter().any(|&i| live(x[i])) {
            for &i in w.d.carriers.iter().chain(&w.q.carriers) {
                if live(x[i]) {
                    cap_tie(
                        p.segment_count[i],
                        S::ONE + S::ONE,
                        "DQ chain cap at carrier",
                    )?;
                }
            }
        }
    }
    Ok(PolarTerms {
        dd: state.like(
            &w.d,
            false,
            fixed.as_mut().map(|v| &mut v[0]),
            &mut w.guards,
        )?,
        qq: state.like(&w.q, true, fixed.map(|v| &mut v[1]), &mut w.guards)?,
        dq: state.cross(w)?,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_denominator_guards_keep_distinct_causes() {
        let p = Parameters::<f64>::default();
        let mut guards = vec![];
        for (r, pair, expected) in [
            (1., [0., 0.], GuardCause::SimultaneousZero),
            (1., [1., 1.], GuardCause::Pole),
            (0., [0., 1.], GuardCause::UnresolvedVirial),
        ] {
            let g = Geometry {
                r,
                ..Default::default()
            };
            let state = State {
                t: 300.,
                x: &[1.],
                p: &p,
                g: &g,
                sigma: &[],
            };
            assert!(
                state
                    .resum("QQ", None, true, [1., 1.], pair, &mut guards)
                    .is_err()
            );
            assert_eq!(guards.last().unwrap().cause, Some(expected));
        }
    }
}
