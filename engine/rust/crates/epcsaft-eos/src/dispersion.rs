//! Dispersion integrals and the sparse molality correction.
use crate::geometry::{Geometry, law_value, live, molecular_ion, pair_correction, segment_view};
use epcsaft_core::{
    Failure, Parameters, Scalar,
    implicit::Lanes,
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
pub fn coefficients<S: Scalar>(m: S) -> ([S; 7], [S; 7]) {
    let c = S::from_f64;
    let f = (m - S::ONE) / m;
    let h = f * (m - c(2.)) / m;
    let table = |a: [f64; 7], b: [f64; 7], d: [f64; 7]| {
        std::array::from_fn(|i| c(a[i]) + f * c(b[i]) + h * c(d[i]))
    };
    (table(A0, A1, A2), table(B0, B1, B2))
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
pub fn correction<S: Scalar>(
    t: S,
    p: &Parameters<S>,
    g: &Geometry<S>,
    i: usize,
    j: usize,
) -> Result<S, Failure> {
    let k = pair_correction(TemperatureLaw::Kij, i, j, t, p, &g.laws)?;
    let n = p.component_count();
    if let Some([a, b]) = g.pathway_weights
        && let Some(other) = law_value(
            TemperatureLaw::KijComplement,
            i.min(j) * n + i.max(j),
            n,
            &g.laws,
            p,
            t,
        )?
    {
        return Ok(a * k + b * other);
    }
    Ok(k)
}
pub fn moments<S: Lanes>(
    t: S,
    x: &[S],
    p: &Parameters<S>,
    g: &Geometry<S>,
) -> Result<[S; 2], Failure> {
    let rows = segment_view(p);
    let c = S::from_f64;
    let (mut first, mut second) = (S::ZERO, S::ZERO);
    for i in 0..rows.size() {
        for j in 0..rows.size() {
            let (a, b) = (rows.owner(i), rows.owner(j));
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
                let l = pair_correction(TemperatureLaw::Lij, i, j, t, p, &g.laws)?;
                let k = correction(t, p, g, i, j)?;
                (
                    l,
                    if excluded(p, i, j) {
                        S::ZERO
                    } else {
                        geometric_energy(rows.energy(i), rows.energy(j), i == j)? * (S::ONE - k)
                    },
                )
            };
            let s = c(0.5) * (g.sigma[i] + g.sigma[j]) * (S::ONE - l);
            let w = x[a] * x[b] * rows.count(i) * rows.count(j) * s * s * s;
            first += w * energy / t;
            second += w * energy * energy / (t * t);
        }
    }
    Ok([first, second])
}
pub fn evaluate<S: Lanes>(
    t: S,
    x: &[S],
    p: &Parameters<S>,
    g: &Geometry<S>,
) -> Result<DispersionTerms<S>, Failure> {
    Fixed::new(t, x, p, g)?.evaluate(g)
}

pub(crate) struct Fixed<S> {
    coefficients: ([S; 7], [S; 7]),
    moments: [S; 2],
}
impl<S: Lanes> Fixed<S> {
    pub(crate) fn new(t: S, x: &[S], p: &Parameters<S>, g: &Geometry<S>) -> Result<Self, Failure> {
        Ok(Self {
            coefficients: coefficients(g.mean_count),
            moments: moments(t, x, p, g)?,
        })
    }
    pub(crate) fn evaluate(&self, g: &Geometry<S>) -> Result<DispersionTerms<S>, Failure> {
        let c = S::from_f64;
        let e = g.eta;
        let m = g.mean_count;
        let (a, b) = &self.coefficients;
        let horner = |a: &[S; 7]| a[..6].iter().rev().fold(a[6], |v, &k| v * e + k);
        let i1 = horner(a);
        let i2 = horner(b);
        let e2 = e * e;
        let e3 = e2 * e;
        let e4 = e3 * e;
        let w = S::ONE - e;
        let d = w * (c(2.) - e);
        let c1 = S::ONE
            / (S::ONE
                + m * (c(8.) * e - c(2.) * e2) / (w * w * w * w)
                + (S::ONE - m) * (c(20.) * e - c(27.) * e2 + c(12.) * e3 - c(2.) * e4) / (d * d));
        let [first, second] = self.moments;
        let energy = c(-2.) * c(PI) * g.r * i1 * first - c(PI) * g.r * m * c1 * i2 * second;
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
