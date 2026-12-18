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
    let [first, second] = pair_sums::<S, false>(t, x, p, g)?;
    if first.is_finite() && second.is_finite() {
        Ok([first / t, second / (t * t)])
    } else {
        // Individually scaled terms can still sum to a finite result.
        pair_sums::<S, true>(t, x, p, g)
    }
}

fn pair_sums<S: Lanes, const SCALE_EACH: bool>(
    t: S,
    x: &[S],
    p: &Parameters<S>,
    g: &Geometry<S>,
) -> Result<[S; 2], Failure> {
    let rows = segment_view(p);
    let c = S::from_f64;
    let (mut first, mut second) = (S::ZERO, S::ZERO);
    for i in 0..rows.size() {
        let a = rows.owner(i);
        let xi = x[a] * rows.count(i);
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
                let l = pair_correction(TemperatureLaw::Lij, i, j, t, p, &g.laws)?;
                let k = correction(t, p, g, i, j)?;
                (
                    l,
                    if excluded(p, i, j) {
                        S::ZERO
                    } else {
                        let ei = rows.energy(i);
                        // Preserve the root's range failures for active energy columns.
                        let e = if i == j
                            && ei.center() > S::Real::ZERO
                            && (1..S::COUNT).all(|lane| ei.get(lane) == S::Real::ZERO)
                            && (ei.center() * ei.center()).is_finite()
                            && ei.center() * ei.center() >= S::Real::from_f64(f64::MIN_POSITIVE)
                        {
                            ei
                        } else {
                            geometric_energy(ei, rows.energy(j), i == j)?
                        };
                        e * (S::ONE - k)
                    },
                )
            };
            let mut s = c(0.5) * (g.sigma[i] + g.sigma[j]);
            if live(l) {
                s *= S::ONE - l;
            }
            let weighted = xi * x[b] * rows.count(j) * s * s * s * energy;
            if SCALE_EACH {
                first += weighted / t;
                second += weighted * energy / (t * t);
            } else {
                first += weighted;
                second += weighted * energy;
            }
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
                        pair_correction(TemperatureLaw::Lij, i, j, t, p, &g.laws).unwrap(),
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
            segment_count: vec![c(1.), c(2.), c(1.2)],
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
            for fraction in [1e-14, 0.3] {
                let y = J::seed(fraction, &[0., 0., 1.]);
                let x = [c(0.8) - y, y, c(0.2)];
                let actual = moments(t, &x, p, g).unwrap();
                for (a, b) in actual.into_iter().zip(ordered(t, &x, p, g)) {
                    for (&v, &r) in a.lanes().iter().zip(b.lanes()) {
                        assert!((v - r).abs() <= 1e-12 * r.abs().max(v.abs()), "{v} vs {r}");
                    }
                }
            }
        };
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
}
