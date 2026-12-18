//! Density-regular neutral sphere and chain departures.
use crate::geometry::{Geometry, segment_view};
use epcsaft_core::{Failure, Parameters, Scalar};
#[derive(Debug, Clone, Copy)]
pub struct HardChainTerms<S> {
    pub sphere: S,
    pub chain: S,
}
pub fn contact_departure<S: Scalar>(h: S, zeta2: S, eta: S) -> S {
    let inv_w = (S::ONE - eta).recip();
    let u = h * zeta2 * inv_w;
    (eta + u * (S::from_f64(3.) + S::from_f64(2.) * u)) * inv_w
}
pub fn evaluate<S: Scalar>(
    x: &[S],
    p: &Parameters<S>,
    g: &Geometry<S>,
) -> Result<HardChainTerms<S>, Failure> {
    let [m0, m1, m2, m3] = g.m_moments;
    let shape = g.ratio * g.ratio * (m2 / m0);
    let contact = m1 * m2 / (m0 * m3);
    let eta = g.eta;
    let w = S::ONE - eta;
    let sphere = S::from_f64(3.) * contact * eta / w
        + shape * eta / (w * w)
        + (shape - S::ONE) * (-eta).log1p();
    let mut chain = m0 * sphere;
    let rows = segment_view(p);
    for (i, j, count) in rows.bonds() {
        let h = if i == j {
            g.d[i] / S::from_f64(2.)
        } else {
            g.d[i] * g.d[j] / (g.d[i] + g.d[j])
        };
        chain -= x[rows.owner(i)] * count * contact_departure(h, g.zeta[2], eta).log1p();
    }
    if !chain.is_finite() {
        return Err(Failure::Arithmetic("nonfinite hard chain"));
    }
    Ok(HardChainTerms { sphere, chain })
}

#[test]
fn contact_actions_at_density_limits() {
    use epcsaft_core::{Jet, numerical_policy::CLOSE_PACKING_FRACTION};
    type J = Jet<f64, 32>;
    let h = J::seed(1.7, &[0.1, 0., 0., 0., 0.]);
    for density in [0., 1e-14, CLOSE_PACKING_FRACTION.value.next_down()] {
        let eta = J::seed(density, &[0., 1., 1., 1., 1.]);
        let z = eta / J::constant(3.);
        let w = J::ONE - eta;
        let reference = eta / w
            + J::constant(3.) * h * z / (w * w)
            + J::constant(2.) * h * h * z * z / (w * w * w);
        let actual = contact_departure(h, z, eta);
        for (&v, &r) in actual.lanes().iter().zip(reference.lanes()) {
            assert!((v - r).abs() <= 1e-12 * r.abs().max(v.abs()), "{v} vs {r}");
        }
    }
}
