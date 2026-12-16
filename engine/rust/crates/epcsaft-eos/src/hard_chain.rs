//! Density-regular neutral sphere and chain departures.
use crate::geometry::{Geometry, segment_view};
use epcsaft_core::{Failure, Parameters, Scalar};
#[derive(Debug, Clone, Copy)]
pub struct HardChainTerms<S> {
    pub sphere: S,
    pub chain: S,
}
pub fn contact_departure<S: Scalar>(h: S, zeta2: S, eta: S) -> S {
    let w = S::ONE - eta;
    eta / w
        + S::from_f64(3.) * h * zeta2 / (w * w)
        + S::from_f64(2.) * h * h * zeta2 * zeta2 / (w * w * w)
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
