//! Density-regular neutral sphere and chain departures.
use crate::geometry::{Geometry, ThermalAxis, fixed_segments, live, segment_view};
use epcsaft_core::{Failure, Jet, Parameters, Scalar, implicit::Lanes};
#[derive(Debug, Clone, Copy)]
pub struct HardChainTerms<S> {
    pub sphere: S,
    pub chain: S,
}
// Share the density-only quotient and denominators. Factoring h*zeta2/w
// out of the remaining numerators would change the labelled rounding order.
pub(crate) struct Contact<S> {
    base: S,
    zeta2: S,
    w2: S,
    w3: S,
}
impl<S: Scalar> Contact<S> {
    pub(crate) fn new(zeta2: S, eta: S) -> Self {
        let w = S::ONE - eta;
        let w2 = w * w;
        Self {
            base: eta / w,
            zeta2,
            w2,
            w3: w2 * w,
        }
    }
    pub(crate) fn departure(&self, h: &S) -> S {
        // A stationary diameter still multiplies live density lanes. Only
        // collapse the factors before zeta2, preserving both quotients.
        let (mut linear, mut quadratic) = if let Some(d) = h.constant_value()
            && d.is_finite()
        {
            (
                S::constant(S::Real::from_f64(3.) * d),
                S::constant(S::Real::from_f64(2.) * d * d),
            )
        } else {
            (S::from_f64(3.) * *h, S::from_f64(2.) * *h * *h)
        };
        linear *= self.zeta2;
        linear /= self.w2;
        quadratic *= self.zeta2;
        quadratic *= self.zeta2;
        quadratic /= self.w3;
        self.base + linear + quadratic
    }
}
pub fn contact_departure<S: Scalar>(h: S, zeta2: S, eta: S) -> S {
    Contact::new(zeta2, eta).departure(&h)
}
pub fn evaluate<S: Lanes>(
    x: &[S],
    p: &Parameters<S>,
    g: &Geometry<S>,
) -> Result<HardChainTerms<S>, Failure> {
    let [m0, m1, m2, m3] = g.m_moments;
    let shape = g.ratio * g.ratio * (m2 / m0);
    let contact = m1 * m2 / (m0 * m3);
    let eta = g.eta;
    let w = S::ONE - eta;
    let log_w = (-eta).log1p();
    let sphere =
        S::from_f64(3.) * contact * eta / w + shape * eta / (w * w) + (shape - S::ONE) * log_w;

    let initial = m0 * sphere;
    let chain = if S::DEGREE == 2
        && let Some(axis) = ThermalAxis::of(&g.t, x, p)
        && fixed_segments(p)
        && g.d.iter().all(|d| axis.contains(d))
    {
        let result = local_chain(initial, x, p, g, axis, log_w);
        if result.is_finite() {
            result
        } else {
            general_chain(initial, x, p, g)
        }
    } else {
        general_chain(initial, x, p, g)
    };
    if !chain.is_finite() {
        return Err(Failure::Arithmetic("nonfinite hard chain"));
    }
    Ok(HardChainTerms { sphere, chain })
}

fn bond_diameter<S: Scalar>(i: usize, j: usize, d: impl Fn(usize) -> S) -> S {
    if i == j {
        d(i) / S::from_f64(2.)
    } else {
        d(i) * d(j) / (d(i) + d(j))
    }
}

// An inactive self-bond contributes zero only if its logarithm is defined.
// Preserve arithmetic failures outside the ordinary finite range. Through
// degree five a log term contains at most five h²*zeta2² factors and
// distributes at most five derivative orders across those and eta. At
// 32 bits per center or derivative order this leaves over 200 binary
// exponent bits for multiplicities and denominators (1-eta > 1/4).
fn inactive_monomer<S: Lanes>(count: S, x: &S, d: &S, g: &Geometry<S>) -> bool {
    if live(count) || !x.is_finite() {
        return false;
    }
    let inputs = [d, &g.zeta[2], &g.eta];
    g.eta.center() < S::Real::from_f64(epcsaft_core::numerical_policy::CLOSE_PACKING_FRACTION.value)
        && inputs.iter().all(|v| v.get(0) >= S::Real::ZERO)
        && (0..S::COUNT).all(|k| {
            let bits = 32 * S::degree(k).max(1);
            let limit = S::Real::from_f64(f64::from_bits((1023 + bits as u64) << 52));
            inputs.iter().all(|v| v.get(k).abs() < limit)
        })
}

fn general_chain<S: Lanes>(mut chain: S, x: &[S], p: &Parameters<S>, g: &Geometry<S>) -> S {
    let contact = Contact::new(g.zeta[2], g.eta);
    let rows = segment_view(p);
    for (i, j, count) in rows.bonds() {
        if i == j && inactive_monomer(count, &x[rows.owner(i)], &g.d[i], g) {
            continue;
        }
        let h = if i == j
            && let Some(d) = g.d[i].constant_value()
            && d.is_finite()
        {
            S::constant(d / S::Real::from_f64(2.))
        } else {
            bond_diameter(i, j, |k| g.d[k])
        };
        chain -= x[rows.owner(i)] * count * contact.departure(&h).log1p();
    }

    chain
}

// With r=zeta2/(1-eta), the contact logarithm separates into
// -log(1-eta) + log(1+h*r) + log(1+2*h*r). Retain the original
// contact kernel at the center and contract its r derivatives once.
fn local_chain<S: Lanes>(
    mut chain: S,
    x: &[S],
    p: &Parameters<S>,
    g: &Geometry<S>,
    axis: ThermalAxis,
    log: S,
) -> S {
    let rows = segment_view(p);
    let eta = g.eta;
    let r = g.zeta[2] / (S::ONE - eta);
    let r0 = r.center();
    // Pressure is compared bit for bit across packed and parameter
    // sweeps. Carry the pure density tangent in the original contact
    // evaluation so that its division and accumulation order is identical.
    let volume = (0..S::AXES).map(S::first_lane).find(|&k| {
        eta.get(k) != S::Real::ZERO
            && g.t.get(k) == S::Real::ZERO
            && x.iter().chain(&g.d).all(|v| v.get(k) == S::Real::ZERO)
    });
    let density = |v: S| Jet::from_lanes([v.center(), volume.map_or(S::Real::ZERO, |k| v.get(k))]);
    let density_contact = Contact::new(density(g.zeta[2]), density(eta));
    let mut volume_slope = density(chain).get(1);
    let mut mass = S::ZERO;
    let mut slope = S::ZERO;
    let mut curvature = S::Real::ZERO;
    let one = S::Real::ONE;
    let two = one + one;
    for (i, j, count) in rows.bonds() {
        if i == j && inactive_monomer(count, &x[rows.owner(i)], &g.d[i], g) {
            continue;
        }
        let h = bond_diameter(i, j, |k| axis.project::<S, 4>(&g.d[k]));
        let h0 = h.center();
        let q = h0 * r0;
        let a = one / (one + q);
        let b = two / (one + two * q);
        let u = a + b;
        let v = -(a * a + b * b);
        let contact = density_contact.departure(&Jet::constant(h0)).log1p();
        let mut f = Jet::<S::Real, 4>::constant(contact.center());
        let dq = h.get(1) * r0;
        f.set(1, u * dq);
        let weight = x[rows.owner(i)] * count;
        volume_slope -= weight.center() * contact.get(1);
        mass += weight;
        f.set(3, u * (h.get(3) * r0) + v * dq * dq);
        // Multiplied by a zero-center increment below, so only the
        // value and first variation of the slope contribute.
        let fr = Jet::from_lanes([u * h0, u * h.get(1) + v * dq * h0]);
        curvature += weight.center() * v * h0 * h0;
        chain -= axis.product(&weight, &f);
        slope += axis.product(&weight, &fr);
    }
    let dr = r - S::constant(r0);
    chain += mass * (log - S::constant(log.center()));
    chain -= slope * dr;
    chain -= S::constant(curvature / two) * dr * dr;
    if let Some(k) = volume {
        chain.set(k, volume_slope);
    }
    chain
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
            assert_eq!(v.to_bits(), r.to_bits(), "{v} vs {r}");
        }
    }
}
