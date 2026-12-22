//! Pure critical correspondence on the molar volume chart, ALG-TRANSPORT.
use super::{Issue, J, projection::Projection};
use Issue::InvalidTransportReference as Invalid;
use epcsaft_core::numerical_policy as policy;
use epcsaft_core::{Scalar, implicit::Lanes, physical_constants::*};

pub(crate) struct PreparedBinaryCritical {
    pub pure: Projection,
    pub temperature: J,
    pub pressure: J,
    pub density: f64,
    pub residual: (f64, f64),
    pub scaled_pivots: (f64, f64),
}

struct Point<'a> {
    pure: &'a Projection,
    t: f64,
    v: f64,
}
impl Point<'_> {
    fn axis(&self, i: usize) -> Vec<f64> {
        let mut d = vec![0.; 3 + self.pure.theta.len()];
        d[i] = 1.;
        d
    }

    fn partial(&self, count: usize, directions: &[&[f64]]) -> Result<f64, Issue> {
        let dv = self.axis(1);
        let mut labels = vec![dv.as_slice(); count];
        labels.extend_from_slice(directions);
        self.pure
            .model
            .residual_contraction(self.t, self.v, &[1.], &labels)
            .map_err(|_| Invalid)
    }

    // F = -V² P_V/(RT), G = -V³ P_VV/(RT). Jacobian in ln T, ln V.
    fn system(&self) -> Result<([f64; 2], [f64; 4]), Issue> {
        let dt = self.axis(0);
        let a = self.v.powi(2) * self.partial(2, &[])?;
        let b = self.v.powi(3) * self.partial(3, &[])?;
        let jac = [
            self.t * self.v.powi(2) * self.partial(2, &[&dt])?,
            2. * a + b,
            self.t * self.v.powi(3) * self.partial(3, &[&dt])?,
            3. * b + self.v.powi(4) * self.partial(4, &[])?,
        ];
        Ok(([1. + a, b - 2.], jac))
    }

    // Chain rule for the labelled subsets of T,V,theta. The only nonlinear
    // coordinates are T and V. At third order their mixed pairs contribute
    // once each in addition to the contraction of the three singletons.
    fn series(&self, count: usize, t: J, v: J, k: usize, degree: usize) -> Result<J, Issue> {
        let direction = |mask: usize| {
            let mut d = vec![t.get(mask), v.get(mask), 0.];
            d.extend(self.pure.theta.iter().map(|a| a.get(mask)));
            d
        };
        let mut value = J::from_f64(self.partial(count, &[])?);
        for mask in 1usize..1 << k {
            if mask.count_ones() as usize > degree {
                continue;
            }
            let labels = (0..k)
                .map(|i| 1 << i)
                .filter(|i| i & mask != 0)
                .collect::<Vec<_>>();
            let singles = labels.iter().map(|&i| direction(i)).collect::<Vec<_>>();
            let mut y = if singles.iter().any(|d| d.iter().all(|&a| a == 0.)) {
                0.
            } else {
                self.partial(
                    count,
                    &singles.iter().map(Vec::as_slice).collect::<Vec<_>>(),
                )?
            };
            if labels.len() > 1 && (t.get(mask) != 0. || v.get(mask) != 0.) {
                y += self.partial(count, &[&direction(mask)])?;
            }
            if labels.len() == 3 {
                for i in labels {
                    y += self.partial(count, &[&direction(i), &direction(mask ^ i)])?;
                }
            }
            value.set(mask, y);
        }
        Ok(value)
    }

    fn root(pure: &Projection, start: f64) -> Result<(Point<'_>, [f64; 2], [f64; 4]), Issue> {
        let mut at = Point {
            pure,
            t: start,
            v: pure
                .model
                .packing_fraction_coefficient(start, &[1.])
                .map_err(|_| Invalid)?
                / 0.12,
        };
        let mut iterations = 0;
        let mut system = at.system().map_err(|_| Issue::CriticalUnresolved)?;
        loop {
            let ([f, g], jac) = system;
            let [a, b, c, d] = jac;
            let det = a * d - b * c;
            let scale = jac.iter().map(|x| x.abs()).fold(1., f64::max);
            let rank_floor = policy::DIFFUSION_ROUNDOFF.value * scale;
            if !f.is_finite() || !g.is_finite() {
                return Err(Issue::CriticalUnresolved);
            }
            let deficient = !det.is_finite() || det.abs() <= rank_floor * scale;
            if f.abs().max(g.abs()) <= policy::DIFFUSION_RESIDUAL.value {
                if deficient || a.abs() <= rank_floor || d.abs() <= rank_floor {
                    return Err(Issue::CriticalSingular);
                }
                return Ok((at, system.0, jac));
            }
            if deficient || iterations >= 40 {
                return Err(Issue::CriticalUnresolved);
            }
            iterations += 1;
            let (dt, dv) = ((b * g - d * f) / det, (c * f - a * g) / det);
            let mut step = 1.;
            loop {
                let trial = Point {
                    pure,
                    t: at.t * (step * dt).exp(),
                    v: at.v * (step * dv).exp(),
                };
                if let Ok(next @ ([u, w], _)) = trial.system()
                    && u.hypot(w) < f.hypot(g)
                {
                    system = next;
                    at = trial;
                    break;
                }
                step *= 0.5;
                if step <= f64::EPSILON {
                    return Err(Issue::CriticalUnresolved);
                }
            }
        }
    }
}

impl PreparedBinaryCritical {
    pub fn solve(pure: Projection, k: usize) -> Result<Self, Issue> {
        let p = pure.model.parameters();
        let start = p.dispersion_energy_over_k[0] * (1. + 0.35 * p.segment_count[0]);
        // Association can put the dispersion-based seed far below the critical region.
        let (at, residual, [ft, _, gt, gv]) = [1., 1.5, 2.2, 3.2, 4.5]
            .into_iter()
            .find_map(|factor| match Point::root(&pure, factor * start) {
                Err(Issue::CriticalUnresolved) => None,
                result => Some(result),
            })
            .ok_or(Issue::CriticalUnresolved)??;
        let mut t = J::from_f64(at.t);
        let mut v = J::from_f64(at.v);
        let order = if pure
            .theta
            .iter()
            .all(|a| a.lanes()[1..].iter().all(|&x| x == 0.))
        {
            0
        } else {
            k
        };
        for degree in 1..=order {
            let f = v.powi(2) * at.series(2, t, v, order, degree)?;
            let g = if degree < 3 {
                Some(v.powi(3) * at.series(3, t, v, order, degree)?)
            } else {
                None
            };
            for mask in 1usize..1 << order {
                if mask.count_ones() as usize != degree {
                    continue;
                }
                let dt = -f.get(mask) / ft;
                t.set(mask, at.t * dt);
                if let Some(g) = g {
                    v.set(mask, -at.v * (g.get(mask) + gt * dt) / gv);
                }
            }
        }
        // P_V and F_V vanish here. V_123 is not needed for T_123 or P_123.
        let pressure = J::from_f64(GAS_CONSTANT_J_PER_MOL_K)
            * t
            * (v.recip() - at.series(1, t, v, order, order)?);
        if !pressure.is_finite() || pressure.center() <= 0. {
            return Err(Invalid);
        }
        Ok(Self {
            pure,
            temperature: t,
            pressure,
            density: v.center().recip(),
            residual: (residual[0], residual[1]),
            scaled_pivots: (ft, gv),
        })
    }
}
