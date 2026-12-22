//! Local limiting collision reference and its stationary-value actions.
use super::{Issue, J, collision::binary_integral, critical::PreparedBinaryCritical};
use Issue::InvalidTransportReference as Invalid;
use epcsaft_core::numerical_policy as policy;
use epcsaft_core::{Scalar, implicit::Lanes, physical_constants::*};

#[derive(Clone, Copy)]
pub(super) struct Collision {
    pub diameter: J,
    pub energy: J,
}
impl Collision {
    pub fn pure(c: &PreparedBinaryCritical) -> Self {
        let energy = c.temperature / J::from_f64(1.321);
        let diameter = (J::from_f64(0.129 * PARTICLE_THERMAL_ENERGY_J_PER_K) * energy / c.pressure)
            .pow(J::from_f64(1. / 3.));
        Self { energy, diameter }
    }
    pub fn reference(self, t: J, virial: J) -> Result<J, Issue> {
        let c = J::from_f64;
        let value = c(3. / (8. * PI.sqrt())) * (virial / c(PARTICLES_PER_MOL)).pow(c(2. / 3.))
            / (self.diameter.powi(2) * binary_integral(t / self.energy));
        if value.center() > 0. && value.is_finite() {
            Ok(value)
        } else {
            Err(Invalid)
        }
    }
}

pub(super) struct Minimum {
    pub start: f64,
    pub basin: [f64; 2],
    pub log_temperature: f64,
    pub gradient: f64,
    pub curvature: f64,
    pub value: J,
}

impl Minimum {
    pub fn solve(
        solvent: &PreparedBinaryCritical,
        collision: Collision,
        k: usize,
    ) -> Result<Self, Issue> {
        let pure = &solvent.pure;
        // Pack at most two path labels below a fresh stationarity label.
        let evaluate = |u: J, labels: &[usize], gradient: bool| {
            let pack = |x: J| {
                if !gradient {
                    return x;
                }
                let mut y = J::from_f64(x.center());
                for (bit, &i) in labels.iter().enumerate() {
                    y.set(1 << bit, x.get(i));
                }
                if let &[a, b] = labels {
                    y.set(3, x.get(a | b));
                }
                y
            };
            let theta = pure.theta.iter().copied().map(pack).collect::<Vec<_>>();
            let t = u.exp();
            let b = pure
                .model
                .dilute_entropy(t, &[J::ONE], &theta)
                .map_err(|_| Invalid)?;
            Collision {
                energy: pack(collision.energy),
                diameter: pack(collision.diameter),
            }
            .reference(t, b)
        };
        let center = |u| evaluate(J::seed(u, &[1., 1., 0., 0.]), &[], true);
        let start = (2. * solvent.temperature.center()).ln();
        let mut u = start;
        let mut basin = [u, u];
        let mut a = center(u)?;
        let mut iterations = 0;
        loop {
            let (f, g, h) = (a.center(), a.get(1), a.get(3));
            if h > 0.
                && g.abs() <= policy::DIFFUSION_RESIDUAL.value * f
                && (g / h).abs() <= policy::DIFFUSION_LOCATION.value
            {
                break;
            }
            if iterations >= 64 || g == 0. {
                return Err(Issue::MinimumUnresolved);
            }
            iterations += 1;
            let mut step = if h > 0. { -g / h } else { -g.signum() };
            loop {
                let trial = u + step;
                if !step.is_finite() || trial == u {
                    return Err(Issue::MinimumUnresolved);
                }
                if let Ok(next) = center(trial)
                    && (next.center() <= f + policy::DIFFUSION_DESCENT.value * g * step
                        || (next.center() - f).abs() <= policy::DIFFUSION_ROUNDOFF.value * f
                            && next.get(1).abs() < g.abs())
                {
                    u = trial;
                    a = next;
                    basin = [basin[0].min(u), basin[1].max(u)];
                    break;
                }
                step *= 0.5;
            }
        }
        let mut location = J::from_f64(u);
        for mask in 1usize..1 << k {
            if mask.count_ones() as usize >= k {
                continue;
            }
            let labels = (0..k)
                .map(|i| 1 << i)
                .filter(|i| i & mask != 0)
                .collect::<Vec<_>>();
            let mut path = J::from_f64(u);
            for (bit, &i) in labels.iter().enumerate() {
                path.set(1 << bit, location.get(i));
            }
            path.set(1 << labels.len(), 1.);
            let known = evaluate(path, &labels, true)?.get((2 << labels.len()) - 1);
            location.set(mask, -known / a.get(3));
        }
        // The top location coefficient multiplies C_u = 0.
        Ok(Self {
            start,
            basin,
            log_temperature: u,
            gradient: a.get(1),
            curvature: a.get(3),
            value: evaluate(location, &[], false)?,
        })
    }
}
