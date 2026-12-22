//! Apparent isobaric heat capacity, per mole of feed. At fixed TP the
//! adjoint contracts the enthalpy Lagrangian along the two solved tangents.
use super::{
    QualifiedState, SolvedStateActionBatch, SolvedStateActionValue, SolvedStateObservable,
    actions::Center, norm, prepared::same_state,
};
use crate::{
    problem::{
        self, SolvedStateActionStatus as Status, SolvedStateObservableKind as Kind, TargetKind,
        require,
    },
    rows,
};
use epcsaft_core::{numerical_policy as policy, physical_constants::GAS_CONSTANT_J_PER_MOL_K as R};

#[derive(Default)]
pub struct SolvedStateCaloricCenter<'a> {
    saved: Option<(Kind, Center<'a>)>,
}
impl<'a> SolvedStateCaloricCenter<'a> {
    pub fn clear(&mut self) {
        self.saved = None
    }
    pub(super) fn evaluate(
        &mut self,
        s: &QualifiedState<'a>,
        os: &[SolvedStateObservable],
        ds: &[Vec<f64>],
    ) -> problem::Result<Vec<SolvedStateActionBatch>> {
        let retain = os.len() == 1
            && matches!(
                os[0].kind,
                Kind::SystemEnthalpy | Kind::EquilibriumIsobaricHeatCapacity
            );
        if let Some((kind, center)) = &self.saved {
            require(
                retain && *kind == os[0].kind && same_state(&center.state, s),
                "stale caloric center fingerprint",
            )?;
        }
        let mut local;
        let center = if let Some((_, center)) = &mut self.saved {
            center
        } else {
            local = match Center::new(s) {
                Ok(c) => c,
                Err(e) => {
                    return Ok(ds
                        .iter()
                        .map(|_| SolvedStateActionBatch::refused(os, 1, e))
                        .collect());
                }
            };
            if retain {
                &mut self.saved.insert((os[0].kind, local)).1
            } else {
                &mut local
            }
        };
        Ok(ds
            .iter()
            .map(|d| center.evaluate(os, std::slice::from_ref(d)))
            .collect())
    }
}

impl Center<'_> {
    fn adjoint_cp(&mut self, d: &[f64], t: &[f64]) -> Option<f64> {
        let c = self.state.system;
        let w = rows::control_width(c) + 4 * c.inputs().reactions.len();
        let n = self.at.point.len();
        let spec = &c.inputs().specification;
        if spec.temperature.is_free()
            || spec.pressure.is_free()
            || c.condition().is_some()
            // Reverse energy weights omit titrant conditions and compartment rows.
            || c.augmented()
            || !spec.targets.is_empty()
            || !c.solids().is_empty()
            || self.shadow.is_some()
            || norm(&d[..2]) > 0.
            || norm(d) == 0.
            || norm(&d[w..]) > 0.
            || c.conserved_traces().iter().any(|&(i, _)| d[i + 2] != 0.)
        {
            return None;
        }
        if self.reverse.get().is_none() {
            let (state, scale, error) = self.verified_tangent(t)?;
            if !adjoint_admitted(error) {
                return None;
            }
            let thermal = state
                .iter()
                .map(|x| x * scale)
                .chain(t[..w].iter().copied())
                .collect::<Vec<_>>();
            let mut adjoint_error = 0.;
            // The labelled thermal axis asks the reference owner for the
            // third T partial, and each EOS axis for its T²-parameter partial.
            // An unavailable column leaves the mixed path authoritative.
            let reverse = rows::targets::adjoint_columns(c, &self.at, &thermal, true, |gradient| {
                let rhs: Vec<_> = gradient[..n].iter().map(|x| -x).collect();
                self.linear_solves += 1;
                let lambda = self
                    .factor
                    .adjoint(&rhs)
                    .map_err(|e| problem::DeclaredError::InvalidInput(format!("{e:?}")))?;
                adjoint_error = lambda.diagnostics.backward_error;
                Ok(lambda.value)
            })
            .ok()
            .filter(|r| {
                r.iter().flatten().flatten().all(|a| a.is_finite())
                    && adjoint_admitted(adjoint_error)
            })
            .map(|r| r.into_iter().map(|v| v.map(|pair| pair[0])).collect());
            self.reverse.set(reverse).unwrap();
        }
        let gradient = self.reverse.get()?.as_ref()?;
        let (ordinary, scale, error) = self.verified_tangent(d)?;
        if !adjoint_admitted(error) {
            return None;
        }
        let mut sum = super::Sum::default();
        for (&a, &x) in gradient[..n].iter().zip(ordinary) {
            sum.add_product(a?, x * scale);
        }
        for (&a, &x) in gradient[n..].iter().zip(d) {
            if x != 0. {
                sum.add_product(a?, x);
            }
        }
        self.maximum_energy_order = self.maximum_energy_order.max(3);
        sum.value().ok()
    }
    pub(super) fn cp(&mut self, d: &[f64]) -> (SolvedStateActionValue, bool) {
        let mut out = SolvedStateActionValue {
            diagnostic_message: None,
            observable: SolvedStateObservable::new(Kind::EquilibriumIsobaricHeatCapacity),
            value: None,
            action: None,
            status: Status::Available,
        };
        let c = self.state.system;
        let spec = &c.inputs().specification;
        let inverse = spec.temperature.is_free();
        let h = spec.targets.iter().find(|r| r.0 == TargetKind::Enthalpy);
        if spec.pressure.is_free() || inverse && h.is_none() {
            out.status = Status::ReferenceUnavailable;
            return (out, false);
        }
        let molar = inverse
            && c.molar_targets()
                .iter()
                .any(|r| r.0 == TargetKind::Enthalpy);
        let feed = self.at.feed_total;
        let basis = if molar { 1. } else { feed };
        let delta = if inverse {
            basis * R * self.at.temperature
        } else {
            1.
        };
        let mut t = vec![0.; d.len()];
        t[if inverse {
            rows::target_control(c, TargetKind::Enthalpy)
        } else {
            0
        }] = delta;
        let row = [SolvedStateObservable::new(if inverse {
            Kind::Temperature
        } else {
            Kind::SystemEnthalpy
        })];
        if self.thermal.is_none() {
            self.thermal = Some(
                self.evaluate_nested(&row, std::slice::from_ref(&t))
                    .results
                    .remove(0),
            );
        }
        let thermal = self.thermal.as_ref().unwrap();
        let Some(a) = thermal.action else {
            out.status = thermal.status;
            return (out, false);
        };
        let value = if inverse {
            delta / (basis * a)
        } else {
            a / feed
        };
        if !value.is_finite() {
            out.status = Status::Nonfinite;
            return (out, false);
        }
        out.value = Some(value);
        let reverse = if inverse {
            None
        } else {
            self.adjoint_cp(d, &t)
        };
        let mixed = if let Some(v) = reverse {
            v
        } else {
            let m = self
                .evaluate_nested(&row, &[t, d.to_vec()])
                .results
                .remove(0);
            let Some(v) = m.action else {
                out.status = m.status;
                return (out, false);
            };
            v
        };
        // The row series carries the full affine inventory, including
        // each solved extent tangent as well as the base-feed direction.
        let dfeed = if c.topology().titrants.is_empty() || norm(d) == 0. {
            d[2..2 + c.n_feed().len()].iter().sum::<f64>()
        } else {
            match self.follow(d, 1) {
                Ok(path) => path.rows.feed[1].iter().sum(),
                Err(status) => {
                    out.status = status;
                    return (out, false);
                }
            }
        };
        let slope = if inverse {
            -delta * mixed / (basis * a * a)
        } else {
            mixed / feed
        } - if molar { 0. } else { value * dfeed / feed };
        if slope.is_finite() {
            out.action = Some(slope)
        } else {
            out.status = Status::Nonfinite
        }
        (out, reverse.is_some())
    }
}
fn adjoint_admitted(error: f64) -> bool {
    let roundoff = f64::EPSILON / 2.;
    policy::EQUILIBRIUM_HEAT_CAPACITY_ADJOINT_ERROR_FACTOR.value * error.max(roundoff)
        <= policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value
}
