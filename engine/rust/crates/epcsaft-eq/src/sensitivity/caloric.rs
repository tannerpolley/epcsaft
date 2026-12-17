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
        let w = rows::control_width(c);
        let n = self.at.point.len();
        if c.condition().is_some()
            || !c.inputs().specification.targets.is_empty()
            || !c.solids().is_empty()
            || self.shadow.is_some()
            || self.state.has_caloric_reference()
            || norm(&d[..2]) > 0.
            || norm(&d[w..]) > 0.
            || c.conserved_traces().iter().any(|&(i, _)| d[i + 2] != 0.)
        {
            return None;
        }
        let along = |center: &mut Self, control: &[f64]| {
            let scale = center.magnitude(control);
            if scale == 0. {
                return None;
            }
            let unit = control.iter().map(|v| v / scale).collect::<Vec<_>>();
            let path = center.follow(&unit, 1).ok()?;
            let x = path.state[1]
                .iter()
                .chain(&unit[..w])
                .map(|x| x * scale)
                .collect::<Vec<_>>();
            Some((x, path.error))
        };
        let (ordinary, err) = along(self, d)?;
        if self.reverse.is_none() {
            let (thermal, thermal_error) = along(self, t)?;
            let mut adjoint_error = 0.;
            let reverse = rows::enthalpy_adjoint(c, &self.at, &thermal, |gradient| {
                let rhs: Vec<_> = gradient[..n].iter().map(|x| -x).collect();
                self.linear_solves += 1;
                let lambda = self
                    .factor
                    .adjoint(&rhs)
                    .map_err(|e| problem::DeclaredError::InvalidInput(format!("{e:?}")))?;
                adjoint_error = lambda.diagnostics.backward_error;
                Ok(lambda.value)
            })
            .ok()?;
            if !reverse.iter().all(|a| a.is_finite())
                || !adjoint_admitted(thermal_error.max(adjoint_error))
            {
                return None;
            }
            self.reverse = Some(reverse);
        }
        if !adjoint_admitted(err) {
            return None;
        }
        let gradient = self
            .reverse
            .as_ref()?
            .iter()
            .step_by(2)
            .copied()
            .collect::<Vec<_>>();
        self.maximum_energy_order = self.maximum_energy_order.max(3);
        super::dot(&gradient, &ordinary).ok()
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
        let feed = c.feed_total();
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
        let dfeed = d[2..2 + c.n_feed().len()].iter().sum::<f64>();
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
