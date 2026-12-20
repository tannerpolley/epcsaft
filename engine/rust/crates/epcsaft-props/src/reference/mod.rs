//! Neutral and electrolyte reference states on explicit density branches.
mod ionic;
mod osmotic;
mod reaction;
use crate::{
    HelmholtzModel,
    actions::{
        ParameterActionDirection, PressureActionDirection as Direction,
        PropertyActionStatus as Status, PropertyObservable::*,
    },
    density::{DensityBranch as Branch, DensityRoot, reported_density_branch},
    parameters::{invalid, positive, require},
};
use epcsaft_core::{
    Failure,
    numerical_policy::{self as policy, SolverOption},
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
pub use ionic::*;
pub use osmotic::*;
pub use reaction::*;
use std::sync::{Arc, Weak};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MixingStatus {
    Available,
    Absent,
    MissingBranch,
    ChargedSpecies,
    BranchUnavailable,
    DensityUnavailable,
    PropertyUnavailable,
    UnstableReference,
}
#[derive(Clone, Debug)]
pub struct ReferenceState {
    owner: Weak<()>,
    closed: Arc<crate::State>,
    pub temperature: f64,
    pub pressure: f64,
    pub composition: Vec<f64>,
    pub root: DensityRoot,
    residual_mu: Vec<Option<f64>>,
    pub log_phi: Vec<Option<f64>>,
    pub residual_enthalpy: Option<f64>,
    pub residual_cp: Option<f64>,
}
impl ReferenceState {
    pub fn density(&self) -> f64 {
        self.root.molar_density
    }
    fn matches(&self, m: &HelmholtzModel, t: f64, p: f64, x: &[f64]) -> bool {
        self.owner.ptr_eq(&m.identity())
            && self.temperature == t
            && self.pressure == p
            && self.composition == x
    }
    fn raw(&self, i: usize) -> Option<f64> {
        Some(self.residual_mu[i]? - (1. / self.density()).ln())
    }
    fn pressure_error(&self) -> f64 {
        let rt = R * self.temperature;
        let rho = self.density();
        let q = &self.root.pressure_closure;
        q.signed_residual_pa.abs()
            + crate::density::pressure_roundoff(rt, rho, rho - q.achieved_pressure_pa / rt)
            + self.root.convergence.floor.unwrap_or_default() * rho * rt
    }
}
#[derive(Clone, Debug)]
pub struct MixingReference {
    pub requested: Branch,
    pub status: MixingStatus,
    pub cause: String,
    pub state: Option<ReferenceState>,
    pub sibling: Option<ReferenceState>,
    pub log_phi_gap: Option<f64>,
}
impl MixingReference {
    fn new(requested: Branch, status: MixingStatus, cause: impl Into<String>) -> Self {
        Self {
            requested,
            status,
            cause: cause.into(),
            state: None,
            sibling: None,
            log_phi_gap: None,
        }
    }
    fn admitted(&self) -> Option<&ReferenceState> {
        self.state
            .as_ref()
            .filter(|_| self.status == MixingStatus::Available)
    }
    fn into_state(self) -> Result<ReferenceState, Failure> {
        if self.status == MixingStatus::Available {
            Ok(self.state.unwrap())
        } else {
            Err(Failure::Domain(self.cause))
        }
    }
}
#[derive(Clone, Debug)]
pub struct MixingProperties {
    pub mixture: MixingReference,
    pub pure: Vec<MixingReference>,
    pub excess_gibbs: Option<f64>,
    pub mixing_gibbs: Option<f64>,
    pub excess_entropy: Option<f64>,
    pub mixing_entropy: Option<f64>,
    pub excess_enthalpy: Option<f64>,
    pub mixing_enthalpy: Option<f64>,
    pub excess_volume: Option<f64>,
    pub mixing_volume: Option<f64>,
    pub excess_isobaric_heat_capacity: Option<f64>,
}

fn unit(n: usize, i: usize) -> Vec<f64> {
    let mut x = vec![0.; n];
    x[i] = 1.;
    x
}
fn axis(n: usize, t: f64, p: f64) -> Direction {
    Direction {
        composition: vec![0.; n],
        temperature: t,
        pressure: p,
        ..Default::default()
    }
}
fn finite(x: f64) -> Option<f64> {
    x.is_finite().then_some(x)
}

impl HelmholtzModel {
    fn parameter_axis(&self, i: usize) -> Direction {
        Direction {
            parameter: self
                .active_parameters()
                .iter()
                .enumerate()
                .map(|(j, c)| ParameterActionDirection {
                    coordinate: c.clone(),
                    value: f64::from(i == j),
                })
                .collect(),
            ..axis(self.parameters().component_count(), 0., 0.)
        }
    }
    pub fn close_reference(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        side: Branch,
    ) -> Result<MixingReference, Failure> {
        self.close_at(t, p, x, side, None, true)
    }
    fn close_at(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        side: Branch,
        anchor: Option<f64>,
        fixed: bool,
    ) -> Result<MixingReference, Failure> {
        use MixingStatus::*;
        self.validate_electroneutrality(x)?;
        require(
            positive(t) && positive(p),
            "reference temperature or pressure",
        )?;
        if side == Branch::Unspecified {
            return Ok(MixingReference::new(
                side,
                MissingBranch,
                "explicit density branch required",
            ));
        }
        if side == Branch::Liquid && self.parameters().fixed.ideal_gas {
            return Ok(MixingReference::new(
                side,
                BranchUnavailable,
                "ideal gas has no liquid branch",
            ));
        }
        // Reference properties share State's publication replay, pressure
        // closure and slope, including on an anchored osmotic path.
        let (mut state, root) = match crate::workspace::with_workspace_result(self, |ws| {
            self.closed_state(
                ws,
                t,
                p,
                x,
                side,
                anchor,
                false,
                fixed,
                crate::PartialHeatCapacities::Omit,
            )
        }) {
            Ok(q) => q,
            Err(e) => {
                let status = match e {
                    crate::density::DensityError::Structure(_)
                    | crate::density::DensityError::DensityUnavailable(Failure::Domain(_)) => {
                        BranchUnavailable
                    }
                    crate::density::DensityError::DensityUnavailable(Failure::Convergence(
                        ref c,
                    )) if c.stop == epcsaft_core::convergence::Stop::LeftDomain => {
                        BranchUnavailable
                    }
                    _ => DensityUnavailable,
                };
                return Ok(MixingReference::new(side, status, e.to_string()));
            }
        };
        let mut out = if !root.pressure_closure.requested_tolerance_met || !root.regular() {
            MixingReference::new(
                side,
                DensityUnavailable,
                "pressure closure or regular density response unavailable",
            )
        } else if let Some(cause) =
            root.density_loop
                .density_reference_refusal(root.branch, root.molar_density, side)
        {
            MixingReference::new(side, BranchUnavailable, cause)
        } else if side == Branch::Liquid && reported_density_branch(root.density_side()) != side {
            MixingReference::new(
                side,
                BranchUnavailable,
                "finite search did not establish liquid identity",
            )
        } else {
            MixingReference::new(side, Available, "")
        };
        let residual_enthalpy = state.caloric(crate::PropertyObservable::ResidualEnthalpy);
        let residual_cp = state.caloric(crate::PropertyObservable::ResidualIsobaricHeatCapacity);
        let mut log_phi = state
            .log_fugacity_coefficient
            .clone()
            .unwrap_or_else(|| vec![None; x.len()]);
        let mut residual_mu = state.residual_chemical_potential_over_rt.clone();
        state.publish_density(root.clone());
        // An ion-free state may refuse a transverse State derivative while
        // the regular, single-insertion reference still exists.
        for (i, &xi) in x.iter().enumerate() {
            if xi == 0.
                && residual_mu[i].is_none()
                && let Ok(raw) = self.reference_column(t, p, x, &[], &root, &unit(x.len(), i))
            {
                residual_mu[i] = Some(raw + (1. / root.molar_density).ln());
                log_phi[i] = Some(raw - (p / (R * t)).ln());
            }
        }
        out.state = Some(ReferenceState {
            owner: self.identity(),
            closed: Arc::new(state),
            temperature: t,
            pressure: p,
            composition: x.to_vec(),
            root,
            residual_enthalpy,
            residual_cp,
            residual_mu,
            log_phi,
        });
        Ok(out)
    }
    pub fn pure_reference(
        &self,
        t: f64,
        p: f64,
        i: usize,
        side: Branch,
    ) -> Result<MixingReference, Failure> {
        use MixingStatus::*;
        let f = &self.parameters().fixed;
        require(i < f.charge_number.len(), "pure species")?;
        if f.charge_number[i] != 0 {
            return Ok(MixingReference::new(
                side,
                ChargedSpecies,
                "occupied ion has no neutral pure reference",
            ));
        }
        let x = unit(f.charge_number.len(), i);
        let mut out = self.close_reference(t, p, &x, side)?;
        let Some(s) = out.admitted() else {
            return Ok(out);
        };
        if s.root.stable_root_count == Some(1) {
            return Ok(out);
        }
        let other = if side == Branch::Liquid {
            Branch::Vapor
        } else {
            Branch::Liquid
        };
        let alt = self.close_reference(t, p, &x, other)?;
        let Some(a) = alt.admitted() else {
            out.status = alt.status;
            out.cause = alt.cause;
            out.sibling = alt.state;
            return Ok(out);
        };
        out.log_phi_gap = s.log_phi[i]
            .zip(a.log_phi[i])
            .and_then(|(v, w)| finite(v - w))
            .filter(|_| s.density() != a.density());
        out.sibling = alt.state;
        match out.log_phi_gap {
            None => {
                out.status = PropertyUnavailable;
                out.cause = "distinct pure sibling unavailable".into()
            }
            Some(gap) if gap > self.solver_options().value(SolverOption::Row) => {
                out.status = UnstableReference;
                out.cause = "pure sibling has lower Gibbs energy".into()
            }
            _ => {}
        }
        Ok(out)
    }
    pub fn mixing_properties(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        branch: Branch,
        phases: &[Branch],
    ) -> Result<MixingProperties, Failure> {
        require(x.len() == phases.len(), "component pure branches")?;
        let mixture = self.close_reference(t, p, x, branch)?;
        let pure = x
            .iter()
            .enumerate()
            .map(|(i, &a)| {
                if a == 0. {
                    Ok(MixingReference::new(phases[i], MixingStatus::Absent, ""))
                } else {
                    self.pure_reference(t, p, i, phases[i])
                }
            })
            .collect::<Result<Vec<_>, _>>()?;
        let sum = |f: fn(&ReferenceState, usize) -> Option<f64>| {
            let m = mixture.admitted()?;
            x.iter()
                .enumerate()
                .filter(|(_, a)| **a > 0.)
                .try_fold(0., |sum, (i, &a)| {
                    finite(sum + a * (f(m, i)? - f(pure[i].admitted()?, i)?))
                })
        };
        let ideal = x
            .iter()
            .filter(|&&v| v > 0.)
            .map(|v| v * v.ln())
            .sum::<f64>();
        let g = sum(|s, i| s.log_phi[i]).map(|v| v * (R * t));
        let h = sum(|s, _| s.residual_enthalpy);
        let v = sum(|s, _| Some(1. / s.density()));
        let cp = sum(|s, _| s.residual_cp);
        let s = h.zip(g).map(|(h, g)| (h - g) / t);
        Ok(MixingProperties {
            mixture,
            pure,
            excess_gibbs: g,
            mixing_gibbs: g.map(|g| g + R * t * ideal),
            excess_entropy: s,
            mixing_entropy: s.map(|s| s - R * ideal),
            excess_enthalpy: h,
            mixing_enthalpy: h,
            excess_volume: v,
            mixing_volume: v,
            excess_isobaric_heat_capacity: cp,
        })
    }
}
