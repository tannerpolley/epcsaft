//! EqIDs aqueous_molality_ph and molality_activity_conversion. The density
//! activity L already contains ln x. Subtract the infinite-dilution L and
//! ln(M_w m°) for solutes only, where m° = 1 mol/kg. This is equivalent to
//! gamma_i^(*,m) x_i / (x_w M_w m°) in the EOS single-ion convention.
use super::OpenCondition;
use crate::{activities::log_molal_scale, problem::*};
use epcsaft_props::{
    HelmholtzModel,
    actions::PressureActionDirection,
    reference::{ReferenceState, ReferenceTaylor},
};

#[derive(Clone, Debug, PartialEq)]
pub struct ReferenceRequest {
    pub solvent: usize,
    pub source_pa: Option<f64>,
    pub weights: Vec<f64>,
}

impl OpenCondition {
    /// Weights are independent of the reaction balance matrix, even for an ion.
    pub fn reference_request(&self, n: usize) -> Result<Option<ReferenceRequest>> {
        let unit = |i: usize| -> Result<Vec<f64>> {
            require(i < n, "invalid reference index")?;
            let mut w = vec![0.; n];
            w[i] = 1.;
            Ok(w)
        };
        let (solvent, source_pa, weights) = match self {
            Self::WaterActivity { solvent, .. } => (*solvent, None, unit(*solvent)?),
            Self::PH {
                solvent, hydrogen, ..
            } => (*solvent, None, unit(*hydrogen)?),
            Self::Redox {
                reaction, standard, ..
            } => (
                standard.solvent,
                standard.reference.reference_pressure_pa,
                reaction.stoichiometry.clone(),
            ),
            _ => return Ok(None),
        };
        require(
            solvent < n && weights.len() == n,
            "invalid reference dimensions",
        )?;
        Ok(Some(ReferenceRequest {
            solvent,
            source_pa,
            weights,
        }))
    }
}

/// One pure-liquid center per (solvent, pressure convention, T, P, model).
#[derive(Clone, Debug)]
pub struct MolalReference {
    state: ReferenceState,
    solvent: usize,
    fixed_source: bool,
    log_scale: f64,
}

fn unavailable(e: impl std::fmt::Debug) -> DeclaredError {
    DeclaredError::RefusedOperation {
        operation: RefusedOperation::SourceRecovery,
        detail: format!("open condition solvent reference: {e:?}"),
    }
}

impl MolalReference {
    pub fn prepare(
        model: &HelmholtzModel,
        t: f64,
        p: f64,
        solvent: usize,
        source_pa: Option<f64>,
    ) -> Result<Self> {
        let params = model.parameters();
        let mut pure = vec![0.; params.component_count()];
        require(
            positive(t)
                && positive(p)
                && source_pa.is_none_or(positive)
                && solvent < pure.len()
                && params.fixed.charge_number[solvent] == 0
                && params
                    .fixed
                    .molar_mass_kg_per_mol
                    .get(solvent)
                    .copied()
                    .is_some_and(positive),
            "invalid solvent reference",
        )?;
        pure[solvent] = 1.;
        let state = model
            .solvent_reference(t, source_pa.unwrap_or(p), &pure)
            .map_err(unavailable)?
            .solvent_state;
        Ok(Self {
            state,
            solvent,
            fixed_source: source_pa.is_some(),
            log_scale: log_molal_scale(params.fixed.molar_mass_kg_per_mol[solvent], 1.),
        })
    }

    /// Weighted log standard, including molal conversion. Preserve the property
    /// owner's per-order availability and lower coefficients on action failure.
    pub fn taylor(
        &self,
        model: &HelmholtzModel,
        weights: &[f64],
        direction: &PressureActionDirection,
        order: usize,
    ) -> Result<ReferenceTaylor> {
        let mut d = direction.clone();
        if self.fixed_source {
            d.pressure = 0.;
        }
        let mut series = model
            .reference_taylor(&self.state, weights, &d, order)
            .map_err(unavailable)?;
        let solutes = weights
            .iter()
            .enumerate()
            .filter(|(i, _)| *i != self.solvent)
            .map(|(_, w)| w)
            .sum::<f64>();
        if let Some(v) = &mut series.contraction[0] {
            *v += self.log_scale * solutes;
        }
        Ok(series)
    }
}
