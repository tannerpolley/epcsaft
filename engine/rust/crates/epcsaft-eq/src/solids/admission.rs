use super::{Result, SolidError, solid_gibbs};
use crate::{compile::CompiledSystem, problem::Intensive};

/// Hydrated salts with fixed stoichiometry are pure solids. Guest occupancy
/// in a cage lattice requires a different set of unknowns and equations.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolidRequest {
    PureEquilibrium,
    NewtonAttempt,
    SolidSolution,
    Kinetics,
    CageHydrate,
}

/// The compiler has already checked charge, support, nonzero stoichiometry,
/// free/zero pin, law, T/P intervals, volume and reference pressure, and
/// transferred each source law to the density basis at its own pressure.
pub struct SolidSystem<'a> {
    pub(crate) feed_total: f64,
    pub(super) compiled: &'a CompiledSystem,
    pub(super) gibbs: Vec<f64>,
}

pub fn admit_solids(c: &CompiledSystem, request: SolidRequest) -> Result<SolidSystem<'_>> {
    if request != SolidRequest::PureEquilibrium {
        return Err(SolidError::Invalid(
            "only pure-solid Gibbs equilibrium is supported",
        ));
    }
    let a = c.inputs();
    let (Intensive::Fixed(t), Intensive::Fixed(p)) =
        (a.specification.temperature, a.specification.pressure)
    else {
        return Err(SolidError::Invalid("solids require fixed T and P"));
    };
    let solvent = a
        .source_reference
        .as_ref()
        .and_then(|d| d.solvent_index)
        .and_then(|i| a.species.get(i));
    if solvent.is_none_or(|s| s.charge != 0) || c.solids().is_empty() {
        return Err(SolidError::Invalid(
            "pure solids require a neutral solvent reference",
        ));
    }
    let gibbs = c
        .solids()
        .iter()
        .zip(&a.solids)
        .map(|(law, s)| solid_gibbs(s, law.log_k, c.standard_gibbs(), t, p))
        .collect::<Result<_>>()?;
    Ok(SolidSystem {
        compiled: c,
        gibbs,
        feed_total: c.feed_total(),
    })
}

impl SolidSystem<'_> {
    pub fn gibbs_over_rt(&self) -> &[f64] {
        &self.gibbs
    }
}
