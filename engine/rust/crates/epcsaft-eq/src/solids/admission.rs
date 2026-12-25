use super::{Result, SolidError, solid_gibbs};
use crate::{compile::CompiledSystem, problem::FlashPair};

/// Cage hydrates use the zero-pinned solid row on the solved fluid state.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolidRequest {
    PureEquilibrium,
    NewtonAttempt,
    SolidSolution,
    Kinetics,
}

/// The compiler has already checked charge, support, nonzero stoichiometry,
/// free/zero pin, law, T/P intervals, volume and reference pressure, and
/// transferred each source law to the density basis at its own pressure.
pub struct SolidSystem<'a> {
    pub(crate) feed_total: f64,
    pub(super) compiled: &'a CompiledSystem,
    pub(super) gibbs: Vec<f64>,
    pub(super) slopes: Vec<f64>,
    pub(super) temperature: f64,
    pub(super) standards: Vec<f64>,
}

pub fn admit_solids(c: &CompiledSystem, request: SolidRequest) -> Result<SolidSystem<'_>> {
    if request != SolidRequest::PureEquilibrium {
        return Err(SolidError::Invalid(
            "only pure-solid Gibbs equilibrium is supported",
        ));
    }
    let a = c.inputs();
    if !matches!(
        c.path
            .as_ref()
            .map_or(&a.specification, |path| &path.physical)
            .pair(),
        Some(FlashPair::Tp | FlashPair::Ph | FlashPair::Ps)
    ) {
        return Err(SolidError::Invalid("solids require TP, PH or PS"));
    }
    let (t, p) = (c.seed_temperature(), c.seed_pressure());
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
        temperature: t,
        standards: c
            .standard_gibbs()
            .iter()
            .map(|g| g / (epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K * t))
            .collect(),
        slopes: vec![0.; c.solids().len()],
        gibbs,
        feed_total: c.feed_total(),
    })
}

impl SolidSystem<'_> {
    pub(crate) fn update(&mut self, at: &crate::rows::PhasePoint) -> crate::problem::Result<()> {
        self.temperature = at.temperature;
        self.standards.clone_from(&at.standard.derivative[0]);
        if self.compiled.inputs().specification.temperature.is_free() {
            self.slopes = crate::rows::solid_temperature_slopes(self.compiled, at)?;
        }
        if self.compiled.inputs().specification.temperature.is_free()
            || self.compiled.inputs().specification.pressure.is_free()
        {
            for (i, g) in self.gibbs.iter_mut().enumerate() {
                *g = crate::rows::solid_gibbs(self.compiled, at, i)?;
            }
        }
        Ok(())
    }
    pub fn gibbs_over_rt(&self) -> &[f64] {
        &self.gibbs
    }
}
