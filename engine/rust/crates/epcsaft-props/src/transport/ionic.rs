//! Independent-ion estimate at fixed point diffusivities (ALG-TRANSPORT).
use super::*;
use crate::actions::IonDiffusivities;

pub(crate) fn conductivity(
    t: J,
    rho: J,
    x: &[J],
    charge: &[i32],
    point: Option<IonDiffusivities<'_>>,
) -> Result<J, Issue> {
    if let Some(d) = point
        && (d.source_id.trim().is_empty() || d.values.len() != x.len())
    {
        return Err(Issue::InvalidTransportReference);
    }
    let mut sum = J::ZERO;
    for (i, (&xi, &z)) in x.iter().zip(charge).enumerate() {
        let d = point.and_then(|p| p.values[i]);
        if d.is_some_and(|v| z == 0 || !v.is_finite() || v <= 0.) {
            return Err(Issue::InvalidTransportReference);
        }
        if z != 0 && xi.lanes().iter().any(|&v| v != 0.) {
            let diffusion = d.ok_or(Issue::MissingTransport)?;
            sum += xi * J::from_f64(f64::from(z).powi(2) * diffusion);
        }
    }
    Ok(rho * sum * J::from_f64(MOLAR_CHARGE_C_PER_MOL.powi(2) / GAS_CONSTANT_J_PER_MOL_K) / t)
}
