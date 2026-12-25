use super::{Result, SolidError, SolidSystem};
use crate::{
    problem::{SolidSpec, positive},
    stoichiometry::dot,
};
use epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K as R;

fn pressure_work(s: &SolidSpec, p: f64) -> Result<f64> {
    let Some(p0) = s
        .dissolution
        .reference
        .and_then(|r| r.reference_pressure_pa)
    else {
        return Err(SolidError::Invalid("missing source pressure"));
    };
    if !positive(p0)
        || !positive(p)
        || !positive(s.molar_volume_m3_per_mol)
        || s.pressure_min_pa.is_some_and(|v| !positive(v) || p < v)
        || s.pressure_max_pa.is_some_and(|v| !positive(v) || p > v)
    {
        return Err(SolidError::Invalid("invalid solid pressure or volume"));
    }
    Ok(s.molar_volume_m3_per_mol * (p - p0))
}

/// g_s/(RT). Species standards are dimensional (J/mol), ln K is already
/// converted to the density basis at P°. Pressure work enters exactly once.
pub fn solid_gibbs(s: &SolidSpec, log_k: f64, standards: &[f64], t: f64, p: f64) -> Result<f64> {
    let nu = &s.dissolution.stoichiometry;
    if !positive(t) || nu.len() != standards.len() || !nu.iter().any(|v| *v != 0.0) {
        return Err(SolidError::Invalid("invalid solid standard inputs"));
    }
    let g = log_k + (dot(nu, standards) + pressure_work(s, p)?) / (R * t);
    if !g.is_finite() {
        return Err(SolidError::Invalid("nonfinite solid standard"));
    }
    Ok(g)
}

/// Molar enthalpy (J/mol) and entropy (J/mol/K), each followed by its
/// first and second actual T derivatives at fixed pressure.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolidCalorics {
    pub enthalpy: [f64; 3],
    pub entropy: [f64; 3],
}
impl SolidCalorics {
    /// Input record is at the dissolution reference pressure. The assumed
    /// constant molar volume changes neither entropy nor the T derivatives.
    pub fn at_system_pressure(mut self, s: &SolidSpec, p: f64) -> Result<Self> {
        self.enthalpy[0] += pressure_work(s, p)?;
        if self
            .enthalpy
            .iter()
            .chain(&self.entropy)
            .any(|x| !x.is_finite())
        {
            return Err(SolidError::Invalid("nonfinite solid calorics"));
        }
        Ok(self)
    }
}

#[derive(Debug, Clone)]
pub struct SolidRow {
    pub amount_mol: f64,
    pub affinity: f64,
    pub objective_over_rt_mol: f64,
    pub balance_mol: Vec<f64>,
    /// Only for the classified corrector. Pins have no row and the
    /// optimizer never consumes this equation.
    pub residual: Option<f64>,
    /// Maximum of primal, dual and complementarity violations in feed units.
    pub violation: f64,
}

impl SolidSystem<'_> {
    pub fn solid_affinity(&self, s: usize, lambda: &[f64]) -> Result<f64> {
        if s >= self.gibbs.len() || lambda.len() != self.compiled.rank() {
            return Err(SolidError::Invalid("solid or dual dimension"));
        }
        let c = self.compiled;
        let mut si = dot(lambda, &c.solids()[s].balance) - self.gibbs[s];
        if c.inputs().solids[s].cage.is_some() {
            let plane = (0..self.standards.len())
                .map(|i| dot(lambda, &c.b().column(i)))
                .collect::<Vec<_>>();
            if let Some(value) = crate::rows::reaction::cage_saturation(
                c,
                s,
                self.temperature,
                &plane,
                &self.standards,
            )
            .map_err(|_| SolidError::Invalid("invalid cage saturation"))?
            {
                si += value.saturation_term;
            }
        }
        if !si.is_finite() {
            return Err(SolidError::Invalid("nonfinite affinity"));
        }
        Ok(si)
    }

    pub fn row(&self, s: usize, n: f64, present: bool, lambda: &[f64]) -> Result<SolidRow> {
        let affinity = self.solid_affinity(s, lambda)?;
        let solid = &self.compiled.solids()[s];
        let free = solid.column.is_some();
        if !n.is_finite() || (!free && (n != 0.0 || present)) {
            return Err(SolidError::Invalid("invalid solid amount or pin"));
        }
        let u = n / self.feed_total;
        let residual = free.then_some(if present { -affinity } else { n });
        let violation = if !free {
            0.0
        } else {
            let row = if present {
                affinity.abs().max(-u)
            } else {
                u.abs().max(affinity)
            };
            row.max((u * affinity).abs())
        };
        let objective_over_rt_mol = n * self.gibbs[s];
        let balance_mol: Vec<_> = solid.balance.iter().map(|b| b * n).collect();
        if !violation.is_finite()
            || !objective_over_rt_mol.is_finite()
            || balance_mol.iter().any(|b| !b.is_finite())
        {
            return Err(SolidError::Invalid("nonfinite solid row"));
        }
        Ok(SolidRow {
            amount_mol: n,
            affinity,
            objective_over_rt_mol,
            balance_mol,
            residual,
            violation,
        })
    }
}

/// Extensive enthalpy at the system pressure. An absent crystal needs no
/// thermal record, even when one is unavailable for the current temperature.
pub fn solid_enthalpy(
    s: &SolidSpec,
    amount_mol: f64,
    p: f64,
    reference: Option<SolidCalorics>,
) -> Result<f64> {
    if amount_mol == 0.0 {
        return Ok(0.0);
    }
    let data = reference.ok_or(SolidError::Invalid("missing solid calorics"))?;
    let h = amount_mol * data.at_system_pressure(s, p)?.enthalpy[0];
    if amount_mol < 0.0 || !h.is_finite() {
        return Err(SolidError::Invalid("invalid solid enthalpy"));
    }
    Ok(h)
}
