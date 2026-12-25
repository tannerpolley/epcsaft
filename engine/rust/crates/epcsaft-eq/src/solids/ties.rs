use super::{Result, SolidError, SolidSystem};
use crate::{
    inventory::frozen_assemblage,
    math::{FullPivLU, MathError, Matrix, SimplexControls},
    stoichiometry::{dot, product},
};
use epcsaft_core::numerical_policy::ADDITION_MATERIAL_BALANCE;

/// One redundant declaration and its linear combination of present solids.
#[derive(Debug, Clone, PartialEq)]
pub struct TieGroup {
    pub solid: usize,
    pub tied_with: Vec<usize>,
    pub weights: Vec<f64>,
}

fn gamma(n: usize) -> f64 {
    let m = n as f64 * f64::EPSILON;
    m / (1.0 - m)
}

impl TieGroup {
    // Small SI alone is insufficient if the present stationarity residual
    // conceals a resolved difference in proportional standard Gibbs energy.
    pub(super) fn consistent(&self, g: &[f64], errors: &[f64]) -> Result<bool> {
        let roundoff = gamma(self.weights.len() + 1);
        let radius = |s: usize| errors[s] + roundoff * g[s].abs();
        let bound = radius(self.solid)
            + self
                .tied_with
                .iter()
                .zip(&self.weights)
                .map(|(&s, w)| w.abs() * radius(s))
                .sum::<f64>();
        if !bound.is_finite() {
            return Err(MathError::NonFinite.into());
        }
        Ok(self.exchange_action(g)?.abs() <= bound)
    }

    /// Residual of a directional Gibbs perturbation on the exchange.
    /// A resolved nonzero value breaks the tie, precluding a smooth split.
    pub fn exchange_action(&self, dg: &[f64]) -> Result<f64> {
        let mut value = *dg.get(self.solid).ok_or(MathError::Dimension)?;
        if self.tied_with.len() != self.weights.len() {
            return Err(MathError::Dimension.into());
        }
        for (&s, &w) in self.tied_with.iter().zip(&self.weights) {
            value -= w * dg.get(s).ok_or(MathError::Dimension)?;
        }
        if !value.is_finite() {
            return Err(MathError::NonFinite.into());
        }
        Ok(value)
    }
}

impl SolidSystem<'_> {
    fn columns(&self, ids: &[usize]) -> Matrix {
        Matrix::from_fn(self.compiled.rank(), ids.len(), |k, j| {
            self.compiled.solids()[ids[j]].balance[k]
        })
    }

    pub(super) fn dependency(
        &self,
        s: usize,
        present: &[usize],
        controls: SimplexControls,
    ) -> Result<Option<TieGroup>> {
        if present.is_empty() || self.compiled.inputs().solids[s].cage.is_some() {
            return Ok(None);
        }
        let a = self.columns(present);
        let b = &self.compiled.solids()[s].balance;
        let weights = match FullPivLU::factor(&a, controls.lu)?.solve(b) {
            Ok(w) => w,
            Err(MathError::Residual) => return Ok(None),
            Err(e) => return Err(e.into()),
        };
        if product(&a, &weights)
            .iter()
            .zip(b)
            .any(|(x, y)| (x - y).abs() > ADDITION_MATERIAL_BALANCE.value)
        {
            return Ok(None);
        }
        let (tied_with, weights): (Vec<_>, Vec<_>) = present
            .iter()
            .copied()
            .zip(weights)
            .filter(|(_, w)| *w != 0.0)
            .unzip();
        Ok((!tied_with.is_empty()).then_some(TieGroup {
            solid: s,
            tied_with,
            weights,
        }))
    }

    /// Remove the conserved-plane component before pricing the optimal face.
    /// Unresolved exchanges have exactly zero cost for lexicographic pivots.
    pub(super) fn reduce_face(
        &self,
        ids: &[usize],
        amounts: &mut [f64],
        errors: &[f64],
        controls: SimplexControls,
    ) -> Result<()> {
        if ids.len() < 2 {
            return Ok(());
        }
        let a = self.columns(ids);
        let lu = FullPivLU::factor(&a, controls.lu)?;
        if lu.rank() == ids.len() {
            return Ok(());
        }
        let g: Vec<_> = ids.iter().map(|&s| self.gibbs[s]).collect();
        let gamma = gamma(ids.len());
        let mut costs = vec![0.0; ids.len()];
        for (j, cost) in costs.iter_mut().enumerate() {
            let mut exchange = lu.solve(&a.column(j))?;
            for (i, x) in exchange.iter_mut().enumerate() {
                *x = f64::from(i == j) - *x
            }
            let reduced = dot(&exchange, &g);
            let radius: f64 = ids
                .iter()
                .enumerate()
                .map(|(i, &s)| exchange[i].abs() * (errors[s] + gamma * g[i].abs()))
                .sum();
            if !reduced.is_finite() || !radius.is_finite() {
                return Err(SolidError::Math(MathError::NonFinite));
            }
            if reduced.abs() > radius {
                *cost = reduced
            }
        }
        let n: Vec<_> = ids.iter().map(|&s| amounts[s]).collect();
        let face = frozen_assemblage(&product(&a, &n), &a, &costs, controls)?;
        for (&s, n) in ids.iter().zip(face.amounts_mol) {
            amounts[s] = n
        }
        Ok(())
    }
}
