use super::{
    EquilibratedFactor, FactorDiagnostics, Result, SensitivityError, SensitivityPolicy,
    SolveDiagnostics, Sum, finite, norm, scale,
};
use crate::math::Matrix;

#[derive(Debug)]
pub struct LinearError {
    pub factor: FactorDiagnostics,
    pub solve: SolveDiagnostics,
    pub correction: Vec<f64>,
    pub floor: Vec<f64>,
    pub defect: Vec<f64>,
    pub radius: Vec<f64>,
}

fn check_scale(h: &[f64], n: usize) -> Result<()> {
    if h.len() != n {
        return Err(SensitivityError::Dimension);
    }
    if h.iter().any(|x| !x.is_finite() || *x <= 0.0) {
        return Err(SensitivityError::InvalidInput);
    }
    Ok(())
}

// Contract G diag(h) Dc x. Preserve the low part of every product until
// after summation so near-cancelling projections retain their small terms.
fn project(gradient: &[f64], physical: &[f64], x: &[f64]) -> Result<f64> {
    let mut sum = Sum::default();
    for ((&g, &h), &v) in gradient.iter().zip(physical).zip(x) {
        let product = g * h;
        sum.add_product(product, v);
        sum.add_product(g.mul_add(h, -product), v);
    }
    sum.value()
}

/// Project the Newton correction, supplied canonical row floors and remaining
/// solve defect into each row of G. J, residual and floors are in original
/// units. Only the factorization uses J diag(h).
pub fn linear_error(
    j: &Matrix,
    h: &[f64],
    residual: &[f64],
    row_floor: &[f64],
    gradients: &Matrix,
    policy: SensitivityPolicy,
) -> Result<LinearError> {
    let n = j.rows();
    if n != j.cols() || residual.len() != n || row_floor.len() != n || gradients.cols() != n {
        return Err(SensitivityError::Dimension);
    }
    check_scale(h, n)?;
    if row_floor.iter().any(|x| !x.is_finite() || *x < 0.0) {
        return Err(SensitivityError::InvalidInput);
    }
    let mut chart = j.clone();
    for i in 0..n {
        for k in 0..n {
            chart[(i, k)] = super::factor::scaled_product(j[(i, k)], h[k])?;
        }
    }
    let factor = EquilibratedFactor::new(&chart, policy)?;
    let info = factor.diagnostics();
    let physical = scale(h, &info.column)?;
    // LU consumes the leading part of J diag(h). Include the FMA tail in
    // both refinement and the reported defect of the original physical rows.
    let tail = Matrix::from_fn(n, n, |i, k| {
        j[(i, k)].mul_add(h[k], -chart[(i, k)]) * info.column[k] * info.row[i]
    });
    let right = scale(residual, &info.row)?
        .into_iter()
        .map(|x| -x)
        .collect::<Vec<_>>();
    let solved = factor.solve_scaled(&right, false, Some(&tail))?;
    let m = gradients.rows();
    let correction = (0..m)
        .map(|i| project(gradients.row(i), &physical, &solved.value))
        .collect::<Result<Vec<_>>>()?;
    let mut floor = vec![Sum::default(); m];
    let mut defect = vec![Sum::default(); m];
    let mut unit = vec![0.0; n];
    for i in 0..n {
        unit[i] = 1.0;
        let column = factor.solve_scaled(&unit, false, Some(&tail))?.value;
        unit[i] = 0.0;
        for k in 0..m {
            let action = project(gradients.row(k), &physical, &column)?.abs();
            floor[k].add_product(action, info.row[i] * row_floor[i]);
            defect[k].add_product(action, solved.diagnostics.residual[i].abs());
        }
    }
    let floor = floor
        .into_iter()
        .map(Sum::value)
        .collect::<Result<Vec<_>>>()?;
    let defect = defect
        .into_iter()
        .map(Sum::value)
        .collect::<Result<Vec<_>>>()?;
    let radius = (0..m)
        .map(|i| finite(correction[i].abs() + floor[i] + defect[i]))
        .collect::<Result<Vec<_>>>()?;
    Ok(LinearError {
        factor: info.clone(),
        solve: solved.diagnostics,
        correction,
        floor,
        defect,
        radius,
    })
}

#[derive(Clone, Copy, Debug)]
pub struct ClampedRow {
    pub row: usize,
    pub component: usize,
    /// Set only for a dielectric solvent in an ionic solvent-ratio phase.
    pub solvent_ratio_phase: Option<usize>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ClampProbe {
    pub row: usize,
    pub component: usize,
    pub magnitude: f64,
}

impl EquilibratedFactor {
    /// Probe a unit change of each (row, pinned primal column) pair. Dual
    /// responses do not count toward the scaled primal correction limit.
    pub fn probe_clamps(
        &self,
        clamps: &[ClampedRow],
        primal_size: usize,
        h: &[f64],
    ) -> Result<Vec<ClampProbe>> {
        let n = self.diagnostics().row.len();
        check_scale(h, n)?;
        if primal_size > n
            || clamps
                .iter()
                .any(|c| c.row >= n || c.component >= primal_size)
        {
            return Err(SensitivityError::Dimension);
        }
        let mut phases = std::collections::BTreeSet::new();
        for phase in clamps.iter().filter_map(|c| c.solvent_ratio_phase) {
            if !phases.insert(phase) {
                return Err(SensitivityError::ClampedSolventRatio { phase });
            }
        }
        let mut unit = vec![0.0; n];
        let mut probes = Vec::with_capacity(clamps.len());
        for &ClampedRow { row, component, .. } in clamps {
            unit[row] = 1.0;
            let mut response = self.solve(&unit)?.value;
            unit[row] = 0.0;
            response[component] = 0.0;
            for (x, s) in response[..primal_size].iter_mut().zip(h) {
                *x = finite(*x / s)?;
            }
            let probe = ClampProbe {
                row,
                component,
                magnitude: norm(&response[..primal_size]),
            };
            if probe.magnitude > self.policy.polish_correction_limit {
                return Err(SensitivityError::ClampDependent(probe));
            }
            probes.push(probe);
        }
        Ok(probes)
    }
}
