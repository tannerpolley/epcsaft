//! Fixed offsets are controls. Rigid compartment pressures are state variables.
use super::*;
use crate::declared::{PressureOffset, membrane};

pub(super) fn pressure<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    p: usize,
    base: S,
    y: &[S],
    control: &[S],
) -> Result<(S, S)> {
    let Some(spec) = c.topology().compartments.get(p) else {
        return Ok((base, S::ZERO));
    };
    let offset = match spec.offset {
        PressureOffset::Fixed(v) => {
            S::from_f64(v)
                + control
                    .get(series::extension_start(c) + c.compartment_slots[p])
                    .copied()
                    .unwrap_or(S::ZERO)
        }
        PressureOffset::Free { .. } => y[c.layout().column(Coordinate::PressureOffset(p)).unwrap()],
    };
    Ok((membrane::phase_pressure(base, offset)?, offset))
}

pub(super) fn volume<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    p: usize,
    g: &Geometry<S>,
    control: &[S],
) -> Result<S> {
    let PressureOffset::Free { volume_m3, .. } = c.topology().compartments[p].offset else {
        return Err(invalid("fixed offset with volume row"));
    };
    let target = S::from_f64(volume_m3)
        + control
            .get(series::extension_start(c) + c.compartment_slots[p])
            .copied()
            .unwrap_or(S::ZERO);
    require(positive(target.center()), "invalid phase volume")?;
    let f = &g.phases[p];
    Ok(membrane::volume_residual(f.amount, f.v, target))
}

/// Fixed-multiplier Lagrangian on the physical tangent. Offsets are
/// multipliers, so remove them by identity before imposing each N v row.
pub fn rigid_curvature(c: &CompiledSystem, at: &PhasePoint) -> Result<RigidCurvature> {
    use crate::math::{JacobiControls, Matrix, Svd, euclidean_norm, symmetric_eigen};
    require(
        c.topology().rigid_count() > 0 && at.point.len() == c.layout().unknown_count(),
        "expected complete rigid compartment point",
    )?;
    let width = at.point.len();
    let physical = (0..c.layout().primal_size())
        .filter(|&j| !matches!(c.layout().columns()[j], Coordinate::PressureOffset(_)))
        .collect::<Vec<_>>();
    let n = physical.len();
    let jac = jacobian_at(c, at, false)?;
    let mut weights = vec![0.; c.layout().rows().len()];
    let mut indices = vec![];
    for (i, r) in c.layout().rows().iter().enumerate() {
        weights[i] = match r.kind {
            RowKind::Moiety => -at.feed_total * at.point[c.layout().primal_size() + r.index],
            RowKind::Electro => {
                -at.phases[r.phase].amount
                    * at.point[c.layout().phases()[r.phase].charge_dual.unwrap()]
            }
            RowKind::Normalization | RowKind::PhaseVolume => 0.,
            RowKind::SolidAffinity if !at.present[r.index] => 0.,
            _ => continue,
        };
        indices.push(i);
    }
    let objective = thermodynamic_hessian_at(c, at)?;
    let weighted = constraint_hessian_at(c, at, &weights)?;
    let magnitude = |i: usize, j: usize| {
        let k = physical[i] * width + physical[j];
        objective[k].abs() + weighted[k].abs()
    };
    let d = (0..n)
        .map(|i| {
            if magnitude(i, i) > 0. {
                magnitude(i, i).sqrt().recip()
            } else {
                1.
            }
        })
        .collect::<Vec<_>>();
    let h = Matrix::from_fn(n, n, |i, j| {
        let k = physical[i] * width + physical[j];
        d[i] * (objective[k] + weighted[k]) * d[j]
    });
    let a = Matrix::from_fn(indices.len(), n, |i, j| {
        jac[indices[i] * width + physical[j]] * d[j]
    });
    let controls = JacobiControls {
        tolerance: f64::EPSILON,
        max_sweeps: policy::EQUILIBRIUM_MAX_ITERATIONS.value as usize,
    };
    let svd = Svd::factor(&a, controls).map_err(invalid)?;
    let scale = svd.values.first().copied().unwrap_or_default();
    let rank = svd
        .values
        .iter()
        .filter(|&&v| v > scale * crate::compile::lu_controls(&a).pivot_tolerance)
        .count();
    require(rank == a.rows(), "dependent rigid volume constraints")?;
    let z = Matrix::from_fn(n, n - rank, |i, j| svd.v[(i, j + rank)]);
    let hz = Matrix::from_fn(n, n - rank, |i, j| {
        (0..n).map(|k| h[(i, k)] * z[(k, j)]).sum()
    });
    let projected = Matrix::from_fn(n - rank, n - rank, |i, j| {
        let (i, j) = (i.min(j), i.max(j));
        (0..n).map(|k| z[(k, i)] * hz[(k, j)]).sum()
    });
    let minimum = if n == rank {
        None
    } else {
        Some(symmetric_eigen(&projected, controls).map_err(invalid)?.0[0])
    };
    let norm = |m: &Matrix| euclidean_norm((0..n).flat_map(|i| m.row(i)).copied());
    let size = norm(&Matrix::from_fn(n, n, |i, j| d[i] * magnitude(i, j) * d[j]));
    let band = f64::EPSILON * (n as f64 * size + 2. * (scale / svd.values[rank - 1]) * norm(&h));
    Ok(RigidCurvature {
        projected,
        minimum,
        band,
        tangent: Matrix::from_fn(n, n - rank, |i, j| d[i] * z[(i, j)]),
    })
}

pub struct RigidCurvature {
    pub projected: crate::math::Matrix,
    pub minimum: Option<f64>,
    pub band: f64,
    pub tangent: crate::math::Matrix,
}
