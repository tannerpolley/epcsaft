//! Material-balance programs only. No equilibrium or stability assumption is
//! made. Certificates retain the original LP coordinates and minimization sign.
use crate::math::{
    FullPivLU, LinearProgram, Matrix, SimplexControls, SimplexResult, SimplexStatus,
};
use crate::stoichiometry::{dot, product};

#[derive(Debug)]
pub enum InventoryError {
    InvalidInput,
    DependentPresent,
    /// The isolated species alone cannot supply the specified minimum.
    InsufficientSupply {
        species: usize,
        capacity_mol: f64,
    },
    Infeasible(Box<SimplexResult>),
    /// max q = 0 on the closed fraction polytope.
    NoFiniteAmount(Box<SimplexResult>),
    Unbounded(Box<SimplexResult>),
    ExhaustedWork(Box<SimplexResult>),
    NumericalFailure(Box<SimplexResult>),
}

type Outcome<T> = Result<T, InventoryError>;

fn optimal(result: SimplexResult) -> Outcome<SimplexResult> {
    Err(match result.status {
        SimplexStatus::Optimal => return Ok(result),
        SimplexStatus::Unbounded { .. } => InventoryError::Unbounded(Box::new(result)),
        SimplexStatus::Infeasible { .. } => InventoryError::Infeasible(Box::new(result)),
        SimplexStatus::IterationLimit => InventoryError::ExhaustedWork(Box::new(result)),
        SimplexStatus::NumericalFailure => InventoryError::NumericalFailure(Box::new(result)),
    })
}

// Work in the solver's normalized coordinates and preserve the raw certificate.
fn clamp_nonnegative(x: &mut [f64], controls: SimplexControls) -> bool {
    for v in x {
        if !v.is_finite() || *v < -controls.feasibility_tolerance {
            return false;
        }
        *v = v.max(0.0);
    }
    true
}

fn finite(a: &Matrix) -> bool {
    (0..a.rows()).all(|i| a.row(i).iter().all(|v| v.is_finite()))
}

fn independent(a: &Matrix, columns: &[usize], controls: SimplexControls) -> Outcome<bool> {
    let sub = Matrix::from_fn(a.rows(), columns.len(), |i, j| a[(i, columns[j])]);
    let lu = FullPivLU::factor(&sub, controls.lu).map_err(|_| InventoryError::InvalidInput)?;
    Ok(lu.rank() == columns.len())
}

#[derive(Debug)]
pub struct Assemblage {
    pub amounts_mol: Vec<f64>,
    /// Primary cost optimum before declaration-order tie breaking. The RHS
    /// and amounts in this certificate are divided by unit_mol.
    pub certificate: SimplexResult,
    pub unit_mol: f64,
}

/// Minimize entrant cost over nonnegative amounts. Columns are declared
/// present phases followed by entrants, with one row per conserved quantity.
pub fn frozen_assemblage(
    balance: &[f64],
    columns: &Matrix,
    entering_cost: &[f64],
    controls: SimplexControls,
) -> Outcome<Assemblage> {
    let n = columns.cols();
    if columns.rows() != balance.len()
        || entering_cost.len() > n
        || !finite(columns)
        || balance.iter().chain(entering_cost).any(|v| !v.is_finite())
    {
        return Err(InventoryError::InvalidInput);
    }
    let present = n - entering_cost.len();
    if !independent(columns, &(0..present).collect::<Vec<_>>(), controls)? {
        return Err(InventoryError::DependentPresent);
    }
    let mut unit = balance.iter().map(|v| v.abs()).fold(0.0, f64::max);
    if unit == 0.0 {
        unit = 1.0;
    }
    let rhs: Vec<_> = balance.iter().map(|v| v / unit).collect();
    let mut cost = vec![0.0; n];
    cost[present..].copy_from_slice(entering_cost);
    let mut lower = vec![0.0; n];
    let mut upper = vec![f64::INFINITY; n];
    let certificate = optimal(
        LinearProgram {
            a: columns,
            b: &rhs,
            c: &cost,
            lower: &lower,
            upper: &upper,
        }
        .solve(controls),
    )?;
    let mut x = certificate.x.clone();
    let value = dot(&x, &cost);
    if !clamp_nonnegative(&mut x, controls) {
        return Err(InventoryError::NumericalFailure(Box::new(certificate)));
    }
    // Strictly priced columns cannot enter the optimal face. Maximize each
    // remaining amount with the primary cost and earlier optima fixed.
    let mut face = Vec::new();
    for (j, &r) in certificate.reduced_costs.iter().enumerate() {
        let dual_scale: f64 = certificate
            .y
            .iter()
            .enumerate()
            .map(|(i, y)| (columns[(i, j)] * y).abs())
            .sum();
        if x[j] > 0.0 || r <= controls.optimality_tolerance * (cost[j].abs() + dual_scale).max(1.0)
        {
            face.push(j);
        } else {
            upper[j] = 0.0;
        }
    }
    if !independent(columns, &face, controls)? {
        let a = Matrix::from_fn(columns.rows() + 1, n, |i, j| {
            if i == columns.rows() {
                cost[j]
            } else {
                columns[(i, j)]
            }
        });
        let mut b = rhs;
        b.push(value);
        for j in face {
            let mut c = vec![0.0; n];
            c[j] = -1.0;
            let tie = optimal(
                LinearProgram {
                    a: &a,
                    b: &b,
                    c: &c,
                    lower: &lower,
                    upper: &upper,
                }
                .solve(controls),
            )?;
            x = tie.x.clone();
            if !clamp_nonnegative(&mut x, controls) {
                return Err(InventoryError::NumericalFailure(Box::new(tie)));
            }
            lower[j] = x[j];
            upper[j] = x[j];
        }
    }
    let positive: Vec<_> = (0..n).filter(|&j| x[j] > 0.0).collect();
    let amounts_mol: Vec<_> = x.iter().map(|v| v * unit).collect();
    let restored = product(columns, &amounts_mol);
    let restored_cost = dot(&cost, &x);
    if !restored_cost.is_finite()
        || !value.is_finite()
        || amounts_mol.iter().any(|&v| !v.is_finite() || v < 0.0)
        || restored.iter().zip(balance).any(|(a, b)| {
            !a.is_finite() || (a - b).abs() > controls.feasibility_tolerance * unit.max(1.0)
        })
        || (restored_cost - value).abs() > controls.optimality_tolerance * value.abs().max(1.0)
        || !independent(columns, &positive, controls)?
    {
        return Err(InventoryError::NumericalFailure(Box::new(certificate)));
    }
    Ok(Assemblage {
        amounts_mol,
        certificate,
        unit_mol: unit,
    })
}

#[derive(Clone, Copy)]
pub struct Donors<'a> {
    pub balances: &'a Matrix,
    pub charges: &'a [i32],
    /// N_p x_pi in mol, one row per donor. Unsupported entries are zero.
    pub available_mol: &'a Matrix,
    pub feed_total_mol: f64,
}

#[derive(Debug)]
pub struct DonorTransfer {
    pub capacity_mol: f64,
    /// Species withdrawn per mol of trial, by donor. Empty for unchanged donors.
    pub per_mole: Vec<Vec<f64>>,
    /// Coupled withdrawals in donor-major order, then β, all divided by feed
    /// total. Isolated neutral species are accounted for analytically.
    pub certificate: SimplexResult,
}

/// Maximize supply of a neutral trial. Set minimum_mol to zero for the
/// capacity problem, where no supply is a feasible zero optimum.
pub fn donor_transfer(
    donors: Donors<'_>,
    trial: &[f64],
    minimum_mol: f64,
    controls: SimplexControls,
) -> Outcome<DonorTransfer> {
    let Donors {
        balances: b,
        charges,
        available_mol: supply,
        feed_total_mol: total,
    } = donors;
    let n = trial.len();
    let phases = supply.rows();
    let z: Vec<_> = charges.iter().map(|&v| f64::from(v)).collect();
    let tol = controls.feasibility_tolerance;
    if n == 0
        || b.cols() != n
        || supply.cols() != n
        || z.len() != n
        || !finite(b)
        || !total.is_finite()
        || total <= 0.0
        || !minimum_mol.is_finite()
        || minimum_mol < 0.0
        || trial.iter().any(|&v| !v.is_finite() || v < 0.0)
        || (trial.iter().sum::<f64>() - 1.0).abs() > tol
        || dot(&z, trial).abs() > tol
        || (0..phases).any(|p| supply.row(p).iter().any(|&v| !v.is_finite() || v < 0.0))
    {
        return Err(InventoryError::InvalidInput);
    }
    let mut isolated = vec![false; n];
    let mut coupled = Vec::new();
    for k in 0..b.rows() {
        let mut nonzero = (0..n).filter(|&i| b[(k, i)] != 0.0);
        if let Some(i) = nonzero.next()
            && charges[i] == 0
            && nonzero.next().is_none()
            && (0..b.rows()).all(|r| r == k || b[(r, i)] == 0.0)
        {
            isolated[i] = true;
        } else {
            coupled.push(k);
        }
    }
    let mut available = vec![0.0; n];
    let mut capacity = f64::INFINITY;
    for i in 0..n {
        if isolated[i] && trial[i] > 0.0 {
            available[i] = (0..phases).map(|p| supply[(p, i)]).sum();
            let ratio = available[i] / trial[i];
            if ratio < minimum_mol {
                return Err(InventoryError::InsufficientSupply {
                    species: i,
                    capacity_mol: ratio,
                });
            }
            capacity = capacity.min(ratio);
        }
    }
    let cells: Vec<_> = (0..phases)
        .flat_map(|p| (0..n).map(move |i| (p, i)))
        .filter(|&(_, i)| !isolated[i])
        .collect();
    let beta = cells.len();
    let target = product(b, trial);
    let charge_rows = if charges.iter().any(|&z| z != 0) {
        phases
    } else {
        0
    };
    let a = Matrix::from_fn(coupled.len() + charge_rows, beta + 1, |k, j| {
        if j == beta {
            if k < coupled.len() {
                -target[coupled[k]]
            } else {
                0.0
            }
        } else {
            let (p, i) = cells[j];
            if k < coupled.len() {
                b[(coupled[k], i)]
            } else if k == coupled.len() + p {
                z[i]
            } else {
                0.0
            }
        }
    });
    let mut upper: Vec<_> = cells.iter().map(|&(p, i)| supply[(p, i)] / total).collect();
    upper.push(capacity / total);
    let mut lower = vec![0.0; beta + 1];
    lower[beta] = minimum_mol / total;
    let mut c = vec![0.0; beta + 1];
    c[beta] = -1.0;
    let certificate = optimal(
        LinearProgram {
            a: &a,
            b: &vec![0.0; a.rows()],
            c: &c,
            lower: &lower,
            upper: &upper,
        }
        .solve(controls),
    )?;
    let mut x = certificate.x.clone();
    if !clamp_nonnegative(&mut x, controls) {
        return Err(InventoryError::NumericalFailure(Box::new(certificate)));
    }
    if x != certificate.x
        && (0..a.rows()).any(|k| {
            let residual = dot(a.row(k), &x);
            !residual.is_finite() || residual.abs() > tol
        })
    {
        return Err(InventoryError::NumericalFailure(Box::new(certificate)));
    }
    let fraction = x[beta];
    let capacity_mol = fraction * total;
    let mut per_mole = vec![Vec::new(); phases];
    let mut sum = vec![0.0; n];
    let mut cell = 0;
    if capacity_mol > 0.0 {
        for (p, row) in per_mole.iter_mut().enumerate() {
            let mut take = vec![0.0; n];
            for i in 0..n {
                if !isolated[i] {
                    take[i] = x[cell] / fraction;
                    cell += 1;
                } else if trial[i] > 0.0 {
                    take[i] = trial[i] * (supply[(p, i)] / available[i]);
                }
                if !take[i].is_finite()
                    || take[i] < 0.0
                    || take[i] * capacity_mol > supply[(p, i)] + tol * total
                {
                    return Err(InventoryError::NumericalFailure(Box::new(certificate)));
                }
                sum[i] += take[i];
            }
            let charge = dot(&z, &take);
            if !charge.is_finite() || charge.abs() > tol {
                return Err(InventoryError::NumericalFailure(Box::new(certificate)));
            }
            if take.iter().any(|&v| v > 0.0) {
                *row = take;
            }
        }
    }
    if !capacity_mol.is_finite()
        || capacity_mol < 0.0
        || minimum_mol - capacity_mol > tol * total
        || (capacity_mol > 0.0
            && product(b, &sum)
                .iter()
                .zip(target)
                .any(|(a, t)| !a.is_finite() || (a - t).abs() > tol * t.abs().max(1.0)))
    {
        return Err(InventoryError::NumericalFailure(Box::new(certificate)));
    }
    Ok(DonorTransfer {
        capacity_mol,
        per_mole,
        certificate,
    })
}

#[derive(Clone, Copy)]
pub struct Inventory<'a> {
    pub balances: &'a Matrix,
    /// B n_feed in mol, before division by the feed total.
    pub totals_mol: &'a [f64],
    pub feed_total_mol: f64,
    /// Union of the admitted phase supports.
    pub supported: &'a [bool],
}

#[derive(Clone, Copy, Debug)]
pub enum Quantity {
    Amount,
    Fraction { floor: f64 },
}

#[derive(Debug)]
pub struct Extremum {
    /// Moles for amount bounds, dimensionless for fraction bounds.
    pub value: f64,
    /// n/N_feed or [x, τ] where τ = N_feed / sum(n).
    pub witness: Vec<f64>,
    /// Absent at a limiting extremum (τ = 0).
    pub amounts_mol: Option<Vec<f64>>,
    pub max_residual: f64,
    /// yᵀB in maximization sign for a zero amount maximum.
    pub conserved_functional: Option<Vec<f64>>,
    /// Cost +e_i for minimum, -e_i for maximum. Fraction LPs use q, not τ.
    pub certificate: SimplexResult,
}

#[derive(Debug)]
pub struct InventoryBound {
    pub species: usize,
    pub supported: bool,
    pub minimum: Outcome<Extremum>,
    pub maximum: Outcome<Extremum>,
}

#[derive(Debug)]
pub struct InventoryBounds {
    pub bounds: Vec<InventoryBound>,
    /// q = tau_scale τ. Fraction feasibility maximizes q once per request.
    pub tau_scale: f64,
    pub finite_witness: Option<Vec<f64>>,
    pub feasibility: Option<SimplexResult>,
}

/// Bound each requested species over B n = B n_feed, n ≥ 0. For fractions,
/// impose the supported-species floor and separately prove a finite point
/// exists before optimizing on the closure, which also admits τ = 0.
pub fn inventory_bounds(
    inventory: Inventory<'_>,
    indices: &[usize],
    quantity: Quantity,
    controls: SimplexControls,
) -> Outcome<InventoryBounds> {
    let Inventory {
        balances: b,
        totals_mol,
        feed_total_mol: total,
        supported,
    } = inventory;
    let n = supported.len();
    let (fraction, floor) = match quantity {
        Quantity::Amount => (false, 0.0),
        Quantity::Fraction { floor } => (true, floor),
    };
    let count = supported.iter().filter(|&&v| v).count();
    if n == 0
        || b.cols() != n
        || b.rows() != totals_mol.len()
        || !finite(b)
        || !total.is_finite()
        || total <= 0.0
        || totals_mol.iter().any(|v| !v.is_finite())
        || !floor.is_finite()
        || floor < 0.0
        || floor * count as f64 > 1.0
        || indices.iter().any(|&j| j >= n)
    {
        return Err(InventoryError::InvalidInput);
    }
    let rhs: Vec<_> = totals_mol.iter().map(|v| v / total).collect();
    let tau_scale = if fraction {
        rhs.iter()
            .filter(|&&v| v != 0.0)
            .map(|v| v.abs())
            .reduce(f64::max)
            .unwrap_or(1.0)
    } else {
        1.0
    };
    let width = n + usize::from(fraction);
    let mut lower = vec![0.0; width];
    let mut upper = vec![f64::INFINITY; width];
    for (i, &active) in supported.iter().enumerate() {
        if active {
            lower[i] = floor;
        } else {
            upper[i] = 0.0;
        }
    }
    let a = Matrix::from_fn(b.rows() + usize::from(fraction), width, |k, j| {
        if k == b.rows() {
            f64::from(j < n)
        } else if j == n {
            -rhs[k] / tau_scale
        } else {
            b[(k, j)]
        }
    });
    let mut target = rhs.clone();
    if fraction {
        target.fill(0.0);
        target.push(1.0);
    }
    let solve = |i: usize, sign: f64| {
        let mut c = vec![0.0; width];
        c[i] = sign;
        LinearProgram {
            a: &a,
            b: &target,
            c: &c,
            lower: &lower,
            upper: &upper,
        }
        .solve(controls)
    };
    // Recheck original balances after undoing the q scaling, including
    // feasibility points formed by summing a base and recession ray.
    let diagnose = |x: &[f64]| {
        if x.iter().any(|v| !v.is_finite()) {
            return f64::INFINITY;
        }
        let tau = if fraction { x[n] } else { 1.0 };
        let mut error = if fraction {
            (x[..n].iter().sum::<f64>() - 1.0).abs()
        } else {
            0.0
        };
        for j in 0..width {
            error = error.max(lower[j] - x[j]).max(x[j] - upper[j]);
        }
        for (k, r) in rhs.iter().enumerate() {
            let defect = dot(b.row(k), &x[..n]) - r * tau;
            if !defect.is_finite() {
                return f64::INFINITY;
            }
            error = error.max(defect.abs());
        }
        error
    };
    let mut finite_witness = None;
    let mut feasibility = None;
    if fraction {
        let result = match optimal(solve(n, -1.0)) {
            Ok(optimum) => optimum,
            Err(InventoryError::Unbounded(ray)) => *ray,
            Err(error) => return Err(error),
        };
        let mut x = result.x.clone();
        if let SimplexStatus::Unbounded { primal_ray } = &result.status {
            if primal_ray[n] <= 0.0 {
                return Err(InventoryError::NumericalFailure(Box::new(result)));
            }
            for (v, d) in x.iter_mut().zip(primal_ray) {
                *v += d;
            }
        }
        if !clamp_nonnegative(&mut x, controls) {
            return Err(InventoryError::NumericalFailure(Box::new(result)));
        }
        x[n] /= tau_scale;
        if diagnose(&x) > controls.feasibility_tolerance {
            return Err(InventoryError::NumericalFailure(Box::new(result)));
        }
        if x[n] == 0.0 {
            return Err(InventoryError::NoFiniteAmount(Box::new(result)));
        }
        finite_witness = Some(x);
        feasibility = Some(result);
    }
    let extremum = |i, sign| {
        let certificate = optimal(solve(i, sign))?;
        let mut x = certificate.x.clone();
        if !clamp_nonnegative(&mut x, controls) {
            return Err(InventoryError::NumericalFailure(Box::new(certificate)));
        }
        if fraction {
            x[n] /= tau_scale;
        }
        let tau = if fraction { x[n] } else { 1.0 };
        let max_residual = diagnose(&x);
        let value = if fraction { x[i] } else { x[i] * total };
        let amounts_mol =
            (tau > 0.0).then(|| x[..n].iter().map(|&v| v * total / tau).collect::<Vec<_>>());
        if max_residual > controls.feasibility_tolerance
            || !value.is_finite()
            || amounts_mol.iter().flatten().any(|v| !v.is_finite())
        {
            return Err(InventoryError::NumericalFailure(Box::new(certificate)));
        }
        let conserved_functional = (!fraction && sign < 0.0 && x[i] == 0.0)
            .then(|| (0..n).map(|j| -dot(&b.column(j), &certificate.y)).collect());
        Ok(Extremum {
            value,
            witness: x,
            amounts_mol,
            max_residual,
            conserved_functional,
            certificate,
        })
    };
    let bounds = indices
        .iter()
        .map(|&i| InventoryBound {
            species: i,
            supported: supported[i],
            minimum: extremum(i, 1.0),
            maximum: extremum(i, -1.0),
        })
        .collect();
    Ok(InventoryBounds {
        bounds,
        tau_scale,
        finite_witness,
        feasibility,
    })
}

/// Reachable amount face for xi = lower + t. The last two column blocks
/// are t and its complementary slack, in the same mol basis as the species.
pub(crate) fn open_bounds(
    inventory: Inventory<'_>,
    titrants: &[crate::open::Titrant],
    indices: &[usize],
    controls: SimplexControls,
) -> Outcome<InventoryBounds> {
    let b = inventory.balances;
    let (n, r, k) = (b.cols(), b.rows(), titrants.len());
    let directions: Vec<_> = titrants.iter().map(|t| product(b, &t.direction)).collect();
    let mut rhs = inventory.totals_mol.to_vec();
    for (t, d) in titrants.iter().zip(&directions) {
        for (v, &slope) in rhs.iter_mut().zip(d) {
            *v += t.lower * slope;
        }
    }
    rhs.extend(titrants.iter().map(|t| t.upper - t.lower));
    let a = Matrix::from_fn(r + k, n + 2 * k, |i, j| {
        if i < r {
            if j < n {
                b[(i, j)]
            } else if j < n + k {
                -directions[j - n][i]
            } else {
                0.
            }
        } else {
            f64::from(j == n + i - r || j == n + k + i - r)
        }
    });
    let mut supported = inventory.supported.to_vec();
    supported.resize(a.cols(), true);
    inventory_bounds(
        Inventory {
            balances: &a,
            totals_mol: &rhs,
            supported: &supported,
            ..inventory
        },
        indices,
        Quantity::Amount,
        controls,
    )
}
