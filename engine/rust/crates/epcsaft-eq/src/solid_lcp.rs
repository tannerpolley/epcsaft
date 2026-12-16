//! Supported vertices and recession directions of the reduced solid Gibbs LCP
//! (Eq. 3.63, solid_boundary_complementarity_action).
use crate::math::{FullPivLU, LuControls, MathError, Matrix};
use crate::solid_family::{SolidSolutionFamily, families};

#[derive(Clone, Copy, Debug)]
pub struct LcpControls {
    pub pivot_tolerance: f64,
    pub action_backward_error: f64,
    /// Minimum resolved positive slope in feed fractions. Zero means strict positivity.
    pub amount_tolerance: f64,
    /// Includes the empty support.
    pub max_subsets: usize,
}

impl LcpControls {
    pub(crate) fn lu(self) -> Result<LuControls, MathError> {
        if !(0.0..1.0).contains(&self.pivot_tolerance)
            || !(0.0..1.0).contains(&self.action_backward_error)
            || !self.amount_tolerance.is_finite()
            || self.amount_tolerance < 0.0
        {
            return Err(MathError::InvalidInput);
        }
        Ok(LuControls {
            pivot_tolerance: self.pivot_tolerance,
            residual_tolerance: self.action_backward_error,
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LcpStatus {
    Unique,
    Grazing,
    Multiple,
    /// No supported vertex and the pivot cutoff discarded a nonzero pivot.
    Singular,
    Inconsistent,
    BudgetTruncated,
    Unresolved(MathError),
}

#[derive(Debug)]
pub struct SolidBoundaryBranch {
    /// Positions within the weak list, in declaration order.
    pub entering: Vec<usize>,
    pub amount_slopes: Vec<f64>,
    pub dual_slopes: Vec<f64>,
    pub backward_error: f64,
    pub grazing: bool,
    pub(crate) bands: Vec<f64>,
}

#[derive(Debug)]
pub struct SolidBoundarySide {
    pub status: LcpStatus,
    pub branches: Vec<SolidBoundaryBranch>,
    /// Feasible supports below the requested amount resolution.
    pub unresolved_amounts: Vec<SolidBoundaryBranch>,
    pub families: Vec<SolidSolutionFamily>,
    pub subsets_examined: usize,
    /// Singular principal blocks need not imply a singular or infeasible event.
    pub singular_subsets: usize,
}

pub(crate) fn dot(a: &[f64], x: &[f64]) -> f64 {
    a.iter().zip(x).map(|(a, x)| a * x).sum()
}

fn norm(x: &[f64]) -> f64 {
    x.iter().map(|v| v.abs()).fold(0.0, f64::max)
}

// Binary scalings keep the transformations exact in the normal range.
fn power(magnitude: f64) -> f64 {
    if magnitude == 0.0 {
        return 1.0;
    }
    let exponent = -magnitude.log2().round();
    if exponent >= f64::from(f64::MAX_EXP) {
        return 1.0;
    }
    exponent.max(f64::from(f64::MIN_EXP - 1)).exp2()
}

pub(crate) struct Equilibrated {
    pub(crate) lu: FullPivLU,
    rows: Vec<f64>,
    columns: Vec<f64>,
    scaled: Matrix,
}

impl Equilibrated {
    pub(crate) fn factor(a: &Matrix, controls: LuControls) -> Result<Self, MathError> {
        let columns: Vec<_> = (0..a.cols()).map(|j| power(norm(&a.column(j)))).collect();
        let mut scaled = Matrix::from_fn(a.rows(), a.cols(), |i, j| a[(i, j)] * columns[j]);
        let rows: Vec<_> = (0..a.rows()).map(|i| power(norm(scaled.row(i)))).collect();
        for i in 0..a.rows() {
            for j in 0..a.cols() {
                scaled[(i, j)] *= rows[i];
            }
        }
        Ok(Self {
            lu: FullPivLU::factor(&scaled, controls)?,
            rows,
            columns,
            scaled,
        })
    }

    fn unscale(&self, x: &[f64]) -> Result<Vec<f64>, MathError> {
        let u: Vec<_> = x.iter().zip(&self.columns).map(|(x, c)| x * c).collect();
        if !u.iter().all(|v| v.is_finite()) {
            return Err(MathError::NonFinite);
        }
        Ok(u)
    }

    pub(crate) fn solve(&self, rhs: &[f64], tolerance: f64) -> Result<(Vec<f64>, f64), MathError> {
        let b: Vec<_> = rhs.iter().zip(&self.rows).map(|(b, r)| b * r).collect();
        let mut x = self.lu.solve(&b)?;
        let defect = |x: &[f64]| -> Result<Vec<f64>, MathError> {
            let r: Vec<_> = b
                .iter()
                .enumerate()
                .map(|(i, b)| b - dot(self.scaled.row(i), x))
                .collect();
            if !r.iter().all(|v| v.is_finite()) {
                return Err(MathError::NonFinite);
            }
            Ok(r)
        };
        let correction = self.lu.solve(&defect(&x)?)?;
        for (xi, dx) in x.iter_mut().zip(correction) {
            *xi += dx;
        }
        let matrix_norm = (0..b.len())
            .map(|i| self.scaled.row(i).iter().map(|a| a.abs()).sum::<f64>())
            .fold(0.0, f64::max);
        let scale = matrix_norm * norm(&x) + norm(&b);
        let error = if scale == 0.0 {
            0.0
        } else {
            norm(&defect(&x)?) / scale
        };
        if !scale.is_finite() || error > tolerance {
            return Err(MathError::Residual);
        }
        Ok((self.unscale(&x)?, error))
    }
}

/// Enumerate independent supports in declaration order. The returned slopes
/// are oriented into this side. A truncated list never establishes uniqueness.
pub fn solid_lcp(
    h: &[f64],
    m: &Matrix,
    controls: LcpControls,
) -> Result<SolidBoundarySide, MathError> {
    let n = h.len();
    if n == 0 || (m.rows(), m.cols()) != (n, n) {
        return Err(MathError::Dimension);
    }
    if !h.iter().all(|v| v.is_finite()) || (0..n).any(|i| !m.row(i).iter().all(|v| v.is_finite())) {
        return Err(MathError::NonFinite);
    }
    let lu = controls.lu()?;
    let mut out = SolidBoundarySide {
        status: LcpStatus::Inconsistent,
        branches: vec![],
        unresolved_amounts: vec![],
        families: vec![],
        subsets_examined: 0,
        singular_subsets: 0,
    };
    let mut rays = Vec::new();
    let mut active = Vec::new();
    let mut next = 0;
    loop {
        if out.subsets_examined == controls.max_subsets {
            out.status = LcpStatus::BudgetTruncated;
            break;
        }
        out.subsets_examined += 1;
        match support(h, m, &active, controls, lu, &mut out, &mut rays) {
            Ok(true) => {}
            Ok(false) => next = n,
            Err(e) => {
                out.status = LcpStatus::Unresolved(e);
                break;
            }
        }
        // Depth-first traversal without a bit-mask width limit.
        while next == n {
            let Some(last) = active.pop() else { break };
            next = last + 1;
        }
        if next == n {
            break;
        }
        active.push(next);
        next += 1;
    }
    match families(&out.branches, &rays, lu) {
        Ok(f) => out.families = f,
        Err(e) => out.status = LcpStatus::Unresolved(e),
    }
    if matches!(out.status, LcpStatus::Inconsistent | LcpStatus::Singular)
        && (!out.branches.is_empty() || !out.unresolved_amounts.is_empty())
    {
        out.status = if out.branches.len() > 1 || !out.families.is_empty() {
            LcpStatus::Multiple
        } else if !out.unresolved_amounts.is_empty() || out.branches[0].grazing {
            LcpStatus::Grazing
        } else {
            LcpStatus::Unique
        };
    }
    Ok(out)
}

// Return whether extending this support can still give an independent vertex.
fn support(
    h: &[f64],
    m: &Matrix,
    active: &[usize],
    controls: LcpControls,
    lu: LuControls,
    out: &mut SolidBoundarySide,
    rays: &mut Vec<SolidBoundaryBranch>,
) -> Result<bool, MathError> {
    let k = active.len();
    let mut u = vec![0.0; h.len()];
    let mut error = 0.0;
    if k != 0 {
        let block = Matrix::from_fn(k, k, |i, j| m[(active[i], active[j])]);
        let factor = Equilibrated::factor(&block, lu)?;
        if factor.lu.rank() < k {
            out.singular_subsets += 1;
            // An unresolved nonzero pivot can hide an independent vertex.
            // If no other support works, avoid claiming inconsistency.
            if (0..k).all(|i| factor.lu.packed()[(i, i)] != 0.0) {
                out.status = LcpStatus::Singular;
            }
            let full =
                Equilibrated::factor(&Matrix::from_fn(h.len(), k, |i, j| m[(i, active[j])]), lu)?;
            // In the Gibbs case the ray preserves every dual. Also admit a
            // principal kernel with positive dual change outside its support.
            let kernel = if full.lu.rank() < k { &full } else { &factor };
            if kernel.lu.rank() + 1 == k {
                let r = kernel.unscale(&kernel.lu.kernel()?.column(0))?;
                let scale = norm(&r);
                if scale > 0.0 && r.iter().all(|&v| v > 0.0) {
                    for (&i, v) in active.iter().zip(r) {
                        u[i] = v / scale;
                    }
                    if let Some(ray) = checked_branch(
                        &vec![0.0; h.len()],
                        m,
                        active,
                        u,
                        0.0,
                        lu.residual_tolerance,
                    )? {
                        rays.push(ray);
                    }
                }
            }
            return Ok(full.lu.rank() == k);
        }
        let rhs: Vec<_> = active.iter().map(|&i| -h[i]).collect();
        let (x, backward) = factor.solve(&rhs, lu.residual_tolerance)?;
        error = backward;
        if x.iter().any(|&v| v <= 0.0) {
            return Ok(true);
        }
        for (&i, v) in active.iter().zip(x) {
            u[i] = v;
        }
    }
    if let Some(vertex) = checked_branch(h, m, active, u, error, lu.residual_tolerance)? {
        if active
            .iter()
            .any(|&i| vertex.amount_slopes[i] <= controls.amount_tolerance)
        {
            // The equations admit the support, but the sign is unresolved
            // at the requested amount resolution.
            out.unresolved_amounts.push(vertex);
        } else {
            out.branches.push(vertex);
        }
    }
    Ok(true)
}

fn checked_branch(
    h: &[f64],
    m: &Matrix,
    active: &[usize],
    u: Vec<f64>,
    error: f64,
    eps: f64,
) -> Result<Option<SolidBoundaryBranch>, MathError> {
    let mut dual_slopes = Vec::with_capacity(h.len());
    let mut bands = Vec::with_capacity(h.len());
    let mut grazing = false;
    for (i, &forcing) in h.iter().enumerate() {
        let dual = forcing + dot(m.row(i), &u);
        let scale = forcing.abs()
            + m.row(i)
                .iter()
                .zip(&u)
                .map(|(a, x)| (a * x).abs())
                .sum::<f64>();
        if !dual.is_finite() || !scale.is_finite() {
            return Err(MathError::NonFinite);
        }
        let band = eps * scale;
        if dual < -band || (u[i] > 0.0 && dual.abs() > band) {
            return Ok(None);
        }
        grazing |= u[i] == 0.0 && dual.abs() <= band;
        dual_slopes.push(dual);
        bands.push(band);
    }
    Ok(Some(SolidBoundaryBranch {
        entering: active.to_vec(),
        amount_slopes: u,
        dual_slopes,
        backward_error: error,
        grazing,
        bands,
    }))
}
