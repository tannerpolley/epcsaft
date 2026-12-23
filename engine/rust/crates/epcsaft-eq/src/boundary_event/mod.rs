//! Fixed-TP weak-solid actions (Eq. 3.63). The parent supplies qualified
//! chart derivatives at the common zero, with weak amounts freed.
use crate::math::{MathError, Matrix};
use crate::solid_lcp::{Equilibrated, LcpControls, LcpStatus, SolidBoundarySide, dot, solid_lcp};

pub struct BoundaryEvent<'a> {
    pub fixed_tp: bool,
    pub qualified_parent: bool,
    pub coincident_fluid_event: bool,
    /// Parent's complete list of zero-amount, zero-affinity solid ordinals.
    pub weak_solids: &'a [usize],
    /// Row and column order supplied to the reduction.
    pub listed_solids: &'a [usize],
}

/// Derivatives of regular rows F and nonnegative dual d = -ln(10) SI.
/// The external direction v is already contracted into both forcing vectors.
/// Each amount column is per unit u = n_s / N_feed.
pub struct BoundaryLinearization<'a> {
    pub jacobian: &'a Matrix,
    pub f_q_v: &'a [f64],
    pub f_u: &'a Matrix,
    pub d_q_v: &'a [f64],
    pub d_w: &'a Matrix,
    pub d_u: &'a Matrix,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BoundaryError {
    UnsupportedChart,
    UnqualifiedParent,
    SimultaneousEvents,
    InvalidWeakList,
    SingularJacobian,
    Math(MathError),
}

impl From<MathError> for BoundaryError {
    fn from(error: MathError) -> Self {
        Self::Math(error)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BoundaryStatus {
    Transverse,
    GrazingEvent,
    SimultaneousEvents,
    InconsistentEventSide,
    BudgetTruncated,
    Unresolved(MathError),
}

/// All slopes (including recession directions) and family totals use the
/// forward external coordinate. Multiply by -1 for motion into the before side.
#[derive(Debug)]
pub struct SideBoundaryAction {
    pub incident: SolidBoundarySide,
    /// One reconstructed regular-variable derivative per incident vertex.
    pub regular_slopes: Vec<Vec<f64>>,
}

#[derive(Debug)]
pub struct BoundaryActionResult {
    pub status: BoundaryStatus,
    pub forcing_h: Vec<f64>,
    pub reduced_matrix_m: Matrix,
    pub before: SideBoundaryAction,
    pub after: SideBoundaryAction,
}

fn status(before: LcpStatus, after: LcpStatus) -> BoundaryStatus {
    use LcpStatus::*;
    match (before, after) {
        (Unresolved(e), _) | (_, Unresolved(e)) => BoundaryStatus::Unresolved(e),
        (BudgetTruncated, _) | (_, BudgetTruncated) => BoundaryStatus::BudgetTruncated,
        (Singular, _) | (_, Singular) => BoundaryStatus::Unresolved(MathError::Singular),
        (Inconsistent, _) | (_, Inconsistent) => BoundaryStatus::InconsistentEventSide,
        (Multiple, _) | (_, Multiple) => BoundaryStatus::SimultaneousEvents,
        (Grazing, _) | (_, Grazing) => BoundaryStatus::GrazingEvent,
        (Unique, Unique) => BoundaryStatus::Transverse,
    }
}

/// Eliminate the regular variables once, then enumerate both sides using
/// one shared support budget in before/after order.
pub fn solid_boundary_actions(
    event: BoundaryEvent<'_>,
    rows: BoundaryLinearization<'_>,
    controls: LcpControls,
) -> Result<BoundaryActionResult, BoundaryError> {
    if !event.fixed_tp {
        return Err(BoundaryError::UnsupportedChart);
    }
    if !event.qualified_parent {
        return Err(BoundaryError::UnqualifiedParent);
    }
    if event.coincident_fluid_event
        || event
            .weak_solids
            .iter()
            .any(|s| !event.listed_solids.contains(s))
    {
        return Err(BoundaryError::SimultaneousEvents);
    }
    let n = event.listed_solids.len();
    if n == 0
        || event.listed_solids != event.weak_solids
        || event.listed_solids.windows(2).any(|w| w[0] >= w[1])
    {
        return Err(BoundaryError::InvalidWeakList);
    }
    let p = rows.f_q_v.len();
    let shape = |a: &Matrix| (a.rows(), a.cols());
    if shape(rows.jacobian) != (p, p)
        || shape(rows.f_u) != (p, n)
        || shape(rows.d_w) != (n, p)
        || shape(rows.d_u) != (n, n)
        || rows.d_q_v.len() != n
    {
        return Err(MathError::Dimension.into());
    }
    let factor = Equilibrated::factor(rows.jacobian, controls.lu()?)?;
    if factor.lu.rank() != p {
        return Err(BoundaryError::SingularJacobian);
    }
    let response = |forcing: &[f64]| {
        let rhs: Vec<_> = forcing.iter().map(|x| -x).collect();
        factor
            .solve(&rhs, controls.action_backward_error)
            .map(|(x, _)| x)
    };
    let fixed = response(rows.f_q_v)?;
    let columns = (0..n)
        .map(|j| response(&rows.f_u.column(j)))
        .collect::<Result<Vec<_>, _>>()?;
    let tangents = Matrix::from_fn(p, n, |i, j| columns[j][i]);
    let forcing_h: Vec<_> = (0..n)
        .map(|i| rows.d_q_v[i] + dot(rows.d_w.row(i), &fixed))
        .collect();
    let reduced_matrix_m = Matrix::from_fn(n, n, |i, j| {
        rows.d_u[(i, j)] + dot(rows.d_w.row(i), &columns[j])
    });
    let side = |sign: f64, max_subsets| -> Result<SideBoundaryAction, MathError> {
        let h: Vec<_> = forcing_h.iter().map(|x| sign * x).collect();
        let mut incident = solid_lcp(
            &h,
            &reduced_matrix_m,
            LcpControls {
                max_subsets,
                ..controls
            },
        )?;
        let mut regular_slopes = Vec::new();
        for branch in incident
            .branches
            .iter_mut()
            .chain(&mut incident.unresolved_amounts)
        {
            for x in branch
                .amount_slopes
                .iter_mut()
                .chain(&mut branch.dual_slopes)
            {
                *x *= sign;
            }
        }
        for branch in &incident.branches {
            let w: Vec<_> = (0..p)
                .map(|i| fixed[i] + dot(tangents.row(i), &branch.amount_slopes))
                .collect();
            if !w.iter().all(|x| x.is_finite()) {
                return Err(MathError::NonFinite);
            }
            regular_slopes.push(w);
        }
        for family in &mut incident.families {
            for x in family
                .totals
                .iter_mut()
                .chain(family.rays.iter_mut().flatten())
            {
                *x *= sign;
            }
        }
        Ok(SideBoundaryAction {
            incident,
            regular_slopes,
        })
    };
    let before = side(-1.0, controls.max_subsets)?;
    let after = side(1.0, controls.max_subsets - before.incident.subsets_examined)?;
    Ok(BoundaryActionResult {
        status: status(before.incident.status, after.incident.status),
        forcing_h,
        reduced_matrix_m,
        before,
        after,
    })
}

mod monitor;
mod segments;
pub use monitor::*;
pub use segments::*;
