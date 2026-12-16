//! Normwise backward error and row-major linearization error estimates.
use crate::{Base, Failure};

pub fn backward_error<B: Base>(residual: B, jacobian_norm: B, solution: B, right: B) -> B {
    if residual == B::ZERO {
        return B::ZERO;
    }
    let denominator = jacobian_norm * solution + right;
    if denominator > B::ZERO {
        residual / denominator
    } else {
        B::INFINITY
    }
}

pub fn product_residual<B: Base>(a: B, b: B, p: B) -> Result<B, Failure> {
    a.mul_sub_residual(b, p)
}

/// Accumulate right - A x with both summation and product roundoff.
pub fn compensated_defect<B: Base>(
    a: &[B],
    x: &[B],
    right: &[B],
    out: &mut [B],
) -> Result<(), Failure> {
    if right.len() != out.len() || x.len().checked_mul(out.len()) != Some(a.len()) {
        return Err(Failure::Shape("linear defect dimensions"));
    }
    for (i, value) in out.iter_mut().enumerate() {
        let mut sum = right[i];
        let mut error = B::ZERO;
        for (j, &xj) in x.iter().enumerate() {
            let coefficient = -a[i * x.len() + j];
            let term = coefficient * xj;
            let next = sum + term;
            let part = next - sum;
            error +=
                (sum - (next - part)) + (term - part) + product_residual(coefficient, xj, term)?;
            sum = next;
        }
        *value = sum + error;
    }
    Ok(())
}

/// The larger of the scaled Jacobian roundoff and the inner evaluation floor.
pub fn canonical_row_floor<B: Base>(
    j: &[B],
    physical_scale: &[B],
    terms: &[B],
    inner: &[B],
    out: &mut [B],
) -> Result<(), Failure> {
    let n = physical_scale.len();
    if terms.len() != out.len()
        || inner.len() != out.len()
        || n.checked_mul(out.len()) != Some(j.len())
    {
        return Err(Failure::Shape("linear floor dimensions"));
    }
    let ne = B::from_f64(n as f64) * B::EPSILON;
    let gamma = ne / (B::ONE - ne);
    for (i, value) in out.iter_mut().enumerate() {
        let mut scale = B::ZERO;
        for (k, &s) in physical_scale.iter().enumerate() {
            scale += j[i * n + k].abs() * s;
        }
        let floor = inner[i] + B::EPSILON * terms[i];
        let propagated = gamma * scale;
        *value = if propagated < floor {
            floor
        } else {
            propagated
        };
    }
    Ok(())
}
