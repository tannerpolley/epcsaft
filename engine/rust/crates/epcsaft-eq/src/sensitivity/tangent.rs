use super::{EquilibratedFactor, Result, SensitivityError, Solve, Sum, dot, finite, norm};
use crate::math::{LuControls, Matrix, PivotedQr};

impl EquilibratedFactor {
    /// The partial coefficient is evaluated with the unknown lane set to zero.
    pub fn tangent(&self, partial: &[f64]) -> Result<Solve> {
        self.solve(&partial.iter().map(|r| -r).collect::<Vec<_>>())
    }

    /// Propagate Taylor coefficients (derivative divided by k!). The callback
    /// receives k and the already solved coefficients for degrees 1 through k-1.
    pub fn directional(
        &self,
        order: usize,
        mut partial: impl FnMut(usize, &[Solve]) -> Result<Vec<f64>>,
    ) -> Result<Vec<Solve>> {
        factorial(order)?;
        let mut lanes = Vec::with_capacity(order);
        for k in 1..=order {
            match partial(k, &lanes).and_then(|residual| self.tangent(&residual)) {
                Ok(lane) => lanes.push(lane),
                Err(cause) if lanes.is_empty() => return Err(cause),
                Err(cause) => {
                    return Err(SensitivityError::HigherOrder {
                        completed: lanes,
                        cause: Box::new(cause),
                    });
                }
            }
        }
        Ok(lanes)
    }

    /// Contract a first variation without forming the forward tangent.
    pub fn adjoint_action(&self, gradient: &[f64], partial: &[f64]) -> Result<f64> {
        Ok(-dot(&self.adjoint(gradient)?.value, partial)?)
    }
}

fn factorial(order: usize) -> Result<f64> {
    match order {
        1 => Ok(1.0),
        2 => Ok(2.0),
        3 => Ok(6.0),
        _ => Err(SensitivityError::InvalidInput),
    }
}

pub fn directional_derivative(lanes: &[Solve]) -> Result<Vec<f64>> {
    let multiplier = factorial(lanes.len())?;
    lanes[lanes.len() - 1]
        .value
        .iter()
        .map(|x| finite(x * multiplier))
        .collect()
}

/// Recover a mixed derivative from Taylor coefficients along signed sums
/// of normalized directions. The d! in polarization cancels the Taylor d!.
pub fn mixed_derivative(
    directions: &[&[f64]],
    mut coefficient: impl FnMut(&[f64]) -> Result<Vec<f64>>,
) -> Result<Vec<f64>> {
    let order = directions.len();
    factorial(order)?;
    let width = directions[0].len();
    if width == 0 || directions.iter().any(|d| d.len() != width) {
        return Err(SensitivityError::Dimension);
    }
    let paths = 1usize << (order - 1);
    let mut magnitude = 1.0;
    let mut normalized = Vec::with_capacity(order);
    for d in directions {
        let size = norm(d);
        magnitude = finite(magnitude * size)?;
        normalized.push(
            d.iter()
                .map(|x| finite(if size == 0.0 { *x } else { x / size }))
                .collect::<Result<Vec<_>>>()?,
        );
    }
    let mut sums = Vec::new();
    for mask in 0..paths {
        let mut combined = normalized[0].clone();
        let mut weight = 1.0;
        for (bit, d) in normalized[1..].iter().enumerate() {
            let sign = if mask & (1 << bit) == 0 { 1.0 } else { -1.0 };
            weight *= sign;
            for (x, y) in combined.iter_mut().zip(d) {
                *x += sign * y;
            }
        }
        let lane = coefficient(&combined)?;
        if mask == 0 {
            sums.resize(lane.len(), Sum::default());
        }
        if lane.len() != sums.len() {
            return Err(SensitivityError::Dimension);
        }
        for (sum, x) in sums.iter_mut().zip(lane) {
            sum.add_product(weight, x);
        }
    }
    sums.into_iter()
        .map(|s| finite(s.value()? / paths as f64 * magnitude))
        .collect()
}

/// Columns of the orthogonal complement of the constraint row space.
pub fn null_space(constraints: &Matrix, controls: LuControls) -> Result<Matrix> {
    let qr = PivotedQr::factor(&constraints.transpose(), controls)?;
    let n = constraints.cols();
    Ok(Matrix::from_fn(n, n - qr.rank, |i, j| {
        qr.q[(i, qr.rank + j)]
    }))
}

pub fn project_tangent(
    constraints: &Matrix,
    direction: &[f64],
    controls: LuControls,
) -> Result<Vec<f64>> {
    if direction.len() != constraints.cols() {
        return Err(SensitivityError::Dimension);
    }
    let basis = null_space(constraints, controls)?;
    let coordinates = (0..basis.cols())
        .map(|j| dot(&basis.column(j), direction))
        .collect::<Result<Vec<_>>>()?;
    (0..basis.rows())
        .map(|i| dot(basis.row(i), &coordinates))
        .collect()
}
