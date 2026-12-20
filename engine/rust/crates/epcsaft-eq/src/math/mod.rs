//! Small dense equilibrium systems. All thresholds are supplied by the caller.
mod decomposition;
mod lu;
mod simplex;

pub use decomposition::*;
pub use lu::*;
pub use simplex::*;

use std::ops::{Index, IndexMut};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MathError {
    Dimension,
    InvalidInput,
    Singular,
    NotPositiveDefinite,
    Residual,
    NonFinite,
    IterationLimit,
}

/// Row-major matrix. Empty dimensions are retained, including empty kernels.
#[derive(Clone, Debug, PartialEq)]
pub struct Matrix {
    rows: usize,
    cols: usize,
    data: Vec<f64>,
}

impl Matrix {
    pub fn new(rows: usize, cols: usize, data: Vec<f64>) -> Result<Self, MathError> {
        if rows.checked_mul(cols) != Some(data.len()) {
            return Err(MathError::Dimension);
        }
        Ok(Self { rows, cols, data })
    }

    pub fn from_fn(rows: usize, cols: usize, mut f: impl FnMut(usize, usize) -> f64) -> Self {
        let mut data = Vec::with_capacity(rows * cols);
        for i in 0..rows {
            for j in 0..cols {
                data.push(f(i, j));
            }
        }
        Self { rows, cols, data }
    }

    pub fn identity(n: usize) -> Self {
        Self::from_fn(n, n, |i, j| f64::from(i == j))
    }

    pub fn rows(&self) -> usize {
        self.rows
    }
    pub fn cols(&self) -> usize {
        self.cols
    }
    pub fn row(&self, i: usize) -> &[f64] {
        &self.data[i * self.cols..(i + 1) * self.cols]
    }
    pub fn column(&self, j: usize) -> Vec<f64> {
        (0..self.rows).map(|i| self[(i, j)]).collect()
    }
    pub fn transpose(&self) -> Self {
        Self::from_fn(self.cols, self.rows, |i, j| self[(j, i)])
    }
    fn swap_columns(&mut self, j: usize, k: usize) {
        for i in 0..self.rows {
            self.data.swap(i * self.cols + j, i * self.cols + k);
        }
    }
    fn check(&self) -> Result<(), MathError> {
        finite(&self.data)
    }
}

impl Index<(usize, usize)> for Matrix {
    type Output = f64;
    fn index(&self, (i, j): (usize, usize)) -> &f64 {
        &self.row(i)[j]
    }
}
impl IndexMut<(usize, usize)> for Matrix {
    fn index_mut(&mut self, (i, j): (usize, usize)) -> &mut f64 {
        &mut self.data[i * self.cols..(i + 1) * self.cols][j]
    }
}

fn finite(x: &[f64]) -> Result<(), MathError> {
    if x.iter().all(|v| v.is_finite()) {
        Ok(())
    } else {
        Err(MathError::NonFinite)
    }
}

// Accumulate both product and addition roundoff for original-row checks.
fn defect(rhs: f64, products: impl Iterator<Item = (f64, f64)>) -> f64 {
    let mut sum = rhs;
    let mut error = 0.0;
    for (a, x) in products {
        // Structural zeros contribute no roundoff. A nonfinite operand
        // must still propagate through the original-row check.
        if a == 0. && x.is_finite() {
            continue;
        }
        let p = -a * x;
        let next = sum + p;
        let delta = next - sum;
        error += (sum - (next - delta)) + (p - delta) + (-a).mul_add(x, -p);
        sum = next;
    }
    sum + error
}

fn residual(rhs: f64, row: &[f64], x: &[f64]) -> f64 {
    defect(rhs, row.iter().copied().zip(x.iter().copied()))
}

fn max_abs(x: &[f64]) -> f64 {
    x.iter().map(|v| v.abs()).fold(0.0, f64::max)
}
