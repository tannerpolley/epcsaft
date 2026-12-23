//! Small dense systems and bordered chains. Matrices are row major.
mod block;
pub use block::*;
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
fn max_abs(x: &[f64]) -> f64 {
    x.iter().map(|v| v.abs()).fold(0.0, f64::max)
}
fn symmetric(a: &Matrix) -> Result<(), MathError> {
    a.check()?;
    if a.rows != a.cols {
        return Err(MathError::Dimension);
    }
    if (0..a.rows).any(|i| (0..i).any(|j| a[(i, j)] != a[(j, i)])) {
        return Err(MathError::InvalidInput);
    }
    Ok(())
}
#[derive(Clone, Copy, Debug)]
pub struct RotationControls {
    pub tolerance: f64,
    pub max_sweeps: usize,
}

impl RotationControls {
    fn validate(self) -> Result<(), MathError> {
        if (0.0..1.0).contains(&self.tolerance) {
            Ok(())
        } else {
            Err(MathError::InvalidInput)
        }
    }
}

// QR columns and scaled Jacobi blocks normally allow both squares to be formed directly.
// Keep hypot's range protection for very small or large operands.
fn pair_norm(a: f64, b: f64) -> f64 {
    let safe = |x: f64| x == 0. || (1e-150..=1e150).contains(&x.abs());
    if safe(a) && safe(b) {
        (a * a + b * b).sqrt()
    } else {
        a.hypot(b)
    }
}

// Orthogonal rotation diagonalizing the local symmetric two-column block.
fn rotation(delta: f64, off: f64) -> (f64, f64) {
    let twice = off + off;
    let t = twice / (delta + pair_norm(delta, twice).copysign(delta));
    let c = 1.0 / pair_norm(t, 1.0);
    (c, c * t)
}

fn rotate(a: &mut Matrix, p: usize, q: usize, (c, s): (f64, f64)) {
    for i in 0..a.rows {
        let (x, y) = (a[(i, p)], a[(i, q)]);
        a[(i, p)] = c * x - s * y;
        a[(i, q)] = s * x + c * y;
    }
}

/// Ascending eigenvalues and corresponding orthonormal columns.
pub fn symmetric_eigen(
    a: &Matrix,
    controls: RotationControls,
) -> Result<(Vec<f64>, Matrix), MathError> {
    symmetric(a)?;
    controls.validate()?;
    let mut d = a.clone();
    let mut vectors = Matrix::identity(a.rows);
    let scale = max_abs(&a.data);
    if scale > 0.0 {
        for x in &mut d.data {
            *x /= scale;
        }
    }
    for _ in 0..controls.max_sweeps {
        let mut changed = false;
        for p in 0..a.rows {
            for q in p + 1..a.rows {
                if d[(p, q)].abs() <= controls.tolerance {
                    continue;
                }
                changed = true;
                let rot = rotation(d[(q, q)] - d[(p, p)], d[(p, q)]);
                rotate(&mut vectors, p, q, rot);
                rotate(&mut d, p, q, rot);
                let (c, s) = rot;
                for j in 0..a.rows {
                    let (x, y) = (d[(p, j)], d[(q, j)]);
                    d[(p, j)] = c * x - s * y;
                    d[(q, j)] = s * x + c * y;
                }
                d[(p, q)] = 0.0;
                d[(q, p)] = 0.0;
            }
        }
        if !changed {
            let mut order: Vec<_> = (0..a.rows).collect();
            order.sort_by(|&i, &j| d[(i, i)].total_cmp(&d[(j, j)]));
            let values: Vec<_> = order.iter().map(|&k| d[(k, k)] * scale).collect();
            finite(&values)?;
            vectors.check()?;
            return Ok((
                values,
                Matrix::from_fn(a.rows, a.rows, |i, j| vectors[(i, order[j])]),
            ));
        }
    }
    Err(MathError::IterationLimit)
}

pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
impl Matrix {
    pub fn apply(&self, x: &[f64]) -> Vec<f64> {
        (0..self.rows).map(|i| dot(self.row(i), x)).collect()
    }
    pub fn symmetric_part(&self) -> Self {
        Self::from_fn(self.rows, self.rows, |i, j| {
            0.5 * (self[(i, j)] + self[(j, i)])
        })
    }
}
/// Complete pivoting, P A Q = L U. The permutations map back to physical rows and columns.
pub struct Factor {
    original: Matrix,
    lu: Matrix,
    rows: Vec<usize>,
    cols: Vec<usize>,
    pub rank: usize,
    pub pivot_ratio: f64,
}
impl Factor {
    pub fn new(a: &Matrix, relative_cutoff: f64) -> Result<Self, MathError> {
        a.check()?;
        let n = a.rows;
        if a.cols != n || n == 0 || !(0.0..1.0).contains(&relative_cutoff) {
            return Err(MathError::InvalidInput);
        }
        let mut lu = a.clone();
        let mut rows: Vec<_> = (0..n).collect();
        let mut cols = rows.clone();
        let mut rank = 0;
        let mut smallest = f64::INFINITY;
        let mut largest = 0_f64;
        for k in 0..n {
            let (mut r, mut c) = (k, k);
            for i in k..n {
                for j in k..n {
                    if lu[(i, j)].abs() > lu[(r, c)].abs() {
                        (r, c) = (i, j)
                    }
                }
            }
            let pivot = lu[(r, c)];
            largest = largest.max(pivot.abs());
            if pivot.abs() <= relative_cutoff * largest {
                break;
            }
            smallest = smallest.min(pivot.abs());
            rows.swap(r, k);
            cols.swap(c, k);
            for j in 0..n {
                lu.data.swap(r * n + j, k * n + j)
            }
            lu.swap_columns(c, k);
            for i in k + 1..n {
                lu[(i, k)] /= pivot;
                for j in k + 1..n {
                    lu[(i, j)] -= lu[(i, k)] * lu[(k, j)];
                }
            }
            rank += 1;
        }
        lu.check()?;
        Ok(Self {
            original: a.clone(),
            lu,
            rows,
            cols,
            rank,
            pivot_ratio: if rank == n { smallest / largest } else { 0. },
        })
    }
    pub fn solve(&self, b: &[f64]) -> Result<(Vec<f64>, f64), MathError> {
        let n = self.rows.len();
        if self.rank != n {
            return Err(MathError::Singular);
        }
        if b.len() != n {
            return Err(MathError::Dimension);
        }
        finite(b)?;
        let mut z = vec![0.; n];
        for i in 0..n {
            z[i] = defect(b[self.rows[i]], (0..i).map(|j| (self.lu[(i, j)], z[j])));
        }
        let mut x = vec![0.; n];
        for i in (0..n).rev() {
            z[i] = defect(z[i], (i + 1..n).map(|j| (self.lu[(i, j)], z[j]))) / self.lu[(i, i)];
            x[self.cols[i]] = z[i];
        }
        finite(&x)?;
        let mut residual = vec![0.; n];
        crate::linear_error::compensated_defect(&self.original.data, &x, b, &mut residual)
            .map_err(|_| MathError::NonFinite)?;
        let norm = (0..n)
            .map(|i| self.original.row(i).iter().map(|v| v.abs()).sum())
            .fold(0., f64::max);
        let error =
            crate::linear_error::backward_error(max_abs(&residual), norm, max_abs(&x), max_abs(b));
        Ok((x, error))
    }
}
