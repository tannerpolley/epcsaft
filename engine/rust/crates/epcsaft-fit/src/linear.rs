//! Row-major dense kernels. Empty matrices retain both dimensions.
use crate::{Error, Result, finite};
use std::ops::{Index, IndexMut};

#[derive(Clone, Debug, PartialEq)]
pub struct Matrix {
    rows: usize,
    cols: usize,
    data: Vec<f64>,
}

impl Matrix {
    pub fn new(rows: usize, cols: usize, data: Vec<f64>) -> Result<Self> {
        if rows.checked_mul(cols) != Some(data.len()) {
            return Err(Error::Shape);
        }
        Ok(Self { rows, cols, data })
    }
    pub fn zeros(rows: usize, cols: usize) -> Self {
        Self {
            rows,
            cols,
            data: vec![0.0; rows * cols],
        }
    }
    pub fn from_fn(rows: usize, cols: usize, mut f: impl FnMut(usize, usize) -> f64) -> Self {
        let mut a = Self::zeros(rows, cols);
        for i in 0..rows {
            for j in 0..cols {
                a[(i, j)] = f(i, j)
            }
        }
        a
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
    pub fn values(&self) -> &[f64] {
        &self.data
    }
    pub fn transpose(&self) -> Self {
        Self::from_fn(self.cols, self.rows, |i, j| self[(j, i)])
    }
    pub fn product(&self, b: &Self) -> Result<Self> {
        if self.cols != b.rows {
            return Err(Error::Shape);
        }
        let out = Self::from_fn(self.rows, b.cols, |i, j| {
            (0..self.cols).map(|k| self[(i, k)] * b[(k, j)]).sum()
        });
        finite(&out.data)?;
        Ok(out)
    }
    pub fn apply(&self, x: &[f64]) -> Result<Vec<f64>> {
        if self.cols != x.len() {
            return Err(Error::Shape);
        }
        let y: Vec<_> = (0..self.rows)
            .map(|i| (0..self.cols).map(|j| self[(i, j)] * x[j]).sum())
            .collect();
        finite(&y)?;
        Ok(y)
    }
    pub(crate) fn symmetric(&self) -> Result<()> {
        if self.rows != self.cols {
            return Err(Error::Shape);
        }
        finite(&self.data)?;
        if (0..self.rows).any(|i| (0..i).any(|j| self[(i, j)] != self[(j, i)])) {
            return Err(Error::NotSymmetric);
        }
        Ok(())
    }
    pub(crate) fn column_norm(&self, j: usize, start: usize) -> f64 {
        norm((start..self.rows).map(|i| self[(i, j)]))
    }
    fn swap_cols(&mut self, p: usize, q: usize) {
        for i in 0..self.rows {
            self.data.swap(i * self.cols + p, i * self.cols + q)
        }
    }
}

impl Index<(usize, usize)> for Matrix {
    type Output = f64;
    fn index(&self, (i, j): (usize, usize)) -> &f64 {
        assert!(j < self.cols);
        &self.data[i * self.cols + j]
    }
}
impl IndexMut<(usize, usize)> for Matrix {
    fn index_mut(&mut self, (i, j): (usize, usize)) -> &mut f64 {
        assert!(j < self.cols);
        &mut self.data[i * self.cols + j]
    }
}
pub(crate) fn norm(values: impl Iterator<Item = f64>) -> f64 {
    values.fold(0.0, f64::hypot)
}

pub fn cholesky(a: &Matrix) -> Result<Matrix> {
    a.symmetric()?;
    let mut l = Matrix::zeros(a.rows, a.rows);
    for i in 0..a.rows {
        for j in 0..=i {
            let x = a[(i, j)] - (0..j).map(|k| l[(i, k)] * l[(j, k)]).sum::<f64>();
            l[(i, j)] = if i == j {
                if x <= 0.0 {
                    return Err(Error::NotPositiveDefinite);
                }
                x.sqrt()
            } else {
                x / l[(j, j)]
            };
        }
    }
    finite(&l.data)?;
    Ok(l)
}

/// Solve L x = b or Lᵀ x = b using the lower triangle only.
pub fn triangular_solve(l: &Matrix, b: &[f64], transpose: bool) -> Result<Vec<f64>> {
    let n = b.len();
    if l.rows != n || l.cols != n {
        return Err(Error::Shape);
    }
    let mut x = b.to_vec();
    for k in 0..n {
        let i = if transpose { n - 1 - k } else { k };
        if l[(i, i)] == 0.0 {
            return Err(Error::Singular);
        }
        let dot: f64 = if transpose {
            (i + 1..n).map(|j| l[(j, i)] * x[j]).sum()
        } else {
            (0..i).map(|j| l[(i, j)] * x[j]).sum()
        };
        x[i] = (x[i] - dot) / l[(i, i)];
    }
    finite(&x)?;
    Ok(x)
}

pub(crate) fn check_cutoff(cutoff: f64) -> Result<()> {
    if !(0.0..1.0).contains(&cutoff) {
        Err(Error::InvalidInput)
    } else {
        Ok(())
    }
}

#[derive(Debug)]
pub struct FullPivotLu {
    factors: Matrix,
    rows: Vec<usize>,
    cols: Vec<usize>,
    pub rank: usize,
}
impl FullPivotLu {
    /// Rank cutoff relative to the largest original entry.
    pub fn factor(a: &Matrix, relative_cutoff: f64) -> Result<Self> {
        check_cutoff(relative_cutoff)?;
        finite(&a.data)?;
        let mut f = a.clone();
        let mut rows: Vec<_> = (0..a.rows).collect();
        let mut cols: Vec<_> = (0..a.cols).collect();
        let mut rank = 0;
        let mut floor = 0.0;
        for k in 0..a.rows.min(a.cols) {
            let (mut p, mut q) = (k, k);
            for i in k..a.rows {
                for j in k..a.cols {
                    if f[(i, j)].abs() > f[(p, q)].abs() {
                        (p, q) = (i, j)
                    }
                }
            }
            if k == 0 {
                floor = relative_cutoff * f[(p, q)].abs()
            }
            if f[(p, q)].abs() <= floor {
                break;
            }
            rows.swap(k, p);
            cols.swap(k, q);
            for j in 0..a.cols {
                f.data.swap(k * a.cols + j, p * a.cols + j)
            }
            f.swap_cols(k, q);
            for i in k + 1..a.rows {
                f[(i, k)] /= f[(k, k)];
                for j in k + 1..a.cols {
                    f[(i, j)] -= f[(i, k)] * f[(k, j)]
                }
            }
            rank += 1;
        }
        finite(&f.data)?;
        Ok(Self {
            factors: f,
            rows,
            cols,
            rank,
        })
    }
    pub fn solve(&self, b: &[f64]) -> Result<Vec<f64>> {
        let n = b.len();
        if self.rows.len() != n || self.cols.len() != n {
            return Err(Error::Shape);
        }
        if self.rank < n {
            return Err(Error::Singular);
        }
        let mut y: Vec<_> = self.rows.iter().map(|&i| b[i]).collect();
        for i in 0..n {
            y[i] -= (0..i).map(|j| self.factors[(i, j)] * y[j]).sum::<f64>()
        }
        back_substitute(&self.factors, &y, n, &self.cols)
    }
}

fn back_substitute(r: &Matrix, y: &[f64], rank: usize, perm: &[usize]) -> Result<Vec<f64>> {
    let mut x = vec![0.0; r.cols];
    for i in (0..rank).rev() {
        x[perm[i]] =
            (y[i] - (i + 1..rank).map(|j| r[(i, j)] * x[perm[j]]).sum::<f64>()) / r[(i, i)];
    }
    finite(&x)?;
    Ok(x)
}

#[derive(Debug)]
pub struct LeastSquares {
    pub solution: Vec<f64>,
    pub rank: usize,
}

/// Householder QR with column pivoting. Returns a basic solution on rank loss.
/// Recompute trailing norms to avoid subtractive downdates near dependence.
pub fn least_squares(a: &Matrix, b: &[f64], relative_cutoff: f64) -> Result<LeastSquares> {
    check_cutoff(relative_cutoff)?;
    if b.len() != a.rows {
        return Err(Error::Shape);
    }
    finite(&a.data)?;
    finite(b)?;
    let mut r = a.clone();
    let mut y = b.to_vec();
    let mut perm: Vec<_> = (0..a.cols).collect();
    let mut rank = 0;
    let mut floor = 0.0;
    for k in 0..a.cols.min(a.rows) {
        let (mut p, mut length) = (k, 0.0);
        for j in k..a.cols {
            let d = r.column_norm(j, k);
            if d > length {
                p = j;
                length = d
            }
        }
        if !length.is_finite() {
            return Err(Error::NonFinite);
        }
        if k == 0 {
            floor = relative_cutoff * length
        }
        if length <= floor {
            break;
        }
        r.swap_cols(k, p);
        perm.swap(k, p);
        // Store the Householder vector with an implicit leading one, as
        // in the reference dense QR. Keep the scaled norm for extreme inputs.
        let head = r[(k, k)];
        let tail2 = (k + 1..a.rows).map(|i| r[(i, k)].powi(2)).sum::<f64>();
        let squared = head * head + tail2;
        if squared.is_normal() {
            length = squared.sqrt();
        }
        let beta = -length.copysign(head);
        let diff = head - beta;
        let tau = if diff.is_finite() {
            -diff / beta
        } else {
            1. - head / beta
        };
        let v: Vec<_> = (k + 1..a.rows)
            .map(|i| {
                if diff.is_finite() {
                    r[(i, k)] / diff
                } else {
                    -(r[(i, k)] / beta) / tau
                }
            })
            .collect();
        for j in k + 1..a.cols {
            let dot = r[(k, j)]
                + (k + 1..a.rows)
                    .map(|i| v[i - k - 1] * r[(i, j)])
                    .sum::<f64>();
            r[(k, j)] -= tau * dot;
            for i in k + 1..a.rows {
                r[(i, j)] -= tau * v[i - k - 1] * dot;
            }
        }
        let dot = y[k] + (k + 1..a.rows).map(|i| v[i - k - 1] * y[i]).sum::<f64>();
        y[k] -= tau * dot;
        for i in k + 1..a.rows {
            y[i] -= tau * v[i - k - 1] * dot;
        }
        r[(k, k)] = beta;
        rank += 1;
    }
    finite(&r.data)?;
    finite(&y)?;
    Ok(LeastSquares {
        solution: back_substitute(&r, &y, rank, &perm)?,
        rank,
    })
}

/// Minimize ||J d + e||² + μ ||diag(diagonal) d||².
pub fn augmented_qr(
    j: &Matrix,
    e: &[f64],
    diagonal: &[f64],
    mu: f64,
    relative_cutoff: f64,
) -> Result<LeastSquares> {
    if e.len() != j.rows || diagonal.len() != j.cols {
        return Err(Error::Shape);
    }
    if mu < 0.0 || !mu.is_finite() {
        return Err(Error::InvalidInput);
    }
    let a = Matrix::from_fn(j.rows + j.cols, j.cols, |i, k| {
        if i < j.rows {
            j[(i, k)]
        } else if i - j.rows == k {
            mu.sqrt() * diagonal[k]
        } else {
            0.0
        }
    });
    let mut b: Vec<_> = e.iter().map(|x| -x).collect();
    b.resize(a.rows, 0.0);
    least_squares(&a, &b, relative_cutoff)
}
