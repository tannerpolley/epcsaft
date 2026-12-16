//! Cyclic Jacobi decompositions. Columns are sorted by descending value,
//! with the largest-magnitude entry of each right vector made positive.
use crate::{
    Error, Result, finite,
    linear::{Matrix, check_cutoff},
};

#[derive(Debug, Clone, Copy)]
pub struct SpectralControls {
    /// Relative column correlation (SVD) or relative off-diagonal tolerance.
    pub tolerance: f64,
    pub max_sweeps: usize,
    pub relative_cutoff: f64,
}
impl SpectralControls {
    fn validate(self) -> Result<()> {
        check_cutoff(self.relative_cutoff)?;
        check_cutoff(self.tolerance)?;
        if self.tolerance == 0.0 || self.max_sweeps == 0 {
            return Err(Error::InvalidInput);
        }
        Ok(())
    }
}

#[derive(Debug, Clone)]
pub struct Svd {
    pub u: Matrix,
    pub singular_values: Vec<f64>,
    /// Full orthonormal right basis, including null directions.
    pub v: Matrix,
    pub rank: usize,
}
impl Svd {
    pub fn norm(&self) -> f64 {
        self.singular_values.first().copied().unwrap_or_default()
    }
    pub fn pseudoinverse(&self) -> Result<Matrix> {
        self.scaled_right()
            .product(&Matrix::from_fn(self.rank, self.u.rows(), |i, j| {
                self.u[(j, i)]
            }))
    }
    pub(crate) fn scaled_right(&self) -> Matrix {
        Matrix::from_fn(self.v.rows(), self.rank, |i, j| {
            self.v[(i, j)] / self.singular_values[j]
        })
    }
}

fn rotation(diff: f64, off: f64) -> (f64, f64) {
    // Solve off*t² + diff*t - off = 0 for the root of smaller magnitude.
    let twice = 2.0 * off;
    let t = twice / (diff + diff.hypot(twice).copysign(diff));
    let c = 1.0 / t.hypot(1.0);
    (c, c * t)
}

fn rotate(a: &mut Matrix, p: usize, q: usize, c: f64, s: f64) {
    for i in 0..a.rows() {
        let (x, y) = (a[(i, p)], a[(i, q)]);
        a[(i, p)] = c * x - s * y;
        a[(i, q)] = s * x + c * y;
    }
}

fn order(values: &[f64]) -> Vec<usize> {
    let mut ids: Vec<_> = (0..values.len()).collect();
    ids.sort_by(|&i, &j| values[j].total_cmp(&values[i]));
    ids
}

fn orient(v: &mut Matrix, mut u: Option<&mut Matrix>) {
    for j in 0..v.cols() {
        let mut pivot = 0;
        for i in 1..v.rows() {
            if v[(i, j)].abs() > v[(pivot, j)].abs() {
                pivot = i
            }
        }
        if v[(pivot, j)] < 0.0 {
            for i in 0..v.rows() {
                v[(i, j)] = -v[(i, j)]
            }
            if let Some(left) = u.as_deref_mut().filter(|left| j < left.cols()) {
                for i in 0..left.rows() {
                    left[(i, j)] = -left[(i, j)]
                }
            }
        }
    }
}

/// Complete a basis for zero columns and the additional right null space
/// of wide inputs. Choose the coordinate with greatest remaining projection.
fn complete(q: &mut Matrix, start: usize) {
    for j in start..q.cols() {
        let leverage = |i: usize| (0..j).map(|k| q[(i, k)].powi(2)).sum::<f64>();
        let i = (0..q.rows())
            .min_by(|&i, &k| leverage(i).total_cmp(&leverage(k)))
            .unwrap();
        q[(i, j)] = 1.0;
        for _ in 0..2 {
            for k in 0..j {
                let dot = (0..q.rows()).map(|i| q[(i, k)] * q[(i, j)]).sum::<f64>();
                for i in 0..q.rows() {
                    q[(i, j)] -= dot * q[(i, k)]
                }
            }
        }
        let length = q.column_norm(j, 0);
        for i in 0..q.rows() {
            q[(i, j)] /= length
        }
    }
}

pub fn svd(a: &Matrix, controls: SpectralControls) -> Result<Svd> {
    controls.validate()?;
    finite(a.values())?;
    let wide = a.rows() < a.cols();
    let mut b = if wide { a.transpose() } else { a.clone() };
    // Normalize tiny inputs before rotations so even a wholly subnormal
    // matrix is treated relative to its own scale.
    let largest = a.values().iter().map(|v| v.abs()).fold(0.0, f64::max);
    let rescale = if largest > 0.0 && !(largest * controls.tolerance).is_normal() {
        f64::MIN_POSITIVE
    } else {
        1.0
    };
    if rescale != 1.0 {
        for i in 0..b.rows() {
            for j in 0..b.cols() {
                b[(i, j)] /= rescale;
            }
        }
    }
    let n = b.cols();
    let mut right = Matrix::identity(n);
    let mut converged = false;
    for _ in 0..controls.max_sweeps {
        // Repeated rotations of exactly dependent columns can leave a
        // subnormal residue. Its norm no longer has enough relative digits
        // for a correlation test. Deflate only below the requested accuracy,
        // then complete the corresponding orthogonal basis at the end.
        for j in 0..n {
            let length = b.column_norm(j, 0);
            if length.is_subnormal() && length <= controls.tolerance * (largest / rescale) {
                for i in 0..b.rows() {
                    b[(i, j)] = 0.0;
                }
            }
        }
        let mut changed = false;
        for p in 0..n {
            for q in p + 1..n {
                let x = b.column_norm(p, 0);
                let y = b.column_norm(q, 0);
                if x == 0.0 || y == 0.0 {
                    continue;
                }
                let correlation = (0..b.rows())
                    .map(|i| (b[(i, p)] / x) * (b[(i, q)] / y))
                    .sum::<f64>();
                if correlation.abs() <= controls.tolerance {
                    continue;
                }
                // Scale the 2x2 Gram block before squaring to protect extreme units.
                let scale = x.max(y);
                let (x, y) = (x / scale, y / scale);
                let off = x * y * correlation;
                if off == 0.0 {
                    continue;
                }
                let (c, s) = rotation((y - x) * (y + x), off);
                rotate(&mut b, p, q, c, s);
                rotate(&mut right, p, q, c, s);
                changed = true;
            }
        }
        if !changed {
            converged = true;
            break;
        }
    }
    if !converged {
        return Err(Error::SweepLimit);
    }
    let norms: Vec<_> = (0..n).map(|j| b.column_norm(j, 0)).collect();
    finite(&norms)?;
    let ids = order(&norms);
    let mut singular_values: Vec<_> = ids.iter().map(|&j| norms[j]).collect();
    let floor = controls.relative_cutoff * singular_values.first().copied().unwrap_or_default();
    let rank = singular_values.iter().take_while(|&&s| s > floor).count();
    let nonzero = singular_values.iter().take_while(|&&s| s > 0.0).count();
    let mut left = Matrix::from_fn(b.rows(), if wide { b.rows() } else { n }, |i, j| {
        if j < nonzero {
            b[(i, ids[j])] / singular_values[j]
        } else {
            0.0
        }
    });
    complete(&mut left, nonzero);
    let right = Matrix::from_fn(n, n, |i, j| right[(i, ids[j])]);
    let (mut u, mut v) = if wide { (right, left) } else { (left, right) };
    finite(u.values())?;
    finite(v.values())?;
    orient(&mut v, Some(&mut u));
    for s in &mut singular_values {
        *s *= rescale;
    }
    Ok(Svd {
        u,
        singular_values,
        v,
        rank,
    })
}

#[derive(Debug)]
pub struct Eigen {
    pub values: Vec<f64>,
    pub vectors: Matrix,
}

pub fn symmetric_eigen(a: &Matrix, controls: SpectralControls) -> Result<Eigen> {
    controls.validate()?;
    a.symmetric()?;
    let n = a.rows();
    let mut b = a.clone();
    let mut v = Matrix::identity(n);
    let scale = a.values().iter().map(|x| x.abs()).fold(0.0, f64::max);
    let threshold = controls.tolerance * scale;
    for _ in 0..controls.max_sweeps {
        let mut changed = false;
        for p in 0..n {
            for q in p + 1..n {
                let off = b[(p, q)];
                if off.abs() <= threshold {
                    continue;
                }
                let (x, y) = (b[(p, p)], b[(q, q)]);
                let block = x.abs().max(y.abs()).max(off.abs());
                let (c, s) = rotation(y / block - x / block, off / block);
                rotate(&mut v, p, q, c, s);
                rotate(&mut b, p, q, c, s);
                for k in 0..n {
                    b[(p, k)] = b[(k, p)];
                    b[(q, k)] = b[(k, q)];
                }
                b[(p, p)] = x - (s / c) * off;
                b[(q, q)] = y + (s / c) * off;
                b[(p, q)] = 0.0;
                b[(q, p)] = 0.0;
                changed = true;
            }
        }
        finite(b.values())?;
        if !changed {
            let diagonal: Vec<_> = (0..n).map(|i| b[(i, i)]).collect();
            let ids = order(&diagonal);
            let mut vectors = Matrix::from_fn(n, n, |i, j| v[(i, ids[j])]);
            orient(&mut vectors, None);
            return Ok(Eigen {
                values: ids.iter().map(|&i| diagonal[i]).collect(),
                vectors,
            });
        }
    }
    Err(Error::SweepLimit)
}
