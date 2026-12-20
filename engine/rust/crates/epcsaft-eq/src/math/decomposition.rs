use super::{FullPivLU, LuControls, MathError, Matrix, defect, finite, max_abs, residual};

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

/// Lower triangular factor for positive-definite curvature tests.
pub fn cholesky(a: &Matrix, controls: LuControls) -> Result<Matrix, MathError> {
    symmetric(a)?;
    controls.validate()?;
    let mut l = Matrix::identity(a.rows);
    let cutoff = controls.pivot_tolerance * max_abs(&a.data);
    for i in 0..a.rows {
        for j in 0..=i {
            let d = defect(a[(i, j)], (0..j).map(|k| (l[(i, k)], l[(j, k)])));
            l[(i, j)] = if i == j {
                if d <= cutoff {
                    return Err(MathError::NotPositiveDefinite);
                }
                d.sqrt()
            } else {
                d / l[(j, j)]
            };
        }
    }
    l.check()?;
    Ok(l)
}

/// Indefinite KKT blocks may have zero diagonal pivots.
pub fn solve_symmetric(a: &Matrix, b: &[f64], controls: LuControls) -> Result<Vec<f64>, MathError> {
    symmetric(a)?;
    let lu = FullPivLU::factor(a, controls)?;
    if lu.rank() != a.rows {
        return Err(MathError::Singular);
    }
    lu.solve(b)
}

/// A[:, permutation] = Q R, with full orthogonal Q for tangent bases.
#[derive(Debug)]
pub struct PivotedQr {
    pub q: Matrix,
    pub r: Matrix,
    pub permutation: Vec<usize>,
    pub rank: usize,
}

fn norm(x: impl Iterator<Item = f64>) -> f64 {
    x.fold(0.0, f64::hypot)
}

impl PivotedQr {
    pub fn factor(a: &Matrix, controls: LuControls) -> Result<Self, MathError> {
        controls.validate()?;
        let mut qr = Self::householder(a)?;
        if qr.rank > 0 {
            let cutoff = controls.pivot_tolerance * qr.r[(0, 0)].abs();
            qr.rank = (0..qr.rank)
                .take_while(|&k| qr.r[(k, k)].abs() > cutoff)
                .count();
        }
        Ok(qr)
    }

    // Preserve every nonzero diagonal for orthogonal completion. Only
    // the initial rank-revealing factorization applies a numerical cutoff.
    fn householder(a: &Matrix) -> Result<Self, MathError> {
        a.check()?;
        let mut r = a.clone();
        let mut q = Matrix::identity(a.rows);
        let mut permutation: Vec<_> = (0..a.cols).collect();
        let mut rank = 0;
        for k in 0..a.rows.min(a.cols) {
            let mut p = k;
            let mut largest = 0.0;
            for j in k..a.cols {
                let length = norm((k..a.rows).map(|i| r[(i, j)]));
                if length > largest {
                    p = j;
                    largest = length;
                }
            }
            if largest == 0.0 {
                break;
            }
            if !largest.is_finite() {
                return Err(MathError::NonFinite);
            }
            r.swap_columns(k, p);
            permutation.swap(k, p);
            let alpha = -largest.copysign(r[(k, k)]);
            let mut v: Vec<_> = (k..a.rows).map(|i| r[(i, k)] / largest).collect();
            v[0] -= alpha / largest;
            let beta = 1.0 / v[0].abs();
            for j in k + 1..a.cols {
                let dot = beta * (k..a.rows).map(|i| v[i - k] * r[(i, j)]).sum::<f64>();
                for i in k..a.rows {
                    r[(i, j)] -= dot * v[i - k];
                }
            }
            for i in 0..a.rows {
                let dot = beta * (k..a.rows).map(|j| q[(i, j)] * v[j - k]).sum::<f64>();
                for j in k..a.rows {
                    q[(i, j)] -= dot * v[j - k];
                }
            }
            r[(k, k)] = alpha;
            for i in k + 1..a.rows {
                r[(i, k)] = 0.0;
            }
            rank += 1;
        }
        q.check()?;
        r.check()?;
        Ok(Self {
            q,
            r,
            permutation,
            rank,
        })
    }

    /// Complete orthogonal decomposition: QR of the retained R transpose
    /// gives the minimum-norm least-squares solution without normal equations.
    pub fn minimum_norm(&self, b: &[f64]) -> Result<Vec<f64>, MathError> {
        if b.len() != self.q.rows {
            return Err(MathError::Dimension);
        }
        finite(b)?;
        let rt = Matrix::from_fn(self.r.cols, self.rank, |i, j| self.r[(j, i)]);
        // Rank was fixed by the first factorization.
        let second = Self::householder(&rt)?;
        if second.rank != self.rank {
            return Err(MathError::Singular);
        }
        let mut z = vec![0.0; self.rank];
        for i in 0..self.rank {
            let rhs = -residual(0.0, &self.q.column(second.permutation[i]), b);
            z[i] = defect(rhs, (0..i).map(|j| (second.r[(j, i)], z[j]))) / second.r[(i, i)];
        }
        let mut x = vec![0.0; self.r.cols];
        for (i, &j) in self.permutation.iter().enumerate() {
            x[j] = -residual(0.0, &second.q.row(i)[..self.rank], &z);
        }
        finite(&x)?;
        Ok(x)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct JacobiControls {
    pub tolerance: f64,
    pub max_sweeps: usize,
}

impl JacobiControls {
    fn validate(self) -> Result<(), MathError> {
        if (0.0..1.0).contains(&self.tolerance) {
            Ok(())
        } else {
            Err(MathError::InvalidInput)
        }
    }
}

// Scaled Jacobi blocks normally allow both squares to be formed directly.
// Keep hypot's range protection for very small or large operands.
fn rotation_norm(a: f64, b: f64) -> f64 {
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
    let t = twice / (delta + rotation_norm(delta, twice).copysign(delta));
    let c = 1.0 / rotation_norm(t, 1.0);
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
    controls: JacobiControls,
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

/// Direct one-sided Jacobi SVD with full factors for both null spaces.
#[derive(Debug)]
pub struct Svd {
    pub u: Matrix,
    pub values: Vec<f64>,
    pub v: Matrix,
}

impl Svd {
    pub fn factor(a: &Matrix, controls: JacobiControls) -> Result<Self, MathError> {
        controls.validate()?;
        a.check()?;
        if a.rows < a.cols {
            let t = Self::factor(&a.transpose(), controls)?;
            return Ok(Self {
                u: t.v,
                values: t.values,
                v: t.u,
            });
        }
        let mut b = a.clone();
        let mut v = Matrix::identity(a.cols);
        for _ in 0..controls.max_sweeps {
            let mut changed = false;
            for p in 0..a.cols {
                for q in p + 1..a.cols {
                    let x = norm((0..a.rows).map(|i| b[(i, p)]));
                    let y = norm((0..a.rows).map(|i| b[(i, q)]));
                    if x == 0.0 || y == 0.0 {
                        continue;
                    }
                    let corr = (0..a.rows)
                        .map(|i| (b[(i, p)] / x) * (b[(i, q)] / y))
                        .sum::<f64>();
                    if corr.abs() <= controls.tolerance {
                        continue;
                    }
                    let (r, t) = (x / x.max(y), y / x.max(y));
                    let off = r * t * corr;
                    if off == 0.0 {
                        continue;
                    }
                    let rot = rotation((t - r) * (t + r), off);
                    rotate(&mut b, p, q, rot);
                    rotate(&mut v, p, q, rot);
                    changed = true;
                }
            }
            if !changed {
                // Orthogonal columns ordered by norm. Householder completion
                // also supplies the missing left vectors of a singular block.
                let qr = PivotedQr::householder(&b)?;
                let mut u = qr.q;
                let mut values = Vec::with_capacity(a.cols);
                for j in 0..a.cols {
                    let d = qr.r[(j, j)];
                    values.push(d.abs());
                    if d < 0.0 {
                        for i in 0..a.rows {
                            u[(i, j)] = -u[(i, j)];
                        }
                    }
                }
                v.check()?;
                return Ok(Self {
                    u,
                    values,
                    v: Matrix::from_fn(a.cols, a.cols, |i, j| v[(i, qr.permutation[j])]),
                });
            }
        }
        Err(MathError::IterationLimit)
    }
}

#[cfg(test)]
mod tests {
    use super::rotation;

    #[test]
    fn jacobi_rotation_survives_underflow_and_overflow_of_squares() {
        // delta:twice = 3:4 gives tan(theta) = 1/2 at every scale.
        for scale in [1e-200, 1., 1e200] {
            let (c, s) = rotation(3. * scale, 2. * scale);
            assert!((s / c - 0.5).abs() <= f64::EPSILON);
            assert!((c * c + s * s - 1.).abs() <= 2. * f64::EPSILON);
        }
    }
}
