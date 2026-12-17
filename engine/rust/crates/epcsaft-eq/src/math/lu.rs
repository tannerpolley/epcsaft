use super::{MathError, Matrix, defect, finite};

#[derive(Clone, Copy, Debug)]
pub struct LuControls {
    /// Relative to the largest pivot.
    pub pivot_tolerance: f64,
    /// Per equation, relative to max(1, |rhs|, sum |a_j x_j|).
    pub residual_tolerance: f64,
}

impl LuControls {
    pub(super) fn validate(self) -> Result<(), MathError> {
        if (0.0..1.0).contains(&self.pivot_tolerance)
            && self.residual_tolerance.is_finite()
            && self.residual_tolerance >= 0.0
        {
            Ok(())
        } else {
            Err(MathError::InvalidInput)
        }
    }
}

/// Complete pivoting with P A Q = L U. Permutations map factor indices
/// to original indices. Ties follow column-major traversal.
#[derive(Debug)]
pub struct FullPivLU {
    original: Matrix,
    lu: Matrix,
    rows: Vec<usize>,
    cols: Vec<usize>,
    pivots: Vec<usize>,
    controls: LuControls,
}

impl FullPivLU {
    pub fn factor(a: &Matrix, controls: LuControls) -> Result<Self, MathError> {
        controls.validate()?;
        a.check()?;
        let mut lu = a.clone();
        let mut rows: Vec<_> = (0..a.rows).collect();
        let mut cols: Vec<_> = (0..a.cols).collect();
        let n = a.rows.min(a.cols);
        let mut largest = 0.0_f64;
        for k in 0..n {
            let (mut r, mut c) = (k, k);
            for j in k..a.cols {
                for i in k..a.rows {
                    if lu[(i, j)].abs() > lu[(r, c)].abs() {
                        (r, c) = (i, j);
                    }
                }
            }
            let pivot = lu[(r, c)];
            if pivot == 0.0 {
                break;
            }
            largest = largest.max(pivot.abs());
            rows.swap(k, r);
            cols.swap(k, c);
            for j in 0..a.cols {
                lu.data.swap(k * a.cols + j, r * a.cols + j);
            }
            lu.swap_columns(k, c);
            for i in k + 1..a.rows {
                lu[(i, k)] /= pivot;
                for j in k + 1..a.cols {
                    lu[(i, j)] -= lu[(i, k)] * lu[(k, j)];
                }
            }
        }
        lu.check()?;
        let cutoff = largest * controls.pivot_tolerance;
        // Growth in a trailing block can lift a later pivot above the
        // cutoff even when the preceding pivot falls below it.
        let pivots = (0..n).filter(|&k| lu[(k, k)].abs() > cutoff).collect();
        Ok(Self {
            original: a.clone(),
            lu,
            rows,
            cols,
            pivots,
            controls,
        })
    }

    pub fn rank(&self) -> usize {
        self.pivots.len()
    }
    pub fn row_permutation(&self) -> &[usize] {
        &self.rows
    }
    pub fn column_permutation(&self) -> &[usize] {
        &self.cols
    }

    /// Strict lower triangle stores L (implicit unit diagonal), upper stores U.
    pub fn packed(&self) -> &Matrix {
        &self.lu
    }

    pub fn image(&self) -> Matrix {
        Matrix::from_fn(self.rows.len(), self.rank(), |i, j| {
            self.original[(i, self.cols[self.pivots[j]])]
        })
    }

    pub fn kernel(&self) -> Result<Matrix, MathError> {
        let n = self.cols.len();
        let mut basis = Matrix::from_fn(n, n - self.rank(), |_, _| 0.0);
        for (col, j) in (0..n)
            .filter(|j| self.pivots.binary_search(j).is_err())
            .enumerate()
        {
            let mut x = vec![0.0; n];
            x[j] = 1.0;
            self.back_substitute(&mut x);
            finite(&x)?;
            for (i, &index) in self.cols.iter().enumerate() {
                basis[(index, col)] = x[i];
            }
        }
        Ok(basis)
    }

    fn back_substitute(&self, x: &mut [f64]) {
        for &i in self.pivots.iter().rev() {
            x[i] =
                defect(x[i], (i + 1..x.len()).map(|j| (self.lu[(i, j)], x[j]))) / self.lu[(i, i)];
        }
    }

    /// Solve a consistent rectangular system with nonpivot variables set to zero.
    pub fn solve(&self, b: &[f64]) -> Result<Vec<f64>, MathError> {
        self.solve_system(b, false)
    }

    /// Reuse the same pivots for the adjoint system.
    pub fn solve_transpose(&self, b: &[f64]) -> Result<Vec<f64>, MathError> {
        self.solve_system(b, true)
    }

    fn solve_system(&self, b: &[f64], transpose: bool) -> Result<Vec<f64>, MathError> {
        let (input, output) = if transpose {
            (&self.cols, &self.rows)
        } else {
            (&self.rows, &self.cols)
        };
        if b.len() != input.len() {
            return Err(MathError::Dimension);
        }
        finite(b)?;
        let mut x = self.substitute(b, transpose, input, output)?;
        if self.residual_ok(b, &x, transpose)? {
            return Ok(x);
        }
        if self.rank() != input.len() || input.len() != output.len() {
            return Err(MathError::Residual);
        }
        // A large inverse column can contaminate a small equation in both
        // the initial substitution and its correction. Recompute the defect
        // against the original rows before each correction with the same LU.
        for _ in 0..2 {
            let r: Vec<_> = b
                .iter()
                .enumerate()
                .map(|(i, &rhs)| defect(rhs, self.products(i, &x, transpose)))
                .collect();
            let delta = self.substitute(&r, transpose, input, output)?;
            for (v, d) in x.iter_mut().zip(delta) {
                *v += d;
            }
            finite(&x)?;
            if self.residual_ok(b, &x, transpose)? {
                return Ok(x);
            }
        }
        Err(MathError::Residual)
    }

    fn substitute(
        &self,
        b: &[f64],
        transpose: bool,
        input: &[usize],
        output: &[usize],
    ) -> Result<Vec<f64>, MathError> {
        let mut z = vec![0.0; output.len()];
        let extent = self.pivots.last().map_or(0, |i| i + 1);
        if transpose {
            for &i in &self.pivots {
                z[i] =
                    defect(b[input[i]], (0..i).map(|j| (self.lu[(j, i)], z[j]))) / self.lu[(i, i)];
            }
            for i in (0..extent).rev() {
                z[i] = defect(z[i], (i + 1..extent).map(|j| (self.lu[(j, i)], z[j])));
            }
        } else {
            for i in 0..extent {
                z[i] = defect(b[input[i]], (0..i).map(|j| (self.lu[(i, j)], z[j])));
            }
            if extent != self.rank() {
                for (i, v) in z[..extent].iter_mut().enumerate() {
                    if self.pivots.binary_search(&i).is_err() {
                        *v = 0.0;
                    }
                }
            }
            self.back_substitute(&mut z);
        }
        finite(&z)?;
        let mut x = vec![0.0; z.len()];
        for (&index, value) in output.iter().zip(z) {
            x[index] = value;
        }
        Ok(x)
    }

    fn products<'a>(
        &'a self,
        i: usize,
        x: &'a [f64],
        transpose: bool,
    ) -> impl Iterator<Item = (f64, f64)> + Clone + 'a {
        x.iter()
            .enumerate()
            .map(move |(j, &v)| (self.original[if transpose { (j, i) } else { (i, j) }], v))
    }

    fn residual_ok(&self, b: &[f64], x: &[f64], transpose: bool) -> Result<bool, MathError> {
        for (i, &rhs) in b.iter().enumerate() {
            let terms = self.products(i, x, transpose);
            let scale = terms
                .clone()
                .map(|(a, v)| (a * v).abs())
                .sum::<f64>()
                .max(rhs.abs())
                .max(1.0);
            let r = defect(rhs, terms);
            if !r.is_finite() || !scale.is_finite() {
                return Err(MathError::Residual);
            }
            if r.abs() > self.controls.residual_tolerance * scale {
                return Ok(false);
            }
        }
        Ok(true)
    }
}
