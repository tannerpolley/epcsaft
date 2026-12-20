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

/// Substitution and iterative refinement storage for successive right hand sides.
#[derive(Default)]
pub(super) struct SolveScratch {
    pub(super) x: Vec<f64>,
    z: Vec<f64>,
    residual: Vec<f64>,
    delta: Vec<f64>,
}

impl FullPivLU {
    pub fn factor(a: &Matrix, controls: LuControls) -> Result<Self, MathError> {
        controls.validate()?;
        a.check()?;
        let mut result = Self::empty(controls);
        result.original = a.clone();
        result.factor_original()?;
        Ok(result)
    }

    pub(super) fn empty(controls: LuControls) -> Self {
        Self {
            original: Matrix::identity(0),
            lu: Matrix::identity(0),
            rows: vec![],
            cols: vec![],
            pivots: vec![],
            controls,
        }
    }

    /// Replace the entire basis, including both permutations and the rank.
    pub(super) fn refactor_basis(
        &mut self,
        a: &Matrix,
        rows: &[usize],
        basis: &[usize],
    ) -> Result<(), MathError> {
        self.original.rows = rows.len();
        self.original.cols = basis.len();
        self.original.data.clear();
        self.original.data.reserve(rows.len() * basis.len());
        for &i in rows {
            self.original.data.extend(basis.iter().map(|&j| a[(i, j)]));
        }
        self.factor_original()
    }

    fn factor_original(&mut self) -> Result<(), MathError> {
        let a = &self.original;
        let lu = &mut self.lu;
        lu.rows = a.rows;
        lu.cols = a.cols;
        lu.data.clone_from(&a.data);
        let (rows, cols) = (&mut self.rows, &mut self.cols);
        rows.clear();
        rows.extend(0..a.rows);
        cols.clear();
        cols.extend(0..a.cols);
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
        let cutoff = largest * self.controls.pivot_tolerance;
        // Growth in a trailing block can lift a later pivot above the
        // cutoff even when the preceding pivot falls below it.
        self.pivots.clear();
        self.pivots.reserve(n);
        self.pivots
            .extend((0..n).filter(|&k| lu[(k, k)].abs() > cutoff));
        Ok(())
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
        let mut work = SolveScratch::default();
        self.solve_into(b, transpose, &mut work)?;
        Ok(work.x)
    }

    pub(super) fn solve_into(
        &self,
        b: &[f64],
        transpose: bool,
        work: &mut SolveScratch,
    ) -> Result<(), MathError> {
        let input_len = if transpose {
            self.cols.len()
        } else {
            self.rows.len()
        };
        if b.len() != input_len {
            return Err(MathError::Dimension);
        }
        finite(b)?;
        let SolveScratch {
            x,
            z,
            residual,
            delta,
        } = work;
        self.substitute(b, transpose, z, x)?;
        if self.residual_ok(b, x, transpose)? {
            return Ok(());
        }
        if self.rank() != input_len || self.rows.len() != self.cols.len() {
            return Err(MathError::Residual);
        }
        // A large inverse column can contaminate a small equation in both
        // the initial substitution and its correction. Recompute the defect
        // against the original rows before each correction with the same LU.
        for _ in 0..2 {
            residual.clear();
            residual.extend(
                b.iter()
                    .enumerate()
                    .map(|(i, &rhs)| defect(rhs, self.products(i, x, transpose))),
            );
            self.substitute(residual, transpose, z, delta)?;
            for (v, d) in x.iter_mut().zip(delta.iter()) {
                *v += d;
            }
            finite(x)?;
            if self.residual_ok(b, x, transpose)? {
                return Ok(());
            }
        }
        Err(MathError::Residual)
    }

    fn substitute(
        &self,
        b: &[f64],
        transpose: bool,
        z: &mut Vec<f64>,
        x: &mut Vec<f64>,
    ) -> Result<(), MathError> {
        let (input, output) = if transpose {
            (&self.cols, &self.rows)
        } else {
            (&self.rows, &self.cols)
        };
        z.clear();
        z.resize(output.len(), 0.);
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
            self.back_substitute(z);
        }
        finite(z)?;
        x.resize(z.len(), 0.);
        for (&index, &value) in output.iter().zip(z.iter()) {
            x[index] = value;
        }
        Ok(())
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
