//! Bounded revised simplex for small equality-constrained amount programs.
//! A fresh complete-pivot factor is shared by pricing and the ratio test.
use super::lu::SolveScratch;
use super::{FullPivLU, LuControls, MathError, Matrix, defect, finite, max_abs, residual};

#[derive(Clone, Copy, Debug)]
pub struct SimplexControls {
    pub lu: LuControls,
    pub feasibility_tolerance: f64,
    pub optimality_tolerance: f64,
    pub ray_tolerance: f64,
    /// Largest coefficient after row conditioning, including the RHS.
    pub row_scale_cap: f64,
    /// Shared by both phases, bound flips and artificial removal.
    pub max_iterations: usize,
}

/// Minimize c^T x with A x = b and lower <= x <= upper.
/// Use negative/positive infinity for missing lower/upper bounds.
#[derive(Clone, Copy, Debug)]
pub struct LinearProgram<'a> {
    pub a: &'a Matrix,
    pub b: &'a [f64],
    pub c: &'a [f64],
    pub lower: &'a [f64],
    pub upper: &'a [f64],
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BasisStatus {
    Basic,
    Lower,
    Upper,
    Fixed,
    Free,
}

#[derive(Clone, Debug, PartialEq)]
pub enum SimplexStatus {
    Optimal,
    /// b^T y > sup { y^T A x : lower <= x <= upper }.
    Infeasible {
        dual_ray: Vec<f64>,
    },
    /// A feasible x and a recession direction d with c^T d < 0.
    Unbounded {
        primal_ray: Vec<f64>,
    },
    IterationLimit,
    NumericalFailure,
}

#[derive(Clone, Debug)]
pub struct SimplexResult {
    pub status: SimplexStatus,
    pub iterations: usize,
    /// Original coordinates. On a limit or failure this is an unchecked iterate.
    pub x: Vec<f64>,
    /// Optimal shadow prices in original equality order and units.
    pub y: Vec<f64>,
    /// c - A^T y. Lower nonbasics have nonnegative reduced cost.
    pub reduced_costs: Vec<f64>,
    pub basis: Vec<BasisStatus>,
}

// Scale a cancellation test by the terms before summation. A single
// nonzero term cannot cancel, regardless of its physical units.
fn dot_scale(a: &[f64], x: &[f64]) -> f64 {
    a.iter().zip(x).map(|(a, x)| (a * x).abs()).sum()
}

impl LinearProgram<'_> {
    pub fn solve(&self, controls: SimplexControls) -> SimplexResult {
        let mut result = SimplexResult {
            status: SimplexStatus::NumericalFailure,
            iterations: 0,
            x: vec![],
            y: vec![],
            reduced_costs: vec![],
            basis: vec![],
        };
        if let Ok(mut work) = Workspace::new(*self, controls) {
            result.status = match work.run(&mut result) {
                Ok(status) => status,
                Err(MathError::IterationLimit) => SimplexStatus::IterationLimit,
                Err(_) => SimplexStatus::NumericalFailure,
            };
            work.restore(&mut result);
        }
        result
    }

    fn feasible(&self, x: &[f64], tol: f64) -> bool {
        x.iter()
            .enumerate()
            .all(|(j, &v)| v.is_finite() && v >= self.lower[j] - tol && v <= self.upper[j] + tol)
            && self
                .b
                .iter()
                .enumerate()
                .all(|(i, &b)| residual(b, self.a.row(i), x).abs() <= tol * b.abs().max(1.0))
    }

    fn check_ray(&self, d: &[f64], tol: f64) -> bool {
        d.iter().enumerate().all(|(j, &v)| {
            v.is_finite()
                && (!self.lower[j].is_finite() || v >= 0.0)
                && (!self.upper[j].is_finite() || v <= 0.0)
        }) && (0..self.a.rows).all(|i| {
            let row = self.a.row(i);
            // Even a tiny row can rule out recession if its terms do not cancel.
            let size = dot_scale(row, d);
            size.is_finite() && residual(0.0, row, d).abs() <= tol * size
        }) && residual(0.0, self.c, d) > tol * dot_scale(self.c, d)
    }

    fn column_products<'a>(
        &'a self,
        j: usize,
        y: &'a [f64],
    ) -> impl Iterator<Item = (f64, f64)> + Clone + 'a {
        y.iter().enumerate().map(move |(i, &v)| (self.a[(i, j)], v))
    }

    fn check_farkas(&self, y: &[f64], tol: f64) -> bool {
        let mut support = Vec::new();
        for j in 0..self.a.cols {
            let products = self.column_products(j, y);
            let w = -defect(0.0, products.clone());
            let end = if w > 0.0 {
                self.upper[j]
            } else {
                self.lower[j]
            };
            if !w.is_finite() {
                return false;
            }
            if end.is_finite() {
                support.push((w, end));
            } else {
                let scale = products.map(|(a, v)| (a * v).abs()).sum::<f64>();
                if !scale.is_finite() || w.abs() > tol * scale {
                    return false;
                }
            }
        }
        let gap = defect(-residual(0.0, self.b, y), support.into_iter());
        gap.is_finite() && gap > tol
    }

    fn check_optimum(&self, out: &SimplexResult, tol: f64, cost_scale: f64) -> bool {
        let mut bound_terms = Vec::with_capacity(self.c.len());
        for (j, &r) in out.reduced_costs.iter().enumerate() {
            let (lo, hi) = (self.lower[j], self.upper[j]);
            // Restore the pricing floor to original cost units as well.
            let cost_tol = tol
                * (self.c[j].abs()
                    + self
                        .column_products(j, &out.y)
                        .map(|(a, v)| (a * v).abs())
                        .sum::<f64>())
                .max(cost_scale.recip());
            let valid = match out.basis[j] {
                BasisStatus::Basic | BasisStatus::Free => r.abs() <= cost_tol,
                BasisStatus::Lower => r >= -cost_tol,
                BasisStatus::Upper => r <= cost_tol,
                BasisStatus::Fixed => true,
            };
            if !r.is_finite() || !cost_tol.is_finite() || !valid {
                return false;
            }
            let end = if r > 0.0 { lo } else { hi };
            if end.is_finite() {
                if (r * (out.x[j] - end)).abs() > cost_tol * out.x[j].abs().max(end.abs()).max(1.0)
                {
                    return false;
                }
                bound_terms.push((r, end));
            }
        }
        let primal = -residual(0.0, self.c, &out.x);
        let dual = -defect(residual(0.0, self.b, &out.y), bound_terms.into_iter());
        primal.is_finite()
            && dual.is_finite()
            && (primal - dual).abs() <= tol * primal.abs().max(1.0)
    }
}

#[derive(Clone, Copy)]
struct Column {
    original: usize,
    sign: f64,
}

// Real variables are shifted to a zero lower bound, reflected for an
// upper-only bound, or split into opposite columns for a free coordinate.
// The artificial for original row i always has index columns.len() + i.
struct Workspace<'a> {
    lp: LinearProgram<'a>,
    controls: SimplexControls,
    origin: Vec<f64>,
    columns: Vec<Column>,
    scale: Vec<f64>,
    cost_scale: f64,
    a: Matrix,
    rhs: Vec<f64>,
    rows: Vec<usize>,
    upper: Vec<f64>,
    cost: Vec<f64>,
    basis: Vec<usize>,
    state: Vec<BasisStatus>,
    x: Vec<f64>,
    lu: FullPivLU,
    work: SolveScratch,
    input: Vec<f64>,
}

fn conditioning(values: &[f64], tol: f64) -> f64 {
    values
        .iter()
        .filter(|&&v| v != 0.0)
        .map(|v| (tol + tol) / v.abs())
        .fold(1.0, f64::max)
}

impl<'a> Workspace<'a> {
    fn new(lp: LinearProgram<'a>, controls: SimplexControls) -> Result<Self, MathError> {
        controls.lu.validate()?;
        let (m, n) = (lp.a.rows, lp.a.cols);
        if lp.b.len() != m || lp.c.len() != n || lp.lower.len() != n || lp.upper.len() != n {
            return Err(MathError::Dimension);
        }
        lp.a.check()?;
        finite(lp.b)?;
        finite(lp.c)?;
        if ![
            controls.feasibility_tolerance,
            controls.optimality_tolerance,
            controls.ray_tolerance,
            controls.row_scale_cap,
        ]
        .iter()
        .all(|v| v.is_finite() && *v > 0.0)
        {
            return Err(MathError::InvalidInput);
        }
        let mut origin = vec![0.0; n];
        let mut columns = Vec::with_capacity(n);
        let mut upper = Vec::with_capacity(n + m);
        for (j, x) in origin.iter_mut().enumerate() {
            let (lo, hi) = (lp.lower[j], lp.upper[j]);
            if lo.is_nan()
                || hi.is_nan()
                || lo > hi
                || lo == f64::INFINITY
                || hi == f64::NEG_INFINITY
            {
                return Err(MathError::InvalidInput);
            }
            if lo.is_finite() {
                *x = lo;
                if lo == hi {
                    continue;
                }
                if hi.is_finite() && !(hi - lo).is_finite() {
                    return Err(MathError::NonFinite);
                }
                columns.push(Column {
                    original: j,
                    sign: 1.0,
                });
                upper.push(hi - lo);
            } else {
                if hi.is_finite() {
                    *x = hi;
                } else {
                    columns.push(Column {
                        original: j,
                        sign: 1.0,
                    });
                    upper.push(f64::INFINITY);
                }
                columns.push(Column {
                    original: j,
                    sign: -1.0,
                });
                upper.push(f64::INFINITY);
            }
        }
        let real = columns.len();
        let mut rhs = Vec::with_capacity(m);
        let mut scale = Vec::with_capacity(m);
        for (i, &b) in lp.b.iter().enumerate() {
            let row = lp.a.row(i);
            let shifted = residual(b, row, &origin);
            let largest = max_abs(row).max(b.abs());
            let mut factor = conditioning(row, controls.feasibility_tolerance);
            if largest > 0.0 {
                factor = factor.min(controls.row_scale_cap / largest);
            }
            if factor <= 0.0 {
                return Err(MathError::NonFinite);
            }
            scale.push(factor.copysign(shifted));
            rhs.push(shifted.abs() * factor);
        }
        finite(&rhs)?;
        let a = Matrix::from_fn(m, real + m, |i, j| {
            if j < real {
                let col = columns[j];
                scale[i] * lp.a[(i, col.original)] * col.sign
            } else {
                f64::from(j - real == i)
            }
        });
        a.check()?;
        let cost_scale = conditioning(lp.c, controls.optimality_tolerance);
        let mut cost = vec![0.0; real + m];
        cost[real..].fill(1.0);
        upper.resize(real + m, f64::INFINITY);
        let mut state = vec![BasisStatus::Lower; real + m];
        state[real..].fill(BasisStatus::Basic);
        Ok(Self {
            lp,
            controls,
            origin,
            columns,
            scale,
            cost_scale,
            a,
            rhs,
            rows: (0..m).collect(),
            upper,
            cost,
            basis: (real..real + m).collect(),
            state,
            x: vec![0.0; real + m],
            lu: FullPivLU::empty(controls.lu),
            work: SolveScratch::default(),
            input: Vec::with_capacity(m),
        })
    }

    fn restore(&self, out: &mut SimplexResult) {
        out.x.clone_from(&self.origin);
        out.basis.clear();
        out.basis.resize(self.origin.len(), BasisStatus::Fixed);
        for (k, &Column { original: j, sign }) in self.columns.iter().enumerate() {
            out.x[j] += sign * self.x[k];
            if out.basis[j] == BasisStatus::Basic {
                continue;
            }
            out.basis[j] = if self.state[k] == BasisStatus::Basic {
                BasisStatus::Basic
            } else if sign < 0.0 && self.lp.upper[j].is_finite() {
                BasisStatus::Upper
            } else if !self.lp.lower[j].is_finite() {
                BasisStatus::Free
            } else {
                self.state[k]
            };
            if out.basis[j] == BasisStatus::Upper {
                out.x[j] = self.lp.upper[j];
            }
        }
    }

    fn factor(&mut self) -> Result<(), MathError> {
        self.lu.refactor_basis(&self.a, &self.rows, &self.basis)?;
        if self.lu.rank() != self.rows.len() {
            return Err(MathError::Singular);
        }
        for &j in &self.basis {
            self.x[j] = 0.0;
        }
        self.input.clear();
        self.input.extend(
            self.rows
                .iter()
                .map(|&i| residual(self.rhs[i], self.a.row(i), &self.x)),
        );
        self.lu.solve_into(&self.input, false, &mut self.work)?;
        for (&j, &v) in self.basis.iter().zip(&self.work.x) {
            let tol = self.controls.feasibility_tolerance;
            if v < -tol || v > self.upper[j] + tol {
                return Err(MathError::Residual);
            }
            self.x[j] = v;
        }
        Ok(())
    }

    fn column(&mut self, j: usize) {
        self.input.clear();
        self.input.extend(self.rows.iter().map(|&i| self.a[(i, j)]));
    }

    fn charge(&self, out: &mut SimplexResult) -> Result<(), MathError> {
        if out.iterations >= self.controls.max_iterations {
            return Err(MathError::IterationLimit);
        }
        out.iterations += 1;
        Ok(())
    }

    fn pivot(&mut self, k: usize, enter: usize, at_upper: bool) {
        let leave = self.basis[k];
        self.state[leave] = if at_upper {
            BasisStatus::Upper
        } else {
            BasisStatus::Lower
        };
        self.x[leave] = if at_upper { self.upper[leave] } else { 0.0 };
        self.state[enter] = BasisStatus::Basic;
        self.basis[k] = enter;
    }

    // Use Bland order throughout, including zero-length pivots and ties
    // between a leaving basic and a flip to the entering variable's other bound.
    fn optimize(&mut self, out: &mut SimplexResult) -> Result<Option<Vec<f64>>, MathError> {
        loop {
            self.factor()?;
            self.input.clear();
            self.input.extend(self.basis.iter().map(|&j| self.cost[j]));
            self.lu.solve_into(&self.input, true, &mut self.work)?;
            let mut entering = None;
            for j in 0..self.cost.len() {
                if self.state[j] == BasisStatus::Basic {
                    continue;
                }
                let sign = if self.state[j] == BasisStatus::Upper {
                    -1.0
                } else {
                    1.0
                };
                self.column(j);
                let r = residual(self.cost[j], &self.input, &self.work.x);
                // Conditioning already lifts trace costs above the unit-scale floor.
                let scale = (self.cost[j].abs() + dot_scale(&self.input, &self.work.x)).max(1.0);
                if !r.is_finite() || !scale.is_finite() {
                    return Err(MathError::NonFinite);
                }
                if sign * r < -self.controls.optimality_tolerance * scale {
                    entering = Some((j, sign));
                    break;
                }
            }
            let Some((enter, sign)) = entering else {
                out.y.clear();
                out.y.resize(self.lp.b.len(), 0.);
                for (&i, &v) in self.rows.iter().zip(&self.work.x) {
                    out.y[i] = self.scale[i] * v;
                }
                finite(&out.y)?;
                return Ok(None);
            };
            // Pricing left the entering column in input.
            self.lu.solve_into(&self.input, false, &mut self.work)?;
            let column = &mut self.work.x;
            let pivot_tol = self.controls.lu.pivot_tolerance * max_abs(column).max(1.0);
            let mut step = self.upper[enter];
            let mut leave = enter;
            let mut position = None;
            for (k, &j) in self.basis.iter().enumerate() {
                let delta = -sign * column[k];
                if delta.abs() <= pivot_tol {
                    // Use the same zero in the candidate ray, then verify A d
                    // against every original row before accepting recession.
                    column[k] = 0.0;
                    continue;
                }
                let slack = if delta > 0.0 {
                    self.upper[j] - self.x[j]
                } else {
                    self.x[j]
                };
                let limit = slack.max(0.0) / delta.abs();
                if limit < step || (limit == step && j < leave) {
                    step = limit;
                    leave = j;
                    position = Some((k, delta > 0.0));
                }
            }
            if !step.is_finite() {
                let mut d = vec![0.0; self.x.len()];
                d[enter] = sign;
                for (&j, &v) in self.basis.iter().zip(column.iter()) {
                    d[j] = -sign * v;
                }
                return Ok(Some(d));
            }
            self.charge(out)?;
            if let Some((k, upper)) = position {
                self.pivot(k, enter, upper);
            } else {
                self.state[enter] = if sign > 0.0 {
                    BasisStatus::Upper
                } else {
                    BasisStatus::Lower
                };
                self.x[enter] = if sign > 0.0 { self.upper[enter] } else { 0.0 };
            }
        }
    }

    fn remove_artificials(&mut self, out: &mut SimplexResult) -> Result<(), MathError> {
        let real = self.columns.len();
        while let Some(k) = self.basis.iter().position(|&j| j >= real) {
            self.factor()?;
            self.input.fill(0.);
            self.input[k] = 1.0;
            self.lu.solve_into(&self.input, true, &mut self.work)?;
            let mut candidate = None;
            for j in 0..real {
                if self.state[j] == BasisStatus::Basic {
                    continue;
                }
                self.column(j);
                let weight = residual(0.0, &self.input, &self.work.x);
                if !weight.is_finite() {
                    return Err(MathError::NonFinite);
                }
                if weight.abs() > self.controls.lu.pivot_tolerance {
                    candidate = Some(j);
                    break;
                }
            }
            if let Some(j) = candidate {
                self.charge(out)?;
                self.pivot(k, j, false);
            } else {
                // The cofactor obtained by deleting this artificial's own
                // unit row is nonsingular. Recheck all rows at certification.
                let j = self.basis.remove(k);
                self.rows.retain(|&i| i != j - real);
                self.x[j] = 0.0;
            }
        }
        self.cost.clear();
        self.cost.extend(
            self.columns
                .iter()
                .map(|col| self.cost_scale * col.sign * self.lp.c[col.original]),
        );
        finite(&self.cost)
    }

    fn run(&mut self, out: &mut SimplexResult) -> Result<SimplexStatus, MathError> {
        let real = self.columns.len();
        if self.optimize(out)?.is_some() {
            return Err(MathError::Residual);
        }
        if self.x[real..]
            .iter()
            .any(|&v| v > self.controls.feasibility_tolerance)
        {
            if !self.lp.check_farkas(&out.y, self.controls.ray_tolerance) {
                return Err(MathError::Residual);
            }
            return Ok(SimplexStatus::Infeasible {
                dual_ray: std::mem::take(&mut out.y),
            });
        }
        out.y.clear();
        self.remove_artificials(out)?;
        let direction = self.optimize(out)?;
        // Correct cancellation from shifting bounds and conditioning rows
        // using the defect of the original, unscaled equations.
        self.factor()?;
        self.restore(out);
        self.input.clear();
        self.input.extend(
            self.rows
                .iter()
                .map(|&i| self.scale[i] * residual(self.lp.b[i], self.lp.a.row(i), &out.x)),
        );
        self.lu.solve_into(&self.input, false, &mut self.work)?;
        for (&j, &dx) in self.basis.iter().zip(&self.work.x) {
            self.x[j] += dx;
        }
        self.restore(out);
        if !self
            .lp
            .feasible(&out.x, self.controls.feasibility_tolerance)
        {
            return Err(MathError::Residual);
        }
        if let Some(d) = direction {
            let mut ray = vec![0.0; self.lp.c.len()];
            for (j, col) in self.columns.iter().enumerate() {
                ray[col.original] += col.sign * d[j];
            }
            if !self.lp.check_ray(&ray, self.controls.ray_tolerance) {
                return Err(MathError::Residual);
            }
            return Ok(SimplexStatus::Unbounded { primal_ray: ray });
        }
        for v in &mut out.y {
            *v /= self.cost_scale;
        }
        finite(&out.y)?;
        out.reduced_costs = self
            .lp
            .c
            .iter()
            .enumerate()
            .map(|(j, &c)| defect(c, self.lp.column_products(j, &out.y)))
            .collect();
        if !self
            .lp
            .check_optimum(out, self.controls.optimality_tolerance, self.cost_scale)
        {
            return Err(MathError::Residual);
        }
        Ok(SimplexStatus::Optimal)
    }
}
