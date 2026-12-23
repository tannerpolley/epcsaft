//! EqID critical_equations and diffusive_spinodal. The two cells share one
//! Taylor kernel. The critical cell alone needs the cubic form and E5.
use crate::{
    compile::lu_controls,
    math::{FullPivLU, JacobiControls, MathError, Matrix, Svd},
    problem::SolvedStateActionStatus,
    spinodal::HelmholtzSpectrum,
};
use epcsaft_core::{
    Failure, Scalar, Taylor, linear_error::backward_error,
    numerical_policy::EQUILIBRIUM_ROW_RESIDUAL,
};
use epcsaft_props::{DerivativeOrder, HelmholtzDerivatives, HelmholtzModel};

pub type Series = Taylor<f64, 3>;
pub type PackingCoefficient<'a> = dyn Fn(Series, &[Series]) -> Result<Series, Failure> + 'a;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ModeKind {
    Critical,
    Spinodal,
}

/// Ordinary coefficients of the physical phase path on the one-mole basis.
/// Use feed fractions for the independent normalization D in a compiled
/// cell. An empty feed selects D = diag(sqrt(x)) along the phase path.
#[derive(Debug, Clone)]
pub struct ModePath {
    pub temperature: Series,
    pub volume: Series,
    pub x: Vec<Series>,
    pub mode: Vec<Series>,
    pub feed: Vec<Series>,
    /// Active parameter increments in the model's declared order, or empty.
    pub parameters: Vec<Series>,
}

#[derive(Debug, Clone)]
pub struct ModeSeries {
    /// [order][row], in mode, normalization, optional cubic order.
    pub coefficients: Vec<Vec<f64>>,
    pub status: SolvedStateActionStatus,
    pub failure: Option<Failure>,
}

impl ModeSeries {
    /// Restore factorials only for callers requesting derivatives.
    pub fn derivative(&self, order: usize) -> Option<Vec<f64>> {
        let scale = if order == 2 { 2.0 } else { 1.0 };
        Some(
            self.coefficients
                .get(order)?
                .iter()
                .map(|v| v * scale)
                .collect(),
        )
    }
}

fn lane(path: &[Series], k: usize) -> Vec<f64> {
    path.iter().map(|s| s.coefficients()[k]).collect()
}

pub(crate) fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

impl ModePath {
    /// Higher orders are unavailable in both mode systems. At an ADR 0019
    /// join the energy owner can refuse E5 earlier. Keep every lower row.
    pub fn series(
        &self,
        model: &HelmholtzModel,
        kind: ModeKind,
        order: usize,
    ) -> Result<ModeSeries, Failure> {
        self.series_at(model, kind, order, &self.hessian(model)?)
    }

    fn hessian(&self, model: &HelmholtzModel) -> Result<HelmholtzDerivatives, Failure> {
        model.evaluate(
            self.temperature.center(),
            self.volume.center(),
            &lane(&self.x, 0),
            DerivativeOrder::IsothermalPhaseHessian,
        )
    }

    /// Reuse the prepared phase Hessian at this same physical center.
    /// Requires its complete amount-amount block in the model's full chart.
    pub fn series_at(
        &self,
        model: &HelmholtzModel,
        kind: ModeKind,
        order: usize,
        h: &HelmholtzDerivatives,
    ) -> Result<ModeSeries, Failure> {
        let mut failure = (order > 2).then(|| Failure::Unavailable {
            order,
            cause: "mode row series ends at second order".into(),
        });
        for k in (0..=order.min(2)).rev() {
            match self.rows(model, kind, k, h) {
                Ok(rows) => {
                    return Ok(ModeSeries {
                        coefficients: (0..=k).map(|i| lane(&rows, i)).collect(),
                        status: if failure.is_some() {
                            SolvedStateActionStatus::EnergyOrderUnavailable
                        } else {
                            SolvedStateActionStatus::Available
                        },
                        failure,
                    });
                }
                Err(e @ Failure::Unavailable { .. }) if k > 0 => failure = Some(e),
                Err(e) => return Err(e),
            }
        }
        unreachable!()
    }

    fn rows(
        &self,
        model: &HelmholtzModel,
        kind: ModeKind,
        order: usize,
        h: &HelmholtzDerivatives,
    ) -> Result<Vec<Series>, Failure> {
        let n = self.x.len();
        let z = if self.feed.is_empty() {
            &self.x
        } else {
            &self.feed
        };
        let active = model.active_parameters().len();
        if n == 0
            || self.mode.len() != n
            || z.len() != n
            || (!self.parameters.is_empty() && self.parameters.len() != active)
            || self.parameters.iter().any(|a| a.center() != 0.0)
        {
            return Err(Failure::Shape("mode path dimensions or parameter center"));
        }
        if self.x.iter().chain(z).any(|v| v.center() <= 0.0) {
            return Err(Failure::Domain("mode rows require positive support".into()));
        }
        let (t, v, x) = (
            self.temperature.center(),
            self.volume.center(),
            lane(&self.x, 0),
        );
        let width = n + 2 + active;
        if n != model.parameters().component_count() || h.hessian.len() != width * width {
            return Err(Failure::Shape("mode phase Hessian"));
        }
        let mut p = vec![self.temperature, self.volume];
        p.extend(&self.x);
        p.extend(&self.parameters);
        p.resize(width, Series::ZERO);
        let d: Vec<_> = z.iter().map(|a| a.sqrt()).collect();
        let mut w = vec![Series::ZERO; width];
        let mut norm = -Series::ONE;
        let mut cubic = Series::ZERO;
        for (i, &u) in self.mode.iter().enumerate() {
            w[i + 2] = d[i] * u;
            norm += u * u;
            if kind == ModeKind::Critical {
                let ratio = w[i + 2] / self.x[i];
                cubic -= w[i + 2] * ratio * ratio;
            }
        }
        let (w0, w1, w2) = (lane(&w, 0), lane(&w, 1), lane(&w, 2));
        let (p1, p2) = (lane(&p, 1), lane(&p, 2));
        let f = |directions: &[&[f64]]| {
            if directions.iter().any(|a| a.iter().all(|&v| v == 0.0)) {
                Ok(0.0)
            } else {
                model.residual_contraction(t, v, &x, directions)
            }
        };
        let mut rows = Vec::with_capacity(n + 2);
        let mut e = vec![0.0; width];
        for (i, &scale) in d.iter().enumerate() {
            let j = i + 2;
            e[j] = 1.0;
            let a = &h.hessian[j * width..(j + 1) * width];
            let mut g = [dot(a, &w0), 0.0, 0.0];
            if order >= 1 {
                g[1] = dot(a, &w1) + f(&[&e, &p1, &w0])?;
            }
            if order == 2 {
                g[2] = dot(a, &w2)
                    + f(&[&e, &p1, &w1])?
                    + f(&[&e, &p2, &w0])?
                    + 0.5 * f(&[&e, &p1, &p1, &w0])?;
            }
            e[j] = 0.0;
            rows.push(scale * (w[j] / self.x[i] + Series::from_coefficients(g)));
        }
        rows.push(norm);
        if kind == ModeKind::Critical {
            let mut c = [f(&[&w0, &w0, &w0])?, 0.0, 0.0];
            if order >= 1 {
                c[1] = 3.0 * f(&[&w0, &w0, &w1])? + f(&[&w0, &w0, &w0, &p1])?;
            }
            if order == 2 {
                // Each of the three w slots can carry the mixed w1,p1 term.
                c[2] = 3.0
                    * (f(&[&w0, &w0, &w2])? + f(&[&w0, &w1, &w1])? + f(&[&w0, &w0, &w1, &p1])?)
                    + f(&[&w0, &w0, &w0, &p2])?
                    + 0.5 * f(&[&w0, &w0, &w0, &p1, &p1])?;
            }
            rows.push(cubic + Series::from_coefficients(c));
        }
        if rows
            .iter()
            .any(|r| r.coefficients()[..=order].iter().any(|v| !v.is_finite()))
        {
            return Err(Failure::Arithmetic("nonfinite mode row"));
        }
        Ok(rows)
    }
}

/// Local chart (ln x, ln eta, T, u). The row geometry owner supplies the
/// packing coefficient series [m³/mol], including its thermal derivatives.
pub struct ModeChart<'a> {
    pub model: &'a HelmholtzModel,
    pub kind: ModeKind,
    pub feed: &'a [f64],
    pub packing: &'a PackingCoefficient<'a>,
}

impl ModeChart<'_> {
    pub fn path(&self, point: &[Series]) -> Result<ModePath, Failure> {
        let n = self.model.parameters().component_count();
        if point.len() != 2 * n + 2 {
            return Err(Failure::Shape("mode chart width"));
        }
        let x: Vec<_> = point[..n].iter().map(|v| v.exp()).collect();
        let temperature = point[n + 1];
        Ok(ModePath {
            temperature,
            volume: (self.packing)(temperature, &x)? / point[n].exp(),
            x,
            mode: point[n + 2..].to_vec(),
            feed: self.feed.iter().copied().map(Series::constant).collect(),
            parameters: vec![],
        })
    }

    fn coefficient(
        &self,
        point: &[Series],
        order: usize,
        h: &HelmholtzDerivatives,
    ) -> Result<Vec<f64>, Failure> {
        Ok(lane(
            &self.path(point)?.rows(self.model, self.kind, order, h)?,
            order,
        ))
    }

    pub fn residual(&self, point: &[f64]) -> Result<Vec<f64>, Failure> {
        let y: Vec<_> = point.iter().copied().map(Series::constant).collect();
        let path = self.path(&y)?;
        Ok(lane(
            &path.rows(self.model, self.kind, 0, &path.hessian(self.model)?)?,
            0,
        ))
    }

    pub fn jacobian(&self, point: &[f64]) -> Result<Matrix, Failure> {
        let mut y: Vec<_> = point.iter().copied().map(Series::constant).collect();
        let h = self.path(&y)?.hessian(self.model)?;
        let mut columns = Vec::new();
        for (i, &v) in point.iter().enumerate() {
            y[i] = Series::seed(v, 1.0);
            columns.push(self.coefficient(&y, 1, &h)?);
            y[i] = Series::constant(v);
        }
        let nr = columns
            .first()
            .ok_or(Failure::Shape("empty mode chart"))?
            .len();
        Ok(Matrix::from_fn(nr, point.len(), |i, j| columns[j][i]))
    }

    /// Polarize the weighted second coefficient, as in critical_hessian.
    pub fn weighted_hessian(&self, point: &[f64], weights: &[f64]) -> Result<Matrix, Failure> {
        let n = point.len();
        let m = self.model.parameters().component_count();
        if n != 2 * m + 2 || weights.len() != m + 1 + usize::from(self.kind == ModeKind::Critical) {
            return Err(Failure::Shape("mode curvature dimensions"));
        }
        let mut h = Matrix::from_fn(n, n, |_, _| 0.0);
        if weights.iter().all(|&v| v == 0.0) {
            return Ok(h);
        }
        let mut y: Vec<_> = point.iter().copied().map(Series::constant).collect();
        let center = self.path(&y)?.hessian(self.model)?;
        let c2 = |path: &[Series]| {
            let value = dot(weights, &self.coefficient(path, 2, &center)?);
            if value.is_finite() {
                Ok(value)
            } else {
                Err(Failure::Arithmetic("weighted mode curvature"))
            }
        };
        let mut diagonal = vec![0.0; n];
        for i in 0..n {
            y[i] = Series::seed(point[i], 1.0);
            diagonal[i] = c2(&y)?;
            h[(i, i)] = 2.0 * diagonal[i];
            for j in 0..i {
                y[j] = Series::seed(point[j], 1.0);
                h[(i, j)] = c2(&y)? - diagonal[i] - diagonal[j];
                h[(j, i)] = h[(i, j)];
                y[j] = Series::constant(point[j]);
            }
            y[i] = Series::constant(point[i]);
        }
        Ok(h)
    }
}

/// Diagnostics for a candidate, never a certificate of global stability.
#[derive(Debug, Clone)]
pub struct HelmholtzModeRecord {
    pub eigenvalues: Vec<f64>,
    pub mode: Vec<f64>,
    pub zero_band: f64,
    pub rank: usize,
    pub dimension: usize,
    pub condition_estimate: f64,
    pub backward_error: Option<f64>,
    pub null_residual: f64,
    pub matrix_norm: f64,
}

impl HelmholtzModeRecord {
    /// The augmented Jacobian includes the other defining equations of the cell.
    pub fn evaluate(
        spectrum: &HelmholtzSpectrum,
        mode: &[f64],
        augmented: &Matrix,
        controls: JacobiControls,
    ) -> Result<Self, MathError> {
        let n = augmented.rows();
        let m = spectrum.matrix.rows();
        if n == 0 || n != augmented.cols() || m != mode.len() || m == 0 {
            return Err(MathError::Dimension);
        }
        let norm = dot(mode, mode).sqrt();
        if !norm.is_finite() || norm == 0.0 {
            return Err(MathError::InvalidInput);
        }
        let null_residual = (0..m)
            .map(|i| dot(spectrum.matrix.row(i), mode))
            .fold(0.0, f64::hypot);
        let matrix_norm = spectrum.norm();
        let lu = FullPivLU::factor(augmented, lu_controls(augmented))?;
        let rank = lu.rank();
        let singular = Svd::factor(augmented, controls)?.values;
        let error = if rank == n {
            let sol = lu.solve(&vec![1.0; n])?;
            let residual = (0..n)
                .map(|i| (dot(augmented.row(i), &sol) - 1.0).abs())
                .fold(0.0, f64::max);
            let jnorm = (0..n)
                .map(|i| augmented.row(i).iter().map(|a| a.abs()).sum())
                .fold(0.0, f64::max);
            Some(backward_error(
                residual,
                jnorm,
                sol.iter().map(|a| a.abs()).fold(0.0, f64::max),
                1.0,
            ))
        } else {
            None
        };
        Ok(Self {
            eigenvalues: spectrum.eigenvalues.clone(),
            mode: mode.to_vec(),
            zero_band: null_residual / norm + m as f64 * f64::EPSILON * matrix_norm,
            rank,
            dimension: n,
            condition_estimate: if singular[n - 1] == 0.0 {
                f64::INFINITY
            } else {
                singular[0] / singular[n - 1]
            },
            backward_error: error,
            null_residual,
            matrix_norm,
        })
    }

    pub fn resolved(&self) -> bool {
        self.rank == self.dimension
            && (dot(&self.mode, &self.mode) - 1.0).abs() <= EQUILIBRIUM_ROW_RESIDUAL.value
            && self.eigenvalues[0].abs() <= self.zero_band
            && self.eigenvalues.get(1).is_none_or(|&v| v > self.zero_band)
    }
}

#[derive(Debug, Clone)]
pub struct CriticalRecord {
    pub diagnostics: HelmholtzModeRecord,
    pub cubic: f64,
}
impl CriticalRecord {
    pub fn accepted(&self) -> bool {
        self.diagnostics.resolved()
            && self.diagnostics.backward_error.is_some_and(|e| {
                e <= epcsaft_core::numerical_policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value
            })
            && self.diagnostics.null_residual <= EQUILIBRIUM_ROW_RESIDUAL.value
            && self.cubic.abs() <= EQUILIBRIUM_ROW_RESIDUAL.value
    }
}
