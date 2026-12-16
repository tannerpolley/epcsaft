use super::{Classification, Result, SensitivityError, SensitivityPolicy, Sum, finite, norm};
use crate::math::{FullPivLU, Matrix};

#[derive(Debug, Clone)]
pub struct FactorDiagnostics {
    pub rank: usize,
    pub row: Vec<f64>,
    pub column: Vec<f64>,
    pub matrix_norm: f64,
    pub inverse_norm: Option<f64>,
    pub condition: Option<f64>,
    pub classification: Classification,
}

#[derive(Debug, Clone, PartialEq)]
pub struct SolveDiagnostics {
    /// Compensated right minus left, in equilibrated coordinates.
    pub residual: Vec<f64>,
    pub backward_error: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Solve {
    pub value: Vec<f64>,
    pub diagnostics: SolveDiagnostics,
}

/// One complete-pivot factor for both orientations of Dr J Dc.
#[derive(Debug)]
pub struct EquilibratedFactor {
    pub(super) policy: SensitivityPolicy,
    lu: FullPivLU,
    scaled: Matrix,
    info: FactorDiagnostics,
}

fn power(maximum: f64) -> Result<f64> {
    if maximum == 0.0 {
        return Ok(1.0);
    }
    // Do not use a subnormal multiplier at the top of the binary64 range.
    let exponent = -finite(maximum)?.log2().round();
    finite(exponent.max(f64::from(f64::MIN_EXP - 1)).exp2())
}

// A nonzero line lost to underflow must not look like rank evidence.
pub(super) fn scaled_product(value: f64, multiplier: f64) -> Result<f64> {
    let result = finite(value * multiplier)?;
    if result == 0.0 && value != 0.0 {
        return Err(SensitivityError::Overflow);
    }
    Ok(result)
}

fn matrix_norm(a: &Matrix, transpose: bool) -> f64 {
    (0..a.rows())
        .map(|i| (0..a.cols()).map(|j| entry(a, i, j, transpose).abs()).sum())
        .fold(0.0, f64::max)
}

fn entry(a: &Matrix, i: usize, j: usize, transpose: bool) -> f64 {
    a[if transpose { (j, i) } else { (i, j) }]
}

pub(super) fn scale(x: &[f64], factors: &[f64]) -> Result<Vec<f64>> {
    if x.len() != factors.len() {
        return Err(SensitivityError::Dimension);
    }
    x.iter()
        .zip(factors)
        .map(|(v, s)| scaled_product(*v, *s))
        .collect()
}

impl EquilibratedFactor {
    pub fn new(j: &Matrix, policy: SensitivityPolicy) -> Result<Self> {
        let n = j.rows();
        if n == 0 || n != j.cols() {
            return Err(SensitivityError::Dimension);
        }
        if [policy.action_backward_error, policy.polish_correction_limit]
            .iter()
            .any(|x| !x.is_finite() || *x < 0.0)
            || policy
                .condition_limit
                .is_some_and(|x| !x.is_finite() || x < 1.0)
        {
            return Err(SensitivityError::InvalidInput);
        }
        let column = (0..n)
            .map(|i| power(norm(&j.column(i))))
            .collect::<Result<Vec<_>>>()?;
        let mut scaled = j.clone();
        for i in 0..n {
            for k in 0..n {
                scaled[(i, k)] = scaled_product(j[(i, k)], column[k])?;
            }
        }
        let row = (0..n)
            .map(|i| power(norm(scaled.row(i))))
            .collect::<Result<Vec<_>>>()?;
        for i in 0..n {
            for k in 0..n {
                scaled[(i, k)] = scaled_product(scaled[(i, k)], row[i])?;
            }
        }
        let lu = FullPivLU::factor(&scaled, policy.lu)?;
        let mut info = FactorDiagnostics {
            rank: lu.rank(),
            row,
            column,
            matrix_norm: matrix_norm(&scaled, false),
            inverse_norm: None,
            condition: None,
            classification: Classification::RankDeficient,
        };
        if info.rank == n {
            let mut sums = vec![0.0; n];
            let mut unit = vec![0.0; n];
            for i in 0..n {
                unit[i] = 1.0;
                for (s, x) in sums.iter_mut().zip(lu.solve(&unit)?) {
                    *s += x.abs();
                }
                unit[i] = 0.0;
            }
            let inverse = norm(&sums);
            let condition = finite(info.matrix_norm * inverse)?;
            info.inverse_norm = Some(inverse);
            info.condition = Some(condition);
            info.classification = if policy
                .condition_limit
                .is_some_and(|limit| condition > limit)
            {
                Classification::IllConditioned
            } else {
                Classification::FullRank
            };
        }
        Ok(Self {
            policy,
            lu,
            scaled,
            info,
        })
    }

    pub fn diagnostics(&self) -> &FactorDiagnostics {
        &self.info
    }

    pub fn solve(&self, rhs: &[f64]) -> Result<Solve> {
        let mut solved = self.solve_scaled(&scale(rhs, &self.info.row)?, false, None)?;
        solved.value = scale(&solved.value, &self.info.column)?;
        Ok(solved)
    }

    pub fn adjoint(&self, gradient: &[f64]) -> Result<Solve> {
        let mut solved = self.solve_scaled(&scale(gradient, &self.info.column)?, true, None)?;
        solved.value = scale(&solved.value, &self.info.row)?;
        Ok(solved)
    }

    pub(super) fn solve_scaled(
        &self,
        rhs: &[f64],
        transpose: bool,
        product_tail: Option<&Matrix>,
    ) -> Result<Solve> {
        let Some(condition) = self.info.condition else {
            return Err(SensitivityError::RankDeficient {
                rank: self.info.rank,
            });
        };
        if self.info.classification == Classification::IllConditioned {
            return Err(SensitivityError::IllConditioned { condition });
        }
        let solve = |b: &[f64]| {
            if transpose {
                self.lu.solve_transpose(b)
            } else {
                self.lu.solve(b)
            }
        };
        let defect = |x: &[f64]| -> Result<Vec<f64>> {
            rhs.iter()
                .enumerate()
                .map(|(i, &high)| {
                    let mut sum = Sum { high, low: 0.0 };
                    for (j, &v) in x.iter().enumerate() {
                        sum.add_product(-entry(&self.scaled, i, j, transpose), v);
                        if let Some(tail) = product_tail {
                            sum.add_product(-tail[(i, j)], v);
                        }
                    }
                    sum.value()
                })
                .collect()
        };
        let mut value = solve(rhs)?;
        let correction = solve(&defect(&value)?)?;
        for (x, d) in value.iter_mut().zip(correction) {
            *x = finite(*x + d)?;
        }
        let residual = defect(&value)?;
        let matrix = if transpose {
            matrix_norm(&self.scaled, true)
        } else {
            self.info.matrix_norm
        };
        let denominator = finite(matrix * norm(&value) + norm(rhs))?;
        let r = norm(&residual);
        let backward_error = if r == 0.0 {
            0.0
        } else {
            finite(r / denominator)?
        };
        let diagnostics = SolveDiagnostics {
            residual,
            backward_error,
        };
        if backward_error > self.policy.action_backward_error {
            return Err(SensitivityError::BackwardErrorExceeded(diagnostics));
        }
        Ok(Solve { value, diagnostics })
    }
}
