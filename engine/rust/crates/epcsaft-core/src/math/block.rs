use super::*;

#[derive(Debug)]
pub struct ChainSolution {
    pub x: Vec<Vec<f64>>,
    pub multiplier: f64,
    pub min_pivot_ratio: f64,
    pub backward_error: f64,
    pub positive_on_constraint: bool,
}

/// Restrict a symmetric quadratic form to the kernel of a single nonzero row.
pub fn restricted(a: &Matrix, row: &[f64]) -> Result<Matrix, MathError> {
    symmetric(a)?;
    if row.len() != a.rows || row.is_empty() {
        return Err(MathError::Dimension);
    }
    finite(row)?;
    let k = (0..row.len())
        .max_by(|&i, &j| row[i].abs().total_cmp(&row[j].abs()))
        .unwrap();
    if row[k] == 0. {
        return Err(MathError::Singular);
    }
    let ids: Vec<_> = (0..row.len()).filter(|&i| i != k).collect();
    Ok(Matrix::from_fn(ids.len(), ids.len(), |i, j| {
        let (p, q) = (ids[i], ids[j]);
        let (u, v) = (row[p] / row[k], row[q] / row[k]);
        a[(p, q)] - (u * a[(k, q)] + v * a[(p, k)]) + u * v * a[(k, k)]
    })
    .symmetric_part())
}
/// Eliminate from both ends. Only the retained block touches the constraint.
/// The inertia of each eliminated block contributes to the constrained inertia.
pub fn bordered_chain(
    diag: &[Matrix],
    upper: &[Matrix],
    rhs: &[Vec<f64>],
    center: usize,
    row: &[f64],
    target: f64,
    cutoff: f64,
) -> Result<ChainSolution, MathError> {
    let n = row.len();
    let m = diag.len();
    if n == 0
        || center >= m
        || upper.len() + 1 != m
        || rhs.len() != m
        || rhs.iter().any(|v| v.len() != n)
        || diag.iter().chain(upper).any(|a| a.rows != n || a.cols != n)
    {
        return Err(MathError::Dimension);
    }
    let mut d = diag.to_vec();
    let mut x = rhs.to_vec();
    let mut maps = vec![Matrix::identity(n); m];
    let mut ratio = 1_f64;
    let mut positive = true;
    let stable = |a: &Matrix| -> Result<bool, MathError> {
        let (values, _) = symmetric_eigen(
            a,
            RotationControls {
                tolerance: f64::EPSILON,
                max_sweeps: 64,
            },
        )?;
        Ok(values.is_empty() || values[0] > cutoff * max_abs(&values))
    };
    let order = (0..center).chain((center + 1..m).rev());
    for i in order.clone() {
        let (j, b) = if i < center {
            (i + 1, upper[i].clone())
        } else {
            (i - 1, upper[i - 1].transpose())
        };
        let a = d[i].symmetric_part();
        positive = positive && stable(&a)?;
        let lu = Factor::new(&a, cutoff)?;
        ratio = ratio.min(lu.pivot_ratio);
        x[i] = lu.solve(&x[i])?.0;
        for k in 0..n {
            let col = b.column(k);
            let v = lu.solve(&col)?.0;
            for l in 0..n {
                maps[i][(l, k)] = v[l];
            }
            let delta = dot(&col, &x[i]);
            x[j][k] -= delta;
        }
        for k in 0..n {
            for l in 0..n {
                d[j][(k, l)] -= dot(&b.column(k), &maps[i].column(l));
            }
        }
    }
    let mid = d[center].symmetric_part();
    positive = positive && stable(&restricted(&mid, row)?)?;
    let a = Matrix::from_fn(n + 1, n + 1, |i, j| match (i == n, j == n) {
        (true, true) => 0.,
        (true, false) => row[j],
        (false, true) => row[i],
        _ => mid[(i, j)],
    });
    let lu = Factor::new(&a, cutoff)?;
    ratio = ratio.min(lu.pivot_ratio);
    x[center].push(target);
    let (mut v, _) = lu.solve(&x[center])?;
    let multiplier = v.pop().unwrap();
    x[center] = v;
    for i in order.rev() {
        let j = if i < center { i + 1 } else { i - 1 };
        let delta = maps[i].apply(&x[j]);
        for (a, b) in x[i].iter_mut().zip(delta) {
            *a -= b;
        }
    }
    let mut norm = row.iter().map(|x| x.abs()).sum::<f64>();
    let mut residual = (target - dot(row, &x[center])).abs();
    for i in 0..m {
        for k in 0..n {
            let mut r = rhs[i][k];
            let mut scale = 0.;
            let mut add = |c: f64, v: f64| {
                r = (-c).mul_add(v, r);
                scale += c.abs();
            };
            if i == center {
                add(row[k], multiplier)
            }
            for j in 0..n {
                add(diag[i][(k, j)], x[i][j]);
                if i > 0 {
                    add(upper[i - 1][(j, k)], x[i - 1][j])
                }
                if i + 1 < m {
                    add(upper[i][(k, j)], x[i + 1][j])
                }
            }
            norm = norm.max(scale);
            residual = residual.max(r.abs());
        }
    }
    let peak = |v: &[Vec<f64>]| v.iter().map(|a| max_abs(a)).fold(0., f64::max);
    let backward_error = crate::linear_error::backward_error(
        residual,
        norm,
        peak(&x).max(multiplier.abs()),
        peak(rhs).max(target.abs()),
    );
    if !backward_error.is_finite() {
        return Err(MathError::NonFinite);
    }
    Ok(ChainSolution {
        x,
        multiplier,
        min_pivot_ratio: ratio,
        backward_error,
        positive_on_constraint: positive,
    })
}
