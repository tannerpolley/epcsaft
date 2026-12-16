//! Local parameter uncertainty for whitened Jacobians. All nuisance columns
//! participate in the inverse before any requested prediction or chart map.
use crate::{
    Error, Result, finite,
    linear::{Matrix, cholesky, triangular_solve},
    spectral::{SpectralControls, svd},
};

#[derive(Debug)]
pub struct Covariance {
    pub matrix: Matrix,
    pub singular_values: Vec<f64>,
    pub data_rank: usize,
}

/// Compute (JᵀJ + AᵀA)⁻¹ where A contains optional whitened prior rows.
/// Rank loss refuses a covariance, even though an algebraic pseudoinverse exists.
pub fn covariance(
    j: &Matrix,
    prior: Option<&Matrix>,
    controls: SpectralControls,
) -> Result<Covariance> {
    let data = svd(j, controls)?;
    let data_rank = data.rank;
    let decomposition = if let Some(a) = prior {
        if j.cols() != a.cols() {
            return Err(Error::Shape);
        }
        svd(
            &Matrix::from_fn(j.rows() + a.rows(), j.cols(), |i, k| {
                if i < j.rows() {
                    j[(i, k)]
                } else {
                    a[(i - j.rows(), k)]
                }
            }),
            controls,
        )?
    } else {
        data
    };
    if decomposition.rank < j.cols() || j.cols() == 0 {
        return Err(Error::Singular);
    }
    let scaled = decomposition.scaled_right();
    Ok(Covariance {
        matrix: scaled.product(&scaled.transpose())?,
        singular_values: decomposition.singular_values,
        data_rank,
    })
}

/// Signed robust curvature. A negative row acting on the positive block's
/// null space rules out a positive semidefinite information matrix.
pub fn inverse_information(
    j: &Matrix,
    curvature: &[f64],
    controls: SpectralControls,
    roundoff: f64,
) -> Result<Matrix> {
    if j.rows() != curvature.len() {
        return Err(Error::Shape);
    }
    finite(curvature)?;
    finite(j.values())?;
    if !roundoff.is_finite() || roundoff <= 0.0 {
        return Err(Error::InvalidInput);
    }
    let block = |positive: bool| {
        let ids: Vec<_> = (0..j.rows())
            .filter(|&i| {
                if positive {
                    curvature[i] > 0.0
                } else {
                    curvature[i] < 0.0
                }
            })
            .collect();
        Matrix::from_fn(ids.len(), j.cols(), |i, k| {
            curvature[ids[i]].abs().sqrt() * j[(ids[i], k)]
        })
    };
    let p = svd(&block(true), controls)?;
    let n = block(false);
    if n.rows() == 0 {
        if p.rank < j.cols() || p.rank == 0 {
            return Err(Error::Singular);
        }
        let s = p.scaled_right();
        return s.product(&s.transpose());
    }
    if p.rank < j.cols() {
        let null = Matrix::from_fn(j.cols(), j.cols() - p.rank, |i, k| p.v[(i, k + p.rank)]);
        if svd(&n.product(&null)?, controls)?.norm() > roundoff * svd(&n, controls)?.norm() {
            return Err(Error::Indefinite);
        }
    }
    if p.rank == 0 {
        return Err(Error::Singular);
    }
    let s = p.scaled_right();
    let k = n.product(&s)?;
    let squared = svd(&k, controls)?.norm().powi(2);
    finite(&[squared])?;
    let margin = 1.0 - squared;
    let floor = roundoff * (p.norm() / p.singular_values[p.rank - 1]) * squared.max(1.0);
    if margin < -floor {
        return Err(Error::Indefinite);
    }
    if p.rank < j.cols() || margin <= floor {
        return Err(Error::Singular);
    }
    let gram = k.transpose().product(&k)?;
    let l = cholesky(&Matrix::from_fn(p.rank, p.rank, |i, j| {
        f64::from(i == j) - gram[(i, j)]
    }))?;
    // S L⁻ᵀ L⁻¹ Sᵀ computed as a Gram matrix.
    let mut whitened = Matrix::zeros(p.rank, p.rank);
    for i in 0..p.rank {
        let row: Vec<_> = (0..p.rank).map(|j| s[(i, j)]).collect();
        for (j, x) in triangular_solve(&l, &row, false)?.into_iter().enumerate() {
            whitened[(i, j)] = x
        }
    }
    whitened.product(&whitened.transpose())
}

/// Linear propagation M C Mᵀ, including coordinate changes and contrasts.
pub fn propagate(covariance: &Matrix, map: &Matrix) -> Result<Matrix> {
    covariance.symmetric()?;
    let mut projected = map.product(covariance)?.product(&map.transpose())?;
    // The two dot-product orders can differ by a rounding unit. Emit one
    // symmetric triangle so the result is itself a valid covariance input.
    for i in 0..projected.rows() {
        for j in 0..i {
            projected[(j, i)] = projected[(i, j)];
        }
    }
    Ok(projected)
}

/// Standard uncertainty of a linearized prediction. The caller resolves
/// known variance (unit factor) or the unpenalized residual variance.
pub fn prediction_uncertainty(
    covariance: &Matrix,
    gradient: &[f64],
    variance_factor: f64,
) -> Result<f64> {
    if !variance_factor.is_finite() || variance_factor < 0.0 {
        return Err(Error::InvalidInput);
    }
    covariance.symmetric()?;
    let variance = gradient
        .iter()
        .zip(covariance.apply(gradient)?)
        .map(|(g, v)| g * v)
        .sum::<f64>()
        * variance_factor;
    finite(&[variance])?;
    if variance < 0.0 {
        return Err(Error::Indefinite);
    }
    Ok(variance.sqrt())
}
