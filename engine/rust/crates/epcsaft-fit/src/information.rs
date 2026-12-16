//! Conditional Fisher information in scaled optimizer coordinates.
use crate::{
    Error, Result, finite,
    linear::Matrix,
    spectral::{SpectralControls, svd},
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InformationStatus {
    EmptyData,
    NoFreeInterest,
    RankDeficient,
    FullRank,
}

#[derive(Debug, Clone)]
pub struct ProjectedInformation {
    pub interest: Vec<usize>,
    pub nuisance: Vec<usize>,
    pub scales: Vec<f64>,
    pub rank: usize,
    pub nuisance_rank: usize,
    pub rank_floor: f64,
    pub singular_values: Vec<f64>,
    pub right_vectors: Matrix,
    pub information: Matrix,
    pub status: InformationStatus,
}
pub struct ConditionalInformation {
    pub data: ProjectedInformation,
    pub tangent: ProjectedInformation,
    pub augmented: Option<ProjectedInformation>,
    pub augmented_tangent: Option<ProjectedInformation>,
}
pub struct Columns<'a> {
    pub column_scales: &'a [f64],
    pub interest: &'a [usize],
    pub nuisance: &'a [usize],
    pub scales: &'a [f64],
    pub active_bounds: &'a [usize],
}

/// Residualizing B against the retained left span of E gives the Schur
/// complement without forming or inverting the squared-condition EᵀE.
pub fn project_information(
    j: &Matrix,
    columns: &Columns<'_>,
    controls: SpectralControls,
) -> Result<ProjectedInformation> {
    let n = j.cols();
    if n == 0
        || columns.column_scales.len() != n
        || columns.interest.len() != columns.scales.len()
        || columns.interest.is_empty()
    {
        return Err(Error::Shape);
    }
    finite(j.values())?;
    if columns
        .column_scales
        .iter()
        .chain(columns.scales)
        .any(|&s| !s.is_finite() || s <= 0.0)
        || columns.active_bounds.iter().any(|&i| i >= n)
    {
        return Err(Error::InvalidInput);
    }
    let mut used = vec![false; n];
    for &i in columns.interest.iter().chain(columns.nuisance) {
        if i >= n || used[i] {
            return Err(Error::InvalidInput);
        }
        used[i] = true;
    }
    let free = |i: &usize| !columns.active_bounds.contains(i);
    let (interest, scales): (Vec<_>, Vec<_>) = columns
        .interest
        .iter()
        .copied()
        .zip(columns.scales.iter().copied())
        .filter(|(i, _)| free(i))
        .unzip();
    let nuisance: Vec<_> = columns.nuisance.iter().copied().filter(free).collect();
    let mut out = ProjectedInformation {
        interest,
        nuisance,
        scales,
        rank: 0,
        nuisance_rank: 0,
        rank_floor: 0.0,
        singular_values: Vec::new(),
        right_vectors: Matrix::zeros(0, 0),
        information: Matrix::zeros(0, 0),
        status: if j.rows() == 0 {
            InformationStatus::EmptyData
        } else {
            InformationStatus::NoFreeInterest
        },
    };
    if j.rows() == 0 || out.interest.is_empty() {
        return Ok(out);
    }
    let column = |i: usize, k: usize| j[(i, k)] / columns.column_scales[k];
    let mut b = Matrix::from_fn(j.rows(), out.interest.len(), |i, k| {
        column(i, out.interest[k]) * out.scales[k]
    });
    let mut largest = 0.0;
    if !out.nuisance.is_empty() {
        let e = Matrix::from_fn(j.rows(), out.nuisance.len(), |i, k| {
            column(i, out.nuisance[k])
        });
        let parent = Matrix::from_fn(j.rows(), b.cols() + e.cols(), |i, k| {
            if k < b.cols() {
                b[(i, k)]
            } else {
                e[(i, k - b.cols())]
            }
        });
        largest = svd(&parent, controls)?.norm();
        let eta = svd(&e, controls)?;
        out.nuisance_rank = eta.rank;
        let span = Matrix::from_fn(j.rows(), eta.rank, |i, k| eta.u[(i, k)]);
        let projection = span.product(&span.transpose().product(&b)?)?;
        for i in 0..b.rows() {
            for k in 0..b.cols() {
                b[(i, k)] -= projection[(i, k)]
            }
        }
    }
    let reduced = svd(&b, controls)?;
    out.rank_floor = controls.relative_cutoff * largest.max(reduced.norm());
    out.rank = reduced
        .singular_values
        .iter()
        .filter(|&&s| s > out.rank_floor)
        .count();
    out.singular_values = reduced.singular_values;
    out.right_vectors = reduced.v;
    out.information = b.transpose().product(&b)?;
    out.status = if out.rank == b.cols() {
        InformationStatus::FullRank
    } else {
        InformationStatus::RankDeficient
    };
    Ok(out)
}

/// Return the data and active tangent views, plus both prior-augmented
/// views when the caller supplies affine prior rows.
pub fn conditional_information(
    j: &Matrix,
    prior: Option<&Matrix>,
    columns: &Columns<'_>,
    controls: SpectralControls,
) -> Result<ConditionalInformation> {
    let views = |a: &Matrix| -> Result<_> {
        let data = project_information(
            a,
            &Columns {
                active_bounds: &[],
                ..*columns
            },
            controls,
        )?;
        let tangent = if columns.active_bounds.is_empty() {
            data.clone()
        } else {
            project_information(a, columns, controls)?
        };
        Ok((data, tangent))
    };
    let (data, tangent) = views(j)?;
    let mut result = ConditionalInformation {
        data,
        tangent,
        augmented: None,
        augmented_tangent: None,
    };
    if let Some(p) = prior {
        if p.cols() != j.cols() {
            return Err(Error::Shape);
        }
        if p.rows() > 0 {
            let joint = Matrix::from_fn(j.rows() + p.rows(), j.cols(), |i, k| {
                if i < j.rows() {
                    j[(i, k)]
                } else {
                    p[(i - j.rows(), k)]
                }
            });
            let (a, t) = views(&joint)?;
            result.augmented = Some(a);
            result.augmented_tangent = Some(t);
        }
    }
    Ok(result)
}
