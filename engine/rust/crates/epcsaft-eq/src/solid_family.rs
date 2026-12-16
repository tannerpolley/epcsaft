//! Affine freedom and identifiable totals on a solid incident face.
use crate::math::{FullPivLU, LuControls, MathError, Matrix};
use crate::solid_lcp::{SolidBoundaryBranch, dot};

/// Amounts in conv(vertices) + cone(rays). Vertex indices refer to the
/// side's branches in declaration order. Only totals are identifiable.
#[derive(Debug)]
pub struct SolidSolutionFamily {
    pub vertices: Vec<usize>,
    pub rays: Vec<Vec<f64>>,
    pub null_space: Vec<Vec<f64>>,
    pub invariants: Vec<Vec<f64>>,
    pub totals: Vec<f64>,
}

fn same_dual(a: &SolidBoundaryBranch, b: &SolidBoundaryBranch) -> bool {
    (0..a.dual_slopes.len())
        .all(|i| (a.dual_slopes[i] - b.dual_slopes[i]).abs() <= a.bands[i] + b.bands[i])
}

pub(crate) fn families(
    vertices: &[SolidBoundaryBranch],
    rays: &[SolidBoundaryBranch],
    lu: LuControls,
) -> Result<Vec<SolidSolutionFamily>, MathError> {
    let mut result = Vec::new();
    let mut grouped = vec![false; vertices.len()];
    for (i, base) in vertices.iter().enumerate() {
        if grouped[i] {
            continue;
        }
        let mut group = vec![i];
        for j in i + 1..vertices.len() {
            if !grouped[j] && same_dual(base, &vertices[j]) {
                grouped[j] = true;
                group.push(j);
            }
        }
        if group.len() == 1 && rays.is_empty() {
            continue;
        }
        // Vertex and ray indices share one list while testing cross terms.
        // On a Gibbs face all compatible rays leave the dual unchanged.
        // For a changing slack, a generator increasing it must never mix
        // with a generator increasing the corresponding amount.
        let offset = vertices.len();
        group.extend(offset..offset + rays.len());
        let generator = |j: usize| {
            if j < offset {
                &vertices[j]
            } else {
                &rays[j - offset]
            }
        };
        let mut faces = vec![group];
        for k in 0..base.amount_slopes.len() {
            let mut next = Vec::new();
            for face in faces {
                let zero_u = |&j: &usize| generator(j).amount_slopes[k] == 0.0;
                let zero_d =
                    |&j: &usize| generator(j).dual_slopes[k].abs() <= generator(j).bands[k];
                if face.iter().all(zero_u) || face.iter().all(zero_d) {
                    next.push(face);
                } else {
                    next.push(face.iter().copied().filter(zero_u).collect());
                    next.push(face.into_iter().filter(zero_d).collect());
                }
            }
            next.retain(|f| f.len() > 1 && f[0] < offset);
            faces = next;
        }
        faces.sort_unstable();
        faces.dedup();
        for face in &faces {
            if faces
                .iter()
                .any(|other| other.len() > face.len() && face.iter().all(|j| other.contains(j)))
            {
                continue;
            }
            let split = face.partition_point(|&j| j < offset);
            let ids = face[..split].to_vec();
            let directions = face[split..]
                .iter()
                .map(|&j| generator(j).amount_slopes.clone())
                .collect();
            result.push(SolidSolutionFamily::build(vertices, ids, directions, lu)?);
        }
    }
    Ok(result)
}

impl SolidSolutionFamily {
    fn build(
        branches: &[SolidBoundaryBranch],
        vertices: Vec<usize>,
        rays: Vec<Vec<f64>>,
        lu: LuControls,
    ) -> Result<Self, MathError> {
        let base = &branches[vertices[0]].amount_slopes;
        let mut directions: Vec<Vec<f64>> = vertices[1..]
            .iter()
            .map(|&j| {
                branches[j]
                    .amount_slopes
                    .iter()
                    .zip(base)
                    .map(|(v, b)| v - b)
                    .collect()
            })
            .collect();
        directions.extend_from_slice(&rays);
        // Equalize direction magnitudes before rank decisions. In particular
        // a tiny split and a unit recession generator may be independent.
        for v in &mut directions {
            let scale = v.iter().map(|x| x.abs()).fold(0.0, f64::max);
            if scale == 0.0 {
                return Err(MathError::Singular);
            }
            for x in v {
                *x /= scale;
            }
        }
        let a = Matrix::from_fn(base.len(), directions.len(), |i, j| directions[j][i]);
        let basis = FullPivLU::factor(&a, lu)?.image();
        let null_space = (0..basis.cols()).map(|j| basis.column(j)).collect();
        let annihilators = FullPivLU::factor(&basis.transpose(), lu)?.kernel()?;
        if basis.cols() + annihilators.cols() != base.len() {
            return Err(MathError::Singular);
        }
        let mut invariants = Vec::new();
        let mut totals = Vec::new();
        for j in 0..annihilators.cols() {
            let row = annihilators.column(j);
            let total = dot(&row, base);
            let verified = |v: &[f64], target: f64| {
                let scale =
                    target.abs() + row.iter().zip(v).map(|(a, x)| (a * x).abs()).sum::<f64>();
                scale.is_finite() && (dot(&row, v) - target).abs() <= lu.residual_tolerance * scale
            };
            if !vertices
                .iter()
                .all(|&k| verified(&branches[k].amount_slopes, total))
                || !rays.iter().all(|r| verified(r, 0.0))
            {
                return Err(MathError::Residual);
            }
            invariants.push(row);
            totals.push(total);
        }
        Ok(Self {
            vertices,
            rays,
            null_space,
            invariants,
            totals,
        })
    }
}
