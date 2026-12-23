use super::*;
use epcsaft_core::parameters::PropertyForm::*;

pub(super) struct Influence {
    pub b: Vector,
    pub matrix: Matrix,
    pub delta: Vec<Matrix>,
    pub geometric: bool,
    pub scale: f64,
    pub eigen: Vector,
}
/// Inertia of the correlation matrix, with exact rank one identified before diagonalization.
pub fn inertia(a: &Matrix) -> Result<Vector> {
    let n = a.rows();
    if n == 0 || a.cols() != n || (0..n).any(|i| a[(i, i)] != 1.) {
        return Err(Invalid("scaled influence diagonal"));
    }
    if (0..n).all(|i| a.row(i).iter().all(|x| *x == 1.)) {
        let mut e = vec![0.; n];
        e[n - 1] = n as f64;
        return Ok(e);
    }
    let (e, _) = symmetric_eigen(a, ROT)?;
    let band = PIVOT * peak(&e);
    if e[0] < -band {
        return Err(Invalid("indefinite influence matrix"));
    }
    if e[0].abs() <= band {
        if Factor::new(a, 0.)?.rank < n {
            return Err(Invalid("unsupported semidefinite influence rank"));
        }
        return Err(Invalid("unresolved influence inertia"));
    }
    Ok(e)
}
impl Influence {
    pub fn new(model: &HelmholtzModel, ids: &[usize], directions: &[Direction]) -> Result<Self> {
        let p = model.parameters();
        let rows = &p.fixed.properties.rows;
        let n = ids.len();
        let mut slots = vec![];
        let mut pairs = vec![None; n * n];
        for (i, &k) in ids.iter().enumerate() {
            let row = rows
                .iter()
                .find(|r| matches!(r.form, Geometric | ExplicitPairs) && r.components == [k])
                .ok_or(Invalid("missing component influence"))?;
            slots.push(row.offset);
            if row.form == ExplicitPairs {
                for j in 0..i {
                    let pair = rows
                        .iter()
                        .find(|r| r.form == InfluencePair && r.components == [ids[j], k])
                        .ok_or(Invalid("missing explicit influence pair"))?;
                    pairs[i * n + j] = Some(pair.offset);
                    pairs[j * n + i] = Some(pair.offset);
                }
            }
        }
        let scale = slots.iter().map(|&s| p.influence[s]).fold(0., f64::max);
        let b: Vector = slots
            .iter()
            .map(|&s| (p.influence[s] / scale).sqrt())
            .collect();
        let beta = |i: usize, j: usize| pairs[i * n + j].map_or(0., |s| p.influence_correction[s]);
        let geometric = (0..n).all(|i| (0..n).all(|j| beta(i, j) == 0.));
        let a = Matrix::from_fn(n, n, |i, j| 1. - beta(i, j));
        if !geometric && (0..n).all(|i| a.row(i).iter().all(|v| *v == 1.)) {
            return Err(Invalid("unresolved influence inertia"));
        }
        let eigen = inertia(&a)?;
        let matrix = Matrix::from_fn(n, n, |i, j| b[i] * b[j] * a[(i, j)]);
        let mut delta = vec![];
        for d in directions {
            let seed = |family, slot| {
                model
                    .active_parameters()
                    .iter()
                    .zip(&d.parameters)
                    .filter(|(a, _)| a.family == family && a.indices.contains(&slot))
                    .map(|(_, v)| v)
                    .sum::<f64>()
            };
            let dc = |i: usize| seed(ParameterFamily::Influence, slots[i]) / p.influence[slots[i]];
            let db = |i: usize, j: usize| {
                pairs[i * n + j].map_or(0., |s| seed(ParameterFamily::InfluenceCorrection, s))
            };
            if geometric && (0..n).any(|i| (0..i).any(|j| db(i, j) != 0.)) {
                return Err(Invalid("rank-changing influence direction"));
            }
            delta.push(Matrix::from_fn(n, n, |i, j| {
                matrix[(i, j)] * 0.5 * (dc(i) + dc(j)) - b[i] * b[j] * db(i, j)
            }));
        }
        Ok(Self {
            b,
            matrix,
            delta,
            geometric,
            scale,
            eigen,
        })
    }
}
