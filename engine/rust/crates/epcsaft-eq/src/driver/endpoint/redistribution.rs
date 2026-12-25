//! Null directions of conserved amounts, independently of the Hessian.
use super::*;

#[derive(Clone, Debug)]
pub struct Redistribution {
    pub rank: usize,
    pub columns: Vec<Coordinate>,
    /// Physical amount displacements in column order.
    pub directions: Vec<Vec<f64>>,
    pub spectrum: Vec<f64>,
    pub projected_residuals: Vec<f64>,
    /// Relative component outside the physical constraint null space.
    pub constraint_residuals: Vec<f64>,
    lifted: Vec<Vec<f64>>,
}
impl Redistribution {
    pub(super) fn new(
        c: &CompiledSystem,
        at: &PhasePoint,
        vars: &[usize],
        scale: &[f64],
    ) -> Result<Self> {
        use Coordinate::*;
        let indices: Vec<_> = vars
            .iter()
            .enumerate()
            .filter_map(|(j, &k)| match c.layout().columns()[k] {
                Amount(_) => Some(j),
                SolidAmount(i) if at.present[i] => Some(j),
                _ => None,
            })
            .collect();
        let columns: Vec<_> = indices
            .iter()
            .map(|&j| c.layout().columns()[vars[j]])
            .collect();
        let a = Matrix::from_fn(c.rank(), columns.len(), |i, j| match columns[j] {
            Amount(p) => c
                .b()
                .row(i)
                .iter()
                .zip(&at.phases[p].composition)
                .map(|(b, x)| b * x)
                .sum(),
            SolidAmount(s) => rows::reaction::solid_balance(c, &at.point, s, i),
            _ => unreachable!(),
        });
        let svd = Svd::factor(&a, controls()).map_err(refusal)?;
        let rank = svd
            .values
            .iter()
            .filter(|&&v| v > svd.values[0] * lu_controls(&a).pivot_tolerance)
            .count();
        let directions: Vec<_> = (rank..columns.len()).map(|j| svd.v.column(j)).collect();
        let lifted = directions
            .iter()
            .map(|r| {
                let mut v = vec![0.; vars.len()];
                for (&j, &x) in indices.iter().zip(r) {
                    v[j] = x / scale[j];
                }
                v
            })
            .collect();
        Ok(Self {
            rank,
            columns,
            directions,
            lifted,
            spectrum: vec![],
            projected_residuals: vec![],
            constraint_residuals: vec![],
        })
    }
    pub(super) fn project(&mut self, z: &Matrix, rank: usize, h: &Matrix, eigen: &[f64]) {
        self.spectrum = eigen.to_vec();
        for v in &self.lifted {
            let q: Vec<f64> = (rank..z.cols())
                .map(|j| z.column(j).iter().zip(v).map(|(x, y)| x * y).sum())
                .collect();
            let normal = euclidean_norm(
                (0..rank).map(|j| z.column(j).iter().zip(v).map(|(x, y)| x * y).sum::<f64>()),
            );
            self.constraint_residuals
                .push(normal / euclidean_norm(v.iter().copied()));
            let norm = euclidean_norm(q.iter().copied());
            let residual = euclidean_norm(
                (0..h.rows()).map(|i| h.row(i).iter().zip(&q).map(|(x, y)| x * y).sum::<f64>()),
            );
            self.projected_residuals.push(residual / norm);
        }
    }
    pub(super) fn admitted(&self, band: f64) -> bool {
        let n = self.directions.len();
        n > 0
            && self.spectrum.len() >= n
            && self.constraint_residuals.len() == n
            && self
                .constraint_residuals
                .iter()
                .all(|&v| v <= policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value)
            && self.spectrum[..n].iter().all(|v| v.abs() <= band)
            && self.spectrum[n..].iter().all(|&v| v > band)
            && self.projected_residuals.len() == n
            && self.projected_residuals.iter().all(|&v| v <= band)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_in_band_eigenvalue_alone_does_not_authorize_redistribution() {
        // Equal amounts of two pure phases have one conserved total.
        // The third coordinate is a transverse fluid degree of freedom.
        let constraint = Matrix::new(1, 3, vec![1., 1., 0.]).unwrap();
        let admissible = |lift: Vec<f64>, transverse: f64| {
            let h = Matrix::from_fn(3, 3, |i, j| if i == 2 && j == 2 { transverse } else { 0. });
            let mut info = Redistribution {
                columns: vec![Coordinate::Amount(0), Coordinate::Amount(1)],
                rank: 1,
                directions: vec![vec![1., -1.]],
                lifted: vec![lift],
                spectrum: vec![],
                projected_residuals: vec![],
                constraint_residuals: vec![],
            };
            reduce(&h, &constraint, Some(&mut info)).unwrap();
            info.admitted(f64::EPSILON)
        };
        assert!(admissible(vec![1., -1., 0.], 1.));
        assert!(!admissible(vec![1., -1., 0.], 0.));
        assert!(!admissible(vec![1., -1., 0.], -1.));
        assert!(!admissible(vec![1., 0., 0.], 1.));
        assert!(!admissible(vec![0., 0., 1.], 1.));
    }
}
