//! Active faces in optimizer coordinates.
use crate::{Error, Result, finite};

#[derive(Debug, Clone)]
pub struct BoxChart {
    lower: Vec<f64>,
    upper: Vec<f64>,
    active_distance: f64,
}
impl BoxChart {
    /// Infinite endpoints allow one-sided or unconstrained coordinates.
    pub fn new(lower: Vec<f64>, upper: Vec<f64>, active_distance: f64) -> Result<Self> {
        if lower.len() != upper.len() {
            return Err(Error::Shape);
        }
        if !active_distance.is_finite()
            || active_distance <= 0.0
            || lower.iter().zip(&upper).any(|(&l, &u)| {
                l.is_nan() || u.is_nan() || l > u || l == f64::INFINITY || u == f64::NEG_INFINITY
            })
        {
            return Err(Error::InvalidInput);
        }
        Ok(Self {
            lower,
            upper,
            active_distance,
        })
    }
    pub fn validate(&self, x: &[f64]) -> Result<()> {
        if x.len() != self.lower.len() {
            return Err(Error::Shape);
        }
        finite(x)?;
        if x.iter()
            .enumerate()
            .any(|(i, &v)| v < self.lower[i] || v > self.upper[i])
        {
            return Err(Error::InvalidInput);
        }
        Ok(())
    }
    pub(crate) fn pinned(&self, x: &[f64], g: &[f64]) -> Vec<bool> {
        (0..x.len())
            .map(|i| {
                self.lower[i] == self.upper[i]
                    || (x[i] - self.lower[i] < self.active_distance && g[i] > 0.0)
                    || (self.upper[i] - x[i] < self.active_distance && g[i] < 0.0)
            })
            .collect()
    }
    pub(crate) fn contact(&self, x: &[f64], y: &[f64]) -> bool {
        (0..x.len()).any(|i| x[i] != y[i] && (y[i] == self.lower[i] || y[i] == self.upper[i]))
    }
    pub(crate) fn projected_norm(&self, x: &[f64], g: &[f64]) -> f64 {
        (0..x.len())
            .map(|i| g[i].clamp(x[i] - self.upper[i], x[i] - self.lower[i]).abs())
            .fold(0.0, f64::max)
    }
    /// Full tangent vector, with zeros in fixed or pinned coordinates.
    pub fn plus(&self, x: &[f64], delta: &[f64]) -> Result<Vec<f64>> {
        self.validate(x)?;
        if delta.len() != x.len() {
            return Err(Error::Shape);
        }
        finite(delta)?;
        let mut alpha = 1.0;
        let mut limit = None;
        for (i, &d) in delta.iter().enumerate() {
            let bound = if d < 0.0 {
                self.lower[i]
            } else {
                self.upper[i]
            };
            let gap = bound - x[i];
            if gap.abs() >= self.active_distance && (x[i] + d - bound) * d > 0.0 && gap / d < alpha
            {
                alpha = gap / d;
                limit = Some((i, bound));
            }
        }
        let mut trial: Vec<_> = (0..x.len())
            .map(|i| (x[i] + alpha * delta[i]).clamp(self.lower[i], self.upper[i]))
            .collect();
        if let Some((i, bound)) = limit {
            trial[i] = bound
        }
        finite(&trial)?;
        Ok(trial)
    }
}
