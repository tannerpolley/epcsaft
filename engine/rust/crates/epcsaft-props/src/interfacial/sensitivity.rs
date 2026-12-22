//! First variations in a fixed physical density chart. No profile differentiation.
use super::*;
#[derive(Clone, Debug)]
pub struct Direction {
    pub temperature: f64,
    pub pressure: f64,
    pub parameters: Vector,
    pub density: [f64; 2],
    pub composition: [Vector; 2],
}
impl Direction {
    pub(super) fn motion(
        &self,
        k: usize,
        end: &Endpoint,
        scale: f64,
        ids: &[usize],
    ) -> Result<Vector> {
        if self.composition[k].len() != end.composition.len()
            || self.composition[k]
                .iter()
                .enumerate()
                .any(|(i, v)| !v.is_finite() || (*v != 0. && !ids.contains(&i)))
        {
            return Err(Invalid("direction changes occupied support"));
        }
        Ok(ids
            .iter()
            .map(|&i| {
                (self.density[k] * end.composition[i] + end.density * self.composition[k][i])
                    / scale
            })
            .collect())
    }
}
pub(super) fn action(node: &Node, gradient: &[f64], c: &Influence) -> Vector {
    node.dw
        .iter()
        .zip(&c.delta)
        .map(|(dw, dc)| dw + 0.5 * quadratic(dc, gradient))
        .collect()
}
