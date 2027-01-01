//! Evaluate the prescribed liquid in the same scalar algebra as the phase rows.
use super::*;

pub(super) fn fraction<S: Scalar>(c: &CompiledSystem, y: &[S], i: usize) -> S {
    let base = S::from_f64(c.inputs().prescribed_liquid_composition.as_ref().unwrap()[i]);
    match &c.path {
        None => base,
        Some(path) if path.levers.is_empty() => base,
        Some(path) => {
            base + y[c.layout().column(Coordinate::Lever(0)).unwrap()]
                * S::from_f64(path.levers[0].direction[i])
        }
    }
}

pub(crate) fn prescribed(c: &CompiledSystem, y: &[f64]) -> Option<Vec<f64>> {
    let x = c.inputs().prescribed_liquid_composition.as_ref()?;
    Some((0..x.len()).map(|i| fraction(c, y, i)).collect())
}
