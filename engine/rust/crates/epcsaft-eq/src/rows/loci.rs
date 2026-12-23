use super::*;
// Equal vapor and combined liquid compositions. The retained total
// balance sets the scale of both free liquid amounts.
pub(super) fn heterogeneous<S: Lanes<Real = f64>>(g: &Geometry<S>, i: usize) -> S {
    let [a, b, v] = g.phases.as_slice() else {
        unreachable!()
    };
    v.x[i].log() - ((a.amount * a.x[i] + b.amount * b.x[i]) / (a.amount + b.amount)).log()
}
pub(super) fn mode_block<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    at: &PhasePoint,
    y: &[S],
    result: &mut Kernel<S>,
) -> Result<()> {
    use crate::critical::Series;
    use crate::spinodal::{ModeKind, ModePath};

    let kind = match c.condition() {
        Some(Condition::Critical { .. }) => ModeKind::Critical,
        Some(Condition::Spinodal { .. }) => ModeKind::Spinodal,
        _ => return Ok(()),
    };
    let model = c.model().helmholtz().ok_or_else(|| invalid("mode model"))?;
    let g = result.geometry.as_ref().unwrap();
    let f = &g.phases[0];
    let start = c
        .layout()
        .column(Coordinate::Mode(0))
        .ok_or_else(|| invalid("mode columns"))?;
    let h = &at.phases[0].derivative;
    let mixed = S::DEGREE == 2 && S::degree(2) == 1;
    // Polarize labelled directions a,b via the ordinary paths
    // (a ± b, ± D_ab). Half their quadratic difference is the mixed lane.
    let coefficient = |sign: f64| -> Result<Vec<f64>> {
        let lift = |v: S| {
            if mixed {
                Series::from_coefficients([v.center(), v.get(1) + sign * v.get(2), sign * v.get(3)])
            } else {
                Series::from_coefficients(std::array::from_fn(|j| {
                    if j < S::COUNT { v.get(j) } else { 0. }
                }))
            }
        };
        let path = ModePath {
            temperature: lift(g.t),
            volume: lift(f.v),
            x: f.x.iter().copied().map(lift).collect(),
            mode: y[start..start + f.x.len()]
                .iter()
                .copied()
                .map(lift)
                .collect(),
            feed: g.feed.iter().map(|&a| lift(a / g.total)).collect(),
            parameters: g
                .theta
                .iter()
                .map(|&a| lift(a - S::from_f64(a.center())))
                .collect(),
        };
        let rows = if h.hessian.is_empty() {
            path.series(model, kind, S::DEGREE)
        } else {
            path.series_at(model, kind, S::DEGREE, h)
        }
        .map_err(invalid)?;
        rows.coefficients
            .into_iter()
            .nth(S::DEGREE)
            .ok_or_else(|| unavailable(format!("{:?}: {:?}", rows.status, rows.failure)))
    };
    let mut values = coefficient(1.)?;
    if mixed {
        for (v, w) in values.iter_mut().zip(coefficient(-1.)?) {
            *v = (*v - w) * 0.5;
        }
    }
    let block = c.layout().mode_rows();
    require(block.len() == values.len(), "mode block width")?;
    for (row, v) in result.rows[block].iter_mut().zip(values) {
        row.set(S::COUNT - 1, v);
    }
    Ok(())
}
