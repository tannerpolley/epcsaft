use super::*;
use crate::layout::Condition;
pub(super) fn is_null_phase(c: &CompiledSystem, i: usize) -> bool {
    i == 0
        && matches!(
            c.condition(),
            Some(Condition::Critical { .. } | Condition::Spinodal { .. })
        )
}
pub(super) fn zero_slope_chart(c: &CompiledSystem) -> bool {
    c.phases().len() == 1
        && is_null_phase(c, 0)
        && (c.inputs().species.len() == 1
            || matches!(c.condition(), Some(Condition::Spinodal { .. })))
}
fn coupled(c: &CompiledSystem) -> bool {
    matches!(c.condition(), Some(Condition::Critical { .. }))
        && c.phases().len() == 2
        && c.phases()[0].amount == AmountKind::Free
        && c.phases()[1].amount == AmountKind::Pinned(0.)
        && c.layout().column(Coordinate::Lever(0)).is_some()
        && c.layout().section_row().is_none()
}
/// Evidence for a critical or diffusive spinodal candidate. The augmented
/// evaluator supplies its exact Jacobian and rows in the compiled chart.
#[derive(Clone, Debug)]
pub enum NullMode {
    Critical(crate::critical::CriticalRecord),
    Spinodal(Box<crate::spinodal::SpinodalRecord>),
}
impl NullMode {
    pub fn accepted(&self, density: f64) -> bool {
        match self {
            Self::Critical(r) => r.accepted(),
            Self::Spinodal(r) => r.accepted(density),
        }
    }
}
pub fn admit_null_mode(
    c: &CompiledSystem,
    at: &PhasePoint,
    augmented: &Matrix,
    raw: &[f64],
    search: Option<crate::spinodal::SpinodalSearch>,
) -> Result<NullMode> {
    use crate::{
        critical::{CriticalRecord, HelmholtzModeRecord},
        layout::Condition,
        spinodal::{HelmholtzSpectrum, SpinodalRecord},
    };
    let n = c.layout().unknown_count();
    require(
        augmented.rows() == n
            && augmented.cols() == n
            && raw.len() == n
            && at.point.len() == n
            && at.phases.len() == c.phases().len()
            && (at.phases.len() == 1 || coupled(c)),
        "augmented endpoint dimensions",
    )?;
    let offset = c
        .layout()
        .column(Coordinate::Mode(0))
        .ok_or_else(|| refusal("no null mode"))?;
    let f = &at.phases[0];
    let live;
    let feed = if c.path.is_some() {
        live = at
            .feed
            .iter()
            .map(|x| x / at.feed_total)
            .collect::<Vec<_>>();
        &live[..]
    } else {
        c.feed_composition()
    };
    let spectrum =
        HelmholtzSpectrum::from_hessian(&f.derivative, &f.composition, feed, None, controls())
            .map_err(refusal)?;
    let diagnostics = HelmholtzModeRecord::evaluate(
        &spectrum,
        &at.point[offset..offset + c.rank()],
        augmented,
        controls(),
    )
    .map_err(refusal)?;
    match c.condition() {
        Some(Condition::Critical { .. }) => Ok(NullMode::Critical(CriticalRecord {
            diagnostics,
            cubic: raw[c
                .layout()
                .row_index(RowKind::CriticalCubic, c.rank() + 1)
                .ok_or_else(|| refusal("missing critical cubic"))?],
        })),
        Some(Condition::Spinodal { .. }) => Ok(NullMode::Spinodal(Box::new(SpinodalRecord::new(
            diagnostics,
            search.ok_or_else(|| refusal("missing spinodal bracket"))?,
        )))),
        _ => Err(refusal("expected critical or spinodal declaration")),
    }
}

/// Reflection of u is an exact symmetry. Change all odd rows and their
/// multipliers together, leaving the original optimizer attempt intact.
pub(crate) fn orient_result(r: &mut EquilibriumResult, previous: Option<&[f64]>) -> Result<()> {
    let c = &r.compiled;
    if !matches!(c.condition(), Some(Condition::Critical { .. })) {
        return Ok(());
    }
    let at = r
        .state
        .as_mut()
        .ok_or_else(|| refusal("missing critical state"))?;
    let j = c.layout().column(Coordinate::Mode(0)).unwrap();
    let range = j..j + c.rank();
    let u = &mut at.point[range.clone()];
    let old = u.to_vec();
    crate::spinodal::orient_mode(u, previous).map_err(refusal)?;
    if old == u {
        return Ok(());
    }
    if let Some(NullMode::Critical(record)) = &mut r.null_mode {
        record.diagnostics.mode.copy_from_slice(u);
        record.cubic = -record.cubic;
    }
    if let Some(correction) = r.correction.get_mut(range) {
        for x in correction {
            *x = -*x;
        }
    }
    for i in c.layout().mode_rows() {
        if c.layout().rows()[i].kind == RowKind::CriticalNormalization {
            continue;
        }
        for rows in [
            &mut r.raw_residuals,
            &mut r.classified_residuals,
            &mut r.numerical_residuals,
        ] {
            rows[i] = -rows[i];
        }
        if let Some(d) = &mut r.dual {
            d.lambda[i] = -d.lambda[i];
        }
    }
    Ok(())
}
