//! One-sided limits use the released, fixed-TP chart at a common zero.
//! An absent fluid retains its stationary distance in the released amount
//! slot. Weak solids are eliminated by the S6 owner, including entire faces.
use super::{
    QualifiedState, SolvedStateActionBatch, SolvedStateActionDirection, SolvedStateObservable,
    actions::{Center, validate},
    admission::{admit, policy_for},
    projection::Projection,
};
use crate::{
    boundary_event::{
        BoundaryActionResult, BoundaryLinearization, BoundaryStatus, SideBoundaryAction,
    },
    layout::RowKind,
    math::Matrix,
    problem::{
        self, SolvedStateActionStatus as Status, SolvedStateObservableKind as Kind, require,
    },
    rows,
    solid_lcp::{LcpControls, LcpStatus},
    solids::SolidActiveSetState,
};

#[derive(Debug)]
pub struct LimitAction {
    pub actions: SolvedStateActionBatch,
    pub tangent: Vec<f64>,
    pub shadow_distance: Option<f64>,
}
#[derive(Debug)]
pub struct BoundaryActions {
    pub status: BoundaryStatus,
    pub before: Option<LimitAction>,
    pub after: Option<LimitAction>,
}
fn invalid(e: impl std::fmt::Debug) -> problem::DeclaredError {
    problem::DeclaredError::RefusedOperation {
        operation: problem::RefusedOperation::SolvedStateAction,
        detail: format!("{e:?}"),
    }
}
fn check_chart(s: &QualifiedState<'_>) -> problem::Result<()> {
    let c = s.system;
    let a = c.inputs();
    require(
        !a.specification.temperature.is_free()
            && !a.specification.pressure.is_free()
            && a.specification.targets.is_empty()
            && c.condition().is_none()
            && a.loading.is_none()
            && a.prescribed_liquid_composition.is_none()
            && s.clamped_rows.is_empty()
            && c.conserved_traces().is_empty(),
        "boundary requires a regular fixed-TP chart",
    )
}
/// Release event pins while fixing both intensives to the solved values.
/// All remaining coordinates, including the duals, follow their identities.
fn release(
    s: &QualifiedState<'_>,
    phase: Option<usize>,
) -> problem::Result<(crate::compile::CompiledSystem, Vec<f64>)> {
    use crate::{
        declared::{DeclaredProblem, DeclaredTopology},
        layout::Coordinate,
        problem::{AmountKind, Intensive},
    };
    let c = s.system;
    let at = s.point_data()?;
    let residual = rows::evaluate_at(c, &at)?.values;
    s.gate(&at, &residual, None, phase.is_none())
        .map_err(invalid)?;
    let mut a = c.inputs().clone();
    a.specification.temperature = Intensive::Fixed(at.temperature);
    a.specification.pressure = Intensive::Fixed(at.pressure);
    let mut phases = c.phases().to_vec();
    if let Some(p) = phase {
        require(
            phases[p].amount == AmountKind::Pinned(0.),
            "phase must be pinned at zero",
        )?;
        phases[p].amount = AmountKind::Free;
    } else {
        for &i in &s.weak_solids {
            a.solids[i].amount = AmountKind::Free;
        }
    }
    let topology = DeclaredTopology::new(phases.remove(0), phases)?;
    let released =
        crate::compile::compile_declared(c.model(), &DeclaredProblem::new(topology, a)?)?;
    let point = released
        .layout()
        .columns()
        .iter()
        .map(|&co| {
            if let Some(j) = c.layout().column(co) {
                Ok(s.point[j])
            } else if matches!(co, Coordinate::Amount(_) | Coordinate::SolidAmount(_)) {
                Ok(0.)
            } else {
                Err(invalid("different boundary chart"))
            }
        })
        .collect::<problem::Result<_>>()?;
    Ok((released, point))
}

/// The endpoint may be pinned or already released at fixed TP.
/// Orient both slopes along the supplied forward coordinate.
pub fn boundary_actions(
    s: &QualifiedState<'_>,
    phase: usize,
    os: &[SolvedStateObservable],
    direction: &SolvedStateActionDirection,
) -> problem::Result<BoundaryActions> {
    if s.system
        .phases()
        .get(phase)
        .is_some_and(|p| p.amount == problem::AmountKind::Pinned(0.))
    {
        let (c, y) = release(s, Some(phase))?;
        let released = QualifiedState {
            system: &c,
            point: &y,
            ..s.clone()
        };
        return boundary_actions(&released, phase, os, direction);
    }
    check_chart(s)?;
    let controls = validate(s, os, std::slice::from_ref(direction))?;
    let at = s.point_data()?;
    admit(s.system, &at, &controls).map_err(invalid)?;
    let j = s
        .system
        .layout()
        .phases()
        .get(phase)
        .and_then(|p| p.amount)
        .ok_or_else(|| invalid("missing released phase amount"))?;
    require(s.point[j] == 0., "nonzero incipient phase amount")?;
    let side = |shadow| {
        let mut center = Center::limit(s, Some(phase), shadow).map_err(invalid)?;
        let mut actions = center.evaluate(os, &controls);
        let path = center.follow(&controls[0], 1).map_err(invalid)?;
        let tangent = path.state[1].clone();
        if shadow {
            for item in &mut actions.results {
                use Kind::*;
                if item.observable.phase == phase
                    && matches!(
                        item.observable.kind,
                        PhaseMoleFraction
                            | PhaseMolarDensity
                            | PhasePackingFraction
                            | PhasePressure
                            | PhaseResidualChemicalPotentialOverRt
                            | PhaseProperty
                            | PhaseLogActivity
                            | PhaseGibbsMolarVolume
                            | PhaseBulkRelativePermittivity
                            | AssociationSiteFraction
                            | PhaseCompressibilityFactor
                            | PhaseIsothermalCompressibility
                            | PhaseIsobaricExpansivity
                            | PhaseSpeedOfSound
                            | PhaseJouleThomsonCoefficient
                            | PhaseLogFugacityCoefficient
                    )
                {
                    item.status = Status::PhaseBoundaryNotDifferentiable;
                    item.action = None;
                    item.value = None;
                }
            }
        }
        Ok(LimitAction {
            actions,
            shadow_distance: shadow.then_some(tangent[j]),
            tangent,
        }) as problem::Result<LimitAction>
    };
    let active = side(false)?;
    let inactive = side(true)?;
    let amount = active.tangent[j];
    let distance = inactive.tangent[j];
    let status = if amount == 0. || distance == 0. {
        BoundaryStatus::GrazingEvent
    } else if amount.signum() == distance.signum() {
        BoundaryStatus::InconsistentEventSide
    } else {
        BoundaryStatus::Transverse
    };
    let (before, after) = if status != BoundaryStatus::Transverse {
        (None, None)
    } else if amount > 0. {
        (Some(inactive), Some(active))
    } else {
        (Some(active), Some(inactive))
    };
    Ok(BoundaryActions {
        status,
        before,
        after,
    })
}

#[derive(Debug)]
pub struct SolidBoundaryActions {
    /// Includes every incident branch, exchange family, and unresolved support.
    pub event: BoundaryActionResult,
    pub before: Option<LimitAction>,
    pub after: Option<LimitAction>,
}
/// Construct the regular and weak blocks directly from the defining rows.
/// The weak unknowns are n_s/N_feed, the dual is minus the natural-log affinity.
pub fn solid_boundary_actions(
    s: &QualifiedState<'_>,
    active: &SolidActiveSetState<'_>,
    os: &[SolvedStateObservable],
    direction: &SolvedStateActionDirection,
    controls: LcpControls,
) -> problem::Result<SolidBoundaryActions> {
    check_chart(s)?;
    let c = s.system;
    let ds = validate(s, os, std::slice::from_ref(direction))?;
    let at = s.point_data()?;
    admit(c, &at, &ds).map_err(invalid)?;
    let residual = rows::evaluate_at(c, &at)?.values;
    s.gate(&at, &residual, None, true).map_err(invalid)?;
    let weak = &s.weak_solids;
    let candidate = active
        .candidate()
        .ok_or_else(|| invalid("missing classified solid face"))?;
    require(
        !weak.is_empty()
            && active.present() == s.active_solids
            && candidate.rows.len() == c.solids().len()
            && candidate
                .weak
                .iter()
                .map(|w| w.solid)
                .eq(weak.iter().copied())
            && candidate.ties.is_empty(),
        "inconsistent solid face",
    )?;
    if weak.iter().any(|&i| c.solids()[i].column.is_none()) {
        let (released, point) = release(s, None)?;
        let state = QualifiedState {
            system: &released,
            point: &point,
            ..s.clone()
        };
        return solid_boundary_actions(&state, active, os, direction, controls);
    }
    let mut columns = vec![];
    let mut indices = vec![];
    let mut released = at.clone();
    for &i in weak {
        let col = c.solids()[i]
            .column
            .ok_or_else(|| invalid("weak solid amount must be released"))?;
        require(
            at.point[col] == 0.
                && !at.present[i]
                && rows::solid_affinity(c, &at, i)?.abs() <= s.requested_row,
            "invalid weak solid center",
        )?;
        columns.push(col);
        indices.push(
            c.layout()
                .rows()
                .iter()
                .position(|r| r.kind == RowKind::SolidAffinity && r.index == i)
                .ok_or_else(|| invalid("missing weak solid row"))?,
        );
        released.present[i] = true;
    }
    let n = s.point.len();
    let m = weak.len();
    let all = rows::jacobian_at(c, &released, false)?;
    let regular_cols = (0..n).filter(|j| !columns.contains(j)).collect::<Vec<_>>();
    let regular_rows = (0..n).filter(|r| !indices.contains(r)).collect::<Vec<_>>();
    let block = |rs: &[usize], js: &[usize], scale: f64| {
        Matrix::from_fn(rs.len(), js.len(), |i, j| all[rs[i] * n + js[j]] * scale)
    };
    let mut forcing =
        rows::evaluate_row_series(c, &released, &[at.point.clone(), vec![0.; n]], &ds[0])?;
    if let Some((_, e)) = forcing.unavailable.take() {
        return Err(e);
    }
    let select = |rs: &[usize]| rs.iter().map(|&r| forcing.rows[1][r]).collect::<Vec<_>>();
    let event = active
        .boundary_actions(
            weak,
            true,
            false,
            BoundaryLinearization {
                jacobian: &block(&regular_rows, &regular_cols, 1.),
                f_q_v: &select(&regular_rows),
                f_u: &block(&regular_rows, &columns, c.feed_total()),
                d_q_v: &select(&indices),
                d_w: &block(&indices, &regular_cols, 1.),
                d_u: &block(&indices, &columns, c.feed_total()),
            },
            policy_for(n - m),
            controls,
        )
        .map_err(invalid)?;
    let center = Center::solid_limit(s).map_err(invalid)?;
    // No preferred vertex on a nonunique face. Keep the LCP evidence intact.
    let project = |side: &SideBoundaryAction| -> problem::Result<Option<LimitAction>> {
        if side.incident.status != LcpStatus::Unique
            || side.incident.branches.len() != 1
            || !side.incident.families.is_empty()
        {
            return Ok(None);
        }
        let mut tangent = vec![0.; n];
        for (&j, &v) in regular_cols.iter().zip(&side.regular_slopes[0]) {
            tangent[j] = v;
        }
        let branch = &side.incident.branches[0];
        for (&j, &v) in columns.iter().zip(&branch.amount_slopes) {
            tangent[j] = v * c.feed_total();
        }
        // Use the actual incident slope for projection, with all weak rows released
        // only in the LCP. No inverse of a singular incident face is required.
        let lanes = [at.point.clone(), tangent.clone()];
        let series = center.series(&lanes, &ds[0]).map_err(invalid)?;
        let p = Projection {
            center: &center,
            rows: &series,
            control: &ds[0],
            state: &lanes,
            order: 1,
        };
        let mut actions = SolvedStateActionBatch::refused(os, 1, Status::Available);
        actions.maximum_backward_error = branch.backward_error;
        for item in &mut actions.results {
            match p.action(item.observable, &ds) {
                Ok(x) => {
                    item.value = Some(x.coefficients()[0]);
                    item.action = Some(x.coefficients()[1]);
                }
                Err(e) => item.status = e,
            }
        }
        Ok(Some(LimitAction {
            actions,
            tangent,
            shadow_distance: None,
        }))
    };
    let before = project(&event.before)?;
    let after = project(&event.after)?;
    Ok(SolidBoundaryActions {
        event,
        before,
        after,
    })
}
