//! One-sided limits use the released, fixed-TP chart at a common zero.
//! An absent fluid retains its stationary distance in the released amount
//! slot. Weak solids are eliminated by the S6 owner, including entire faces.
use super::{
    QualifiedState, SolvedStateActionBatch, SolvedStateActionDirection, SolvedStateObservable,
    actions::{Center, validate_boundary},
    admission::{admit, policy_for},
    projection::Projection,
};
use crate::{
    boundary_event::{
        BoundaryActionResult, BoundaryLinearization, BoundaryStatus, SideBoundaryAction,
    },
    layout::RowKind,
    math::{FullPivLU, Matrix},
    problem::{
        self, SolvedStateActionStatus as Status, SolvedStateObservableKind as Kind, require,
    },
    rows,
    solid_lcp::{LcpControls, LcpStatus},
    solids::SolidActiveSetState,
};

#[derive(Clone, Debug)]
pub struct LimitAction {
    pub actions: SolvedStateActionBatch,
    pub tangent: Vec<f64>,
    pub shadow_distance: Option<f64>,
    /// Forward external-coordinate speed per unit physical arclength.
    pub path_rate: Option<f64>,
    pub slope_errors: Vec<f64>,
}
#[derive(Debug)]
pub struct BoundaryActions {
    pub status: BoundaryStatus,
    pub before: Option<LimitAction>,
    pub after: Option<LimitAction>,
}
fn path_rate(
    c: &crate::compile::CompiledSystem,
    at: &rows::PhasePoint,
    tangent: &[f64],
    d: &[f64],
    shadow: Option<usize>,
) -> Option<f64> {
    use crate::layout::Coordinate::*;
    let feed = c.feed_total();
    let mut length = (d[0] / at.temperature).hypot(d[1] / at.pressure);
    for v in &d[2..2 + c.n_feed().len()] {
        length = length.hypot(v / feed);
    }
    for (&coordinate, &v) in c.layout().columns().iter().zip(tangent) {
        let weighted = match coordinate {
            LogMoleFraction { phase: i, .. } | LogPacking(i) | LogDensity(i)
                if Some(i) != shadow =>
            {
                v
            }
            Amount(i) if Some(i) != shadow => v / feed,
            SolidAmount(_) => v / feed,
            _ => continue,
        };
        length = length.hypot(weighted);
    }
    (length > 0. && length.is_finite() && length.recip().is_finite()).then(|| length.recip())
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
    if c.path.is_some() {
        a.feed.kind = problem::FeedKind::Amounts;
        a.feed.solvent.clear();
        a.feed.values = at.feed.clone();
    }
    a.specification.temperature = Intensive::Fixed(at.temperature);
    a.specification.pressure = Intensive::Fixed(at.pressure);
    let mut phases = c.phases().to_vec();
    if let Some(p) = phase {
        require(
            phases
                .get(p)
                .is_some_and(|f| f.amount == AmountKind::Pinned(0.)),
            "phase must be pinned at zero",
        )?;
        phases[p].amount = AmountKind::Free;
    } else {
        for &i in &s.weak_solids {
            a.solids[i].amount = AmountKind::Free;
        }
    }
    let topology = DeclaredTopology::new(phases.remove(0), phases)?;
    let released = crate::compile::compile_declared(
        c.model(),
        &DeclaredProblem::new(topology, a)?.with_solid_calorics(c.solid_calorics().to_vec())?,
    )?;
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

fn evaluate_side(
    center: &mut Center<'_>,
    os: &[SolvedStateObservable],
    direction: &SolvedStateActionDirection,
    col: usize,
) -> problem::Result<(LimitAction, rows::RowSeries)> {
    let s = &center.state;
    let controls = validate_boundary(s, os, std::slice::from_ref(direction))?;
    admit(s.system, &center.at, &controls).map_err(invalid)?;
    let mut actions = center.evaluate(os, &controls);
    let path = center.follow(&controls[0], 1).map_err(invalid)?;
    let tangent = path.state[1].clone();
    let shadow = center.shadow.map(|v| v.0);
    if let Some(phase) = shadow {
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
    for item in &mut actions.results {
        if item.observable.kind == Kind::SolidSaturationIndex
            && center.at.present[item.observable.phase]
            && item.status == Status::Available
        {
            item.action = Some(0.);
        }
    }
    let rate = path_rate(
        center.state.system,
        &center.at,
        &tangent,
        &controls[0],
        shadow,
    );
    Ok((
        LimitAction {
            actions,
            tangent,
            shadow_distance: shadow.map(|_| path.state[1][col]),
            path_rate: rate,
            slope_errors: vec![],
        },
        path.rows,
    ))
}

#[derive(Debug)]
pub struct IndicatorAction {
    pub limit: LimitAction,
    pub value: f64,
    pub slope: f64,
    pub correction: f64,
    pub floor: f64,
    pub defect: f64,
    pub center: f64,
    pub arithmetic: f64,
}

impl IndicatorAction {
    pub fn error(&self) -> f64 {
        self.correction + self.floor + self.defect + self.center + self.arithmetic
    }
}

/// A solid switch uses the single weak amount. A fluid switch uses the named
/// phase, with its amount slot replaced by the stationary TPD when absent.
pub fn boundary_indicator(
    s: &QualifiedState<'_>,
    phase: Option<usize>,
    present: bool,
    observables: Option<&[SolvedStateObservable]>,
    direction: &SolvedStateActionDirection,
    radii: &BoundaryRadii,
    uncertainty: Option<&SolvedStateActionDirection>,
) -> problem::Result<IndicatorAction> {
    require(
        radii.coordinates.len() == s.point.len()
            && radii.controls.len() == s.system.n_feed().len() + 2,
        "boundary radius dimensions",
    )?;
    let normalize = observables.is_some();
    let os = observables.unwrap_or_default();
    let (c, point) = release(s, phase)?;
    let mut state = QualifiedState {
        system: &c,
        point: &point,
        ..s.clone()
    };
    check_chart(&state)?;
    let mut center;
    let mut si = None;
    let col;
    if let Some(p) = phase {
        col = c.layout().phases()[p]
            .amount
            .ok_or_else(|| invalid("missing released phase amount"))?;
        center = Center::limit(&state, phase, !present).map_err(invalid)?;
    } else {
        let &[k] = s.weak_solids.as_slice() else {
            return Err(invalid("expected one weak solid"));
        };
        col = c.solids()[k]
            .column
            .ok_or_else(|| invalid("missing released solid amount"))?;
        state.active_solids[k] = present;
        si = (!present).then_some(k);
        center = Center::solid_limit(&state).map_err(invalid)?;
    }
    let (mut limit, series) = evaluate_side(&mut center, os, direction, col)?;
    let t = &limit.tangent;
    let n = t.len();
    let d = direction.control(&c)?;
    let feed = c.feed_total();
    let unit = if present {
        feed
    } else if si.is_some() {
        -std::f64::consts::LN_10
    } else {
        1.
    };
    let raw = si.map_or(t[col], |k| series.solid_affinity[1][k]) / unit;
    let value = if let Some(k) = si {
        series.solid_affinity[0][k] / unit
    } else if let Some((p, _)) = center.shadow {
        let sum = c
            .layout()
            .rows()
            .iter()
            .zip(&series.rows[0])
            .filter(|(r, _)| r.phase == p && r.kind == RowKind::Chemical)
            .map(|(r, v)| center.at.phases[p].composition[r.index] * (-v).exp())
            .sum::<f64>();
        -sum.ln()
    } else {
        point[col] / unit
    };
    let speed = if normalize {
        limit
            .path_rate
            .ok_or_else(|| invalid(Status::RankDeficient))?
    } else {
        1.
    };
    let slope = raw * speed;
    let scale = super::admission::scales(&c, &center.at);
    let mut gradient = vec![0.; n];
    if let Some(k) = si {
        for (i, &a) in c.solids()[k].balance.iter().enumerate() {
            gradient[c.layout().primal_size() + i] = a / unit;
        }
    } else {
        gradient[col] = 1. / unit;
    }
    let mut inventory = 0.;
    if normalize {
        use crate::layout::Coordinate::*;
        for (i, co) in c.layout().columns().iter().enumerate() {
            let w = match *co {
                LogMoleFraction { phase: p, .. } | LogPacking(p) | LogDensity(p)
                    if center.shadow != Some((p, col)) =>
                {
                    1.
                }
                Amount(p) if center.shadow != Some((p, col)) => 1. / feed,
                SolidAmount(_) => 1. / feed,
                _ => 0.,
            };
            if matches!(co, Amount(_) | SolidAmount(_)) {
                inventory += (w * t[i]).powi(2);
            }
            gradient[i] -= raw * speed.powi(2) * w * w * t[i];
        }
        inventory += d[2..2 + c.n_feed().len()]
            .iter()
            .map(|v| (v / feed).powi(2))
            .sum::<f64>();
    }
    let gamma = |k: usize| {
        let e = k as f64 * f64::EPSILON;
        e / (1. - e)
    };
    let mut floor = (0..n)
        .map(|i| {
            gamma(n + 1)
                * center
                    .jacobian
                    .row(i)
                    .iter()
                    .zip(t)
                    .map(|(a, b)| (a * b).abs())
                    .sum::<f64>()
        })
        .collect::<Vec<_>>();
    let mut direct = 0.;
    let external_scale = |i| match i {
        0 => center.at.temperature,
        1 => center.at.pressure,
        _ => feed,
    };
    if let Some(du) = uncertainty {
        for (k, u) in du.control(&c)?.into_iter().enumerate() {
            require(u >= 0., "negative path uncertainty")?;
            if u == 0. {
                continue;
            }
            let mut axis = vec![0.; d.len()];
            axis[k] = 1.;
            let col = center
                .series(&[point.clone(), vec![0.; n]], &axis)
                .map_err(invalid)?;
            for (f, x) in floor.iter_mut().zip(&col.rows[1]) {
                *f += u * x.abs();
            }
            let metric = if normalize && k < radii.controls.len() {
                raw * speed.powi(2) * d[k] / external_scale(k).powi(2)
            } else {
                0.
            };
            direct += u * (si.map_or(0., |i| col.solid_affinity[1][i] / unit) - metric).abs();
        }
    }
    // Polarize analytic second Taylor coefficients at the common zero.
    for (k, &u) in radii.coordinates.iter().chain(&radii.controls).enumerate() {
        if u == 0. {
            continue;
        }
        let index = if k < s.point.len() {
            let co = s.system.layout().columns()[k];
            let Some(j) = c.layout().column(co) else {
                continue;
            };
            j
        } else {
            n + k - s.point.len()
        };
        let delta = if index < n {
            scale[index]
        } else {
            external_scale(index - n)
        };
        let jet = |sign: f64| {
            let mut y = t.clone();
            let mut a = d.clone();
            if index < n {
                y[index] += sign * delta;
            } else {
                a[index - n] += sign * delta;
            }
            center
                .series(&[point.clone(), y, vec![0.; n]], &a)
                .map_err(invalid)
        };
        let plus = jet(1.)?;
        let minus = jet(-1.)?;
        for ((f, a), b) in floor.iter_mut().zip(&plus.rows[2]).zip(&minus.rows[2]) {
            *f += u * ((a - b).abs() + gamma(2) * (a.abs() + b.abs())) / (2. * delta);
        }
        let mixed = si.map_or(0., |i| {
            (plus.solid_affinity[2][i] - minus.solid_affinity[2][i]) / (2. * delta * unit)
        });
        let metric = if !normalize || index < n {
            0.
        } else if index < n + 2 {
            raw * speed.powi(2) * d[index - n].powi(2) / delta.powi(3)
        } else {
            raw * speed.powi(2) * inventory / feed
        };
        let amount = if present && index >= n + 2 {
            raw / feed
        } else {
            0.
        };
        direct += u * (mixed + metric - amount).abs();
    }
    let g = Matrix::from_fn(1, n, |_, j| speed * gradient[j]);
    let error = super::linear_error(
        &center.jacobian,
        &scale,
        &series.rows[1],
        &floor,
        &g,
        policy_for(n),
    )
    .map_err(invalid)?;
    for item in &mut limit.actions.results {
        if let Some(x) = &mut item.action {
            *x *= speed;
        }
    }
    let arithmetic = gamma(if normalize { 3 * (n + d.len()) + 5 } else { 2 }) * slope.abs();
    Ok(IndicatorAction {
        limit,
        value,
        slope,
        correction: error.correction[0].abs(),
        floor: error.floor[0],
        defect: error.defect[0],
        center: speed * direct,
        arithmetic,
    })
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
    let side = |present: bool| -> problem::Result<(f64, LimitAction)> {
        let col = s
            .system
            .layout()
            .phases()
            .get(phase)
            .and_then(|p| p.amount)
            .ok_or_else(|| invalid("missing released phase amount"))?;
        let mut center = Center::limit(s, Some(phase), !present).map_err(invalid)?;
        require(s.point[col] == 0., "nonzero incipient phase amount")?;
        let (action, _) = evaluate_side(&mut center, os, direction, col)?;
        Ok((action.tangent[col], action))
    };
    let (amount, active) = side(true)?;
    let (distance, inactive) = side(false)?;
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
    pub before_vertices: Vec<LimitAction>,
    pub after_vertices: Vec<LimitAction>,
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
    let ds = validate_boundary(s, os, std::slice::from_ref(direction))?;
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
    // Project each incident vertex, including both endpoints of an exchange
    // family. The single-branch views stay absent on a nonunique face.
    let project = |side: &SideBoundaryAction, index: usize| -> problem::Result<LimitAction> {
        let mut tangent = vec![0.; n];
        for (&j, &v) in regular_cols.iter().zip(&side.regular_slopes[index]) {
            tangent[j] = v;
        }
        let branch = &side.incident.branches[index];
        for (&j, &v) in columns.iter().zip(&branch.amount_slopes) {
            tangent[j] = v * c.feed_total();
        }
        let lanes = [at.point.clone(), tangent.clone()];
        let series = center.series(&lanes, &ds[0]).map_err(invalid)?;
        let p = Projection::from_center(&center, &series, &ds[0], &lanes, 1);
        let mut actions = SolvedStateActionBatch::refused(os, 1, Status::Available);
        actions.maximum_backward_error = branch.backward_error;
        for item in &mut actions.results {
            let o = item.observable;
            match p.action(o, &ds) {
                Ok(x) => {
                    item.value = Some(x.coefficients()[0]);
                    item.action = Some(x.coefficients()[1]);
                    if let Some(i) = weak.iter().position(|&k| k == o.phase) {
                        match o.kind {
                            Kind::SolidAmount => {
                                item.action = Some(branch.amount_slopes[i] * c.feed_total())
                            }
                            Kind::SolidSaturationIndex if branch.entering.contains(&i) => {
                                item.action = Some(0.)
                            }
                            _ => (),
                        }
                    }
                }
                Err(e) => item.status = e,
            }
        }
        // The LCP acceptance bands are in dual units. Project them into
        // the moving variable on each support (amount fraction or dual).
        let reduced = Matrix::from_fn(m, m, |i, j| {
            if branch.entering.contains(&j) {
                event.reduced_matrix_m[(i, j)]
            } else {
                -f64::from(i == j)
            }
        });
        let residual = (0..m)
            .map(|i| {
                if branch.entering.contains(&i) {
                    branch.dual_slopes[i]
                } else {
                    0.
                }
            })
            .collect::<Vec<_>>();
        let slope_errors = super::linear_error(
            &reduced,
            &vec![1.; m],
            &residual,
            &branch.bands,
            &Matrix::identity(m),
            policy_for(m),
        )
        .map_err(invalid)?
        .radius;
        Ok(LimitAction {
            actions,
            path_rate: path_rate(c, &at, &tangent, &ds[0], None),
            slope_errors,
            tangent,
            shadow_distance: None,
        })
    };
    let vertices = |side: &SideBoundaryAction| {
        (0..side.incident.branches.len())
            .map(|i| project(side, i))
            .collect::<problem::Result<Vec<_>>>()
    };
    let before_vertices = vertices(&event.before)?;
    let after_vertices = vertices(&event.after)?;
    let unique = |side: &SideBoundaryAction, vertices: &[LimitAction]| {
        (side.incident.status == LcpStatus::Unique
            && vertices.len() == 1
            && side.incident.families.is_empty())
        .then(|| vertices[0].clone())
    };
    Ok(SolidBoundaryActions {
        before: unique(&event.before, &before_vertices),
        after: unique(&event.after, &after_vertices),
        before_vertices,
        after_vertices,
        event,
    })
}

pub struct BoundaryRadii {
    pub coordinates: Vec<f64>,
    pub controls: Vec<f64>,
}

/// Project the pinned defining-row errors through the independent saturation
/// equalities. Locator columns are signed physical T, P and feed motions.
pub fn boundary_radii(
    s: &QualifiedState<'_>,
    locators: &[SolvedStateActionDirection],
    thermal_path: bool,
    supplied: Option<&SolvedStateActionDirection>,
) -> Result<BoundaryRadii, &'static str> {
    s.validate().map_err(|_| "boundary_state")?;
    let c = s.system;
    let mut pinned = s.clone();
    pinned.weak_solids.clear();
    let est =
        super::equilibrium_numerical_estimates(&pinned).map_err(|_| "center_error_unavailable")?;
    let at = pinned.point_data().map_err(|_| "boundary_state")?;
    let n = at.point.len();
    let width = 2 + c.n_feed().len();
    let mut radii = vec![0.; width];
    let column = |d: &[f64]| {
        let mut control = vec![0.; rows::extended_control_width(c)];
        control[..width].copy_from_slice(d);
        let response =
            rows::evaluate_row_series(c, &at, &[at.point.clone(), vec![0.; n]], &control)
                .map_err(|_| "locator_action_unavailable")?;
        if response.unavailable.is_some() {
            return Err("locator_action_unavailable");
        }
        Ok(response)
    };
    let controls = |d: &SolvedStateActionDirection| {
        let mut a = vec![0.; width];
        a[0] = d.temperature_k;
        a[1] = d.pressure_pa;
        if !d.feed_amounts_mol.is_empty() {
            if d.feed_amounts_mol.len() != width - 2 {
                return Err("locator_feed_width");
            }
            a[2..].copy_from_slice(&d.feed_amounts_mol);
        }
        if !a.iter().all(|v| v.is_finite()) {
            return Err("invalid_locator_controls");
        }
        Ok(a)
    };
    let weak = &s.weak_solids;
    if let Some(q) = supplied {
        if !locators.is_empty() {
            return Err("invalid_solid_locator");
        }
        radii = controls(q)?;
        if radii.iter().any(|&v| v < 0.) {
            return Err("invalid_locator_controls");
        }
    }
    if weak.is_empty() || supplied.is_some() {
        let mut coordinates = est.coordinates.radius;
        if supplied.is_some() {
            let mut floor = est.row_floor;
            for (i, &u) in radii.iter().enumerate() {
                if u == 0.
                    || (i == 0 && c.inputs().specification.temperature.is_free())
                    || (i == 1 && c.inputs().specification.pressure.is_free())
                {
                    continue;
                }
                let mut axis = vec![0.; width];
                axis[i] = 1.;
                let col = column(&axis)?;
                for (f, v) in floor.iter_mut().zip(&col.rows[1]) {
                    *f += u * v.abs();
                }
            }
            coordinates = super::linear_error(
                &est.jacobian,
                &est.physical_scale,
                &est.residual,
                &floor,
                &Matrix::identity(n),
                policy_for(n),
            )
            .map_err(|_| "center_error_unavailable")?
            .radius;
        }
        for (i, coord) in [
            crate::layout::Coordinate::Temperature,
            crate::layout::Coordinate::Pressure,
        ]
        .into_iter()
        .enumerate()
        {
            if let Some(j) = c.layout().column(coord) {
                radii[i] = radii[i].max(coordinates[j]);
            }
        }
        return Ok(BoundaryRadii {
            coordinates,
            controls: radii,
        });
    }
    let mut independent = vec![0];
    let base = c.layout().primal_size();
    if weak.len() > 1 {
        let thermal = thermal_path
            || locators.iter().any(|d| d.temperature_k != 0.)
            || c.solids().iter().all(|s| s.log_k_slope.is_some());
        let z = &c.inputs().species;
        let pivot = z.iter().position(|s| s.charge != 0);
        let mut events = Matrix::from_fn(width, weak.len(), |_, _| 0.);
        let factor = super::EquilibratedFactor::new(&est.jacobian, policy_for(n))
            .map_err(|_| "singular_jacobian")?;
        for k in usize::from(!thermal)..width {
            let mut d = vec![0.; width];
            d[k] = match k {
                0 => at.temperature,
                1 => at.pressure,
                _ => c.feed_total(),
            };
            if k >= 2
                && let Some(p) = pivot
            {
                d[2 + p] -= d[k] * f64::from(z[k - 2].charge) / f64::from(z[p].charge);
            }
            let col = column(&d)?;
            let tangent = factor
                .tangent(&col.rows[1])
                .map_err(|_| "locator_action_unavailable")?;
            for (i, &id) in weak.iter().enumerate() {
                events[(k, i)] = col.solid_affinity[1][id]
                    + crate::solid_lcp::dot(&c.solids()[id].balance, &tangent.value[base..]);
            }
        }
        let lu = FullPivLU::factor(&events, policy_for(weak.len()).lu)
            .map_err(|_| "locator_action_unavailable")?;
        independent = lu.column_permutation()[..lu.rank()].to_vec();
    }
    let m = independent.len();
    if m == 0 || locators.len() != m {
        return Err("missing_independent_solid_locators");
    }
    let mut j = Matrix::from_fn(n + m, n + m, |i, k| {
        if i < n && k < n {
            est.jacobian[(i, k)]
        } else {
            0.
        }
    });
    let mut scale = est.physical_scale;
    let mut residual = est.residual;
    let mut floor = est.row_floor;
    let mut directions = vec![];
    for (i, q) in locators.iter().enumerate() {
        let d = controls(q)?;
        let full = q.control(c).map_err(|_| "invalid_solid_locator")?;
        admit(c, &at, &[full]).map_err(|_| "invalid_solid_locator")?;
        let rate = (d[0] / at.temperature)
            .abs()
            .max((d[1] / at.pressure).abs())
            .max(super::norm(&d[2..]) / c.feed_total());
        if rate <= 0. || !rate.recip().is_finite() {
            return Err("invalid_solid_locator");
        }
        scale.push(rate.recip());
        let col = column(&d)?;
        for k in 0..n {
            j[(k, n + i)] = col.rows[1][k];
        }
        for (k, &p) in independent.iter().enumerate() {
            j[(n + k, n + i)] = col.solid_affinity[1][weak[p]];
        }
        let id = weak[independent[i]];
        for (k, &x) in c.solids()[id].balance.iter().enumerate() {
            j[(n + i, base + k)] = x;
        }
        residual.push(rows::solid_affinity(c, &at, id).map_err(|_| "boundary_state")?);
        directions.push(d);
    }
    let mut flat = vec![];
    for i in 0..n + m {
        flat.extend_from_slice(j.row(i));
    }
    let mut terms = vec![0.; n + m];
    for (i, &p) in independent.iter().enumerate() {
        let id = weak[p];
        terms[n + i] = rows::solid_gibbs(c, &at, id)
            .map_err(|_| "boundary_state")?
            .abs()
            + c.solids()[id]
                .balance
                .iter()
                .zip(&s.point[base..])
                .map(|(a, b)| (a * b).abs())
                .sum::<f64>();
    }
    let mut bordered = vec![0.; n + m];
    epcsaft_core::linear_error::canonical_row_floor(
        &flat,
        &scale,
        &terms,
        &vec![0.; n + m],
        &mut bordered,
    )
    .map_err(|_| "center_error_unavailable")?;
    floor.resize(n + m, 0.);
    for (value, b) in floor.iter_mut().zip(bordered) {
        *value = value.max(b);
    }
    let error = super::linear_error(
        &j,
        &scale,
        &residual,
        &floor,
        &Matrix::identity(n + m),
        policy_for(n + m),
    )
    .map_err(|e| match e {
        super::SensitivityError::RankDeficient { .. } => "singular_locator",
        _ => "center_error_unavailable",
    })?;
    for (i, d) in directions.iter().enumerate() {
        for (u, x) in radii.iter_mut().zip(d) {
            *u += x.abs() * error.radius[n + i];
        }
    }
    Ok(BoundaryRadii {
        coordinates: error.radius[..n].to_vec(),
        controls: radii,
    })
}
