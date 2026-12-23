#![forbid(unsafe_code)]
use crate::{Centers, Request, Row, packed, registry::Family};
use epcsaft_core::{Scalar, Taylor, identity::bitwise_equal};
use epcsaft_eq::{
    asl_record::EquilibriumAslDeclaration as Record,
    characteristic::ContinuationStop as Stop,
    compile::{CompiledModel, CompiledSystem, compile_declared},
    continuation::continue_equilibrium,
    declared::PressureOffset,
    driver::{EquilibriumResult as Solution, TopologyEvent, solve_compiled, try_solve_compiled},
    nlp::PounceBackend,
    open::{OpenCondition, RedoxTarget},
    problem::{ReactionLaw, SolvedStateActionStatus as Status, solved_state_status_name as status},
    sensitivity::{
        QualifiedState, SolvedStateActionBatch, SolvedStateActionDirection as Direction,
        SolvedStateObservable as Observable, SolvedStateObservableKind as Kind,
        solved_state_actions, solved_state_first_actions, solved_state_observable_value,
    },
    solids::SolidCalorics,
    solved_state_observable_id,
};
use epcsaft_props::{HelmholtzModel, ideal, surface::asl_record::Thermochemistry};

pub(crate) struct Equilibrium {
    record: Record,
    model: HelmholtzModel,
    anchor: Solution,
    thermal: Vec<Option<(Vec<ideal::Interval>, f64)>>,
    states: Centers<State>,
}
struct State {
    solution: Solution,
    action_refused: bool,
    rows: Vec<Outlet>,
}
pub(crate) fn observable(r: &Request<'_>, family: Family) -> Observable {
    let kind = match family {
        Family::Amount => Kind::PhaseComponentAmount,
        Family::SystemH => Kind::SystemEnthalpy,
        Family::Solid => Kind::SolidAmount,
        Family::PhaseH => Kind::PhaseEnthalpy,
        Family::SolidH => Kind::SolidEnthalpy,
        Family::TitrantAmount => Kind::TitrantAmount,
        Family::ConditionValue => Kind::ConditionValue,
        Family::PhasePressure => Kind::PhasePressure,
        Family::PhaseVolume => Kind::PhaseVolume,
        Family::ConfinedCharge => Kind::ConfinedCharge,
        Family::PotentialDifference => Kind::PotentialDifference,
        Family::Index => Kind::SolidSaturationIndex,
        _ => unreachable!(),
    };
    Observable {
        phase: r.selector,
        component: r.phase,
        ..Observable::new(kind)
    }
}

fn failure(o: Observable, cause: Status, detail: &str) -> String {
    let mut message = format!(
        "epcsaft_equilibrium:{}:{}",
        status(cause),
        solved_state_observable_id(&o)
    );
    if !detail.is_empty() {
        message.push_str(": ");
        message.push_str(detail);
    }
    message
}

/// The affine feed, active model parameters and appended physical controls
/// have different domains. Each block is compact in declaration order.
struct Controls<'a> {
    feed: &'a [f64],
    theta: &'a [f64],
    targets: &'a [f64],
    offsets: &'a [f64],
    volumes: &'a [f64],
}
impl<'a> Controls<'a> {
    fn split(r: &Record, q: &'a [f64]) -> Result<Self, String> {
        let fixed = r
            .compartments
            .iter()
            .filter(|c| matches!(c.offset, PressureOffset::Fixed(_)))
            .count();
        let n = r.map.anchor.len();
        let m = r.model.active_parameters.len();
        if q.len() != 2 + n + m + r.titrants.len() + r.compartments.len() {
            return Err("control/observable dimension mismatch".into());
        }
        let (feed, rest) = q[2..].split_at(n);
        let (theta, rest) = rest.split_at(m);
        let (targets, rest) = rest.split_at(r.titrants.len());
        let (offsets, volumes) = rest.split_at(fixed);
        Ok(Self {
            feed,
            theta,
            targets,
            offsets,
            volumes,
        })
    }
    fn at_anchor(&self, r: &Record) -> bool {
        let mut offsets = self.offsets.iter();
        let mut volumes = self.volumes.iter();
        self.targets
            .iter()
            .zip(&r.titrants)
            .all(|(v, k)| v.to_bits() == k.condition.target().to_bits())
            && r.compartments.iter().all(|c| {
                let (next, value) = match c.offset {
                    PressureOffset::Fixed(v) => (offsets.next(), v),
                    PressureOffset::Free { volume_m3, .. } => (volumes.next(), volume_m3),
                };
                next.is_some_and(|v| v.to_bits() == value.to_bits())
            })
    }
    fn apply(&self, r: &mut Record) -> Result<(), String> {
        use OpenCondition::*;
        r.feed_amounts = r.map.amounts(self.feed, false)?;
        r.map.anchor.copy_from_slice(self.feed);
        for (k, &v) in r.titrants.iter_mut().zip(self.targets) {
            let target = match &mut k.condition {
                Fugacity { target_pa, .. } | PartialPressure { target_pa, .. } => target_pa,
                PH { target, .. }
                | WaterActivity { target, .. }
                | LoadingRatio { target, .. }
                | Redox {
                    target: RedoxTarget::Pe(target) | RedoxTarget::EhV(target),
                    ..
                } => target,
            };
            *target = v;
        }
        let mut offsets = self.offsets.iter();
        let mut volumes = self.volumes.iter();
        for c in &mut r.compartments {
            match &mut c.offset {
                PressureOffset::Fixed(v) => *v = *offsets.next().unwrap(),
                PressureOffset::Free { volume_m3, .. } => *volume_m3 = *volumes.next().unwrap(),
            }
        }
        Ok(())
    }
}
fn compile(
    record: &Record,
    model: &HelmholtzModel,
    o: Observable,
    anchor: bool,
) -> Result<CompiledSystem, String> {
    let declaration = record.declaration(model).map_err(|e| {
        if anchor {
            format!("invalid anchor declaration: {e:?}")
        } else {
            failure(o, Status::OutsideInterval, &format!("{e:?}"))
        }
    })?;
    compile_declared(&CompiledModel::Helmholtz(model.clone()), &declaration)
        .map_err(|e| failure(o, Status::CentralSolveUnavailable, &format!("{e:?}")))
}
fn admit(r: &Record, s: Solution, o: Observable) -> Result<Solution, String> {
    match s.topology_event {
        TopologyEvent::Coalescence(..) => {
            return Err(failure(o, Status::NonuniqueCoalescedPhases, ""));
        }
        TopologyEvent::None => {}
        _ => {
            return Err(failure(
                o,
                Status::PhaseBoundaryNotDifferentiable,
                &s.phase_disappearance_message().unwrap_or_default(),
            ));
        }
    }
    let Some(at) = s.state.as_ref().filter(|_| s.success) else {
        return Err(failure(
            o,
            s.response_failure
                .unwrap_or(Status::CentralSolveUnavailable),
            &format!(
                "{:?}, residual={}, response rank={:?}",
                s.failure,
                s.residual_norm,
                s.response.as_ref().map(|r| r.rank)
            ),
        ));
    };
    let i = r.map.identity_component;
    if at.phases.len() != r.phases.len()
        || (at.phases.len() == 2
            && at.phases[0].composition[i] - at.phases[1].composition[i] <= r.map.minimum_gap)
        || s.active_solids.len() != r.solids.len()
    {
        return Err(failure(o, Status::PhaseBoundaryNotDifferentiable, ""));
    }
    if !r.map.candidate_solids
        && let Some(i) = s.active_solids.iter().position(|&active| !active)
    {
        let name = &r.solids[i].solid.dissolution.name;
        return Err(failure(
            o,
            Status::PhaseBoundaryNotDifferentiable,
            &format!("solid {name} is absent at the solved state"),
        ));
    }
    Ok(s)
}
fn cold(r: &Record, c: &CompiledSystem, o: Observable) -> Result<Solution, String> {
    admit(
        r,
        solve_compiled(c)
            .map_err(|e| failure(o, Status::CentralSolveUnavailable, &format!("{e:?}")))?,
        o,
    )
}

impl Equilibrium {
    pub fn prepare(raw: &str, o: Observable) -> Result<Self, String> {
        let record = Record::decode(raw)?;
        let model = record.model.build_model().map_err(|e| e.to_string())?;
        let anchor = cold(&record, &compile(&record, &model, o, true)?, o)?;
        // Reuse the model codec's validated ideal correlations for each solid.
        let mut thermal = vec![];
        for s in &record.solids {
            if s.calorics.is_empty() {
                thermal.push(None);
                continue;
            }
            let p = s
                .solid
                .dissolution
                .reference
                .and_then(|r| r.reference_pressure_pa)
                .ok_or("missing solid reference pressure")?;
            let mut m = record.model.clone();
            let mut lists = vec![vec![]; record.map.offset.len()];
            lists[0] = s.calorics.clone();
            m.calorics = Some(Thermochemistry {
                standard_pressure: p,
                component_intervals: lists,
                ..Default::default()
            });
            let built = m.build_model().map_err(|e| e.to_string())?;
            thermal.push(Some((
                built.thermochemistry().unwrap().component_intervals[0].clone(),
                p,
            )));
        }
        Ok(Self {
            record,
            model,
            anchor,
            thermal,
            states: Centers(Default::default()),
        })
    }

    pub fn evaluate(
        &mut self,
        r: &Request<'_>,
        o: Observable,
        value_only: bool,
    ) -> Result<Row, String> {
        let record = &self.record;
        let map = &record.map;
        let controls = Controls::split(record, r.q)?;
        // No two-sided derivative is required for a value at an active extent bound.
        let value_only = value_only || (r.order == 0 && !record.titrants.is_empty());
        if o.component >= map.offset.len()
            || o.phase >= outlet_count(o.kind, record)
            || (o.kind == Kind::PotentialDifference && o.phase == o.component)
        {
            return Err("control/observable dimension mismatch".into());
        }
        if !r.q.iter().all(|v| v.is_finite()) {
            return Err(failure(o, Status::Nonfinite, ""));
        }
        if r.q[..2].iter().any(|&v| v <= 0.) || controls.feed.iter().any(|&v| v < 0.) {
            return Err(failure(o, Status::OutsideInterval, ""));
        }
        let state = self.states.select(false, r.q, |previous| {
            let solution = solve(record, &self.model, &self.anchor, previous, r.q, o)?;
            Ok(State {
                solution,
                action_refused: false,
                rows: vec![],
            })
        })?;
        let mut s = state.solution.action_state();
        if !value_only && let Some(&i) = s.weak_solids.first() {
            state.action_refused = true;
            let name = &record.solids[i].solid.dissolution.name;
            return Err(failure(
                o,
                Status::PhaseBoundaryNotDifferentiable,
                &format!("weakly active solid {name}"),
            ));
        }
        for ((slot, data), solid) in s
            .solid_calorics
            .iter_mut()
            .zip(&self.thermal)
            .zip(&record.solids)
        {
            if let Some((intervals, p)) = data
                && let Some(i) = ideal::interval(intervals, r.q[0])
            {
                // Match rows::targets::solid_reference. The solid projection
                // adds pressure work from the dissolution standard to the state.
                let source = i.correlation.source_pressure;
                let mut v =
                    ideal::thermal(&i.correlation, Taylor::<f64, 3>::seed(r.q[0], 1.), source)
                        .map_err(|e| e.to_string())?;
                v.h += Taylor::from_f64(solid.solid.molar_volume_m3_per_mol * (*p - source));
                *slot = Some(SolidCalorics {
                    enthalpy: std::array::from_fn(|k| v.h.derivative(k)),
                    entropy: std::array::from_fn(|k| v.s.derivative(k)),
                });
            }
        }
        if value_only
            && state.solution.requested_tolerance_met
            && state
                .solution
                .classified_residuals
                .iter()
                .any(|v| v.abs() > epcsaft_core::numerical_policy::EQUILIBRIUM_ROW_RESIDUAL.value)
        {
            state.action_refused = true;
            return Err(failure(o, Status::DefiningEquationsNotSatisfied, ""));
        }
        let index = state
            .rows
            .iter()
            .position(|x| x.observable == o)
            .unwrap_or_else(|| {
                state.rows.extend(family_rows(o, record));
                state.rows.iter().position(|x| x.observable == o).unwrap()
            });
        let group = state.rows[index].group;
        if value_only {
            let outlet = &mut state.rows[index];
            if outlet.row.value.is_nan() {
                let v = solved_state_observable_value(&s, o).map_err(|e| format!("{e:?}"))?;
                outlet.row.value = v
                    .value
                    .filter(|x| x.is_finite())
                    .ok_or_else(|| action_failure(&s, record, o, v.status, v.diagnostic_message))?;
            }
            return outlet.row.read(0);
        }
        let rows = &mut state.rows;
        let siblings: Vec<_> = rows
            .iter()
            .filter(|x| x.group == group)
            .map(|x| x.observable)
            .collect();
        read_actions(&s, record, r, &siblings, rows, index)
            .inspect_err(|_| state.action_refused = true)
    }
}

struct Outlet {
    observable: Observable,
    group: Kind,
    qualified: bool,
    row: Row,
}
impl Outlet {
    fn new(observable: Observable) -> Self {
        Self {
            observable,
            group: match observable.kind {
                Kind::SolidAmount => Kind::PhaseComponentAmount,
                k => k,
            },
            qualified: false,
            row: Row {
                value: f64::NAN,
                ..Default::default()
            },
        }
    }
}
fn outlet_count(kind: Kind, r: &Record) -> usize {
    match kind {
        Kind::SystemEnthalpy => 1,
        Kind::TitrantAmount | Kind::ConditionValue => r.titrants.len(),
        Kind::PhaseComponentAmount
        | Kind::PhaseEnthalpy
        | Kind::PhasePressure
        | Kind::PhaseVolume => r.phases.len(),
        Kind::ConfinedCharge | Kind::PotentialDifference => r.compartments.len(),
        _ => r.solids.len(),
    }
}
fn family_rows(o: Observable, r: &Record) -> Vec<Outlet> {
    let mut rows = vec![];
    let mut add = |kind, phase, component| {
        rows.push(Outlet::new(Observable {
            phase,
            component,
            ..Observable::new(kind)
        }))
    };
    match o.kind {
        Kind::PhaseComponentAmount | Kind::SolidAmount => {
            for p in 0..r.phases.len() {
                for c in 0..r.map.offset.len() {
                    add(Kind::PhaseComponentAmount, p, c);
                }
            }
            for i in 0..r.solids.len() {
                add(Kind::SolidAmount, i, 0);
            }
        }
        // Two-phase voltage has the established second-minus-first orientation.
        Kind::PotentialDifference => add(o.kind, o.phase, o.component),
        _ => {
            for i in 0..outlet_count(o.kind, r) {
                add(o.kind, i, 0);
            }
        }
    }
    rows
}

fn action_failure(
    s: &QualifiedState<'_>,
    record: &Record,
    o: Observable,
    cause: Status,
    detail: Option<&str>,
) -> String {
    if cause == Status::MissingThermochemistry {
        for (i, solid) in record.solids.iter().enumerate() {
            if (o.kind == Kind::SystemEnthalpy || (o.kind == Kind::SolidEnthalpy && o.phase == i))
                && s.active_solids[i]
                && s.solid_calorics[i].is_none()
            {
                let name = &solid.solid.dissolution.name;
                return if solid.calorics.is_empty() {
                    failure(o, cause, &format!("solid {name} has no enthalpy record"))
                } else {
                    failure(
                        o,
                        Status::OutsideInterval,
                        &format!("record excludes temperature for solid {name}"),
                    )
                };
            }
        }
        if record.model.calorics.is_none() {
            return failure(o, cause, "reference calorics need record anchors");
        }
    }
    failure(o, cause, detail.unwrap_or_default())
}

fn read_actions(
    s: &QualifiedState<'_>,
    record: &Record,
    r: &Request<'_>,
    siblings: &[Observable],
    rows: &mut [Outlet],
    index: usize,
) -> Result<Row, String> {
    let n = r.q.len();
    let group = rows[index].group;
    let requested = rows[index].observable;
    let mut missing = vec![];
    let mut pairs = vec![];
    if r.order >= 1 {
        for (j, &live) in r.live.iter().enumerate() {
            if !live {
                continue;
            }
            if r.gradient && rows[index].row.gradient.get(j).is_none_or(|v| v.is_nan()) {
                missing.push(j);
            }
            if r.order == 2 {
                for (i, &used) in r.live[..=j].iter().enumerate() {
                    if used
                        && rows[index]
                            .row
                            .hessian
                            .get(packed(i, j))
                            .is_none_or(|v| v.is_nan())
                    {
                        pairs.push((i, j));
                    }
                }
            }
        }
    }
    if missing.is_empty() && pairs.is_empty() && !rows[index].qualified {
        missing.push(n);
    }
    // Independent first-order columns share the native factorization. A refused
    // enthalpy or SI sibling must not prevent use of a qualified outlet.
    let mut store =
        |batch: SolvedStateActionBatch, i: usize, j: Option<usize>| -> Result<(), String> {
            // Validate a whole amount column before publishing any entry.
            let usable = |v: &epcsaft_eq::sensitivity::SolvedStateActionValue| {
                v.value.zip(v.action).filter(|(a, b)| {
                    v.status == Status::Available && a.is_finite() && b.is_finite()
                })
            };
            for v in &batch.results {
                if usable(v).is_none()
                    && (v.observable == requested || group == Kind::PhaseComponentAmount)
                {
                    let cause = if v.status == Status::Available {
                        Status::Nonfinite
                    } else {
                        v.status
                    };
                    return Err(format!(
                        "{}; rank={:?}, condition={:?}, backward error={}",
                        action_failure(s, record, v.observable, cause, v.diagnostic_message),
                        batch.rank,
                        batch.condition,
                        batch.maximum_backward_error
                    ));
                }
            }
            for (outlet, v) in rows
                .iter_mut()
                .filter(|x| x.group == group)
                .zip(&batch.results)
            {
                let Some((value, action)) = usable(v) else {
                    continue;
                };
                outlet.qualified = true;
                outlet.row.value = value;
                if let Some(j) = j {
                    outlet.row.hessian.resize(packed(0, n), f64::NAN);
                    outlet.row.hessian[packed(i, j)] = action;
                } else if i < n {
                    outlet.row.gradient.resize(n, f64::NAN);
                    outlet.row.gradient[i] = action;
                }
            }
            Ok(())
        };
    if !missing.is_empty() {
        let dirs = missing
            .iter()
            .map(|&i| direction(record, n, i))
            .collect::<Result<Vec<_>, _>>()?;
        let batches = solved_state_first_actions(s, siblings, &dirs, &mut Default::default())
            .map_err(|e| format!("{e:?}"))?;
        for (i, batch) in missing.into_iter().zip(batches) {
            store(batch, i, None)?;
        }
    }
    for (i, j) in pairs {
        let dirs = [direction(record, n, i)?, direction(record, n, j)?];
        let batch = solved_state_actions(s, siblings, &dirs).map_err(|e| format!("{e:?}"))?;
        store(batch, i, Some(j))?;
    }
    rows[index].row.read(r.order)
}
fn direction(record: &Record, n: usize, i: usize) -> Result<Direction, String> {
    let mut e = vec![0.; n];
    if i < n {
        e[i] = 1.;
    }
    let d = Controls::split(record, &e)?;
    Ok(Direction {
        temperature_k: e[0],
        pressure_pa: e[1],
        feed_amounts_mol: record.map.amounts(d.feed, true)?,
        active_parameters: d.theta.to_vec(),
        condition_targets: d.targets.to_vec(),
        pressure_offsets_pa: d.offsets.to_vec(),
        phase_volumes_m3: d.volumes.to_vec(),
        ..Default::default()
    })
}
fn solve(
    r: &Record,
    base: &HelmholtzModel,
    anchor: &Solution,
    previous: &Centers<State>,
    q: &[f64],
    o: Observable,
) -> Result<Solution, String> {
    let controls = Controls::split(r, q)?;
    let theta = controls.theta;
    let theta_start = 2 + controls.feed.len();
    let theta_range = theta_start..theta_start + theta.len();
    let shifted = !bitwise_equal(theta, &base.active_parameter_values());
    let moved = q[0] != r.temperature
        || q[1] != r.pressure
        || !bitwise_equal(controls.feed, &r.map.anchor)
        || !controls.at_anchor(r);
    if !shifted && !moved && !r.map.candidate_solids {
        // Wire validation admits roundoff, but a cached central solution
        // must belong to the exact feed compiled from the callback controls.
        if r.map.amounts(controls.feed, false)? != r.feed_amounts {
            return Err("central result does not match the compiled system".into());
        }
        return Ok(anchor.clone());
    }
    let model = if shifted {
        if let Some(model) = previous
            .0
            .iter()
            .find(|(_, x, _)| bitwise_equal(&x[theta_range.clone()], theta))
            .and_then(|(_, _, s)| s.solution.compiled.model().helmholtz())
        {
            model.clone()
        } else {
            base.with_active_values(theta)
                .map_err(|e| failure(o, Status::OutsideInterval, &e.to_string()))?
        }
    } else {
        base.clone()
    };
    for solid in &r.solids {
        let spec = &solid.solid;
        if let ReactionLaw::Correlation(law) = &spec.dissolution.law
            && let Some(detail) = crate::solid_interval_error(
                q[0],
                q[1],
                law.temperature_min,
                law.temperature_max,
                spec.pressure_min_pa,
                spec.pressure_max_pa,
            )
        {
            return Err(failure(
                o,
                Status::OutsideInterval,
                &format!("solid {}: {detail}", spec.dissolution.name),
            ));
        }
    }
    let mut current = r.clone();
    current.temperature = q[0];
    current.pressure = q[1];
    controls.apply(&mut current)?;
    let target = compile(&current, &model, o, false)?;
    if r.map.warm_start {
        let distance = |s: &Solution| {
            s.compiled
                .n_feed()
                .iter()
                .zip(target.n_feed())
                .map(|(x, y)| (x - y).abs())
                .sum::<f64>()
        };
        if let Some(seed) = previous
            .0
            .iter()
            .filter(|(_, x, s)| {
                !s.action_refused
                    && s.solution.requested_tolerance_met
                    && s.solution.optimizer_outcome.is_some()
                    && bitwise_equal(&x[..2], &q[..2])
                    && bitwise_equal(&x[theta_range.clone()], theta)
            })
            .map(|(_, _, s)| &s.solution)
            .min_by(|a, b| distance(a).total_cmp(&distance(b)))
            && let Some(start) = Some(seed.warm_start()).filter(|s| s.warm.is_some())
            && let Ok(warm) =
                try_solve_compiled(&target, &start, &mut PounceBackend, &mut Default::default())
            && warm
                .attempts
                .last()
                .is_some_and(|a| a.kind == epcsaft_eq::driver::AttemptKind::Warm)
            && warm.requested_tolerance_met
            && let Ok(s) = admit(r, warm, o)
        {
            return Ok(s);
        }
    }
    let direct = match cold(r, &target, o) {
        Ok(s) => return Ok(s),
        Err(e) => e,
    };
    // The default ASL record has no continuation budget. Return the
    // direct refusal unchanged when no continuation leg can be taken.
    if !r.titrants.is_empty()
        || !r.compartments.is_empty()
        || !r.solids.is_empty()
        || (!shifted && !moved)
        || r.options.max_steps == 0
    {
        return Err(direct);
    }
    let leg = |from: &CompiledSystem, to: &CompiledSystem, parameters: &[f64], name: &str| {
        let mut path = continue_equilibrium(
            &mut PounceBackend,
            from,
            to,
            parameters,
            r.options,
            &mut Default::default(),
        )
        .map_err(|e| {
            failure(
                o,
                Status::CentralSolveUnavailable,
                &format!("{direct}; {name}: {e:?}"),
            )
        })?;
        let (cause, stop) = match path.stop {
            Stop::ReachedTarget => return path.states.pop().ok_or_else(|| direct.clone()),
            Stop::InvalidPath => (Status::DefiningEquationsNotSatisfied, "invalid_path"),
            Stop::Infeasible => (Status::DefiningEquationsNotSatisfied, "infeasible"),
            Stop::SingularJacobian => (Status::RankDeficient, "singular_jacobian"),
            Stop::BranchLost => (Status::PhaseBoundaryNotDifferentiable, "branch_lost"),
            Stop::PhaseDisappeared => (Status::PhaseBoundaryNotDifferentiable, "phase_disappeared"),
            Stop::TurningPoint => (Status::PhaseBoundaryNotDifferentiable, "turning_point"),
            Stop::PhasesCoalesced => (Status::NonuniqueCoalescedPhases, "phases_coalesced"),
            Stop::LeftDomain => (Status::OutsideInterval, "left_domain"),
            Stop::Nonfinite => (Status::Nonfinite, "nonfinite"),
            Stop::InitialFailure => (Status::CentralSolveUnavailable, "initial_failure"),
            Stop::Stalled => (Status::CentralSolveUnavailable, "stalled"),
            Stop::StepTooSmall => (Status::CentralSolveUnavailable, "step_too_small"),
            Stop::BudgetExhausted => (Status::CentralSolveUnavailable, "budget_exhausted"),
            Stop::CriticalEndpoint => (Status::CentralSolveUnavailable, "critical_endpoint"),
            Stop::SpeciesConstraint => (Status::CentralSolveUnavailable, "held_species"),
        };
        let mut detail = format!("{direct}; {name}: {stop}");
        if let Some(error) = path.failure {
            detail.push_str(&format!(": {error:?}"));
        }
        Err(failure(o, cause, &detail))
    };
    let mut s = anchor.clone();
    if shifted {
        s = leg(
            &anchor.compiled,
            &anchor.compiled,
            theta,
            "parameter continuation",
        )?;
    }
    if moved {
        s = leg(&s.compiled, &target, &[], "continuation")?;
    }
    admit(r, s, o)
}
