#![forbid(unsafe_code)]
use crate::{Centers, Request, Row, packed, registry::Family};
use epcsaft_core::{Taylor, identity::bitwise_equal};
use epcsaft_eq::{
    AslFeedMap, EquilibriumAslRecord as Record,
    characteristic::ContinuationStop as Stop,
    compile::{CompiledModel, CompiledSystem, compile_declared},
    continuation::continue_equilibrium,
    driver::{EquilibriumResult as Solution, TopologyEvent, solve_compiled, try_solve_compiled},
    nlp::PounceBackend,
    problem::{Intensive, SolvedStateActionStatus as Status, solved_state_status_name as status},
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
fn compile(
    record: &Record,
    model: &HelmholtzModel,
    q: Option<&[f64]>,
) -> Result<CompiledSystem, String> {
    let mut declaration = record.declaration(model).map_err(|e| format!("{e:?}"))?;
    if let Some(q) = q {
        let mut inputs = declaration.inputs().clone();
        inputs.specification.temperature = Intensive::Fixed(q[0]);
        inputs.specification.pressure = Intensive::Fixed(q[1]);
        inputs.feed.values = record
            .map
            .amounts(&q[2..2 + record.map.anchor.len()], false)?;
        if inputs.feed.values.iter().any(|x| !x.is_finite() || *x < 0.) {
            return Err("outside_interval".into());
        }
        declaration =
            epcsaft_eq::declared::DeclaredProblem::new(declaration.topology().clone(), inputs)
                .map_err(|e| format!("outside_interval:{e:?}"))?;
    }
    compile_declared(&CompiledModel::Helmholtz(model.clone()), &declaration)
        .map_err(|e| format!("{e:?}"))
}
fn admit(r: &Record, s: Solution) -> Result<Solution, String> {
    match s.topology_event {
        TopologyEvent::Coalescence(..) => {
            return Err(status(Status::NonuniqueCoalescedPhases).into());
        }
        TopologyEvent::None => {}
        _ => return Err(status(Status::PhaseBoundaryNotDifferentiable).into()),
    }
    let Some(at) = s.state.as_ref().filter(|_| s.success) else {
        return Err(format!(
            "central_solve_unavailable:{:?}, residual={}",
            s.failure, s.residual_norm
        ));
    };
    let i = r.map.identity_component;
    if at.phases.len() != r.phases.len()
        || (at.phases.len() == 2
            && at.phases[0].composition[i] - at.phases[1].composition[i] <= r.map.minimum_gap)
        || s.active_solids.len() != r.solids.len()
        || (!r.map.candidate_solids && s.active_solids.contains(&false))
    {
        return Err(status(Status::PhaseBoundaryNotDifferentiable).into());
    }
    Ok(s)
}
fn cold(r: &Record, c: &CompiledSystem) -> Result<Solution, String> {
    admit(
        r,
        solve_compiled(c).map_err(|e| format!("central_solve_unavailable:{e:?}"))?,
    )
}

impl Equilibrium {
    pub fn prepare(raw: &str) -> Result<Self, String> {
        let record = Record::decode(raw)?;
        let model = record.model.build_model().map_err(|e| e.to_string())?;
        let anchor = cold(&record, &compile(&record, &model, None)?)
            .map_err(|e| format!("epcsaft_equilibrium:{e}:anchor"))?;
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
        family: Family,
        value_only: bool,
    ) -> Result<Row, String> {
        let record = &self.record;
        let map = &record.map;
        let kind = match family {
            Family::Amount => Kind::PhaseComponentAmount,
            Family::SystemH => Kind::SystemEnthalpy,
            Family::Solid => Kind::SolidAmount,
            Family::PhaseH => Kind::PhaseEnthalpy,
            Family::SolidH => Kind::SolidEnthalpy,
            Family::Index => Kind::SolidSaturationIndex,
            _ => unreachable!(),
        };
        let o = Observable {
            phase: r.selector,
            component: r.phase,
            ..Observable::new(kind)
        };
        let end = 2 + map.anchor.len();
        if r.q.len() != end + self.model.active_parameters().len()
            || o.component >= map.offset.len()
            || o.phase
                >= match family {
                    Family::SystemH => 1,
                    Family::Amount | Family::PhaseH => record.phases.len(),
                    _ => record.solids.len(),
                }
        {
            return Err("control/observable dimension mismatch".into());
        }
        let error =
            |e: String| format!("epcsaft_equilibrium:{e}:{}", solved_state_observable_id(&o));
        if !r.q.iter().all(|v| v.is_finite()) {
            return Err(error("nonfinite".into()));
        }
        if r.q[..2].iter().any(|&v| v <= 0.) || r.q[2..end].iter().any(|&v| v < 0.) {
            return Err(error("outside_interval".into()));
        }
        let state = self
            .states
            .select(false, r.q, |previous| {
                let solution = solve(record, &self.model, &self.anchor, previous, r.q)?;
                Ok(State {
                    solution,
                    action_refused: false,
                    rows: vec![],
                })
            })
            .map_err(error)?;
        let mut s = state.solution.action_state();
        if !value_only && !s.weak_solids.is_empty() {
            state.action_refused = true;
            return Err(error(status(Status::PhaseBoundaryNotDifferentiable).into()));
        }
        for (slot, data) in s.solid_calorics.iter_mut().zip(&self.thermal) {
            if let Some((intervals, p)) = data
                && let Some(i) = ideal::interval(intervals, r.q[0])
            {
                let v = ideal::thermal(&i.correlation, Taylor::<f64, 3>::seed(r.q[0], 1.), *p)
                    .map_err(|e| error(e.to_string()))?;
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
            return Err(error(status(Status::DefiningEquationsNotSatisfied).into()));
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
                let v =
                    solved_state_observable_value(&s, o).map_err(|e| error(format!("{e:?}")))?;
                outlet.row.value = v
                    .value
                    .filter(|x| x.is_finite())
                    .ok_or_else(|| error(status(v.status).into()))?;
            }
            return outlet.row.read(0);
        }
        let rows = &mut state.rows;
        let siblings: Vec<_> = rows
            .iter()
            .filter(|x| x.group == group)
            .map(|x| x.observable)
            .collect();
        read_actions(&s, map, r, &siblings, rows, index)
            .inspect_err(|_| state.action_refused = true)
            .map_err(error)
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
        Kind::SystemEnthalpy => add(o.kind, 0, 0),
        Kind::PhaseEnthalpy => {
            for p in 0..r.phases.len() {
                add(o.kind, p, 0);
            }
        }
        _ => {
            for i in 0..r.solids.len() {
                add(o.kind, i, 0);
            }
        }
    }
    rows
}

fn read_actions(
    s: &QualifiedState<'_>,
    map: &AslFeedMap,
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
                        "{}:{}:rank={:?}, condition={:?}, backward error={}",
                        status(cause),
                        solved_state_observable_id(&v.observable),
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
            .map(|&i| direction(map, n, i))
            .collect::<Result<Vec<_>, _>>()?;
        let batches = solved_state_first_actions(s, siblings, &dirs, &mut Default::default())
            .map_err(|e| format!("{e:?}"))?;
        for (i, batch) in missing.into_iter().zip(batches) {
            store(batch, i, None)?;
        }
    }
    for (i, j) in pairs {
        let dirs = [direction(map, n, i)?, direction(map, n, j)?];
        let batch = solved_state_actions(s, siblings, &dirs).map_err(|e| format!("{e:?}"))?;
        store(batch, i, Some(j))?;
    }
    rows[index].row.read(r.order)
}
fn direction(map: &AslFeedMap, n: usize, i: usize) -> Result<Direction, String> {
    let mut e = vec![0.; n];
    if i < n {
        e[i] = 1.;
    }
    let end = 2 + map.anchor.len();
    Ok(Direction {
        temperature_k: e[0],
        pressure_pa: e[1],
        feed_amounts_mol: map.amounts(&e[2..end], true)?,
        active_parameters: e[end..].to_vec(),
        ..Default::default()
    })
}
fn solve(
    r: &Record,
    base: &HelmholtzModel,
    anchor: &Solution,
    previous: &Centers<State>,
    q: &[f64],
) -> Result<Solution, String> {
    let end = 2 + r.map.anchor.len();
    let theta = &q[end..];
    let shifted = !bitwise_equal(theta, &base.active_parameter_values());
    let moved =
        q[0] != r.temperature || q[1] != r.pressure || !bitwise_equal(&q[2..end], &r.map.anchor);
    if !shifted && !moved && !r.map.candidate_solids {
        return Ok(anchor.clone());
    }
    let model = if shifted {
        if let Some(model) = previous
            .0
            .iter()
            .find(|(_, x, _)| bitwise_equal(&x[end..], theta))
            .and_then(|(_, _, s)| s.solution.compiled.model().helmholtz())
        {
            model.clone()
        } else {
            base.with_active_values(theta)
                .map_err(|e| format!("outside_interval:{e}"))?
        }
    } else {
        base.clone()
    };
    let target = compile(r, &model, Some(q))?;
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
                    && bitwise_equal(&x[end..], theta)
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
            && let Ok(s) = admit(r, warm)
        {
            return Ok(s);
        }
    }
    let direct = match cold(r, &target) {
        Ok(s) => return Ok(s),
        Err(e) => e,
    };
    if !r.solids.is_empty() || (!shifted && !moved) {
        return Err(direct);
    }
    let leg = |from: &CompiledSystem, to: &CompiledSystem, parameters: &[f64]| {
        let mut path = continue_equilibrium(
            &mut PounceBackend,
            from,
            to,
            parameters,
            r.options,
            &mut Default::default(),
        )
        .map_err(|e| format!("central_solve_unavailable:{direct}:{e:?}"))?;
        let cause = match path.stop {
            Stop::ReachedTarget => return path.states.pop().ok_or_else(|| direct.clone()),
            Stop::InvalidPath | Stop::Infeasible => Status::DefiningEquationsNotSatisfied,
            Stop::SingularJacobian => Status::RankDeficient,
            Stop::BranchLost | Stop::PhaseDisappeared | Stop::TurningPoint => {
                Status::PhaseBoundaryNotDifferentiable
            }
            Stop::PhasesCoalesced => Status::NonuniqueCoalescedPhases,
            Stop::LeftDomain => Status::OutsideInterval,
            Stop::Nonfinite => Status::Nonfinite,
            _ => Status::CentralSolveUnavailable,
        };
        Err(format!(
            "{}:{direct}:{:?}:{:?}",
            status(cause),
            path.stop,
            path.failure
        ))
    };
    let mut s = anchor.clone();
    if shifted {
        s = leg(&anchor.compiled, &anchor.compiled, theta)?;
    }
    if moved {
        s = leg(&s.compiled, &target, &[])?;
    }
    admit(r, s)
}
