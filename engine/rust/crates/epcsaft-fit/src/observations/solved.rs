//! One equilibrium endpoint, with scalar projections shared by values and actions.
use super::*;
use epcsaft_core::{
    convergence::{Stop, WorkLimit, refusal as evidence},
    physical_constants::{GAS_CONSTANT_J_PER_MOL_K as R, MOLAR_CHARGE_C_PER_MOL as F},
};
use epcsaft_eq::{
    declared::{
        self as eq, AmountKind, CompiledModel, PhaseKind, SolvedStateActionDirection as Direction,
        SolvedStateActionStatus as Action, SolvedStateActionValue as Value,
        SolvedStateObservable as Observable, SolvedStateObservableKind as Kind, TargetKind,
    },
    nlp::PounceBackend,
};
use epcsaft_props::actions::{ParameterActionDirection, PressureActionDirection};

fn calibration(
    r: &Observation,
    laws: &CalibrationLaws,
    t: f64,
) -> Outcome<epcsaft_props::ReactionProperties> {
    let c = laws.get(&r.reaction).ok_or(Status::InadmissibleTrial)?;
    epcsaft_props::evaluate_reaction_properties(
        &epcsaft_props::ReactionLogPolynomial {
            a: c.a,
            b: c.b,
            c: c.c,
            d: c.d,
            e: c.e,
            f: c.f,
            reference_temperature: c.reference_temperature,
            temperature_min: c.temperature_min,
            temperature_max: c.temperature_max,
            standard_state_id: c.standard_state_id.clone(),
        },
        t,
    )
    .map_err(|_| Status::ThermochemistryUnavailable)
}
pub(super) fn validate(r: &Observation, m: &HelmholtzModel, laws: &CalibrationLaws) -> Outcome<()> {
    let p = problem(r)?;
    let a = p.inputs();
    let phases = p.topology().phases();
    let s = &a.specification;
    let fixed = !s.temperature.is_free() && !s.pressure.is_free();
    let params = &m.parameters().fixed;
    require(a.species.len() == m.parameters().component_count())?;
    match r.kind {
        LogLinear | CellPotential => {
            let cell = r.kind == CellPotential;
            if cell {
                require(
                    positive(r.electron_count)
                        && r.form == ResidualForm::Difference
                        && r.phase == 0
                        && fixed
                        && phases.len() == 1
                        && phases[0].kind == PhaseKind::Liquid,
                )?;
                calibration(r, laws, s.temperature.seed().unwrap())?;
            }
            let (mut charge, mut magnitude) = (0., 0.);
            for (w, term) in &r.log_terms {
                require(
                    w.is_finite()
                        && *w != 0.
                        && term.log_terms.is_empty()
                        && spec(term.kind).owner == ObservationOwner::Solved
                        && problem(term)? == p,
                )?;
                validate_declaration_with(term, m, laws)?;
                if cell {
                    require(
                        matches!(term.kind, PhaseSoluteActivity | PhaseSolventActivity)
                            && !term.negative_log10,
                    )?;
                    let z = w * f64::from(params.charge_number[term.species[0]]);
                    charge += z;
                    magnitude += z.abs();
                }
            }
            const CHARGE_ROUNDOFF: f64 = 8. * f64::EPSILON;
            return require(magnitude.is_finite() && charge.abs() <= CHARGE_ROUNDOFF * magnitude);
        }
        SolidAmount | SolidSaturationIndex => {
            let solid = a.solids.get(r.phase).ok_or(Status::InadmissibleTrial)?;
            return require(if r.kind == SolidAmount {
                solid.amount == AmountKind::Free
            } else {
                solid.amount == AmountKind::Pinned(0.) && !s.temperature.is_free()
            });
        }
        EquilibriumIsobaricHeatCapacity => {
            return require(
                !s.pressure.is_free()
                    && (fixed && s.targets.is_empty()
                        || s.temperature.is_free()
                            && matches!(s.targets.as_slice(), [(TargetKind::Enthalpy, _)])),
            );
        }
        _ => (),
    }
    let phase = phases.get(r.phase).ok_or(Status::InadmissibleTrial)?;
    let check = |i: usize, ids: &[usize]| {
        require(
            !ids.is_empty()
                && phases.get(i).is_some_and(|ph| {
                    ids.iter()
                        .enumerate()
                        .all(|(j, k)| ph.support.contains(k) && !ids[..j].contains(k))
                }),
        )
    };
    if spec(r.kind).requires_species {
        check(r.phase, &r.species)?;
    }
    match r.kind {
        PhaseAmountRatio => check(r.denominator_phase, &r.denominator_species),
        PhaseBulkRelativePermittivity => require(params.permittivity_form.declared()),
        AssociationSiteFraction => require(
            (0.0..=1.0).contains(&r.observed)
                && r.site
                    .and_then(|i| params.site_component.get(i))
                    .is_some_and(|i| phase.support.contains(&(*i as usize))),
        ),
        EnthalpyOfVaporization => require(
            phases.len() == 2
                && phases
                    .iter()
                    .filter(|v| v.amount != AmountKind::Free)
                    .count()
                    == 1
                && s.temperature.is_free() != s.pressure.is_free()
                && s.targets.is_empty()
                && a.reactions.is_empty()
                && a.species.iter().all(|v| v.charge == 0)
                && a.loading.is_none()
                && a.prescribed_liquid_composition.is_none()
                && phase.kind == PhaseKind::Vapor
                && phase.support.len() == 1
                && phases
                    .get(r.denominator_phase)
                    .is_some_and(|v| v.kind == PhaseKind::Liquid && v.support == phase.support),
        ),
        PhaseSolventActivity | PhaseSoluteActivity => {
            let solvent = r.solvent.unwrap_or(r.species[0]);
            require(
                fixed
                    && phase.kind == PhaseKind::Liquid
                    && r.species.len() == 1
                    && phase.support.contains(&solvent)
                    && params.charge_number[solvent] == 0,
            )?;
            if !params
                .molar_mass_kg_per_mol
                .get(solvent)
                .is_some_and(|v| positive(*v))
            {
                return Err(Status::MissingMolarMass);
            }
            require(if r.solvent.is_some() {
                r.form == ResidualForm::Difference && r.species[0] != solvent
            } else {
                r.analytical_solute_molality.is_finite() && r.analytical_solute_molality >= 0.
            })
        }
        _ => Ok(()),
    }
}
pub(super) fn compile(m: &HelmholtzModel, p: &DeclaredProblem) -> Outcome<Arc<DeclaredSystem>> {
    eq::compile_problem(&CompiledModel::Helmholtz(m.clone()), p)
        .map(Arc::new)
        .map_err(|_| Status::InadmissibleTrial)
}
// The native coexistence corrector takes the previous phase guesses even
// when the model changes. A raw coordinate start selects the general NLP,
// which can stop before the final undamped Newton correction.
fn pressure_start(p: &DeclaredProblem, previous: &Prediction) -> Option<DeclaredProblem> {
    let v = previous.solved.as_ref()?;
    let at = v.state()?;
    let source = previous.source.as_ref()?.problem.as_ref()?;
    let [a, b] = p.topology().phases() else {
        return None;
    };
    let inputs = p.inputs();
    if source != p
        || !inputs.specification.pressure.is_free()
        || inputs.specification.temperature.is_free()
        || !inputs.specification.targets.is_empty()
        || !inputs.reactions.is_empty()
        || !inputs.solids.is_empty()
        || inputs.species.len() < 2
        || inputs.species.iter().any(|s| s.charge != 0)
        || a.kind == b.kind
        || !matches!(
            (a.amount, b.amount),
            (AmountKind::Free, AmountKind::Pinned(0.)) | (AmountKind::Pinned(0.), AmountKind::Free)
        )
    {
        return None;
    }
    let mut phases = [a.clone(), b.clone()];
    for (ph, old) in phases.iter_mut().zip(&at.phases) {
        ph.packing_guess = Some(old.eta);
        ph.composition_guess = ph.support.iter().map(|&i| old.composition[i]).collect();
    }
    let mut inputs = p.inputs().clone();
    inputs.specification.pressure = eq::Intensive::Free(Some(at.pressure));
    let [first, second] = phases;
    let topology = eq::DeclaredTopology::new(first, vec![second]).ok()?;
    eq::DeclaredProblem::new(topology, inputs).ok()
}
pub(super) fn solve(
    m: &HelmholtzModel,
    r: &Observation,
    o: &PredictOptions<'_>,
    work: &mut DriverLimits,
    systems: &mut Vec<Arc<DeclaredSystem>>,
) -> Prediction {
    let Some(p) = &r.problem else {
        return refusal(r, Status::InadmissibleTrial);
    };
    let earlier = o.earlier.or(o.previous);
    if earlier.is_some_and(|v| !v.intact()) {
        return refusal(r, Status::InadmissibleTrial);
    }
    let seeded = o
        .previous
        .filter(|_| o.recover_bubble && o.earlier.is_none())
        .and_then(|v| pressure_start(p, v));
    let p = seeded.as_ref().unwrap_or(p);
    let prior = earlier.and_then(|v| v.compiled.as_ref());
    let matching = earlier
        .and_then(|v| v.model.as_ref())
        .is_some_and(|v| same_model(v, m));
    // DeclaredSystem does not expose a model handle. An unpaired prepared
    // system can be reused only through a model-bound prediction or cache.
    let known = prior.filter(|_| matching);
    let cached = systems.iter().find(|c| c.problem() == p);
    let prepared = o.prepared.as_ref().filter(|c| {
        o.start.is_some() && earlier.is_none()
            || known.is_some_and(|v| Arc::ptr_eq(v, c))
            || systems.iter().any(|v| Arc::ptr_eq(v, c))
    });
    let template = prepared
        .or(known)
        .or(cached)
        .or_else(|| systems.iter().find(|v| v.problem().can_refresh_from(p)));
    // A new inventory face may activate reaction products and change the
    // coordinate layout, even if the declaration otherwise permits a refresh.
    let same_feed_support = |c: &DeclaredSystem| {
        c.problem()
            .inputs()
            .feed
            .values
            .iter()
            .zip(&p.inputs().feed.values)
            .all(|(&a, &b)| (a == 0.) == (b == 0.))
    };
    let compiled = if let Some(c) = template {
        if c.problem() == p {
            Ok(c.clone())
        } else if c.problem().can_refresh_from(p) && same_feed_support(c) {
            eq::refresh_problem(c, p)
                .map(Arc::new)
                .map_err(|_| Status::InadmissibleTrial)
        } else if prepared.is_some() {
            Err(Status::InadmissibleTrial)
        } else {
            compile(m, p)
        }
    } else {
        compile(m, p)
    };
    let c = match compiled {
        Ok(c) => c,
        Err(e) => return refusal(r, e),
    };
    if cached.is_none() && o.start.is_none() && known.is_none() {
        systems.push(c.clone());
    }
    let mut out = Prediction {
        compiled: Some(c.clone()),
        model: Some(m.clone()),

        ..Default::default()
    };
    let compatible = prior.is_some_and(|a| {
        if a.coordinate_labels() != c.coordinate_labels() {
            return false;
        }
        if o.earlier.is_none() {
            return a.problem().can_refresh_from(p);
        }
        // Explicit observation starts may carry fitted coefficient changes
        // but must still describe the very same experiment.
        let old = a.problem();
        if old.topology() != p.topology() {
            return false;
        }
        let mut before = old.inputs().clone();
        for (src, dst) in before.reactions.iter_mut().zip(&p.inputs().reactions) {
            if let (eq::ReactionLaw::Correlation(x), eq::ReactionLaw::Correlation(y)) =
                (&mut src.law, &dst.law)
            {
                x.coefficients = y.coefficients;
            }
        }
        before == *p.inputs()
    });
    if o.earlier.is_some_and(|v| {
        !compatible || v.status != Status::Available || v.component_ids != o.component_ids
    }) {
        return refusal(r, Status::InadmissibleTrial);
    }
    let start = if let Some(v) = earlier
        .filter(|_| compatible && seeded.is_none())
        .and_then(|v| v.solved.as_ref())
    {
        if prior.is_some_and(|a| Arc::ptr_eq(a, &c)) {
            Some(v.warm_start())
        } else {
            c.coordinate_start(v.coordinates().to_vec()).ok()
        }
    } else {
        o.start.map(DeclaredResult::warm_start)
    };
    // The declared driver owns source recovery and charges its nested attempts
    // to this same ledger. No second, unmetered solve is started here.
    let result = eq::try_solve_compiled(&mut PounceBackend, &c, start.as_ref(), work);
    match result {
        Err(e) => {
            let status = if matches!(e, eq::DeclaredError::InvalidInput(_)) {
                Status::InadmissibleTrial
            } else {
                Status::CentralSolveUnavailable
            };
            out.fail(status, format!("{e:?}"));
        }
        Ok(state) => {
            let topology = !state.success()
                && state
                    .attempts()
                    .iter()
                    .any(|v| v.topology_event != Default::default());
            let absent_solid = state.state().and_then(|at| {
                p.inputs().solids.iter().enumerate().find_map(|(i, s)| {
                    (s.amount == AmountKind::Free
                        && (!at.present[i]
                            || c.coordinate_labels()
                                .iter()
                                .position(|l| {
                                    *l == format!("n_solid[{}] / mol", s.dissolution.name)
                                })
                                .is_none_or(|j| state.coordinates()[j] <= 0.)))
                    .then_some(&s.dissolution.name)
                })
            });
            let absent = absent_solid.is_some();
            // A per-attempt limit describes the attempt that hit it. Other
            // endpoints report total work, including any nested initialization.
            let capped = state
                .attempts()
                .last()
                .filter(|a| a.limit == WorkLimit::AttemptIterations);
            let used = capped.map_or_else(|| state.work_consumed(), |a| a.work);
            out.requested_tolerance_met = Some(state.requested_tolerance_met());
            let success = state.success() && state.state().is_some() && !topology && !absent;
            out.convergence = Some(Convergence {
                residual: state.residual_norm(),
                floor: Some(state.diagnostics().floor).filter(|v| v.is_finite() && *v > 0.),
                criterion: Some(epcsaft_core::numerical_policy::Tolerance {
                    value: p.inputs().policy.tolerances.row,
                    ..epcsaft_core::numerical_policy::EQUILIBRIUM_ROW_RESIDUAL
                }),
                iterations: used.iterations,
                evaluations: used.evaluations,
                stop: if success {
                    if state.requested_tolerance_met() {
                        Stop::Converged
                    } else {
                        Stop::ConvergedToFloor
                    }
                } else if work.exhausted() || capped.is_some() {
                    Stop::BudgetExhausted
                } else {
                    Stop::Stalled
                },
                limit: if success {
                    WorkLimit::None
                } else {
                    capped.map_or_else(|| work.work_limit(), |a| a.limit)
                },
                ..Default::default()
            });
            out.first_numerical_failure = state.first_failure().cloned();
            if !success && state.attempts().is_empty() && state.first_failure().is_some() {
                out.convergence.clone_from(&out.first_numerical_failure);
            }
            if success {
                out.status = Status::Available
            } else if topology || absent {
                out.fail(
                    Status::TopologyEvent,
                    if let Some(name) = absent_solid {
                        format!("solid {name} is absent")
                    } else if r.kind == EnthalpyOfVaporization {
                        "no coexisting density roots at the declared saturation state".into()
                    } else {
                        "absent or coalesced phase at equilibrium".into()
                    },
                )
            } else {
                out.fail(
                    Status::CentralSolveUnavailable,
                    format!(
                        "equilibrium residual {}: {:?}",
                        state.residual_norm(),
                        state.failure()
                    ),
                );
            }
            // Only recoverable pressure requests retain an unsuccessful
            // endpoint as a seed. A topology event remains a refusal.
            if success
                || (o.recover_bubble && !topology && !absent && r.kind == EquilibriumPressure)
            {
                out.solved = Some(Arc::new(state));
                out.endpoint = out.compiled.clone().zip(out.solved.clone());
            }
        }
    }
    if out.status != Status::Available {
        out.refused_operation = Some(RefusedOperation::CentralSolve);
        out.refusal_convergence = out
            .convergence
            .clone()
            .or_else(|| Some(evidence(out.message.clone(), work.work_limit())));
        out.first_numerical_failure = out
            .first_numerical_failure
            .or_else(|| out.refusal_convergence.clone());
    }
    out
}

pub(super) fn selector(kind: Kind, phase: usize, component: usize) -> Observable {
    Observable {
        phase,
        component,
        ..Observable::new(kind)
    }
}
fn selectors(r: &Observation, c: &DeclaredSystem, out: &mut Vec<Observable>) {
    let schema = spec(r.kind);
    let k = schema.observable.unwrap();
    let i = r.phase;
    let mut add = |o| {
        if !out.contains(&o) {
            out.push(o)
        }
    };
    match schema.projection {
        Projection::LogLinear => {
            for (_, term) in &r.log_terms {
                selectors(term, c, out)
            }
        }
        Projection::Density => {
            add(selector(k, i, 0));
            if r.mass_basis {
                for &j in &c.phases()[i].support {
                    add(selector(Kind::PhaseMoleFraction, i, j));
                }
            }
        }
        Projection::Fraction => {
            for j in 0..c.phases().len() {
                add(selector(k, j, 0))
            }
        }
        Projection::Sum
        | Projection::Ratio
        | Projection::PressureTimesSum
        | Projection::DensityTimesSum => {
            for &j in &r.species {
                add(selector(k, i, j))
            }
            match r.kind {
                PhaseAmountRatio => {
                    for &j in &r.denominator_species {
                        add(selector(k, r.denominator_phase, j))
                    }
                }
                PartialPressure => add(Observable::new(Kind::Pressure)),
                PhaseConcentration => add(selector(Kind::PhaseMolarDensity, i, 0)),
                _ => (),
            }
        }
        Projection::Activity => add(selector(k, i, r.species[0])),
        Projection::Vaporization => {
            for phase in [i, r.denominator_phase] {
                add(Observable {
                    property: Some(PropertyObservable::ResidualEnthalpy),
                    ..selector(k, phase, 0)
                })
            }
        }
        Projection::Primitive => add(Observable {
            site: r.site,
            ..selector(
                k,
                if schema.caloric || matches!(k, Kind::Temperature | Kind::Pressure) {
                    0
                } else {
                    i
                },
                0,
            )
        }),
    }
}
pub(super) fn status(a: Action) -> Status {
    match a {
        Action::MissingThermochemistry | Action::OutsideInterval => {
            Status::ThermochemistryUnavailable
        }
        Action::ReferenceUnavailable => Status::ReferenceUnavailable,
        Action::DensityUnavailable => Status::DensityUnavailable,
        Action::NonuniqueCoalescedPhases => Status::TopologyEvent,
        Action::Nonfinite => Status::Nonfinite,
        Action::CentralSolveUnavailable => Status::CentralSolveUnavailable,
        _ => Status::ActionUnavailable,
    }
}
pub(super) fn columns(
    state: &DeclaredResult,
    obs: &[Observable],
    dirs: &[Direction],
) -> Outcome<Vec<Value>> {
    if dirs.is_empty() {
        return Ok(vec![]);
    }
    let s = state
        .qualified()
        .map_err(|_| Status::CentralSolveUnavailable)?;
    eq::solved_state_first_actions(&s, obs, dirs, &mut Default::default())
        .map(|b| b.results)
        .map_err(|_| Status::ActionUnavailable)
}
pub(super) fn action(v: &Value) -> Outcome<f64> {
    v.action
        .filter(|a| a.is_finite() && v.status == Action::Available)
        .ok_or_else(|| status(v.status))
}
#[derive(Clone, Copy, Default)]
struct Pair(f64, f64);
impl Pair {
    fn times(self, b: Self) -> Self {
        Self(self.0 * b.0, self.1 * b.0 + self.0 * b.1)
    }
    fn over(self, b: Self) -> Self {
        let v = self.0 / b.0;
        Self(v, (self.1 - v * b.1) / b.0)
    }
    fn plus(&mut self, w: f64, b: Self) {
        self.0 += w * b.0;
        self.1 += w * b.1
    }
}
struct ProjectionAt<'a> {
    model: &'a HelmholtzModel,
    c: &'a DeclaredSystem,
    state: &'a eq::PhasePoint,
    values: &'a [Value],
    dir: Option<&'a Direction>,
    reaction: Option<&'a ReactionCoordinate>,
    laws: &'a CalibrationLaws,
}
impl ProjectionAt<'_> {
    fn read(&self, o: Observable) -> Outcome<Pair> {
        let q = self.values.iter().find(|v| v.observable == o);
        let center = match o.kind {
            Kind::Temperature => self.state.temperature,
            Kind::Pressure => self.state.pressure,
            Kind::PhaseMolarDensity => {
                let phase = &self.state.phases[o.phase];
                phase.composition.iter().sum::<f64>() / phase.volume
            }
            Kind::PhaseMoleFraction => self.state.phases[o.phase].composition[o.component],
            Kind::PhaseAmount => self.state.phases[o.phase].amount,
            Kind::PhaseComponentAmount => {
                let p = &self.state.phases[o.phase];
                p.amount * p.composition[o.component]
            }
            _ => {
                let v = q.ok_or(Status::ActionUnavailable)?;
                if o.kind == Kind::PhaseProperty && v.status == Action::NonuniqueCoalescedPhases {
                    return Err(Status::TopologyEvent);
                }
                v.value.ok_or_else(|| status(v.status))?
            }
        };
        Ok(Pair(
            center,
            if self.dir.is_some() {
                action(q.ok_or(Status::ActionUnavailable)?)?
            } else {
                0.
            },
        ))
    }
    fn pinned(&self, p: usize, ids: &[usize]) -> bool {
        if !self.state.clamped.iter().any(Option::is_some) {
            return false;
        }
        let labels = self.c.coordinate_labels();
        ids.iter().all(|i| {
            self.state
                .clamped
                .iter()
                .flatten()
                .any(|&j| labels[j] == format!("ln x[{},component {i}]", self.c.phases()[p].name))
        })
    }
    fn activity(&self, r: &Observation, cache: &mut ReferenceCache<'_>) -> Outcome<Pair> {
        let (t, p) = (self.state.temperature, self.state.pressure);
        let i = r.species[0];
        let solvent = r.solvent.unwrap_or(i);
        let mut x = vec![0.; self.model.parameters().component_count()];
        x[solvent] = 1.;
        let reference = cache
            .solvent_reference(t, p, &x, None)
            .map_err(|_| Status::ReferenceUnavailable)?;
        if r.kind == PhaseSolventActivity
            && self.dir.is_none()
            && self.c.phases()[r.phase].support == [solvent]
        {
            // No composition tangent exists on a pure-solvent support. Read
            // the value on the native solvent reference directly.
            return self
                .model
                .solvent_activity(t, p, &self.state.phases[r.phase].composition, &reference)
                .map(|a| Pair(a.solvent_activity, 0.))
                .map_err(|_| Status::ReferenceUnavailable);
        }
        let mut d = PressureActionDirection::default();
        if let Some(dir) = self.dir {
            d.temperature = dir.temperature_k;
            d.pressure = dir.pressure_pa;
            d.parameter = dir
                .active_parameters
                .iter()
                .zip(self.model.active_parameters())
                .filter(|(v, _)| **v != 0.)
                .map(|(&value, k)| ParameterActionDirection {
                    coordinate: k.clone(),
                    value,
                })
                .collect();
        }
        if r.solvent.is_none() && (d.temperature != 0. || d.pressure != 0.) {
            return Err(Status::ActionUnavailable);
        }
        x[solvent] = 0.;
        x[i] = 1.;
        let offset = self
            .model
            .reference_taylor(
                &reference.solvent_state,
                &x,
                &d,
                usize::from(self.dir.is_some()),
            )
            .map_err(|_| Status::ReferenceUnavailable)?;
        let mut y = self.read(selector(Kind::PhaseLogActivity, r.phase, i))?;
        y.0 -= offset.contraction[0].ok_or(Status::ReferenceUnavailable)?;
        if self.dir.is_some() {
            y.1 -= offset.contraction[1].ok_or(Status::ActionUnavailable)?;
        }
        if r.solvent.is_some() {
            y.0 -= self.model.parameters().fixed.molar_mass_kg_per_mol[solvent].ln();
            if r.negative_log10 {
                y = y.times(Pair(-1. / std::f64::consts::LN_10, 0.));
            }
        } else {
            y.0 = y.0.exp();
            y.1 *= y.0;
            if !positive(y.0) {
                return Err(Status::Nonfinite);
            }
        }
        Ok(y)
    }
    fn eval(&self, r: &Observation, cache: &mut ReferenceCache<'_>) -> Outcome<Pair> {
        let s = spec(r.kind);
        let k = s.observable.unwrap();
        let i = r.phase;
        if s.requires_species
            && (self.pinned(i, &r.species)
                || r.kind == PhaseAmountRatio
                    && self.pinned(r.denominator_phase, &r.denominator_species))
        {
            return Err(Status::PinnedSpecies);
        }
        let sum = |p, ids: &[usize]| -> Outcome<Pair> {
            let mut v = Pair::default();
            for &j in ids {
                v.plus(1., self.read(selector(k, p, j))?)
            }
            Ok(v)
        };
        match s.projection {
            Projection::Sum => sum(i, &r.species),
            Projection::Ratio => {
                Ok(sum(i, &r.species)?.over(sum(r.denominator_phase, &r.denominator_species)?))
            }
            Projection::PressureTimesSum => {
                Ok(sum(i, &r.species)?.times(self.read(Observable::new(Kind::Pressure))?))
            }
            Projection::DensityTimesSum => Ok(sum(i, &r.species)?.times(self.read(selector(
                Kind::PhaseMolarDensity,
                i,
                0,
            ))?)),
            Projection::Fraction => {
                let mut total = Pair::default();
                for j in 0..self.state.phases.len() {
                    total.plus(1., self.read(selector(k, j, 0))?)
                }
                Ok(self.read(selector(k, i, 0))?.over(total))
            }
            Projection::Density => {
                let rho = self.read(selector(k, i, 0))?;
                if !r.mass_basis {
                    return Ok(rho);
                }
                let mut mass = Pair::default();
                for &j in &self.c.phases()[i].support {
                    let x = self.read(selector(Kind::PhaseMoleFraction, i, j))?;
                    if x.0 != 0. || x.1 != 0. {
                        mass.plus(
                            *self
                                .model
                                .parameters()
                                .fixed
                                .molar_mass_kg_per_mol
                                .get(j)
                                .filter(|v| positive(**v))
                                .ok_or(Status::MissingMolarMass)?,
                            x,
                        )
                    }
                }
                Ok(rho.times(mass))
            }
            Projection::Activity => self.activity(r, cache),
            Projection::Vaporization => {
                let h = |phase| {
                    self.read(Observable {
                        property: Some(PropertyObservable::ResidualEnthalpy),
                        ..selector(k, phase, 0)
                    })
                };
                let mut v = h(i)?;
                v.plus(-1., h(r.denominator_phase)?);
                Ok(v)
            }
            Projection::Primitive => self.read(Observable {
                site: r.site,
                ..selector(
                    k,
                    if s.caloric || matches!(k, Kind::Temperature | Kind::Pressure) {
                        0
                    } else {
                        i
                    },
                    0,
                )
            }),
            Projection::LogLinear => {
                let mut q = Pair::default();
                for (w, term) in &r.log_terms {
                    if r.kind == CellPotential
                        && self.state.phases[0].composition[term.species[0]] <= 0.
                    {
                        return Err(Status::NonpositiveLogArgument);
                    }
                    let v = self.eval(term, cache)?;
                    if r.kind == CellPotential && term.kind == PhaseSoluteActivity {
                        q.plus(*w, v)
                    } else {
                        if !v.0.is_finite() {
                            return Err(Status::Nonfinite);
                        }
                        if v.0 <= 0. {
                            return Err(Status::NonpositiveLogArgument);
                        }
                        q.plus(*w, Pair(v.0.ln(), v.1 / v.0))
                    }
                }
                if r.kind == LogLinear {
                    return Ok(q);
                }
                let t = self.state.temperature;
                let dt = self.dir.map_or(0., |d| d.temperature_k);
                let law = calibration(r, self.laws, t)?;
                let shift = self.reaction.map_or(0., |a| {
                    actions::law_shift(
                        a,
                        &r.reaction,
                        t,
                        self.laws[&r.reaction].reference_temperature,
                    )
                });
                Ok(Pair(law.ln_k - q.0, law.derivative * dt + shift - q.1)
                    .times(Pair(t, dt))
                    .times(Pair(R / (r.electron_count * F), 0.)))
            }
        }
    }
}
pub(super) fn project(
    m: &HelmholtzModel,
    r: &Observation,
    p: &mut Prediction,
    laws: &CalibrationLaws,
    cache: &mut ReferenceCache<'_>,
) {
    let (Some(c), Some(result)) = (&p.compiled, &p.solved) else {
        p.fail(
            Status::CentralSolveUnavailable,
            "missing equilibrium endpoint",
        );
        return;
    };
    let Ok(s) = result.qualified() else {
        p.fail(
            Status::CentralSolveUnavailable,
            "unqualified equilibrium endpoint",
        );
        return;
    };
    let mut obs = vec![];
    selectors(r, c, &mut obs);
    obs.retain(|o| {
        !matches!(
            o.kind,
            Kind::Pressure
                | Kind::Temperature
                | Kind::PhaseAmount
                | Kind::PhaseMoleFraction
                | Kind::PhaseComponentAmount
                | Kind::PhaseMolarDensity
        )
    });
    let values = if obs.is_empty() {
        vec![]
    } else {
        match eq::solved_state_actions(
            &s,
            &obs,
            &[Direction::default()],
            1,
            &mut Default::default(),
        ) {
            Ok(batch) => batch.results,
            Err(e) => {
                p.fail(
                    Status::ActionUnavailable,
                    format!("solved projection: {e:?}"),
                );
                return;
            }
        }
    };
    if r.kind == SolidSaturationIndex {
        p.solid_affinity_decades = vec![None; c.problem().inputs().solids.len()];
        for item in &values {
            if item.observable.kind == Kind::SolidSaturationIndex {
                p.solid_affinity_decades[item.observable.phase] = item.value;
            }
        }
    }
    let at = ProjectionAt {
        model: m,
        c,
        state: s.state(),
        values: &values,
        dir: None,
        reaction: None,
        laws,
    };
    // Caloric observations group missing and inconsistent reference records
    // under thermochemistry, while the underlying action keeps its own status.
    let value = match at.eval(r, cache) {
        Err(Status::ReferenceUnavailable) if spec(r.kind).caloric => {
            Err(Status::ThermochemistryUnavailable)
        }
        other => other.map(|v| v.0),
    };
    p.analytical_osmotic_coefficient = None;
    p.analytical_osmotic_cause.clear();
    if r.kind == PhaseSolventActivity
        && let Ok(v) = value
    {
        if r.analytical_solute_molality > 0. {
            p.analytical_osmotic_coefficient = Some(
                -v.ln()
                    / (m.parameters().fixed.molar_mass_kg_per_mol[r.species[0]]
                        * r.analytical_solute_molality),
            )
        } else {
            p.analytical_osmotic_cause = "OsmoticUndefinedPureSolvent".into()
        }
    }
    if let Err(e) = value {
        p.refusal_convergence = Some(evidence(e.as_str().into(), WorkLimit::None));
        p.refused_operation = Some(if e == Status::ThermochemistryUnavailable {
            RefusedOperation::Thermochemistry
        } else {
            RefusedOperation::SolvedStateAction
        });
    }
    p.finish(r, value);
}
pub(super) fn gradients(
    m: &HelmholtzModel,
    rows: &[&Observation],
    p: &Prediction,
    axes: &actions::Axes<'_>,
    cache: &mut ReferenceCache<'_>,
    laws: &CalibrationLaws,
) -> Vec<PredictionGradient> {
    let (Some(c), Some(result)) = (&p.compiled, &p.solved) else {
        return vec![actions::failed(p, p.status); rows.len()];
    };
    let Ok(s) = result.qualified() else {
        return vec![actions::failed(p, p.status); rows.len()];
    };
    let mut obs = vec![];
    for r in rows {
        selectors(r, c, &mut obs)
    }
    let dirs = axes.directions(c.problem());
    let batch = columns(result, &obs, &dirs);
    let single: Vec<_> = if batch.is_err() {
        dirs.iter()
            .map(|d| columns(result, &obs, std::slice::from_ref(d)))
            .collect()
    } else {
        vec![]
    };
    rows.iter()
        .map(|r| {
            let mut center = p.clone();
            let values = batch.as_ref().ok().and_then(|v| v.get(..obs.len()));
            if let Some(values) = values {
                let y = ProjectionAt {
                    model: m,
                    c,
                    state: s.state(),
                    values,
                    dir: None,
                    reaction: None,
                    laws,
                }
                .eval(r, cache);
                if let Ok(y) = y {
                    center.finish(r, Ok(y.0))
                } else {
                    project(m, r, &mut center, laws, cache)
                }
            } else {
                project(m, r, &mut center, laws, cache)
            }
            let mut g = actions::failed(&center, center.status);
            if g.status != Status::Available {
                return g;
            }
            for (k, dir) in dirs.iter().enumerate() {
                if !axes.valid_input(k) {
                    actions::append(&mut g, Err(Status::ActionUnavailable));
                    continue;
                }
                if dir.temperature_k != 0.
                    && r.kind == SolidSaturationIndex
                    && matches!(
                        c.problem().inputs().solids[r.phase].dissolution.law,
                        eq::ReactionLaw::EquilibriumConstant(_)
                    )
                {
                    actions::append(&mut g, Err(Status::ActionUnavailable));
                    g.message.push_str(": no admitted ln K temperature slope");
                    continue;
                }
                let values = match &batch {
                    Ok(v) => Ok(&v[k * obs.len()..(k + 1) * obs.len()]),
                    Err(_) => single[k].as_deref().map_err(|e| *e),
                };
                let y = values
                    .and_then(|values| {
                        ProjectionAt {
                            model: m,
                            c,
                            state: s.state(),
                            values,
                            dir: Some(dir),
                            reaction: axes.reaction(k),
                            laws,
                        }
                        .eval(r, cache)
                    })
                    .map(|v| v.1);
                actions::append(&mut g, y);
            }
            g
        })
        .collect()
}
