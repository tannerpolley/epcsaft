//! Closed-system outer search. Only completed TP searches may seed a
//! handoff. The final declaration always retains the original equations.
use super::*;
use crate::{
    inventory::frozen_assemblage,
    layout::Coordinate,
    math::Matrix,
    sensitivity::{
        QualifiedState, SolvedStateActionDirection as Direction,
        SolvedStateObservable as Observable, solved_state_first_actions,
        solved_state_observable_value,
    },
    stability::split::controls,
};
use FlashPair::*;
use SolvedStateObservableKind as O;
use epcsaft_core::{numerical_policy as policy, physical_constants::GAS_CONSTANT_J_PER_MOL_K as R};

fn closed(
    c: &CompiledSystem,
    mut phases: Vec<PhaseSpec>,
    tp: Option<[f64; 2]>,
) -> Result<CompiledSystem> {
    let mut input = c
        .problem()
        .ok_or_else(|| invalid("missing original cell"))?
        .inputs()
        .clone();
    if let Some([t, p]) = tp {
        input.specification = Specification {
            temperature: Intensive::Fixed(t),
            pressure: Intensive::Fixed(p),
            targets: vec![],
        };
    }
    let topology = DeclaredTopology::new(phases.remove(0), phases)?;
    compile_declared(
        c.model(),
        &DeclaredProblem::new(topology, input)?.with_solid_calorics(c.solid_calorics().to_vec())?,
    )
}

fn qualified(s: &EquilibriumResult) -> QualifiedState<'_> {
    let mut q = QualifiedState::new(&s.compiled, s.coordinates());
    q.active_solids.clone_from(&s.active_solids);
    q.ties = s.tie_groups().to_vec();
    q.classified_residual_norm = s.residual_norm;
    q.clamped_rows = s
        .state
        .as_ref()
        .unwrap()
        .clamped
        .iter()
        .enumerate()
        .filter_map(|(i, x)| x.map(|_| i))
        .collect();
    q
}
fn target(c: &CompiledSystem, k: TargetKind) -> Result<f64> {
    c.inputs()
        .specification
        .targets
        .iter()
        .find(|(kind, _)| *kind == k)
        .ok_or_else(|| invalid("missing ensemble target"))?
        .1
        .extensive(c.feed_total())
}
fn value(s: &QualifiedState<'_>, o: Observable) -> Result<f64> {
    let x = solved_state_observable_value(s, o)?;
    x.value.ok_or_else(|| invalid((o.kind, x.status)))
}

struct Endpoint {
    solution: EquilibriumResult,
    tp: [f64; 2],
    q: f64,
    error: f64,
    residual: [f64; 2],
    gradient: [f64; 2],
    step: [f64; 2],
}
impl Endpoint {
    fn new(c: &CompiledSystem, s: EquilibriumResult, margin: f64) -> Result<Self> {
        use TargetKind::*;
        let at = s.state.as_ref().unwrap();
        let (t, p) = (at.temperature, at.pressure);
        let state = qualified(&s);
        let pair = c.inputs().specification.pair().unwrap();
        let kinds: &[_] = match pair {
            Ph => &[O::SystemEnthalpy],
            Ps => &[O::SystemEntropy],
            Tv => &[O::SystemVolume],
            Uv => &[O::SystemInternalEnergy, O::SystemVolume],
            _ => &[],
        };
        let os = kinds
            .iter()
            .copied()
            .map(Observable::new)
            .collect::<Vec<_>>();
        let total = |k| value(&state, Observable::new(k));
        let v = total(O::SystemVolume)?;
        let dv = if pair.isochoric() {
            v - target(c, Volume)?
        } else {
            0.
        };
        // TV uses the fixed-temperature density gauge. Its conserved
        // reference offset is constant along the pressure axis.
        let (q, residual, gradient) = match pair {
            Tv => (
                s.objective * R * t - p * target(c, Volume)?,
                [dv, 0.],
                [0., dv],
            ),
            Ph | Ps | Uv => {
                let h = total(O::SystemEnthalpy)?;
                let entropy = total(O::SystemEntropy)?;
                let g = h - t * entropy;
                match pair {
                    Ph => {
                        let dh = h - target(c, Enthalpy)?;
                        (
                            (g - target(c, Enthalpy)?) / t,
                            [dh, 0.],
                            [-dh / (t * t), 0.],
                        )
                    }
                    Ps => {
                        let ds = entropy - target(c, Entropy)?;
                        (g + t * target(c, Entropy)?, [ds, 0.], [-ds, 0.])
                    }
                    _ => {
                        let du = total(O::SystemInternalEnergy)? - target(c, InternalEnergy)?;
                        (
                            (g - target(c, InternalEnergy)? - p * target(c, Volume)?) / t,
                            [du, dv],
                            [-(du + p * dv) / (t * t), dv / t],
                        )
                    }
                }
            }
            _ => (0., [0.; 2], [0.; 2]),
        };
        let mut step = [0.; 2];
        if !os.is_empty() {
            let directions = [
                Direction {
                    temperature_k: 1.,
                    ..Default::default()
                },
                Direction {
                    pressure_pa: 1.,
                    ..Default::default()
                },
            ];
            let a = solved_state_first_actions(&state, &os, &directions, &mut Default::default())?;
            let d = |i: usize, j: usize| a[j].results[i].action.unwrap_or(f64::NAN);
            if pair == Uv {
                let det = d(0, 0) * d(1, 1) - d(0, 1) * d(1, 0);
                step = [
                    (d(0, 1) * dv - d(1, 1) * residual[0]) / det,
                    (d(1, 0) * residual[0] - d(0, 0) * dv) / det,
                ];
                let records = &model(c)?.thermochemistry().unwrap().component_intervals;
                step = uv_ascent(step, [t, p], gradient, dv, d, records);
            } else {
                let i = usize::from(pair == Tv);
                step[i] = -residual[0] / d(0, i);
                if !step[i].is_finite() || step[i] * gradient[i] <= 0. {
                    step[i] = gradient[i].signum() * [t, p][i];
                }
            }
        }
        let error =
            margin * R * if matches!(pair, Ps | Tv) { t } else { 1. } + f64::EPSILON * q.abs();
        require(
            q.is_finite() && error.is_finite(),
            "nonfinite ensemble objective",
        )?;
        Ok(Self {
            solution: s,
            tp: [t, p],
            q,
            error,
            residual,
            gradient,
            step,
        })
    }
}

fn uv_ascent(
    step: [f64; 2],
    [t, p]: [f64; 2],
    gradient: [f64; 2],
    dv: f64,
    d: impl Fn(usize, usize) -> f64,
    records: &[Vec<epcsaft_props::ideal::Interval>],
) -> [f64; 2] {
    // A single fraction preserves the directional derivative's sign.
    // Keep the trial inside the thermal records and positive pressure.
    let limit = |[dt, dp]: [f64; 2]| {
        let mut f = if p + dp <= 0. { -0.5 * p / dp } else { 1. };
        if t + dt <= 0. {
            f = f.min(-0.5 * t / dt);
        }
        for seq in records {
            if let Some(at) = epcsaft_props::ideal::interval(seq, t)
                && !seq.iter().any(|r| r.lower < t + dt && t + dt < r.upper)
                && dt != 0.
            {
                let bound = if dt < 0. { at.lower } else { at.upper };
                f = f.min(0.5 * (bound - t) / dt);
            }
        }
        [f * dt, f * dp]
    };
    let newton = limit(step);
    let limited = newton != step;
    let gain = dot(&newton, &gradient);
    if !limited && positive(gain) {
        return newton;
    }
    // Precondition in fractional T,P coordinates. The
    // off-diagonal follows from dQ/dP = (V - V*)/T.
    let a = d(0, 0) + p * d(1, 0) + 2. * t * gradient[0];
    let b = p * (dv / t - d(1, 0));
    let h = -p * p * d(1, 1) / t;
    let lo = 0.5 * (a + h - (a - h).hypot(2. * b));
    let shift = if lo > 0. && !limited {
        0.
    } else {
        (-lo).max(0.) + a.abs().max(b.abs()).max(h.abs())
    };
    let (a, h) = (a + shift, h + shift);
    let det = a * h - b * b;
    let (x, y) = (t * gradient[0], p * gradient[1]);
    let fallback = limit(if det.is_finite() && det > 0. {
        [t * (h * x - b * y) / det, p * (a * y - b * x) / det]
    } else {
        [t * x, p * y]
    });
    // On a stiff liquid branch the full Newton pressure change can
    // dwarf P. Compare the feasible first-order gains, since either
    // limiting Newton or damping the Hessian can stall a coordinate.
    if positive(gain) && gain > dot(&fallback, &gradient) {
        newton
    } else {
        fallback
    }
}

impl Controller<'_> {
    fn remaining(&self, o: &StabilityOptions) -> StabilityOptions {
        StabilityOptions {
            declaration_budget: o
                .declaration_budget
                .map(|n| n.saturating_sub(self.record.declaration_invocations)),
            trial_budget: o
                .trial_budget
                .map(|n| n.saturating_sub(self.record.trial_invocations)),
            ..o.clone()
        }
    }
    fn inner(
        &mut self,
        c: &CompiledSystem,
        tp: [f64; 2],
        previous: Option<&Endpoint>,
        o: &StabilityOptions,
    ) -> Result<Option<Endpoint>> {
        self.record.outer_points.push(tp);
        let mut warm = None;
        if let Some(end) = previous {
            let s = &end.solution;
            let cell = closed(c, s.compiled.phases().to_vec(), Some(tp))?;
            warm = self
                .solve(
                    &cell,
                    &StartPoint::coordinates(s.coordinates().to_vec()),
                    "warm TP",
                )?
                .filter(|r| r.success);
        }
        let base;
        let cell = if let Some(s) = &warm {
            &s.compiled
        } else {
            let mut p = c.phases()[0].clone();
            p.amount = AmountKind::Free;
            base = closed(c, vec![p], Some(tp))?;
            &base
        };
        let mut options = self.remaining(o);
        // Only a successful warm declaration supplies the first TP state.
        // A failed attempt still counts against the global limits.
        let available = 2 * cell.layout().amount_rank() - usize::from(warm.is_some());
        if previous.is_some() || options.declaration_budget.is_some() {
            options.declaration_budget = Some(
                options
                    .declaration_budget
                    .unwrap_or(available)
                    .min(available),
            );
        }
        let mut inner = fixed_round(self.backend, cell, warm.as_ref(), &options, self.work)?;
        let admitted = inner.completed() && inner.rounds.last().is_some_and(decided);
        let base_d = self.record.declarations.len();
        let base_r = self.record.rounds.len();
        self.record.vanished_rounds.extend(
            inner
                .vanished_rounds
                .iter()
                .map(|(d, r)| (base_d + d, base_r + r)),
        );
        self.record.declarations.append(&mut inner.declarations);
        self.record
            .declaration_roles
            .append(&mut inner.declaration_roles);
        self.record
            .declaration_attempt_coordinates
            .append(&mut inner.declaration_attempt_coordinates);
        self.record.failures.append(&mut inner.failures);
        self.record.rounds.append(&mut inner.rounds);
        self.calls += inner.declaration_invocations;
        self.record.declaration_invocations += inner.declaration_invocations;
        self.record.trial_invocations += inner.trial_invocations;
        if !admitted {
            self.record
                .failures
                .push(format!("incomplete TP {tp:?}: {}", inner.message));
            if self.record.candidate.is_none() {
                self.record.candidate = inner.candidate;
            }
            return Ok(None);
        }
        let margin = addition::margin(self.record.rounds.last().unwrap());
        Endpoint::new(c, inner.candidate.unwrap(), margin).map(Some)
    }
    fn checked(&mut self, s: EquilibriumResult, o: &StabilityOptions) -> Result<bool> {
        let options = self.remaining(o);
        let report = run(
            self.backend,
            &s.compiled,
            &s,
            &options,
            self.work,
            Some(&[]),
            None,
        )?;
        self.record.trial_invocations += report.trial_invocations;
        let ok = decided(&report);
        self.record.final_round = Some(self.record.rounds.len());
        self.record.rounds.push(report);
        if ok {
            self.record.termination = if o.trials.is_some()
                || s.compiled
                    .phases()
                    .iter()
                    .any(|p| p.amount != AmountKind::Free)
                || s.compiled
                    .inputs()
                    .solids
                    .iter()
                    .any(|p| p.amount != AmountKind::Free)
            {
                DiscoveryTermination::Constrained
            } else if s.compiled.phases().len() > 1 {
                DiscoveryTermination::AdmittedSplit
            } else {
                DiscoveryTermination::NoAdmittedSplit
            };
            self.record.message = "original equations and Full endpoint search complete".into();
        }
        self.record.candidate = Some(s);
        Ok(ok)
    }
}
fn decided(r: &StabilityReport) -> bool {
    r.completed && r.descent() == StabilityDescent::NoWitness && r.projection_failure.is_none()
}

type Branch<'a> = (&'a EquilibriumResult, usize);

fn branches<'a>(end: &'a Endpoint, other: Option<&'a Endpoint>) -> Vec<Branch<'a>> {
    let s = &end.solution;
    let mut list = (0..s.compiled.phases().len())
        .map(|i| (s, i))
        .collect::<Vec<_>>();
    if let Some(other) = other {
        let b = &other.solution;
        for (i, p) in b.compiled.phases().iter().enumerate() {
            let f = &b.state.as_ref().unwrap().phases[i];
            let same = list.iter().any(|&(a, j)| {
                let q = &a.compiled.phases()[j];
                let g = &a.state.as_ref().unwrap().phases[j];
                let d = (f.volume / g.volume)
                    .ln()
                    .abs()
                    .max(difference(&f.composition, &g.composition));
                p.support == q.support && d <= policy::PHASE_COINCIDENCE_DISTANCE.value
            });
            if !same {
                list.push((b, i));
            }
        }
    }
    list
}

fn frozen(c: &CompiledSystem, end: &Endpoint, list: &[Branch<'_>]) -> Result<Vec<f64>> {
    let solids = c
        .solids()
        .iter()
        .enumerate()
        .filter(|(i, s)| s.column.is_some() && end.solution.active_solids[*i])
        .collect::<Vec<_>>();
    let n = list.len() + solids.len();
    let r = c.rank();
    let spec = &c.inputs().specification;
    let e = spec.targets.len();
    let mut rhs = c.balance().to_vec();
    let mut costs = vec![0.; n + 2 * e];
    let mut a = Matrix::from_fn(r + e, costs.len(), |_, _| 0.);
    for (j, &(s, p)) in list.iter().enumerate() {
        let x = &s.state.as_ref().unwrap().phases[p].composition;
        for i in 0..r {
            a[(i, j)] = dot(c.b().row(i), x);
        }
    }
    for (k, (_, solid)) in solids.iter().enumerate() {
        for i in 0..r {
            a[(i, list.len() + k)] = solid.balance[i];
        }
    }
    let mut beta = 0.;
    for (i, &(kind, v)) in spec.targets.iter().enumerate() {
        let target = v.extensive(c.feed_total())?;
        let scale = match kind {
            TargetKind::Volume => target,
            TargetKind::Entropy => R * c.feed_total(),
            _ => R * end.tp[0] * c.feed_total(),
        };
        rhs.push(target / scale);
        for (j, &(s, p)) in list.iter().enumerate() {
            let f = &s.state.as_ref().unwrap().phases[p];
            let molar = if kind == TargetKind::Volume {
                f.volume
            } else {
                use epcsaft_props::actions::PropertyObservable as Property;
                let mut o = Observable::new(O::PhaseProperty);
                o.phase = p;
                o.property = Some(match kind {
                    TargetKind::Entropy => Property::TotalEntropy,
                    TargetKind::Enthalpy => Property::TotalEnthalpy,
                    _ => Property::TotalInternalEnergy,
                });
                value(&qualified(s), o)?
            };
            a[(r + i, j)] = molar / scale;
        }
        for (k, &(j, _)) in solids.iter().enumerate() {
            let th = crate::rows::targets::solid_reference(c, j, end.tp[0])?;
            let spec = &c.inputs().solids[j];
            let p0 = spec
                .dissolution
                .reference
                .and_then(|x| x.reference_pressure_pa)
                .ok_or_else(|| invalid("missing dissolution pressure"))?;
            let molar = if kind == TargetKind::Entropy {
                th.s
            } else {
                th.h + spec.molar_volume_m3_per_mol * (end.tp[1] - p0)
            };
            a[(r + i, list.len() + k)] = molar / scale;
        }
        if c.n_feed().len() == 1 && list.len() == 2 && solids.is_empty() {
            beta +=
                (target / scale / c.feed_total() - a[(r + i, 0)]) / (a[(r + i, 1)] - a[(r + i, 0)]);
        }
        for k in 0..2 {
            a[(r + i, n + 2 * i + k)] = if k == 0 { 1. } else { -1. };
            costs[n + 2 * i + k] = 1.;
        }
    }
    if list.len() == 2 && solids.is_empty() && c.n_feed().len() == 1 && beta.is_finite() {
        let b = (beta / e as f64).clamp(0., 1.);
        return Ok(vec![c.feed_total() * (1. - b), c.feed_total() * b]);
    }
    let mut amounts = frozen_assemblage(&rhs, &a, &costs, controls(c))
        .map_err(invalid)?
        .amounts_mol;
    amounts.truncate(n);
    let mut seed = amounts[..list.len()].to_vec();
    seed.resize(list.len() + c.solids().len(), 0.);
    for (k, &(i, _)) in solids.iter().enumerate() {
        seed[list.len() + i] = amounts[list.len() + k];
    }
    Ok(seed)
}

fn correction(
    c: &CompiledSystem,
    end: &Endpoint,
    other: Option<&Endpoint>,
) -> Result<(CompiledSystem, StartPoint)> {
    let s = &end.solution;
    let list = branches(end, other);
    let capacity = c.layout().amount_rank() + c.inputs().specification.targets.len();
    let amounts = if list.len() > s.compiled.phases().len() {
        Some(frozen(c, end, &list)?)
    } else {
        None
    };
    let mut phases = vec![];
    let mut y = vec![];
    for (j, &(source, i)) in list.iter().enumerate() {
        let mut p = source.compiled.phases()[i].clone();
        p.name = format!("{:?}{}", p.kind, j + 1);
        let f = &source.state.as_ref().unwrap().phases[i];
        let amount = amounts.as_ref().map_or_else(
            || {
                if std::ptr::eq(source, s) {
                    f.amount
                } else {
                    0.
                }
            },
            |a| a[j],
        );
        // Two samples of a continuing branch may differ in both x and
        // density across the jump. Let the conserving vertex select the
        // independent columns before imposing the corrected-cell bound.
        if list.len() > capacity && amount == 0. {
            continue;
        }
        crate::stability::split::append(&mut y, &p, &f.composition, amount, f.eta);
        phases.push(p);
    }
    require(
        !phases.is_empty() && phases.len() <= capacity,
        "union exceeds amount rank",
    )?;
    let cell = closed(c, phases, None)?;
    for &column in &cell.layout().columns()[y.len()..] {
        y.push(match column {
            Coordinate::SolidAmount(i) if amounts.is_some() => {
                amounts.as_ref().unwrap()[list.len() + i]
            }
            Coordinate::Temperature => end.tp[0],
            Coordinate::Pressure => end.tp[1],
            _ => s
                .compiled
                .layout()
                .column(column)
                .map_or(0., |i| s.coordinates()[i]),
        });
    }
    Ok((cell, StartPoint::coordinates(y)))
}

// Reapply the original pin to a TP assemblage or a resolved finite split.
// A free donor receives the inventory difference. Infeasible starts stay
// diagnostic and never change the requested quality or the allowed support.
fn quality_start(
    c: &CompiledSystem,
    source: &EquilibriumResult,
    report: &StabilityReport,
    expand: bool,
) -> Result<(CompiledSystem, StartPoint)> {
    let at = source.state.as_ref().unwrap();
    let mut phases = c.phases().to_vec();
    let mut amounts = Vec::new();
    let mut x = Vec::new();
    let mut packing = Vec::new();
    if expand {
        require(
            !phases
                .iter()
                .any(|p| p.kind == PhaseKind::Liquid && p.amount == AmountKind::Pinned(0.)),
            "dew requires vapor-only bulk",
        )?;
        let trial = report
            .witnesses()
            .filter(|t| t.phase.kind == PhaseKind::Liquid && !t.split_coordinates.is_empty())
            .min_by_key(|t| retained(t))
            .ok_or_else(|| invalid("no resolved liquid split"))?;
        let mut extra = trial.phase.clone();
        extra.name = format!("L{}", phases.len() + 1);
        extra.amount = AmountKind::Free;
        phases.push(extra);
        let mut rest = trial.split_coordinates.as_slice();
        for p in &phases {
            let n = p.support.len();
            require(rest.len() >= n + 2, "incomplete quality split")?;
            let mut w = vec![0.; c.n_feed().len()];
            for (&i, &y) in p.support.iter().zip(rest) {
                w[i] = y.exp();
            }
            x.push(w);
            amounts.push(rest[n]);
            packing.push(rest[n + 1].exp());
            rest = &rest[n + 2..];
        }
    } else {
        require(decided(report), "incomplete quality recovery")?;
        for p in &phases {
            if let Some(i) = source
                .compiled
                .phases()
                .iter()
                .position(|q| q.kind == p.kind && q.support == p.support)
            {
                let f = &at.phases[i];
                x.push(f.composition.clone());
                packing.push(f.eta);
                amounts.push(f.amount);
            } else {
                let trial = report
                    .trials
                    .iter()
                    .find(|t| {
                        t.phase.kind == p.kind
                            && t.phase.support == p.support
                            && t.quantities.contains_key("packing_fraction")
                            && t.disposition != TrialDisposition::ReturnedToParent
                    })
                    .ok_or_else(|| invalid("no distinct quality branch"))?;
                x.push(trial.composition.clone());
                packing.push(trial.quantities["packing_fraction"]);
                amounts.push(0.);
            }
        }
    }
    let donor = phases
        .iter()
        .position(|p| p.amount == AmountKind::Free)
        .ok_or_else(|| invalid("no free quality donor"))?;
    let mut left = vec![0.; c.n_feed().len()];
    for f in &at.phases {
        for (v, &w) in left.iter_mut().zip(&f.composition) {
            *v += f.amount * w;
        }
    }
    for (i, p) in phases.iter().enumerate() {
        if i == donor {
            continue;
        }
        if let AmountKind::Pinned(fraction) = p.amount {
            amounts[i] = fraction * at.feed_total;
        }
        for (v, &w) in left.iter_mut().zip(&x[i]) {
            *v -= amounts[i] * w;
        }
    }
    let n = left.iter().sum::<f64>();
    require(
        positive(n)
            && left.iter().enumerate().all(|(i, &w)| {
                if phases[donor].support.contains(&i) {
                    positive(w)
                } else {
                    w.abs() <= policy::ADDITION_MATERIAL_BALANCE.value * at.feed_total.max(1.)
                }
            }),
        "quality pin exceeds available inventory",
    )?;
    amounts[donor] = n;
    x[donor] = left.into_iter().map(|w| w / n).collect();
    let cell = closed(c, phases, None)?;
    let mut y = vec![];
    for (i, p) in cell.phases().iter().enumerate() {
        y.extend(p.support.iter().map(|&j| x[i][j].ln()));
        if p.amount == AmountKind::Free {
            y.push(amounts[i]);
        }
        y.push(packing[i].ln());
    }
    for &col in &cell.layout().columns()[y.len()..] {
        y.push(match col {
            Coordinate::Temperature => at.temperature,
            Coordinate::Pressure => at.pressure,
            _ => 0.,
        });
    }
    Ok((cell, StartPoint::coordinates(y)))
}

pub(super) fn discover(
    backend: &mut dyn NlpBackend,
    c: &CompiledSystem,
    initial: Option<&EquilibriumResult>,
    o: &StabilityOptions,
    work: &mut DriverLimits,
) -> Result<DiscoveryResult> {
    let a = c.inputs();
    let spec = &a.specification;
    let pair = spec
        .pair()
        .ok_or_else(|| invalid("unsupported discovery pair"))?;
    require(
        c.condition().is_none()
            && a.loading.is_none()
            && a.prescribed_liquid_composition.is_none()
            && a.model == ModelKind::Helmholtz
            && o.mode == StabilitySearchMode::Full
            && o.grid.is_none(),
        "non-TP discovery requires a closed Helmholtz cell and Full trials",
    )?;
    require(
        spec.targets
            .iter()
            .all(|(kind, _)| *kind == TargetKind::Volume)
            || model(c)?.thermochemistry().is_some(),
        "caloric discovery requires thermal records. Without them use fixed positive T/P or TV",
    )?;
    let mut ctrl = Controller {
        backend,
        work,
        cap: o.declaration_budget.unwrap_or(usize::MAX),
        calls: 0,
        record: DiscoveryResult::default(),
    };
    if let Some(s) = initial {
        Parent::new(c, s, &mut StabilityReport::default())?;
        if ctrl.checked(s.clone(), o)? {
            return Ok(ctrl.record);
        }
        let report = ctrl.record.rounds.last().unwrap();
        if !report.completed || report.descent() != StabilityDescent::ResolvedDescent {
            ctrl.record.message = "incomplete or undecided initial endpoint".into();
            return Ok(ctrl.record);
        }
    }
    if matches!(pair, Px | Tx) {
        require(
            c.phases().iter().any(|p| p.kind == PhaseKind::Vapor)
                && c.phases().iter().any(|p| p.kind == PhaseKind::Liquid)
                && c.phases().iter().all(|p| match p.amount {
                    AmountKind::Free => true,
                    AmountKind::Saturated => false,
                    AmountKind::Pinned(x) => {
                        x == 0.
                            || (x < 1. && p.kind == PhaseKind::Vapor && c.conserves_total_moles())
                    }
                }),
            "quality requires liquid and vapor, and conserved total moles for an interior vapor pin",
        )?;
        // The first pin is the user's declaration. Preserve its coalescence
        // recovery while charging the attempt to the same discovery limits.
        let mut result = if ctrl.calls < ctrl.cap && !ctrl.work.exhausted() {
            ctrl.calls += 1;
            ctrl.record.declaration_invocations += 1;
            let start = StartPoint::default();
            match try_solve_compiled(c, &start, ctrl.backend, ctrl.work) {
                Err(e @ DeclaredError::DriverDefect(_)) => return Err(e),
                Err(e) => {
                    ctrl.record.failures.push(format!("quality: {e:?}"));
                    None
                }
                Ok(s) => {
                    ctrl.record
                        .declaration_attempt_coordinates
                        .push(start.coordinates);
                    ctrl.record.declarations.push(s.clone());
                    ctrl.record.declaration_roles.push("quality");
                    Some(s)
                }
            }
        } else {
            None
        };
        if result.as_ref().is_none_or(|s| !s.success)
            && c.n_feed().len() > 1
            && spec.temperature.seed().is_some()
            && spec.pressure.seed().is_some()
        {
            ctrl.record.candidate = result.take();
            if let Some(end) = ctrl.inner(c, [c.seed_temperature(), c.seed_pressure()], None, o)? {
                match quality_start(c, &end.solution, ctrl.record.rounds.last().unwrap(), false) {
                    Ok((cell, seed)) => result = ctrl.solve(&cell, &seed, "quality TP recovery")?,
                    Err(e) => ctrl
                        .record
                        .failures
                        .push(format!("quality recovery: {e:?}")),
                }
            }
        }
        if let Some(s) = result {
            if !s.success {
                ctrl.record.candidate = Some(s);
            } else if !ctrl.checked(s, o)? {
                let report = ctrl.record.rounds.last().unwrap();
                if report.completed && report.descent() == StabilityDescent::ResolvedDescent {
                    match quality_start(c, ctrl.record.candidate.as_ref().unwrap(), report, true) {
                        Ok((cell, seed)) => {
                            if let Some(expanded) =
                                ctrl.solve(&cell, &seed, "quality liquid addition")?
                                && expanded.success
                            {
                                ctrl.checked(expanded, o)?;
                            }
                        }
                        Err(e) => ctrl
                            .record
                            .failures
                            .push(format!("quality addition: {e:?}")),
                    }
                }
            }
        }
        if !ctrl.record.completed() {
            ctrl.record.message = "quality correction or Full endpoint check incomplete".into();
        }
        return Ok(ctrl.record);
    }
    require(
        spec.temperature.seed().is_some() && spec.pressure.seed().is_some(),
        "nested flash requires explicit temperature and pressure guesses",
    )?;
    let axis = usize::from(pair == Tv);
    let mut tp = [c.seed_temperature(), c.seed_pressure()];
    let mut current: Option<Endpoint> = None;
    let mut bracket = None::<[f64; 2]>;
    let mut reentered = false;
    for _ in 0..policy::EQUILIBRIUM_MAX_ITERATIONS.value as usize {
        if ctrl.calls >= ctrl.cap
            || ctrl.work.exhausted()
            || ctrl.remaining(o).trial_budget == Some(0)
        {
            break;
        }
        let next = match ctrl.inner(c, tp, current.as_ref(), o) {
            Ok(v) => v,
            Err(e @ DeclaredError::DriverDefect(_)) => return Err(e),
            Err(e) => {
                ctrl.record.failures.push(format!("TP {tp:?}: {e:?}"));
                None
            }
        };
        let Some(next) = next else {
            let Some(base) = &current else { break };
            let half = std::array::from_fn(|i| 0.5 * (tp[i] + base.tp[i]));
            if half == tp || half == base.tp {
                break;
            }
            tp = half;
            continue;
        };
        let previous = current.as_ref();
        let changed = previous.is_some_and(|base| {
            base.solution.compiled.phases().len() != next.solution.compiled.phases().len()
                || base
                    .solution
                    .compiled
                    .phases()
                    .iter()
                    .zip(next.solution.compiled.phases())
                    .any(|(a, b)| a.kind != b.kind || a.support != b.support)
                || base.solution.active_solids != next.solution.active_solids
        });
        if let Some(base) = previous
            && pair != Uv
            && base.residual[0].signum() != next.residual[0].signum()
        {
            bracket = Some([base.tp[axis].min(tp[axis]), base.tp[axis].max(tp[axis])]);
        }
        let ascent = previous.is_none_or(|base| next.q > base.q + base.error + next.error);
        let union = changed || pair == Uv && !ascent;
        let (best, other) = match previous {
            Some(base) if base.q > next.q => (base, Some(&next)),
            _ => (&next, previous),
        };
        ctrl.record.candidate = Some(best.solution.clone());
        ctrl.record.final_round = None;
        let mut restart = false;
        for join in [true, false] {
            if join && (!union || other.is_none()) {
                continue;
            }
            let seed = if join {
                correction(c, best, other)
            } else {
                correction(c, &next, None)
            };
            let (cell, start) = match seed {
                Ok(v) => v,
                Err(e) => {
                    ctrl.record.failures.push(format!("handoff: {e:?}"));
                    continue;
                }
            };
            let Some(mut s) =
                ctrl.solve(&cell, &start, if join { "union" } else { "original cell" })?
            else {
                continue;
            };
            while !s.success
                && s.compiled.phases().len() > 1
                && matches!(
                    s.topology_event,
                    TopologyEvent::PhaseDisappearance(_) | TopologyEvent::Coalescence(_, _)
                )
            {
                let (reduced, start) = match addition::remove(&s, &mut vec![]) {
                    Ok(value) => value,
                    Err(e) => {
                        ctrl.record.failures.push(format!("handoff removal: {e:?}"));
                        break;
                    }
                };
                let Some(retry) = ctrl.solve(&reduced, &start, "handoff removal")? else {
                    break;
                };
                s = retry;
            }
            if !s.success {
                continue;
            }
            let at = s.state.as_ref().unwrap();
            let solved = [at.temperature, at.pressure];
            if let Some([lo, hi]) = bracket
                && !(lo..=hi).contains(&solved[axis])
            {
                continue;
            }
            if ctrl.checked(s, o)? {
                return Ok(ctrl.record);
            }
            let last = ctrl.record.rounds.last().unwrap();
            if reentered || !last.completed || last.descent() != StabilityDescent::ResolvedDescent {
                ctrl.record.message = "Full endpoint check incomplete or unresolved".into();
                return Ok(ctrl.record);
            }
            reentered = true;
            // A completed original-cell witness can supply a branch that
            // cannot coexist with the other phases in a free TP cell.
            // Take that conserving split back to the original equations.
            let parent = ctrl.record.candidate.as_ref().unwrap();
            if let Some(trial) = last.witnesses().min_by(|a, b| addition_order(a, b)) {
                match addition::add(parent, last, trial, false) {
                    Ok((cell, seed)) => {
                        if let Some(retry) = ctrl.solve(&cell, &seed, "endpoint addition")?
                            && retry.success
                        {
                            if !ctrl.checked(retry, o)? {
                                ctrl.record.message =
                                    "Full check after endpoint addition unresolved".into();
                            }
                            return Ok(ctrl.record);
                        }
                    }
                    Err(e) => ctrl
                        .record
                        .failures
                        .push(format!("endpoint addition: {e:?}")),
                }
            }
            restart = true;
            tp = solved;
            break;
        }
        if restart {
            current = None;
            bracket = None;
            continue;
        }
        if pair.local() {
            break;
        }
        // A slope reversal across a topology change brackets a maximum
        // along the UV search line. Bisect after a failed union instead
        // of accepting a point far beyond the saturation ridge.
        if pair == Uv
            && let Some(base) = previous
            && (!ascent
                || changed && dot(&next.gradient, &[tp[0] - base.tp[0], tp[1] - base.tp[1]]) <= 0.)
        {
            let half = std::array::from_fn(|i| 0.5 * (tp[i] + base.tp[i]));
            if half == tp || half == base.tp {
                break;
            }
            tp = half;
            continue;
        }
        if let Some([lo, hi]) = &mut bracket {
            if next.gradient[axis] > 0. {
                *lo = tp[axis]
            } else {
                *hi = tp[axis]
            }
        }
        let mut proposed = std::array::from_fn(|i| tp[i] + next.step[i]);
        // A Newton step can bounce between opposite sides of a latent
        // heat jump even when both endpoints carry the same phase label.
        if let Some([lo, hi]) = bracket
            && (changed || !ascent || proposed[axis] <= lo || proposed[axis] >= hi)
        {
            proposed[axis] = 0.5 * (lo + hi);
        }
        if pair != Uv && !positive(proposed[axis]) {
            proposed[axis] = tp[axis] * 0.5;
        }
        if proposed == tp {
            break;
        }
        current = Some(next);
        tp = proposed;
    }
    ctrl.record.message = "outer work exhausted or no decided original-cell correction".into();
    Ok(ctrl.record)
}

#[test]
fn reversed_uv_newton_step_recovers_ascent() {
    let gradient = [1., -1.];
    for value in [-1., f64::NAN] {
        let corrected = uv_ascent([-1., 1.], [300., 1e5], gradient, -300., |_, _| value, &[]);
        assert!(corrected.iter().all(|v| v.is_finite()));
        assert!(dot(&corrected, &gradient) > 0.);
    }
}

#[test]
fn quality_expansion_prefers_an_endpoint_and_requires_a_decided_final_check() {
    use crate::nlp::PounceBackend;
    let r = fold_tests::parent();
    let c = &r.compiled;
    let mut report = run(
        &mut PounceBackend,
        c,
        &r,
        &StabilityOptions {
            trials: Some(c.phases().to_vec()),
            ..Default::default()
        },
        &mut DriverLimits::default(),
        Some(&[]),
        None,
    )
    .unwrap();
    let endpoint = report.witnesses().next().unwrap().clone();
    let mut candidate = endpoint.clone();
    candidate.quantities.insert("retained_iterate".into(), 1.);
    candidate.quantities.insert("optimizer_success".into(), 0.);
    *candidate.quantities.get_mut("donor_slope_over_rt").unwrap() -= 1.;
    // Distinguish the two seeds by the new phase's packing fraction.
    *candidate.split_coordinates.last_mut().unwrap() -= 0.1;
    report.trials = vec![candidate];
    assert!(!decided(&report));
    assert!(quality_start(c, &r, &report, false).is_err());
    let retained_seed = quality_start(c, &r, &report, true).unwrap().1;
    report.trials.push(endpoint);
    let preferred = report
        .witnesses()
        .min_by(|a, b| addition_order(a, b))
        .unwrap();
    assert!(!retained(preferred));
    let both = quality_start(c, &r, &report, true).unwrap().1;
    report.trials.remove(0);
    let ordinary = quality_start(c, &r, &report, true).unwrap().1;
    assert_eq!(both.coordinates, ordinary.coordinates);
    assert_ne!(both.coordinates, retained_seed.coordinates);
}
