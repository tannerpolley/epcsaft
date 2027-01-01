//! Provisional section solves, located changes and one-sided restarts.
use super::monitor::*;
use crate::{
    boundary::{densities, refused},
    characteristic::ContinuationStop as Stop,
    compile::{CompiledSystem, compile_declared},
    continuation::{ContinuationResult, LocateError, arclength::*, swapped},
    declared::{DeclaredProblem, DeclaredTopology, Section},
    driver::{DriverLimits, EquilibriumResult, StartPoint, TopologyEvent},
    layout::{Coordinate, RowKind},
    nlp::NlpBackend,
    problem::*,
    rows::{self, PhasePoint},
};
use Coordinate::*;
use epcsaft_core::numerical_policy as policy;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EventPolicy {
    Stop,
    Cross,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Transition {
    FluidAppears,
    FluidDisappears,
    SolidAppears,
    SolidExhausts,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EventStatus {
    Located,
    Crossed,
    Grazing,
    InconsistentSide,
    Simultaneous,
    AmbiguousIdentity,
    UnresolvedTrial,
    Unlocated,
    CriticalCandidate,
}
pub struct SegmentRequest {
    pub arc: ArclengthRequest,
    pub policy: EventPolicy,
    pub monitor: Option<MonitorOptions>,
    pub max_branches: usize,
    pub max_subsets: usize,
}
pub struct EventSide {
    pub declaration: CompiledSystem,
    pub tangent: ArcTangent,
    pub center: PhasePoint,
    /// Only the one-sided first action is qualified at a change of chart.
    pub higher_order: SolvedStateActionStatus,
    pub value: f64,
    pub slope: f64,
    pub error: f64,
}
pub struct PathEvent {
    pub transition: Transition,
    pub ordinal: usize,
    pub lineage: Option<usize>,
    pub bracket: [Record; 2],
    pub located: Record,
    pub distance: f64,
    pub before: EventSide,
    pub after: EventSide,
    pub status: EventStatus,
    pub restart: Option<Record>,
    pub cause: Option<DeclaredError>,
    shadow: Vec<f64>,
    pub fixed_fluid: Option<crate::sensitivity::BoundaryActions>,
    pub fixed_solid: Option<crate::sensitivity::SolidBoundaryActions>,
}
/// A stationary-distance minimum bracketed by opposite resolved derivatives.
/// This records a possible contact, never a transverse phase-set change.
pub struct ContactBracket {
    pub lineage: usize,
    pub bracket: [Record; 2],
    pub slopes: [f64; 2],
    pub errors: [f64; 2],
    pub distance: [f64; 2],
}
#[derive(Default)]
pub struct SegmentResult {
    /// Outgoing derivative of the removed stationary phase distance and
    /// its propagated uncertainty at a three-phase junction.
    pub incident_slope: Option<(f64, f64)>,
    pub path: ContinuationResult,
    pub events: Vec<PathEvent>,
    pub monitor: MonitorEvidence,
    pub contacts: Vec<ContactBracket>,
    /// Corrected states outside the admitted branch after a signed crossing.
    pub metastable: Vec<Record>,
    pub status: Option<EventStatus>,
    pub competing: Vec<(Transition, usize)>,
    /// A common fluid ordinal can belong to several distinct stationary minima.
    pub competing_lineages: Vec<Option<usize>>,
}
impl SegmentResult {
    fn relabel(&mut self, from: Record, to: Record) {
        self.monitor.relabel(from, to);
        if let Some(event) = self.events.last_mut()
            && event.restart == Some(from)
        {
            event.restart = Some(to);
        }
        for bracket in self.contacts.iter_mut().map(|c| &mut c.bracket) {
            for id in bracket {
                if *id == from {
                    *id = to;
                }
            }
        }
    }
}

#[derive(Clone)]
struct Candidate {
    kind: Transition,
    ordinal: usize,
    step: f64,
    appearance: Option<AppearanceWitness>,
}
impl Candidate {
    fn minimum(&self) -> Option<&Minimum> {
        self.appearance.as_ref().map(|a| &a.positive)
    }
    fn col(&self) -> Coordinate {
        match self.kind {
            Transition::FluidAppears | Transition::FluidDisappears => Amount(self.ordinal),
            _ => SolidAmount(self.ordinal),
        }
    }
    fn appears(&self) -> bool {
        matches!(
            self.kind,
            Transition::FluidAppears | Transition::SolidAppears
        )
    }
}

/// Coordinate projection by declared phase identity. Species order belongs
/// to the common model. A missing amount is the exact boundary pin.
fn source_col(c: &CompiledSystem, src: &CompiledSystem, col: Coordinate) -> Option<usize> {
    let phase = |i: usize| {
        src.phases().iter().position(|p| {
            p.name == c.phases()[i].name
                && p.kind == c.phases()[i].kind
                && p.support == c.phases()[i].support
        })
    };
    src.layout().column(match col {
        LogMoleFraction { phase: i, species } => LogMoleFraction {
            phase: phase(i)?,
            species,
        },
        Amount(i) => Amount(phase(i)?),
        LogPacking(i) => LogPacking(phase(i)?),
        LogDensity(i) => LogDensity(phase(i)?),
        ChargeDual(i) => ChargeDual(phase(i)?),
        other => other,
    })
}
fn map_point(
    c: &CompiledSystem,
    src: &CompiledSystem,
    y: &[f64],
    trial: Option<&Minimum>,
) -> Result<Vec<f64>> {
    c.layout()
        .columns()
        .iter()
        .map(|&col| {
            if let Some(j) = source_col(c, src, col) {
                return Ok(y[j]);
            }
            Ok(match col {
                Amount(_) | SolidAmount(_) | ChargeDual(_) => 0.,
                Pressure if trial.is_some() => src.seed_pressure(),
                Temperature if trial.is_some() => src.seed_temperature(),
                LogMoleFraction { species, .. } if trial.is_some() => {
                    trial.unwrap().trial.composition[species].ln()
                }
                LogPacking(_) if trial.is_some() => {
                    trial.unwrap().trial.quantities["packing_fraction"].ln()
                }
                LogDensity(_) if trial.is_some() => {
                    trial.unwrap().trial.quantities["molar_density_mol_m3"].ln()
                }
                _ => return Err(refused(("missing event coordinate", col))),
            })
        })
        .collect()
}
fn fluid_chart(c: &CompiledSystem, mut phases: Vec<PhaseSpec>) -> Result<CompiledSystem> {
    require(!phases.is_empty(), "cannot remove last fluid")?;
    let path = c.path.as_ref().unwrap();
    let mut a = c.inputs().clone();
    a.specification = path.physical.clone();
    // When a phase amount was released from an invariant, the remaining
    // intensive is the path coordinate of the reduced fluid declaration.
    if path.levers.is_empty()
        && path.ties.is_empty()
        && path.physical.targets.is_empty()
        && c.phases().iter().all(|p| p.amount == AmountKind::Free)
        && phases.len() < c.phases().len()
    {
        if a.specification.temperature.is_free() {
            a.specification.temperature = Intensive::Fixed(c.seed_temperature());
        }
        if a.specification.pressure.is_free() {
            a.specification.pressure = Intensive::Fixed(c.seed_pressure());
        }
    }
    let mut release = vec![];
    if !a.specification.temperature.is_free() && c.layout().column(Temperature).is_some() {
        release.push(Temperature);
    }
    if !a.specification.pressure.is_free() && c.layout().column(Pressure).is_some() {
        release.push(Pressure);
    }
    let extra = phases
        .iter()
        .filter(|f| f.amount == AmountKind::Free)
        .count()
        > c.layout().amount_rank() + a.specification.targets.len();
    if extra {
        require(!release.is_empty(), "invariant requires released intensive")?;
        let p = phases.len() - 1;
        phases[p].amount = AmountKind::Pinned(0.);
        match release.remove(0) {
            Temperature => {
                a.specification.temperature = Intensive::Free(Some(c.seed_temperature()))
            }
            Pressure => a.specification.pressure = Intensive::Free(Some(c.seed_pressure())),
            _ => unreachable!(),
        }
        release.push(Amount(p));
    }
    let top = DeclaredTopology::new(phases.remove(0), phases)?;
    let physical = compile_declared(
        c.model(),
        &DeclaredProblem::new(top, a)?.with_solid_calorics(c.solid_calorics().to_vec())?,
    )?;
    require(physical.b() == c.b(), "different conserved basis")?;
    let mut cols = physical.layout().columns().to_vec();
    let j = physical.layout().primal_size();
    cols.splice(
        j..j,
        (0..path.levers.len())
            .map(Lever)
            .chain(release.iter().copied()),
    );
    let mut section = Section {
        normal: vec![0.; cols.len()],
        origin: vec![0.; cols.len()],
    };
    require(
        !path.levers.is_empty() || !release.is_empty(),
        "missing segment control",
    )?;
    section.normal[j + path.levers.len() + release.len() - 1] = 1.;
    let ties = path
        .ties
        .iter()
        .map(|tie| {
            let mut eq = Section {
                normal: vec![0.; cols.len()],
                origin: vec![0.; cols.len()],
            };
            for (i, &x) in tie.normal.iter().enumerate().filter(|&(_, x)| *x != 0.) {
                let col = c.layout().columns()[i];
                require(
                    matches!(col, Temperature | Pressure | Lever(_)),
                    "tie changes phase identity",
                )?;
                let k = cols
                    .iter()
                    .position(|&v| v == col)
                    .ok_or_else(|| refused("lost control"))?;
                eq.normal[k] = x;
                eq.origin[k] = tie.origin[i];
            }
            Ok(eq)
        })
        .collect::<Result<_>>()?;
    let physical_spec = physical.inputs().specification.clone();
    let mut chart = physical.path_cell(path.levers.clone(), &release, ties, section)?;
    let next = chart.path.as_mut().unwrap();
    next.physical = if extra {
        path.physical.clone()
    } else {
        physical_spec
    };
    next.targets = path.targets.clone();
    next.provisional = path.provisional;
    chart.with_solid_presence(&c.solids().iter().map(|s| s.present).collect::<Vec<_>>())
}

fn with_trial(c: &CompiledSystem, m: &Minimum, amount: AmountKind) -> Vec<PhaseSpec> {
    let mut phases = c.phases().to_vec();
    let mut p = m.trial.phase.clone();
    p.amount = amount;
    if phases.iter().any(|f| f.name == p.name) {
        p.name = format!("{}-{}", p.name, m.lineage);
    }
    p.composition_guess.clear();
    p.packing_guess = None;
    phases.push(p);
    phases
}

fn charts(c: &CompiledSystem, e: &Candidate) -> Result<(CompiledSystem, CompiledSystem)> {
    let out = match e.kind {
        Transition::SolidAppears | Transition::SolidExhausts => {
            let mut face: Vec<_> = c.solids().iter().map(|s| s.present).collect();
            face[e.ordinal] = e.appears();
            c.with_solid_presence(&face)?
        }
        Transition::FluidDisappears => {
            let mut phases = c.phases().to_vec();
            phases.remove(e.ordinal);
            fluid_chart(c, phases)?
        }
        Transition::FluidAppears => {
            fluid_chart(c, with_trial(c, e.minimum().unwrap(), AmountKind::Free))?
        }
    };
    let pin = if e.appears() { &out } else { c }.boundary_pin(e.col())?;
    Ok((pin, out))
}

/// At a stationary shadow the composition and volume terms cancel by
/// Gibbs-Duhem. The pressure residual must be subtracted in this chart.
fn shadow_gradient(pin: &CompiledSystem, at: &PhasePoint, col: Coordinate) -> Result<Vec<f64>> {
    let jac = rows::jacobian_at(pin, at, false)?;
    let mut g = vec![0.; at.point.len()];
    for (row, v) in pin.layout().rows().iter().zip(jac.chunks_exact(g.len())) {
        let w = match col {
            SolidAmount(i) if row.kind == RowKind::SolidAffinity && row.index == i => 1.,
            Amount(p) if row.phase == p && row.kind == RowKind::Chemical => {
                at.phases[p].composition[row.index]
            }
            Amount(p) if row.phase == p && row.kind == RowKind::Pressure => -1.,
            _ => continue,
        };
        for (a, b) in g.iter_mut().zip(v) {
            *a += w * b;
        }
    }
    Ok(g)
}
fn side(
    run: &mut Run<'_>,
    pin: &EquilibriumResult,
    c: &CompiledSystem,
    e: &Candidate,
    old: Option<&ArcTangent>,
    gradient: &[f64],
) -> Result<EventSide> {
    let src = &pin.compiled;
    let y = map_point(c, src, pin.coordinates(), None)?;
    let before = run.w.budget_spent();
    run.charge(false)?;
    run.log(
        Operation::Indicator,
        y[c.layout().column(run.o.initial_axis).unwrap()],
        y.clone(),
        before,
    );
    let at = rows::prepare_point(c, &y, Default::default())?;
    let mut tangent = run.tangent_at(c, &at, old)?;
    let active = old.is_some() != e.appears();
    let (mut slope, error) = if active {
        let j = c.layout().column(e.col()).unwrap();
        (
            tangent.direction[j] / at.feed_total,
            tangent.uncertainty[j] / at.feed_total,
        )
    } else {
        let mut value = 0.;
        let mut error = 0.;
        for (&col, &a) in src.layout().columns().iter().zip(gradient) {
            if let Some(j) = source_col(src, c, col) {
                value += a * tangent.direction[j];
                error +=
                    a.abs() * (tangent.uncertainty[j] + f64::EPSILON * tangent.direction[j].abs());
            }
        }
        (value, error)
    };
    if old.is_none() && slope < 0. {
        slope = -slope;
        for x in tangent.direction.iter_mut().chain(&mut tangent.density) {
            *x = -*x;
        }
    }
    let value = if active {
        0.
    } else {
        match e.col() {
            SolidAmount(i) => -rows::solid_affinity(src, point(pin), i)?,
            Amount(i) => -src
                .layout()
                .rows()
                .iter()
                .zip(&pin.raw_residuals)
                .filter(|(r, _)| r.kind == RowKind::Chemical && r.phase == i)
                .map(|(r, v)| point(pin).phases[i].composition[r.index] * (-v).exp())
                .sum::<f64>()
                .ln(),
            _ => unreachable!(),
        }
    };
    let declaration = c.with_section(Section {
        normal: border(&tangent),
        origin: at.point.clone(),
    })?;
    Ok(EventSide {
        declaration,
        tangent,
        center: at,
        higher_order: SolvedStateActionStatus::PhaseBoundaryNotDifferentiable,
        value,
        slope,
        error,
    })
}

fn admissible(c: &CompiledSystem, at: &PhasePoint) -> Result<bool> {
    for (i, s) in c.solids().iter().enumerate() {
        if s.column.is_some()
            && !at.present[i]
            && rows::solid_affinity(c, at, i)? > c.inputs().policy.tolerances.row
        {
            return Ok(false);
        }
    }
    Ok(true)
}

fn predicted(c: &CompiledSystem, at: &PhasePoint, t: &ArcTangent, h: f64) -> Vec<Candidate> {
    let mut candidates = vec![];
    for (j, &col) in c.layout().columns().iter().enumerate() {
        let (kind, ordinal) = match col {
            Amount(i) if c.phases().len() > 1 => (Transition::FluidDisappears, i),
            SolidAmount(i) if at.present[i] => (Transition::SolidExhausts, i),
            _ => continue,
        };
        if t.direction[j] < -t.uncertainty[j] {
            let step = -at.point[j] / t.direction[j];
            if step > 0. && step <= h {
                candidates.push(Candidate {
                    kind,
                    ordinal,
                    step,
                    appearance: None,
                });
            }
        }
    }
    candidates
}

fn coincident(a: &Minimum, b: &Minimum) -> bool {
    let (x, y) = (&a.trial, &b.trial);
    let tol = policy::PHASE_COINCIDENCE_DISTANCE.value;
    x.phase.support == y.phase.support
        && x.quantities
            .get("density_side")
            .is_some_and(|side| y.quantities.get("density_side") == Some(side))
        && (a.distance - b.distance).abs() <= a.error + b.error
        && x.composition
            .iter()
            .zip(&y.composition)
            .all(|(u, v)| (u - v).abs() <= tol)
        && (x.quantities["molar_density_mol_m3"] / y.quantities["molar_density_mol_m3"])
            .ln()
            .abs()
            <= tol
}

fn bracketed(
    bracket: [Record; 2],
    left: &EquilibriumResult,
    right: &EquilibriumResult,
    h: f64,
    old: &[Minimum],
    new: &[Minimum],
) -> Result<Vec<Candidate>> {
    let c = &left.compiled;
    let mut candidates = vec![];
    for (i, s) in c.solids().iter().enumerate() {
        if s.column.is_none() || point(left).present[i] {
            continue;
        }
        let a = -rows::solid_affinity(c, point(left), i)?;
        let b = -rows::solid_affinity(&right.compiled, point(right), i)?;
        if a > 0. && b <= 0. {
            candidates.push(Candidate {
                kind: Transition::SolidAppears,
                ordinal: i,
                step: h * a / (a - b),
                appearance: None,
            });
        }
    }
    for m in new {
        require(m.distance.abs() > m.error, "unresolved_trial")?;
    }
    for m in new {
        if m.distance < 0. {
            let a = old
                .iter()
                .find(|p| p.lineage == m.lineage && p.distance > p.error)
                .ok_or_else(|| refused("missing positive stationary distance"))?;
            let witness = AppearanceWitness {
                bracket,
                lineage: m.lineage,
                positive: a.clone(),
                negative: m.clone(),
            };
            let existing = candidates.iter_mut().find(|candidate| {
                candidate.appearance.as_ref().is_some_and(|w| {
                    w.positive.trial.phase.kind != a.trial.phase.kind
                        && coincident(&w.positive, a)
                        && coincident(&w.negative, m)
                })
            });
            let candidate = Candidate {
                kind: Transition::FluidAppears,
                ordinal: c.phases().len(),
                step: h * witness.positive.distance
                    / (witness.positive.distance - witness.negative.distance),
                appearance: Some(witness),
            };
            if let Some(previous) = existing {
                if matches!(
                    (a.trial.phase.kind, a.trial.quantities["density_side"]),
                    (PhaseKind::Liquid, 1.) | (PhaseKind::Vapor, -1.)
                ) {
                    *previous = candidate;
                }
            } else {
                candidates.push(candidate);
            }
        }
    }
    Ok(candidates)
}
fn record(run: &mut Run<'_>, r: EquilibriumResult) -> Record {
    // A converged section supersedes any earlier corrector rejection.
    run.out.cause = None;
    let id = Record::Auxiliary(run.out.arc.auxiliary.len());
    run.out.arc.auxiliary.push(r);
    run.out.arc.log.last_mut().unwrap().result = Some(id);
    id
}

/// Keep the refusal on its attempt unless it already has a more specific
/// cause, such as a corrector failure. The path copy lasts until recovery.
fn refuse(run: &mut Run<'_>, e: DeclaredError) {
    if let Some(log) = run.out.arc.log.last_mut()
        && log.failure.is_none()
    {
        log.failure = Some(e.clone());
    }
    run.out.failure = Some(e);
}

/// A provisional endpoint has a single identity in the result ledger.
/// Move it to the admitted prefix only after every monitor has qualified it.
fn promote(run: &mut Run<'_>, monitor: &mut MonitorEvidence, id: Record) -> Record {
    let next = Record::Accepted(run.out.states.len());
    let r = run.out.arc.auxiliary.pop().unwrap();
    debug_assert_eq!(id, Record::Auxiliary(run.out.arc.auxiliary.len()));
    let q = r.coordinates()[r.compiled.layout().column(run.o.initial_axis).unwrap()];
    run.out.accept(q, r);
    for log in run.out.arc.log.iter_mut().rev() {
        if log.result == Some(id) {
            log.result = Some(next);
        }
        if matches!(
            log.operation,
            Operation::Step | Operation::Bound | Operation::Target | Operation::Handoff
        ) {
            break;
        }
    }
    monitor.relabel(id, next);
    run.out.arc.bracket = None;
    run.out.failure = None;
    next
}

fn shadow_pin(c: &CompiledSystem, at: &PhasePoint, m: &Minimum) -> Result<CompiledSystem> {
    // The shadow chemical and pressure rows depend on the solved intensives
    // and multipliers. A feed lever enters through their tangent.
    let mut phases = with_trial(c, m, AmountKind::Pinned(0.));
    let top = DeclaredTopology::new(phases.remove(0), phases)?;
    let mut a = c.inputs().clone();
    a.specification = c.path.as_ref().unwrap().physical.clone();
    if c.condition().is_none()
        && let Some(floor) = c.path.as_ref().and_then(|p| p.composition_floor)
    {
        // The extra pin replaces the section. Keep both simplex levers at
        // fixed T,P (or the single lever and free intensive on a binary).
        let pin = crate::compile::compile_locus(
            c.model(),
            &top,
            &a,
            None,
            crate::layout::loci::Locus {
                floor,
                section: None,
            },
        )?;
        require(pin.b() == c.b(), "different conserved basis")?;
        return Ok(pin);
    }
    // Ordinary feed paths need an intensive column for the shadow pin.
    // Its contraction is zero when the physical intensive is fixed.
    let spec = &mut a.specification;
    if !spec.targets.is_empty() {
        // Flash targets constrain the physical tangent only. Evaluate the
        // stationary distance at its live T and P, releasing T below if moving.
        spec.targets.clear();
        spec.temperature = Intensive::Fixed(at.temperature);
        spec.pressure = Intensive::Free(Some(at.pressure));
    } else if spec.pressure.is_free()
        || (!spec.temperature.is_free() && c.layout().column(Temperature).is_some())
    {
        require(!spec.temperature.is_free(), "no intensive for shadow pin")?;
        spec.temperature = Intensive::Free(Some(at.temperature));
    } else {
        spec.pressure = Intensive::Free(Some(at.pressure));
    }
    let mut pin = compile_declared(
        c.model(),
        &DeclaredProblem::new(top, a)?.with_solid_calorics(c.solid_calorics().to_vec())?,
    )?;
    require(pin.b() == c.b(), "different conserved basis")?;
    for col in [Temperature, Pressure] {
        if c.layout().column(col).is_some() && pin.layout().column(col).is_none() {
            pin = release_intensive(&pin, col)?;
        }
    }
    Ok(pin)
}

/// The stationary distance can be differentiated on an off-zero shadow
/// without differentiating the minimizer. Relaxation of its internal
/// variables has zero first variation at a stationary point.
fn distance_rate(
    run: &mut Run<'_>,
    r: &EquilibriumResult,
    t: &ArcTangent,
    m: &Minimum,
) -> Result<(f64, f64)> {
    let c = &r.compiled;
    let pin = shadow_pin(c, point(r), m)?;
    let before = run.w.budget_spent();
    run.charge(false)?;
    let y = map_point(&pin, c, r.coordinates(), Some(m))?;
    run.log(Operation::Indicator, m.distance, y.clone(), before);
    let at = rows::prepare_point(&pin, &y, Default::default())?;
    let gradient = shadow_gradient(&pin, &at, Amount(c.phases().len()))?;
    let mut slope = 0.;
    let mut error = 0.;
    for (&col, &a) in pin.layout().columns().iter().zip(&gradient) {
        if let Some(j) = source_col(&pin, c, col) {
            slope += a * t.direction[j];
            error += a.abs() * (t.uncertainty[j] + f64::EPSILON * t.direction[j].abs());
        }
    }
    require(
        slope.is_finite() && error.is_finite(),
        "nonfinite stationary distance rate",
    )?;
    Ok((slope, error))
}

/// Positive samples alone cannot exclude a tangential contact. Subdivide
/// when a descending tangent can reach zero and the far side is ascending.
fn possible_contact(
    run: &mut Run<'_>,
    left: &EquilibriumResult,
    right: &EquilibriumResult,
    h: f64,
    old: &[Minimum],
    new: &[Minimum],
) -> Result<Option<ContactBracket>> {
    if left.compiled.condition().is_some() {
        return Ok(None);
    }
    let t = run.out.arc.tangents.last().unwrap().clone();
    for a in old {
        let Some(b) = new
            .iter()
            .find(|b| b.lineage == a.lineage && b.distance >= -b.error)
        else {
            continue;
        };
        let (v, err) = distance_rate(run, left, &t, a)?;
        if v < -err && a.distance - a.error + h * (v - err) <= 0. {
            let next = run.tangent(right, Some(&t))?;
            let (w, error) = distance_rate(run, right, &next, b)?;
            if w > error && b.distance - b.error <= h * (w + error) {
                let start = run.out.arc.distance.last().copied().unwrap();
                return Ok(Some(ContactBracket {
                    lineage: a.lineage,
                    bracket: run.out.arc.bracket.unwrap(),
                    slopes: [v, w],
                    errors: [err, error],
                    distance: [start, start + h],
                }));
            }
        }
    }
    Ok(None)
}

fn classify_sides(incoming: f64, in_error: f64, outgoing: f64, out_error: f64) -> EventStatus {
    if incoming.abs() <= in_error || outgoing.abs() <= out_error {
        EventStatus::Grazing
    } else if incoming > 0. || outgoing < 0. {
        EventStatus::InconsistentSide
    } else {
        EventStatus::Located
    }
}

fn locate(run: &mut Run<'_>, e: &Candidate, right: Option<Record>, h: f64) -> Result<PathEvent> {
    let index = run.out.states.len() - 1;
    let left = run.out.states[index].clone();
    let c = &left.compiled;
    let t = run.out.arc.tangents[index].clone();
    let (pin, out) = charts(c, e)?;
    let mut step = e.step;
    if let Some(m) = e.minimum() {
        let (rate, error) = distance_rate(run, &left, &t, m)?;
        let estimate = -m.distance / rate;
        if rate < -error && estimate <= h {
            step = estimate;
        }
    }
    if let SolidAmount(i) = e.col()
        && e.appears()
    {
        let before = run.w.budget_spent();
        run.charge(false)?;
        let at = point(&left);
        run.log(Operation::Indicator, step, at.point.clone(), before);
        let s = rows::evaluate_row_series(
            c,
            at,
            &[at.point.clone(), t.direction.clone()],
            &vec![0.; rows::control_width(c)],
        )?;
        if let Some((_, err)) = s.unavailable {
            return Err(err);
        }
        let estimate = -s.solid_affinity[0][i] / s.solid_affinity[1][i];
        if estimate > 0. && estimate <= h {
            step = estimate;
        }
    }
    let seed = projected(point(&left), &t, step);
    let mut start = StartPoint::coordinates(map_point(&pin, c, &seed.coordinates, e.minimum())?);
    start.anchors = seed.anchors;
    if let Some(m) = e.minimum() {
        start
            .anchors
            .push(m.trial.quantities["molar_density_mol_m3"]);
    }
    let q = start.coordinates[pin.layout().column(run.o.initial_axis).unwrap()];
    run.check()?;
    let result = run.correct(&pin, &start, Operation::Boundary, q);
    if !result.as_ref().is_ok_and(admitted) {
        let stop = run.reject(q, result)?;
        if let Some(id) = right.or(run.out.arc.log.last().unwrap().result) {
            run.out.arc.bracket = Some([Record::Accepted(index), id]);
        }
        return Err(refused(("boundary correction", stop)));
    }
    let r = result?;
    let id = record(run, r.clone());
    let bracket = [Record::Accepted(index), right.unwrap_or(id)];
    run.out.arc.bracket = Some(bracket);
    let y = map_point(c, &pin, r.coordinates(), None)?;
    let progress = project(&y, left.coordinates(), &border(&t));
    require(
        progress > 0.
            && progress
                <= if right.is_some() {
                    h + run.o.resolution
                } else {
                    2. * h
                },
        "boundary left local projection",
    )?;
    let at = point(&r);
    require(admissible(&pin, at)?, "earlier solid event")?;
    require(!swapped(point(&left), at), "boundary identity swap")?;
    require(
        within_bounds(run.o, &pin, at),
        "boundary outside control bounds",
    )?;
    for (rho, anchor) in densities(at).iter().zip(&start.anchors) {
        require(
            (rho / anchor).ln().abs() <= policy::DENSITY_ANCHOR_LOG_WINDOW.value,
            "boundary density branch",
        )?;
    }
    let before = run.w.budget_spent();
    run.charge(false)?;
    run.log(Operation::Indicator, q, r.coordinates().to_vec(), before)
        .result = Some(id);
    let gradient = shadow_gradient(&pin, at, e.col())?;
    let before = side(run, &r, c, e, Some(&t), &gradient)?;
    let after = side(run, &r, &out, e, None, &gradient)?;
    let status = classify_sides(before.slope, before.error, after.slope, after.error);
    let mut shadow = vec![0.; out.layout().unknown_count()];
    for (&col, &g) in pin.layout().columns().iter().zip(&gradient) {
        if let Some(j) = source_col(&pin, &out, col) {
            shadow[j] = g;
        }
    }
    Ok(PathEvent {
        shadow,
        transition: e.kind,
        ordinal: e.ordinal,
        lineage: e.appearance.as_ref().map(|a| a.lineage),
        bracket,
        located: id,
        distance: run.out.arc.distance[index] + progress,
        before,
        after,
        status,
        restart: None,
        cause: None,
        fixed_solid: None,
        fixed_fluid: None,
    })
}

/// Evaluate the analytical stationary shadow on the *corrected* outgoing
/// displacement. At the zero, stationarity eliminates the shadow coordinates.
fn shadow_action(event: &PathEvent, at: &PhasePoint) -> f64 {
    event
        .shadow
        .iter()
        .zip(&at.point)
        .zip(&event.after.center.point)
        .map(|((&g, &x), &base)| g * (x - base))
        .sum()
}

fn within_bounds(o: &ArclengthRequest, c: &CompiledSystem, at: &PhasePoint) -> bool {
    c.layout()
        .columns()
        .iter()
        .zip(&at.point)
        .all(|(&col, &x)| {
            o.bounds(c, col).is_none_or(|[lo, hi]| {
                let error = c.inputs().policy.tolerances.row * (hi - lo);
                x >= lo - error && x <= hi + error
            })
        })
}

// A converged section can still be unusable for a restart or a reverse step.
fn section_refusal(
    o: &ArclengthRequest,
    c: &CompiledSystem,
    at: &PhasePoint,
    next: &PhasePoint,
) -> Result<Option<&'static str>> {
    Ok(if swapped(at, next) {
        Some("swapped phases")
    } else if !within_bounds(o, c, next) {
        Some("outside bounds")
    } else if !admissible(c, next)? {
        Some("inadmissible solid affinity")
    } else {
        None
    })
}

fn refuse_geometry(r: &mut EquilibriumResult, reason: impl std::fmt::Debug) {
    r.failure = Some(refused(reason));
    r.success = false;
}

fn restart(
    run: &mut Run<'_>,
    event: &mut PathEvent,
    mut h: f64,
    options: Option<&MonitorOptions>,
    monitor: &mut MonitorEvidence,
) -> Result<Option<Vec<Minimum>>> {
    let c = &event.after.declaration;
    let at = &event.after.center;
    let base = &at.point;
    let previous = if options.is_some() && event.transition == Transition::FluidDisappears {
        let seed = monitor.departing(run.out.result(event.located), event.ordinal)?;
        event.lineage = Some(seed.lineage);
        vec![seed]
    } else {
        vec![]
    };
    let t = &event.after.tangent;
    let (limit, hit) = run.o.step_limit(c, at, t, h);
    if hit.is_some() {
        h = limit / 2.;
    }
    // path.failure is historical. Only this attempted restart can determine
    // its side classification and cause.
    let mut unresolved_trial = false;
    for retry in 0..=run.o.options.max_retries_per_step {
        if h < run.o.options.minimum_step {
            break;
        }
        unresolved_trial = false;
        event.cause = None;
        let start = projected(at, t, h);
        let q = start.coordinates[c.layout().column(run.o.initial_axis).unwrap()];
        let cell = c.with_section(Section {
            normal: border(t),
            origin: start.coordinates.clone(),
        })?;
        run.check()?;
        let mut result = run.correct(&cell, &start, Operation::Handoff, q);
        if let Ok(r) = &mut result
            && admitted(r)
            && let Some(reason) = section_refusal(run.o, c, at, point(r))?
        {
            refuse_geometry(r, ("restart", reason));
        }
        if let Ok(r) = &result
            && admitted(r)
        {
            let pt = point(r);
            let side = match event.transition {
                Transition::SolidAppears => {
                    pt.point[c.solids()[event.ordinal].column.unwrap()] / pt.feed_total
                }
                Transition::FluidAppears => pt.phases[event.ordinal].amount / pt.feed_total,
                Transition::SolidExhausts => -rows::solid_affinity(c, pt, event.ordinal)?,
                Transition::FluidDisappears => shadow_action(event, pt),
            };
            let id = record(run, r.clone());
            let mut next_minima = vec![];
            let mut qualified =
                side > event.after.error * h && project(&pt.point, base, &border(t)) > 0.;
            if qualified && let Some(m) = options {
                match monitor.update(run, m, id, r, &previous, true) {
                    Ok(values) => {
                        qualified = values.iter().all(|v| v.distance > v.error);
                        next_minima = values;
                    }
                    Err(e @ (DeclaredError::DriverDefect(_) | DeclaredError::Budget(_))) => {
                        return Err(e);
                    }
                    Err(e) => {
                        qualified = false;
                        unresolved_trial = true;
                        event.cause = Some(e.clone());
                        refuse(run, e);
                    }
                }
            }
            if qualified {
                let next = run.tangent(r, Some(t))?;
                run.out.arc.tangents.push(next);
                run.out.arc.distance.push(event.distance + h);
                event.restart = Some(promote(run, monitor, id));
                event.status = EventStatus::Crossed;
                run.out.arc.bracket = None;
                return Ok(Some(next_minima));
            }
        } else {
            run.reject(q, result)?;
            event.cause = run.out.failure.clone();
        }
        run.check()?;
        if retry == run.o.options.max_retries_per_step {
            run.out.arc.exhausted = Some(ArcLimit::Retries);
            break;
        }
        h /= 2.;
        run.out.retries += 1;
    }
    event.status = if unresolved_trial {
        EventStatus::UnresolvedTrial
    } else {
        EventStatus::InconsistentSide
    };
    Ok(None)
}

enum Interval {
    Reached(Minimum, f64),
    Fold {
        seed: Minimum,
        step: f64,
        negative: f64,
        scanned_left: Option<Vec<Minimum>>,
    },
}

fn strongest_negative(found: &[Minimum]) -> Option<usize> {
    found
        .iter()
        .enumerate()
        .filter(|(_, m)| m.distance < -m.error)
        .min_by(|(_, a), (_, b)| a.distance.total_cmp(&b.distance))
        .map(|(i, _)| i)
}

// A missing lineage after a successful update means positive retirement
// and a completed Full scan. Only a clean scan permits a forward restart.
fn backtracked(found: &[Minimum], lineage: usize) -> Result<Option<usize>> {
    require(
        found.iter().all(|m| m.distance.abs() > m.error),
        "unresolved backtrack",
    )?;
    Ok(found
        .iter()
        .position(|p| p.lineage == lineage)
        .or_else(|| strongest_negative(found)))
}

/// Keep the projection of the accepted interval fixed while approaching the
/// earlier section from the known lineage. A positive intermediate sample
/// does not qualify the accepted state at the other end of the interval.
fn track_interval(
    run: &mut Run<'_>,
    evidence: &mut SegmentResult,
    options: &MonitorOptions,
    i: usize,
    mut right: Record,
    mut m: Minimum,
) -> Result<Interval> {
    let left = Record::Accepted(i);
    let state = run.out.states[i].clone();
    let at = point(&state);
    let tangent = run.out.arc.tangents[i].clone();
    let normal = border(&tangent);
    run.out.arc.bracket = Some([left, right]);
    let mut end = project(run.out.result(right).coordinates(), &at.point, &normal);
    require(positive(end), "lost reverse projection")?;
    let mut step = end;
    let mut retries = 0;
    let mut refinements = 0;
    let withdrawn = evidence.metastable.contains(&right);
    loop {
        let q = end - step;
        let trial = if q == 0. {
            Ok(left)
        } else {
            let start = projected(at, &tangent, q);
            let cell = state.compiled.with_section(Section {
                normal: normal.clone(),
                origin: start.coordinates.clone(),
            })?;
            let mut result = run.correct(&cell, &start, Operation::Step, q);
            if let Ok(r) = &mut result
                && admitted(r)
            {
                let reason = section_refusal(run.o, &cell, at, point(r))?;
                let distance = project(r.coordinates(), &at.point, &normal);
                if let Some(reason) = reason.or_else(|| {
                    (!(distance > 0. && distance < end)).then_some("outside open interval")
                }) {
                    refuse_geometry(r, (reason, "distance, end", distance, end));
                }
            }
            if result.as_ref().is_ok_and(admitted) {
                Ok(record(run, result?))
            } else {
                let stop = run.reject(q, result)?;
                Err(run.out.failure.clone().unwrap_or_else(|| refused(stop)))
            }
        };
        let tracked = trial.and_then(|id| {
            let r = run.out.result(id).clone();
            let mut found =
                evidence
                    .monitor
                    .update(run, options, id, &r, std::slice::from_ref(&m), false)?;
            let next = backtracked(&found, m.lineage)?.map(|index| found.swap_remove(index));
            Ok((id, next, found))
        });
        match tracked {
            Ok((id, None, found)) => {
                return Ok(Interval::Fold {
                    seed: m,
                    step: end,
                    negative: project(run.out.result(right).coordinates(), &at.point, &normal),
                    scanned_left: (id == left).then_some(found),
                });
            }
            Ok((Record::Accepted(_), Some(next), _)) => return Ok(Interval::Reached(next, step)),
            Ok((id, Some(next), _)) => {
                if next.distance < -next.error {
                    evidence.metastable.push(id);
                    right = id;
                    run.out.arc.bracket = Some([left, right]);
                } else {
                    run.out.arc.bracket = Some([id, right]);
                }
                m = next;
                end = q;
                if end - step < run.o.options.minimum_step {
                    step = end;
                }
                retries = 0;
            }
            Err(e @ (DeclaredError::Budget(_) | DeclaredError::DriverDefect(_))) => return Err(e),
            Err(e) => {
                if let Some(log) = run.out.arc.log.last_mut() {
                    log.failure = Some(e.clone());
                }
                // With the original prefix intact a failed solve can still be
                // retried forward. Refine an identity jump from the known
                // minimum, and always do so once a section was withdrawn.
                if !withdrawn
                    && refinements == 0
                    && trial_status(&e) != EventStatus::AmbiguousIdentity
                {
                    return Err(e);
                }
                let limit = refinements >= run.o.max_refinements
                    || retries >= run.o.options.max_retries_per_step;
                let next_step = step / 2.;
                let too_small = next_step < run.o.options.minimum_step;
                if (limit || too_small)
                    && trial_status(&e) == EventStatus::AmbiguousIdentity
                    && let Some(next) = evidence.monitor.relocated(
                        left,
                        &m,
                        state.compiled.inputs().policy.tolerances.row,
                    )
                {
                    return Ok(Interval::Reached(next, step));
                }
                if limit {
                    run.out.arc.exhausted = Some(if refinements >= run.o.max_refinements {
                        ArcLimit::Refinements
                    } else {
                        ArcLimit::Retries
                    });
                    return Err(e);
                }
                step = next_step;
                if too_small {
                    run.out.cause = Some(Stop::StepTooSmall);
                    return Err(e);
                }
                run.out.retries += 1;
                retries += 1;
                refinements += 1;
            }
        }
    }
}

struct Restart {
    seed: Minimum,
    through: f64,
}

struct Backtrack {
    minima: Vec<Minimum>,
    step: f64,
    restart: Option<Restart>,
}

// A reverse scan can rediscover a minimum already tracked at the left
// section. Keep the original lineage for the next forward trial.
fn merge_minima(minima: &mut Vec<Minimum>, found: Vec<Minimum>) {
    for m in found {
        if !minima.iter().any(|p| same_minimum(&p.trial, &m.trial)) {
            minima.push(m);
        }
    }
}

/// Withdraw every accepted negative section before restarting on the positive side.
fn backtrack(
    run: &mut Run<'_>,
    evidence: &mut SegmentResult,
    options: &MonitorOptions,
    mut right: Record,
    negative: &Minimum,
    current: &[Minimum],
) -> Result<Backtrack> {
    let start = match evidence.events.last().and_then(|e| e.restart) {
        Some(Record::Accepted(i)) => i,
        _ => 0,
    };
    let end = run.out.states.len();
    let mut m = negative.clone();
    let mut width = f64::INFINITY;
    for i in (start..end).rev() {
        let left = Record::Accepted(i);
        let (mut minima, step, restart) = match track_interval(run, evidence, options, i, right, m)?
        {
            Interval::Fold {
                seed,
                step,
                negative,
                scanned_left,
            } => {
                let previous = if i + 1 == end { current } else { &[] };
                let minima = if let Some(found) = scanned_left {
                    let mut minima = previous.to_vec();
                    merge_minima(&mut minima, found);
                    minima
                } else {
                    let parent = run.out.states[i].clone();
                    evidence
                        .monitor
                        .update(run, options, left, &parent, previous, true)?
                };
                (
                    minima,
                    step,
                    Some(Restart {
                        seed,
                        through: run.out.arc.distance[i] + negative,
                    }),
                )
            }
            Interval::Reached(next, step) if next.distance > next.error => {
                if i + 1 == end {
                    return Ok(Backtrack {
                        minima: vec![next],
                        step,
                        restart: None,
                    });
                }
                width = width.min(step);
                // A weaker descent at the original scan can cross earlier.
                let parent = run.out.states[i].clone();
                let minima = evidence
                    .monitor
                    .update(run, options, left, &parent, &[next], true)?;
                (minima, width, None)
            }
            Interval::Reached(next, _) => (vec![next], width, None),
        };
        let Some(negative) = strongest_negative(&minima) else {
            return Ok(Backtrack {
                minima,
                step,
                restart,
            });
        };
        m = minima.swap_remove(negative);
        right = run.demote_last();
        evidence.metastable.push(right);
        evidence.relabel(Record::Accepted(i), right);
    }
    Err(refused("missing positive history"))
}

fn trial_status(e: &DeclaredError) -> EventStatus {
    if matches!(e, DeclaredError::InvalidInput(s) if s.starts_with("ambiguous minimum identity")) {
        EventStatus::AmbiguousIdentity
    } else {
        EventStatus::UnresolvedTrial
    }
}

fn handoff(
    run: &mut Run<'_>,
    o: &SegmentRequest,
    evidence: &mut SegmentResult,
    event: PathEvent,
    step: f64,
    subsets: &mut usize,
) -> Result<std::ops::ControlFlow<Stop, Vec<Minimum>>> {
    use std::ops::ControlFlow::{Break, Continue};
    evidence.competing.clear();
    evidence.competing_lineages.clear();
    evidence.status = Some(event.status);
    run.out.failure = None;
    evidence.events.push(event);
    let count = evidence.events.len();
    let event = evidence.events.last_mut().unwrap();
    let c = &event.before.declaration;
    if event.status != EventStatus::Located {
        return Ok(Break(Stop::Stalled));
    }
    if matches!(
        event.transition,
        Transition::SolidAppears | Transition::SolidExhausts
    ) && !c.inputs().specification.temperature.is_free()
        && !c.inputs().specification.pressure.is_free()
    {
        let pin = run.out.result(event.located).clone();
        let actions = fixed_solid_action(run, &pin, &event.before, subsets)?;
        use super::BoundaryStatus;
        event.status = match actions.event.status {
            BoundaryStatus::Transverse if actions.before.is_some() && actions.after.is_some() => {
                EventStatus::Located
            }
            BoundaryStatus::BudgetTruncated => {
                run.out.arc.exhausted = Some(ArcLimit::Subsets);
                EventStatus::Unlocated
            }
            BoundaryStatus::GrazingEvent => EventStatus::Grazing,
            BoundaryStatus::InconsistentEventSide => EventStatus::InconsistentSide,
            _ => EventStatus::Simultaneous,
        };
        event.fixed_solid = Some(actions);
        evidence.status = Some(event.status);
        if run.out.arc.exhausted.is_some() {
            return Ok(Break(Stop::BudgetExhausted));
        }
        if event.status != EventStatus::Located {
            return Ok(Break(Stop::Stalled));
        }
    }
    if matches!(
        event.transition,
        Transition::FluidAppears | Transition::FluidDisappears
    ) && !c.inputs().specification.temperature.is_free()
        && !c.inputs().specification.pressure.is_free()
    {
        let pin = run.out.result(event.located).clone();
        let before = run.w.budget_spent();
        run.charge(false)?;
        run.log(
            Operation::Indicator,
            event.distance,
            pin.coordinates().to_vec(),
            before,
        )
        .factorizations = 2;
        let state = crate::sensitivity::QualifiedState::new(&pin.compiled, pin.coordinates());
        let actions = crate::sensitivity::boundary_actions(
            &state,
            event.ordinal,
            &[],
            &feed_direction(&event.before),
        )?;
        if actions.status != super::BoundaryStatus::Transverse {
            event.status = EventStatus::InconsistentSide;
            evidence.status = Some(event.status);
            return Ok(Break(Stop::Stalled));
        }
        let before = run.w.budget_spent();
        run.charge(false)?;
        run.log(
            Operation::Indicator,
            event.distance,
            pin.coordinates().to_vec(),
            before,
        )
        .factorizations = 1;
        let radii =
            crate::sensitivity::boundary_radii(&state, &[], false, None).map_err(refused)?;
        let was_present = event.transition == Transition::FluidDisappears;
        for (side, present) in [
            (&mut event.before, was_present),
            (&mut event.after, !was_present),
        ] {
            let before = run.w.budget_spent();
            run.charge(false)?;
            run.log(
                Operation::Indicator,
                event.distance,
                pin.coordinates().to_vec(),
                before,
            )
            .factorizations = 2;
            let indicator = crate::sensitivity::boundary_indicator(
                &state,
                Some(event.ordinal),
                present,
                None,
                &feed_direction(side),
                &radii,
                None,
            )?;
            side.error += indicator.error();
            if indicator.slope.abs() <= side.error || side.slope.abs() <= side.error {
                event.status = EventStatus::Grazing;
                evidence.status = Some(event.status);
                return Ok(Break(Stop::Stalled));
            }
            require(
                (indicator.slope - side.slope).abs() <= side.error,
                "inconsistent fixed-TP and path indicator",
            )?;
        }
        event.fixed_fluid = Some(actions);
    }
    if o.policy == EventPolicy::Stop {
        return Ok(Break(Stop::ReachedTarget));
    }
    if count >= o.max_branches {
        run.out.arc.exhausted = Some(ArcLimit::Branches);
        return Ok(Break(Stop::BudgetExhausted));
    }
    let Some(next) = restart(run, event, step, o.monitor.as_ref(), &mut evidence.monitor)? else {
        evidence.status = Some(event.status);
        return Ok(Break(if run.out.arc.exhausted.is_some() {
            Stop::BudgetExhausted
        } else {
            Stop::Stalled
        }));
    };
    evidence.status = Some(event.status);
    Ok(Continue(next))
}

/// The removed phase is stationary at the junction. Its own coordinates
/// cancel from the first variation, leaving T, P and shared multipliers.
fn outgoing(
    run: &mut Run<'_>,
    c: &CompiledSystem,
    pin: &EquilibriumResult,
    removed: usize,
) -> Result<(f64, f64)> {
    let before = run.w.budget_spent();
    run.charge(false)?;
    let g = shadow_gradient(&pin.compiled, point(pin), Amount(removed))?;
    run.log(Operation::Indicator, 0., pin.coordinates().to_vec(), before);
    let tangent = &mut run.out.arc.tangents[0];
    let mut slope = 0.;
    let mut err = 0.;
    for (&col, a) in pin.compiled.layout().columns().iter().zip(g) {
        if matches!(col, Temperature | Pressure | MoietyDual(_))
            && let Some(j) = c.layout().column(col)
        {
            slope += a * tangent.direction[j];
            err += a.abs() * (tangent.uncertainty[j] + f64::EPSILON * tangent.direction[j].abs());
        }
    }
    if slope < 0. {
        for x in tangent.direction.iter_mut().chain(&mut tangent.density) {
            *x = -*x;
        }
    }
    Ok((slope.abs(), err))
}

fn follow(
    run: &mut Run<'_>,
    c: &CompiledSystem,
    start: &StartPoint,
    o: &SegmentRequest,
    evidence: &mut SegmentResult,
    incident: Option<(&EquilibriumResult, usize)>,
) -> Result<Stop> {
    let mut subsets = o.max_subsets;

    let axis = run.o.initial_axis;
    let q = start.coordinates[c.layout().column(axis).unwrap()];
    let seed = run.correct(c, start, Operation::Seed, q);
    if !seed.as_ref().is_ok_and(admitted) {
        return run.reject(q, seed);
    }
    let r = seed?;
    if !within_bounds(run.o, c, point(&r)) || !admissible(c, point(&r))? {
        record(run, r);
        return Err(refused("inadmissible segment seed"));
    }
    run.accept(r.clone(), 0.)?;
    if let Some((pin, i)) = incident {
        let (slope, err) = outgoing(run, c, pin, i)?;
        evidence.incident_slope = Some((slope, err));
        require(slope > err, "unresolved removed-phase slope")?;
        evidence.monitor.removed = Some(Removed::new(pin, i));
    }
    let mut minima = if let Some(m) = &o.monitor {
        evidence
            .monitor
            .update(run, m, Record::Accepted(0), &r, &[], true)
            .inspect_err(|_| {
                evidence.status = Some(EventStatus::UnresolvedTrial);
            })?
    } else {
        vec![]
    };
    let removed = evidence.monitor.removed.as_ref();
    if minima.iter().any(|m| {
        m.distance <= m.error && (m.distance < -m.error || !removed.is_some_and(|p| p.matches(m)))
    }) {
        evidence.status = Some(
            if c.condition().is_some() && minima.iter().any(|m| m.distance < -m.error) {
                EventStatus::CriticalCandidate
            } else {
                EventStatus::UnresolvedTrial
            },
        );
        return Err(refused("initial stationary distance not positive"));
    }
    let mut step = run.o.options.initial_step.min(run.o.maximum_step);
    // The trial is a seed for one attempt only. The obligation to scan
    // through the known descent survives both retries and accepted steps.
    let mut restart_seed = None;
    let mut through: f64 = 0.;
    'steps: for _ in 0..run.o.options.max_steps {
        run.check()?;
        let index = run.out.states.len() - 1;
        let left = run.out.states[index].clone();
        let c = &left.compiled;
        let l = c.layout();
        let at = point(&left);
        let t = run.out.arc.tangents[index].clone();
        let mut speed = t.density.iter().map(|v| v.abs()).fold(0., f64::max);
        // A removed vapor can move much faster than either liquid.
        // Its dilute limit has d ln rho = d ln P - d ln T. Keep that
        // predictor inside the same anchor window as the present phases.
        if minima
            .iter()
            .any(|m| m.trial.phase.kind == PhaseKind::Vapor)
        {
            let rate = |axis| l.column(axis).map_or(0., |j| t.direction[j] / at.point[j]);
            speed = speed.max((rate(Pressure) - rate(Temperature)).abs());
        }
        // Only unresolved monitor or locator evidence survives a retry.
        let mut unresolved_interval = (evidence.status, run.out.arc.bracket);
        for retry in 0..=run.o.options.max_retries_per_step {
            (evidence.status, run.out.arc.bracket) = unresolved_interval;
            let seed = restart_seed.take();
            if seed.is_none() {
                step = step.min(0.9 * policy::DENSITY_ANCHOR_LOG_WINDOW.value / speed);
            }
            let (mut h, mut hit) = run.o.step_limit(c, at, &t, step);
            if h == 0. {
                return Ok(Stop::LeftDomain);
            }
            let mut events = predicted(c, at, &t, h);
            let mut right = None;
            if events.is_empty() {
                let mut start = projected(at, &t, h);
                let mut section = Section {
                    normal: border(&t),
                    origin: start.coordinates.clone(),
                };
                let mut op = Operation::Step;
                if let Some((j, value, kind)) = hit {
                    section.normal.fill(0.);
                    section.normal[j] = t.metric[j].sqrt();
                    section.origin[j] = value;
                    op = kind;
                    start.coordinates = projected(at, &t, h / 2.).coordinates;
                }
                let mut cell = c.with_section(section)?;
                cell.path.as_mut().unwrap().provisional = true;
                let q = start.coordinates[l.column(axis).unwrap()];
                let mut result = run.correct(&cell, &start, op, q);
                if hit.is_none()
                    && let Ok(r) = &result
                    && admitted(r)
                    && let Some((f, j, value, kind)) = run.o.crossing(c, at, point(r))
                {
                    let id = record(run, r.clone());
                    run.out.arc.bracket = Some([Record::Accepted(index), id]);
                    let mut normal = vec![0.; at.point.len()];
                    normal[j] = t.metric[j].sqrt();
                    let mut origin = at.point.clone();
                    origin[j] = value;
                    cell = cell.with_section(Section { normal, origin })?;
                    op = kind;
                    hit = Some((j, value, kind));
                    start = projected(at, &t, h * f);
                    run.check()?;
                    result = run.correct(&cell, &start, op, value);
                }
                if let Ok(r) = &mut result
                    && admitted(r)
                {
                    let exchanged = swapped(at, point(r));
                    let bounded = within_bounds(run.o, c, point(r));
                    let progress = project(r.coordinates(), &at.point, &border(&t));
                    if exchanged {
                        evidence.status = Some(EventStatus::AmbiguousIdentity);
                    }
                    let moved = progress > 0.;
                    if exchanged || !bounded || !moved {
                        refuse_geometry(
                            r,
                            (
                                "segment: swapped, within_bounds, progress",
                                exchanged,
                                bounded,
                                progress,
                            ),
                        );
                    }
                }
                if result.as_ref().is_ok_and(admitted) {
                    let mut r = result?;
                    r.compiled.path.as_mut().unwrap().provisional = false;
                    let id = record(run, r.clone());
                    right = Some(id);
                    run.out.arc.bracket = Some([Record::Accepted(index), id]);
                    let progress = project(r.coordinates(), &at.point, &border(&t));
                    let scan = if let Some(m) = &o.monitor {
                        let mut previous;
                        let tracked = if let Some(seed) = seed {
                            previous = minima.clone();
                            previous.push(seed);
                            &previous
                        } else {
                            &minima
                        };
                        evidence.monitor.update(
                            run,
                            m,
                            id,
                            &r,
                            tracked,
                            run.out.arc.distance[index] < through
                                || hit.is_some()
                                || (index + 1).is_multiple_of(m.cadence)
                                || index + 1 == run.o.options.max_steps,
                        )
                    } else {
                        Ok(vec![])
                    };
                    let mut contact = false;
                    match scan.and_then(|new| {
                        let mut descending: Vec<_> =
                            new.iter().filter(|m| m.distance < -m.error).collect();
                        // Trace the strongest descent first. A shallow local
                        // minimum can merge with its parent in the withdrawn
                        // tail. Only the subsequent forward trace selects an event.
                        descending.sort_by(|a, b| a.distance.total_cmp(&b.distance));
                        for m in descending {
                            if !minima.iter().any(|p| p.lineage == m.lineage) {
                                let monitor = o.monitor.as_ref().unwrap();
                                let back = backtrack(run, evidence, monitor, id, m, &minima)
                                    .inspect_err(|_| evidence.metastable.push(id))?;
                                if let Some(Restart {
                                    mut seed,
                                    through: limit,
                                }) = back.restart
                                {
                                    evidence.metastable.push(id);
                                    seed.lineage = evidence.monitor.fresh_lineage();
                                    restart_seed = Some(seed);
                                    through = limit;
                                    step = back.step;
                                    minima = back.minima;
                                    return Ok((vec![], vec![]));
                                }
                                if run.out.states.len() <= index {
                                    evidence.metastable.push(id);
                                    step =
                                        step.min((back.step / 2.).max(run.o.options.minimum_step));
                                    minima = back.minima;
                                    return Ok((vec![], vec![]));
                                }
                                run.out.arc.bracket = Some([Record::Accepted(index), id]);
                                merge_minima(&mut minima, back.minima);
                            }
                        }
                        if let Some(turn) =
                            possible_contact(run, &left, &r, progress, &minima, &new)?
                        {
                            evidence.contacts.push(turn);
                            contact = true;
                        } else {
                            // Refinement can reach the distance uncertainty band before
                            // it reaches the positive-slope half of this same bracket.
                            let pos = run.out.arc.distance[index] + progress;
                            contact = new.iter().any(|m| {
                                m.distance.abs() <= m.error
                                    && evidence.contacts.iter().any(|turn| {
                                        turn.lineage == m.lineage
                                            && (turn.distance[0]..=turn.distance[1]).contains(&pos)
                                    })
                            });
                        }
                        require(!contact, "possible grazing contact")?;
                        Ok((
                            bracketed(
                                [Record::Accepted(index), id],
                                &left,
                                &r,
                                progress,
                                &minima,
                                &new,
                            )?,
                            new,
                        ))
                    }) {
                        Ok(_) if restart_seed.is_some() || run.out.states.len() <= index => {
                            continue 'steps;
                        }
                        Err(e)
                            if run.out.states.len() <= index
                                || run.out.arc.exhausted.is_some()
                                || run.out.cause == Some(Stop::StepTooSmall) =>
                        {
                            evidence.status = Some(trial_status(&e));
                            return Err(e);
                        }
                        Ok((found, new)) if found.is_empty() && admissible(c, point(&r))? => {
                            let error = densities(point(&r))
                                .iter()
                                .zip(&start.anchors)
                                .map(|(v, a)| (v / a).ln().abs())
                                .fold(0., f64::max);
                            let next = run.tangent(&r, Some(&t))?;
                            run.out.arc.tangents.push(next);
                            run.out
                                .arc
                                .distance
                                .push(run.out.arc.distance[index] + progress);
                            promote(run, &mut evidence.monitor, id);
                            let result = if run.o.options.max_retries_per_step == 0 {
                                // No retry is permitted on this trace.
                                run.events().map_err(LocateError::Terminal)
                            } else {
                                run.try_events()
                            };
                            if run.out.states.len() == index + 1 {
                                evidence.relabel(
                                    Record::Accepted(index + 1),
                                    Record::Auxiliary(run.out.arc.auxiliary.len() - 1),
                                );
                            }
                            match result {
                                Err(LocateError::Terminal(e)) => return Err(e),
                                Err(LocateError::Retry(e)) => refuse(run, e),
                                Ok(()) => {
                                    minima = new;
                                    evidence.status = None;
                                    if hit.is_some() {
                                        return Ok(if op == Operation::Target {
                                            Stop::ReachedTarget
                                        } else {
                                            Stop::LeftDomain
                                        });
                                    }
                                    step = run.o.maximum_step.min(
                                        h * 2_f64.min(
                                            (policy::DENSITY_ANCHOR_LOG_WINDOW.value
                                                / (2. * error))
                                                .sqrt(),
                                        ),
                                    );
                                    let distance = run.out.arc.distance[index + 1];
                                    if distance < through {
                                        step = step.min(
                                            (through - distance).max(run.o.options.minimum_step),
                                        );
                                    }
                                    continue 'steps;
                                }
                            }
                        }
                        Ok((found, _)) => {
                            evidence.metastable.push(id);
                            events = found;
                            h = progress;
                        }
                        Err(e @ (DeclaredError::Budget(_) | DeclaredError::DriverDefect(_))) => {
                            return Err(e);
                        }
                        Err(e) => {
                            evidence.status = Some(if contact {
                                EventStatus::Grazing
                            } else {
                                trial_status(&e)
                            });
                            refuse(run, e);
                        }
                    }
                } else {
                    // A refused landing invalidates the provisional crossing bracket.
                    run.out.arc.bracket = unresolved_interval.1;
                    if let Ok(r) = &result {
                        if let TopologyEvent::PhaseDisappearance(i) = r.topology_event
                            && let Some(j) = l.column(Amount(i))
                            && t.direction[j] < -t.uncertainty[j]
                        {
                            events.push(Candidate {
                                kind: Transition::FluidDisappears,
                                ordinal: i,
                                step: (-at.point[j] / t.direction[j]).min(h),
                                appearance: None,
                            });
                        }
                        if matches!(r.topology_event, TopologyEvent::Coalescence(..))
                            && c.phases().len() >= 3
                        {
                            evidence.status = Some(EventStatus::CriticalCandidate);
                            return run.reject(q, result);
                        }
                        if (r.unstable
                            || r.reduced_hessian_equilibrated.is_some() && !r.reduced_hessian_ok)
                            && !run.halves_unstable(
                                &left,
                                r,
                                retry < run.o.options.max_retries_per_step
                                    && retry < run.o.max_refinements,
                                h,
                            )?
                        {
                            run.reject(q, result)?;
                            run.out.arc.lost_minimum =
                                Some(Record::Rejected(run.out.rejected.len() - 1));
                            return Ok(Stop::BranchLost);
                        }
                    }
                    run.reject(q, result)?;
                    run.check()?;
                }
            }
            events.sort_by(|a, b| a.step.total_cmp(&b.step));
            if events.len() > 1 {
                evidence.competing = events.iter().map(|v| (v.kind, v.ordinal)).collect();
                evidence.competing_lineages = events
                    .iter()
                    .map(|v| v.appearance.as_ref().map(|a| a.lineage))
                    .collect();
                evidence.status = Some(EventStatus::Simultaneous);
            } else if let Some(e) = events.first_mut() {
                if c.condition().is_some()
                    || c.path
                        .as_ref()
                        .is_some_and(|p| p.composition_floor.is_some())
                {
                    evidence.monitor.appearance = e.appearance.take();
                    evidence.status = Some(EventStatus::CriticalCandidate);
                    return Ok(Stop::Stalled);
                }
                let mut refusal = EventStatus::Unlocated;
                run.out.cause = None;
                let before = run.w.budget_spent();
                let entries = run.out.arc.log.len();
                let located = locate(run, e, right, h).and_then(|event| {
                    if let Some(m) = &o.monitor {
                        let pin = run.out.result(event.located).clone();
                        let found = evidence
                            .monitor
                            .update(run, m, event.located, &pin, &[], true)
                            .inspect_err(|_| refusal = EventStatus::UnresolvedTrial)?;
                        if found.iter().any(|p| p.distance < -p.error) {
                            // The predicted zero jumped over an earlier onset. Keep
                            // the pin as right-hand evidence and subdivide first.
                            evidence.metastable.push(event.located);
                            run.out.arc.bracket = Some([Record::Accepted(index), event.located]);
                            h = h.min(event.distance - run.out.arc.distance[index]);
                            return Err(refused("earlier fluid event"));
                        }
                    }
                    Ok(event)
                });
                match located {
                    Ok(event) => {
                        match handoff(run, o, evidence, event, step, &mut subsets)? {
                            std::ops::ControlFlow::Break(stop) => return Ok(stop),
                            std::ops::ControlFlow::Continue(next) => minima = next,
                        }

                        continue 'steps;
                    }
                    Err(e @ (DeclaredError::Budget(_) | DeclaredError::DriverDefect(_))) => {
                        return Err(e);
                    }
                    Err(err) => {
                        // Chart or seed construction can fail before the locator logs anything.
                        if run.out.arc.log.len() == entries {
                            let seed = projected(at, &t, e.step).coordinates;
                            let q = seed[l.column(axis).unwrap()];
                            run.log(Operation::Boundary, q, seed, before);
                        }
                        refuse(run, err);
                        evidence.status = Some(refusal);
                    }
                }
            }
            run.check()?;
            if retry >= run.o.options.max_retries_per_step || retry >= run.o.max_refinements {
                run.out.arc.exhausted = Some(if retry >= run.o.max_refinements {
                    ArcLimit::Refinements
                } else {
                    ArcLimit::Retries
                });
                return Ok(Stop::BudgetExhausted);
            }
            if right.is_some() || !events.is_empty() {
                unresolved_interval = (evidence.status, run.out.arc.bracket);
            }
            step = h / 2.;
            if step < run.o.options.minimum_step {
                return Ok(Stop::StepTooSmall);
            }
            run.out.retries += 1;
        }
    }
    run.out.arc.exhausted = Some(ArcLimit::Steps);
    Ok(Stop::BudgetExhausted)
}

pub fn trace_segments(
    b: &mut dyn NlpBackend,
    c: &CompiledSystem,
    start: &StartPoint,
    o: &SegmentRequest,
    w: &mut DriverLimits,
) -> Result<SegmentResult> {
    let mut out = SegmentResult::default();
    trace_segments_into(b, c, start, o, w, &mut out)?;
    Ok(out)
}
pub fn trace_segments_into(
    b: &mut dyn NlpBackend,
    c: &CompiledSystem,
    start: &StartPoint,
    o: &SegmentRequest,
    w: &mut DriverLimits,
    out: &mut SegmentResult,
) -> Result<()> {
    trace_incident(b, c, start, o, w, out, None)
}
pub(crate) fn trace_incident(
    b: &mut dyn NlpBackend,
    c: &CompiledSystem,
    start: &StartPoint,
    o: &SegmentRequest,
    w: &mut DriverLimits,
    out: &mut SegmentResult,
    incident: Option<(&EquilibriumResult, usize)>,
) -> Result<()> {
    require(
        incident.is_none() || !o.arc.straddle,
        "incident phase straddle",
    )?;
    validate_request(c, start, &o.arc)?;
    require(
        matches!(
            c.condition(),
            None | Some(
                crate::layout::Condition::Critical { .. } | crate::layout::Condition::Azeotrope
            )
        ) && (!o.arc.straddle || (o.monitor.is_none() && c.solids().is_empty()))
            && o.max_branches > 0
            && o.monitor.as_ref().is_none_or(|m| m.cadence > 0)
            && (o.monitor.is_none() || c.inputs().prescribed_liquid_composition.is_none()),
        "invalid segment declaration",
    )?;
    *out = SegmentResult::default();
    if o.arc.straddle {
        // Reflection and the critical corrector belong to the pinned VLE
        // continuation. A passage is never evidence of a critical endpoint.
        return trace_arclength_into(b, c, start, &o.arc, w, &mut out.path);
    }
    let mut run = Run {
        b,
        w,
        o: &o.arc,
        out: ContinuationResult::default(),
    };
    let stop = follow(&mut run, c, start, o, out, incident);
    out.path = run.out;
    finish_trace(out, stop, w)
}

fn finish_trace(out: &mut SegmentResult, stop: Result<Stop>, w: &DriverLimits) -> Result<()> {
    if let Some(event) = out.events.last_mut()
        && event.restart.is_none()
        && !matches!(stop, Ok(Stop::ReachedTarget))
    {
        event.cause = stop.as_ref().err().cloned().or_else(|| event.cause.take());
    }
    out.path.stop = match stop {
        Ok(stop) => stop,
        Err(e @ DeclaredError::DriverDefect(_)) => {
            out.path.failure = Some(e.clone());
            return Err(e);
        }
        Err(e) => {
            out.path.failure = Some(e.clone());
            if matches!(e, DeclaredError::Budget(_)) || out.path.arc.exhausted.is_some() {
                Stop::BudgetExhausted
            } else if out.path.cause == Some(Stop::StepTooSmall) {
                Stop::StepTooSmall
            } else {
                Stop::Stalled
            }
        }
    };
    out.path.arc.unlocated = out.path.arc.bracket.is_some() && !out.path.success();
    if w.exhausted() && out.path.arc.exhausted.is_none() {
        out.path.arc.exhausted = Some(ArcLimit::Driver(w.work_limit()));
    }
    Ok(())
}

fn fixed_solid_action(
    run: &mut Run<'_>,
    pin: &EquilibriumResult,
    side: &EventSide,
    remaining: &mut usize,
) -> Result<crate::sensitivity::SolidBoundaryActions> {
    use crate::{
        driver::classify_boundary,
        sensitivity::{QualifiedState, solid_boundary_actions},
        solid_lcp::LcpControls,
    };
    let src = &pin.compiled;
    let at = point(pin);
    let before = run.w.budget_spent();
    run.charge(false)?;
    run.log(
        Operation::Indicator,
        at.point[src.layout().column(run.o.initial_axis).unwrap()],
        at.point.clone(),
        before,
    );
    let fixed = src.frozen_path(at)?;
    let y = map_point(&fixed, src, &at.point, None)?;
    let active = classify_boundary(&fixed, &y)?;
    let mut state = QualifiedState::new(&fixed, &y);
    state.weak_solids = active
        .candidate()
        .unwrap()
        .weak
        .iter()
        .map(|w| w.solid)
        .collect();
    state.active_solids = active.present().to_vec();
    let direction = feed_direction(side);
    let controls = LcpControls {
        pivot_tolerance: crate::compile::lu_controls(fixed.b()).pivot_tolerance,
        action_backward_error: policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value,
        amount_tolerance: 0.,
        max_subsets: *remaining,
    };
    let actions = solid_boundary_actions(&state, &active, &[], &direction, controls)?;
    let count = actions.event.before.incident.subsets_examined
        + actions.event.after.incident.subsets_examined;
    *remaining -= count;
    let log = run.out.arc.log.last_mut().unwrap();
    log.subsets = count;
    log.factorizations += 1;
    Ok(actions)
}

fn feed_direction(side: &EventSide) -> crate::sensitivity::SolvedStateActionDirection {
    let mut feed = vec![0.; side.center.feed.len()];
    for (i, lever) in side
        .declaration
        .path
        .as_ref()
        .unwrap()
        .levers
        .iter()
        .enumerate()
    {
        let rate = side.tangent.direction[side.declaration.layout().column(Lever(i)).unwrap()];
        for (v, d) in feed.iter_mut().zip(&lever.direction) {
            *v += rate * d;
        }
    }
    crate::sensitivity::SolvedStateActionDirection {
        feed_amounts_mol: feed,
        ..Default::default()
    }
}

#[test]
fn one_sided_slopes_must_resolve_in_the_travel_direction() {
    use EventStatus::*;
    for (a, b, status) in [
        (-2., 3., Located),
        (-1., 3., Grazing),
        (-2., -0.5, Grazing),
        (2., 3., InconsistentSide),
        (-2., -3., InconsistentSide),
    ] {
        assert_eq!(classify_sides(a, 1., b, 1.), status);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        boundary::{boundary_start, correct},
        declared::{CompiledModel, DeclaredInputs},
        nlp::PounceBackend,
    };
    use AmountKind::{Free, Pinned};
    use PhaseKind::{Liquid, Vapor};
    use epcsaft_props::HelmholtzModel;
    #[allow(dead_code)]
    mod fixture {
        include!("../../tests/common/gibbs.rs");
    }

    fn appearance_fixture() -> EquilibriumResult {
        pinned_vapor(0.)
    }

    fn pinned_vapor(amount: f64) -> EquilibriumResult {
        let m = fixture::model(&[0, 0]);
        let mut inputs = fixture::inputs(&m, vec![0.5, 0.5]);
        inputs.specification.temperature = Intensive::Free(Some(120.));
        inputs.specification.pressure = Intensive::Fixed(1e5);
        let c = fixture::compile(&m, fixture::vle(2, Pinned(amount)), inputs);
        correct(
            &mut PounceBackend,
            &c,
            &boundary_start(&c).unwrap(),
            &mut DriverLimits::default(),
        )
        .unwrap()
    }

    #[test]
    fn retirement_requires_resolved_signs_and_follows_the_strongest_descent() {
        let [positive, mut negative] = crossing(&appearance_fixture(), [Liquid, Vapor], 1.);
        let retired = 2;
        assert!(backtracked(&[], retired).unwrap().is_none());
        assert!(backtracked(&positive, retired).unwrap().is_none());
        negative[1].distance = -0.2;
        assert_eq!(backtracked(&negative, retired).unwrap(), Some(1));
        negative[0].distance = negative[0].error;
        assert!(backtracked(&negative, retired).is_err());
    }

    // Neutral trial minimization bypasses NlpBackend. Control its reports
    // at the scan boundary, retaining real section solves and monitor checks.
    #[derive(Clone, Copy, PartialEq)]
    enum Scenario {
        Earlier,
        TrackedCompetitor,
        RefuseOnce,
        Superseded,
        RefusedAfterUnresolved,
        RecoveredThenAmbiguous,
        RecoveredThenSteps,
        BoundaryRetry,
        AmbiguousRetry,
        NegativeReturn,
    }

    struct SectionBackend(std::rc::Rc<std::cell::Cell<bool>>);
    impl NlpBackend for SectionBackend {
        fn solve(
            &mut self,
            problem: std::rc::Rc<std::cell::RefCell<dyn crate::nlp::NlpProblem>>,
            start: &crate::nlp::Start,
            options: &crate::nlp::Options,
        ) -> std::result::Result<crate::nlp::SolveOutcome, crate::nlp::DriverDefect> {
            if self.0.replace(false) {
                return Ok(crate::nlp::SolveOutcome {
                    status: crate::nlp::Status::UserRequestedStop,
                    stop: Some(crate::nlp::Stop::Cancelled),
                    evidence: Default::default(),
                });
            }
            PounceBackend.solve(problem, start, options)
        }
    }

    fn monitored_request(case: Scenario) -> SegmentRequest {
        SegmentRequest {
            arc: ArclengthRequest {
                options: crate::characteristic::ContinuationOptions {
                    initial_step: 0.01,
                    minimum_step: 1e-6,
                    max_steps: match case {
                        Scenario::RecoveredThenSteps => 2,
                        _ => 10,
                    },
                    max_retries_per_step: match case {
                        Scenario::NegativeReturn => 0,
                        Scenario::Superseded
                        | Scenario::RecoveredThenAmbiguous
                        | Scenario::AmbiguousRetry
                        | Scenario::RefusedAfterUnresolved => 1,
                        _ => 10,
                    },
                    envelope_max_log_step: 0.05,
                    envelope_straddle: 0.01,
                },
                maximum_step: 0.01,
                resolution: 1e-6,
                max_refinements: 32,
                initial_axis: Lever(0),
                sign: 1.,
                temperature: [100., 1000.],
                pressure: [1., 2e8],
                target: None,
                straddle: false,
            },
            policy: EventPolicy::Stop,
            max_branches: 1,
            max_subsets: 0,
            monitor: Some(MonitorOptions {
                cadence: match case {
                    Scenario::AmbiguousRetry | Scenario::RecoveredThenAmbiguous => 1,
                    Scenario::RefuseOnce => 3,
                    _ => 2,
                },
                searches: 100,
                trials: 1000,
                phases: None,
            }),
        }
    }

    fn controlled_fold(case: Scenario) -> SegmentResult {
        use crate::{CriticalSeed, DiagramSeed, FixedSection, PhaseSeed, critical_cell};
        use Record::Accepted;
        let model = fixture::model(&[0, 0]);
        let seed = CriticalSeed {
            state: DiagramSeed {
                temperature: 265.,
                pressure: 6e6,
                phases: vec![PhaseSeed {
                    kind: Liquid,
                    composition: vec![0.5, 0.5],
                    density: 7500.,
                }],
            },
            mode: vec![],
        };
        let c = critical_cell(&model, &seed, FixedSection::Neither, 1e-5, Some(Lever(0))).unwrap();
        let o = monitored_request(case);
        let mut out = SegmentResult::default();
        let refuse = std::rc::Rc::new(std::cell::Cell::new(false));
        let mut backend = SectionBackend(refuse.clone());
        let mut trial = crossing(&appearance_fixture(), [Vapor, Liquid], 1.)[0][0]
            .trial
            .clone();
        trial.phase.amount = Free;
        trial.disposition = TrialDisposition::Distinct;
        trial.evidence = "evaluated".into();
        trial
            .present_phase_comparisons
            .push(StabilityPhaseComparison {
                phase: 0,
                added_species: vec![],
                missing_species: vec![],
                volume_log_distance: 1.,
                composition_max_distance: 0.1,
            });
        for key in [
            "reconstructed_stationarity_residual",
            "charge_residual",
            "normalization_residual",
            "tpd_error_estimate_over_rt",
            "plane_value_error_estimate_over_rt",
        ] {
            trial.quantities.insert(key.into(), 0.);
        }
        trial.quantities.insert("optimizer_success".into(), 1.);
        let minimum = move |x: f64, d: f64| {
            let mut t = trial.clone();
            t.composition = vec![x, 1. - x];
            t.quantities.insert("tpd_over_rt".into(), d);
            t
        };
        let mut full = 0;
        out.monitor.control = Some(Box::new(move |id, old, report| {
            report.trials = if let Some(m) = old {
                let x = m.trial.composition[0];
                let mut t = minimum(x, 0.1);
                if matches!(
                    case,
                    Scenario::RecoveredThenAmbiguous | Scenario::RecoveredThenSteps
                ) {
                    match id {
                        Record::Auxiliary(0) => t.evidence = "unresolved".into(),
                        _ if case == Scenario::RecoveredThenAmbiguous && full > 1 => {
                            t = minimum(0.55, 0.1)
                        }
                        _ => {}
                    }
                } else if case == Scenario::AmbiguousRetry {
                    // Every backward section jumps outside the identity window.
                    t = minimum(0.55, 0.1);
                } else if case == Scenario::RefusedAfterUnresolved {
                    refuse.set(true);
                    t.evidence = "unresolved".into();
                } else if case == Scenario::Superseded {
                    t.evidence = "unresolved".into();
                } else if case == Scenario::TrackedCompetitor
                    && x == 0.1
                    && m.distance == 0.1
                    && !matches!(id, Accepted(_))
                {
                    // A crosses between the accepted left section and the midpoint.
                    t = minimum(x, -0.05);
                } else if x == 0.5 {
                    match id {
                        Record::Auxiliary(1) if case == Scenario::TrackedCompetitor => {
                            // Refine once more so B retires at an intermediate section.
                            t = minimum(0.55, 0.1);
                        }
                        _ if case == Scenario::TrackedCompetitor && m.distance > 0. => {
                            t.disposition = TrialDisposition::ReturnedToParent;
                        }
                        Accepted(2) => t = minimum(x, -0.1),
                        Accepted(1) if m.distance < 0. && case != Scenario::NegativeReturn => {
                            // The first jump exceeds the identity window. Subdivide.
                            t = minimum(0.55, 0.1);
                        }
                        Accepted(1) => t.disposition = TrialDisposition::ReturnedToParent,
                        _ if case == Scenario::RefuseOnce && full == 3 => {
                            // A stale trial on the halved section finds a rival.
                            t = minimum(0.7, 0.1);
                        }
                        _ if case == Scenario::RefuseOnce && full >= 5 => t = minimum(x, -0.1),
                        _ => {}
                    }
                }
                vec![t]
            } else {
                full += 1;
                match (case, full) {
                    (Scenario::AmbiguousRetry, 1) => {
                        refuse.set(true);
                        vec![]
                    }
                    (
                        Scenario::RefusedAfterUnresolved
                        | Scenario::RecoveredThenAmbiguous
                        | Scenario::RecoveredThenSteps,
                        1,
                    ) => vec![minimum(0.1, 0.1)],
                    (Scenario::RecoveredThenAmbiguous | Scenario::RecoveredThenSteps, _) => vec![],
                    (Scenario::Superseded, 1) => {
                        // Reject the first section, then refuse the tracked scan on retry.
                        refuse.set(true);
                        vec![minimum(0.1, 0.1)]
                    }
                    (Scenario::Earlier, 1) => vec![minimum(0.1, 0.1), minimum(0.2, 0.1)],
                    (Scenario::TrackedCompetitor, 1) => vec![minimum(0.1, 0.2)],
                    (Scenario::TrackedCompetitor, 3 | 4) => vec![minimum(0.1, -0.05)],
                    (_, 1) => vec![],
                    (_, 2) => vec![minimum(0.5, -0.1)],
                    (Scenario::Earlier, 3) => vec![minimum(0.2, 0.1), minimum(0.3, 0.1)],
                    (Scenario::Earlier, 4) => vec![minimum(0.8, -0.1)],
                    (Scenario::RefuseOnce, 3) => {
                        refuse.set(true);
                        vec![]
                    }
                    (Scenario::RefuseOnce, 4) => vec![],
                    (Scenario::RefuseOnce, 5) => vec![minimum(0.5, 0.1)],
                    (Scenario::RefuseOnce, 6) => vec![minimum(0.5, -0.1)],
                    _ => panic!("unexpected Full scan {full} at {id:?}"),
                }
            };
        }));
        let mut work = DriverLimits::default();
        let start = crate::phase_diagram::start(&c, &mut work).unwrap();
        controlled_trace(&mut backend, &c, &start, &o, out, &mut work)
    }

    fn controlled_trace(
        b: &mut dyn NlpBackend,
        c: &CompiledSystem,
        start: &StartPoint,
        o: &SegmentRequest,
        mut out: SegmentResult,
        w: &mut DriverLimits,
    ) -> SegmentResult {
        let mut run = Run {
            b,
            w,
            o: &o.arc,
            out: Default::default(),
        };
        let stop = follow(&mut run, c, start, o, &mut out, None);
        out.path = run.out;
        finish_trace(&mut out, stop, w).unwrap();
        out
    }

    #[test]
    fn retirement_at_the_current_section_preserves_lineages_and_finds_the_earlier_onset() {
        use Record::Accepted;
        let out = controlled_fold(Scenario::Earlier);
        let monitor = &out.monitor;
        let witness = monitor.appearance.as_ref().unwrap();
        assert_eq!(witness.negative.trial.composition[0], 0.8);
        assert_eq!(witness.bracket[0], Accepted(1));
        let full: Vec<_> = monitor
            .scans
            .iter()
            .filter(|s| s.state == Accepted(1) && s.lineage.is_none())
            .collect();
        assert_eq!(full.len(), 1);
        assert!(full[0].report.completed);
        let tracked: Vec<_> = monitor
            .scans
            .iter()
            .filter(|s| s.state == witness.bracket[1] && s.lineage.is_some())
            .map(|s| (s.report.trials[0].composition[0], s.lineage.unwrap()))
            .collect();
        // The finite rescan missed the first minimum and duplicated the second.
        assert_eq!(&tracked[..2], &[(0.1, 0), (0.2, 1)]);
        assert_eq!(tracked.iter().filter(|(x, _)| *x == 0.2).count(), 1);
        assert!(tracked.iter().any(|(x, _)| *x == 0.3));
    }

    #[test]
    fn retirement_rediscovering_a_tracked_competitor_keeps_one_live_lineage() {
        let out = controlled_fold(Scenario::TrackedCompetitor);
        let monitor = &out.monitor;
        let left = Record::Accepted(1);
        let original = monitor.minima[0].1.lineage;
        let retirement = monitor.retired[0].0;
        assert!(matches!(retirement, Record::Auxiliary(_)));
        let (_, rival) = monitor
            .minima
            .iter()
            .find(|(id, m)| *id == retirement && m.distance < -m.error)
            .unwrap();
        assert_ne!(rival.lineage, original);
        // The reverse scan remains in the ledger, but only the original A
        // should be tracked from the left section on the halved step.
        assert!(
            monitor
                .minima
                .iter()
                .any(|(id, m)| *id == left && m.lineage == rival.lineage && m.distance > m.error)
        );
        assert_eq!(
            out.status,
            Some(EventStatus::CriticalCandidate),
            "{:?}",
            out.path.failure
        );
        let witness = monitor.appearance.as_ref().unwrap();
        assert_eq!(witness.bracket[0], left);
        assert_eq!(witness.lineage, original);
        assert_eq!(witness.negative.trial.composition[0], 0.1);
        let tracked: Vec<_> = monitor
            .scans
            .iter()
            .filter(|s| s.state == witness.bracket[1])
            .filter_map(|s| s.lineage)
            .collect();
        assert_eq!(tracked, [original]);
    }

    #[test]
    fn refused_restart_drops_seed_but_scans_the_halved_section() {
        use Record::Accepted;
        let out = controlled_fold(Scenario::RefuseOnce);
        assert_eq!(out.path.rejected.len(), 1);
        assert!(out.path.arc.exhausted.is_none());
        assert!(out.path.cause.is_none());
        let scans = &out.monitor.scans;
        let retirement = scans
            .iter()
            .position(|s| s.state == Accepted(1) && s.lineage.is_none())
            .unwrap();
        // With an empty left scan there are no live lineages. Even a failed
        // stale trial before the halved section would appear in this log.
        let half = &scans[retirement + 1];
        assert_eq!(half.state, Accepted(2));
        assert!(half.lineage.is_none() && half.report.completed);
        let distance = &out.path.arc.distance;
        let rejected = &out.path.rejected[0];
        assert_eq!(
            rejected.optimizer_outcome.as_ref().unwrap().stop,
            Some(crate::nlp::Stop::Cancelled)
        );
        assert!(
            (distance[2] - distance[1] - 0.01 / 4.).abs()
                < out.path.states[1].compiled.inputs().policy.tolerances.row
        );
        let witness = out.monitor.appearance.unwrap();
        assert_eq!(witness.bracket[0], Accepted(3));
        assert_eq!(witness.negative.trial.composition[0], 0.5);
        assert!(witness.positive.distance > 0. && witness.negative.distance < 0.);
    }

    fn assert_first_trial_refused(out: &SegmentResult) {
        let attempt = out
            .path
            .arc
            .log
            .iter()
            .find(|a| a.operation == Operation::Trial)
            .unwrap();
        assert_eq!(attempt.result, Some(Record::Auxiliary(0)));
        assert!(
            matches!(&attempt.failure, Some(DeclaredError::RefusedOperation { detail, .. })
            if detail.contains("unresolved_trial")),
            "{:?}",
            attempt.failure
        );
    }

    #[test]
    fn recovered_trial_then_identity_refusal_keeps_both_causes() {
        let out = controlled_fold(Scenario::RecoveredThenAmbiguous);
        assert_eq!(out.path.states.len(), 2);
        assert_eq!(out.status, Some(EventStatus::AmbiguousIdentity));
        assert_eq!(out.path.arc.exhausted, Some(ArcLimit::Retries));
        assert!(
            matches!(&out.path.failure, Some(DeclaredError::InvalidInput(detail))
            if detail.contains("ambiguous minimum identity"))
        );
        assert_first_trial_refused(&out);
        let last = out.path.arc.log.last().unwrap();
        assert_eq!(last.operation, Operation::Trial);
        assert_eq!(last.failure, out.path.failure);
    }

    #[test]
    fn recovered_trial_is_not_the_step_limit_cause() {
        let out = controlled_fold(Scenario::RecoveredThenSteps);
        assert_eq!(out.path.states.len(), 3);
        assert_eq!(out.path.stop, Stop::BudgetExhausted);
        assert_eq!(out.path.arc.exhausted, Some(ArcLimit::Steps));
        assert!(out.path.failure.is_none(), "{:?}", out.path.failure);
        assert_first_trial_refused(&out);
    }

    #[test]
    fn recovered_boundary_search_stops_at_the_event_without_promotion() {
        // Start close enough to the bubble point to predict vapor exhaustion
        // even after halving. Refuse only the first corrected pin's search.
        let seed = pinned_vapor(1e-4);
        let mut inputs = seed.compiled.inputs().clone();
        inputs.specification.temperature = Intensive::Fixed(point(&seed).temperature);
        let cell = compile_declared(
            seed.compiled.model(),
            &DeclaredProblem::new(fixture::vle(2, Free), inputs).unwrap(),
        )
        .unwrap();
        let path = release_intensive(&cell, Temperature).unwrap();
        let start = path_start(&path, &seed.compiled, seed.coordinates()).unwrap();
        let mut o = monitored_request(Scenario::BoundaryRetry);
        o.arc.initial_axis = Temperature;
        o.arc.sign = -1.;
        let mut out = SegmentResult::default();
        out.monitor.control = Some(Box::new(|id, _, report| {
            report.trials.clear();
            report.completed = id != Record::Auxiliary(0);
        }));
        let out = controlled_trace(
            &mut PounceBackend,
            &path,
            &start,
            &o,
            out,
            &mut DriverLimits::default(),
        );
        assert_eq!(out.path.stop, Stop::ReachedTarget, "{:?}", out.path.failure);
        assert_eq!(out.path.retries, 1);
        assert_eq!(out.path.states.len(), 1);
        let [event] = out.events.as_slice() else {
            panic!("expected one bubble point")
        };
        assert_eq!(event.status, EventStatus::Located);
        assert_eq!(event.transition, Transition::FluidDisappears);
        assert_eq!(event.ordinal, 1);
        assert_eq!(event.located, Record::Auxiliary(1));
        assert!(out.path.failure.is_none(), "{:?}", out.path.failure);
        assert!(out.path.arc.log.iter().any(|a| {
            a.operation == Operation::Search && a.result == Some(Record::Auxiliary(0))
                && matches!(&a.failure, Some(DeclaredError::InvalidInput(s)) if s == "incomplete stationary search")
        }));
    }

    #[test]
    fn unresolved_monitor_evidence_survives_a_refused_retry() {
        let out = controlled_fold(Scenario::RefusedAfterUnresolved);
        assert_eq!(out.status, Some(EventStatus::UnresolvedTrial));
        assert_eq!(
            out.path.arc.bracket,
            Some([Record::Accepted(0), Record::Auxiliary(0)])
        );
        assert!(out.path.arc.unlocated);
        assert_eq!(out.path.arc.exhausted, Some(ArcLimit::Retries));
        assert_eq!(
            out.path.rejected[0]
                .optimizer_outcome
                .as_ref()
                .unwrap()
                .stop,
            Some(crate::nlp::Stop::Cancelled)
        );
        assert!(out.path.failure.is_some());
        assert_first_trial_refused(&out);
    }

    #[test]
    fn unresolved_retry_supersedes_the_corrector_stop() {
        let out = controlled_fold(Scenario::Superseded);
        assert_eq!(out.path.arc.exhausted, Some(ArcLimit::Retries));
        assert_eq!(out.status, Some(EventStatus::UnresolvedTrial));
        assert!(out.path.cause.is_none());
        assert!(
            matches!(&out.path.failure, Some(DeclaredError::RefusedOperation { detail, .. })
            if detail.contains("unresolved_trial"))
        );
        assert_cancelled_attempt(&out);
    }

    #[test]
    fn ambiguous_backtrack_supersedes_the_corrector_stop() {
        let out = controlled_fold(Scenario::AmbiguousRetry);
        assert_eq!(out.path.stop, Stop::BudgetExhausted);
        assert_eq!(out.path.arc.exhausted, Some(ArcLimit::Retries));
        assert_eq!(out.status, Some(EventStatus::AmbiguousIdentity));
        assert!(
            matches!(&out.path.failure, Some(DeclaredError::InvalidInput(detail))
            if detail.contains("ambiguous minimum identity"))
        );
        assert!(out.path.cause.is_none());
        assert_cancelled_attempt(&out);
    }

    fn assert_cancelled_attempt(out: &SegmentResult) {
        let rejected = &out.path.rejected[0];
        assert_eq!(
            rejected.optimizer_outcome.as_ref().unwrap().stop,
            Some(crate::nlp::Stop::Cancelled)
        );
        let attempt = out
            .path
            .arc
            .log
            .iter()
            .find(|a| a.result == Some(Record::Rejected(0)))
            .unwrap();
        assert!(attempt.failure.is_some());
        assert_eq!(attempt.failure, rejected.failure);
    }

    #[test]
    fn negative_return_to_parent_cannot_restart() {
        let out = controlled_fold(Scenario::NegativeReturn);
        assert_eq!(out.status, Some(EventStatus::UnresolvedTrial));
        assert!(out.monitor.retired.is_empty() && out.monitor.appearance.is_none());
        assert!(out.events.is_empty());
    }

    #[test]
    fn bracketed_coincident_labels_prefer_the_density_side() {
        let r = appearance_fixture();
        for (side, preferred) in [(1., Some(Liquid)), (-1., Some(Vapor)), (0., None)] {
            for kinds in [[Liquid, Vapor], [Vapor, Liquid]] {
                let [old, new] = crossing(&r, kinds, side);
                let events = bracketed(
                    [Record::Accepted(0), Record::Auxiliary(0)],
                    &r,
                    &r,
                    1.,
                    &old,
                    &new,
                )
                .unwrap();
                assert_eq!(events.len(), 1);
                assert_eq!(
                    events[0].minimum().unwrap().trial.phase.kind,
                    preferred.unwrap_or(kinds[0])
                );
            }
        }
    }

    fn crossing(r: &EquilibriumResult, kinds: [PhaseKind; 2], side: f64) -> [[Minimum; 2]; 2] {
        let mut monitor = MonitorEvidence::default();
        let old = kinds.map(|kind| {
            let mut m = monitor.departing(r, 1).unwrap();
            m.trial.phase.kind = kind;
            m.trial.quantities.insert("density_side".into(), side);
            m.distance = 0.2;
            m.error = 0.01;
            m
        });
        let new = old.clone().map(|mut m| {
            m.distance = -0.1;
            m
        });
        [old, new]
    }

    #[test]
    fn bracketed_requires_coincidence_at_both_ends() {
        let r = appearance_fixture();
        let pair = crossing(&r, [Liquid, Vapor], 1.);
        let distinct = |[old, new]: [[Minimum; 2]; 2]| {
            assert_eq!(
                bracketed(
                    [Record::Accepted(0), Record::Auxiliary(0)],
                    &r,
                    &r,
                    1.,
                    &old,
                    &new
                )
                .unwrap()
                .len(),
                2
            );
        };
        for end in 0..2 {
            for label in 0..2 {
                let mut split = pair.clone();
                split[end][label].trial.quantities.remove("density_side");
                distinct(split);
            }
            for side in [-1., 0.] {
                let mut split = pair.clone();
                split[end][1]
                    .trial
                    .quantities
                    .insert("density_side".into(), side);
                distinct(split);
            }
            let mut split = pair.clone();
            split[end][1].trial.phase.support.pop();
            distinct(split);
            let mut split = pair.clone();
            split[end][1].distance += 0.021;
            distinct(split);
            let mut split = pair.clone();
            split[end][1].trial.composition[0] += 2e-6;
            distinct(split);
            let mut split = pair.clone();
            *split[end][1]
                .trial
                .quantities
                .get_mut("molar_density_mol_m3")
                .unwrap() *= 1.000002;
            distinct(split);
        }
    }

    #[test]
    fn appearance_requires_two_resolved_signs_on_the_same_lineage() {
        let r = appearance_fixture();
        // Keep the phase fixed and vary the monitor evidence independently.
        let mut pos = MonitorEvidence::default().departing(&r, 1).unwrap();
        pos.distance = 0.2;
        pos.error = 0.01;
        let mut neg = pos.clone();
        neg.distance = -0.1;
        let bracket = [Record::Accepted(4), Record::Auxiliary(2)];
        let pair = |a, b| bracketed(bracket, &r, &r, 1., &[a], &[b]);
        let mut events = pair(pos.clone(), neg.clone()).unwrap();
        let mut result = SegmentResult::default();
        result.monitor.appearance = events.remove(0).appearance;
        result.relabel(bracket[0], Record::Auxiliary(3));
        let w = result.monitor.appearance.unwrap();
        assert_eq!(w.bracket, [Record::Auxiliary(3), bracket[1]]);
        assert_eq!(w.lineage, pos.lineage);
        assert_eq!((w.positive.distance, w.negative.distance), (0.2, -0.1));
        neg.lineage += 1;
        assert!(pair(pos.clone(), neg.clone()).is_err());
        neg.lineage = pos.lineage;
        neg.distance = -neg.error;
        assert!(pair(pos, neg).is_err());
    }
}

#[cfg(test)]
#[path = "incident_tests.rs"]
mod incident_tests;
