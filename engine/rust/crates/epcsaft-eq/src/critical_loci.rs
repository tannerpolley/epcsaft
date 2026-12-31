//! Critical candidates and coupled critical endpoints on a fixed T,V
//! Helmholtz amount basis. Nullity concerns phase zero only.
use crate::{
    EventStatus, SegmentResult,
    boundary::{correct, refused},
    characteristic::ContinuationStop as Stop,
    compile::{CompiledModel, CompiledSystem, compile_locus, compile_special},
    continuation::{ArcLimit, ContinuationResult},
    driver::{DriverLimits, EquilibriumResult},
    layout::{Condition, Coordinate, loci::Locus},
    nlp::NlpBackend,
    phase_diagram::{self as diagram, DiagramSeed, FixedSection, LineOptions, PhaseSeed},
    problem::*,
    sensitivity::equilibrium_numerical_estimates,
};
use epcsaft_props::HelmholtzModel;

#[derive(Clone, Debug)]
pub struct CriticalSeed {
    pub state: DiagramSeed,
    /// Empty selects the lowest scaled eigenvector.
    pub mode: Vec<f64>,
}
pub fn critical_cell(
    m: &HelmholtzModel,
    s: &CriticalSeed,
    fixed: FixedSection,
    floor: f64,
    section: Option<Coordinate>,
) -> Result<CompiledSystem> {
    let (a, top) = diagram::prepare(m, &s.state, fixed, false)?;
    let condition = Condition::Critical {
        density_guess: s.state.phases[0].density,
        mode_guess: s.mode.clone(),
    };
    let model = CompiledModel::Helmholtz(m.clone());
    if fixed == FixedSection::Neither && section.is_none() && s.state.phases.len() == 1 {
        return compile_special(&model, &top, &a, &condition);
    }
    compile_locus(&model, &top, &a, Some(&condition), Locus { floor, section })
}
pub fn mixture_critical_point(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    s: &CriticalSeed,
    w: &mut DriverLimits,
) -> Result<EquilibriumResult> {
    require(s.state.phases.len() == 1, "one critical phase required")?;
    let c = critical_cell(m, s, FixedSection::Neither, 0., None)?;
    correct(b, &c, &diagram::start(&c, w)?, w)
}
/// At fixed T,P the two ternary mole fractions locate a plait point.
/// For a binary, fix T or P and solve the other intensive and composition.
pub fn critical_section(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    s: &CriticalSeed,
    fixed: FixedSection,
    floor: f64,
    w: &mut DriverLimits,
) -> Result<EquilibriumResult> {
    require(
        s.state.phases.len() == 1 && fixed != FixedSection::Neither,
        "critical section needs a fixed intensive",
    )?;
    let c = critical_cell(m, s, fixed, floor, None)?;
    correct(b, &c, &diagram::start(&c, w)?, w)
}
pub fn critical_line(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    s: &CriticalSeed,
    o: &LineOptions,
    w: &mut DriverLimits,
    out: &mut SegmentResult,
) -> Result<()> {
    require(
        s.state.phases.len() == 1 && m.parameters().component_count() == 2,
        "binary critical line",
    )?;
    let c = critical_cell(
        m,
        s,
        FixedSection::Neither,
        o.floor,
        Some(o.arc.initial_axis),
    )?;
    diagram::trace(b, &c, o, w, out)
}

impl CriticalSeed {
    /// Form the limiting density direction D^-1 Δ(ρx), without taking
    /// a numerical derivative of any thermodynamic function.
    pub fn from_pair(s: &DiagramSeed, pair: [usize; 2]) -> Result<Self> {
        let [i, j] = pair;
        require(
            i != j && i < s.phases.len() && j < s.phases.len() && (2..=3).contains(&s.phases.len()),
            "invalid coalescing pair",
        )?;
        let (a, b) = (&s.phases[i], &s.phases[j]);
        require(a.composition.len() == b.composition.len(), "pair width")?;
        let mut composition: Vec<_> = a
            .composition
            .iter()
            .zip(&b.composition)
            .map(|(x, y)| (x + y) / 2.)
            .collect();
        let sum: f64 = composition.iter().sum();
        require(sum.is_finite() && sum > 0., "pair composition")?;
        for x in &mut composition {
            *x /= sum;
        }
        let mut mode: Vec<_> = a
            .composition
            .iter()
            .zip(&b.composition)
            .zip(&composition)
            .map(|((x, y), z)| (a.density * x - b.density * y) / z.sqrt())
            .collect();
        crate::spinodal::orient_mode(&mut mode, None).map_err(refused)?;
        let mut phases = vec![PhaseSeed {
            kind: if a.kind == b.kind {
                a.kind
            } else {
                PhaseKind::Liquid
            },
            composition,
            density: (a.density + b.density) / 2.,
        }];
        if s.phases.len() == 3 {
            phases.push(s.phases[3 - i - j].clone())
        }
        Ok(Self {
            state: DiagramSeed {
                temperature: s.temperature,
                pressure: s.pressure,
                phases,
            },
            mode,
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EndpointSide {
    Upper,
    Lower,
    Unresolved,
}
#[derive(Debug, Clone, Copy)]
pub struct AdjacentTemperature {
    pub kelvin: f64,
    pub error: f64,
}
impl AdjacentTemperature {
    /// Include row floors and solve defects. A state without a numerical
    /// estimate for its free temperature is not a neighbor.
    pub fn from_result(r: &EquilibriumResult) -> Result<Self> {
        require(
            r.success && r.compiled.phases().len() == 3,
            "admitted three-phase neighbor required",
        )?;
        let kelvin = r.state.as_ref().unwrap().temperature;
        let error = match r.compiled.layout().column(Coordinate::Temperature) {
            Some(j) => {
                equilibrium_numerical_estimates(&r.action_state())
                    .map_err(refused)?
                    .coordinates
                    .radius[j]
            }
            None => 0.,
        };
        Ok(Self { kelvin, error })
    }
}
pub struct CriticalEndpoint {
    pub result: EquilibriumResult,
    pub pair: [PhaseKind; 2],
    pub spectator: PhaseKind,
    pub adjacent: Vec<AdjacentTemperature>,
    pub side: EndpointSide,
}
// A sole mechanical root can carry either trial support. Interpret a
// binary VLLE spectator by packing fraction, as in endpoint admission.
fn spectator_kind(critical_eta: f64, spectator_eta: f64) -> PhaseKind {
    if spectator_eta < critical_eta {
        PhaseKind::Vapor
    } else {
        PhaseKind::Liquid
    }
}

fn endpoint_side(result: &EquilibriumResult, adjacent: &[AdjacentTemperature]) -> EndpointSide {
    if !result.success {
        return EndpointSide::Unresolved;
    }
    let t = result.state.as_ref().unwrap().temperature;
    let j = result
        .compiled
        .layout()
        .column(Coordinate::Temperature)
        .unwrap();
    let err = result
        .correction
        .get(j)
        .map_or(f64::INFINITY, |v| v.abs())
        .max(t * result.compiled.inputs().policy.tolerances.row);
    let below = adjacent.iter().any(|a| a.kelvin + a.error < t - err);
    let above = adjacent.iter().any(|a| a.kelvin - a.error > t + err);
    match (below, above) {
        (true, false) => EndpointSide::Upper,
        (false, true) => EndpointSide::Lower,
        _ => EndpointSide::Unresolved,
    }
}

pub fn critical_endpoint(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    s: &CriticalSeed,
    pair: [PhaseKind; 2],
    adjacent: &[AdjacentTemperature],
    floor: f64,
    w: &mut DriverLimits,
) -> Result<CriticalEndpoint> {
    require(
        s.state.phases.len() == 2
            && pair.contains(&s.state.phases[0].kind)
            && adjacent
                .iter()
                .all(|a| positive(a.kelvin) && nonnegative(a.error)),
        "critical endpoint requires pair and spectator",
    )?;
    let c = critical_cell(m, s, FixedSection::Neither, floor, None)?;
    let result = correct(b, &c, &diagram::start(&c, w)?, w)?;
    let side = endpoint_side(&result, adjacent);
    // Preserve the declared branch through admission, including all
    // wrong-branch refusals. Only label a successfully corrected endpoint.
    let spectator = if result.success {
        let phases = &result.state.as_ref().unwrap().phases;
        spectator_kind(phases[0].eta, phases[1].eta)
    } else {
        result.compiled.phases()[1].kind
    };
    // A binary VLLE endpoint with a vapor spectator has two
    // coalescing liquids even when reached from a pure LV line.
    let pair = if result.success {
        match spectator {
            PhaseKind::Vapor => [PhaseKind::Liquid; 2],
            PhaseKind::Liquid => [PhaseKind::Liquid, PhaseKind::Vapor],
        }
    } else {
        pair
    };
    Ok(CriticalEndpoint {
        result,
        pair,
        spectator,
        adjacent: adjacent.to_vec(),
        side,
    })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ScottType {
    I,
    II,
    III,
    IV,
    V,
    VI,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Node {
    Pure(usize),
    Endpoint(usize),
    ThreePhase(usize),
    Bound(Coordinate),
    Loop(usize),
    Unlocated,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Connection {
    Critical([PhaseKind; 2]),
    ThreePhase,
}
#[derive(Clone, Debug)]
pub struct Edge {
    pub from: Node,
    pub to: Node,
    pub connection: Connection,
    pub trace: usize,
}
#[derive(Clone, Debug, Default)]
pub struct Connectivity {
    pub edges: Vec<Edge>,
    pub sides: Vec<EndpointSide>,
    pub exhausted: Option<crate::continuation::ArcLimit>,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Classification {
    pub compatible: Vec<ScottType>,
    /// None includes undetermined, ambiguous, and unclassified diagrams.
    pub unique: Option<ScottType>,
    pub undetermined: bool,
}
impl Connectivity {
    /// Match completed connections only. A censored edge carries no
    /// assertion about what lies beyond that section.
    pub fn classify(&self) -> Classification {
        self.classify_observed(false, false)
    }
    fn classify_observed(&self, unresolved: bool, three_phase_point: bool) -> Classification {
        use Node::*;
        use ScottType::*;
        let mut connected = false;
        let mut separated = false;
        let mut closed_ll = false;
        let mut cut = false;
        let mut unknown = unresolved || self.exhausted.is_some() || self.edges.is_empty();
        let mut pure_ends = [None; 2];
        for e in &self.edges {
            for (a, b) in [(e.from, e.to), (e.to, e.from)] {
                cut |= matches!(a, Bound(_));
                unknown |= a == Unlocated;
                if let Connection::Critical(pair) = e.connection {
                    match (a, b) {
                        (Pure(i), Pure(j)) if i != j => connected = true,
                        (Pure(i), Endpoint(k)) if i < 2 => {
                            separated = true;
                            pure_ends[i] = Some(k);
                        }
                        (Endpoint(i), Endpoint(j)) if i != j && pair == [PhaseKind::Liquid; 2] => {
                            closed_ll = true
                        }
                        _ => {}
                    }
                }
            }
        }
        let upper = self
            .sides
            .iter()
            .filter(|&&s| s == EndpointSide::Upper)
            .count();
        let lower = self
            .sides
            .iter()
            .filter(|&&s| s == EndpointSide::Lower)
            .count();
        unknown |= self.sides.contains(&EndpointSide::Unresolved);
        let three = self
            .edges
            .iter()
            .any(|e| e.connection == Connection::ThreePhase);
        let both = pure_ends.iter().all(Option::is_some);
        // IV and V require the two pure critical branches to terminate
        // on opposite ends of the same three-phase locus.
        let common = if let [Some(a), Some(b)] = pure_ends {
            let incident = |k| {
                self.edges.iter().filter_map(move |e| {
                    if e.connection != Connection::ThreePhase {
                        return None;
                    }
                    match (e.from, e.to) {
                        (Endpoint(j), section) | (section, Endpoint(j)) if j == k => Some(section),
                        _ => None,
                    }
                })
            };
            a != b
                && self.sides.get(a) != self.sides.get(b)
                && incident(a).any(|v| {
                    v == Endpoint(b) || matches!(v, ThreePhase(_)) && incident(b).any(|u| u == v)
                })
        } else {
            false
        };
        unknown |= !connected && !separated
            || both && !common && !cut
            || separated && !both && !cut
            || !self.sides.is_empty() && !three;
        let mut compatible = vec![];
        for k in [I, II, III, IV, V, VI] {
            if connected && matches!(k, III | IV | V)
                || separated && matches!(k, I | II | VI)
                || closed_ll && k != VI
                || (three || three_phase_point) && k == I
                || both && k == III
            {
                continue;
            }
            let (u, l) = match k {
                I => (0, 0),
                II | III => (1, 0),
                IV => (2, 1),
                V | VI => (1, 1),
            };
            if upper > u || lower > l {
                continue;
            }
            if !cut && !unknown && (upper != u || lower != l || (k == VI && !closed_ll)) {
                continue;
            }
            compatible.push(k);
        }
        let unique = if !unknown && !cut && compatible.len() == 1 && (connected || common) {
            Some(compatible[0])
        } else {
            None
        };
        Classification {
            compatible,
            unique,
            undetermined: unique.is_none(),
        }
    }
}

#[derive(Default)]
pub struct GlobalDiagram {
    pub pure: Vec<Result<EquilibriumResult>>,
    /// Pure ordinal, minority fraction and independently corrected lift.
    pub lifts: Vec<(usize, f64, Result<EquilibriumResult>)>,
    pub pure_connections: [Option<DiagramSeed>; 2],
    /// Graph endpoint ordinal to the first accepted attempt.
    pub endpoint_nodes: Vec<usize>,
    pub sections: Vec<diagram::PhaseDiagram>,
    pub lines: Vec<SegmentResult>,
    pub endpoints: Vec<CriticalEndpoint>,
    pub graph: Connectivity,
    pub failures: Vec<DeclaredError>,
    pub work: crate::driver::Work,
}
impl GlobalDiagram {
    pub fn classification(&self) -> Classification {
        // Discovery may label both roots of a vapor–liquid split as liquid.
        // Only an admitted three-phase section establishes coexistence here.
        let three_phase_point = self.sections.iter().any(|section| {
            section.points.iter().any(|p| {
                p.kind == diagram::SpecialPoint::ThreePhase
                    && p.result.as_ref().is_ok_and(|r| r.success)
            })
        });
        // Every global section has a positive lower temperature bound.
        // A connected pure line alone cannot exclude an LL region below it.
        let censored = self
            .graph
            .edges
            .iter()
            .any(|e| matches!((e.from, e.to), (Node::Pure(_), Node::Pure(_))))
            && !self.graph.sides.contains(&EndpointSide::Lower);
        let unresolved = censored
            || !self.failures.is_empty()
            || self.graph.edges.iter().any(|e| {
                matches!(e.connection, Connection::Critical(_))
                    && self
                        .lines
                        .get(e.trace)
                        .is_none_or(|l| l.monitor.scans.is_empty())
            })
            || self.pure_connections.iter().any(Option::is_none)
            || self.sections.iter().any(|section| {
                section.exhausted.is_some()
                    || !section.failures.is_empty()
                    || section.branches.iter().any(|b| {
                        !matches!(b.trace.path.stop, Stop::ReachedTarget | Stop::LeftDomain)
                            || b.trace.path.states.is_empty()
                    })
                    || section
                        .searches
                        .iter()
                        .any(|s| !s.result.as_ref().is_ok_and(|d| d.completed()))
                    || section.points.iter().any(|p| {
                        p.kind == diagram::SpecialPoint::ThreePhase
                            && !p.result.as_ref().is_ok_and(|r| r.success)
                    })
            });
        self.graph.classify_observed(unresolved, three_phase_point)
    }
}
fn exit(line: &SegmentResult, o: &LineOptions) -> Node {
    let Some(r) = line.path.states.last() else {
        return Node::Unlocated;
    };
    if !matches!(line.path.stop, Stop::LeftDomain | Stop::ReachedTarget) {
        return Node::Unlocated;
    }
    let at = r.state.as_ref().unwrap();
    for (axis, x, bounds) in [
        (Coordinate::Temperature, at.temperature, o.arc.temperature),
        (Coordinate::Pressure, at.pressure, o.arc.pressure),
    ] {
        if bounds.iter().any(|bound| {
            (bound - x).abs() <= r.compiled.inputs().policy.tolerances.row * (bounds[1] - bounds[0])
        }) {
            return Node::Bound(axis);
        }
    }
    if at
        .feed
        .iter()
        .any(|x| (x / at.feed_total - o.floor).abs() <= r.compiled.inputs().policy.tolerances.row)
    {
        return Node::Bound(Coordinate::Lever(0));
    }
    if line.path.states.len() > 2
        && diagram::same_section(line, 0, line, line.path.states.len() - 1)
    {
        return Node::Loop(0);
    }
    Node::Unlocated
}
/// Shared work ledger for pure seeds, bounded sections and all incident lines.
/// Pure submodels are supplied in mixture order by the parameter owner.
pub fn global_phase_diagram(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    pure: [&HelmholtzModel; 2],
    temperatures: &[f64],
    o: &diagram::DiagramOptions,
    w: &mut DriverLimits,
    out: &mut GlobalDiagram,
) -> Result<()> {
    require(
        m.parameters().component_count() == 2
            && positive(o.line.floor)
            && o.line.floor * (m.parameters().component_count() as f64) < 1.
            && temperatures.iter().copied().all(positive),
        "binary global diagram",
    )?;
    let before = w.budget_spent();
    let mut run = GlobalRun {
        b,
        m,
        w,
        out,
        options: o.clone(),
    };
    let result = run.build(pure, temperatures);
    if run.w.exhausted() {
        run.out.graph.exhausted = Some(crate::continuation::ArcLimit::Driver(run.w.work_limit()))
    }
    run.out.work = run.w.budget_spent().since(before);
    result
}

/// A temperature turn between accepted states i and i + 1, resolved beyond
/// both tangent uncertainties. The last tangent may be missing.
fn temperature_turn(path: &ContinuationResult, i: usize) -> bool {
    let Some(j) = path.states[i]
        .compiled
        .layout()
        .column(Coordinate::Temperature)
    else {
        return false;
    };
    let t = &path.arc.tangents;
    matches!((t.get(i), t.get(i + 1)), (Some(a), Some(b))
        if a.direction[j] * b.direction[j] < 0.
            && a.direction[j].abs() > a.uncertainty[j]
            && b.direction[j].abs() > b.uncertainty[j])
}

/// Certified three-phase observations from the last accepted state back to
/// the nearest one resolved against the solved endpoint. States without an
/// estimate are skipped. States before a resolved temperature turn are not
/// on the approach to this endpoint.
fn approach_neighbors(
    endpoint: &EquilibriumResult,
    path: &ContinuationResult,
) -> Vec<AdjacentTemperature> {
    let mut seen = vec![];
    for i in (0..path.states.len()).rev() {
        if let Ok(a) = AdjacentTemperature::from_result(&path.states[i]) {
            seen.push(a);
            if endpoint_side(endpoint, &[a]) != EndpointSide::Unresolved {
                break;
            }
        }
        if i > 0 && temperature_turn(path, i - 1) {
            break;
        }
    }
    seen
}

struct GlobalRun<'a> {
    b: &'a mut dyn NlpBackend,
    m: &'a HelmholtzModel,
    w: &'a mut DriverLimits,
    out: &'a mut GlobalDiagram,
    options: diagram::DiagramOptions,
}
impl GlobalRun<'_> {
    fn available(&mut self) -> bool {
        if self.out.graph.exhausted.is_some() {
            return false;
        }
        self.out.graph.exhausted = if self.w.exhausted() {
            Some(ArcLimit::Driver(self.w.work_limit()))
        } else if self.options.max_searches == 0 && self.out.pure.is_empty() {
            Some(ArcLimit::Searches)
        } else if self.options.max_branches == 0 {
            Some(ArcLimit::Branches)
        } else {
            None
        };
        self.out.graph.exhausted.is_none()
    }
    fn record(&mut self, from: Node, to: Node, connection: Connection, line: SegmentResult) {
        let id = self.out.lines.len();
        self.out.graph.exhausted = line
            .path
            .arc
            .exhausted
            .clone()
            .filter(|v| *v != ArcLimit::Retries);
        if to == Node::Unlocated
            && (line.path.stop == Stop::Stalled
                || line.status == Some(EventStatus::UnresolvedTrial)
                || diagram::near_termination(&line))
        {
            self.out.failures.push(
                line.path
                    .failure
                    .clone()
                    .unwrap_or_else(|| refused((line.path.stop, line.status))),
            );
        }
        self.out.graph.edges.push(Edge {
            from,
            to: if matches!(to, Node::Loop(_)) {
                Node::Loop(id)
            } else {
                to
            },
            connection,
            trace: id,
        });
        self.options.max_branches -= 1;
        diagram::debit_monitor(&mut self.options.line.monitor, &line);
        self.out.lines.push(line);
    }
    fn endpoint(
        &mut self,
        s: &CriticalSeed,
        pair: [PhaseKind; 2],
        approach: Option<&ContinuationResult>,
    ) -> Result<Node> {
        let mut ep = match critical_endpoint(
            self.b,
            self.m,
            s,
            pair,
            &[],
            self.options.line.floor,
            self.w,
        ) {
            Ok(r) => r,
            Err(e @ DeclaredError::DriverDefect(_)) => return Err(e),
            Err(e) => {
                self.out.failures.push(e);
                return Ok(Node::Unlocated);
            }
        };
        let mut node = Node::Unlocated;
        if ep.result.success {
            if let Some(path) = approach {
                ep.adjacent = approach_neighbors(&ep.result, path);
                ep.side = endpoint_side(&ep.result, &ep.adjacent);
            }
            let x = DiagramSeed::from_result(&ep.result)?;
            let earlier = self.out.endpoint_nodes.iter().position(|&index| {
                let p = &self.out.endpoints[index];
                p.spectator == ep.spectator
                    && DiagramSeed::from_result(&p.result).is_ok_and(|y| {
                        diagram::close(x.temperature, y.temperature)
                            && diagram::close(x.pressure, y.pressure)
                            && x.phases
                                .iter()
                                .zip(&y.phases)
                                .all(|(a, b)| diagram::same_fluid(a, b))
                    })
            });
            let k = if let Some(j) = earlier {
                let first = &mut self.out.endpoints[self.out.endpoint_nodes[j]];
                if !ep.adjacent.is_empty() {
                    first.adjacent.extend_from_slice(&ep.adjacent);
                    first.side = endpoint_side(&first.result, &first.adjacent);
                    self.out.graph.sides[j] = first.side;
                }
                j
            } else {
                self.out.endpoint_nodes.push(self.out.endpoints.len());
                self.out.graph.sides.push(ep.side);
                self.out.endpoint_nodes.len() - 1
            };
            node = Node::Endpoint(k);
        }
        self.out.endpoints.push(ep);
        Ok(node)
    }
    fn critical(
        &mut self,
        from: Node,
        s: CriticalSeed,
        sign: f64,
        pair: [PhaseKind; 2],
    ) -> Result<()> {
        if !self.available() {
            return Ok(());
        }
        let mut o = self.options.line.clone();
        o.arc.initial_axis = Coordinate::Lever(0);
        o.arc.sign = sign;
        o.arc.target = None;
        let mut line = SegmentResult::default();
        let result = if let Node::Endpoint(i) = from {
            let pin = &self.out.endpoints[self.out.endpoint_nodes[i]].result;
            critical_cell(
                self.m,
                &s,
                FixedSection::Neither,
                o.floor,
                Some(o.arc.initial_axis),
            )
            .and_then(|c| diagram::trace_junction(self.b, &c, &o, self.w, &mut line, (pin, 1)))
        } else {
            critical_line(self.b, self.m, &s, &o, self.w, &mut line)
        };
        let mut to = exit(&line, &o);
        if to == Node::Bound(Coordinate::Lever(0))
            && line.path.states.len() > 1
            && let Some(last) = line.path.states.last()
        {
            let at = DiagramSeed::from_result(last)?;
            for (i, pure) in self.out.pure_connections.iter().enumerate() {
                if pure
                    .as_ref()
                    .is_some_and(|seed| diagram::same_point(seed, &at))
                {
                    to = Node::Pure(i);
                }
            }
        }
        if let Some(witness) = &line.monitor.appearance
            && !self.w.exhausted()
        {
            let critical = line.path.result(witness.bracket[0]);
            let mut state = DiagramSeed::from_result(critical)?;
            let trial = &witness.negative.trial;
            let density = trial.quantities["molar_density_mol_m3"];
            state.phases.push(PhaseSeed {
                kind: spectator_kind(
                    critical.state.as_ref().unwrap().phases[0].eta,
                    trial.quantities["packing_fraction"],
                ),
                composition: trial.composition.clone(),
                density,
            });
            to = self.endpoint(
                &CriticalSeed {
                    state,
                    mode: vec![],
                },
                pair,
                None,
            )?;
        }
        self.record(from, to, Connection::Critical(pair), line);
        diagram::hard_failure(&result)?;
        if let Err(e) = result {
            self.out.failures.push(e);
        }
        Ok(())
    }
    fn three(&mut self, k: usize, s: &DiagramSeed, sign: f64) -> Result<()> {
        if !self.available() {
            return Ok(());
        }
        let mut o = self.options.line.clone();
        o.arc.initial_axis = Coordinate::Temperature;
        o.arc.sign = sign;
        o.arc.target = None;
        let mut line = SegmentResult::default();
        let result = diagram::three_phase_line(
            self.b,
            self.m,
            s,
            FixedSection::Neither,
            &o,
            self.w,
            &mut line,
        );
        let mut to = exit(&line, &o);
        if to == Node::Unlocated
            && (line.path.arc.exhausted.is_none() || diagram::near_termination(&line))
            && let Some(r) = line.path.states.last()
            && !self.w.exhausted()
        {
            let near = DiagramSeed::from_result(r)?;
            for pair in [[0, 1], [0, 2], [1, 2]] {
                let [i, j] = pair;
                let (a, b) = (&near.phases[i], &near.phases[j]);
                let coalesced = line.path.stop == Stop::PhasesCoalesced
                    && line.path.rejected.last().is_some_and(|r| {
                        r.topology_event == crate::driver::TopologyEvent::Coalescence(i, j)
                    });
                if coalesced || a.separation(b) <= o.arc.options.envelope_straddle {
                    let seed = CriticalSeed::from_pair(&near, pair)?;
                    to = self.endpoint(&seed, [a.kind, b.kind], Some(&line.path))?;
                    break;
                }
            }
        }
        self.record(Node::ThreePhase(k), to, Connection::ThreePhase, line);
        diagram::hard_failure(&result)?;
        if let Err(e) = result {
            self.out.failures.push(e);
        }
        Ok(())
    }
    fn section(
        &mut self,
        queue: &mut diagram::SectionQueue,
        pure: [&HelmholtzModel; 2],
        t: f64,
        triples: &mut Vec<DiagramSeed>,
    ) -> Result<()> {
        while self.available() {
            let section = &queue.section;
            let (searches, branches, points) = (
                section.searches.len(),
                section.branches.len(),
                section.points.len(),
            );
            let result = queue.advance(self.b, self.m, pure, t, &self.options, self.w);
            let section = &queue.section;
            for search in &section.searches[searches..] {
                self.options.max_searches -= 1;
                if let Ok(d) = &search.result {
                    diagram::debit_discovery(&mut self.options.discovery, d);
                }
            }
            for branch in &section.branches[branches..] {
                self.options.max_branches -= 1;
                diagram::debit_monitor(&mut self.options.line.monitor, &branch.trace);
            }
            self.out.graph.exhausted = section.exhausted.clone();
            result?;
            for point in &section.points[points..] {
                if point.kind == diagram::SpecialPoint::ThreePhase
                    && let Ok(r) = &point.result
                    && r.success
                {
                    let seed = DiagramSeed::from_result(r)?;
                    if !triples
                        .iter()
                        .any(|other| diagram::same_point(&seed, other))
                    {
                        let i = triples.len();
                        self.three(i, &seed, -1.)?;
                        self.three(i, &seed, 1.)?;
                        triples.push(seed);
                    }
                }
            }
            if queue.done() {
                break;
            }
        }
        Ok(())
    }
    fn build(&mut self, pure: [&HelmholtzModel; 2], temperatures: &[f64]) -> Result<()> {
        use PhaseKind::*;
        if !self.available() {
            return Ok(());
        }
        for m in pure {
            if !self.available() {
                return Ok(());
            }
            let result = crate::pure_saturation::critical_result(self.b, m, None, self.w);
            let defect = diagram::hard_failure(&result);
            self.out.pure.push(result);
            defect?;
        }
        for i in 0..2 {
            let Ok(r) = &self.out.pure[i] else { continue };
            if !r.success {
                continue;
            }
            let pure = DiagramSeed::from_result(r)?;
            let mut limits = vec![];
            for floor in [
                self.options.line.floor,
                self.options.line.floor / 2.,
                self.options.line.floor / 4.,
            ] {
                if !self.available() {
                    return Ok(());
                }
                let mut state = pure.clone();
                let mut z = vec![floor; 2];
                z[i] = 1. - floor;
                state.phases[0].composition = z;
                let result = mixture_critical_point(
                    self.b,
                    self.m,
                    &CriticalSeed {
                        state,
                        mode: vec![],
                    },
                    self.w,
                );
                let defect = diagram::hard_failure(&result);
                if let Ok(r) = &result
                    && r.success
                {
                    limits.push(DiagramSeed::from_result(r)?);
                }
                self.out.lifts.push((i, floor, result));
                defect?;
            }
            if let [a, b, c] = limits.as_slice() {
                // Compare two successive linear extrapolations to the
                // independent pure solve. Their difference measures refinement.
                let values = |s: &DiagramSeed| [s.temperature, s.pressure, s.phases[0].density];
                let [p, coarse, mid, fine] = [&pure, a, b, c].map(values);
                if (0..3).all(|j| {
                    let x = 2. * mid[j] - coarse[j];
                    let y = 2. * fine[j] - mid[j];
                    diagram::close(y, p[j]) || (y - p[j]).abs() <= (x - y).abs()
                }) {
                    self.out.pure_connections[i] = Some(a.clone());
                }
            }
        }
        for i in 0..2 {
            let Some(mut state) = self.out.lifts.iter().find_map(|(index, floor, r)| {
                if *index != i || *floor != self.options.line.floor {
                    return None;
                }
                r.as_ref()
                    .ok()
                    .filter(|r| r.success)
                    .and_then(|r| DiagramSeed::from_result(r).ok())
            }) else {
                continue;
            };
            // Preserve the exact declared floor. exp(log(x)) can round
            // the minority fraction outside the closed lever domain.
            state.phases[0].composition[i] = 1. - self.options.line.floor;
            state.phases[0].composition[1 - i] = self.options.line.floor;
            let from = if self.out.pure_connections[i].is_some() {
                Node::Pure(i)
            } else {
                Node::Bound(Coordinate::Lever(0))
            };
            self.critical(
                from,
                CriticalSeed {
                    state,
                    mode: vec![],
                },
                if i == 0 { -1. } else { 1. },
                [Liquid, Vapor],
            )?;
        }
        let mut triples = vec![];
        for t in std::iter::once(self.options.line.arc.temperature[0])
            .chain(temperatures.iter().copied())
        {
            if !self.available() {
                return Ok(());
            }
            if self.options.max_searches == 0 {
                self.out.graph.exhausted = Some(crate::continuation::ArcLimit::Searches);
                return Ok(());
            }
            let mut queue = diagram::SectionQueue::default();
            let result = self.section(&mut queue, pure, t, &mut triples);
            self.out.sections.push(queue.section);
            result?;
        }
        let count = self.out.endpoint_nodes.len();
        for i in 0..count {
            let ep = &self.out.endpoints[self.out.endpoint_nodes[i]];
            if !ep.result.success || ep.side == EndpointSide::Unresolved {
                continue;
            }
            let pair = ep.pair;
            let mut state = DiagramSeed::from_result(&ep.result)?;
            state.phases.truncate(1);
            // The projected spectator gradient chooses the stable direction.
            self.critical(
                Node::Endpoint(i),
                CriticalSeed {
                    state,
                    mode: vec![],
                },
                1.,
                pair,
            )?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        characteristic::ContinuationOptions,
        compile::compile_declared,
        continuation::ArclengthRequest,
        declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology, Section},
        nlp::PounceBackend,
        rows,
    };
    use AmountKind::Free;
    use EndpointSide::{Lower, Unresolved, Upper};
    use PhaseKind::{Liquid, Vapor};
    #[allow(dead_code)]
    mod gibbs {
        include!("../tests/common/gibbs.rs");
    }

    fn model() -> HelmholtzModel {
        let mut p = gibbs::model(&[0, 0]).parameters().clone();
        for (i, (m, s, e)) in [(1., 3.7039, 150.03), (2.6896, 3.7729, 231.2)]
            .into_iter()
            .enumerate()
        {
            p.segment_count[i] = m;
            p.sigma_constant[i] = s;
            p.dispersion_energy_over_k[i] = e;
        }
        p.k_ij.fill(0.);
        HelmholtzModel::new(p, vec![]).unwrap()
    }
    fn start(scale: f64) -> DiagramSeed {
        let phase = |kind, x, y, d| PhaseSeed {
            kind,
            composition: vec![x, y],
            density: d * scale,
        };
        DiagramSeed {
            temperature: 115.97658942678635 * scale,
            pressure: 129334.70437287146,
            phases: vec![
                phase(
                    Liquid,
                    0.7090883811433499,
                    0.2909116188566501,
                    18631.54615339774,
                ),
                phase(
                    Vapor,
                    0.999999999584224,
                    4.1577606656159523e-10,
                    139.52085875366197,
                ),
                phase(
                    Liquid,
                    0.6774351761609684,
                    0.3225648238390316,
                    18058.494514615082,
                ),
            ],
        }
    }
    fn options(max_steps: usize) -> diagram::DiagramOptions {
        diagram::DiagramOptions {
            line: LineOptions {
                floor: 1e-12,
                monitor: None,
                arc: ArclengthRequest {
                    options: ContinuationOptions {
                        initial_step: 0.05,
                        minimum_step: 1e-6,
                        max_steps,
                        max_retries_per_step: 10,
                        envelope_max_log_step: 0.05,
                        envelope_straddle: 0.01,
                    },
                    maximum_step: 0.2,
                    resolution: 1e-6,
                    max_refinements: 32,
                    initial_axis: Coordinate::Temperature,
                    sign: 1.,
                    temperature: [100., 1000.],
                    pressure: [1., 2e8],
                    target: None,
                    straddle: false,
                },
            },
            feeds: vec![],
            seeds: vec![],
            discovery: Default::default(),
            max_searches: 1,
            max_branches: 1,
        }
    }
    // Methane/pentane E7 and V8. Each retained state uses the preceding tangent's border.
    #[derive(Clone, Copy)]
    struct Frozen {
        point: [f64; 15],
        direction: [f64; 15],
        metric: [f64; 15],
    }
    const E7_3: Frozen = Frozen {
        point: [
            -0.36478147612136813,
            -1.1853092765334128,
            1.0000000000000002,
            -0.7806946286313036,
            -4.1944867326302383e-10,
            -21.592079809940785,
            -6.108496965908941,
            -0.3672927563943236,
            -1.1796277326960878,
            -0.7803495932798978,
            116.01091711650878,
            129656.26926497307,
            -0.014740015144622969,
            4.86283946422094,
            -16.95531524237385,
        ],
        direction: [
            -0.2781119321511153,
            0.6352371140420083,
            -4.386116445656548e-18,
            0.03828257529315641,
            -1.162876698704744e-11,
            0.027727206696290228,
            0.007091745666647503,
            0.28172424716030997,
            -0.6313209183151878,
            -0.03863249181996037,
            0.10825964266377253,
            1015.0147390595748,
            -0.193427717362466,
            0.006687845109403429,
            0.03314576379342522,
        ],
        metric: [
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.234567901234568e-06,
            2.500000025e-17,
            1.000040001200032,
            0.0,
            0.0,
        ],
    };
    const E7_5: Frozen = Frozen {
        point: [
            -0.36603045683061347,
            -1.182477752568371,
            1.0000000000000002,
            -0.780522956126849,
            -4.1945990470014926e-10,
            -21.592053032915135,
            -6.108490117200331,
            -0.36603642557554683,
            -1.1824642487239203,
            -0.7805221360495977,
            116.0110216671298,
            129657.24953116423,
            -0.01560670151042203,
            4.862845922861161,
            -16.95528323252761,
        ],
        direction: [
            -0.27999960563480364,
            0.6343446434838332,
            -4.1269772490557254e-18,
            0.038480982046039405,
            -1.6723116561510244e-12,
            0.003986832958265009,
            0.0010197040594705862,
            0.2799713409033459,
            -0.6325424165672144,
            -0.03845604539389501,
            0.015566556592560014,
            145.95224647539015,
            -0.19425533674376966,
            0.0009616266777075638,
            0.004765947031306543,
        ],
        metric: [
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.234567901234568e-06,
            2.500000025e-17,
            1.000040001200032,
            0.0,
            0.0,
        ],
    };
    const V8_5: Frozen = Frozen {
        point: [
            -0.36604020796465386,
            -1.1824556915017794,
            1.0,
            -0.7805216158602132,
            -4.194598793381417e-10,
            -21.592053099791542,
            -6.108490134305724,
            -0.3660457015511478,
            -1.1824432630559272,
            -0.7805208610858556,
            116.0110214060092,
            129657.24708283959,
            -0.015613463709179917,
            4.862845906730019,
            -16.95528331247351,
        ],
        direction: [
            -0.2840878262284975,
            0.6436019362437859,
            4.187054357557408e-18,
            0.03904312952521568,
            -1.6686868337578717e-12,
            0.003978191257118679,
            0.0010174925594171017,
            0.27547671040616045,
            -0.6223855155109956,
            -0.037839000642443076,
            0.015532807376221983,
            145.6357239193942,
            -0.1970911854598741,
            0.0009595411484177749,
            0.004755615660839313,
        ],
        metric: [
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.234567901234568e-06,
            2.500000025e-17,
            1.000040001200032,
            0.0,
            0.0,
        ],
    };
    fn twin() -> Frozen {
        let mut x = E7_5;
        x.point[7] = x.point[0];
        x.point[8] = x.point[1];
        x.point[9] = x.point[3];
        x
    }
    fn path(states: &[Frozen]) -> ContinuationResult {
        let mut line = SegmentResult::default();
        diagram::three_phase_line(
            &mut PounceBackend,
            &model(),
            &start(1.),
            FixedSection::Neither,
            &options(1).line,
            &mut DriverLimits::default(),
            &mut line,
        )
        .unwrap();
        let mut path = line.path;
        let template = path.states.last().unwrap();
        path.states = states
            .iter()
            .map(|x| {
                let mut r = template.clone();
                r.compiled = r
                    .compiled
                    .with_section(Section {
                        origin: x.point.to_vec(),
                        normal: x
                            .direction
                            .iter()
                            .zip(x.metric)
                            .map(|(d, m)| d * m)
                            .collect(),
                    })
                    .unwrap();
                r.state =
                    Some(rows::prepare_point(&r.compiled, &x.point, Default::default()).unwrap());
                r.correction[10] = 5.381e-11;
                r
            })
            .collect();
        path.arc
            .tangents
            .resize(states.len(), path.arc.tangents[0].clone());
        path
    }
    fn seed() -> CriticalSeed {
        CriticalSeed::from_pair(
            &DiagramSeed::from_result(&path(&[E7_5]).states[0]).unwrap(),
            [0, 2],
        )
        .unwrap()
    }
    fn solved() -> EquilibriumResult {
        let ep = critical_endpoint(
            &mut PounceBackend,
            &model(),
            &seed(),
            [Liquid, Liquid],
            &[],
            1e-12,
            &mut DriverLimits::default(),
        )
        .unwrap();
        assert!(ep.result.success);
        ep.result
    }
    #[test]
    fn side_needs_one_resolved_direction() {
        let mut r = solved();
        let t = r.state.as_ref().unwrap().temperature;
        let j = r.compiled.layout().column(Coordinate::Temperature).unwrap();
        let err = r.correction[j]
            .abs()
            .max(t * r.compiled.inputs().policy.tolerances.row);
        let at = |kelvin| AdjacentTemperature { kelvin, error: 0. };
        let below = at(t - 0.01);
        let above = at(t + 0.01);
        let wide = AdjacentTemperature {
            error: 0.02,
            ..above
        };
        assert_eq!(endpoint_side(&r, &[below]), Upper);
        assert_eq!(endpoint_side(&r, &[above]), Lower);
        assert_eq!(endpoint_side(&r, &[below, wide]), Upper);
        for a in [
            &[][..],
            &[below, above],
            &[at(t)],
            &[at(t - err)],
            &[at(t + err)],
            &[wide],
        ] {
            assert_eq!(endpoint_side(&r, a), Unresolved);
        }
        r.success = false;
        assert_eq!(endpoint_side(&r, &[below]), Unresolved);
    }
    #[test]
    fn near_coincident_neighbor_carries_its_uncertainty() {
        let r = solved();
        if let Ok(a) = AdjacentTemperature::from_result(&path(&[E7_5]).states[0]) {
            let side = endpoint_side(&r, &[a]);
            assert!(
                a.error > (a.kelvin - r.state.unwrap().temperature).abs() && side != Lower,
                "{a:?} {side:?}"
            );
        }
    }
    #[test]
    fn uncertifiable_neighbor_is_refused() {
        let p = path(&[twin(), V8_5]);
        AdjacentTemperature::from_result(&p.states[0]).unwrap_err();
        if let Ok(a) = AdjacentTemperature::from_result(&p.states[1]) {
            assert!(a.error > (a.kelvin - solved().state.unwrap().temperature).abs());
        }
    }
    #[test]
    fn approach_reaches_the_nearest_resolved_state() {
        let r = solved();
        for (states, expected) in [
            (&[E7_3, E7_5][..], &[E7_5, E7_3][..]),
            (&[E7_3, twin()], &[E7_3]),
            (&[E7_3, E7_5, E7_5], &[E7_5, E7_5, E7_3]),
            (&[E7_3, E7_5, twin()], &[E7_5, E7_3]),
            (&[E7_5, E7_3], &[E7_3]),
        ] {
            let a = approach_neighbors(&r, &path(states));
            assert_eq!(endpoint_side(&r, &a), Upper);
            assert!(
                a.iter()
                    .map(|x| x.kelvin)
                    .eq(expected.iter().map(|x| x.point[10]))
            );
        }
    }
    #[test]
    fn approach_stops_at_a_temperature_turn() {
        let r = solved();
        let mut p = path(&[E7_3, E7_5, E7_5]);
        for (t, d) in p.arc.tangents.iter_mut().zip([-1., 1., 1.]) {
            t.direction[10] = d;
            t.uncertainty[10] = 0.;
        }
        let a = approach_neighbors(&r, &p);
        assert_eq!((a.len(), endpoint_side(&r, &a)), (2, Unresolved));
        p.arc.tangents[1].uncertainty[10] = 2.;
        for _ in 0..2 {
            let a = approach_neighbors(&r, &p);
            assert_eq!((a.len(), endpoint_side(&r, &a)), (3, Upper));
            p.arc.tangents.pop();
        }
    }
    #[test]
    fn shared_endpoint_keeps_its_side_and_node() {
        let s = seed();
        let pair = [Liquid, Liquid];
        let below = path(&[E7_3]);
        let wide = path(&[E7_5]);
        for paths in [[&below, &wide], [&wide, &below]] {
            let mut run = GlobalRun {
                b: &mut PounceBackend,
                m: &model(),
                w: &mut DriverLimits::default(),
                out: &mut GlobalDiagram::default(),
                options: options(1),
            };
            for p in paths {
                assert_eq!(run.endpoint(&s, pair, Some(p)).unwrap(), Node::Endpoint(0));
            }
            assert_eq!(run.out.graph.sides, [Upper]);
            assert_eq!(run.out.endpoints[0].side, Upper);
            assert_eq!(run.endpoint(&s, pair, None).unwrap(), Node::Endpoint(0));
            assert_eq!(run.out.graph.sides, [Upper]);
            let ep = &mut run.out.endpoints[0];
            ep.adjacent.push(AdjacentTemperature {
                kelvin: ep.result.state.as_ref().unwrap().temperature + 0.01,
                error: 0.,
            });
            assert_eq!(
                run.endpoint(&s, pair, Some(&below)).unwrap(),
                Node::Endpoint(0)
            );
            assert_eq!(run.out.graph.sides, [Unresolved]);
            assert_eq!(run.out.endpoints[0].side, Unresolved);
        }
        let mut run = GlobalRun {
            b: &mut PounceBackend,
            m: &model(),
            w: &mut DriverLimits::default(),
            out: &mut GlobalDiagram::default(),
            options: options(1),
        };
        assert_eq!(
            run.endpoint(&s, pair, Some(&path(&[twin(), twin()])))
                .unwrap(),
            Node::Endpoint(0)
        );
        assert_eq!(run.out.graph.sides, [Unresolved]);
        assert!(run.out.endpoints[0].adjacent.is_empty() && run.out.failures.is_empty());
    }
    #[test]
    fn three_phase_traces_never_flip_a_near_coincident_endpoint() {
        let mut upper = false;
        for k in [-25, -22, -20, -17, -16, -14, -7, -4, 0, 4, 5, 8] {
            let mut run = GlobalRun {
                b: &mut PounceBackend,
                m: &model(),
                w: &mut DriverLimits::default(),
                out: &mut GlobalDiagram::default(),
                options: options(300),
            };
            run.three(0, &start(1. + f64::from(k) * 1e-13), 1.).unwrap();
            for ep in &run.out.endpoints {
                if !ep.result.success {
                    continue;
                }
                assert_eq!(run.out.graph.edges[0].to, Node::Endpoint(0));
                let q = DiagramSeed::from_result(&ep.result).unwrap();
                assert!((q.temperature / 116.01102133106525 - 1.).abs() < 1e-10);
                assert!((q.pressure / 129657.24638017641 - 1.).abs() < 1e-10);
                assert_ne!(ep.side, Lower, "k={k}");
                upper |= ep.side == Upper;
            }
        }
        assert!(upper);
    }
}
