//! Neutral phase-boundary cells. A seed names every phase in model order.
//! The first phase carries the inventory except at a heteroazeotrope.
use crate::{
    EventPolicy, MonitorOptions, SegmentRequest, SegmentResult,
    boundary::{boundary_start, correct, densities, refused},
    compile::{CompiledModel, CompiledSystem, compile_locus, compile_special},
    continuation::{ArcLimit, ArclengthRequest, release_intensive, trace_arclength_into},
    declared::{DeclaredInputs, DeclaredTopology},
    driver::{DriverLimits, EquilibriumResult, StartPoint, Work},
    layout::{Condition, Coordinate, loci::Locus},
    nlp::NlpBackend,
    problem::*,
    pure_saturation,
    stability::{DiscoveryResult, StabilityOptions, discover_phases},
    trace_segments_into,
};
use PhaseKind::{Liquid, Vapor};
use epcsaft_props::HelmholtzModel;

#[derive(Clone, Debug)]
pub struct PhaseSeed {
    pub kind: PhaseKind,
    pub composition: Vec<f64>,
    pub density: f64,
}
impl PhaseSeed {
    /// The approach to coalescence is a seed criterion, never an
    /// admission test. Trace species carry absolute mole-fraction weight.
    pub(crate) fn separation(&self, other: &Self) -> f64 {
        self.composition
            .iter()
            .zip(&other.composition)
            .map(|(a, b)| (a - b).abs())
            .fold((self.density / other.density).ln().abs(), f64::max)
    }
}

pub(crate) fn near_termination(line: &SegmentResult) -> bool {
    use crate::characteristic::ContinuationStop::*;
    matches!(line.path.stop, PhasesCoalesced | StepTooSmall | BranchLost)
        || line.path.arc.exhausted == Some(ArcLimit::Retries)
}

#[derive(Clone, Debug)]
pub struct DiagramSeed {
    pub temperature: f64,
    pub pressure: f64,
    pub phases: Vec<PhaseSeed>,
}
impl DiagramSeed {
    pub fn from_result(r: &EquilibriumResult) -> Result<Self> {
        let at = r
            .state
            .as_ref()
            .ok_or_else(|| refused("missing phase state"))?;
        Ok(Self {
            temperature: at.temperature,
            pressure: at.pressure,
            phases: at
                .phases
                .iter()
                .zip(densities(at))
                .zip(r.compiled.phases())
                .map(|((f, d), p)| {
                    // Normalize only the physical seed. The solved log chart and
                    // its derivative cache retain the actual simplex residual.
                    let sum = f.composition.iter().sum::<f64>();
                    require(positive(sum), "invalid phase composition sum")?;
                    Ok(PhaseSeed {
                        kind: p.kind,
                        composition: f.composition.iter().map(|x| x / sum).collect(),
                        density: d,
                    })
                })
                .collect::<Result<_>>()?,
        })
    }
}
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FixedSection {
    Temperature(f64),
    Pressure(f64),
    Both(f64, f64),
    Neither,
}
impl FixedSection {
    pub(crate) fn specification(self, seed: &DiagramSeed) -> Specification {
        use Intensive::*;
        Specification {
            temperature: match self {
                Self::Temperature(t) | Self::Both(t, _) => Fixed(t),
                _ => Free(Some(seed.temperature)),
            },
            pressure: match self {
                Self::Pressure(p) | Self::Both(_, p) => Fixed(p),
                _ => Free(Some(seed.pressure)),
            },
            targets: vec![],
        }
    }
}

pub(crate) fn inputs(
    m: &HelmholtzModel,
    z: Vec<f64>,
    spec: Specification,
) -> Result<DeclaredInputs> {
    let mut a = pure_saturation::neutral_inputs(m, spec.temperature, spec.pressure)?;
    require(z.len() == a.species.len(), "diagram model width")?;
    a.feed.values = z;
    Ok(a)
}

pub(crate) fn prepare(
    m: &HelmholtzModel,
    s: &DiagramSeed,
    fixed: FixedSection,
    azeo: bool,
) -> Result<(DeclaredInputs, DeclaredTopology)> {
    let n = m.parameters().component_count();
    require(
        !s.phases.is_empty()
            && s.phases.len() <= 3
            && s.phases.iter().all(|p| {
                p.composition.len() == n
                    && p.composition.iter().copied().all(positive)
                    && positive(p.density)
            }),
        "invalid phase seed",
    )?;
    let a = inputs(m, s.phases[0].composition.clone(), fixed.specification(s))?;
    let t = a.specification.temperature.seed().unwrap();
    let mut phases = s
        .phases
        .iter()
        .enumerate()
        .map(|(i, f)| {
            require(
                (f.composition.iter().sum::<f64>() - 1.).abs()
                    <= a.policy.tolerances.composition_sum,
                "invalid seed composition",
            )?;
            Ok(PhaseSpec {
                name: format!("phase{i}"),
                kind: f.kind,
                support: (0..n).collect(),
                amount: if i == 0 || (azeo && s.phases.len() == 3 && i == 1) {
                    AmountKind::Free
                } else {
                    AmountKind::Pinned(0.)
                },
                composition_guess: f.composition.clone(),
                packing_guess: Some(
                    f.density
                        * m.packing_fraction_coefficient(t, &f.composition)
                            .map_err(refused)?,
                ),
            })
        })
        .collect::<Result<Vec<_>>>()?;
    Ok((a, DeclaredTopology::new(phases.remove(0), phases)?))
}
pub(crate) fn start(c: &CompiledSystem, w: &mut DriverLimits) -> Result<StartPoint> {
    if w.exhausted() {
        return Err(DeclaredError::Budget(None));
    }
    w.evaluate()?;
    let mut y = if c
        .condition()
        .is_some_and(|a| matches!(a, Condition::Critical { .. }))
    {
        boundary_start(c)?.coordinates
    } else {
        crate::driver::cold_start(c)?
    };
    for (i, p) in c.phases().iter().enumerate() {
        let f = &c.layout().phases()[i];
        for (j, x) in f.composition.clone().zip(&p.composition_guess) {
            y[j] = x.ln();
        }
        if let Some(eta) = p.packing_guess {
            y[f.volume.unwrap()] = eta.ln();
        }
    }
    Ok(StartPoint::coordinates(y))
}
/// With no section this is a binary VLLE point or a ternary triangle.
/// One section defines a binary Pxy/Txy, a ternary binodal or a VLLE line.
pub fn coexistence_cell(
    m: &HelmholtzModel,
    s: &DiagramSeed,
    fixed: FixedSection,
    floor: f64,
    section: Option<Coordinate>,
) -> Result<CompiledSystem> {
    require(s.phases.len() >= 2, "coexistence needs a pair")?;
    let (a, top) = prepare(m, s, fixed, false)?;
    compile_locus(
        &CompiledModel::Helmholtz(m.clone()),
        &top,
        &a,
        None,
        Locus { floor, section },
    )
}
pub fn three_phase_point(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    s: &DiagramSeed,
    fixed: FixedSection,
    floor: f64,
    w: &mut DriverLimits,
) -> Result<EquilibriumResult> {
    require(s.phases.len() == 3, "three phases required")?;
    let c = coexistence_cell(m, s, fixed, floor, None)?;
    correct(b, &c, &start(&c, w)?, w)
}
fn azeotrope_cell(
    m: &HelmholtzModel,
    s: &DiagramSeed,
    fixed: FixedSection,
) -> Result<CompiledSystem> {
    let (a, top) = prepare(m, s, fixed, true)?;
    compile_special(
        &CompiledModel::Helmholtz(m.clone()),
        &top,
        &a,
        &Condition::Azeotrope,
    )
}
pub fn azeotrope_point(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    s: &DiagramSeed,
    fixed: FixedSection,
    w: &mut DriverLimits,
) -> Result<EquilibriumResult> {
    let c = azeotrope_cell(m, s, fixed)?;
    let mut r = correct(b, &c, &start(&c, w)?, w)?;
    // A disappearing liquid can be detected by the topology gate before
    // the split test. Preserve that event alongside the split refusal.
    if s.phases.len() == 3
        && (r.success
            || r.converged
                && matches!(
                    r.topology_event,
                    crate::driver::TopologyEvent::PhaseDisappearance(_)
                ))
    {
        let at = r.state.as_ref().unwrap();
        let err = |i: usize| {
            r.correction
                .get(i)
                .map_or(f64::INFINITY, |v| v.abs())
                .max(c.inputs().policy.tolerances.row)
        };
        let positive_amounts =
            (0..2).all(|i| at.phases[i].amount > err(c.layout().phases()[i].amount.unwrap()));
        let between = c.rank() != 2 || {
            let x = |i: usize| at.phases[i].composition[0];
            let dx = |i: usize| x(i) * err(c.layout().phases()[i].composition.start);
            (x(0) - x(2)) * (x(1) - x(2)) < 0.
                && (0..2).all(|i| (x(i) - x(2)).abs() > dx(i) + dx(2))
        };
        if !positive_amounts || !between {
            r.success = false;
            r.failure = Some(refused("unresolved heteroazeotrope split"));
        }
    }
    Ok(r)
}
#[derive(Clone)]
pub struct LineOptions {
    pub arc: ArclengthRequest,
    pub floor: f64,
    pub monitor: Option<MonitorOptions>,
}
pub(crate) fn trace(
    b: &mut dyn NlpBackend,
    c: &CompiledSystem,
    o: &LineOptions,
    w: &mut DriverLimits,
    out: &mut SegmentResult,
) -> Result<()> {
    let seed = start(c, w)?;
    if let Some(monitor) = &o.monitor {
        let req = SegmentRequest {
            arc: o.arc.clone(),
            policy: EventPolicy::Stop,
            monitor: Some(monitor.clone()),
            max_branches: 1,
            max_subsets: 0,
        };
        trace_segments_into(b, c, &seed, &req, w, out)
    } else {
        trace_arclength_into(b, c, &seed, &o.arc, w, &mut out.path)
    }
}
pub(crate) fn trace_junction(
    b: &mut dyn NlpBackend,
    c: &CompiledSystem,
    o: &LineOptions,
    w: &mut DriverLimits,
    out: &mut SegmentResult,
    incident: (&EquilibriumResult, usize),
) -> Result<()> {
    let request = SegmentRequest {
        arc: o.arc.clone(),
        policy: EventPolicy::Stop,
        monitor: o.monitor.clone(),
        max_branches: 1,
        max_subsets: 0,
    };
    let seed = start(c, w)?;
    crate::boundary_event::trace_incident(b, c, &seed, &request, w, out, Some(incident))
}
pub fn three_phase_line(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    s: &DiagramSeed,
    fixed: FixedSection,
    o: &LineOptions,
    w: &mut DriverLimits,
    out: &mut SegmentResult,
) -> Result<()> {
    require(s.phases.len() == 3, "three phases required")?;
    let c = coexistence_cell(m, s, fixed, o.floor, Some(o.arc.initial_axis))?;
    trace(b, &c, o, w, out)
}
pub fn azeotrope_line(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    s: &DiagramSeed,
    o: &LineOptions,
    w: &mut DriverLimits,
    out: &mut SegmentResult,
) -> Result<()> {
    require(
        m.parameters().component_count() == 2 && s.phases.len() == 2,
        "binary homogeneous azeotrope line",
    )?;
    let fixed = match o.arc.initial_axis {
        Coordinate::Temperature => FixedSection::Temperature(s.temperature),
        Coordinate::Pressure => FixedSection::Pressure(s.pressure),
        _ => return Err(refused("azeotrope line axis")),
    };
    let c = release_intensive(&azeotrope_cell(m, s, fixed)?, o.arc.initial_axis)?;
    trace(b, &c, o, w, out)
}

#[derive(Clone)]
pub struct DiagramOptions {
    pub line: LineOptions,
    /// Physical compositions for interior discovery, including disconnected regions.
    pub feeds: Vec<Vec<f64>>,
    /// Supplied coexistence seeds are corrected on their own sections.
    pub seeds: Vec<DiagramSeed>,
    pub discovery: StabilityOptions,
    pub max_searches: usize,
    pub max_branches: usize,
}
pub struct Branch {
    pub seed: DiagramSeed,
    pub sign: f64,
    pub trace: SegmentResult,
    pub duplicate_of: Option<usize>,
    /// Parent point index and removed phase ordinal.
    pub incident: Option<(usize, usize)>,
    pub work: Work,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SpecialPoint {
    ThreePhase,
    Azeotrope,
    Heteroazeotrope,
    Plait,
}
pub struct PointAttempt {
    pub kind: SpecialPoint,
    pub seed: DiagramSeed,
    pub result: Result<EquilibriumResult>,
    pub work: Work,
}
pub struct DiscoveryAttempt {
    pub feed: Vec<f64>,
    pub result: Result<DiscoveryResult>,
    pub work: Work,
}
#[derive(Default)]
pub struct PhaseDiagram {
    pub pure: Vec<(usize, Result<pure_saturation::PureSaturation>, Work)>,
    pub searches: Vec<DiscoveryAttempt>,
    pub branches: Vec<Branch>,
    pub points: Vec<PointAttempt>,
    pub failures: Vec<DeclaredError>,
    pub exhausted: Option<ArcLimit>,
    pub work: Work,
}

pub(crate) fn close(a: f64, b: f64) -> bool {
    use epcsaft_core::numerical_policy::{EQUILIBRIUM_POLISH_CORRECTION, EQUILIBRIUM_ROW_RESIDUAL};
    (a - b).abs()
        <= EQUILIBRIUM_POLISH_CORRECTION
            .value
            .max(EQUILIBRIUM_ROW_RESIDUAL.value * a.abs().max(b.abs()))
}
fn same_phase(p: &PhaseSeed, q: &PhaseSeed) -> bool {
    p.kind == q.kind && same_fluid(p, q)
}
pub(crate) fn same_fluid(p: &PhaseSeed, q: &PhaseSeed) -> bool {
    close(p.density, q.density)
        && p.composition.len() == q.composition.len()
        && p.composition
            .iter()
            .zip(&q.composition)
            .all(|(&a, &b)| close(a, b))
}
pub(crate) fn same_point(x: &DiagramSeed, y: &DiagramSeed) -> bool {
    close(x.temperature, y.temperature)
        && close(x.pressure, y.pressure)
        && x.phases.len() == y.phases.len()
        && x.phases
            .iter()
            .all(|p| y.phases.iter().any(|q| same_phase(p, q)))
}
/// Compare physical tangent components after the same phase permutation.
/// Opposite orientations of the same locus represent the same tangent line.
pub fn same_section(a: &SegmentResult, i: usize, b: &SegmentResult, j: usize) -> bool {
    let section = |r: &SegmentResult, k: usize| {
        let state = r.path.states.get(k)?;
        let s = DiagramSeed::from_result(state).ok()?;
        let t = r.path.arc.tangents.get(k)?;
        let l = state.compiled.layout();
        let mut v = vec![
            l.column(Coordinate::Temperature)
                .map_or(0., |i| t.direction[i] / s.temperature),
            l.column(Coordinate::Pressure)
                .map_or(0., |i| t.direction[i] / s.pressure),
        ];
        for (p, f) in l.phases().iter().enumerate() {
            v.push(t.density[p]);
            v.extend_from_slice(&t.direction[f.composition.clone()]);
        }
        let norm = v.iter().copied().fold(0., f64::hypot);
        for x in &mut v {
            *x /= norm;
        }
        Some((s, v))
    };
    let (Some((x, u)), Some((y, v))) = (section(a, i), section(b, j)) else {
        return false;
    };
    if !close(x.temperature, y.temperature)
        || !close(x.pressure, y.pressure)
        || x.phases.len() != y.phases.len()
    {
        return false;
    }
    let mut permuted = v[..2].to_vec();
    let mut matched = vec![false; y.phases.len()];
    for p in &x.phases {
        let Some(k) = y
            .phases
            .iter()
            .enumerate()
            .position(|(k, q)| !matched[k] && same_phase(p, q))
        else {
            return false;
        };
        matched[k] = true;
        let width = p.composition.len() + 1;
        permuted.extend_from_slice(&v[2 + k * width..2 + (k + 1) * width]);
    }
    [-1., 1.]
        .iter()
        .any(|sign| u.iter().zip(&permuted).all(|(&p, &q)| close(p, q * sign)))
}

pub fn binary_phase_diagram(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    pure: [&HelmholtzModel; 2],
    fixed: FixedSection,
    o: &DiagramOptions,
    w: &mut DriverLimits,
    out: &mut PhaseDiagram,
) -> Result<()> {
    require(
        m.parameters().component_count() == 2
            && matches!(
                fixed,
                FixedSection::Temperature(_) | FixedSection::Pressure(_)
            ),
        "binary diagram requires T or P",
    )?;
    build(b, m, &pure, fixed, o, w, out)
}
pub fn ternary_phase_diagram(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    t: f64,
    p: f64,
    o: &DiagramOptions,
    w: &mut DriverLimits,
    out: &mut PhaseDiagram,
) -> Result<()> {
    require(
        m.parameters().component_count() == 3 && positive(t) && positive(p),
        "ternary diagram requires T and P",
    )?;
    build(b, m, &[], FixedSection::Both(t, p), o, w, out)
}

fn build(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    pure: &[&HelmholtzModel],
    fixed: FixedSection,
    o: &DiagramOptions,
    w: &mut DriverLimits,
    out: &mut PhaseDiagram,
) -> Result<()> {
    out.work = Work::default();
    let mut builder = Builder {
        b,
        m,
        fixed,
        o,
        w,
        out,
        global: false,
    };
    builder.run(pure, &mut Vec::new())
}

/// A global section yields at each admitted triple. Resume the remaining
/// directions only after both incident temperature directions have run.
#[derive(Default)]
pub(crate) struct SectionQueue {
    pub(crate) section: PhaseDiagram,
    pending: Vec<(DiagramSeed, Vec<f64>)>,
}
impl SectionQueue {
    pub(crate) fn advance(
        &mut self,
        b: &mut dyn NlpBackend,
        m: &HelmholtzModel,
        pure: [&HelmholtzModel; 2],
        t: f64,
        o: &DiagramOptions,
        w: &mut DriverLimits,
    ) -> Result<()> {
        let mut builder = Builder {
            b,
            m,
            fixed: FixedSection::Temperature(t),
            o,
            w,
            out: &mut self.section,
            global: true,
        };
        builder.run(&pure, &mut self.pending)
    }
    pub(crate) fn done(&self) -> bool {
        self.pending.is_empty()
    }
}
struct Builder<'a> {
    global: bool,
    b: &'a mut dyn NlpBackend,
    m: &'a HelmholtzModel,
    fixed: FixedSection,
    o: &'a DiagramOptions,
    w: &'a mut DriverLimits,
    out: &'a mut PhaseDiagram,
}
impl Builder<'_> {
    fn stopped(&self) -> bool {
        self.out.exhausted.is_some() || self.w.exhausted()
    }
    fn run(
        &mut self,
        pure: &[&HelmholtzModel],
        queue: &mut Vec<(DiagramSeed, Vec<f64>)>,
    ) -> Result<()> {
        let before = self.w.budget_spent();
        let result = self.explore(pure, queue);
        let work = self.w.budget_spent().since(before);
        self.out.work.attempts += work.attempts;
        self.out.work.iterations += work.iterations;
        self.out.work.evaluations += work.evaluations;
        self.out.work.hessian_calls += work.hessian_calls;
        if self.w.exhausted() {
            self.out.exhausted = Some(ArcLimit::Driver(self.w.work_limit()));
        }
        result
    }
    fn explore(
        &mut self,
        pure: &[&HelmholtzModel],
        queue: &mut Vec<(DiagramSeed, Vec<f64>)>,
    ) -> Result<()> {
        if queue.is_empty() {
            self.initialize(pure, queue)?;
            queue.reverse();
        }
        while !self.stopped()
            && let Some((s, mut signs)) = queue.pop()
        {
            if s.phases.len() == 3 {
                self.point(s, SpecialPoint::ThreePhase)?;
            } else {
                self.branch(&s, signs.remove(0), None)?;
                if !signs.is_empty() {
                    queue.push((s, signs));
                }
            }
            if self.global {
                break;
            }
        }
        Ok(())
    }
    fn initialize(
        &mut self,
        pure: &[&HelmholtzModel],
        queue: &mut Vec<(DiagramSeed, Vec<f64>)>,
    ) -> Result<()> {
        let n = self.m.parameters().component_count();
        let floor = self.o.line.floor;
        require(
            positive(floor) && floor * (n as f64) < 1.,
            "invalid composition floor",
        )?;
        *queue = self
            .o
            .seeds
            .iter()
            .cloned()
            .map(|s| (s, vec![-1., 1.]))
            .collect();
        for (i, m) in pure.iter().enumerate() {
            if self.stopped() {
                return Ok(());
            }
            let before = self.w.budget_spent();
            let result = match self.fixed {
                FixedSection::Temperature(t) => {
                    pure_saturation::pure_saturation_pressure(self.b, m, t, self.w)
                }
                FixedSection::Pressure(p) => {
                    pure_saturation::pure_saturation_temperature(self.b, m, p, self.w)
                }
                _ => unreachable!(),
            };
            if let Ok(r) = &result {
                let mut z = vec![floor; 2];
                z[i] = 1. - floor;
                let phase = |kind, density| PhaseSeed {
                    kind,
                    density,
                    composition: z.clone(),
                };
                queue.push((
                    DiagramSeed {
                        temperature: r.temperature,
                        pressure: r.pressure,
                        phases: vec![
                            phase(Liquid, r.liquid_density),
                            phase(Vapor, r.vapor_density),
                        ],
                    },
                    vec![if i == 0 { -1. } else { 1. }],
                ));
            }
            let defect = hard_failure(&result);
            self.out
                .pure
                .push((i, result, self.w.budget_spent().since(before)));
            defect?;
        }
        let mut feeds = self.o.feeds.clone();
        if n == 2 {
            feeds.push(vec![0.5; 2])
        } else {
            for i in 0..3 {
                let mut z = vec![0.5; 3];
                z[i] = 0.;
                feeds.push(z);
            }
        }
        let (t, p) = match self.fixed {
            FixedSection::Temperature(t) => (t, self.o.line.arc.pressure[1]),
            FixedSection::Pressure(p) => (self.o.line.arc.temperature[0], p),
            FixedSection::Both(t, p) => (t, p),
            _ => unreachable!(),
        };
        let mut discovery = self.o.discovery.clone();
        for feed in feeds {
            if discovery.trial_budget == Some(0) || discovery.declaration_budget == Some(0) {
                self.out.exhausted = Some(if discovery.trial_budget == Some(0) {
                    ArcLimit::Trials
                } else {
                    ArcLimit::Searches
                });
                return Ok(());
            }
            if self.stopped() {
                return Ok(());
            }
            if self.out.searches.len() >= self.o.max_searches {
                self.out.exhausted = Some(ArcLimit::Searches);
                return Ok(());
            }
            let a = inputs(
                self.m,
                feed.clone(),
                Specification {
                    temperature: Intensive::Fixed(t),
                    pressure: Intensive::Fixed(p),
                    targets: vec![],
                },
            )?;
            let before = self.w.budget_spent();
            let result = discover_phases(self.b, self.m, &a, &discovery, self.w);
            if let Ok(d) = &result {
                debit_discovery(&mut discovery, d);
            }
            if let Ok(d) = &result
                && d.completed()
                && let Some(r) = d
                    .candidate
                    .as_ref()
                    .filter(|r| r.success && r.compiled.phases().len() >= 2)
            {
                let mut s = DiagramSeed::from_result(r)?;
                if n == 3
                    && let Some(k) = feed.iter().position(|&x| x == 0.)
                {
                    for f in &mut s.phases {
                        // Keep the introduced coordinate exact. Close the simplex
                        // on an existing species before feed normalization.
                        let x = &mut f.composition;
                        let (i, j) = if k == 0 {
                            (1, 2)
                        } else if k == 1 {
                            (0, 2)
                        } else {
                            (0, 1)
                        };
                        x[i] *= (1. - floor) / (x[i] + x[j]);
                        x[k] = floor;
                        x[j] = if j == 2 {
                            1. - (floor + x[i])
                        } else {
                            (1. - floor) - x[i]
                        };
                    }
                }
                queue.push((s, vec![-1., 1.]));
            }
            let defect = hard_failure(&result);
            self.out.searches.push(DiscoveryAttempt {
                feed,
                result,
                work: self.w.budget_spent().since(before),
            });
            defect?;
        }
        Ok(())
    }
    fn branch(
        &mut self,
        s: &DiagramSeed,
        mut sign: f64,
        incident: Option<(usize, usize)>,
    ) -> Result<()> {
        if !self.global && self.out.branches.len() >= self.o.max_branches {
            self.out.exhausted = Some(ArcLimit::Branches);
            return Ok(());
        }
        let mut line = self.o.line.clone();
        line.arc.sign = sign;
        // At a lifted binary edge hold the introduced fraction fixed for
        // the first corrector. Pinning a different fraction can force the
        // trace species below its floor before the first accepted state.
        if let Some(f) = s.phases.first()
            && f.composition.len() == 3
            && incident.is_none()
            && let Some(k) = f.composition.iter().position(|&x| x == line.floor)
        {
            line.arc.initial_axis = if k < 2 {
                Coordinate::Lever(k)
            } else {
                Coordinate::LogMoleFraction {
                    phase: 0,
                    species: 2,
                }
            };
        }
        // A resumed global section already debited the preceding prefix.
        if !self.global {
            for prior in &self.out.branches {
                debit_monitor(&mut line.monitor, &prior.trace);
            }
        }
        let before = self.w.budget_spent();
        let mut path = SegmentResult::default();
        let result = coexistence_cell(
            self.m,
            s,
            self.fixed,
            line.floor,
            Some(line.arc.initial_axis),
        )
        .and_then(|c| {
            if let Some((point, i)) = incident {
                let pin = self.out.points[point].result.as_ref().unwrap();
                trace_junction(self.b, &c, &line, self.w, &mut path, (pin, i))?;
                if let Some(t) = path.path.arc.tangents.first() {
                    sign = t.direction[c.layout().column(line.arc.initial_axis).unwrap()].signum();
                }
                Ok(())
            } else {
                trace(self.b, &c, &line, self.w, &mut path)
            }
        });
        let duplicate_of = self.out.branches.iter().position(|other| {
            path.path.states.len() > 1
                && other.trace.path.states.len() > 1
                && same_section(&path, 0, &other.trace, 0)
                && same_section(&path, 1, &other.trace, 1)
        });
        self.out.exhausted = path
            .path
            .arc
            .exhausted
            .clone()
            .filter(|v| *v != ArcLimit::Retries);
        let mut points = vec![];
        let mut closure = Ok(());
        if result.is_ok() && duplicate_of.is_none() && !self.stopped() {
            if self.m.parameters().component_count() == 2
                && s.phases.len() == 2
                && s.phases[0].kind != s.phases[1].kind
            {
                let mut last = None;
                for r in &path.path.states {
                    let a = DiagramSeed::from_result(r)?;
                    let k = (a.phases[1].composition[0] / a.phases[0].composition[0]).ln();
                    if last.is_some_and(|v: f64| v * k <= 0.)
                        && !close(a.phases[0].density, a.phases[1].density)
                    {
                        points.push((a, SpecialPoint::Azeotrope));
                    }
                    last = Some(k);
                }
            }
            if let Some(witness) = &path.monitor.appearance {
                let mut a = DiagramSeed::from_result(path.path.result(witness.bracket[0]))?;
                let trial = &witness.negative.trial;
                a.phases.push(PhaseSeed {
                    kind: trial.phase.kind,
                    composition: trial.composition.clone(),
                    density: trial.quantities["molar_density_mol_m3"],
                });
                points.push((a, SpecialPoint::ThreePhase));
            } else if near_termination(&path)
                && let Some(r) = path.path.states.last()
                && let a = DiagramSeed::from_result(r)?
                && let [u, v] = a.phases.as_slice()
                && u.separation(v) <= line.arc.options.envelope_straddle
            {
                if self.m.parameters().component_count() == 3 {
                    points.push((a, SpecialPoint::Plait));
                } else if s.phases.len() == 2 {
                    closure = self.close_binary(&a, &line, &mut path);
                }
            }
        }
        self.out.branches.push(Branch {
            seed: s.clone(),
            sign,
            trace: path,
            duplicate_of,
            incident,
            work: self.w.budget_spent().since(before),
        });
        let result = result.and(closure);
        hard_failure(&result)?;
        if let Err(e) = result {
            self.out.failures.push(e);
        }
        for (s, kind) in points {
            if !self.stopped() {
                self.point(s, kind)?;
            }
        }
        Ok(())
    }
    /// A fixed-section solve can establish the limiting state, but does
    /// not establish a reflected passage. Keep the original stop and retries.
    fn close_binary(
        &mut self,
        a: &DiagramSeed,
        line: &LineOptions,
        path: &mut SegmentResult,
    ) -> Result<()> {
        use crate::continuation::{
            Operation, Record,
            arclength::{Run, admitted},
        };
        let before = self.w.budget_spent();
        let result = crate::CriticalSeed::from_pair(a, [0, 1]).and_then(|seed| {
            crate::critical_section(self.b, self.m, &seed, self.fixed, line.floor, self.w)
        });
        let mut run = Run {
            b: self.b,
            w: self.w,
            o: &line.arc,
            out: std::mem::take(&mut path.path),
        };
        if run.w.exhausted() {
            run.out.arc.exhausted = Some(ArcLimit::Driver(run.w.work_limit()));
        }
        let seed = [
            a.temperature,
            a.pressure,
            (a.phases[0].density + a.phases[1].density) / 2.,
        ];
        run.out.critical_seeds.push(seed);
        run.out.attempts += 1;
        run.log(
            Operation::Critical,
            a.phases[0].composition[0],
            seed.to_vec(),
            before,
        );
        path.path = run.out;
        let log = path.path.arc.log.last_mut().unwrap();
        let crit = match result {
            Err(e) => {
                log.failure = Some(e.clone());
                return Err(e);
            }
            Ok(r) => r,
        };
        log.status = crit.optimizer_outcome.as_ref().map(|s| s.status);
        log.scaled_residual = crit.state.as_ref().map(|_| crit.residual_norm);
        log.failure = crit.failure.clone().or_else(|| crit.first_failure.clone());
        let gap = line.arc.options.envelope_straddle;
        let [t0, t1] = line.arc.temperature;
        let [p0, p1] = line.arc.pressure;
        if admitted(&crit)
            && matches!(&crit.null_mode, Some(crate::driver::NullMode::Critical(c)) if c.accepted())
            && let q = DiagramSeed::from_result(&crit)?
            && (t0..=t1).contains(&q.temperature)
            && (p0..=p1).contains(&q.pressure)
            && (q.temperature / a.temperature).ln().abs() <= gap
            && (q.pressure / a.pressure).ln().abs() <= gap
            && a.phases.iter().all(|f| f.separation(&q.phases[0]) <= gap)
        {
            log.result = Some(Record::Critical(path.path.critical_points.len()));
            path.path.critical_points.push(crit);
        } else {
            log.failure.get_or_insert_with(|| {
                refused("critical section outside approaching pair or domain")
            });
            log.result = Some(Record::Rejected(path.path.rejected.len()));
            path.path.rejected.push(crit);
        }
        Ok(())
    }
    fn point(&mut self, s: DiagramSeed, kind: SpecialPoint) -> Result<()> {
        let before = self.w.budget_spent();
        let floor = self.o.line.floor;
        let result = match kind {
            SpecialPoint::ThreePhase => {
                three_phase_point(self.b, self.m, &s, self.fixed, floor, self.w)
            }
            SpecialPoint::Plait => crate::CriticalSeed::from_pair(&s, [0, 1]).and_then(|a| {
                crate::critical_section(self.b, self.m, &a, self.fixed, floor, self.w)
            }),
            _ => azeotrope_point(self.b, self.m, &s, self.fixed, self.w),
        };
        let defect = hard_failure(&result);
        let index = self.out.points.len();
        let next = if kind == SpecialPoint::ThreePhase
            && let Ok(r) = &result
            && r.success
        {
            let solved = DiagramSeed::from_result(r)?;
            let duplicate = self.out.points.iter().any(|p| {
                p.kind == kind
                    && p.result.as_ref().is_ok_and(|r| {
                        r.success
                            && DiagramSeed::from_result(r)
                                .is_ok_and(|other| same_point(&solved, &other))
                    })
            });
            (!duplicate).then_some(solved)
        } else {
            None
        };
        self.out.points.push(PointAttempt {
            kind,
            seed: s,
            result,
            work: self.w.budget_spent().since(before),
        });
        defect?;
        if !self.global
            && let Some(next) = next
            && !self.stopped()
        {
            if self.m.parameters().component_count() == 2
                && next.phases.iter().filter(|p| p.kind == Vapor).count() == 1
            {
                let mut hetero = next.clone();
                hetero.phases.sort_by_key(|p| p.kind == Vapor);
                self.point(hetero, SpecialPoint::Heteroazeotrope)?;
            }
            for i in 0..3 {
                if self.stopped() {
                    break;
                }
                let mut pair = next.clone();
                pair.phases.remove(i);
                pair.phases.sort_by_key(|p| p.kind == Vapor);
                self.branch(&pair, 1., Some((index, i)))?;
            }
        }
        Ok(())
    }
}
pub(crate) fn hard_failure<T>(r: &Result<T>) -> Result<()> {
    if let Err(e @ DeclaredError::DriverDefect(_)) = r {
        Err(e.clone())
    } else {
        Ok(())
    }
}

pub(crate) fn debit_monitor(monitor: &mut Option<MonitorOptions>, line: &SegmentResult) {
    if let Some(m) = monitor {
        m.searches = m.searches.saturating_sub(line.monitor.scans.len());
        for scan in &line.monitor.scans {
            m.trials = m.trials.saturating_sub(scan.report.trial_invocations);
        }
    }
}
pub(crate) fn debit_discovery(o: &mut StabilityOptions, d: &DiscoveryResult) {
    if let Some(n) = &mut o.trial_budget {
        *n = n.saturating_sub(d.trial_invocations);
    }
    if let Some(n) = &mut o.declaration_budget {
        *n = n.saturating_sub(d.declaration_invocations);
    }
}
