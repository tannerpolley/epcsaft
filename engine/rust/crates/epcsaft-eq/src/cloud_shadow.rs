//! Discrete mass-fraction cloud and shadow curves. Unmonitored states
//! are coexistence candidates. Stability evidence covers only recorded trials.
use crate::{
    MonitorOptions, SegmentResult,
    boundary::{correct, refused},
    compile::{CompiledModel, CompiledSystem, compile_declared},
    continuation::{ArcLimit, ArclengthRequest, TurningPoint},
    critical_loci::{CriticalSeed, critical_cell},
    declared::{AffineLever, DeclaredProblem, DeclaredTopology, Section},
    driver::{DriverLimits, EquilibriumResult, StartPoint, Work},
    layout::{Coordinate, RowKind},
    nlp::NlpBackend,
    phase_diagram::{self as diagram, DiagramSeed, FixedSection, LineOptions, PhaseSeed},
    problem::*,
};
use Coordinate::{Lever, Pressure, Temperature};
use epcsaft_core::numerical_policy as policy;
use epcsaft_props::HelmholtzModel;

/// Two normalized, disjoint mass distributions in model order.
#[derive(Clone, Debug)]
pub struct MassLever {
    mass: Vec<f64>,
    rate: Vec<f64>,
}
impl MassLever {
    /// Zeros identify species belonging to the other group.
    pub fn new(m: &HelmholtzModel, solvent: &[f64], polymer: &[f64]) -> Result<Self> {
        let f = &m.parameters().fixed;
        let n = m.parameters().component_count();
        let mass = &f.molar_mass_kg_per_mol;
        require(
            n >= 2
                && mass.len() == n
                && mass.iter().copied().all(positive)
                && f.charge_number.iter().all(|&q| q == 0)
                && [solvent, polymer].iter().all(|v| {
                    v.len() == n
                        && v.iter().copied().all(nonnegative)
                        && (v.iter().sum::<f64>() - 1.).abs()
                            <= policy::COMPOSITION_SUM_TOLERANCE.value
                })
                && (0..n).all(|i| (solvent[i] > 0.) != (polymer[i] > 0.)),
            "expected normalized disjoint mass fractions covering a neutral model with molar masses",
        )?;
        let rate = (0..n)
            .map(|i| (polymer[i] - solvent[i]) / mass[i])
            .collect();
        Ok(Self {
            mass: mass.clone(),
            rate,
        })
    }
    /// Amounts (mol) and their derivatives per unit mass fraction,
    /// on the total mass giving one mole at xi.
    pub fn amounts(&self, xi: f64) -> Result<(Vec<f64>, Vec<f64>)> {
        require(xi > 0. && xi < 1., "interior mass fraction required")?;
        let mut n: Vec<_> = self
            .rate
            .iter()
            .map(|&d| d * if d > 0. { xi } else { xi - 1. })
            .collect();
        let total = n.iter().sum::<f64>();
        for x in &mut n {
            *x /= total;
        }
        require(n.iter().copied().all(positive), "unrepresentable feed")?;
        Ok((n, self.rate.iter().map(|d| d / total).collect()))
    }
    fn lift(
        &self,
        c: &CompiledSystem,
        xi: f64,
        bounds: [f64; 2],
        fixed: FixedSection,
    ) -> Result<CompiledSystem> {
        let (z, direction) = self.amounts(xi)?;
        require(
            z.iter()
                .zip(c.n_feed())
                .all(|(&x, &y)| diagram::close(x, y)),
            "off-lever feed",
        )?;
        let lever = AffineLever {
            direction,
            bounds: bounds.map(|x| x - xi),
            composition: false,
        };
        let n = c.layout().unknown_count();
        let (j, x) = match fixed {
            FixedSection::Temperature(t) => (c.layout().column(Temperature).unwrap(), t),
            FixedSection::Pressure(p) => (c.layout().column(Pressure).unwrap(), p),
            _ => (c.layout().primal_size(), 0.),
        };
        let mut section = Section {
            normal: vec![0.; n + 1],
            origin: vec![0.; n + 1],
        };
        section.normal[j] = if x == 0. { 1. } else { 1. / x };
        section.origin[j] = x;
        c.path_cell(vec![lever], &[], vec![], section)
    }
}

#[derive(Clone, Debug)]
pub struct CloudSeed {
    pub xi: f64,
    /// Feed first, incipient phase second, with compositions in mole fractions.
    pub state: DiagramSeed,
}
#[derive(Clone)]
pub struct CloudOptions {
    /// Lever targets are absolute mass fractions. The seed section is always xi.
    pub arc: ArclengthRequest,
    /// Absolute lower and upper solute mass fractions, strictly inside (0,1).
    pub xi: [f64; 2],
    /// None disables stability trials. Supplied trials must include both phase kinds.
    pub monitor: Option<MonitorOptions>,
    pub max_branches: usize,
}
#[derive(Debug, Clone)]
pub struct PolymerPhase {
    pub xi: f64,
    /// Conditional mass fractions in polymer support order.
    pub polymer_mass_fractions: Vec<f64>,
    /// Number and weight averages in kg/mol.
    pub mn: f64,
    pub mw: f64,
    pub dispersity: f64,
}
impl MassLever {
    /// Moments on the full positive support, using solved log mole fractions.
    pub fn moments(&self, ln_x: &[f64]) -> Result<PolymerPhase> {
        require(
            ln_x.len() == self.mass.len() && ln_x.iter().all(|v| v.is_finite()),
            "invalid log fractions",
        )?;
        let polymer = || (0..ln_x.len()).filter(|&i| self.rate[i] > 0.);
        let sum = |q: f64, all: bool| {
            let terms = (0..ln_x.len())
                .filter(|&i| all || self.rate[i] > 0.)
                .map(|i| ln_x[i] + q * self.mass[i].ln());
            let peak = terms.clone().fold(f64::NEG_INFINITY, f64::max);
            peak + terms.map(|v| (v - peak).exp()).sum::<f64>().ln()
        };
        let l = sum(1., false);
        let mn = (l - sum(0., false)).exp();
        let mw = (sum(2., false) - l).exp();
        Ok(PolymerPhase {
            xi: (l - sum(1., true)).exp(),
            polymer_mass_fractions: polymer()
                .map(|i| (ln_x[i] + self.mass[i].ln() - l).exp())
                .collect(),
            mn,
            mw,
            dispersity: mw / mn,
        })
    }
    fn point(&self, r: &EquilibriumResult) -> Result<CloudPoint> {
        let at = crate::continuation::point(r);
        let phase =
            |i: usize| self.moments(&at.point[r.compiled.layout().phases()[i].composition.clone()]);
        Ok(CloudPoint {
            temperature: at.temperature,
            pressure: at.pressure,
            feed: phase(0)?,
            shadow: phase(1)?,
        })
    }
}
#[derive(Clone, Debug)]
pub struct CloudPoint {
    pub temperature: f64,
    pub pressure: f64,
    pub feed: PolymerPhase,
    pub shadow: PolymerPhase,
}
#[derive(Debug)]
pub struct LeanBound {
    pub phase: usize,
    pub species: usize,
    pub ln_x: f64,
    pub bound: f64,
    pub required: f64,
    pub residual: f64,
}
pub struct CloudArm {
    pub seed: CloudSeed,
    pub trace: SegmentResult,
    pub points: Vec<CloudPoint>,
    /// Interior distinct-phase extrema only. Critical extrema belong to the passage.
    pub thresholds: Vec<TurningPoint>,
    /// When a reduced solve is needed it is the final entry in arc.auxiliary.
    /// Otherwise the final rejection carries the two chemical rows.
    pub lean: Option<LeanBound>,
    /// Index of the three-phase junction from which this arm departed.
    pub incident: Option<usize>,
    pub duplicate_of: Option<usize>,
}
pub struct CriticalPassage {
    pub from: usize,
    /// Critical corrector evidence, including unsuccessful attempts.
    pub critical: EquilibriumResult,
    pub xi: f64,
    pub far: Option<EquilibriumResult>,
    /// Outgoing arm index. None leaves the attempted passage unresolved.
    pub to: Option<usize>,
}
#[derive(Default)]
pub struct CloudCurve {
    pub arms: Vec<CloudArm>,
    pub critical: Vec<CriticalPassage>,
    pub junctions: Vec<EquilibriumResult>,
    pub failures: Vec<DeclaredError>,
    pub exhausted: Option<ArcLimit>,
    pub work: Work,
}

fn base(m: &HelmholtzModel, s: &DiagramSeed, fixed: FixedSection) -> Result<CompiledSystem> {
    let (a, t) = diagram::prepare(m, s, fixed, false)?;
    compile_declared(
        &CompiledModel::Helmholtz(m.clone()),
        &DeclaredProblem::new(t, a)?,
    )
}

fn gaps(r: &EquilibriumResult) -> Vec<f64> {
    let blocks = r.compiled.layout().phases();
    let y = r.coordinates();
    let phase = |i: usize| blocks[i].composition.clone().chain(blocks[i].volume);
    phase(0).zip(phase(1)).map(|(j, k)| y[j] - y[k]).collect()
}
fn largest(d: &[f64]) -> f64 {
    d.iter().map(|x| x.abs()).fold(0., f64::max)
}
fn displacement(r: &EquilibriumResult) -> f64 {
    r.coordinates()[r.compiled.layout().column(Lever(0)).unwrap()]
}

struct Builder<'a> {
    b: &'a mut dyn NlpBackend,
    m: &'a HelmholtzModel,
    lever: &'a MassLever,
    fixed: FixedSection,
    o: &'a CloudOptions,
    w: &'a mut DriverLimits,
    out: &'a mut CloudCurve,
}

/// Trace both orientations from each caller seed under one work budget.
#[allow(clippy::too_many_arguments)]
pub fn cloud_shadow_curve(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    lever: &MassLever,
    fixed: FixedSection,
    seeds: &[CloudSeed],
    o: &CloudOptions,
    w: &mut DriverLimits,
    out: &mut CloudCurve,
) -> Result<()> {
    let [lo, hi] = o.xi;
    require(
        matches!(fixed, FixedSection::Temperature(v) | FixedSection::Pressure(v) if positive(v))
            && lo > 0.
            && lo < hi
            && hi < 1.
            && !seeds.is_empty()
            && !o.arc.straddle
            && positive(o.arc.options.envelope_straddle)
            && lever.mass == m.parameters().fixed.molar_mass_kg_per_mol,
        "invalid cloud section, lever or options",
    )?;
    if let Some(trials) = o.monitor.as_ref().and_then(|v| v.phases.as_ref()) {
        require(
            [PhaseKind::Liquid, PhaseKind::Vapor]
                .iter()
                .all(|&kind| trials.iter().any(|t| t.kind == kind)),
            "both liquid and vapor trials required",
        )?;
    }
    for s in seeds {
        require(
            (lo..=hi).contains(&s.xi) && s.state.phases.len() == 2,
            "expected feed and shadow at interior mass fraction",
        )?;
        let (z, _) = lever.amounts(s.xi)?;
        let f = &s.state.phases[0];
        require(
            f.composition.len() == z.len()
                && f.composition
                    .iter()
                    .zip(z)
                    .all(|(&a, b)| diagram::close(a, b)),
            "off-lever cloud seed",
        )?;
        diagram::prepare(m, &s.state, fixed, false)?;
    }
    let before = w.budget_spent();
    let mut run = Builder {
        b,
        m,
        lever,
        fixed,
        o,
        w,
        out,
    };
    let result = run.run(seeds);
    run.out.work = run.w.budget_spent().since(before);
    if run.w.exhausted() {
        run.out.exhausted = Some(ArcLimit::Driver(run.w.work_limit()));
    }
    result
}

fn closed(r: &EquilibriumResult, omit: &[usize]) -> bool {
    let rows = r.compiled.layout().rows();
    let tol = r.compiled.inputs().policy.tolerances.row;
    r.classified_residuals.len() == rows.len()
        && rows.iter().zip(&r.classified_residuals).all(|(row, v)| {
            (row.kind == RowKind::Chemical && omit.contains(&row.index)) || v.abs() <= tol
        })
}

/// Remove just the bound-touching shadow coordinates. A path start transfer
/// requires identical supports, so map the surviving columns by identity.
fn reduced(r: &EquilibriumResult, lean: &[usize]) -> Result<(CompiledSystem, StartPoint)> {
    let c = &r.compiled;
    let path = c.path.as_ref().unwrap();
    let mut shadow = c.phases()[1].clone();
    shadow.support.retain(|j| !lean.contains(j));
    shadow.composition_guess.clear();
    let top = DeclaredTopology::new(c.phases()[0].clone(), vec![shadow])?;
    let mut a = c.inputs().clone();
    a.specification = path.physical.clone();
    let base = compile_declared(c.model(), &DeclaredProblem::new(top, a)?)?;
    let mut columns = base.layout().columns().to_vec();
    columns.insert(base.layout().primal_size(), Lever(0));
    let restrict = |v: &[f64]| {
        columns
            .iter()
            .map(|&col| v[c.layout().column(col).unwrap()])
            .collect::<Vec<_>>()
    };
    let y = restrict(r.coordinates());
    let mut section = Section {
        normal: restrict(&path.section.normal),
        origin: restrict(&path.section.origin),
    };
    if section.normal.iter().all(|&v| v == 0.) {
        let i = base.layout().primal_size();
        section.normal[i] = 1.;
        section.origin[i] = y[i];
    }
    Ok((
        base.path_cell(path.levers.clone(), &[], vec![], section)?,
        StartPoint::coordinates(y),
    ))
}

fn lean_bound(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    line: &mut SegmentResult,
    w: &mut DriverLimits,
) -> Result<Option<LeanBound>> {
    use crate::characteristic::ContinuationStop;
    use crate::continuation::admitted;
    if !matches!(
        line.path.stop,
        ContinuationStop::Infeasible
            | ContinuationStop::Stalled
            | ContinuationStop::SpeciesConstraint
            | ContinuationStop::StepTooSmall
    ) && line.path.arc.exhausted != Some(ArcLimit::Retries)
    {
        return Ok(None);
    }
    let Some(r) = line.path.rejected.last() else {
        return Ok(None);
    };
    if r.success
        || r.converged
        || r.compiled.phases().len() != 2
        || r.coordinates().len() != r.compiled.layout().unknown_count()
    {
        return Ok(None);
    }
    let bound = f64::MIN_POSITIVE.ln();
    let l = r.compiled.layout();
    let logs = &r.coordinates()[l.phases()[1].composition.clone()];
    // Restoration approaches the box from the interior. Compare log coordinates
    // with the same relative tolerance as other diagram states.
    let lean: Vec<_> = (0..logs.len())
        .filter(|&j| diagram::close(logs[j], bound))
        .collect();
    if lean.is_empty() || lean.len() == logs.len() {
        return Ok(None);
    }
    let mut best = None::<LeanBound>;
    let mut record = |j, required: f64, residual| {
        if required.is_finite()
            && required < bound
            && best.as_ref().is_none_or(|v| required < v.required)
        {
            best = Some(LeanBound {
                phase: 1,
                species: j,
                ln_x: bound,
                bound,
                required,
                residual,
            });
        }
    };
    if closed(r, &lean) {
        for j in lean {
            let chemical = |p| {
                r.classified_residuals[l
                    .rows()
                    .iter()
                    .position(|row| {
                        row.kind == RowKind::Chemical && row.phase == p && row.index == j
                    })
                    .unwrap()]
            };
            let residual = chemical(1) - chemical(0);
            record(j, logs[j] - residual, residual);
        }
    } else {
        let (c, start) = reduced(r, &lean)?;
        let rr = correct(b, &c, &start, w)?;
        line.path.arc.auxiliary.push(rr);
        let rr = line.path.arc.auxiliary.last().unwrap();
        if !admitted(rr) || !closed(rr, &[]) {
            return Ok(None);
        }
        let seed = DiagramSeed::from_result(rr)?;
        let mut phi = Vec::new();
        for f in &seed.phases {
            w.evaluate()?;
            let state = m
                .state(
                    seed.temperature,
                    f.density,
                    &f.composition,
                    false,
                    Default::default(),
                )
                .map_err(refused)?;
            let Some(log) = state.log_fugacity_coefficient else {
                return Ok(None);
            };
            phi.push(log);
        }
        for j in lean {
            let (Some(a), Some(b)) = (phi[0][j], phi[1][j]) else {
                return Ok(None);
            };
            let required = seed.phases[0].composition[j].ln() + a - b;
            record(j, required, bound - required);
        }
    }
    Ok(best)
}

impl Builder<'_> {
    fn run(&mut self, seeds: &[CloudSeed]) -> Result<()> {
        for seed in seeds {
            for sign in [1., -1.] {
                let mut next = Some((seed.clone(), sign, None, None::<usize>));
                while let Some((seed, sign, incident, passage)) = next.take() {
                    if self.w.exhausted() || self.out.exhausted.is_some() {
                        return Ok(());
                    }
                    if self.out.arms.len() >= self.o.max_branches {
                        self.out.exhausted = Some(ArcLimit::Branches);
                        return Ok(());
                    }
                    let i = self.out.arms.len();
                    let result = self.arm(seed, sign, incident, passage);
                    diagram::hard_failure(&result)?;
                    if let Err(e) = result {
                        self.out.failures.push(e);
                        continue;
                    }
                    let arm = &self.out.arms[i];
                    if let Some(k) = passage
                        && !arm.points.is_empty()
                    {
                        self.out.critical[k].to = Some(i);
                    }
                    if arm.duplicate_of.is_some()
                        || self.w.exhausted()
                        || self.out.exhausted.is_some()
                        || arm.lean.is_some()
                    {
                        continue;
                    }
                    let result = if let Some(s) = junction_seed(arm)? {
                        self.junction(s)
                            .map(|s| s.map(|(seed, j)| (seed, 1., Some(j), None)))
                    } else if diagram::near_termination(&arm.trace)
                        || matches!(
                            arm.trace.path.stop,
                            crate::characteristic::ContinuationStop::SingularJacobian
                        )
                    {
                        self.passage(i)
                            .map(|s| s.map(|(seed, sign, k)| (seed, sign, None, Some(k))))
                    } else {
                        Ok(None)
                    };
                    diagram::hard_failure(&result)?;
                    match result {
                        Ok(s) => next = s,
                        Err(e) => self.out.failures.push(e),
                    }
                }
            }
        }
        Ok(())
    }
    fn arm(
        &mut self,
        mut seed: CloudSeed,
        sign: f64,
        incident: Option<usize>,
        passage: Option<usize>,
    ) -> Result<()> {
        seed.state.phases[0].composition = self.lever.amounts(seed.xi)?.0;
        let c = self.lever.lift(
            &base(self.m, &seed.state, self.fixed)?,
            seed.xi,
            self.o.xi,
            FixedSection::Neither,
        )?;
        let mut line = LineOptions {
            arc: self.o.arc.clone(),
            floor: 0.,
            monitor: self.o.monitor.clone(),
        };
        line.arc.sign = sign;
        line.arc.initial_axis = Lever(0);
        if let Some((Lever(0), x)) = &mut line.arc.target {
            *x -= seed.xi;
        }
        for prior in &self.out.arms {
            diagram::debit_monitor(&mut line.monitor, &prior.trace);
        }
        let mut trace = SegmentResult::default();
        let result = if let Some(j) = incident {
            diagram::trace_junction(
                self.b,
                &c,
                &line,
                self.w,
                &mut trace,
                (&self.out.junctions[j], 1),
            )
        } else if let Some(k) = passage {
            // Keep the admitted gap section through the restart. A cold
            // fixed-xi correction near coalescence also has a trivial root.
            let far = self.out.critical[k].far.as_ref().unwrap();
            let c = c.with_section(far.compiled.path.as_ref().unwrap().section.clone())?;
            let mut start = far.warm_start();
            start.coordinates[c.layout().column(Lever(0)).unwrap()] = 0.;
            start.coordinates[c.layout().column(Coordinate::Amount(0)).unwrap()] = c.feed_total();
            if line.monitor.is_some() {
                let request = crate::SegmentRequest {
                    arc: line.arc,
                    monitor: line.monitor,
                    policy: crate::EventPolicy::Stop,
                    max_branches: 1,
                    max_subsets: 0,
                };
                crate::trace_segments_into(self.b, &c, &start, &request, self.w, &mut trace)
            } else {
                crate::continuation::trace_arclength_into(
                    self.b,
                    &c,
                    &start,
                    &line.arc,
                    self.w,
                    &mut trace.path,
                )
            }
        } else {
            diagram::trace(self.b, &c, &line, self.w, &mut trace)
        };
        let duplicate_of = self.out.arms.iter().position(|a| {
            diagram::close(seed.xi, a.seed.xi)
                && diagram::same_section(&trace, 0, &a.trace, 0)
                && diagram::same_section(&trace, 1, &a.trace, 1)
        });
        let path = &trace.path;
        let points = path
            .states
            .iter()
            .map(|r| self.lever.point(r))
            .collect::<Result<_>>()?;
        let thresholds = path
            .arc
            .turns
            .iter()
            .filter(|turn| {
                let r = path.result(turn.best);
                let xi = seed.xi + displacement(r);
                matches!(turn.coordinate, Temperature | Pressure)
                    && xi > self.o.xi[0]
                    && xi < self.o.xi[1]
                    && crate::continuation::admitted(r)
                    && largest(&gaps(r)) > policy::PHASE_COINCIDENCE_DISTANCE.value
            })
            .cloned()
            .collect();
        self.out.exhausted = path
            .arc
            .exhausted
            .clone()
            .filter(|v| *v != ArcLimit::Retries);
        let lean = if self.w.exhausted() || self.out.exhausted.is_some() || result.is_err() {
            Ok(None)
        } else {
            lean_bound(self.b, self.m, &mut trace, self.w)
        };
        self.out.arms.push(CloudArm {
            seed,
            trace,
            points,
            thresholds,
            lean: None,
            incident,
            duplicate_of,
        });
        self.out.arms.last_mut().unwrap().lean = lean?;
        result
    }
    fn junction(&mut self, mut s: CloudSeed) -> Result<Option<(CloudSeed, usize)>> {
        s.state.phases[0].composition = self.lever.amounts(s.xi)?.0;
        let base = base(self.m, &s.state, FixedSection::Neither)?;
        let c = self.lever.lift(&base, s.xi, self.o.xi, self.fixed)?;
        let r = correct(self.b, &c, &diagram::start(&c, self.w)?, self.w)?;
        let j = self.out.junctions.len();
        self.out.junctions.push(r);
        let r = &self.out.junctions[j];
        if !crate::continuation::admitted(r) {
            return Ok(None);
        }
        let mut state = DiagramSeed::from_result(r)?;
        state.phases.remove(1);
        Ok(Some((
            CloudSeed {
                xi: s.xi + displacement(r),
                state,
            },
            j,
        )))
    }
    fn passage(&mut self, i: usize) -> Result<Option<(CloudSeed, f64, usize)>> {
        let arm = &self.out.arms[i];
        let [.., prev, last] = arm.trace.path.states.as_slice() else {
            return Ok(None);
        };
        let d = gaps(last);
        let gap = largest(&d);
        let old = largest(&gaps(prev));
        if gap >= old || !gap.is_finite() || gap <= 0. {
            return Ok(None);
        }
        let q = displacement(last);
        let xi = arm.seed.xi + q + (q - displacement(prev)) * gap / (old - gap);
        let mut s = CriticalSeed::from_pair(&DiagramSeed::from_result(last)?, [0, 1])?;
        s.state.phases[0].composition = self.lever.amounts(xi)?.0;
        let base = critical_cell(self.m, &s, FixedSection::Neither, 0., None)?;
        let cell = self.lever.lift(&base, xi, self.o.xi, self.fixed)?;
        let critical = correct(self.b, &cell, &diagram::start(&cell, self.w)?, self.w)?;
        let k = self.out.critical.len();
        let center = if critical.state.is_some() {
            xi + displacement(&critical)
        } else {
            xi
        };
        self.out.critical.push(CriticalPassage {
            from: i,
            critical,
            xi: center,
            far: None,
            to: None,
        });
        let pass = &mut self.out.critical[k];
        if !crate::continuation::admitted(&pass.critical) || self.w.exhausted() {
            return Ok(None);
        }
        let offset = center - arm.seed.xi;
        let yc = critical_coordinates(last, &pass.critical, offset);
        let scale = self.o.arc.options.envelope_straddle / gap;
        let y: Vec<_> = yc
            .iter()
            .zip(last.coordinates())
            .map(|(&c, x)| c - scale * (x - c))
            .collect();
        let j = (0..d.len() - 1)
            .max_by(|&a, &b| d[a].abs().total_cmp(&d[b].abs()))
            .unwrap();
        if d[j] == 0. {
            return Ok(None);
        }
        let mut normal = vec![0.; y.len()];
        for (p, block) in last.compiled.layout().phases().iter().enumerate() {
            normal[block.composition.start + j] = if p == 0 { 1. } else { -1. };
        }
        let mut c = last.compiled.with_section(Section {
            normal,
            origin: y.clone(),
        })?;
        if c.phases()[0].kind != c.phases()[1].kind {
            c.switch_vle()?;
        }
        let mut start = last.warm_start();
        start.coordinates = y;
        let far = correct(self.b, &c, &start, self.w)?;
        pass.far = Some(far);
        let far = pass.far.as_ref().unwrap();
        if !pass.bracketed(arm) {
            return Ok(None);
        }
        let xi = arm.seed.xi + displacement(far);
        Ok(Some((
            CloudSeed {
                xi,
                state: DiagramSeed::from_result(far)?,
            },
            (xi - center).signum(),
            k,
        )))
    }
}

fn junction_seed(arm: &CloudArm) -> Result<Option<CloudSeed>> {
    let line = &arm.trace;
    let (r, state) = if let Some(event) = line.events.last().filter(|e| {
        e.status == crate::EventStatus::Located && e.transition == crate::Transition::FluidAppears
    }) {
        let r = line.path.result(event.located);
        (r, DiagramSeed::from_result(r)?)
    } else if let Some((id, m)) = line
        .monitor
        .minima
        .iter()
        .rev()
        .find(|(_, m)| m.distance < -m.error)
    {
        let r = line.path.result(*id);
        let mut s = DiagramSeed::from_result(r)?;
        s.phases.push(PhaseSeed {
            kind: m.trial.phase.kind,
            composition: m.trial.composition.clone(),
            density: m.trial.quantities["molar_density_mol_m3"],
        });
        (r, s)
    } else {
        return Ok(None);
    };
    Ok(Some(CloudSeed {
        xi: arm.seed.xi + displacement(r),
        state,
    }))
}

impl CriticalPassage {
    /// Check a proposed connection against the incoming arm. An admitted
    /// critical state alone cannot certify which outgoing pair was found.
    pub fn bracketed(&self, arm: &CloudArm) -> bool {
        use crate::continuation::admitted;
        let path = &arm.trace.path;
        let (Some(a), Some(t), Some(b), Some(at)) = (
            path.states.last(),
            path.arc.tangents.last(),
            &self.far,
            &self.critical.state,
        ) else {
            return false;
        };
        let Some(chart) = &a.compiled.path else {
            return false;
        };
        if !admitted(&self.critical)
            || !admitted(a)
            || !admitted(b)
            || !matches!(
                self.critical.null_mode,
                Some(crate::driver::NullMode::Critical(_))
            )
            || at.phases.len() != 1
            || a.compiled.phases().len() != 2
            || b.compiled.phases().len() != 2
            || a.compiled.layout().columns() != b.compiled.layout().columns()
            || chart.levers.len() != 1
            || a.compiled.layout().column(Lever(0)).is_none()
            || a.compiled.n_feed().len() != at.phases[0].composition.len()
        {
            return false;
        }
        let q = self.xi - arm.seed.xi;
        let d = &chart.levers[0].direction;
        let n = a.compiled.feed_total() + q * d.iter().sum::<f64>();
        let on_lever = a
            .compiled
            .n_feed()
            .iter()
            .zip(d)
            .zip(&at.phases[0].composition)
            .all(|((&x, &v), &z)| diagram::close((x + q * v) / n, z));
        let gap = gaps(a);
        on_lever
            && largest(&gap) > 0.
            && gap
                .into_iter()
                .zip(gaps(b))
                .all(|(x, y)| (x == 0. && y == 0.) || x * y < 0.)
            && between(a, &critical_coordinates(a, &self.critical, q), b, &t.metric)
    }
}

/// Express the coalesced state on the original arm's mass basis. The
/// critical corrector itself used one mole at the extrapolated section.
fn critical_coordinates(
    last: &EquilibriumResult,
    critical: &EquilibriumResult,
    offset: f64,
) -> Vec<f64> {
    use Coordinate::*;
    let c = &last.compiled;
    let rate = c.path.as_ref().unwrap().levers[0]
        .direction
        .iter()
        .sum::<f64>();
    c.layout()
        .columns()
        .iter()
        .map(|&col| {
            let col = match col {
                Lever(_) => return offset,
                Amount(_) => return c.feed_total() + offset * rate,
                LogMoleFraction { species, .. } => LogMoleFraction { phase: 0, species },
                LogPacking(_) => LogPacking(0),
                v => v,
            };
            critical.coordinates()[critical.compiled.layout().column(col).unwrap()]
        })
        .collect()
}

fn between(a: &EquilibriumResult, center: &[f64], b: &EquilibriumResult, metric: &[f64]) -> bool {
    let mut dot = 0.;
    let mut norm = 0.;
    for (((&x, &y), &z), &w) in a
        .coordinates()
        .iter()
        .zip(b.coordinates())
        .zip(center)
        .zip(metric)
    {
        dot += w * (z - x) * (y - x);
        norm += w * (y - x).powi(2);
    }
    dot > 0. && dot < norm
}
