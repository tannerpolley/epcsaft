//! Fixed-feed neutral liquid–vapor diagrams. Pressures in Pa, temperatures
//! in K and molar properties in SI. The critical state is never a lever node.
use crate::{
    boundary::refused,
    characteristic::ContinuationStop as Stop,
    compile::compile_special,
    continuation::{
        ArclengthRequest, ContinuationResult, path_start, release_intensive, trace_arclength_into,
    },
    declared::DeclaredInputs,
    driver::{DriverLimits, EquilibriumResult, Work, WorkLimit},
    envelope::trace_envelope_into,
    layout::{Condition, Coordinate, EnvelopeCoordinate},
    nlp::NlpBackend,
    phase_diagram::{FixedSection, inputs},
    problem::*,
    pure_saturation::{pure_saturation_pressure, pure_saturation_temperature},
    stability::{StabilityOptions, StabilitySearchMode, discover_quality},
};
use PhaseKind::{Liquid, Vapor};
use epcsaft_props::{
    CaloricBasis, CaloricQuantity, HelmholtzModel, PartialHeatCapacities::Omit, State,
    density::DensityBranch,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PropertyQuantity {
    MolarVolume,
    Enthalpy,
    Entropy,
}

#[derive(Clone, Debug)]
pub enum PropertyLine {
    /// Input is pressure or molar density, broadcast if it has one entry.
    Homogeneous {
        temperature: Vec<f64>,
        input: Vec<f64>,
        at_pressure: bool,
        branch: DensityBranch,
    },
    Saturation(FixedSection),
    Lever {
        quantity: PropertyQuantity,
        value: f64,
    },
    Quality(f64),
}

#[derive(Clone, Debug)]
pub struct PropertyRequest {
    pub feed: Vec<f64>,
    pub start: FixedSection,
    pub guess: Option<f64>,
    pub arc: ArclengthRequest,
    pub discovery: StabilityOptions,
    pub lines: Vec<PropertyLine>,
}

#[derive(Clone, Debug)]
pub struct PropertyPhase {
    /// A homogeneous state without branch evidence has no phase label.
    pub kind: Option<PhaseKind>,
    pub fraction: f64,
    pub state: State,
}

impl PropertyPhase {
    fn molar(&self, q: PropertyQuantity, basis: CaloricBasis) -> Result<f64> {
        let term = match q {
            PropertyQuantity::MolarVolume => return Ok(self.state.molar_volume()),
            PropertyQuantity::Enthalpy => CaloricQuantity::Enthalpy,
            PropertyQuantity::Entropy => CaloricQuantity::Entropy,
        };
        self.state
            .caloric_on_basis(term, basis, false)
            .map_err(refused)
    }
    fn mass(&self) -> Result<f64> {
        self.state
            .molar_mass
            .ok_or_else(|| refused("missing molar mass"))
    }
}

#[derive(Clone, Debug)]
pub struct PropertyPoint {
    pub temperature: f64,
    pub pressure: f64,
    pub phases: Vec<PropertyPhase>,
    pub feed_phase: Option<usize>,
}

impl PropertyPoint {
    pub fn from_result(r: &EquilibriumResult) -> Result<Self> {
        let a = r
            .state
            .as_ref()
            .ok_or_else(|| refused("missing phase state"))?;
        let m = r
            .compiled
            .model()
            .helmholtz()
            .ok_or_else(|| refused("expected Helmholtz model"))?;
        let specs = r.compiled.phases();
        let free = specs
            .iter()
            .position(|p| matches!(p.amount, AmountKind::Free));
        let feed_phase = free.filter(|&i| {
            specs
                .iter()
                .enumerate()
                .all(|(j, p)| i == j || matches!(p.amount,AmountKind::Pinned(x) if x==0.))
        });
        let phases = specs
            .iter()
            .zip(&a.phases)
            .map(|(p, f)| {
                let sum = f.composition.iter().sum::<f64>();
                let x: Vec<_> = f.composition.iter().map(|x| x / sum).collect();
                let state = m
                    .state(a.temperature, sum / f.volume, &x, false, Omit)
                    .map_err(refused)?;
                Ok(PropertyPhase {
                    kind: Some(p.kind),
                    fraction: f.amount / a.feed_total,
                    state,
                })
            })
            .collect::<Result<_>>()?;
        Ok(Self {
            temperature: a.temperature,
            pressure: a.pressure,
            phases,
            feed_phase,
        })
    }
    pub fn phase(&self, kind: PhaseKind) -> Result<&PropertyPhase> {
        self.phases
            .iter()
            .find(|p| p.kind == Some(kind))
            .ok_or_else(|| refused("phase unavailable"))
    }
    pub fn molar_mass(&self) -> Result<f64> {
        self.phases
            .iter()
            .try_fold(0., |s, p| Ok(s + p.fraction * p.mass()?))
    }
    pub fn bulk(&self, q: PropertyQuantity, basis: CaloricBasis, mass: bool) -> Result<f64> {
        let mut value = 0.;
        for p in &self.phases {
            if p.fraction != 0. {
                value += p.fraction * p.molar(q, basis)?;
            }
        }
        if mass {
            value /= self.molar_mass()?;
        }
        Ok(value)
    }
    pub fn vapor_mole_fraction(&self) -> f64 {
        self.phases
            .iter()
            .filter(|p| p.kind == Some(Vapor))
            .map(|p| p.fraction)
            .sum()
    }
    pub fn vapor_mass_fraction(&self) -> Result<f64> {
        let mut vapor = 0.;
        for p in &self.phases {
            if p.kind == Some(Vapor) {
                vapor += p.fraction * p.mass()?;
            }
        }
        Ok(vapor / self.molar_mass()?)
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum LineStatus {
    #[default]
    NotStarted,
    Complete,
    Partial,
    Refused,
}

#[derive(Default)]
pub struct PropertyCurve {
    pub points: Vec<Result<PropertyPoint>>,
    pub path: ContinuationResult,
    pub critical: Option<Result<PropertyPoint>>,
    pub status: LineStatus,
    pub failure: Option<DeclaredError>,
    pub exhausted: Option<WorkLimit>,
    pub work: Work,
}

#[derive(Default)]
pub struct PropertyDiagram {
    pub dome: PropertyCurve,
    pub lines: Vec<PropertyCurve>,
    pub work: Work,
}

fn axis(s: FixedSection) -> Result<(Coordinate, f64)> {
    let pair = match s {
        FixedSection::Temperature(t) => (Coordinate::Temperature, t),
        FixedSection::Pressure(p) => (Coordinate::Pressure, p),
        _ => return Err(refused("fix exactly one of temperature and pressure")),
    };
    require(positive(pair.1), "positive section value required")?;
    Ok(pair)
}

fn preflight(m: &HelmholtzModel, r: &PropertyRequest) -> Result<DeclaredInputs> {
    let (_, value) = axis(r.start)?;
    require(r.guess.is_none_or(positive), "invalid intensive guess")?;
    require(
        r.discovery.mode == StabilitySearchMode::Full && r.discovery.grid.is_none(),
        "Full stability search required",
    )?;
    m.validate_composition(&r.feed).map_err(refused)?;
    require(
        r.feed.iter().copied().all(positive),
        "positive feed required",
    )?;
    let fixed = Intensive::Fixed(value);
    let free = Intensive::Free(r.guess);
    let (temperature, pressure) = if matches!(r.start, FixedSection::Temperature(_)) {
        (fixed, free)
    } else {
        (free, fixed)
    };
    let a = inputs(
        m,
        r.feed.clone(),
        Specification {
            temperature,
            pressure,
            targets: vec![],
        },
    )?;
    for (i, s) in a.species.iter().enumerate() {
        if m.thermochemistry()
            .is_none_or(|rec| rec.component_intervals[i].is_empty())
        {
            return Err(refused(format!(
                "species {i} ({}) missing ideal-gas thermal record",
                m.parameters()
                    .fixed
                    .properties
                    .component_ids
                    .get(i)
                    .unwrap_or(&s.id)
            )));
        }
    }
    for line in &r.lines {
        match line {
            PropertyLine::Homogeneous {
                temperature, input, ..
            } => require(
                !temperature.is_empty() && (input.len() == 1 || input.len() == temperature.len()),
                "state array widths",
            )?,
            PropertyLine::Quality(beta) => {
                require(*beta > 0. && *beta < 1., "quality must be in (0,1)")?
            }
            _ if r.feed.len() != 1 => {
                return Err(refused(
                    "mixture saturation and lever lines require continue_equilibrium or trace_segments",
                ));
            }
            PropertyLine::Saturation(s) => {
                axis(*s)?;
            }
            PropertyLine::Lever { value, .. } => {
                require(value.is_finite(), "finite lever target required")?
            }
        }
    }
    Ok(a)
}

fn read(r: &EquilibriumResult, w: &mut DriverLimits) -> Result<PropertyPoint> {
    w.charge(Work {
        evaluations: r.compiled.phases().len(),
        ..Default::default()
    });
    PropertyPoint::from_result(r)
}

impl PropertyCurve {
    fn finish(&mut self, w: &DriverLimits, before: Work, result: Result<()>) -> Result<()> {
        self.work = w.budget_spent().since(before);
        self.exhausted = w.exhausted().then(|| w.work_limit());
        if let Err(e) = result {
            self.failure = Some(e);
        }
        let defect = w.first_defect.clone().map(DeclaredError::DriverDefect);
        if let Some(e) = defect {
            self.failure = Some(e);
        }
        self.status = if self.points.is_empty() {
            LineStatus::Refused
        } else if self.failure.is_some()
            || self.points.iter().any(Result::is_err)
            || self.critical.as_ref().is_some_and(Result::is_err)
        {
            LineStatus::Partial
        } else {
            LineStatus::Complete
        };
        if let Some(e @ DeclaredError::DriverDefect(_)) = &self.failure {
            return Err(e.clone());
        }
        Ok(())
    }
    fn trace(
        &mut self,
        b: &mut dyn NlpBackend,
        m: &HelmholtzModel,
        r: &PropertyRequest,
        mut a: DeclaredInputs,
        beta: f64,
        w: &mut DriverLimits,
    ) -> Result<()> {
        let pure = r.feed.len() == 1;
        let (col, value) = axis(r.start)?;
        if w.exhausted() {
            return Err(DeclaredError::Budget(None));
        }
        if pure && col == Coordinate::Pressure && r.guess.is_none() {
            a.specification.temperature = Intensive::Free(Some(
                pure_saturation_temperature(b, m, value, w)?.temperature,
            ));
        }
        if w.exhausted() {
            return Err(DeclaredError::Budget(None));
        }
        let discovery = discover_quality(b, m, &a, beta, &r.discovery, w)?;
        let Some(seed) = discovery.candidate.as_ref().filter(|s| {
            let p = s.compiled.phases();
            discovery.completed() && s.success && p.len() == 2 && p[0].kind != p[1].kind
        }) else {
            return Err(refused(discovery.message));
        };
        let at = seed
            .state
            .as_ref()
            .ok_or_else(|| refused("missing discovery state"))?;
        if w.exhausted() {
            return Err(DeclaredError::Budget(None));
        }
        let path = &mut self.path;
        let result = if pure {
            let d = discovery.declaration()?;
            a.specification.temperature = Intensive::Free(Some(at.temperature));
            a.specification.pressure = Intensive::Free(Some(at.pressure));
            let coordinate = if col == Coordinate::Temperature {
                EnvelopeCoordinate::LogTemperature
            } else {
                EnvelopeCoordinate::LogPressure
            };
            let c = compile_special(
                seed.compiled.model(),
                d.topology(),
                &a,
                &Condition::Envelope {
                    coordinate,
                    target: value.ln(),
                },
            )?;
            trace_envelope_into(b, &c, r.arc.options, w, path)
        } else {
            let c = release_intensive(&seed.compiled, col)?;
            let y = path_start(&c, &seed.compiled, &at.point)?;
            let arc = ArclengthRequest {
                initial_axis: col,
                sign: 1.,
                straddle: beta == 0.,
                target: (beta == 0.).then_some((col, value)),
                ..r.arc.clone()
            };
            trace_arclength_into(b, &c, &y, &arc, w, path)
        };
        // Publication must survive a stop, including a driver defect.
        self.points = path.states.iter().map(|s| read(s, w)).collect();
        self.critical = path
            .critical_points
            .iter()
            .find(|s| s.success)
            .map(|s| read(s, w));
        result?;
        let complete = if beta != 0. {
            path.stop == Stop::ReachedTarget
        } else {
            path.critical_points.len() == 1
                && self.critical.is_some()
                && if pure {
                    path.stop == Stop::CriticalEndpoint
                } else {
                    path.stop == Stop::ReachedTarget
                        && self.points.last().is_some_and(|p| {
                            p.as_ref().is_ok_and(|p| {
                                p.feed_phase
                                    .is_some_and(|i| p.phases[i].kind == Some(Vapor))
                            })
                        })
                }
        };
        if !complete {
            return Err(path
                .failure
                .clone()
                .unwrap_or_else(|| refused((path.stop, path.cause))));
        }
        Ok(())
    }
    fn derive(&mut self, dome: &Self, line: &PropertyLine) -> Result<()> {
        self.failure = dome.failure.clone();
        for node in &dome.points {
            let beta = match node
                .as_ref()
                .map_err(Clone::clone)
                .and_then(|p| match *line {
                    PropertyLine::Quality(beta) => Ok(beta),
                    PropertyLine::Lever { quantity, value } => {
                        let l = p.phase(Liquid)?.molar(quantity, CaloricBasis::Declared)?;
                        let v = p.phase(Vapor)?.molar(quantity, CaloricBasis::Declared)?;
                        Ok((value - l) / (v - l))
                    }
                    _ => unreachable!(),
                }) {
                Ok(beta) if (0. ..=1.).contains(&beta) => beta,
                Ok(_) => continue,
                Err(e) => {
                    self.failure = Some(e);
                    continue;
                }
            };
            let mut p = node.clone()?;
            p.feed_phase = None;
            for f in &mut p.phases {
                f.fraction = if f.kind == Some(Vapor) {
                    beta
                } else {
                    1. - beta
                };
            }
            self.points.push(Ok(p));
        }
        if self.points.is_empty() && self.failure.is_none() {
            return Err(refused("no dome nodes span this target"));
        }
        Ok(())
    }
}

fn homogeneous(
    m: &HelmholtzModel,
    feed: &[f64],
    line: &PropertyLine,
    w: &mut DriverLimits,
    out: &mut PropertyCurve,
) -> Result<()> {
    let PropertyLine::Homogeneous {
        temperature,
        input,
        at_pressure,
        branch,
    } = line
    else {
        unreachable!()
    };
    let n = temperature.len().min(w.remaining.evaluations);
    let batch = m
        .states(
            &temperature[..n],
            &input[..n.min(input.len())],
            &[feed.to_vec()],
            *at_pressure,
            *branch,
            false,
            1,
            Omit,
        )
        .map_err(refused)?;
    w.charge(Work {
        evaluations: n,
        ..Default::default()
    });
    for (row, cause) in batch.rows.into_iter().zip(batch.cause) {
        out.points
            .push(row.ok_or_else(|| refused(cause)).map(|state| {
                let kind = match state.returned_density_branch() {
                    DensityBranch::Liquid => Some(Liquid),
                    DensityBranch::Vapor => Some(Vapor),
                    DensityBranch::Unspecified => None,
                };
                PropertyPoint {
                    temperature: state.temperature,
                    pressure: state.requested_pressure.unwrap_or(state.pressure),
                    phases: vec![PropertyPhase {
                        kind,
                        fraction: 1.,
                        state,
                    }],
                    feed_phase: Some(0),
                }
            }));
    }
    if n < temperature.len() {
        return Err(DeclaredError::Budget(None));
    }
    Ok(())
}

pub fn property_diagram(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    r: &PropertyRequest,
    w: &mut DriverLimits,
    out: &mut PropertyDiagram,
) -> Result<()> {
    *out = PropertyDiagram::default();
    out.lines.resize_with(r.lines.len(), Default::default);
    let a = preflight(m, r)?;
    let before = w.budget_spent();
    let result = out.dome.trace(b, m, r, a.clone(), 0., w);
    out.work = w.budget_spent().since(before);
    out.dome.finish(w, before, result)?;
    for (line, curve) in r.lines.iter().zip(&mut out.lines) {
        if w.exhausted() {
            break;
        }
        let start = w.budget_spent();
        let result = match *line {
            PropertyLine::Homogeneous { .. } => homogeneous(m, &r.feed, line, w, curve),
            PropertyLine::Saturation(section) => {
                let sat = match section {
                    FixedSection::Temperature(t)
                        if out
                            .dome
                            .critical
                            .as_ref()
                            .is_some_and(|p| p.as_ref().is_ok_and(|p| t >= p.temperature)) =>
                    {
                        Err(refused(
                            "temperature at or above the pure critical temperature",
                        ))
                    }
                    FixedSection::Temperature(t) => pure_saturation_pressure(b, m, t, w),
                    FixedSection::Pressure(p) => pure_saturation_temperature(b, m, p, w),
                    _ => unreachable!(),
                };
                sat.map(|s| curve.points.push(read(&s.central, w)))
            }
            PropertyLine::Quality(beta) if r.feed.len() > 1 => {
                curve.trace(b, m, r, a.clone(), beta, w)
            }
            _ => curve.derive(&out.dome, line),
        };
        out.work = w.budget_spent().since(before);
        curve.finish(w, start, result)?;
    }
    Ok(())
}
