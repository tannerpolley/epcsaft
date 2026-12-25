//! Pure-solid coexistence on the declared equilibrium chart. All quantities are molar SI.
pub use crate::solids::{FusionData, fusion_log_k_law};
use crate::{
    activities::property_law,
    boundary::{correct, densities, refused},
    characteristic::ContinuationStop,
    compile::{CompiledModel, CompiledSystem, compile_declared},
    continuation::{
        ArcLimit, ArclengthRequest, ContinuationResult, release_intensive, trace_arclength_into,
    },
    declared::{DeclaredProblem, DeclaredTopology},
    driver::{DriverLimits, EquilibriumResult},
    layout::Coordinate::{Pressure, Temperature},
    nlp::NlpBackend,
    phase_diagram::start,
    problem::*,
    pure_saturation::{neutral_inputs, pure_saturation_pressure},
};
use epcsaft_core::{
    numerical_policy::PHASE_COINCIDENCE_DISTANCE, physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_props::{
    HelmholtzModel,
    PropertyObservable::ResidualEnthalpy,
    State,
    density::{DensityBranch, DensityPressureClosure, DensityRequest, DensityStart},
    evaluate_reaction_properties,
    ideal::Interval,
    reference::MixingStatus,
};

/// Keep explicitly supplied thermal records visible at the locus admission boundary.
#[derive(Clone, Copy)]
pub struct LocusSolid<'a> {
    pub spec: &'a SolidSpec,
    pub calorics: &'a [Interval],
}
impl<'a> From<&'a SolidSpec> for LocusSolid<'a> {
    fn from(spec: &'a SolidSpec) -> Self {
        Self {
            spec,
            calorics: &[],
        }
    }
}
struct Source<'a> {
    m: &'a HelmholtzModel,
    solid: &'a SolidSpec,
    law: &'a ReactionLogPolynomial,
    pm: f64,
    mass: f64,
}
impl<'a> Source<'a> {
    fn new(m: &'a HelmholtzModel, solid: LocusSolid<'a>) -> Result<Self> {
        require(
            solid.calorics.is_empty(),
            "solid loci use the calorics implied by the dissolution law",
        )?;
        let solid = solid.spec;
        let r = &solid.dissolution;
        let ReactionLaw::Correlation(law) = &r.law else {
            return Err(refused("solid loci require a correlation"));
        };
        let f = &m.parameters().fixed;
        require(
            m.parameters().component_count() == 1
                && !f.ideal_gas
                && f.charge_number == [0]
                && r.stoichiometry == [1.],
            "one neutral residual fluid and unit solid required",
        )?;
        let mass = f
            .molar_mass_kg_per_mol
            .first()
            .copied()
            .filter(|&v| positive(v))
            .ok_or_else(|| refused("missing molar mass"))?;
        let pm = r
            .reference
            .and_then(|r| r.reference_pressure_pa)
            .filter(|&p| positive(p))
            .ok_or_else(|| refused("missing source pressure"))?;
        Ok(Self {
            m,
            solid,
            law,
            pm,
            mass,
        })
    }
    fn cell(&self, t: f64, p: f64, kind: PhaseKind, triple: bool) -> Result<CompiledSystem> {
        let mut a = neutral_inputs(
            self.m,
            Intensive::Free(Some(t)),
            if triple {
                Intensive::Free(Some(p))
            } else {
                Intensive::Fixed(p)
            },
        )?;
        a.species[0].molar_mass_kg_per_mol = Some(self.mass);
        a.source_reference = Some(NeutralReference {
            solvent_index: Some(0),
            solute_molality_ratios: vec![0.],
            standard_molality_mol_per_kg: 1.,
            species_reference: vec![SpeciesReference::PureLiquid],
        });
        a.solids.push(SolidSpec {
            amount: AmountKind::Saturated,
            ..self.solid.clone()
        });
        let phase = |kind, amount| PhaseSpec {
            name: format!("{kind:?}"),
            kind,
            amount,
            support: vec![0],
            composition_guess: vec![],
            packing_guess: None,
        };
        let top = DeclaredTopology::new(
            phase(kind, AmountKind::Free),
            if triple {
                vec![phase(PhaseKind::Vapor, AmountKind::Pinned(0.))]
            } else {
                vec![]
            },
        )?;
        compile_declared(
            &CompiledModel::Helmholtz(self.m.clone()),
            &DeclaredProblem::new(top, a)?,
        )
    }

    // Gibbs-Helmholtz at fixed system pressure. The ideal enthalpy cancels at common T.
    fn implied(&self, t: f64, p: f64, w: &mut DriverLimits) -> Result<ImpliedSolid> {
        w.evaluate()?;
        let reference = self
            .m
            .close_reference(t, self.pm, &[1.], DensityBranch::Liquid)
            .map_err(refused)?;
        require(
            reference.status == MixingStatus::Available,
            "liquid reference unavailable",
        )?;
        let liquid = reference
            .state
            .ok_or_else(|| refused("missing liquid reference"))?;
        let l = evaluate_reaction_properties(&property_law(self.law), t).map_err(refused)?;
        let v = self.solid.molar_volume_m3_per_mol;
        let work = v * (p - self.pm);
        Ok(ImpliedSolid {
            t,
            v,
            h: liquid
                .residual_enthalpy
                .ok_or_else(|| refused("reference enthalpy"))?
                - l.enthalpy
                + work,
            log_phi: liquid.log_phi[0].ok_or_else(|| refused("reference fugacity"))?
                + (self.pm / p).ln()
                + l.ln_k
                + work / (R * t),
        })
    }
}

/// Fluid minus solid on the coexistence curve. At equal molar volumes
/// the slope is vertical and the arclength chart remains regular.
#[derive(Clone, Copy, Debug)]
pub struct Transition {
    pub delta_h: f64,
    pub delta_s: f64,
    pub delta_v: f64,
    pub dp_dt: f64,
}

struct ImpliedSolid {
    t: f64,
    v: f64,
    h: f64,
    log_phi: f64,
}
impl ImpliedSolid {
    fn implied_transition(&self, fluid: &State) -> Result<Transition> {
        let delta_h = fluid
            .caloric(ResidualEnthalpy)
            .ok_or_else(|| refused("fluid enthalpy"))?
            - self.h;
        let delta_v = fluid.molar_density.recip() - self.v;
        let delta_s = delta_h / self.t;
        Ok(Transition {
            delta_h,
            delta_s,
            delta_v,
            dp_dt: delta_s / delta_v,
        })
    }
    fn transition(&self, m: &HelmholtzModel, rho: f64, w: &mut DriverLimits) -> Result<Transition> {
        w.evaluate()?;
        self.implied_transition(
            &m.state(self.t, rho, &[1.], true, Default::default())
                .map_err(refused)?,
        )
    }
}

/// Relative to the competing pure fluid branch for this declared solid.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stability {
    Stable,
    Metastable,
    Undecided,
}

fn stability(
    source: &Source<'_>,
    solid: &ImpliedSolid,
    r: &EquilibriumResult,
    rho: f64,
    w: &mut DriverLimits,
) -> Result<Stability> {
    use Stability::*;
    let at = r.state.as_ref().unwrap();
    let branch = if r.compiled.phases()[0].kind == PhaseKind::Liquid {
        DensityBranch::Vapor
    } else {
        DensityBranch::Liquid
    };
    w.evaluate()?;
    let Ok(other) = source.m.state_at_pressure(
        at.temperature,
        at.pressure,
        &[1.],
        branch,
        None,
        true,
        false,
        Default::default(),
    ) else {
        return Ok(Undecided);
    };
    let distance = (other.molar_density / rho).ln().abs();
    if distance <= PHASE_COINCIDENCE_DISTANCE.value {
        return Ok(if other.stable_root_count == Some(1) {
            Stable
        } else {
            Undecided
        });
    }
    let Some(log_phi) = other.log_fugacity_coefficient.as_ref().and_then(|v| v[0]) else {
        return Ok(Undecided);
    };
    let Ok(change) = solid.implied_transition(&other) else {
        return Ok(Undecided);
    };
    let correction = |axis| {
        let j = r.compiled.layout().column(axis).unwrap();
        r.correction.get(j).map_or(0., |x| x.abs())
            + r.correction_floor.get(j).map_or(0., |x| x.abs())
    };
    let propagated = (change.delta_s.abs() * correction(Temperature)
        + change.delta_v.abs() * correction(Pressure))
        / (R * at.temperature);
    let err = r.compiled.inputs().policy.tolerances.row.max(propagated);
    let margin = log_phi - solid.log_phi;
    Ok(if margin > err {
        Stable
    } else if margin < -err {
        Metastable
    } else {
        Undecided
    })
}

#[derive(Debug, PartialEq, Eq)]
pub enum ClosureStatus {
    Met,
    PressurePrecisionLimited,
    Unresolved,
}
#[derive(Debug)]
pub struct PhaseClosure {
    pub density: f64,
    pub closure: DensityPressureClosure,
}
impl PhaseClosure {
    pub fn status(&self) -> ClosureStatus {
        if self.closure.requested_tolerance_met {
            ClosureStatus::Met
        } else if self.closure.witness.is_some() {
            ClosureStatus::PressurePrecisionLimited
        } else {
            ClosureStatus::Unresolved
        }
    }
}

/// Keep achieved pressure and signed residual at the solved density, even on a miss.
pub fn pressure_closures(r: &EquilibriumResult, w: &mut DriverLimits) -> Result<Vec<PhaseClosure>> {
    let m = r
        .compiled
        .model()
        .helmholtz()
        .ok_or_else(|| refused("missing EOS"))?;
    let at = r.state.as_ref().ok_or_else(|| refused("missing state"))?;
    require(m.parameters().component_count() == 1, "pure phase required")?;
    w.evaluate()?;
    let closures = r.phase_pressure_closures().map_err(refused)?;
    closures
        .into_iter()
        .zip(densities(at))
        .enumerate()
        .map(|(i, (mut closure, density))| {
            if !closure.requested_tolerance_met {
                w.evaluate()?;
                let branch = if r.compiled.phases()[i].kind == PhaseKind::Liquid {
                    DensityBranch::Liquid
                } else {
                    DensityBranch::Vapor
                };
                let request = DensityRequest {
                    branch,
                    start: DensityStart::Anchor(density),
                    replay_pressure: true,
                    ..Default::default()
                };
                closure.witness = m
                    .density_root(at.temperature, closure.target_pressure_pa, &[1.], request)
                    .ok()
                    .and_then(|root| root.pressure_closure.witness)
                    .filter(|edge| density == edge.lower_density || density == edge.upper_density);
            }
            Ok(PhaseClosure { density, closure })
        })
        .collect()
}

pub struct TriplePoint {
    pub central: EquilibriumResult,
    pub temperature: f64,
    pub pressure: f64,
    pub melting: Transition,
    pub sublimation: Transition,
    pub closures: Vec<PhaseClosure>,
}
/// Correct liquid, incipient vapor and saturated solid together at free T and P.
pub fn triple_point<'a>(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    solid: impl Into<LocusSolid<'a>>,
    t_guess: Option<f64>,
    w: &mut DriverLimits,
) -> Result<TriplePoint> {
    let source = Source::new(m, solid.into())?;
    let t = t_guess.unwrap_or(source.law.reference_temperature);
    let sat = pure_saturation_pressure(b, m, t, w)?;
    w.evaluate()?;
    let c = source.cell(t, sat.pressure, PhaseKind::Liquid, true)?;
    let mut seed = start(&c, w)?;
    let packing = m.packing_fraction_coefficient(t, &[1.]).map_err(refused)?;
    for (phase, rho) in c
        .layout()
        .phases()
        .iter()
        .zip([sat.liquid_density, sat.vapor_density])
    {
        seed.coordinates[phase.volume.unwrap()] = (packing * rho).ln();
    }
    let central = correct(b, &c, &seed, w)?;
    if !central.success || !central.requested_tolerance_met {
        return Err(central
            .failure
            .unwrap_or_else(|| refused(("unresolved triple point", central.residual_norm))));
    }
    let at = central.state.as_ref().unwrap();
    let rho = densities(at);
    require(
        (rho[0] / rho[1]).ln() > PHASE_COINCIDENCE_DISTANCE.value,
        "coincident triple point fluids",
    )?;
    let solid = source.implied(at.temperature, at.pressure, w)?;
    Ok(TriplePoint {
        temperature: at.temperature,
        pressure: at.pressure,
        melting: solid.transition(m, rho[0], w)?,
        sublimation: solid.transition(m, rho[1], w)?,
        closures: pressure_closures(&central, w)?,
        central,
    })
}

pub enum LocusStart<'a> {
    Triple(&'a TriplePoint),
    Guess { t: f64, p: f64 },
}
#[derive(Debug)]
pub enum LocusEnd {
    Stop(ContinuationStop),
    ReferenceUnavailable {
        bracket: [f64; 2],
        status: MixingStatus,
        cause: ContinuationStop,
    },
}
impl Default for LocusEnd {
    fn default() -> Self {
        Self::Stop(ContinuationStop::InitialFailure)
    }
}
pub struct LocusPoint {
    pub transition: Transition,
    pub stability: Stability,
    pub closure: PhaseClosure,
}
#[derive(Default)]
pub struct PureSolidPath {
    pub path: ContinuationResult,
    /// Diagnostics index the accepted states, up to the shared evaluation limit.
    pub points: Vec<LocusPoint>,
    pub end: LocusEnd,
}

fn end(source: &Source<'_>, path: &ContinuationResult, w: &mut DriverLimits) -> Result<LocusEnd> {
    let cause = path.stop;
    if w.exhausted()
        || cause == ContinuationStop::BudgetExhausted
        || matches!(path.failure, Some(DeclaredError::Budget(_)))
    {
        return Ok(LocusEnd::Stop(ContinuationStop::BudgetExhausted));
    }
    if let Some(last) = path.states.last()
        && let Some(attempt) = path.arc.log.last()
        && attempt.failure.is_some()
        && cause != ContinuationStop::ReachedTarget
        && let Some(&failed) = attempt
            .seed
            .get(last.compiled.layout().column(Temperature).unwrap())
    {
        let bracket = [last.state.as_ref().unwrap().temperature, failed];
        let mut status = |t| -> Result<Option<MixingStatus>> {
            w.evaluate()?;
            Ok(source
                .m
                .close_reference(t, source.pm, &[1.], DensityBranch::Liquid)
                .ok()
                .map(|v| v.status))
        };
        let before = status(bracket[0])?;
        let after = status(bracket[1])?;
        if w.exhausted() {
            return Err(DeclaredError::Budget(None));
        }
        if let (Some(MixingStatus::Available), Some(status)) = (before, after)
            && status != MixingStatus::Available
        {
            return Ok(LocusEnd::ReferenceUnavailable {
                bracket,
                status,
                cause,
            });
        }
    }
    Ok(LocusEnd::Stop(cause))
}

fn line(
    b: &mut dyn NlpBackend,
    source: Source<'_>,
    kind: PhaseKind,
    seed: LocusStart<'_>,
    arc: &ArclengthRequest,
    w: &mut DriverLimits,
    out: &mut PureSolidPath,
) -> Result<()> {
    *out = PureSolidPath::default();
    let (t, p) = match seed {
        LocusStart::Triple(tp) => (tp.temperature, tp.pressure),
        LocusStart::Guess { t, p } => (t, p),
    };
    let mut o = arc.clone();
    (o.initial_axis, o.sign) = if kind == PhaseKind::Liquid {
        (Pressure, 1.)
    } else {
        (Temperature, -1.)
    };
    o.temperature[0] = o.temperature[0].max(source.law.temperature_min);
    o.temperature[1] = o.temperature[1].min(source.law.temperature_max);
    if let Some(lo) = source.solid.pressure_min_pa {
        o.pressure[0] = o.pressure[0].max(lo)
    }
    if let Some(hi) = source.solid.pressure_max_pa {
        o.pressure[1] = o.pressure[1].min(hi)
    }
    w.evaluate()?;
    let c = release_intensive(&source.cell(t, p, kind, false)?, Pressure)?;
    let start = start(&c, w)?;
    trace_arclength_into(b, &c, &start, &o, w, &mut out.path)?;
    let mut report = || -> Result<LocusEnd> {
        for r in &out.path.states {
            let at = r.state.as_ref().unwrap();
            let solid = source.implied(at.temperature, at.pressure, w)?;
            let closure = pressure_closures(r, w)?.remove(0);
            out.points.push(LocusPoint {
                transition: solid.transition(source.m, closure.density, w)?,
                stability: stability(&source, &solid, r, closure.density, w)?,
                closure,
            });
        }
        end(&source, &out.path, w)
    };
    out.end = match report() {
        Err(DeclaredError::Budget(_)) => {
            out.path.arc.exhausted = Some(ArcLimit::Driver(w.work_limit()));
            LocusEnd::Stop(ContinuationStop::BudgetExhausted)
        }
        result => result?,
    };
    Ok(())
}

/// Trace the liquid–solid boundary toward increasing pressure.
pub fn melting_line<'a>(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    solid: impl Into<LocusSolid<'a>>,
    seed: LocusStart<'_>,
    arc: &ArclengthRequest,
    w: &mut DriverLimits,
    out: &mut PureSolidPath,
) -> Result<()> {
    line(
        b,
        Source::new(m, solid.into())?,
        PhaseKind::Liquid,
        seed,
        arc,
        w,
        out,
    )
}
/// Trace the vapor–solid boundary toward decreasing temperature.
pub fn sublimation_line<'a>(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    solid: impl Into<LocusSolid<'a>>,
    seed: LocusStart<'_>,
    arc: &ArclengthRequest,
    w: &mut DriverLimits,
    out: &mut PureSolidPath,
) -> Result<()> {
    line(
        b,
        Source::new(m, solid.into())?,
        PhaseKind::Vapor,
        seed,
        arc,
        w,
        out,
    )
}
