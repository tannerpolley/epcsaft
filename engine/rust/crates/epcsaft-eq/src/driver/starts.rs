//! Ordered independent seeds, with one deadline and iteration allowance across starts.
use super::*;
use crate::{boundary, declared::DeclaredTopology};

#[derive(Default, Clone)]
pub struct EquilibriumStart {
    pub coordinates: Vec<f64>,
    pub amounts: Vec<f64>,
    pub compositions: Vec<Vec<f64>>,
    pub packing_fractions: Vec<Option<f64>>,
    pub temperature: Option<f64>,
    pub pressure: Option<f64>,
    pub previous: Option<EquilibriumResult>,
}
#[derive(Default, Clone)]
pub struct EquilibriumStartsResult {
    pub selected: Option<usize>,
    pub results: Vec<Option<EquilibriumResult>>,
    pub causes: Vec<String>,
    pub attempt_seconds: Vec<f64>,
    pub iterations: usize,
    pub seconds: f64,
    pub overrun_seconds: f64,
    pub budget_exhausted: bool,
}
pub(crate) fn check_limits(l: &EquilibriumWorkLimits) -> Result<()> {
    require(
        [l.seconds, l.attempt_seconds]
            .into_iter()
            .flatten()
            .all(nonnegative),
        "work seconds must be finite and nonnegative",
    )
}
pub(crate) fn attempt_limits(l: &EquilibriumWorkLimits, global: &DriverLimits) -> DriverLimits {
    let mut local = DriverLimits::new(&EquilibriumWorkLimits {
        iterations: Some(
            l.attempt_iterations
                .unwrap_or(policy::EQUILIBRIUM_MAX_ITERATIONS.value as usize)
                .min(global.remaining.iterations),
        ),
        seconds: l.attempt_seconds,
        ..Default::default()
    });
    local.deadline = global.deadline.into_iter().chain(local.deadline).min();
    local
}
pub(crate) fn description(e: &DeclaredError) -> String {
    match e {
        DeclaredError::InvalidInput(s) | DeclaredError::RefusedOperation { detail: s, .. } => {
            s.clone()
        }
        DeclaredError::Budget(_) => "work budget exhausted".into(),
        DeclaredError::NumericalStop(s) => format!("{:?}", s.status),
        DeclaredError::DriverDefect(d) => format!("{d:?}"),
    }
}
fn compatible(c: &CompiledSystem, old: &CompiledSystem) -> Result<()> {
    let same = match (c.model().helmholtz(), old.model().helmholtz()) {
        (Some(a), Some(b)) => std::ptr::eq(a.parameters(), b.parameters()),
        (None, None) => c.model().kind() == old.model().kind(),
        _ => false,
    };
    require(
        same,
        "previous start model/parameters or declaration differs",
    )?;
    // Free intensive seeds, phase guesses and work limits do not define a state.
    let a = crate::continuation::declared(old);
    let b = crate::continuation::declared(c);
    let previous = |ok: bool, reason: &str| require(ok, &format!("previous start: {reason}"));
    let (x, y) = (&a.specification, &b.specification);
    let cage = c.free_cage_declaration();
    previous(
        cage == old.free_cage_declaration(),
        "free cage declaration differs",
    )?;
    let hydrate_step = cage.is_some() && c.removed_species() == old.removed_species();
    previous(
        hydrate_step || y.pressure.is_free() || x.pressure == y.pressure,
        "fixed pressure differs",
    )?;
    previous(
        hydrate_step || y.temperature.is_free() || x.temperature == y.temperature,
        "fixed temperature differs",
    )?;
    previous(
        hydrate_step || a.feed.values == b.feed.values,
        "feed values differ",
    )?;
    previous(
        a.prescribed_liquid_composition == b.prescribed_liquid_composition,
        "prescribed liquid composition differs",
    )?;
    use crate::layout::Condition;
    match (old.condition(), c.condition()) {
        (Some(Condition::Critical { .. }), Some(Condition::Critical { .. })) => {}
        (
            Some(Condition::Spinodal {
                density_guess: u,
                density_nodes: v,
                ..
            }),
            Some(Condition::Spinodal {
                density_guess: w,
                density_nodes: z,
                ..
            }),
        ) => previous(u == w && v == z, "spinodal search differs")?,
        (u, v) => previous(
            u.map(std::mem::discriminant) == v.map(std::mem::discriminant),
            "null-mode declaration differs",
        )?,
    }
    previous(
        a.source_reference == b.source_reference,
        "source reference declaration differs",
    )?;
    for kind in [
        TargetKind::Volume,
        TargetKind::InternalEnergy,
        TargetKind::Enthalpy,
        TargetKind::Entropy,
    ] {
        let target = |s: &Specification| {
            s.targets
                .iter()
                .find(|(k, _)| *k == kind)
                .map(|(_, v)| std::mem::discriminant(v))
        };
        let (u, v) = (target(x), target(y));
        previous(
            u.is_some() == v.is_some(),
            if matches!(kind, TargetKind::Volume | TargetKind::InternalEnergy) {
                "volume condition kind differs"
            } else {
                "caloric condition kind differs"
            },
        )?;
        previous(u == v, "molar target condition kind differs")?;
    }
    previous(
        old.topology().titrants() == c.topology().titrants()
            && old.topology().compartments() == c.topology().compartments(),
        "open or compartment declaration differs",
    )?;
    previous(
        old.phases().len() == c.phases().len(),
        "phase count differs",
    )?;
    for (i, (u, v)) in old.phases().iter().zip(c.phases()).enumerate() {
        previous(
            u.kind == v.kind,
            &format!("phase {} identity differs", u.name),
        )?;
        previous(
            old.declared_supports()[i] == c.declared_supports()[i],
            &format!("phase {} support differs", u.name),
        )?;
        previous(
            u.amount == v.amount,
            &format!("phase {} amount declaration differs", u.name),
        )?;
    }
    previous(
        a.reactions.len() == b.reactions.len(),
        "reaction count differs",
    )?;
    for (u, v) in a.reactions.iter().zip(&b.reactions) {
        previous(
            same_reaction(u, v, true, false),
            &format!("reaction {} differs", u.name),
        )?;
    }
    previous(
        a.standard_gibbs_j_per_mol == b.standard_gibbs_j_per_mol,
        "standard Gibbs input differs",
    )?;
    previous(a.solids.len() == b.solids.len(), "solid count differs")?;
    for (i, (u, v)) in a.solids.iter().zip(&b.solids).enumerate() {
        previous(
            u.cage == v.cage
                && u.dissolution.stoichiometry == v.dissolution.stoichiometry
                && (cage == Some(i)
                    || std::mem::discriminant(&u.amount) == std::mem::discriminant(&v.amount)),
            &format!("solid {} differs", u.dissolution.name),
        )?;
    }
    previous(
        a.feed.kind == b.feed.kind
            && a.feed.solvent == b.feed.solvent
            && a.feed.solvent_mass_kg == b.feed.solvent_mass_kg
            && a.feed.values.len() == b.feed.values.len(),
        "feed basis, solvent set or component count differs",
    )?;
    previous(
        x.temperature.is_free() == y.temperature.is_free(),
        "temperature free/fixed declaration differs",
    )?;
    previous(
        x.pressure.is_free() == y.pressure.is_free(),
        "pressure free/fixed declaration differs",
    )
}
fn seed_error(s: impl std::fmt::Display) -> DeclaredError {
    DeclaredError::InvalidInput(format!("invalid declared seed: {s}"))
}
fn ordered_seed(
    c: &CompiledSystem,
    s: &EquilibriumStart,
    b: &mut dyn NlpBackend,
    w: &mut DriverLimits,
) -> Result<(StartPoint, Option<EquilibriumResult>)> {
    let mut nested = None;
    let n = c.phases().len();
    let policy = &c.inputs().policy;
    let packing = |eta: f64| eta >= policy.packing_floor && eta <= policy.packing_ceiling;
    let y = if !s.coordinates.is_empty() || s.previous.is_some() {
        if !s.compositions.is_empty()
            || !s.packing_fractions.is_empty()
            || !s.amounts.is_empty()
            || s.temperature.is_some()
            || s.pressure.is_some()
            || s.previous.is_some() && !s.coordinates.is_empty()
        {
            return Err(seed_error(
                "coordinates or a previous state exclude every other seed field",
            ));
        }
        if let Some(old) = &s.previous {
            if !old.success || old.state.is_none() {
                return Err(seed_error("previous state has no solved state"));
            }
            if let Some(mut start) = old.absent_hydrate_start(c) {
                start.origin = SolveOrigin::OrderedStart;
                return Ok((start, None));
            }
            old.coordinates().to_vec()
        } else {
            s.coordinates.clone()
        }
    } else {
        for (name, len) in [
            ("compositions", s.compositions.len()),
            ("packing_fractions", s.packing_fractions.len()),
            ("amounts", s.amounts.len()),
        ] {
            if len != 0 && len != n {
                return Err(seed_error(format!("{name}: one entry per declared phase")));
            }
        }
        let mut specification = c.inputs().specification.clone();
        let mut phases = c.phases().to_vec();
        let mut complete = !s.amounts.is_empty() || c.layout().free_amounts().next().is_none();
        for (name, seed, target) in [
            ("temperature", s.temperature, &mut specification.temperature),
            ("pressure", s.pressure, &mut specification.pressure),
        ] {
            if let Some(v) = seed {
                if !target.is_free() {
                    return Err(seed_error(format!("{name} seed on a fixed {name}")));
                }
                *target = Intensive::Free(Some(v));
            } else {
                complete &= !target.is_free()
            }
        }
        let mut speciate = true;
        for (i, p) in phases.iter_mut().enumerate() {
            let x = s.compositions.get(i).filter(|x| !x.is_empty());
            let eta = s.packing_fractions.get(i).copied().flatten();
            complete &= x.is_some() && eta.is_some();
            if let Some(x) = x {
                speciate = false;
                let support = &c.declared_supports()[i];
                if x.len() != support.len() || x.iter().any(|v| !(0.0..=1.).contains(v)) {
                    return Err(seed_error(format!(
                        "composition for phase {}: one fraction in [0, 1] per declared species",
                        p.name
                    )));
                }
                p.composition_guess = p
                    .support
                    .iter()
                    .map(|j| x[support.iter().position(|k| k == j).unwrap()])
                    .collect();
            }
            if p.composition_guess.iter().any(|&v| !positive(v) || v > 1.) {
                return Err(seed_error(format!(
                    "composition for phase {} is outside the admitted range",
                    p.name
                )));
            }
            if eta.is_some() && c.inputs().model == ModelKind::IdealGas {
                return Err(seed_error("ideal-gas packing seeds are undefined"));
            }
            p.packing_guess = eta.or(p.packing_guess);
            if p.packing_guess.is_some_and(|e| !packing(e)) {
                return Err(seed_error(format!(
                    "packing for phase {} is outside the admitted range",
                    p.name
                )));
            }
            if let Some(&v) = s.amounts.get(i)
                && (!nonnegative(v)
                    || matches!(p.amount,AmountKind::Pinned(f) if v!=f*c.feed_total()))
            {
                return Err(seed_error(format!(
                    "amount for phase {} conflicts with its domain or pin",
                    p.name
                )));
            }
        }
        if w.expired() {
            return Err(DeclaredError::InvalidInput(
                "elapsed work budget exhausted in initialization".into(),
            ));
        }
        // An amount-only or default seed leaves the compiled problem intact.
        // Keep the original topology reset for omitted vapors and critical states.
        let modified;
        let seeded = if s.temperature.is_none()
            && s.pressure.is_none()
            && speciate
            && s.packing_fractions.iter().all(Option::is_none)
            && c.topology().omitted_vapors.is_empty()
            && c.topology().critical.is_none()
        {
            c
        } else {
            let mut copy = c.clone();
            copy.set_seed(
                DeclaredTopology::new(phases.remove(0), phases)?,
                specification,
            );
            modified = copy;
            &modified
        };
        if !complete && speciate {
            nested = recovery::speciate(seeded, b, w)?;
            if seeded.inputs().cage_onset().is_some() && nested.as_ref().is_some_and(|r| !r.success)
            {
                return Ok((StartPoint::default(), nested));
            }
        }
        if w.remaining.iterations == 0 {
            return Err(DeclaredError::InvalidInput(
                "iteration budget exhausted by the seed solves".into(),
            ));
        }
        let mut y = if complete {
            seeded.generic_point()?
        } else if let Some(result) = nested.as_mut().filter(|r| r.success && r.state.is_some()) {
            if !seeded.topology().titrants.is_empty() || seeded.inputs().cage_onset().is_some() {
                result.lift_closed(seeded, &seeded.extent_seed)?
            } else {
                attempt::seed_from(
                    seeded,
                    result.state.as_ref(),
                    &mut result.first_numerical_failure,
                )?
            }
        } else {
            boundary::boundary_start_with_failure(seeded, &mut None)?.coordinates
        };
        for (i, shape) in c.layout().phases().iter().enumerate() {
            if s.compositions.get(i).is_some_and(|x| !x.is_empty()) {
                for (j, v) in shape
                    .composition
                    .clone()
                    .zip(&seeded.phases()[i].composition_guess)
                {
                    y[j] = v.ln()
                }
            }
            if let (Some(j), Some(v)) = (shape.amount, s.amounts.get(i)) {
                y[j] = *v
            }
            if let (Some(j), Some(Some(v))) = (shape.volume, s.packing_fractions.get(i)) {
                y[j] = v.ln()
            }
        }
        for (col, v) in [
            (Coordinate::Temperature, s.temperature),
            (Coordinate::Pressure, s.pressure),
        ] {
            if let (Some(j), Some(v)) = (c.layout().column(col), v) {
                y[j] = v
            }
        }
        y
    };
    if y.len() != c.layout().unknown_count() || !y.iter().all(|v| v.is_finite()) {
        return Err(seed_error("coordinates: one finite value per unknown"));
    }
    for (col, &v) in c.layout().columns().iter().zip(&y) {
        match col {
            Coordinate::LogMoleFraction { .. } if v.exp() == 0. => {
                return Err(seed_error("composition coordinate is not positive"));
            }
            Coordinate::Amount(_) if v < 0. => return Err(seed_error("negative phase amount")),
            Coordinate::LogPacking(_) if !packing(v.exp()) => {
                return Err(seed_error(
                    "packing coordinate is outside the admitted range",
                ));
            }
            Coordinate::LogDensity(_) if !positive(v.exp()) => {
                return Err(seed_error(
                    "packing coordinate is outside the admitted range",
                ));
            }
            Coordinate::Titrant(i) => {
                let t = &c.topology().titrants[*i];
                if !(t.lower..=t.upper).contains(&v) {
                    return Err(seed_error("titrant outside bounds"));
                }
            }
            Coordinate::PressureOffset(_) if !positive(c.seed_pressure() + v) => {
                return Err(seed_error("nonpositive compartment pressure"));
            }
            Coordinate::Temperature | Coordinate::Pressure if v <= 0. => {
                return Err(seed_error("free temperature or pressure is not positive"));
            }
            _ => {}
        }
    }
    let y = if let Some(i) = c.inputs().free_cage()
        && s.coordinates.is_empty()
        && s.previous.is_none()
    {
        cage::absent_columns(c, i).map(|(j, _)| y[j]).collect()
    } else {
        y
    };
    Ok((
        StartPoint {
            coordinates: y,
            origin: SolveOrigin::OrderedStart,
            ..Default::default()
        },
        nested,
    ))
}

pub fn solve_equilibrium_starts(
    backend: &mut dyn NlpBackend,
    c: &CompiledSystem,
    starts: &[EquilibriumStart],
    limits: &EquilibriumWorkLimits,
) -> Result<EquilibriumStartsResult> {
    let now = Instant::now();
    check_limits(limits)?;
    let mut global = DriverLimits::new(limits);
    let mut out = EquilibriumStartsResult {
        results: vec![None; starts.len()],
        causes: vec!["unattempted".into(); starts.len()],
        attempt_seconds: vec![0.; starts.len()],
        ..Default::default()
    };
    let mut floor = None;
    if !global.expired() && global.remaining.iterations != 0 {
        for seed in starts {
            if let Some(old) = &seed.previous {
                compatible(c, &old.compiled)?
            }
        }
        for (i, seed) in starts.iter().enumerate() {
            if global.exhausted() {
                out.budget_exhausted = true;
                break;
            }
            global.charge(Work {
                attempts: 1,
                ..Default::default()
            });
            let begun = Instant::now();
            let mut w = attempt_limits(limits, &global);
            if w.exhausted() {
                out.causes[i] = "attempt budget exhausted".into();
                continue;
            }
            let mut initialized = false;
            let attempt = (|| {
                let (start, nested) = ordered_seed(c, seed, backend, &mut w)?;
                initialized = true;
                if c.inputs().cage_onset().is_some() && nested.as_ref().is_some_and(|r| !r.success)
                {
                    return Ok(nested.unwrap());
                }
                let reduced = if two_density::eligible(c) {
                    Some(two_density::run(c, &start, false, &mut w)?)
                } else {
                    None
                };
                let mut r = match reduced {
                    Some(r) if r.success || w.exhausted() => r,
                    other => {
                        let r = boundary::correct(backend, c, &start, &mut w)?;
                        if let Some(fast) = other {
                            recovery::combine(fast, r)
                        } else {
                            r
                        }
                    }
                };
                if let Some(n) = nested {
                    r = recovery::combine(n, r)
                }
                if w.expired() {
                    r.success = false;
                    r.failure = Some(DeclaredError::Budget(None))
                }
                Ok(r)
            })();
            match attempt {
                Err(e @ DeclaredError::DriverDefect(_)) => return Err(e),
                Err(e) => {
                    out.causes[i] = format!(
                        "{}: {}",
                        if initialized {
                            "driver/post-driver"
                        } else {
                            "initialization"
                        },
                        description(&e)
                    );
                    if initialized {
                        let mut r = EquilibriumResult::empty(c);
                        r.failure = Some(e);
                        r.work_consumed = w.consumed;
                        out.results[i] = Some(r)
                    }
                }
                Ok(mut r) => {
                    r.work_consumed = w.consumed;
                    out.causes[i] = r.failure.as_ref().map(description).unwrap_or_else(|| {
                        use epcsaft_core::convergence::{Convergence, Stop, describe};
                        describe(&Convergence {
                            residual: r.residual_norm,
                            criterion: Some(policy::Tolerance {
                                value: c.inputs().policy.tolerances.row,
                                ..policy::EQUILIBRIUM_ROW_RESIDUAL
                            }),
                            floor: Some(r.floor),
                            iterations: r.work_consumed.iterations,
                            evaluations: r.work_consumed.evaluations,
                            stop: if r.converged_to_floor {
                                Stop::ConvergedToFloor
                            } else {
                                Stop::Converged
                            },
                            ..Default::default()
                        })
                    });
                    if r.success {
                        if r.requested_tolerance_met {
                            out.selected = Some(i)
                        } else {
                            floor.get_or_insert(i);
                        }
                    }
                    out.results[i] = Some(r)
                }
            }
            global.charge(Work {
                iterations: w.consumed.iterations,
                ..Default::default()
            });
            out.attempt_seconds[i] = begun.elapsed().as_secs_f64();
            if out.selected.is_some() {
                break;
            }
        }
    }
    out.iterations = global.consumed.iterations;
    out.budget_exhausted |=
        out.selected.is_none() && (global.expired() || global.remaining.iterations == 0);
    out.selected = out.selected.or(floor);
    out.seconds = now.elapsed().as_secs_f64();
    if let Some(cap) = limits.seconds {
        out.overrun_seconds = (out.seconds - cap).max(0.)
    }
    if let Some(cap) = limits.attempt_seconds {
        for sec in &out.attempt_seconds {
            out.overrun_seconds = out.overrun_seconds.max(sec - cap)
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        compile::{CompiledModel, compile_declared},
        declared::{DeclaredInputs, DeclaredProblem},
        problem::{
            AmountKind::Free,
            PhaseKind::{Liquid, Vapor},
        },
    };
    use epcsaft_props::HelmholtzModel;

    mod gibbs {
        include!("../../tests/common/gibbs.rs");
    }

    #[test]
    fn ordered_speciation_uses_each_pressure_and_charges_each_solve() {
        let m = gibbs::model(&[0, 0]);
        let mut inputs = gibbs::inputs(&m, vec![1., 1.]);
        inputs.reactions.push(gibbs::reaction(&[-1., 1.], 2.));
        inputs.specification.pressure = Intensive::Free(Some(5e6));
        let c = gibbs::compile(&m, gibbs::vle(2, AmountKind::Pinned(0.)), inputs.clone());
        let mut limits = DriverLimits::default();
        for pressure in [None, Some(4e6), None] {
            let seed = EquilibriumStart {
                pressure,
                ..Default::default()
            };
            let before = limits.consumed;
            let (_, nested) = ordered_seed(&c, &seed, &mut PounceBackend, &mut limits).unwrap();
            let nested = nested.unwrap();
            inputs.specification.pressure = Intensive::Fixed(pressure.unwrap_or(5e6));
            let present = gibbs::compile(&m, gibbs::one(2), inputs.clone());
            let reference = solve_compiled(&present).unwrap();
            // At 4 MPa the sole stable root is below the liquid branch.
            assert_eq!(reference.success, pressure.is_none());
            assert_eq!(nested.success, reference.success);
            assert_eq!(nested.failure, reference.failure);
            assert_eq!(nested.coordinates(), reference.coordinates());
            assert_eq!(nested.state.unwrap().pressure, pressure.unwrap_or(5e6));
            assert_eq!(limits.consumed.since(before), reference.work_consumed);
            assert!(reference.work_consumed.attempts > 0);
        }
    }
}
