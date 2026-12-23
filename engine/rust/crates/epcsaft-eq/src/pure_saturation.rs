//! One neutral component, zero-pinned vapor. SI units throughout.
use crate::{
    boundary::{boundary_start, correct, densities, refused},
    compile::*,
    declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology},
    driver::{DriverLimits, EquilibriumResult},
    layout::Condition,
    nlp::NlpBackend,
    problem::*,
    sensitivity::*,
};
use epcsaft_core::numerical_policy as p;
use epcsaft_props::{
    HelmholtzModel,
    density::{DensityBranch, DensityRequest, DensitySide},
};

fn inputs(
    m: &HelmholtzModel,
    temperature: Intensive,
    pressure: Intensive,
) -> Result<DeclaredInputs> {
    let f = &m.parameters().fixed;
    require(
        m.parameters().component_count() == 1 && !f.ideal_gas && f.charge_number == [0],
        "saturation requires one neutral component with a residual EOS",
    )?;
    neutral_inputs(m, temperature, pressure)
}
pub(crate) fn neutral_inputs(
    m: &HelmholtzModel,
    temperature: Intensive,
    pressure: Intensive,
) -> Result<DeclaredInputs> {
    let n = m.parameters().component_count();
    require(
        !m.parameters().fixed.ideal_gas
            && m.parameters().fixed.charge_number.iter().all(|q| *q == 0),
        "neutral residual EOS required",
    )?;
    Ok(DeclaredInputs {
        model: ModelKind::Helmholtz,
        species: (0..n)
            .map(|i| Species {
                id: if n == 1 {
                    "pure".into()
                } else {
                    format!("s{i}")
                },
                charge: 0,
                molar_mass_kg_per_mol: None,
            })
            .collect(),
        specification: Specification {
            temperature,
            pressure,
            targets: vec![],
        },
        feed: Feed {
            kind: FeedKind::Amounts,
            values: vec![1.],
            solvent: vec![],
            solvent_mass_kg: 1.,
        },
        prescribed_liquid_composition: None,
        reactions: vec![],
        standard_gibbs_j_per_mol: vec![],
        source_reference: None,
        solids: vec![],
        loading: None,
        policy: EquilibriumPolicy {
            tolerances: Tolerances {
                composition_sum: p::COMPOSITION_SUM_TOLERANCE.value,
                reaction_charge: f64::EPSILON.sqrt(),
                row: m.solver_options().value(p::SolverOption::Row),
            },
            packing_floor: p::PACKING_FRACTION_FLOOR.value,
            packing_ceiling: p::PACKING_FRACTION_CEILING.value,
            phase_disappearance_amount: p::PHASE_DISAPPEARANCE_AMOUNT.value,
        },
        limits: Default::default(),
    })
}
fn liquid() -> PhaseSpec {
    PhaseSpec {
        name: "L".into(),
        kind: PhaseKind::Liquid,
        support: vec![0],
        amount: AmountKind::Free,
        composition_guess: vec![],
        packing_guess: None,
    }
}
pub(crate) fn solve(
    b: &mut dyn NlpBackend,
    c: &CompiledSystem,
    w: &mut DriverLimits,
) -> Result<EquilibriumResult> {
    let r = correct(b, c, &boundary_start(c)?, w)?;
    if !r.success || !r.requested_tolerance_met {
        return Err(r
            .failure
            .unwrap_or_else(|| refused(("unresolved saturation", r.residual_norm))));
    }
    Ok(r)
}
pub(crate) fn critical_system(
    m: &HelmholtzModel,
    t: f64,
    pressure: f64,
    density_guess: f64,
) -> Result<CompiledSystem> {
    let mut a = inputs(m, Intensive::Free(None), Intensive::Free(None))?;
    a.specification.temperature = Intensive::Free(Some(t));
    a.specification.pressure = Intensive::Free(Some(pressure));
    compile_special(
        &CompiledModel::Helmholtz(m.clone()),
        &DeclaredTopology::new(liquid(), vec![])?,
        &a,
        &Condition::Critical {
            density_guess,
            mode_guess: vec![],
        },
    )
}
pub(crate) fn critical_result(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    seed: Option<[f64; 3]>,
    w: &mut DriverLimits,
) -> Result<EquilibriumResult> {
    let [t, pressure, density_guess] = if let Some(s) = seed {
        s
    } else {
        let p = m.parameters();
        let t = p.dispersion_energy_over_k[0] * (1. + 0.35 * p.segment_count[0]);
        [
            t,
            1e5,
            0.12 / m.packing_fraction_coefficient(t, &[1.]).map_err(refused)?,
        ]
    };
    let c = critical_system(m, t, pressure, density_guess)?;
    solve(b, &c, w)
}
pub(crate) fn critical(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    seed: Option<[f64; 3]>,
    w: &mut DriverLimits,
) -> Result<(f64, f64)> {
    let at = critical_result(b, m, seed, w)?.state.unwrap();
    require(
        positive(at.pressure) && positive(at.temperature),
        "invalid critical state",
    )?;
    Ok((at.temperature, at.pressure))
}
pub fn pure_critical_temperature(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    w: &mut DriverLimits,
) -> Result<f64> {
    Ok(critical(b, m, None, w)?.0)
}
pub struct PureSaturation {
    pub central: EquilibriumResult,
    pub temperature: f64,
    pub pressure: f64,
    pub liquid_density: f64,
    pub vapor_density: f64,
    /// Derivatives of the free intensive, in order of fixed intensive then active parameters.
    pub gradient: Vec<f64>,
    pub hessian: Vec<f64>,
    pub tangent_condition: f64,
    pub backward_error: f64,
}
impl PureSaturation {
    pub fn dp_dt(&self) -> f64 {
        if self
            .central
            .compiled
            .inputs()
            .specification
            .temperature
            .is_free()
        {
            self.gradient[0].recip()
        } else {
            self.gradient[0]
        }
    }
    pub fn d2p_dt2(&self) -> f64 {
        if self
            .central
            .compiled
            .inputs()
            .specification
            .temperature
            .is_free()
        {
            -self.hessian[0] * self.dp_dt().powi(3)
        } else {
            self.hessian[0]
        }
    }
}
fn query(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    t: Intensive,
    pressure: Intensive,
    reference: bool,
    w: &mut DriverLimits,
) -> Result<PureSaturation> {
    let a = inputs(m, t, pressure)?;
    let topology = DeclaredTopology::new(
        liquid(),
        vec![PhaseSpec {
            name: "V".into(),
            kind: PhaseKind::Vapor,
            amount: AmountKind::Pinned(0.),
            ..liquid()
        }],
    )?;
    let c = compile_declared(
        &CompiledModel::Helmholtz(m.clone()),
        &DeclaredProblem::new(topology, a)?,
    )?;
    let r = if reference {
        if let Some(error) = &w.first_defect {
            return Err(DeclaredError::DriverDefect(error.clone()));
        }
        if w.exhausted() {
            return Err(DeclaredError::Budget(None));
        }
        let r = crate::driver::two_density::run(&c, &boundary_start(&c)?, true, w)?;
        if !r.success || !r.requested_tolerance_met {
            return Err(r
                .failure
                .unwrap_or_else(|| refused(("unresolved saturation reference", r.residual_norm))));
        }
        r
    } else {
        solve(b, &c, w)?
    };
    let at = r.state.as_ref().unwrap();
    let rho = densities(at);
    require(
        positive(at.temperature)
            && positive(at.pressure)
            && positive(rho[1])
            && (rho[0] / rho[1]).ln() > p::PHASE_COINCIDENCE_DISTANCE.value,
        "coincident saturation phases",
    )?;
    let state = QualifiedState::new(&c, r.coordinates());
    let obs = SolvedStateObservable::new(if t.is_free() {
        SolvedStateObservableKind::Temperature
    } else {
        SolvedStateObservableKind::Pressure
    });
    let n = m.active_parameters().len();
    let dir = |i: usize| {
        let mut d = SolvedStateActionDirection::default();
        if i != 0 {
            d.active_parameters = vec![0.; n];
            d.active_parameters[i - 1] = 1.
        } else if t.is_free() {
            d.pressure_pa = 1.
        } else {
            d.temperature_k = 1.
        }
        d
    };
    let mut gradient = vec![];
    let mut hessian = vec![];
    let mut tangent_condition = 0.;
    let mut backward_error = 0.;
    for j in 0..=n {
        let action = |ds: &[_]| solved_state_actions(&state, &[obs], ds);
        let value = |a: &SolvedStateActionBatch| {
            a.results[0]
                .action
                .filter(|x| {
                    x.is_finite() && a.results[0].status == SolvedStateActionStatus::Available
                })
                .ok_or_else(|| refused(a.results[0].status))
        };
        let first = action(&[dir(j)])?;
        if j == 0 {
            tangent_condition = first.condition.unwrap_or(f64::INFINITY);
            backward_error = first.maximum_backward_error
        }
        gradient.push(value(&first)?);
        for i in 0..=j {
            hessian.push(value(&action(&[dir(i), dir(j)])?)?)
        }
    }
    Ok(PureSaturation {
        temperature: at.temperature,
        pressure: at.pressure,
        liquid_density: rho[0],
        vapor_density: rho[1],
        central: r,
        gradient,
        hessian,
        tangent_condition,
        backward_error,
    })
}
pub(crate) fn saturation_reference(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    t: f64,
    w: &mut DriverLimits,
) -> Result<PureSaturation> {
    query(b, m, Intensive::Fixed(t), Intensive::Free(None), true, w)
}
pub fn pure_saturation_pressure(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    t: f64,
    w: &mut DriverLimits,
) -> Result<PureSaturation> {
    require(
        positive(t),
        "saturation requires finite positive temperature",
    )?;
    query(b, m, Intensive::Fixed(t), Intensive::Free(None), false, w)
}
pub fn pure_saturation_temperature(
    b: &mut dyn NlpBackend,
    m: &HelmholtzModel,
    pressure: f64,
    w: &mut DriverLimits,
) -> Result<PureSaturation> {
    require(
        positive(pressure),
        "saturation requires finite positive pressure",
    )?;
    let (mut hi, pc) = critical(b, m, None, w)?;
    if pressure >= pc {
        return Err(refused("pressure at or above the pure critical pressure"));
    }
    let mut lo = 0.;
    loop {
        if w.exhausted() {
            return Err(DeclaredError::Budget(None));
        }
        let t = lo + (hi - lo) / 2.;
        if !(t > lo && t < hi) {
            return Err(refused(
                "no distinct stable liquid and vapor roots at fixed pressure",
            ));
        }
        let root = m
            .density_root(
                t,
                pressure,
                &[1.],
                DensityRequest {
                    branch: DensityBranch::Liquid,
                    ..Default::default()
                },
            )
            .map_err(refused)?;
        if root.stable_root_count.unwrap_or(0) >= 2 {
            return query(
                b,
                m,
                Intensive::Free(Some(t)),
                Intensive::Fixed(pressure),
                false,
                w,
            );
        }
        if root.density_side() == DensitySide::Liquid {
            lo = t
        } else {
            hi = t
        }
    }
}
