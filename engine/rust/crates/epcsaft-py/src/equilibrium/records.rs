use super::*;
use crate::parameters::ParameterDocument;
use crate::records::{self as wire, NeutralReferenceDeclaration, SolidSpec};
use eq::inventory::{self, InventoryError};
use layout::Coordinate;
macro_rules! mutable {
 ($name:ident,$($key:ident:$ty:ty),*)=>{
 #[pyclass(module="epcsaft._core",get_all,set_all)]
 struct $name{$($key:$ty),*}
 #[pymethods]impl $name{#[new]fn new()->Self{Self::from(eq::$name::default())}
 fn __repr__(slf:&Bound<'_,Self>)->PyResult<String>{describe(slf.as_any(),stringify!($name),&[$(stringify!($key)),*])}}
 impl From<eq::$name> for $name{fn from(v:eq::$name)->Self{Self{$($key:v.$key),*}}}
 impl $name{fn native(&self)->eq::$name{eq::$name{$($key:self.$key.clone()),*}}}
 }}
mutable!(NumericalEstimate,absolute:f64,chart:f64,available:bool,resolved:bool,cause:String);
mutable!(ComparisonEligibility,declaration:bool,branch:bool,phase_matching:bool,inventory:bool,residual_a:bool,residual_b:bool,admission_a:bool,admission_b:bool);
record!(
    EquilibriumComparison,
    eq::EquilibriumComparison,
    [judgment, cause, difference, chart_difference, radius_sum]
);
#[pyfunction]
fn compare_equilibrium_quantity(
    py: Python<'_>,
    quantity: Arg<eq::Quantity>,
    a: f64,
    b: f64,
    ordinary_allowance: f64,
    estimate_a: &NumericalEstimate,
    estimate_b: &NumericalEstimate,
    eligibility: &ComparisonEligibility,
    mode: Arg<eq::ComparisonMode>,
) -> Output {
    eq::compare_equilibrium_quantity(
        quantity.0,
        a,
        b,
        ordinary_allowance,
        &estimate_a.native(),
        &estimate_b.native(),
        eligibility.native(),
        mode.0,
    )
    .view(py)
}
#[pyfunction]
fn project_numerical_estimate(
    value: f64,
    mapped: f64,
    radius: f64,
    positive: bool,
    constant: bool,
) -> NumericalEstimate {
    let rounding = if constant {
        0.
    } else if positive {
        f64::EPSILON
    } else {
        f64::EPSILON * value.abs()
    };
    let delta = if positive {
        let relative = (value - mapped) / mapped;
        if relative.abs() < policy::LOG_RATIO_NEAR_UNITY.value {
            relative.ln_1p().abs()
        } else {
            (value.ln() - mapped.ln()).abs()
        }
    } else {
        (value - mapped).abs()
    };
    let chart = radius + delta + rounding;
    let absolute = if positive {
        value * chart.exp_m1()
    } else {
        chart
    };
    let available = absolute.is_finite() && chart.is_finite();
    NumericalEstimate {
        absolute,
        chart,
        available,
        resolved: available,
        cause: if available {
            String::new()
        } else {
            "nonfinite_projection".into()
        },
    }
}
// Packing coordinates couple composition and temperature into log density.
// Ask the native row owner for each exact tangent, then project all phases
// together through the same equilibrated error solve as the other fields.
fn density_radii(
    c: &compile::CompiledSystem,
    at: &rows::PhasePoint,
    e: &sens::EquilibriumNumericalEstimates,
) -> Native<Option<Vec<f64>>> {
    let width = at.point.len();
    let mut gradients = eq::math::Matrix::from_fn(at.phases.len(), width, |_, _| 0.);
    let control = vec![0.; rows::extended_control_width(c)];
    let mut state = [at.point.clone(), vec![0.; width]];
    for j in 0..width {
        state[1][j] = 1.;
        let series = rows::evaluate_row_series(c, at, &state, &control)?;
        let Some(directions) = series.phase.get(1) else {
            return Ok(None);
        };
        for (i, (phase, d)) in at.phases.iter().zip(directions).enumerate() {
            let sum = phase.composition.iter().sum::<f64>();
            let ds = d[2..2 + phase.composition.len()].iter().sum::<f64>();
            gradients[(i, j)] = ds / sum - d[1] / phase.volume;
        }
        state[1][j] = 0.;
    }
    Ok(sens::project_numerical_estimate(e, &gradients)
        .ok()
        .map(|v| v.radius))
}
pub fn estimates(
    py: Python<'_>,
    s: &sens::QualifiedState<'_>,
    temperature: f64,
    pressure: f64,
    amounts: &[f64],
    composition: &[f64],
    densities: &[f64],
    packing: &[f64],
    prescribed: &[f64],
) -> Output {
    let c = s.system;
    let unresolved = |cause: &str| -> Output {
        output!(
            py,
            EquilibriumNumericalEstimates,
            cause = cause,
            dimension = s.point.len(),
            pressure = NumericalEstimate::new(),
            temperature = NumericalEstimate::new()
        )
    };
    if !pressure.is_finite() || pressure <= 0. {
        return unresolved("nonpositive_or_nonfinite_pressure");
    }
    if !prescribed.is_empty() {
        let x = c
            .inputs()
            .prescribed_liquid_composition
            .as_ref()
            .filter(|x| x.len() == prescribed.len())
            .ok_or_else(|| ParameterError::new_err("prescribed composition uncertainty shape"))?;
        for (&v, &d) in x.iter().zip(prescribed) {
            if v == 0. && d != 0. {
                return unresolved("prescribed composition uncertainty changes support");
            }
            if d.is_nan() || d < 0. || d > 0. && d >= v {
                return unresolved("prescribed composition uncertainty reaches support boundary");
            }
        }
    }
    let mut e = match py.detach(|| sens::equilibrium_numerical_estimates(s)) {
        Ok(e) => e,
        Err(status) => {
            return output!(
                py,
                EquilibriumNumericalEstimates,
                cause = q::solved_state_status_name(status),
                dimension = s.point.len()
            );
        }
    };
    if !prescribed.is_empty() {
        let x = c.inputs().prescribed_liquid_composition.as_ref().unwrap();
        for (r, row) in c.layout().rows().iter().enumerate() {
            if row.kind == layout::RowKind::PrescribedComposition {
                let i = c.phases()[0].support[row.index];
                e.row_floor[r] -= (-prescribed[i] / x[i]).ln_1p();
            }
        }
        e.coordinates =
            sens::project_numerical_estimate(&e, &eq::math::Matrix::identity(s.point.len()))
                .map_err(|status| EosError::new_err(q::solved_state_status_name(status)))?;
    }
    let radii = &e.coordinates.radius;
    let n = c.inputs().species.len();
    let at = rows::prepare_point(
        c,
        s.point,
        rows::PrepareOptions {
            solid_present: Some(s.active_solids.clone()),
            clamped_rows: s.clamped_rows.clone(),
            ..Default::default()
        },
    )
    .map_err(error)?;
    let u = rows::row_uncertainty_at(c, &at).map_err(error)?;
    let read = |co: Coordinate, value: f64, positive: bool| {
        let col = c.layout().column(co);
        let mapped = col.map_or(value, |j| {
            if positive {
                s.point[j].exp()
            } else {
                s.point[j]
            }
        });
        project_numerical_estimate(
            value,
            mapped,
            col.map_or(0., |j| radii[j]),
            positive,
            col.is_none(),
        )
    };
    let fractions = composition
        .iter()
        .enumerate()
        .map(|(i, &x)| {
            if let Some(&radius) = prescribed.get(i) {
                project_numerical_estimate(x, x, radius, false, true)
            } else if x == f64::default() {
                project_numerical_estimate(x, x, 0., false, true)
            } else {
                read(
                    Coordinate::LogMoleFraction {
                        phase: i / n,
                        species: i % n,
                    },
                    x,
                    true,
                )
            }
        })
        .collect::<Vec<_>>();
    let amounts = amounts
        .iter()
        .enumerate()
        .map(|(i, &x)| read(Coordinate::Amount(i), x, false))
        .collect::<Vec<_>>();
    let packing = packing
        .iter()
        .enumerate()
        .map(|(i, &x)| read(Coordinate::LogPacking(i), x, true))
        .collect::<Vec<_>>();
    let projected =
        if (0..densities.len()).any(|i| c.layout().column(Coordinate::LogPacking(i)).is_some()) {
            py.detach(|| density_radii(c, &at, &e)).map_err(error)?
        } else {
            None
        };
    let densities = densities
        .iter()
        .enumerate()
        .map(|(i, &x)| {
            if c.layout().column(Coordinate::LogDensity(i)).is_some() {
                read(Coordinate::LogDensity(i), x, true)
            } else if let Some(radii) = &projected {
                project_numerical_estimate(x, solve::density(&at.phases[i]), radii[i], true, false)
            } else {
                NumericalEstimate::new()
            }
        })
        .collect::<Vec<_>>();
    let f = &e.coordinates.factor;
    output!(
        py,
        EquilibriumNumericalEstimates,
        basis = "equilibrated",
        source_reference_method = if c.reference_diagnostics().is_empty() && c.solids().is_empty() {
            ""
        } else {
            "local source-reference error projected by the defining Jacobian"
        },
        cause = "",
        rank = f.rank,
        dimension = s.point.len(),
        precision_bits = f64::MANTISSA_DIGITS,
        condition = f.condition,
        inverse_norm = f.inverse_norm,
        backward_error = e.coordinates.solve.backward_error,
        residuals = e.residual,
        row_terms = u.terms,
        row_inner = u.inner,
        row_floor = e.row_floor,
        physical_scale = e.physical_scale,
        temperature = read(Coordinate::Temperature, temperature, false),
        pressure = read(Coordinate::Pressure, pressure, false),
        amounts = amounts,
        composition = fractions,
        packing = packing,
        densities = densities
    )
}
pub fn result_estimates(py: Python<'_>, r: &EquilibriumResult) -> Output {
    if !r.0.success {
        return Ok(py.None());
    }
    let Some(a) = &r.0.state else {
        return Ok(py.None());
    };
    estimates(
        py,
        &r.0.action_state(),
        a.temperature,
        a.pressure,
        &r.amounts(),
        &r.mole_fractions()?,
        &r.molar_densities(),
        &r.packing_fractions(),
        &[],
    )
}
#[pyfunction]
fn equilibrium_numerical_estimates(
    py: Python<'_>,
    model: &Any<'_>,
    result: &EquilibriumResult,
) -> Output {
    let m = Model::read(model, vec![])?;
    if m.kind.kind() != result.0.compiled.model().kind() {
        return Err(ParameterError::new_err("model mismatch"));
    }
    result_estimates(py, result)
}
#[pyfunction(signature=(document,model,problem,continuation,feed_offset,feed_matrix,anchor_controls,identity_component,minimum_gap,*,warm_start=false,candidate_solids=false))]
fn equilibrium_asl_record(
    document: ParameterDocument,
    model: &HelmholtzModel,
    problem: &Any<'_>,
    continuation: &Any<'_>,
    feed_offset: Vec<f64>,
    feed_matrix: Vec<Vec<f64>>,
    anchor_controls: Vec<f64>,
    identity_component: usize,
    minimum_gap: f64,
    warm_start: bool,
    candidate_solids: bool,
) -> PyResult<String> {
    let mut snapshot = wire::snapshot(document, model)?;
    let m = Model::eos(model, snapshot.document.component_ids.clone())?;
    let a = inputs(&m, problem)?;
    snapshot.solver_options[2] = a.policy.tolerances.row;
    let (q::Intensive::Fixed(temperature), q::Intensive::Fixed(pressure)) =
        (a.specification.temperature, a.specification.pressure)
    else {
        return Err(ParameterError::new_err(
            "equilibrium callback requires fixed T and P",
        ));
    };
    let phases = get!(problem, phases, Vec<Any>)
        .iter()
        .map(|p| {
            Ok(eq::AslPhase {
                phase: phase(p, m.species.len())?,
                support_declared: get!(p, support_declared),
                fraction: p.getattr("amount")?.getattr("fraction")?.extract()?,
            })
        })
        .collect::<PyResult<_>>()?;
    let solids = get!(problem, solids, Vec<SolidSpec>)
        .iter()
        .zip(a.solids)
        .map(|(v, solid)| eq::AslSolid {
            solid,
            calorics: v
                .calorics
                .iter()
                .map(|i| wire::interval(&i.into()))
                .collect(),
        })
        .collect();
    let feed_amounts =
        eq::feed::resolve_feed(&a.species, &a.feed, &a.policy.tolerances).map_err(error)?;
    let r = eq::EquilibriumAslRecord {
        model: snapshot,
        temperature,
        pressure,
        feed_amounts,
        phases,
        reactions: a.reactions,
        standard_gibbs_j_per_mol: a.standard_gibbs_j_per_mol,
        source_reference: a.source_reference,
        solids,
        topology_declared: get!(problem, topology_declared),
        options: options(continuation)?,
        map: eq::AslFeedMap {
            offset: feed_offset,
            matrix: feed_matrix,
            anchor: anchor_controls,
            identity_component,
            minimum_gap,
            warm_start,
            candidate_solids,
        },
    };
    let (titrants, compartments) = extensions(problem)?;
    if titrants.is_empty() && compartments.is_empty() {
        r.map
            .validate(&r, &model.inner.parameters().fixed.charge_number)
            .map_err(ParameterError::new_err)?;
        return r.encode().map_err(ParameterError::new_err);
    }
    // Validate the source basis and specification before the wire format
    // reduces the feed to absolute amounts and the intensives to fixed T/P.
    let _ = compiled(&m, problem)?;
    let cell = eq::asl_record::EquilibriumAslDeclaration {
        record: r,
        titrants,
        compartments,
    };
    cell.declaration(&model.inner).map_err(error)?;
    cell.encode().map_err(ParameterError::new_err)
}
pub fn simplex(c: &compile::CompiledSystem) -> eq::math::SimplexControls {
    let tol = policy::COMPOSITION_SUM_TOLERANCE.value;
    eq::math::SimplexControls {
        lu: solve::lu(c.b()),
        feasibility_tolerance: tol,
        optimality_tolerance: tol,
        ray_tolerance: tol,
        row_scale_cap: tol.recip(),
        max_iterations: policy::EQUILIBRIUM_MAX_ITERATIONS.value as usize,
    }
}
#[pyfunction]
fn inventory_bounds(
    py: Python<'_>,
    compiled: &CompiledSystem,
    species: Vec<usize>,
    fraction: bool,
    floor: f64,
) -> PyResult<Vec<Object>> {
    let c = &compiled.0;
    let support = (0..c.inputs().species.len())
        .map(|i| c.declared_supports().iter().any(|s| s.contains(&i)))
        .collect::<Vec<_>>();
    let inv = inventory::Inventory {
        balances: c.b(),
        totals_mol: c.balance(),
        feed_total_mol: c.feed_total(),
        supported: &support,
    };
    let quantity = if fraction {
        inventory::Quantity::Fraction { floor }
    } else {
        inventory::Quantity::Amount
    };
    let bounds = py.detach(|| inventory::inventory_bounds(inv, &species, quantity, simplex(c)));
    let failed = |i: usize, e: &InventoryError| {
        let status = match e {
            InventoryError::Unbounded(_) => "unbounded_amount",
            InventoryError::Infeasible(_) | InventoryError::NoFiniteAmount(_) => {
                "infeasible_inventory"
            }
            InventoryError::InvalidInput => {
                return Err(ParameterError::new_err("invalid inventory request"));
            }
            _ => "numerical_failure",
        };
        output!(
            py,
            InventoryBound,
            species = i,
            status = status,
            termination = format!("{e:?}"),
            floor = floor,
            supported = support.get(i),
            limiting = false,
            witness = Vec::<f64>::new(),
            amounts_mol = Vec::<f64>::new(),
            finite_witness = Vec::<f64>::new(),
            feasibility_termination = status
        )
    };
    let bounds = match bounds {
        Ok(v) => v,
        Err(e) => return species.into_iter().map(|i| failed(i, &e)).collect(),
    };
    bounds
        .bounds
        .into_iter()
        .map(|b| {
            let x = match b.maximum {
                Ok(x) => x,
                Err(e) => return failed(b.species, &e),
            };
            // Native witnesses are n / N_feed, or [x, N_feed / sum(n)] for fraction LPs.
            let (amounts, scale) = x.witness.split_at(support.len());
            let tau = scale.first().copied().unwrap_or(1.);
            let balance = c
                .balance()
                .iter()
                .enumerate()
                .map(|(i, total)| {
                    let sum = c
                        .b()
                        .row(i)
                        .iter()
                        .zip(amounts)
                        .map(|(a, b)| a * b)
                        .sum::<f64>();
                    (sum - total / c.feed_total() * tau).abs()
                })
                .fold(0., f64::max);
            let normalization = if fraction {
                (amounts.iter().sum::<f64>() - 1.).abs()
            } else {
                0.
            };
            let lower = amounts
                .iter()
                .zip(&support)
                .map(|(amount, active)| {
                    if *active && fraction {
                        floor - amount
                    } else {
                        -amount
                    }
                })
                .fold(0., f64::max);
            let limiting = x.amounts_mol.is_none();
            output!(
                py,
                InventoryBound,
                species = b.species,
                status = "optimal",
                termination = "optimal",
                maximum = x.value,
                feed_normalized_amount = (!fraction).then_some(x.value / c.feed_total()),
                log_fraction = (fraction && x.value.is_normal()).then(|| x.value.ln()),
                balance_residual = balance,
                normalization_residual = normalization,
                lower_bound_residual = lower,
                witness = x.witness,
                amounts_mol = x.amounts_mol.unwrap_or_default(),
                finite_witness = bounds.finite_witness.as_deref().unwrap_or_default(),
                limiting = limiting,
                supported = b.supported,
                floor = floor,
                feasibility_termination = bounds
                    .feasibility
                    .as_ref()
                    .map(|v| format!("{:?}", v.status))
            )
        })
        .collect()
}
#[pyfunction]
fn solid_activities(result: &EquilibriumResult) -> PyResult<Vec<Option<f64>>> {
    act::solid_activities(&result.0.compiled, &result.solid_amounts()).map_err(error)
}
#[pyfunction]
fn reaction_activities(
    py: Python<'_>,
    model: &Any<'_>,
    result: &Bound<'_, EquilibriumResult>,
) -> PyResult<Vec<Object>> {
    let owner = result.getattr("_origin_model").ok();
    let result = result.borrow();
    let c = &result.0.compiled;
    let matches = if let Ok(h) = model.extract::<PyRef<HelmholtzModel>>() {
        result._belongs_to(&h)
    } else {
        owner.is_some_and(|o| o.is(model))
    };
    if !matches {
        return Err(ParameterError::new_err("model/result mismatch"));
    }
    let mut out = vec![];
    let Some(a) = result
        .0
        .state
        .as_ref()
        .filter(|_| result.0.success && !result.amounts().is_empty())
    else {
        return Err(ParameterError::new_err(
            "reaction activities: physical state or declaration unavailable",
        ));
    };
    for (i, f) in a.phases.iter().enumerate() {
        let s = act::PhaseSnapshot {
            kind: c.phases()[i].kind,
            temperature: a.temperature,
            pressure: f.pressure,
            mole_fractions: &solve::mole_fractions(f)?,
            amount_mol: Some(f.amount),
            molar_density: (!c.inputs().model.is_ideal_solution()).then(|| solve::density(f)),
            standard_state_id: None,
        };
        for r in run(py, "reaction_activities", || {
            act::reaction_activities(c, &s)
        })? {
            let reference = c.inputs().source_reference.as_ref();
            let species = crate::reference::SpeciesActivities {
                standard_molality_mol_per_kg: reference
                    .map_or(1., |v| v.standard_molality_mol_per_kg),
                solvent_index: reference.and_then(|v| v.solvent_index).unwrap_or_default(),
                causes: r
                    .species
                    .activities
                    .iter()
                    .map(|v| if v.is_some() { "" } else { "unavailable" })
                    .collect(),
                log_activities: r.species.log_activities,
                activities: r.species.activities,
            };
            out.push(output!(
                py,
                ReactionActivities,
                phase_index = i,
                reaction_index = r.reaction_index,
                basis = r.basis,
                cause = "",
                reference_pressure_pa = r.reference_pressure_pa,
                log_quotient = r.log_quotient,
                standard_pressure_pa = r.standard_pressure_pa,
                log_pressure_quotient = r.log_pressure_quotient,
                log_pressure_quotient_actions = r.log_pressure_quotient_actions,
                pressure_cause = r.pressure_cause,
                species = species
            )?)
        }
    }
    Ok(out)
}
struct Snapshot {
    kind: q::PhaseKind,
    t: f64,
    p: f64,
    x: Vec<f64>,
    support: Option<Vec<usize>>,
    amount: Option<f64>,
    standard: Option<String>,
}
impl Snapshot {
    fn read(v: &Any<'_>) -> PyResult<Self> {
        Ok(Self {
            kind: get!(v, kind, Arg<q::PhaseKind>).0,
            t: get!(v, temperature),
            p: get!(v, pressure),
            x: get!(v, mole_fractions),
            support: get!(v, support),
            amount: get!(v, amount_mol),
            standard: get!(v, standard_state_id),
        })
    }
    fn native(&self) -> act::PhaseSnapshot<'_> {
        act::PhaseSnapshot {
            kind: self.kind,
            temperature: self.t,
            pressure: self.p,
            mole_fractions: &self.x,
            amount_mol: self.amount,
            molar_density: None,
            standard_state_id: self.standard.as_deref(),
        }
    }
    fn validate_support(&self, n: usize) -> PyResult<()> {
        if let Some(support) = &self.support {
            if support.is_empty()
                || support
                    .iter()
                    .enumerate()
                    .any(|(k, &i)| i >= n || support[..k].contains(&i))
            {
                return Err(ParameterError::new_err("invalid snapshot support"));
            }
            if self
                .x
                .iter()
                .enumerate()
                .any(|(i, &x)| x != 0. && !support.contains(&i))
            {
                return Err(ParameterError::new_err(
                    "nonzero mole fraction outside snapshot support",
                ));
            }
        }
        Ok(())
    }
}
fn force(
    py: Python<'_>,
    r: act::DrivingForce,
    model: Option<&HelmholtzModel>,
    phases: &[&Snapshot],
) -> Output {
    let mut rows = vec![];
    if let Some(m) = model.filter(|m| m.bounds.is_some() && r.reduced.is_some()) {
        let x = phases
            .iter()
            .flat_map(|s| s.x.iter().copied())
            .collect::<Vec<_>>();
        for (i, s) in phases.iter().enumerate() {
            solve::phase_domains(m, &mut rows, 0, i, &x, s.t, s.p)?;
        }
    }
    output!(
        py,
        DrivingForce,
        status = r.status.view(py)?,
        affinity_j_per_mol = r.j_per_mol,
        affinity_over_rt = r.reduced,
        cause = r.cause,
        domain_violations = solve::warn_domains(py, &rows)?
    )
}
#[pyfunction(signature=(model,phase,reaction,conserved_rows,source_reference=None))]
fn reaction_affinity(
    py: Python<'_>,
    model: &Any<'_>,
    phase: &Any<'_>,
    reaction: &Any<'_>,
    conserved_rows: Vec<Vec<f64>>,
    source_reference: Option<NeutralReferenceDeclaration>,
) -> Output {
    let m = Model::read(model, vec![])?;
    let s = Snapshot::read(phase)?;
    let v = types::reaction(reaction)?;
    let n = m.species.len();
    s.validate_support(n)?;
    if conserved_rows.is_empty()
        || conserved_rows
            .iter()
            .any(|r| r.len() != n || r.iter().all(|&x| x == 0.) || r.iter().any(|x| !x.is_finite()))
    {
        return Err(ParameterError::new_err(
            "expected finite conserved rows of species width",
        ));
    }
    if conserved_rows
        .iter()
        .any(|r| !epcsaft_core::identity::exact_zero_dot(r, &v.stoichiometry).unwrap_or(false))
    {
        return Err(ParameterError::new_err(
            "reaction does not balance conserved rows",
        ));
    }
    let source = reference(source_reference);
    let r = run(py, "reaction_affinity", || {
        act::snapshot_affinity(
            &m.kind,
            &m.species,
            m.policy.tolerances.composition_sum,
            &s.native(),
            &v,
            source.as_ref(),
        )
    })?;
    force(
        py,
        r,
        model.extract::<PyRef<HelmholtzModel>>().ok().as_deref(),
        &[&s],
    )
}
#[pyfunction]
fn phase_transfer_driving_force(
    py: Python<'_>,
    model: &HelmholtzModel,
    donor: &Any<'_>,
    receiver: &Any<'_>,
    transfer: Vec<f64>,
) -> Output {
    let m = Model::eos(model, vec![])?;
    let a = Snapshot::read(donor)?;
    let b = Snapshot::read(receiver)?;
    a.validate_support(m.species.len())?;
    b.validate_support(m.species.len())?;
    let r = run(py, "phase_transfer_driving_force", || {
        act::snapshot_transfer(
            &m.kind,
            &m.species,
            m.policy.tolerances.composition_sum,
            &a.native(),
            &b.native(),
            &transfer,
        )
    })?;
    force(py, r, Some(model), &[&a, &b])
}
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    classes!(
        m,
        NumericalEstimate,
        ComparisonEligibility,
        EquilibriumComparison
    );
    functions!(
        m,
        compare_equilibrium_quantity,
        project_numerical_estimate,
        equilibrium_numerical_estimates,
        equilibrium_asl_record,
        inventory_bounds,
        solid_activities,
        reaction_activities,
        reaction_affinity,
        phase_transfer_driving_force
    );
    Ok(())
}
