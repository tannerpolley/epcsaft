//! Python projections of the native diagram and critical-locus builders.
#![allow(non_snake_case)] // T and P are public keyword arguments.
use super::*;
use epcsaft_core::{
    Parameters,
    parameters::{AssociationRuleKind, FixedParameters, SegmentGroups, TemperatureLaw},
};
use eq::FixedSection;
use layout::Coordinate;

output_enum!(
    special,
    eq::SpecialPoint,
    "SpecialPoint",
    ThreePhase,
    Azeotrope,
    Heteroazeotrope,
    Plait
);
output_enum!(
    sides,
    eq::EndpointSide,
    "EndpointSide",
    Upper,
    Lower,
    Unresolved
);
impl View for eq::ScottType {
    fn view(&self, py: Python<'_>) -> Output {
        member(py, "PhaseDiagramType", &format!("Type{self:?}"))
    }
}

fn selected<T: Clone>(values: &[T], indices: &[usize]) -> Vec<T> {
    indices
        .iter()
        .filter_map(|&i| values.get(i).cloned())
        .collect()
}
fn indices(owners: &[i32], i: usize) -> Vec<usize> {
    owners
        .iter()
        .enumerate()
        .filter_map(|(j, &x)| (x as usize == i).then_some(j))
        .collect()
}
fn pure_model(m: &props::HelmholtzModel, i: usize) -> Native<props::HelmholtzModel> {
    let p = m.parameters();
    let f = &p.fixed;
    if p.component_count() != 2
        || f.charge_number.iter().any(|&v| v != 0)
        || f.charge_graph.is_some()
        || !p.pathway_weight.is_empty()
    {
        return Err(q::DeclaredError::InvalidInput(
            "pure endpoints require an uncharged binary without pathway weights".into(),
        ));
    }
    let terms = indices(&f.sigma_term_component, i);
    let sites = indices(&f.site_component, i);
    let edges: Vec<_> = sites
        .iter()
        .flat_map(|a| sites.iter().map(move |b| a * p.site_count() + b))
        .collect();
    let slot = |k: i32| {
        edges
            .iter()
            .position(|&j| j == k as usize)
            .map(|j| j as i32)
    };
    let mut rules = vec![];
    for mut rule in f.association_thermal_rule.iter().copied() {
        let Some(edge) = slot(rule.edge) else {
            continue;
        };
        let local = |k| {
            slot(k).ok_or_else(|| {
                q::DeclaredError::InvalidInput(
                    "association rule needs a different component".into(),
                )
            })
        };
        rule.edge = edge;
        rule.mirror = local(rule.mirror)?;
        rule.first_self = local(rule.first_self)?;
        if rule.kind == AssociationRuleKind::Induced {
            rule.volume_source = local(rule.volume_source)?;
        } else {
            rule.second_self = local(rule.second_self)?;
        }
        rules.push(rule);
    }
    let mut slots = vec![];
    for &[kind, k, law] in &f.temperature_law_slot {
        let local = if kind <= TemperatureLaw::Lij as i32 {
            (k as usize == i * 3).then_some(0)
        } else {
            slot(k)
        };
        if let Some(j) = local {
            slots.push([kind, j, law]);
        }
    }
    // Only laws still referenced by a self edge or its combining rule survive.
    let mut laws = vec![];
    for k in slots.iter_mut().map(|s| &mut s[2]).chain(
        rules
            .iter_mut()
            .flat_map(|r| [&mut r.volume_correction, &mut r.energy_correction]),
    ) {
        if *k >= 0 {
            let old = *k as usize;
            *k = laws.iter().position(|&j| j == old).unwrap_or_else(|| {
                laws.push(old);
                laws.len() - 1
            }) as i32;
        }
    }
    let mut powers = vec![];
    let mut owners = vec![];
    for (j, &law) in laws.iter().enumerate() {
        let terms = indices(&f.temperature_law_term_law, law);
        owners.extend(std::iter::repeat_n(j as i32, terms.len()));
        powers.extend(terms);
    }
    let groups = f.groups.as_ref().map(|g| {
        let mut rows = vec![];
        let mut remap = BTreeMap::new();
        for (j, r) in g.rows.iter().enumerate().filter(|(_, r)| r.component == i) {
            remap.insert(j, rows.len());
            rows.push(epcsaft_core::parameters::SegmentRow { component: 0, ..*r });
        }
        let bonds = g
            .bonds
            .iter()
            .filter_map(|b| {
                Some(epcsaft_core::parameters::SegmentBond {
                    first: *remap.get(&b.first)?,
                    second: *remap.get(&b.second)?,
                    count: b.count,
                })
            })
            .collect();
        Arc::new(SegmentGroups {
            rows,
            bonds,
            phi: selected(&g.phi, &[i]),
            site_rows: sites.iter().map(|&s| remap[&g.site_rows[s]]).collect(),
            ..Default::default()
        })
    });
    let fixed = FixedParameters {
        charge_number: vec![0],
        ideal_gas: f.ideal_gas,
        groups,
        relative_permittivity: selected(&f.relative_permittivity, &[i]),
        solvation_factor: selected(&f.solvation_factor, &[i]),
        permittivity_reference_temperature_k: selected(
            &f.permittivity_reference_temperature_k,
            &[i],
        ),
        dipole_scaling_dipole_unit2: selected(&f.dipole_scaling_dipole_unit2, &[i]),
        polarizability_scaling_angstrom3: selected(&f.polarizability_scaling_angstrom3, &[i]),
        correlation_integral_parameter: selected(&f.correlation_integral_parameter, &[i]),
        molar_mass_kg_per_mol: selected(&f.molar_mass_kg_per_mol, &[i]),
        sigma_term_component: vec![0; terms.len()],
        sigma_term_exponent: selected(&f.sigma_term_exponent, &terms),
        sigma_term_amplitude_identity: selected(&f.sigma_term_amplitude_identity, &terms),
        k_ij_reference_temperature_k: selected(&f.k_ij_reference_temperature_k, &[i * 3]),
        polar_family: f.polar_family,
        dipole_chain_policy: f.dipole_chain_policy,
        dipole_count: selected(&f.dipole_count, &[i]),
        quadrupole_count: selected(&f.quadrupole_count, &[i]),
        site_component: vec![0; sites.len()],
        site_ids: selected(&f.site_ids, &sites),
        site_multiplicity: selected(&f.site_multiplicity, &sites),
        site_pathway: selected(&f.site_pathway, &sites),
        site_correction: selected(&f.site_correction, &sites),
        association_active: selected(&f.association_active, &edges),
        association_volume_scale: f.association_volume_scale,
        association_thermal_rule: rules,
        temperature_law_slot: slots,
        temperature_law_reference_k: selected(&f.temperature_law_reference_k, &laws),
        temperature_law_term_law: owners,
        temperature_law_term_power: selected(&f.temperature_law_term_power, &powers),
        temperature_law_coefficient_identity: selected(
            &f.temperature_law_coefficient_identity,
            &powers,
        ),
        ..Default::default()
    };
    let pure = Parameters {
        fixed: Arc::new(fixed),
        packing_diameter_angstrom: selected(&p.packing_diameter_angstrom, &[i]),
        screening_diameter_angstrom: selected(&p.screening_diameter_angstrom, &[i]),
        charging_diameter_angstrom: selected(&p.charging_diameter_angstrom, &[i]),
        ion_suppression_coefficient: selected(&p.ion_suppression_coefficient, &[i]),
        dielectric_volume_m3_per_mol: selected(&p.dielectric_volume_m3_per_mol, &[i]),
        dielectric_temperature_k: selected(&p.dielectric_temperature_k, &[i]),
        segment_count: selected(&p.segment_count, &[i]),
        sigma_constant: selected(&p.sigma_constant, &[i]),
        dispersion_energy_over_k: selected(&p.dispersion_energy_over_k, &[i]),
        k_ij: selected(&p.k_ij, &[i * 3]),
        l_ij: selected(&p.l_ij, &[i * 3]),
        k_ij_reciprocal_temperature_slope: selected(&p.k_ij_reciprocal_temperature_slope, &[i * 3]),
        sigma_term_amplitude: selected(&p.sigma_term_amplitude, &terms),
        dipole_moment_dipole_unit: selected(&p.dipole_moment_dipole_unit, &[i]),
        quadrupole_moment_dipole_unit_angstrom: selected(
            &p.quadrupole_moment_dipole_unit_angstrom,
            &[i],
        ),
        association_energy_over_k: selected(&p.association_energy_over_k, &edges),
        association_volume: selected(&p.association_volume, &edges),
        temperature_law_coefficient: selected(&p.temperature_law_coefficient, &powers),
        ..Default::default()
    };
    props::HelmholtzModel::with_options(pure, vec![], None, m.solver_options().clone())
        .map_err(|e| q::DeclaredError::InvalidInput(format!("pure endpoint {i}: {e:?}")))
}
fn kind(v: &Any<'_>) -> PyResult<q::PhaseKind> {
    if let Ok(name) = v.extract::<&str>() {
        match name.to_ascii_lowercase().as_str() {
            "liquid" => Ok(q::PhaseKind::Liquid),
            "vapor" => Ok(q::PhaseKind::Vapor),
            _ => Err(ParameterError::new_err("expected liquid or vapor")),
        }
    } else {
        Ok(v.extract::<Arg<q::PhaseKind>>()?.0)
    }
}
pub(super) fn seed(s: &Any<'_>) -> PyResult<eq::DiagramSeed> {
    Ok(eq::DiagramSeed {
        temperature: get!(s, temperature),
        pressure: get!(s, pressure),
        phases: get!(s, phases, Vec<Any>)
            .iter()
            .map(|v| {
                Ok(eq::PhaseSeed {
                    kind: kind(&v.getattr("kind")?)?,
                    composition: get!(v, composition),
                    density: get!(v, density),
                })
            })
            .collect::<PyResult<_>>()?,
    })
}
fn critical_seed(s: &Any<'_>) -> PyResult<eq::CriticalSeed> {
    Ok(eq::CriticalSeed {
        state: seed(&s.getattr("state")?)?,
        mode: get!(s, mode),
    })
}
impl View for eq::PhaseSeed {
    fn view(&self, py: Python<'_>) -> Output {
        output!(
            py,
            PhaseSeed,
            kind = self.kind.view(py)?,
            composition = &self.composition,
            density = self.density
        )
    }
}
impl View for eq::DiagramSeed {
    fn view(&self, py: Python<'_>) -> Output {
        output!(
            py,
            DiagramSeed,
            temperature = self.temperature,
            pressure = self.pressure,
            phases = self.phases.view(py)?
        )
    }
}
impl View for eq::AdjacentTemperature {
    fn view(&self, py: Python<'_>) -> Output {
        output!(
            py,
            AdjacentTemperature,
            kelvin = self.kelvin,
            error = self.error
        )
    }
}

fn line_options(
    py: Python<'_>,
    options: Option<&Any<'_>>,
    n: usize,
    default_axis: Coordinate,
) -> PyResult<(eq::LineOptions, q::EquilibriumWorkLimits)> {
    let default;
    let o = if let Some(o) = options {
        o
    } else {
        default = class(py, "LineOptions")?.call0()?;
        &default
    };
    let a = o.getattr("arc")?;
    let mut arc = arc_options(&a, default_axis)?;
    arc.straddle = false;
    if let Some((k, v)) = get!(o, target, Option<(String, f64)>) {
        arc.target = Some((axis(&k)?, v));
    }
    let monitor = if o.getattr("monitor")?.is_none() {
        monitor(&a, n)?
    } else {
        monitor(o, n)?
    };
    let l = get!(o, work_limits, Option<Any>).or(get!(a, work_limits, Option<Any>));
    Ok((
        eq::LineOptions {
            arc,
            monitor,
            floor: get!(o, floor),
        },
        work_limits(l.as_ref())?,
    ))
}
fn diagram_options(
    py: Python<'_>,
    options: Option<&Any<'_>>,
    n: usize,
) -> PyResult<(eq::DiagramOptions, q::EquilibriumWorkLimits)> {
    let default;
    let o = if let Some(o) = options {
        o
    } else {
        default = class(py, "DiagramOptions")?.call0()?;
        &default
    };
    let (line, mut l) = line_options(py, Some(&o.getattr("line")?), n, Coordinate::Lever(0))?;
    if let Some(v) = get!(o, work_limits, Option<Any>) {
        l = work_limits(Some(&v))?;
    }
    Ok((
        eq::DiagramOptions {
            line,
            feeds: get!(o, feeds),
            seeds: get!(o, seeds, Vec<Any>)
                .iter()
                .map(seed)
                .collect::<PyResult<_>>()?,
            discovery: stability::read(get!(o, discovery, Option<Any>).as_ref(), n)?,
            max_searches: get!(o, max_searches),
            max_branches: get!(o, max_branches),
        },
        l,
    ))
}
pub(super) fn fixed(T: Option<f64>, P: Option<f64>, allow_neither: bool) -> PyResult<FixedSection> {
    match (T, P) {
        (Some(t), None) if t.is_finite() && t > 0. => Ok(FixedSection::Temperature(t)),
        (None, Some(p)) if p.is_finite() && p > 0. => Ok(FixedSection::Pressure(p)),
        (None, None) if allow_neither => Ok(FixedSection::Neither),
        _ => Err(ParameterError::new_err(
            "expected one positive finite T or P",
        )),
    }
}
#[pyfunction(signature=(model,seed,limits=None,component_ids=Vec::new()))]
fn mixture_critical_point(
    py: Python<'_>,
    model: &HelmholtzModel,
    seed: &Any<'_>,
    limits: Option<&Any<'_>>,
    component_ids: Vec<String>,
) -> Output {
    let s = critical_seed(seed)?;
    let l = work_limits(limits)?;
    let mut r = run(py, "mixture_critical_point", || {
        eq::mixture_critical_point(
            &mut PounceBackend,
            &model.inner,
            &s,
            &mut DriverLimits::new(&l),
        )
    })?;
    let problem = declaration(py, &r.compiled, r.state.as_ref(), None)?;
    // Stability requires exact parent identity, including species metadata.
    // Bind the unchanged critical coordinates to the public model declaration.
    if r.success {
        let public = compiled(&Model::eos(model, component_ids)?, problem.bind(py))?;
        if !solve::same_solved(&public, &r.compiled)
            || public.layout().columns() != r.compiled.layout().columns()
        {
            return Err(ParameterError::new_err("incompatible critical declaration"));
        }
        r.compiled = public;
    }
    let value = solve::wrap(py, r.clone(), Some(problem))?;
    let mut domains = Domains::new(model);
    domains.state(&r, None)?;
    if !domains.rows.is_empty() {
        value.setattr(py, "_domain_violations", domains.since(py, (0, 0))?)?;
    }
    domains.finish(py, value)
}
fn line(
    py: Python<'_>,
    model: &HelmholtzModel,
    name: &'static str,
    options: Option<&Any<'_>>,
    axis: Coordinate,
    body: impl FnOnce(&eq::LineOptions, &mut DriverLimits, &mut eq::SegmentResult) -> Native<()> + Send,
) -> Output {
    let (o, l) = line_options(
        py,
        options,
        model.inner.parameters().component_count(),
        axis,
    )?;
    let (out, work) = run(py, name, || {
        let mut w = DriverLimits::new(&l);
        let mut out = eq::SegmentResult::default();
        if let Err(e) = body(&o, &mut w, &mut out) {
            if matches!(e, q::DeclaredError::InvalidInput(_)) && out.path.states.is_empty() {
                return Err(e);
            }
            paths::stopped(&mut out, &w, e);
        }
        Ok((out, w.budget_spent()))
    })?;
    let mut domains = Domains::new(model);
    let value = paths::segment_view(py, out, work, None, &mut domains, true)?;
    domains.finish(py, value)
}
#[pyfunction(signature=(model,seed,*,options=None))]
fn critical_line(
    py: Python<'_>,
    model: &HelmholtzModel,
    seed: &Any<'_>,
    options: Option<&Any<'_>>,
) -> Output {
    let s = critical_seed(seed)?;
    line(
        py,
        model,
        "critical_line",
        options,
        Coordinate::Lever(0),
        |o, w, out| eq::critical_line(&mut PounceBackend, &model.inner, &s, o, w, out),
    )
}
#[pyfunction(signature=(model,seed,*,T=None,P=None,options=None))]
fn three_phase_line(
    py: Python<'_>,
    model: &HelmholtzModel,
    seed: &Any<'_>,
    T: Option<f64>,
    P: Option<f64>,
    options: Option<&Any<'_>>,
) -> Output {
    let s = self::seed(seed)?;
    let fixed = fixed(T, P, true)?;
    let axis = if T.is_some() {
        Coordinate::Pressure
    } else {
        Coordinate::Temperature
    };
    line(py, model, "three_phase_line", options, axis, |o, w, out| {
        eq::three_phase_line(&mut PounceBackend, &model.inner, &s, fixed, o, w, out)
    })
}
#[pyfunction(signature=(model,seed,*,options=None))]
fn azeotrope_line(
    py: Python<'_>,
    model: &HelmholtzModel,
    seed: &Any<'_>,
    options: Option<&Any<'_>>,
) -> Output {
    let s = self::seed(seed)?;
    line(
        py,
        model,
        "azeotrope_line",
        options,
        Coordinate::Temperature,
        |o, w, out| eq::azeotrope_line(&mut PounceBackend, &model.inner, &s, o, w, out),
    )
}
fn endpoint_view(py: Python<'_>, e: &eq::CriticalEndpoint, domains: &mut Domains<'_>) -> Output {
    let from = domains.mark();
    domains.state(&e.result, None)?;
    output!(
        py,
        CriticalEndpointResult,
        // The critical condition and spectator pin need three free coordinates.
        result = solve::wrap(py, e.result.clone(), None)?,
        pair = e.pair.view(py)?,
        spectator = e.spectator.view(py)?,
        adjacent = e.adjacent.view(py)?,
        side = e.side.view(py)?,
        domain_violations = domains.since(py, from)?
    )
}
#[pyfunction(signature=(model,seed,pair,*,adjacent=Vec::new(),floor=None,limits=None))]
fn critical_endpoint(
    py: Python<'_>,
    model: &HelmholtzModel,
    seed: &Any<'_>,
    pair: [Any<'_>; 2],
    adjacent: Vec<Any<'_>>,
    floor: Option<f64>,
    limits: Option<&Any<'_>>,
) -> Output {
    let s = critical_seed(seed)?;
    let l = work_limits(limits)?;
    let pair = [kind(&pair[0])?, kind(&pair[1])?];
    let adjacent = adjacent
        .iter()
        .map(|v| {
            Ok(eq::AdjacentTemperature {
                kelvin: get!(v, kelvin),
                error: get!(v, error),
            })
        })
        .collect::<PyResult<Vec<_>>>()?;
    let floor = match floor {
        Some(v) => v,
        None => class(py, "LineOptions")?
            .call0()?
            .getattr("floor")?
            .extract()?,
    };
    let e = run(py, "critical_endpoint", || {
        eq::critical_endpoint(
            &mut PounceBackend,
            &model.inner,
            &s,
            pair,
            &adjacent,
            floor,
            &mut DriverLimits::new(&l),
        )
    })?;
    let mut domains = Domains::new(model);
    let value = endpoint_view(py, &e, &mut domains)?;
    domains.finish(py, value)
}

fn result_view<T>(
    r: Native<T>,
    wrap: impl FnOnce(T) -> Output,
) -> PyResult<(Option<Object>, Option<String>)> {
    match r {
        Ok(v) => Ok((Some(wrap(v)?), None)),
        Err(e) => Ok((None, Some(format!("{e:?}")))),
    }
}
fn state(
    py: Python<'_>,
    r: &driver::EquilibriumResult,
    domains: &mut Domains<'_>,
    pure: Option<usize>,
) -> Output {
    domains.state(r, pure)?;
    wrap_state(py, r, None)
}
fn discovery(py: Python<'_>, d: st::DiscoveryResult, domains: &mut Domains<'_>) -> Output {
    let candidate = d
        .candidate
        .as_ref()
        .map(|r| state(py, r, domains, None))
        .transpose()?;
    let declarations = d
        .declarations
        .iter()
        .map(|r| state(py, r, domains, None))
        .collect::<PyResult<Vec<_>>>()?;
    let rounds = d
        .rounds
        .into_iter()
        .map(stability::StabilityReport::from)
        .collect::<Vec<_>>();
    output!(
        py,
        DiagramDiscovery,
        candidate = candidate,
        declarations = declarations,
        declaration_roles = d.declaration_roles,
        failures = d.failures,
        unsearched = d.unsearched,
        descent_after_split = d.descent_after_split,
        declaration_attempt_coordinates = d.declaration_attempt_coordinates,
        rounds = rounds,
        outer_points = d.outer_points.view(py)?,
        final_round = d.final_round,
        vanished_rounds = d.vanished_rounds,
        termination = format!("{:?}", d.termination),
        message = d.message,
        declaration_invocations = d.declaration_invocations,
        trial_invocations = d.trial_invocations
    )
}
fn diagram_view(py: Python<'_>, d: eq::PhaseDiagram, domains: &mut Domains<'_>) -> Output {
    let from = domains.mark();
    let pure = d
        .pure
        .into_iter()
        .map(|(i, r, w)| {
            let (result, failure) = result_view(r, |s| {
                output!(
                    py,
                    PureDiagramPoint,
                    central = state(py, &s.central, domains, Some(i))?,
                    temperature = s.temperature,
                    pressure = s.pressure,
                    liquid_density = s.liquid_density,
                    vapor_density = s.vapor_density,
                    gradient = s.gradient,
                    hessian = s.hessian,
                    tangent_condition = s.tangent_condition,
                    backward_error = s.backward_error
                )
            })?;
            output!(
                py,
                PureAttempt,
                component = i,
                result = result,
                failure = failure,
                work = w.view(py)?
            )
        })
        .collect::<PyResult<Vec<_>>>()?;
    let searches = d
        .searches
        .into_iter()
        .map(|a| {
            let (result, failure) = result_view(a.result, |d| discovery(py, d, domains))?;
            output!(
                py,
                DiagramSearch,
                feed = a.feed,
                result = result,
                failure = failure,
                work = a.work.view(py)?
            )
        })
        .collect::<PyResult<Vec<_>>>()?;
    let branches = d
        .branches
        .into_iter()
        .map(|b| {
            let trace = paths::segment_view(py, b.trace, b.work, None, domains, true)?;
            output!(
                py,
                DiagramBranch,
                seed = b.seed.view(py)?,
                sign = b.sign,
                trace = trace,
                duplicate_of = b.duplicate_of,
                incident = b.incident,
                work = b.work.view(py)?
            )
        })
        .collect::<PyResult<Vec<_>>>()?;
    let points = d
        .points
        .into_iter()
        .map(|a| {
            let (result, failure) = result_view(a.result, |r| state(py, &r, domains, None))?;
            output!(
                py,
                DiagramPoint,
                kind = a.kind.view(py)?,
                seed = a.seed.view(py)?,
                result = result,
                failure = failure,
                work = a.work.view(py)?
            )
        })
        .collect::<PyResult<Vec<_>>>()?;
    output!(
        py,
        PhaseDiagramResult,
        pure = pure,
        searches = searches,
        branches = branches,
        points = points,
        failures = d.failures.view(py)?,
        exhausted = d.exhausted.view(py)?,
        work = d.work.view(py)?,
        domain_violations = domains.since(py, from)?
    )
}
fn diagram(
    py: Python<'_>,
    model: &HelmholtzModel,
    options: Option<&Any<'_>>,
    fixed: FixedSection,
) -> Output {
    let ternary = matches!(fixed, FixedSection::Both(..));
    let name = if ternary {
        "ternary_phase_diagram"
    } else {
        "binary_phase_diagram"
    };
    let (o, l) = diagram_options(py, options, model.inner.parameters().component_count())?;
    let d = run(py, name, || {
        let mut w = DriverLimits::new(&l);
        let mut out = eq::PhaseDiagram::default();
        let m = &model.inner;
        let r = if let FixedSection::Both(t, p) = fixed {
            eq::ternary_phase_diagram(&mut PounceBackend, m, t, p, &o, &mut w, &mut out)
        } else {
            let pure = [pure_model(m, 0)?, pure_model(m, 1)?];
            eq::binary_phase_diagram(
                &mut PounceBackend,
                m,
                [&pure[0], &pure[1]],
                fixed,
                &o,
                &mut w,
                &mut out,
            )
        };
        if let Err(e) = r {
            if out.pure.is_empty()
                && out.branches.is_empty()
                && out.searches.is_empty()
                && out.points.is_empty()
            {
                return Err(e);
            }
            out.failures.push(e);
        }
        Ok(out)
    })?;
    let mut domains = Domains::new(model);
    let value = diagram_view(py, d, &mut domains)?;
    domains.finish(py, value)
}
#[pyfunction(signature=(model,*,T=None,P=None,options=None))]
fn binary_phase_diagram(
    py: Python<'_>,
    model: &HelmholtzModel,
    T: Option<f64>,
    P: Option<f64>,
    options: Option<&Any<'_>>,
) -> Output {
    diagram(py, model, options, fixed(T, P, false)?)
}
#[pyfunction(signature=(model,*,T,P,options=None))]
fn ternary_phase_diagram(
    py: Python<'_>,
    model: &HelmholtzModel,
    T: f64,
    P: f64,
    options: Option<&Any<'_>>,
) -> Output {
    diagram(py, model, options, FixedSection::Both(T, P))
}
impl View for eq::Node {
    fn view(&self, py: Python<'_>) -> Output {
        use eq::Node::{Endpoint, Loop, Pure, ThreePhase, Unlocated};
        let (kind, i, col) = match *self {
            Pure(i) => ("Pure", Some(i), None),
            Endpoint(i) => ("Endpoint", Some(i), None),
            ThreePhase(i) => ("ThreePhase", Some(i), None),
            Loop(i) => ("Loop", Some(i), None),
            eq::Node::Bound(c) => ("Bound", None, Some(c)),
            Unlocated => ("Unlocated", None, None),
        };
        output!(
            py,
            DiagramNode,
            kind = kind,
            index = i,
            coordinate = col.view(py)?
        )
    }
}
impl View for eq::Edge {
    fn view(&self, py: Python<'_>) -> Output {
        let (kind, pair) = match self.connection {
            eq::Connection::ThreePhase => ("ThreePhase", None),
            eq::Connection::Critical(pair) => ("Critical", Some(pair)),
        };
        output!(
            py,
            DiagramEdge,
            source = self.from.view(py)?,
            to = self.to.view(py)?,
            connection = kind,
            pair = pair.view(py)?,
            trace = self.trace
        )
    }
}
fn global_view(py: Python<'_>, d: eq::GlobalDiagram, domains: &mut Domains<'_>) -> Output {
    let c = d.classification();
    let classification = output!(
        py,
        Classification,
        compatible = c.compatible.view(py)?,
        unique = c.unique.view(py)?,
        undetermined = c.undetermined
    )?;
    let graph = output!(
        py,
        Connectivity,
        edges = d.graph.edges.view(py)?,
        sides = d.graph.sides.view(py)?,
        exhausted = d.graph.exhausted.view(py)?
    )?;
    let mut pure = vec![];
    let mut errors = vec![];
    for (i, r) in d.pure.into_iter().enumerate() {
        let (result, failure) = result_view(r, |v| state(py, &v, domains, Some(i)))?;
        pure.push(result);
        errors.push(failure);
    }
    let lifts = d
        .lifts
        .into_iter()
        .map(|(i, x, r)| {
            let (result, failure) = result_view(r, |v| state(py, &v, domains, None))?;
            output!(
                py,
                CriticalLift,
                component = i,
                fraction = x,
                result = result,
                failure = failure
            )
        })
        .collect::<PyResult<Vec<_>>>()?;
    let sections = d
        .sections
        .into_iter()
        .map(|s| diagram_view(py, s, domains))
        .collect::<PyResult<Vec<_>>>()?;
    let lines = d
        .lines
        .into_iter()
        .map(|line| {
            let mut work = driver::Work::default();
            for a in &line.path.arc.log {
                work.attempts += a.work.attempts;
                work.iterations += a.work.iterations;
                work.evaluations += a.work.evaluations;
                work.hessian_calls += a.work.hessian_calls;
            }
            paths::segment_view(py, line, work, None, domains, true)
        })
        .collect::<PyResult<Vec<_>>>()?;
    let endpoints = d
        .endpoints
        .iter()
        .map(|e| endpoint_view(py, e, domains))
        .collect::<PyResult<Vec<_>>>()?;
    output!(
        py,
        GlobalDiagramResult,
        pure = pure,
        pure_failures = errors,
        lifts = lifts,
        pure_connections = d.pure_connections.view(py)?,
        endpoint_nodes = d.endpoint_nodes,
        sections = sections,
        lines = lines,
        endpoints = endpoints,
        graph = graph,
        classification = classification,
        failures = d.failures.view(py)?,
        exhausted = d.graph.exhausted.view(py)?,
        work = d.work.view(py)?,
        domain_violations = domains.since(py, (0, 0))?
    )
}
#[pyfunction(signature=(model,*,temperatures=Vec::new(),options=None))]
fn global_phase_diagram(
    py: Python<'_>,
    model: &HelmholtzModel,
    temperatures: Vec<f64>,
    options: Option<&Any<'_>>,
) -> Output {
    let (o, l) = diagram_options(py, options, model.inner.parameters().component_count())?;
    let d = run(py, "global_phase_diagram", || {
        let m = &model.inner;
        let pure = [pure_model(m, 0)?, pure_model(m, 1)?];
        let mut out = eq::GlobalDiagram::default();
        if let Err(e) = eq::global_phase_diagram(
            &mut PounceBackend,
            m,
            [&pure[0], &pure[1]],
            &temperatures,
            &o,
            &mut DriverLimits::new(&l),
            &mut out,
        ) {
            if out.pure.is_empty() {
                return Err(e);
            }
            out.failures.push(e);
        }
        Ok(out)
    })?;
    let mut domains = Domains::new(model);
    let value = global_view(py, d, &mut domains)?;
    domains.finish(py, value)
}
pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    special(m)?;
    sides(m)?;
    enumeration(
        m,
        "PhaseDiagramType",
        "TypeI TypeII TypeIII TypeIV TypeV TypeVI",
    )?;
    functions!(
        m,
        mixture_critical_point,
        critical_line,
        three_phase_line,
        azeotrope_line,
        critical_endpoint,
        binary_phase_diagram,
        ternary_phase_diagram,
        global_phase_diagram
    );
    Ok(())
}
