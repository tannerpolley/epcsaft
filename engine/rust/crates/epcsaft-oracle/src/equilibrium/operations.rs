use super::{
    cases::{Fixture, phase},
    report::debug,
};
use crate::{compare::Expected, stage2::rows::Rows};
use epcsaft_core::numerical_policy as policy;
use epcsaft_eq::{
    boundary::boundary_start,
    boundary_event::BoundaryStatus,
    characteristic::*,
    compile::*,
    continuation::continue_equilibrium,
    declared::{DeclaredProblem, DeclaredTopology},
    driver::*,
    layout::{Condition, Coordinate, EnvelopeCoordinate},
    loading::*,
    math::{JacobiControls, Matrix},
    nlp::PounceBackend,
    problem::{AffineLoading, DeclaredError, Intensive, PhaseKind, SolvedStateObservableKind as K},
    pure_saturation::*,
    sensitivity::*,
    solid_lcp::*,
    spinodal::*,
    stability::*,
    superancillary::build_superancillary,
};
use epcsaft_props::{HelmholtzModel, actions::PropertyObservable};
type Result<T> = std::result::Result<T, String>;

pub(super) fn evaluate(id: &str, op: &str, name: &str, x: f64, f: Fixture) -> Vec<Expected> {
    let mut a = Rows(id, vec![]);
    if let Err(e) = run(&mut a, op, name, x, f) {
        a.chunks("rust_error", &e);
    }
    a.1
}

fn run(a: &mut Rows<'_>, op: &str, name: &str, x: f64, mut f: Fixture) -> Result<()> {
    if name == "lcp" {
        return lcp(a, x);
    }
    let m = f.model.build_model().map_err(debug)?;
    let b = &mut PounceBackend;
    let w = &mut DriverLimits::default();
    match name {
        "saturation" | "pure_record" | "superancillary" => return saturation(a, name, x, &m),
        "zeno" => return zeno(a, &m, x),
        "caloric" => {
            f.inputs.specification.pressure = Intensive::Fixed(
                m.state(
                    x,
                    super::replay::CALORIC_DENSITY,
                    &f.inputs.feed.values,
                    false,
                    epcsaft_props::PartialHeatCapacities::Omit,
                )
                .map_err(debug)?
                .pressure,
            )
        }
        "tie" => {
            let mut t = f.inputs.solids[0].clone();
            t.dissolution.name.push_str(".tie");
            f.inputs.solids.push(t)
        }
        _ => {}
    }
    let condition = match name {
        "critical" => Some(Condition::Critical {
            density_guess: 6000.,
            mode_guess: vec![],
        }),
        "spinodal" => Some(Condition::Spinodal {
            density_guess: 4000.,
            mode_guess: vec![],
            density_nodes: (0..=80)
                .map(|i| 100. * 200_f64.powf(i as f64 / 80.))
                .collect(),
        }),
        "envelope" => Some(Condition::Envelope {
            coordinate: EnvelopeCoordinate::LogTemperature,
            target: x.ln(),
        }),
        _ => None,
    };
    let model = CompiledModel::Helmholtz(m.clone());
    let topology =
        DeclaredTopology::new(f.phases[0].clone(), f.phases[1..].to_vec()).map_err(debug)?;
    let compiled = if let Some(condition) = &condition {
        compile_special(&model, &topology, &f.inputs, condition)
    } else {
        DeclaredProblem::new(topology, f.inputs.clone()).and_then(|p| compile_declared(&model, &p))
    };
    if op == "compile" || (op == "stoichiometry" && !matches!(name, "tie" | "donors")) {
        a.tag("accepted", compiled.is_ok() as usize);
        return match compiled {
            Ok(c) => a.layout(&c, op == "stoichiometry"),
            Err(e) => {
                // The native oracle emits exception.what(), without the Rust enum wrapper.
                match e {
                    DeclaredError::InvalidInput(detail) => a.chunks("refusal", &detail),
                    other => a.chunks("refusal", &debug(other)),
                }
                Ok(())
            }
        };
    }
    let c = compiled.map_err(debug)?;
    if name == "envelope" {
        return envelope(a, &c);
    }
    let mut r = if matches!(name, "critical" | "spinodal" | "loading") {
        let start = boundary_start(&c).map_err(debug)?;
        continue_compiled(&c, &start, b, w).map_err(debug)?
    } else {
        solve_compiled(&c).map_err(debug)?
    };
    match name {
        "donors" => {
            let o = StabilityOptions {
                trials: Some(vec![phase("mixed", PhaseKind::Vapor, vec![0, 1])]),
                ..Default::default()
            };
            a.trials(&stability_test(b, &c, &r, &o, w).map_err(debug)?);
        }
        "binary" => {
            let mut z = stability_measure(b, &c, &r, &Default::default(), w).map_err(debug)?;
            // At the parent composition a whole parent phase can be
            // withdrawn. The optional donor search otherwise runs only
            // for a negative TPD, whose sign is unresolved here.
            for t in &mut z.report.trials {
                if !t.resolved_descent
                    && t.composition == c.feed_composition()
                    && t.present_phase_comparisons.iter().any(|d| {
                        d.composition_max_distance.max(d.volume_log_distance)
                            <= policy::PHASE_COINCIDENCE_DISTANCE.value
                    })
                    && t.quantities["tpd_over_rt"].abs()
                        <= t.quantities["numerical_plane_value_error_over_rt"]
                {
                    t.quantities
                        .entry("donor_capacity_mol".into())
                        .or_insert(c.feed_total());
                }
            }
            a.tag("available", z.available as usize);
            a.chunks("cause", &z.cause);
            a.add("minimum", 0, "1", z.value, "no_minimum");
            a.add("uncertainty", 0, "1", z.uncertainty, "no_estimate");
            a.trials(&z.report);
            let d = discover_phases(
                b,
                &m,
                &f.inputs,
                &Default::default(),
                &mut DriverLimits::default(),
            )
            .map_err(debug)?;
            if let Some(s) = &d.candidate {
                a.state("discovery.", s)
            }
            let termination = match d.termination {
                DiscoveryTermination::AdmittedSplit => "admitted_two_phase",
                DiscoveryTermination::NoAdmittedSplit => "no_admitted_split",
                DiscoveryTermination::Constrained => "constrained",
                DiscoveryTermination::Incomplete => "incomplete",
            };
            a.chunks("termination", termination);
            a.tag("rounds", d.rounds.len());
        }
        "critical" | "spinodal" => mode(a, &mut r)?,
        "loading" => loading(a, &c, &r)?,
        "caloric" => caloric(a, &r)?,
        "boundary" => boundary(a, &r)?,
        "v9" | "v10" => callback(a, &f, &r)?,
        _ => a.state(
            if op == "stoichiometry" {
                "assemblage."
            } else {
                ""
            },
            &r,
        ),
    }
    Ok(())
}
fn qualified(r: &EquilibriumResult) -> QualifiedState<'_> {
    let mut s = QualifiedState::new(&r.compiled, r.coordinates());
    s.active_solids = r.active_solids.clone();
    s.classified_residual_norm = r.residual_norm;
    s.raw_residual_norm = r.raw_residuals.iter().map(|x| x.abs()).fold(0., f64::max);
    s.ties = r.tie_groups().to_vec();
    if let Some(t) = &r.solid_candidate {
        s.weak_solids = t.weak.iter().map(|w| w.solid).collect()
    }
    s
}

fn caloric(a: &mut Rows<'_>, r: &EquilibriumResult) -> Result<()> {
    a.state("", r);
    if !r.success {
        return Ok(());
    }
    let s = qualified(r);
    let d = SolvedStateActionDirection {
        temperature_k: 1.,
        feed_amounts_mol: vec![0.; 2],
        ..Default::default()
    };
    let mut os = [
        K::PhaseMolarDensity,
        K::PhaseProperty,
        K::EquilibriumIsobaricHeatCapacity,
    ]
    .map(SolvedStateObservable::new);
    os[1].property = Some(PropertyObservable::TotalEnthalpy);
    let first =
        solved_state_first_actions(&s, &os, std::slice::from_ref(&d), &mut Default::default())
            .map_err(debug)?;
    a.batch("first", &first[0]);
    a.batch(
        "second",
        &solved_state_actions(&s, &os[..2], &[d.clone(), d]).map_err(debug)?,
    );
    // For this fixture (∂Cp/∂T)P and (∂²H/∂T²)P are the same action.
    // Missing replay evidence leaves the original strict comparison intact.
    if let Ok((value, scale)) = super::replay::caloric(r) {
        for row in &mut a.1 {
            if matches!(
                row.candidate.key.observable.as_str(),
                "first.2.action" | "second.1.action"
            ) {
                row.set_wider_replay(value, scale);
            }
        }
    }
    let e = match equilibrium_numerical_estimates(&s) {
        Ok(e) => e,
        Err(status) => {
            a.chunks(
                "estimate_cause",
                epcsaft_eq::problem::solved_state_status_name(status),
            );
            return Ok(());
        }
    };
    a.tag("rank", e.coordinates.factor.rank);
    a.tag("dimension", e.jacobian.cols());
    a.chunks("estimate_cause", "");
    a.add(
        "condition",
        0,
        "1",
        e.coordinates.factor.condition,
        "unavailable",
    );
    a.val("backward_error", e.coordinates.solve.backward_error, "1");
    a.vector("floor", &e.row_floor, "1");
    // Project log density through all independent coordinates, including
    // the composition dependence of the packing coefficient.
    let at = r.state.as_ref().unwrap();
    let v = at.phases[0].volume;
    let mut projection = Matrix::from_fn(1, s.point.len(), |_, _| 0.);
    let mut path = [s.point.to_vec(), vec![0.; s.point.len()]];
    let controls = vec![0.; epcsaft_eq::rows::control_width(s.system)];
    for j in 0..s.point.len() {
        path[1][j] = 1.;
        let series =
            epcsaft_eq::rows::evaluate_row_series(s.system, at, &path, &controls).map_err(debug)?;
        if let Some((_, e)) = series.unavailable {
            return Err(debug(e));
        }
        projection[(0, j)] = -series.phase[1][0][1] / v;
        path[1][j] = 0.;
    }
    let error = project_numerical_estimate(&e, &projection).map_err(debug)?;
    a.val(
        "rho_error.0",
        (error.radius[0] + f64::EPSILON).exp_m1() / v,
        "mol_per_m3",
    );
    Ok(())
}
fn boundary(a: &mut Rows<'_>, r: &EquilibriumResult) -> Result<()> {
    let mut os = [K::PhaseMolarDensity, K::PhaseAmount].map(SolvedStateObservable::new);
    os[1].phase = 1;
    let d = SolvedStateActionDirection {
        pressure_pa: -1.,
        feed_amounts_mol: vec![0.; 2],
        ..Default::default()
    };
    let z = boundary_actions(&qualified(r), 1, &os, &d).map_err(debug)?;
    a.tag(
        "status",
        match z.status {
            BoundaryStatus::Transverse => 3,
            BoundaryStatus::GrazingEvent => 4,
            BoundaryStatus::InconsistentEventSide => 5,
            BoundaryStatus::SimultaneousEvents => 6,
            _ => 9,
        },
    );
    a.chunks(
        "cause",
        if z.status == BoundaryStatus::Transverse {
            ""
        } else {
            "unavailable"
        },
    );
    // The API returns slopes per Pa. The wire uses arclength in the
    // released TP chart, excluding a shadow phase and all dual variables.
    let mut input = r.compiled.inputs().clone();
    let pressure = r.state.as_ref().ok_or("no boundary state")?.pressure;
    input.specification.pressure = Intensive::Fixed(pressure);
    let mut phases = r.compiled.phases().to_vec();
    phases[1].amount = epcsaft_eq::problem::AmountKind::Free;
    let topology = DeclaredTopology::new(phases.remove(0), phases).map_err(debug)?;
    let released = compile_declared(
        r.compiled.model(),
        &DeclaredProblem::new(topology, input).map_err(debug)?,
    )
    .map_err(debug)?;
    for (k, side) in [("before", z.before), ("after", z.after)] {
        if let Some(mut s) = side {
            let mut length = pressure.recip();
            for (i, p) in released.layout().phases().iter().enumerate() {
                if i == 1 && s.shadow_distance.is_some() {
                    continue;
                }
                for j in p.composition.clone().chain(p.volume) {
                    length = length.hypot(s.tangent[j])
                }
                if let Some(j) = p.amount {
                    length = length.hypot(s.tangent[j] / released.feed_total())
                }
            }
            for row in &mut s.actions.results {
                row.action = row.action.map(|v| v / length)
            }
            a.batch(k, &s.actions)
        }
    }
    Ok(())
}
fn lcp(a: &mut Rows<'_>, h: f64) -> Result<()> {
    let z = solid_lcp(
        &[h, h],
        &Matrix::from_fn(2, 2, |_, _| 1.),
        LcpControls {
            pivot_tolerance: f64::EPSILON,
            action_backward_error: policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value,
            amount_tolerance: 0.,
            max_subsets: 4,
        },
    )
    .map_err(debug)?;
    a.tag(
        "complete",
        matches!(
            z.status,
            LcpStatus::Unique | LcpStatus::Multiple | LcpStatus::Grazing
        ) as usize,
    );
    a.tag("nonunique", (z.status == LcpStatus::Multiple) as usize);
    a.tag("branches", z.branches.len());
    a.tag("families", z.families.len());
    for (i, b) in z.branches.iter().enumerate() {
        a.indices(&format!("branch.{i}.entering"), &b.entering);
        a.vector(&format!("branch.{i}.amount"), &b.amount_slopes, "1");
        a.vector(&format!("branch.{i}.dual"), &b.dual_slopes, "1");
    }
    for (i, f) in z.families.iter().enumerate() {
        a.vector(&format!("totals.{i}"), &f.totals, "1")
    }
    Ok(())
}
fn saturation(a: &mut Rows<'_>, name: &str, t: f64, m: &HelmholtzModel) -> Result<()> {
    let b = &mut PounceBackend;
    let w = &mut DriverLimits::default();
    if name == "superancillary" {
        let s = match build_superancillary(b, m, 180., 220., None, w) {
            Ok(s) => s,
            Err(e) => {
                eprintln!("{}: {e:?}", a.0);
                a.add("stop", 0, "1", None, "build_refused");
                return Ok(());
            }
        };
        a.tag("stop", 0);
        a.val("T_min", 180., "K");
        a.val("T_max", 220., "K");
        for (k, t) in [("P_min", 180.), ("P_max", 220.)] {
            a.val(k, s.at_temperature(t).ok_or(k)?.pressure, "Pa")
        }
        let q = s.at_temperature(t);
        a.tag("cause", q.is_none() as usize);
        if let Some(q) = q {
            a.val("P", q.pressure, "Pa");
            a.val("rho_L", q.liquid_density, "mol_per_m3");
            a.val("rho_V", q.vapor_density, "mol_per_m3")
        }
        return Ok(());
    }
    let r = pure_saturation_pressure(b, m, t, w).map_err(debug)?;
    if name == "pure_record" {
        a.val("value", r.pressure, "Pa");
        a.add("gradient.0", 1, "Pa_per_K", Some(r.dp_dt()), "-");
        a.add("hessian.0", 2, "Pa_per_K2", Some(r.d2p_dt2()), "-");
    } else {
        a.tag("status", 0);
        a.val("P", r.pressure, "Pa");
        a.val("rho_L", r.liquid_density, "mol_per_m3");
        a.val("rho_V", r.vapor_density, "mol_per_m3");
        a.add("P_T", 1, "Pa_per_K", Some(r.dp_dt()), "no_slope");
        a.add("P_TT", 2, "Pa_per_K2", Some(r.d2p_dt2()), "no_curvature");
        let inv = pure_saturation_temperature(b, m, r.pressure, w).map_err(debug)?;
        a.tag("inverse_status", 0);
        a.val("inverse_T", inv.temperature, "K");
    }
    Ok(())
}
fn zeno(a: &mut Rows<'_>, m: &HelmholtzModel, t: f64) -> Result<()> {
    let z = trace_characteristic(
        m,
        &CharacteristicRequest {
            composition: vec![1.],
            scales: [300., 10000.],
            lower: [100., 0.],
            upper: [1150., 1000.],
            start: [t, 0.],
            end: [550., 0.],
            direction: [0., 1.],
            options: ContinuationOptions {
                initial_step: 0.025,
                minimum_step: 1e-6,
                max_steps: 100,
                max_retries_per_step: 12,
                ..Default::default()
            },
            ..Default::default()
        },
    )
    .map_err(debug)?;
    a.tag("stop", z.stop as usize);
    a.tag("cause", z.cause as usize);
    a.tag("points", z.points.len());
    for (i, p) in z.points.iter().enumerate() {
        a.val(&format!("point.{i}.T"), p.temperature, "K");
        a.val(&format!("point.{i}.rho"), p.molar_density, "mol_per_m3");
        a.val(&format!("point.{i}.P"), p.level.pressure, "Pa")
    }
    Ok(())
}
fn loading(a: &mut Rows<'_>, c: &CompiledSystem, r: &EquilibriumResult) -> Result<()> {
    if !r.success {
        a.state("", r);
        return Ok(());
    }
    let search = SaturationSearch {
        affine: AffineLoading {
            initial: vec![1., 0.],
            direction: vec![0., 1.],
            lower: 0.25,
            upper: 0.5,
            seed: 0.37,
            pressure_pa: r.state.as_ref().unwrap().pressure,
        },
        grid: vec![0.25, 0.3, 0.35, 0.4, 0.45, 0.5],
        loading_cap: None,
    };
    let z = search_loading(&mut PounceBackend, c, &search, &mut DriverLimits::default())
        .map_err(debug)?;
    a.tag("complete", z.complete as usize);
    a.tag("brackets", z.brackets.len());
    a.add("accepted", 0, "1", z.accepted.map(|v| v as f64), "no_root");
    for (i, e) in z.unresolved.iter().enumerate() {
        a.chunks(&format!("cause.{i}"), &debug(e))
    }
    if let Some(i) = z.accepted {
        let q = &z.candidates[i];
        a.state("", &q.state);
        a.val("loading", q.loading, "mol")
    }
    Ok(())
}
fn mode(a: &mut Rows<'_>, r: &mut EquilibriumResult) -> Result<()> {
    let c = &r.compiled;
    let s = r.state.as_ref().ok_or("no critical state")?;
    let p = &s.phases[0];
    let controls = JacobiControls {
        tolerance: f64::EPSILON,
        max_sweeps: policy::EQUILIBRIUM_MAX_ITERATIONS.value as usize,
    };
    let scan = if let Some(condition @ Condition::Spinodal { .. }) = c.condition() {
        Some(
            scan_spinodal_brackets(
                c.model().helmholtz().unwrap(),
                c.seed_temperature(),
                c.feed_composition(),
                condition.try_into().map_err(debug)?,
                None,
                controls,
            )
            .map_err(debug)?,
        )
    } else {
        None
    };
    // A spinodal is not a stable density root. Its endpoint is qualified by
    // the augmented system and the selected bracket, as in boundary::correct.
    if r.converged
        && r.topology_event == TopologyEvent::None
        && !matches!(
            r.failure,
            Some(epcsaft_eq::problem::DeclaredError::Budget(_))
        )
    {
        let n = s.point.len();
        let j = Matrix::new(
            n,
            n,
            epcsaft_eq::rows::jacobian_at(c, s, false).map_err(debug)?,
        )
        .map_err(debug)?;
        let evidence = admit_null_mode(c, s, &j, &r.raw_residuals, scan.clone()).map_err(debug)?;
        r.success = evidence.accepted(p.volume.recip());
    }
    a.state("", r);
    let spectrum = HelmholtzSpectrum::from_hessian(
        &p.derivative,
        &p.composition,
        c.feed_composition(),
        None,
        controls,
    )
    .map_err(debug)?;
    let start = c.layout().column(Coordinate::Mode(0)).ok_or("no mode")?;
    a.vector("mode", &s.point[start..start + c.rank()], "1");
    a.vector("spectrum", &spectrum.eigenvalues, "1");
    // The null mode and critical cubic are dimensionless defining zeros.
    if let Some(mode) =
        a.1.iter_mut()
            .find(|r| r.candidate.key.observable == "spectrum.0")
    {
        mode.natural_scale = Some(1.);
    }
    if let Some(scan) = scan {
        a.tag("brackets", scan.brackets.len());
    } else {
        a.val("cubic", *r.raw_residuals.last().ok_or("no cubic")?, "1");
        a.1.last_mut().unwrap().natural_scale = Some(1.);
    }
    Ok(())
}
fn envelope(a: &mut Rows<'_>, c: &CompiledSystem) -> Result<()> {
    let options = ContinuationOptions {
        initial_step: 0.1,
        minimum_step: 1e-6,
        max_steps: 3000,
        max_retries_per_step: 8,
        envelope_max_log_step: 0.2,
        envelope_straddle: 0.01,
    };
    let z = continue_equilibrium(
        &mut PounceBackend,
        c,
        c,
        &[],
        options,
        &mut DriverLimits::default(),
    )
    .map_err(debug)?;
    a.tag("success", z.success() as usize);
    a.tag("stop", z.stop as usize);
    if !z.success() {
        a.chunks("cause", &debug(&z.failure))
    }
    a.tag("points", z.states.len());
    for (i, r) in z.states.iter().enumerate() {
        let k = format!("point.{i}.");
        a.phases(&k, r, true);
        let Some(Condition::Envelope { coordinate, .. }) = r.compiled.condition() else {
            return Err("missing envelope condition".into());
        };
        a.tag(
            &format!("{k}condition"),
            match coordinate {
                EnvelopeCoordinate::LogTemperature => 0,
                EnvelopeCoordinate::LogPressure => 1,
                EnvelopeCoordinate::LogK(_) => 2,
            },
        );
        a.tag(&format!("{k}phase"), r.compiled.phases()[0].kind as usize);
    }
    a.tag("critical_points", z.critical_points.len());
    for (i, r) in z.critical_points.iter().enumerate() {
        a.state(&format!("critical.{i}."), r)
    }
    Ok(())
}
fn callback(a: &mut Rows<'_>, f: &Fixture, r: &EquilibriumResult) -> Result<()> {
    let solid = !f.inputs.solids.is_empty();
    a.tag("version", if solid { 10 } else { 9 });
    let os = [SolvedStateObservable::new(if solid {
        K::SolidAmount
    } else {
        K::PhaseComponentAmount
    })];
    let s = qualified(r);
    let mut d = vec![
        SolvedStateActionDirection {
            temperature_k: 1.,
            ..Default::default()
        },
        SolvedStateActionDirection {
            pressure_pa: 1.,
            ..Default::default()
        },
    ];
    d.extend(
        f.controls()
            .into_iter()
            .map(|feed_amounts_mol| SolvedStateActionDirection {
                feed_amounts_mol,
                ..Default::default()
            }),
    );
    let first = solved_state_first_actions(&s, &os, &d, &mut Default::default()).map_err(debug)?;
    let y = &first[0].results[0];
    a.add(
        "value",
        0,
        "mol",
        y.value,
        epcsaft_eq::problem::solved_state_status_name(y.status),
    );
    for (i, b) in first.iter().enumerate() {
        let y = &b.results[0];
        a.add(
            &format!("gradient.{i}"),
            1,
            "mol",
            y.action,
            epcsaft_eq::problem::solved_state_status_name(y.status),
        )
    }
    let mut slot = 0;
    for (j, dj) in d.iter().enumerate() {
        for (i, di) in d[..=j].iter().enumerate() {
            let b = solved_state_actions(&s, &os, &[di.clone(), dj.clone()]).map_err(debug)?;
            let y = &b.results[0];
            a.add(
                &format!("hessian.{slot}"),
                2,
                "mol",
                y.action,
                epcsaft_eq::problem::solved_state_status_name(y.status),
            );
            if (i, j) == (0, 1)
                && let Ok((value, scale)) = if solid {
                    super::replay::solid_tp(r)
                } else {
                    super::replay::reactive_tp(r)
                }
            {
                a.1.last_mut().unwrap().set_wider_replay(value, scale);
            }
            // At fixed T,P the saturated solution has fixed molality.
            // Solid moles are affine in water and neutral salt feed, so all
            // feed/feed curvatures vanish. Scale by mol / (mol * mol).
            if solid && i >= 2 {
                let feed = &f.inputs.feed.values;
                a.1.last_mut().unwrap().natural_scale =
                    Some(r.compiled.feed_total() / (feed[i - 2] * feed[j - 2]));
            }
            slot += 1;
        }
    }
    Ok(())
}
