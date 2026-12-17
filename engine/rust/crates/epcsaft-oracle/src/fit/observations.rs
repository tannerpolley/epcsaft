use super::{a::*, b};
use crate::stage2::rows::Rows;
use epcsaft_eq::declared::{DeclaredResult, DriverLimits, NeutralReference};
use epcsaft_fit::{
    api::CheckGroup,
    coordinates::DenseAffineBlock,
    evaluator::{ObservationEvaluator, parameter_values},
    fit::evaluate_checks,
    observations::*,
    residual,
};
use epcsaft_props::{
    ParameterFamily as Family, ThermochemistryRecord,
    ideal::{Anchor, Correlation, Form, Interval},
};

pub(super) fn evaluate(a: &mut Rows<'_>, op: &str, f: &str, x: f64) {
    match op {
        "chart" | "hold" => chart(a, op, f, x),
        "residual" | "check_error" => residuals(a, op, x),
        "checks" => checks(a, x),
        _ => match f {
            "addition" | "capped" => addition(a, op, f, x),
            "lle" | "stability" => liquids(a, op, x),
            _ => paired(a, op, f, x),
        },
    }
}
fn chart(a: &mut Rows<'_>, op: &str, f: &str, x: f64) {
    // properties_support::aqueous_electrolyte uses zero Born shell and
    // dielectric corrections, unlike the document-based test fixture.
    let mut p = b::aqueous();
    p.sigma_constant[1] = 3.2;
    p.packing_diameter_angstrom[1] = 0.88 * 3.2;
    p.screening_diameter_angstrom[1] = 0.88 * 3.2;
    p.charging_diameter_angstrom[1] = 3.5;
    let mut c = coordinate(F::PackingDiameter, &[1], 3., 0.2, 2.4, 4.4);
    c.targets[0].coefficient = 0.88;
    c.targets
        .push(CoordinateTarget::new(F::SigmaConstant, vec![1]));
    c.targets.push(CoordinateTarget {
        family: F::DebyeHuckelDiameter,
        ..c.targets[0].clone()
    });
    let mut q = request(vec![c], vec![]);
    if f == "dense" {
        let mut targets = std::mem::take(&mut q.coordinates.coordinates[0].targets);
        for t in &mut targets {
            t.coefficient = 1.;
        }
        q.coordinates.dense = Some(DenseAffineBlock {
            targets,
            offset: vec![0.; 3],
            matrix: vec![0.88, 1., 0.88],
        });
    }
    if op == "hold" {
        let mut h = hold();
        h.reference.observed = value(&model(&p), &h.reference);
        if f == "bracket" {
            h.upper = 2.;
        }
        a.val("reference", h.reference.observed, "J_per_mol");
        q.holds.push(h);
    }
    let set = &q.coordinates;
    a.floats(
        "start",
        &set.start(&parameter_values(&p), &q.calibration_laws)
            .unwrap(),
    );
    if set.dense.is_none() {
        a.tags("tie", &set.tie().unwrap())
    }
    let (lo, hi) = set.optimizer_bounds();
    a.floats("lower", &lo);
    a.floats("upper", &hi);
    a.tag("within_bounds", set.within_bounds(&[x]) as usize);
    let mut evaluator = ObservationEvaluator::new(&p, &q).unwrap();
    let r = match evaluator.evaluate(&[x], false) {
        Ok(e) => &e.chart,
        Err(err) => {
            let failure = evaluator
                .failures
                .last()
                .unwrap_or_else(|| panic!("{err:?}"));
            a.convergence("refusal", failure.convergence.as_ref(), "J_per_mol");
            a.add("diameter", 0, "A", None, "hold_refused");
            return;
        }
    };
    a.vector("physical", &r.physical, "A");
    a.vector("map", &r.map, "A");
    a.tag("holds", r.holds.len());
    if let Some(h) = r.holds.first() {
        a.val("diameter", h.diameter, "A");
        a.val("energy_error", h.energy_error, "J_per_mol");
        a.val("correction", h.correction, "A");
        a.val("uncertainty", h.uncertainty, "A");
        a.val("derivative", h.derivative, "J_per_mol_A");
        a.vector(
            "parameter_derivative",
            &h.parameter_derivative,
            "J_per_mol_A",
        );
        a.tag("iterations", h.iterations);
        a.tag("rank", usize::from(h.derivative.abs() > h.rank_cutoff));
    }
}
fn residuals(a: &mut Rows<'_>, op: &str, x: f64) {
    for (k, form, metric, unit) in [
        (
            "difference",
            ResidualForm::Difference,
            CheckMetric::AbsoluteDifference,
            "1",
        ),
        (
            "log",
            ResidualForm::LogRatio,
            CheckMetric::AbsoluteLog10Ratio,
            "decades",
        ),
    ] {
        if op == "residual" {
            let r = residual::residual(form, false, x, 0.75, 0.05);
            let status = r.err().unwrap_or(ObservationStatus::Available);
            a.tag(&format!("{k}.status"), status as usize);
            a.scalar(&format!("{k}.value"), r.ok(), "1", status.as_str(), 0);
            a.scalar(
                &format!("{k}.slope"),
                r.and_then(|_| residual::residual_slope(form, false, x, 0.05))
                    .ok(),
                "1",
                status.as_str(),
                1,
            );
        } else {
            let v = residual::check_error(metric, form, false, x, 0.75);
            a.number(&format!("{k}.error"), v.map(|e| e.0), unit);
            a.scalar(
                &format!("{k}.slope"),
                v.map(|e| e.1),
                unit,
                "not_evaluated",
                1,
            );
        }
    }
}
fn checks(a: &mut Rows<'_>, t: f64) {
    let (pressure, observed) = match t {
        200. => (217232.94, 523.97698),
        _ => unreachable!(),
    };
    let mut q = request(
        vec![],
        vec![Observation {
            observed,
            mass_basis: true,
            ..b::density(t, pressure, &[1.], DensityBranch::Liquid)
        }],
    );
    q.checks.push(CheckGroup {
        name: "mass_density".into(),
        rows: vec![0],
        metric: CheckMetric::AbsoluteDifference,
        maximum: Some(5.),
        mean: Some(2.),
        ..Default::default()
    });
    for c in evaluate_checks(&q, &b::pure(false)).unwrap() {
        a.chunks("status", &c.status);
        a.chunks("unit", &c.unit);
        a.vector("errors", &c.errors, "kg_per_m3");
        a.floats("slopes", &c.slopes);
        a.tags("failed", &c.failed_rows);
        a.number("maximum", c.maximum, "kg_per_m3");
        a.number("mean", c.mean, "kg_per_m3");
        a.number("maximum_threshold", c.maximum_threshold, "kg_per_m3");
        a.number("mean_threshold", c.mean_threshold, "kg_per_m3");
        a.tag("argmax", c.argmax);
    }
}
fn state(
    a: &mut Rows<'_>,
    k: &str,
    r: &DeclaredResult,
    m: &HelmholtzModel,
    system: Option<&epcsaft_eq::declared::DeclaredSystem>,
) {
    let s = r.state();
    a.tag(&format!("{k}success"), r.success() as usize);
    a.tag(
        &format!("{k}candidate"),
        if r.success() {
            4
        } else {
            usize::from(s.is_some())
        },
    );
    let status = if !r.success() {
        "FAILED"
    } else if r
        .attempts()
        .last()
        .is_some_and(|t| matches!(t.kind, epcsaft_eq::driver::AttemptKind::Newton))
    {
        "NEWTON_CONVERGED"
    } else {
        "SUCCESS"
    };
    a.chunks(&format!("{k}status"), status);
    if !r.success() {
        a.chunks(&format!("{k}cause"), &format!("{:?}", r.failure()))
    }
    a.add(
        &format!("{k}requested_tolerance_met"),
        0,
        "1",
        s.map(|_| f64::from(r.requested_tolerance_met())),
        "no_residual",
    );
    a.add(
        &format!("{k}T"),
        0,
        "K",
        s.map(|s| s.temperature),
        "no_state",
    );
    a.add(&format!("{k}P"), 0, "Pa", s.map(|s| s.pressure), "no_state");
    let phases = s.map_or(&[][..], |s| &s.phases);
    a.vector(
        &format!("{k}amount"),
        &phases.iter().map(|p| p.amount).collect::<Vec<_>>(),
        "mol",
    );
    a.floats(
        &format!("{k}x"),
        &phases
            .iter()
            .flat_map(|p| p.composition.iter().copied())
            .collect::<Vec<_>>(),
    );
    a.vector(
        &format!("{k}rho"),
        &phases.iter().map(|p| p.volume.recip()).collect::<Vec<_>>(),
        "mol_per_m3",
    );
    // Re-evaluate the same public native row kernels at the retained state.
    if let (Some(s), Some(system)) = (s, system) {
        let c = epcsaft_eq::compile::compile_declared(
            &epcsaft_eq::declared::CompiledModel::Helmholtz(m.clone()),
            system.problem(),
        )
        .unwrap();
        let raw = epcsaft_eq::rows::evaluate_at(&c, s).unwrap().values;
        let classified = epcsaft_eq::rows::classified_residuals(&c, s, &raw);
        for (key, values) in [("residual", raw), ("classified", classified)] {
            a.tag(&format!("{k}{key}.size"), values.len());
            for (i, x) in values.into_iter().enumerate() {
                a.number(&format!("{k}{key}.{i}"), x, "1");
                // Both reduced equilibrium residual sets target zero, as in Stage 3.
                a.1.last_mut().unwrap().natural_scale = Some(1.);
            }
        }
    }
    // All these explicitly declared systems contain only fluid phases.
    for name in ["present", "weak", "solid", "SI"] {
        a.tag(&format!("{k}{name}.size"), 0)
    }
}
fn prediction(m: &HelmholtzModel, a: &mut Rows<'_>, k: &str, p: &Prediction, u: &str) {
    a.tag(&format!("{k}status"), p.status as usize);
    a.chunks(&format!("{k}message"), &p.message);
    a.chunks(&format!("{k}unit"), p.unit);
    let why = p.status.as_str();
    a.scalar(&format!("{k}value"), p.value, u, why, 0);
    a.scalar(&format!("{k}residual"), p.residual, "1", why, 0);
    if let Some(branch) = p.branch {
        a.tag(
            &format!("{k}branch"),
            match branch {
                DensityBranch::Unspecified => 0,
                DensityBranch::Vapor => 1,
                DensityBranch::Liquid => 2,
            },
        )
    }
    if let Some(n) = p.stable_root_count {
        a.tag(&format!("{k}roots"), n)
    }
    if let Some(v) = p.requested_tolerance_met {
        a.tag(&format!("{k}met"), v as usize)
    }
    if let Some(v) = p.refused_operation {
        a.tag(&format!("{k}refused"), v as usize)
    }
    a.convergence(
        &format!("{k}first_failure"),
        p.first_numerical_failure.as_ref(),
        "1",
    );
    a.convergence(&format!("{k}refusal"), p.refusal_convergence.as_ref(), "1");
    if let Some(s) = &p.solved {
        state(a, &format!("{k}initial."), s, m, p.compiled.as_deref())
    }
    // The saturation search retains its accepted result in the report.
    let endpoint = p.final_solved.as_deref().or_else(|| {
        let report = p.saturation.as_ref()?;
        Some(&report.candidates.get(report.accepted?)?.state)
    });
    if let Some(s) = endpoint {
        state(a, &format!("{k}final."), s, m, p.final_compiled.as_deref())
    }
    if p.enthalpy_difference.is_some() || p.saturation.is_some() {
        a.chunks(&format!("{k}cap_branch"), &p.cap_branch);
        a.number(&format!("{k}saturation_loading"), p.saturation_loading, "1");
        a.number(&format!("{k}endpoint_loading"), p.endpoint_loading, "1");
        a.number(&format!("{k}added"), p.added_amount, "mol");
        a.number(
            &format!("{k}enthalpy_difference"),
            p.enthalpy_difference,
            "J",
        );
    }
    if let Some(v) = &p.saturation {
        a.tag(&format!("{k}complete"), v.complete as usize);
        a.number(&format!("{k}accepted"), v.accepted.map(|x| x as f64), "1");
    }
    if let Some(v) = &p.stability {
        a.tag(&format!("{k}available"), v.available as usize);
        a.number(&format!("{k}minimum"), v.raw_minimum, "1");
        a.number(&format!("{k}uncertainty"), v.uncertainty, "1");
        a.tags(&format!("{k}minima"), &v.minima);
        a.chunks(&format!("{k}event"), &v.event);
        a.chunks(&format!("{k}cause"), &v.cause);
    }
}
fn action(a: &mut Rows<'_>, prefix: &str, g: &PredictionGradient, units: &[&str]) {
    let k = format!("{prefix}gradient.");
    a.tag(&format!("{k}status"), g.status as usize);
    a.chunks(&format!("{k}message"), &g.message);
    a.convergence(
        &format!("{k}first_failure"),
        g.first_numerical_failure.as_ref(),
        "1",
    );
    a.convergence(&format!("{k}refusal"), g.refusal_convergence.as_ref(), "1");
    a.tag(&format!("{k}width"), g.value.len());
    assert!(g.value.len() <= units.len());
    for (i, u) in units.iter().enumerate() {
        let x = g.value.get(i).copied();
        a.add(
            &format!("{k}action"),
            1,
            u,
            x.filter(|x| x.is_finite()),
            if x.is_some() {
                "nonfinite"
            } else {
                g.status.as_str()
            },
        );
        a.1.last_mut().unwrap().candidate.key.indices = i.to_string();
    }
}
fn active_model(p: Parameters, inputs: bool) -> HelmholtzModel {
    HelmholtzModel::new(
        p,
        if inputs {
            vec![]
        } else {
            vec![active(Family::DispersionEnergyOverK, &[0])]
        },
    )
    .unwrap()
}
fn paired(a: &mut Rows<'_>, op: &str, f: &str, t: f64) {
    let inputs = op == "inputs";
    let (p, r, s, u, v) = match f {
        "density" => {
            let r = b::density(t, 217800.69494692178, &[1.], DensityBranch::Liquid);
            (
                b::pure(false),
                r.clone(),
                Observation {
                    mass_basis: true,
                    ..r
                },
                "mol_per_m3",
                "kg_per_m3",
            )
        }
        "salt" => {
            let r = Observation {
                kind: K::MeanIonicActivityCoefficient,
                temperature: t,
                pressure: 1e5,
                composition: vec![1., 0., 0.],
                ion_indices: [1, 2],
                stoichiometry: [1, 1],
                molality: 0.1,
                branch: DensityBranch::Liquid,
                ..Default::default()
            };
            (
                b::aqueous(),
                r.clone(),
                Observation {
                    kind: K::OsmoticCoefficient,
                    ..r
                },
                "1",
                "1",
            )
        }
        "bubble" => {
            let p = b::neutral(2);
            let problem = bubble(&p, t);
            (
                p,
                b::solved(K::EquilibriumPressure, &problem, 0, &[]),
                b::solved(K::PhaseMoleFraction, &problem, 1, &[0]),
                "Pa",
                "1",
            )
        }
        "virial" => {
            let r = Observation {
                kind: K::SecondVirial,
                temperature: t,
                composition: vec![1.],
                scale: 1e-4,
                ..Default::default()
            };
            (
                b::pure(false),
                r.clone(),
                Observation {
                    kind: K::ThirdVirial,
                    scale: 1e-8,
                    ..r
                },
                "m3_per_mol",
                "m6_per_mol2",
            )
        }
        "mixing" => {
            let r = Observation {
                kind: K::ExcessEnthalpy,
                temperature: t,
                pressure: 2e6,
                composition: vec![0.5, 0.5],
                branch: DensityBranch::Liquid,
                pure_branches: vec![DensityBranch::Liquid; 2],
                scale: 100.,
                ..Default::default()
            };
            (
                b::neutral(2),
                r.clone(),
                Observation {
                    kind: K::ExcessVolume,
                    scale: 1e-6,
                    ..r
                },
                "J_per_mol",
                "m3_per_mol",
            )
        }
        _ => unreachable!(),
    };
    let m = active_model(p, inputs);
    let mut cache = ReferenceCache::new(&m);
    let center = predict_with(&m, &r, Default::default(), Some(&mut cache), None);
    a.tag("same_state", same_state(&r, &s) as usize);
    a.tag("first_kind", r.kind as usize);
    a.tag("second_kind", s.kind as usize);
    prediction(&m, a, "cold.", &center, u);
    let single = predict(&m, &s);
    prediction(&m, a, "single.", &single, v);
    match op {
        "predict" => {
            let reused = predict_with(
                &m,
                &r,
                PredictOptions {
                    start: center.solved.as_deref(),
                    prepared: center.compiled.clone(),
                    previous: Some(&center),
                    previous_model: Some(&m),
                    same_parameters: true,
                    ..Default::default()
                },
                Some(&mut cache),
                None,
            );
            prediction(&m, a, "reused.", &reused, u)
        }
        "project" => {
            let mut projected = center;
            project_prediction_with(&m, &s, &mut projected, &Default::default());
            prediction(&m, a, "projected.", &projected, v)
        }
        _ => {
            let dirs = if inputs {
                vec![
                    ObservationInputDirection {
                        temperature: 1.,
                        feed: vec![0.],
                        ..Default::default()
                    },
                    ObservationInputDirection {
                        pressure: 1.,
                        feed: vec![0.],
                        ..Default::default()
                    },
                ]
            } else {
                vec![]
            };
            let units = |u: &str| match u {
                "1" => "per_K".to_string(),
                "Pa" => "Pa_per_K".to_string(),
                _ => format!("{u}_K"),
            };
            let (du, dv) = (units(u), units(v));
            if !inputs {
                action(
                    a,
                    "cold.",
                    &differentiate_with(&m, &r, &center, &Default::default()),
                    &[&du],
                );
                action(
                    a,
                    "single.",
                    &differentiate_with(&m, &s, &single, &Default::default()),
                    &[&dv],
                );
            }
            let group = differentiate_group_with(
                &m,
                &[&r, &s],
                &center,
                None,
                &dirs,
                None,
                Some(&mut cache),
                &Default::default(),
            );
            for (i, (unit, d)) in [(u, du), (v, dv)].iter().enumerate() {
                let pa = format!("{unit}_Pa");
                let mut axes = vec![d.as_str()];
                if inputs {
                    axes.push(&pa)
                }
                action(a, &format!("group.{i}."), &group[i], &axes);
            }
        }
    }
}
fn liquids(a: &mut Rows<'_>, op: &str, t: f64) {
    let linked = op == "countercurrent";
    let m = active_model(water_isobutanol(), false);
    let feed = vec![0.6, 0.4];
    let mut data = inputs(&m, feed.clone());
    data.specification.temperature = Intensive::Fixed(t);
    data.specification.pressure = Intensive::Fixed(1e5);
    data.policy.tolerances.row = 1e-10;
    let mut l = phase(Liquid, Free, &[0, 1]);
    l.name = "aqueous".into();
    l.composition_guess = feed.clone();
    let mut rest = vec![];
    if linked {
        l.composition_guess = vec![0.98, 0.02];
        rest.push(PhaseSpec {
            name: "organic".into(),
            composition_guess: vec![0.4, 0.6],
            ..l.clone()
        })
    }
    let p = DeclaredProblem::new(DeclaredTopology::new(l, rest).unwrap(), data).unwrap();
    let row = if linked {
        Observation {
            kind: K::CountercurrentConcentration,
            species: vec![1],
            countercurrent: Some(Countercurrent {
                stages: vec![p; 2],
                fixed_feeds: vec![feed; 2],
                aqueous_transfer: vec![vec![0.1, 0.], vec![0., 0.1]],
                organic_transfer: vec![vec![0.1, 0.], vec![0., 0.1]],
                volume_m3: 0.001,
                link_tolerance: 1e-11,
                max_sweeps: 80,
            }),
            ..Default::default()
        }
    } else {
        Observation {
            kind: K::Stability,
            scale: 0.1,
            problem: Some(p),
            ..Default::default()
        }
    };
    let center = predict(&m, &row);
    let emit = |a: &mut Rows<'_>, k: &str, p: &Prediction| {
        prediction(&m, a, k, p, if linked { "mol_per_m3" } else { "1" });
        if linked {
            a.convergence(&format!("{k}closure"), p.convergence.as_ref(), "mol")
        }
    };
    emit(a, "cold.", &center);
    if op != "predict" {
        action(
            a,
            "cold.",
            &differentiate_with(&m, &row, &center, &Default::default()),
            &[if linked { "mol_per_m3_K" } else { "per_K" }],
        )
    }
    if linked {
        emit(
            a,
            "reused.",
            &predict_with(
                &m,
                &row,
                PredictOptions {
                    previous: Some(&center),
                    previous_model: Some(&m),
                    same_parameters: true,
                    ..Default::default()
                },
                None,
                None,
            ),
        )
    }
}
// MEA declaration and reference thermochemistry from mea_capped_addition.inc.
fn thermal() -> ThermochemistryRecord {
    let mut a = vec![vec![]; 9];
    let mut put = |i: usize, lower, upper, form| {
        a[i].push(Interval {
            lower,
            upper,
            lower_inclusive: true,
            upper_inclusive: true,
            correlation: Correlation {
                source_pressure: 1e5,
                form,
            },
        })
    };
    put(
        0,
        298.,
        1200.,
        Form::ScaledTemperatureEight(
            [
                24.99735, 55.18696, -33.69137, 7.948387, -0.136638, -403.6075, 228.2431, -393.5224,
            ],
            -393510.,
        ),
    );
    let anchor = Anchor {
        t: 313.15,
        h: 0.,
        s: 0.,
    };
    {
        put(
            1,
            283.,
            1000.,
            Form::Polynomial(
                vec![
                    87.50763066735702,
                    0.1960250939687725,
                    -0.00012190742784999999,
                    3.1287e-8,
                ],
                anchor,
            ),
        );
        put(
            2,
            273.15,
            1700.,
            Form::ScaledTemperatureEight(
                [
                    30.092, 6.832514, 6.793435, -2.53448, 0.082139, -250.881, 223.3967, -241.8264,
                ],
                -241826.,
            ),
        );
    }
    ThermochemistryRecord {
        standard_pressure: 1e5,
        component_intervals: a,
        formation_references: vec![],
    }
}
fn fixture() -> (Parameters, Request) {
    let (p, t, pr, feed, solvent, ratios, cap, grid, cols) = (
        mea(),
        313.15,
        1734000.,
        vec![0., 1., 7.911062165006594, 0., 0., 0., 0., 0., 0.],
        2,
        vec![0.125, 0.125, 0., 0.625, 0.25, 0.125, 0.125, 0.125, 0.125],
        1.2,
        vec![
            0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1., 1.1, 1.2,
        ],
        vec![
            coordinate(F::Kij, &[22, 38], 0.13408074131722733, 0.01, -0.5, 0.5),
            coordinate(F::BornDiameter, &[4], 3.54107030822, 0.1, 2., 5.),
        ],
    );
    let mut a = inputs(&model(&p), feed);
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Fixed(pr);
    a.reactions = mea_reactions();
    a.source_reference = Some(NeutralReference {
        solvent_index: Some(solvent),
        solute_molality_ratios: ratios,
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    });
    let mut l = phase(Liquid, Free, &(0..p.component_count()).collect::<Vec<_>>());
    l.name = "L".into();
    let initial =
        DeclaredProblem::new(DeclaredTopology::new(l.clone(), vec![]).unwrap(), a.clone()).unwrap();
    a.feed.values[0] = 0.11;
    a.specification.pressure = Intensive::Free(Some(pr));
    let mut v = phase(Vapor, Pinned(0.), &[0, 1, 2]);
    {
        l.name = "mea-nine-species-liquid".into();
        v.name = "mea-neutral-incipient-vapor".into();
        l.composition_guess = vec![
            3.8375831729536946e-06,
            0.07841941911829836,
            0.8872339891687699,
            0.017177169756338484,
            0.01662184936338647,
            0.0005321487109934178,
            1.1585392864799337e-05,
            4.973258945471279e-12,
            9.012022545270151e-10,
        ];
        v.composition_guess = vec![
            0.06320024527196401,
            0.0015096666698379718,
            0.935290088058198,
        ];
    }
    let end = DeclaredProblem::new(DeclaredTopology::new(l, vec![v]).unwrap(), a).unwrap();
    let mut composition = vec![0.; p.component_count()];
    composition[0] = 1.;
    let row = Observation {
        kind: K::SaturationCappedAdditionEnthalpy,
        temperature: t,
        pressure: pr,
        composition,
        branch: DensityBranch::Vapor,
        problem: Some(initial),
        final_problem: Some(end),
        observed: -80000.,
        scale: 3000.,
        feed_amount: 0.11,
        basis_amount: 1.,
        loading_bounds: [0.05, 1.2],
        loading_grid: grid,
        loading_cap: cap,
        ..Default::default()
    };
    let mut r = request(cols, vec![row]);
    r.thermochemistry = Some(thermal());
    r.weights = vec![1.];
    (p, r)
}
fn addition(a: &mut Rows<'_>, op: &str, f: &str, x: f64) {
    let (p, mut q) = fixture();
    let mut row = q.observations.remove(0);
    if f == "capped" {
        row.loading_cap = x
    } else {
        row.kind = K::AdditionEnthalpy;
        row.feed_amount = x;
        row.final_problem = Some(change(row.problem.as_ref().unwrap(), |d| {
            d.feed.values[0] += x
        }));
    }
    let m = HelmholtzModel::with_options(
        p,
        vec![
            active(Family::Kij, &[22, 38]),
            active(Family::BornDiameter, &[4]),
        ],
        q.thermochemistry,
        Default::default(),
    )
    .unwrap();
    let mut limits = DriverLimits::new(&row.problem.as_ref().unwrap().inputs().limits);
    let center = predict_with(&m, &row, Default::default(), None, Some(&mut limits));
    prediction(&m, a, "cold.", &center, "J_per_mol");
    if let Some(s) = &center.saturation {
        let mut work = epcsaft_eq::declared::Work::default();
        for node in s
            .nodes
            .iter()
            .map(|n| &n.state)
            .chain(s.candidates.iter().map(|c| &c.state))
            .chain(&s.rejected)
        {
            let w = node.work_consumed();
            work.attempts += w.attempts;
            work.iterations += w.iterations;
            work.evaluations += w.evaluations;
            work.hessian_calls += w.hessian_calls;
        }
        a.tag("cold.attempts", work.attempts);
        a.tag("cold.iterations", work.iterations);
        a.tag("cold.evaluations", work.evaluations);
        a.tag("cold.hessian_calls", work.hessian_calls);
    }
    if op == "actions" {
        let g = differentiate_group_with(
            &m,
            &[&row],
            &center,
            Some(&q.coordinates),
            &[],
            None,
            None,
            &Default::default(),
        );
        action(a, "group.", &g[0], &["J_per_mol", "J_per_mol_A"]);
    }
}
