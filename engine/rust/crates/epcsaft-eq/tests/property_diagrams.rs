//! Fixed-feed checks on the neutral one- and two-component fixtures.
use AmountKind::{Free, Pinned};
use FixedSection::{Pressure, Temperature};
use PhaseKind::{Liquid, Vapor};
use PropertyLine::*;
use PropertyQuantity::{Enthalpy, Entropy, MolarVolume};
use epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K as R;
use epcsaft_eq::{
    FixedSection,
    boundary::boundary_start,
    characteristic::{ContinuationOptions, ContinuationStop},
    compile::*,
    continuation::*,
    declared::*,
    driver::*,
    layout::Coordinate,
    nlp::PounceBackend,
    property_diagram::*,
    pure_saturation::pure_saturation_pressure,
};
use epcsaft_props::{
    CaloricBasis::Declared,
    HelmholtzModel,
    PartialHeatCapacities::Omit,
    ThermochemistryRecord,
    density::DensityBranch,
    ideal::{Anchor, Correlation, Form, Interval},
};
#[allow(dead_code)]
#[path = "common/gibbs.rs"]
mod gibbs;
use gibbs::*;

fn fluid(n: usize, upper: f64) -> HelmholtzModel {
    let mut params = model(&vec![0; n]).parameters().clone();
    std::sync::Arc::make_mut(&mut params.fixed).molar_mass_kg_per_mol =
        [0.01604, 0.03007][..n].to_vec();
    // Same ideal record as tests/eos/test_state.py, including the entropy datum.
    let anchor = upper.min(300.);
    let interval = Interval {
        lower: 100.,
        upper,
        lower_inclusive: true,
        upper_inclusive: true,
        correlation: Correlation {
            source_pressure: 1e5,
            form: Form::Polynomial(
                vec![2.5 * R],
                Anchor {
                    t: anchor,
                    h: 2.5 * R * anchor,
                    s: R * (2.5 + 2.5 * anchor.ln() + (R / 1e5).ln()),
                },
            ),
        },
    };
    HelmholtzModel::with_options(
        params,
        vec![],
        Some(ThermochemistryRecord {
            component_intervals: vec![vec![interval]; n],
            standard_pressure: 1e5,
            formation_references: vec![],
        }),
        Default::default(),
    )
    .unwrap()
}

fn request(n: usize, lines: Vec<PropertyLine>) -> PropertyRequest {
    PropertyRequest {
        feed: vec![1. / n as f64; n],
        start: if n == 1 {
            Temperature(150.)
        } else {
            Pressure(1e5)
        },
        guess: if n == 1 { None } else { Some(120.) },
        discovery: Default::default(),
        lines,
        arc: ArclengthRequest {
            options: ContinuationOptions {
                initial_step: 0.05,
                minimum_step: 1e-6,
                max_steps: 600,
                max_retries_per_step: 10,
                envelope_max_log_step: 0.05,
                envelope_straddle: 0.01,
            },
            maximum_step: 0.05,
            resolution: 1e-6,
            max_refinements: 32,
            initial_axis: Coordinate::Temperature,
            sign: -1.,
            temperature: [80., 400.],
            pressure: [1e4, 1e7],
            target: None,
            straddle: false,
        },
    }
}

fn run(m: &HelmholtzModel, r: &PropertyRequest, w: &mut DriverLimits) -> PropertyDiagram {
    let mut out = PropertyDiagram::default();
    property_diagram(&mut PounceBackend, m, r, w, &mut out).unwrap();
    out
}

fn complete(c: &PropertyCurve) {
    assert_eq!(
        c.status,
        LineStatus::Complete,
        "{:?} {:?} {:?} {:?}",
        c.failure,
        c.path.stop,
        c.work,
        c.points.first().and_then(|p| p.as_ref().err())
    );
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-10 * b.abs(), "{a} vs {b}");
}

fn point(c: &PropertyCurve) -> &PropertyPoint {
    c.points
        .first()
        .unwrap_or_else(|| panic!("{:?} {:?}", c.failure, c.path.stop))
        .as_ref()
        .unwrap()
}

fn bulk(p: &PropertyPoint, q: PropertyQuantity) -> f64 {
    p.bulk(q, Declared, false).unwrap()
}

fn batch() -> PropertyLine {
    Homogeneous {
        temperature: vec![260., 280., 300.],
        input: vec![500.],
        at_pressure: false,
        branch: DensityBranch::Unspecified,
    }
}

#[test]
fn homogeneous_rows() {
    for n in [1, 2] {
        let m = fluid(n, 1000.);
        let r = request(
            n,
            vec![
                batch(),
                Homogeneous {
                    temperature: vec![150.; 3],
                    input: vec![1e5, -1., 2e5],
                    at_pressure: true,
                    branch: DensityBranch::Vapor,
                },
                Homogeneous {
                    temperature: vec![140., 150.],
                    input: vec![4e6],
                    at_pressure: true,
                    branch: DensityBranch::Liquid,
                },
            ],
        );
        let d = run(&m, &r, &mut DriverLimits::default());
        for (line, c) in r.lines.iter().zip(&d.lines) {
            let Homogeneous {
                temperature,
                input,
                at_pressure,
                branch,
            } = line
            else {
                unreachable!()
            };
            let rows = m
                .states(
                    temperature,
                    input,
                    std::slice::from_ref(&r.feed),
                    *at_pressure,
                    *branch,
                    false,
                    1,
                    Omit,
                )
                .unwrap();
            assert_eq!(c.points.len(), temperature.len());
            for (i, p) in c.points.iter().enumerate() {
                let t = temperature[i];
                let v = input[i % input.len()];
                if v < 0. {
                    assert!(p.is_err());
                    continue;
                }
                let direct = if *at_pressure {
                    m.state_at_pressure(t, v, &r.feed, *branch, None, false, false, Omit)
                        .unwrap()
                } else {
                    m.state(t, v, &r.feed, false, Omit).unwrap()
                };
                let actual = &p.as_ref().unwrap().phases[0].state;
                for reference in [&direct, rows.rows[i].as_ref().unwrap()] {
                    assert_eq!(
                        actual.molar_density.to_bits(),
                        reference.molar_density.to_bits()
                    );
                    assert_eq!(actual.pressure.to_bits(), reference.pressure.to_bits());
                    assert_eq!(actual.calorics, reference.calorics);
                }
            }
        }
    }
}

#[test]
fn pure_endpoints_and_slopes() {
    let m = fluid(1, 1000.);
    let mut r = request(
        1,
        vec![Saturation(Temperature(200.)), Saturation(Temperature(160.))],
    );
    let d = run(&m, &r, &mut DriverLimits::default());
    complete(&d.dome);
    let mut incomplete = r.clone();
    incomplete.discovery.declaration_budget = Some(0);
    incomplete.lines.clear();
    let refused = run(&m, &incomplete, &mut DriverLimits::default());
    assert_eq!(refused.dome.status, LineStatus::Refused);
    assert!(refused.dome.failure.is_some() && refused.dome.path.states.is_empty());
    assert_eq!(d.lines[0].status, LineStatus::Refused);
    complete(&d.lines[1]);
    let mut worst: f64 = 0.;
    for node in &d.dome.points {
        let p = node.as_ref().unwrap();
        let sat = pure_saturation_pressure(
            &mut PounceBackend,
            &m,
            p.temperature,
            &mut DriverLimits::default(),
        )
        .unwrap();
        let l = &p.phase(Liquid).unwrap().state;
        let v = &p.phase(Vapor).unwrap().state;
        let tolerance = 1e-10 + sat.tangent_condition * sat.backward_error;
        for (state, rho) in [(l, sat.liquid_density), (v, sat.vapor_density)] {
            let reference = m.state(p.temperature, rho, &[1.], false, Omit).unwrap();
            for (q, scale) in [
                (epcsaft_props::CaloricQuantity::Enthalpy, R * p.temperature),
                (epcsaft_props::CaloricQuantity::Entropy, R),
            ] {
                let expected = reference.caloric_on_basis(q, Declared, false).unwrap();
                let actual = state.caloric_on_basis(q, Declared, false).unwrap();
                assert!((expected - actual).abs() <= tolerance * expected.abs().max(scale));
            }
        }
        for (x, y) in [
            (p.pressure, sat.pressure),
            (l.molar_density, sat.liquid_density),
            (v.molar_density, sat.vapor_density),
        ] {
            assert!(
                (x - y).abs() <= tolerance * y,
                "{} {x} {y} {tolerance}",
                p.temperature
            );
        }
        for (term, scale) in [
            (epcsaft_props::CaloricQuantity::Enthalpy, p.temperature),
            (epcsaft_props::CaloricQuantity::Entropy, 1.),
        ] {
            let delta = v.caloric_on_basis(term, Declared, false).unwrap()
                - l.caloric_on_basis(term, Declared, false).unwrap();
            let expected = scale * (v.molar_volume() - l.molar_volume()) * sat.dp_dt();
            let error = (delta - expected).abs() / expected.abs().max(scale * R);
            worst = worst.max(error);
            assert!(error <= tolerance, "{} {error} {tolerance}", p.temperature);
        }
    }
    eprintln!("max scaled slope residual {worst:e}");
    r.start = Pressure(point(&d.dome).pressure);
    r.lines = vec![Saturation(r.start)];
    let other = run(&m, &r, &mut DriverLimits::default());
    complete(&other.lines[0]);
    close(point(&other.dome).temperature, 150.);
    for c in [&d.dome, &other.dome] {
        complete(c);
        assert_eq!(c.path.stop, ContinuationStop::CriticalEndpoint);
        let tc = c.critical.as_ref().unwrap().as_ref().unwrap().temperature;
        eprintln!("critical delta {}", tc - 191.40058128833417);
        assert!((tc - 191.40058128833417).abs() < 1e-9);
        assert!(
            c.points
                .iter()
                .all(|v| v.as_ref().unwrap().temperature < tc)
        );
    }
}

// Free-amount physical flash from the reported branch, with all amounts
// released. A disappearing incipient phase is an admissible boundary event.
fn flash(
    m: &HelmholtzModel,
    p: &PropertyPoint,
    target: Option<(TargetKind, f64)>,
) -> EquilibriumResult {
    let n = m.parameters().component_count();
    let mut a = inputs(m, vec![1. / n as f64; n]);
    a.specification.temperature = Intensive::Fixed(p.temperature);
    a.specification.pressure = Intensive::Fixed(p.pressure);
    if let Some((k, v)) = target {
        if k == TargetKind::Volume {
            a.specification.pressure = Intensive::Free(Some(p.pressure));
        } else {
            a.specification.temperature = Intensive::Free(Some(p.temperature));
        }
        a.specification.targets.push((k, TargetValue::Molar(v)));
    }
    let c = compile(m, vle(n, Free), a);
    let phases = [p.phase(Liquid).unwrap(), p.phase(Vapor).unwrap()];
    let mut y = c.generic_point().unwrap();
    for (i, &col) in c.layout().columns().iter().enumerate() {
        y[i] = match col {
            Coordinate::Amount(j) => phases[j].fraction,
            Coordinate::LogMoleFraction { phase, species } => {
                phases[phase].state.composition[species].ln()
            }
            Coordinate::LogPacking(j) => (phases[j].state.molar_density
                * m.packing_fraction_coefficient(p.temperature, &phases[j].state.composition)
                    .unwrap())
            .ln(),
            Coordinate::Temperature => p.temperature,
            Coordinate::Pressure => p.pressure,
            _ => y[i],
        };
    }
    let start = StartPoint {
        anchors: phases.iter().map(|f| f.state.molar_density).collect(),
        ..StartPoint::coordinates(y)
    };
    continue_compiled(&c, &start, &mut PounceBackend, &mut DriverLimits::default()).unwrap()
}

#[test]
fn pure_levers_and_volume_flash() {
    let m = fluid(1, 1000.);
    let mut r = request(1, vec![Quality(0.35)]);
    let d = run(&m, &r, &mut DriverLimits::default());
    complete(&d.lines[0]);
    let p = point(&d.lines[0]);
    close(p.vapor_mole_fraction(), 0.35);
    let f = flash(&m, p, Some((TargetKind::Volume, bulk(p, MolarVolume))));
    assert!(f.success, "{:?} {}", f.failure, f.residual_norm);
    close(f.state.unwrap().phases[1].amount, 0.35);
    r.lines = [MolarVolume, Enthalpy, Entropy]
        .into_iter()
        .map(|quantity| Lever {
            quantity,
            value: bulk(p, quantity),
        })
        .collect();
    r.lines.push(Lever {
        quantity: MolarVolume,
        value: 1.,
    });
    let d = run(&m, &r, &mut DriverLimits::default());
    for (line, c) in r.lines.iter().zip(&d.lines).take(3) {
        complete(c);
        close(point(c).vapor_mole_fraction(), 0.35);
        let Lever { quantity, value } = *line else {
            unreachable!()
        };
        for node in &c.points {
            close(bulk(node.as_ref().unwrap(), quantity), value);
        }
    }
    assert_eq!(d.lines[3].status, LineStatus::Refused);
}

#[test]
fn mixture_closure_turns_and_caloric_flashes() {
    let m = fluid(2, 1000.);
    let mut r = request(2, vec![]);
    let mut d = run(&m, &r, &mut DriverLimits::default());
    complete(&d.dome);
    let path = &mut d.dome.path;
    assert_eq!(path.stop, ContinuationStop::ReachedTarget);
    assert_eq!(path.critical_points.len(), 1);
    assert_eq!(path.arc.turns.len(), 2);
    assert_eq!(d.dome.points.len(), path.states.len());
    for p in &d.dome.points {
        let p = p.as_ref().unwrap();
        let f = &p.phases[p.feed_phase.unwrap()];
        for &x in &f.state.composition {
            close(x, 0.5);
        }
    }
    // Independent cold bubble declaration with the maximum step halved.
    let mut a = inputs(&m, r.feed.clone());
    a.specification.temperature = Intensive::Free(Some(120.));
    a.specification.pressure = Intensive::Fixed(1e5);
    let physical = compile(&m, vle(2, Pinned(0.)), a);
    let cell = release_intensive(&physical, Coordinate::Pressure).unwrap();
    let seed = path_start(
        &cell,
        &physical,
        &boundary_start(&physical).unwrap().coordinates,
    )
    .unwrap();
    let arc = ArclengthRequest {
        initial_axis: Coordinate::Pressure,
        sign: 1.,
        straddle: true,
        target: Some((Coordinate::Pressure, 1e5)),
        maximum_step: r.arc.maximum_step / 2.,
        ..r.arc.clone()
    };
    let fine = trace_arclength(
        &mut PounceBackend,
        &cell,
        &seed,
        &arc,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert_eq!(fine.stop, ContinuationStop::ReachedTarget);
    assert_eq!(fine.arc.turns.len(), 2);
    for (a, b) in path.arc.turns.iter().zip(&fine.arc.turns) {
        assert_eq!(a.coordinate, b.coordinate);
        let diff = (a.extremum - b.extremum).abs();
        let error = a.location_error + b.location_error;
        eprintln!(
            "{:?} {} delta {diff:e}, paired {error:e}",
            a.coordinate, a.extremum
        );
        assert!(diff <= error);
    }
    for (i, kind) in [(0, Liquid), (path.states.len() - 1, Vapor)] {
        let s = &mut path.states[i];
        let tolerance = s.compiled.inputs().policy.tolerances.row;
        let f = &mut s.state.as_mut().unwrap().phases[0];
        let sum = f.composition.iter().sum::<f64>();
        let scale = (1. + tolerance / 2.) / sum;
        for x in &mut f.composition {
            *x *= scale;
        }
        f.volume *= scale;
        let defect = (f.composition.iter().sum::<f64>() - 1.).abs();
        assert!(defect > 1e-12 && defect <= tolerance);
        let p = PropertyPoint::from_result(s).unwrap();
        assert_eq!(p.phases[p.feed_phase.unwrap()].kind, Some(kind));
        for (q, k) in [
            (Enthalpy, TargetKind::Enthalpy),
            (Entropy, TargetKind::Entropy),
        ] {
            let term = if q == Enthalpy {
                epcsaft_props::CaloricQuantity::Enthalpy
            } else {
                epcsaft_props::CaloricQuantity::Entropy
            };
            close(
                bulk(&p, q),
                p.phase(kind)
                    .unwrap()
                    .state
                    .caloric_on_basis(term, Declared, false)
                    .unwrap(),
            );
            let f = flash(&m, &p, Some((k, bulk(&p, q))));
            let at = f.state.as_ref().unwrap();
            close(at.temperature, p.temperature);
            assert!(
                matches!(f.topology_event, TopologyEvent::PhaseDisappearance(_))
                    || (f.success && at.phases.iter().any(|f| f.amount.abs() <= tolerance)),
                "{:?} {:?} {}",
                f.failure,
                f.topology_event,
                f.residual_norm
            );
        }
    }
    r.arc.pressure[1] = 5e6;
    let cut = run(&m, &r, &mut DriverLimits::default());
    assert_eq!(cut.dome.status, LineStatus::Partial);
    assert_eq!(cut.dome.path.stop, ContinuationStop::LeftDomain);
    assert!(!cut.dome.points.is_empty());
}

#[test]
fn mixture_quality_and_mass() {
    let m = fluid(2, 1000.);
    let mut r = request(2, vec![Quality(0.25), Quality(0.75)]);
    r.arc.initial_axis = Coordinate::Pressure;
    r.arc.sign = 1.;
    r.start = Pressure(1e6);
    r.guess = Some(180.);
    let d = run(&m, &r, &mut DriverLimits::default());
    for (c, beta) in d.lines.iter().zip([0.25, 0.75]) {
        assert_eq!(c.status, LineStatus::Partial);
        assert!(c.critical.is_none() && c.failure.is_some());
        if beta == 0.75 {
            assert_eq!(c.path.stop, ContinuationStop::BranchLost);
            assert_eq!(c.path.cause, Some(ContinuationStop::BranchLost));
        }
        assert!(c.points.len() > 2);
        let p = c.points[1].as_ref().unwrap();
        assert!(p.pressure > 1e6);
        assert_eq!(p.feed_phase, None);
        close(p.vapor_mole_fraction(), beta);
        let mut a = inputs(&m, r.feed.clone());
        a.specification.pressure = Intensive::Fixed(p.pressure);
        a.specification.temperature = Intensive::Free(Some(p.temperature));
        let pinned = compile(&m, vle(2, Pinned(beta)), a);
        let independent = epcsaft_eq::driver::try_solve_compiled(
            &pinned,
            &boundary_start(&pinned).unwrap(),
            &mut PounceBackend,
            &mut DriverLimits::default(),
        )
        .unwrap();
        for f in [independent, flash(&m, p, None)] {
            assert!(f.success, "{:?} {}", f.failure, f.residual_norm);
            let other = PropertyPoint::from_result(&f).unwrap();
            close(other.temperature, p.temperature);
            close(other.vapor_mole_fraction(), beta);
            for k in [Liquid, Vapor] {
                let x = &p.phase(k).unwrap().state;
                let y = &other.phase(k).unwrap().state;
                close(x.molar_density, y.molar_density);
                close(x.composition[0], y.composition[0]);
            }
        }
        let mass = (0.01604 + 0.03007) / 2.;
        close(p.molar_mass().unwrap(), mass);
        for q in [MolarVolume, Enthalpy, Entropy] {
            close(p.bulk(q, Declared, true).unwrap() * mass, bulk(p, q));
        }
        let w = p.vapor_mass_fraction().unwrap();
        close(
            w,
            beta * p.phase(Vapor).unwrap().state.molar_mass.unwrap() / mass,
        );
        assert!((w - beta).abs() > 1e-3);
        let mut missing = p.clone();
        missing.phases[0].state.molar_mass = None;
        assert!(
            missing.vapor_mass_fraction().is_err()
                && missing.bulk(Enthalpy, Declared, true).is_err()
        );
        close(bulk(&missing, Enthalpy), bulk(p, Enthalpy));
    }
}

#[test]
fn mixture_quality_pressure_target() {
    let m = fluid(2, 1000.);
    // Gate rows 2–9 of 2001-gross/results/clapeyron-neutral-ph-rows.csv.
    let mut r = request(2, vec![Quality(0.32615467903877754)]);
    r.guess = Some(180.);
    r.arc.initial_axis = Coordinate::Pressure;
    r.start = Pressure(1.2e6);
    r.arc.sign = -1.;
    r.arc.target = Some((Coordinate::Pressure, 1e6));
    let d = run(&m, &r, &mut DriverLimits::default());
    let c = &d.lines[0];
    complete(c);
    assert_eq!(c.path.stop, ContinuationStop::ReachedTarget);
    assert!(c.points.len() > 1);
    let p = c.points.last().unwrap().as_ref().unwrap();
    let h = bulk(p, Enthalpy);
    eprintln!(
        "quality T={} h={} delta={:e}",
        p.temperature,
        h,
        h + 4799.240515684194
    );
    for (v, reference) in [
        (p.temperature, 180.),
        (p.pressure, 1e6),
        (h, -4799.240515684194),
        (p.vapor_mole_fraction(), 0.32615467903877754),
        (
            p.phase(Liquid).unwrap().state.molar_density,
            19234.21144345203,
        ),
        (
            p.phase(Vapor).unwrap().state.molar_density,
            749.1004236982562,
        ),
        (
            p.phase(Liquid).unwrap().state.composition[0],
            0.29453759554748254,
        ),
        (
            p.phase(Vapor).unwrap().state.composition[0],
            0.924491472211289,
        ),
    ] {
        assert!(
            (v - reference).abs() <= 1e-8 * reference.abs(),
            "{v} {reference}"
        );
    }
}

#[test]
fn refusals_and_thermal_range() {
    let mut w = DriverLimits::default();
    let mut d = PropertyDiagram::default();
    let r = request(
        1,
        vec![Lever {
            quantity: Enthalpy,
            value: 0.,
        }],
    );
    let e = property_diagram(&mut PounceBackend, &model(&[0]), &r, &mut w, &mut d).unwrap_err();
    assert!(format!("{e:?}").contains("species 0"));
    let m = fluid(2, 1000.);
    for line in [
        Quality(0.),
        Quality(1.),
        Saturation(Temperature(180.)),
        Lever {
            quantity: Entropy,
            value: 5.,
        },
        Homogeneous {
            temperature: vec![150.],
            input: vec![1., 2.],
            at_pressure: true,
            branch: DensityBranch::Liquid,
        },
    ] {
        assert!(
            property_diagram(
                &mut PounceBackend,
                &m,
                &request(2, vec![line]),
                &mut w,
                &mut d
            )
            .is_err()
        );
    }
    for start in [FixedSection::Both(150., 1e5), FixedSection::Neither] {
        assert!(
            property_diagram(
                &mut PounceBackend,
                &m,
                &PropertyRequest {
                    start,
                    ..request(2, vec![])
                },
                &mut w,
                &mut d
            )
            .is_err()
        );
    }
    assert_eq!(w.consumed, Work::default());
    let d = run(&fluid(1, 170.), &r, &mut w);
    complete(&d.dome);
    let p = d.dome.points.last().unwrap().as_ref().unwrap();
    assert!(p.temperature > 170. && p.pressure > 0. && bulk(p, MolarVolume) > 0.);
    for q in [Enthalpy, Entropy] {
        let e = p.bulk(q, Declared, false).unwrap_err();
        assert!(format!("{e:?}").contains("species 0"), "{e:?}");
    }
    assert_eq!(d.lines[0].status, LineStatus::Partial);
    assert!(
        d.lines[0]
            .points
            .iter()
            .all(|p| p.as_ref().unwrap().temperature <= 170.)
    );
}

fn prefix(c: &PropertyCurve, full: &PropertyCurve) {
    assert_eq!(c.points.len(), c.path.states.len());
    assert!(c.points.len() <= full.points.len());
    for (a, b) in c.points.iter().zip(&full.points) {
        let a = a.as_ref().unwrap();
        let b = b.as_ref().unwrap();
        assert_eq!(a.temperature.to_bits(), b.temperature.to_bits());
        assert_eq!(a.pressure.to_bits(), b.pressure.to_bits());
        for (x, y) in a.phases.iter().zip(&b.phases) {
            assert_eq!(
                x.state.molar_density.to_bits(),
                y.state.molar_density.to_bits()
            );
            assert_eq!(x.state.calorics, y.state.calorics);
        }
    }
}

#[test]
fn limits_preserve_accepted_prefixes() {
    let m = fluid(1, 1000.);
    let r = request(1, vec![batch(), Quality(0.4)]);
    let mut ledger = DriverLimits::default();
    let full = run(&m, &r, &mut ledger);
    assert_eq!(full.work, ledger.budget_spent());
    complete(&full.dome);
    let cost = full.dome.work;
    for limit in [
        WorkLimit::Attempts,
        WorkLimit::Iterations,
        WorkLimit::Evaluations,
        WorkLimit::Deadline,
    ] {
        let mut w = DriverLimits::default();
        match limit {
            WorkLimit::Attempts => w.remaining.attempts = cost.attempts - 1,
            WorkLimit::Iterations => w.remaining.iterations = cost.iterations / 2,
            WorkLimit::Evaluations => {
                w.remaining.evaluations = (cost.evaluations - 2 * full.dome.points.len() - 1) / 2
            }
            _ => w.deadline = Some(std::time::Instant::now()),
        }
        let cut = run(&m, &r, &mut w);
        eprintln!(
            "{limit:?}: {}/{} {:?}",
            cut.dome.points.len(),
            full.dome.points.len(),
            cut.dome.exhausted
        );
        assert_eq!(cut.dome.exhausted, Some(limit));
        assert!(cut.dome.failure.is_some());
        prefix(&cut.dome, &full.dome);
        if limit == WorkLimit::Attempts {
            assert!(!cut.dome.points.is_empty() && cut.dome.critical.is_none());
        }
        assert!(cut.lines.iter().all(|c| c.status == LineStatus::NotStarted));
    }
    let mut w = DriverLimits::default();
    w.remaining.evaluations = cost.evaluations + 2;
    let cut = run(&m, &r, &mut w);
    assert_eq!(cut.lines[0].points.len(), 2);
    for (p, reference) in cut.lines[0].points.iter().zip(&full.lines[0].points) {
        assert_eq!(
            p.as_ref().unwrap().phases[0].state.calorics,
            reference.as_ref().unwrap().phases[0].state.calorics
        );
    }
    assert_eq!(cut.lines[0].status, LineStatus::Partial);
    assert_eq!(cut.lines[0].exhausted, Some(WorkLimit::Evaluations));
    assert_eq!(cut.lines[1].status, LineStatus::NotStarted);
    let m = fluid(2, 1000.);
    let r = request(2, vec![Quality(0.25), batch()]);
    let mut ledger = DriverLimits::default();
    let full = run(&m, &r, &mut ledger);
    assert_eq!(full.work, ledger.budget_spent());
    let mut w = DriverLimits::default();
    w.remaining.attempts = full.dome.work.attempts + full.lines[0].work.attempts / 2;
    let cut = run(&m, &r, &mut w);
    assert_eq!(cut.lines[0].exhausted, Some(WorkLimit::Attempts));
    assert!(!cut.lines[0].points.is_empty());
    prefix(&cut.lines[0], &full.lines[0]);
    eprintln!(
        "quality attempt prefix {}/{}",
        cut.lines[0].points.len(),
        full.lines[0].points.len()
    );
    assert_eq!(cut.lines[1].status, LineStatus::NotStarted);
}
