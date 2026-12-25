//! Near-pure starts from validation 1db06ddf7, 2026-phase-diagram-loci.
//! Compositions are mole fractions, T in K, P in Pa, density in mol/m³.
use AmountKind::Free;
use epcsaft_eq::problem::PhaseKind::Vapor;
use epcsaft_eq::{compile::*, declared::*};
use epcsaft_eq::{
    driver::*, layout::Coordinate::*, nlp::PounceBackend, problem::PhaseKind::Liquid, *,
};
use epcsaft_props::HelmholtzModel;
#[allow(dead_code)]
#[path = "common/diagrams.rs"]
mod diagrams;
use diagrams::*;
#[allow(dead_code)]
#[path = "common/gibbs.rs"]
mod gibbs;
fn chains(models: &[(f64, f64, f64)], k: f64) -> HelmholtzModel {
    let mut p = gibbs::model(&vec![0; models.len()]).parameters().clone();
    for (i, &(m, sigma, epsilon)) in models.iter().enumerate() {
        p.segment_count[i] = m;
        p.sigma_constant[i] = sigma;
        p.dispersion_energy_over_k[i] = epsilon;
    }
    if models.len() == 2 {
        p.k_ij[1] = k;
        p.k_ij[2] = k;
    }
    HelmholtzModel::new(p, vec![]).unwrap()
}
const CO2: (f64, f64, f64) = (2.0729, 2.7852, 169.21);
const TRIDECANE: (f64, f64, f64) = (5.6877, 3.9143, 249.78);
const HEXADECANE: (f64, f64, f64) = (6.6485, 3.9552, 254.7);

fn matches_state(r: &EquilibriumResult, reference: &DiagramSeed) {
    assert!(r.success && r.residual_norm <= 1e-10, "{:?}", r.failure);
    let actual = DiagramSeed::from_result(r).unwrap();
    let close = |a: f64, b: f64| assert!((a / b - 1.).abs() <= 1e-8, "{a} vs {b}");
    close(actual.temperature, reference.temperature);
    close(actual.pressure, reference.pressure);
    assert_eq!(actual.phases.len(), reference.phases.len());
    for (a, b) in actual.phases.iter().zip(&reference.phases) {
        close(a.density, b.density);
        for (&x, &y) in a.composition.iter().zip(&b.composition) {
            close(x, y);
        }
    }
}

#[test]
fn direct_tridecane_upper_endpoint_with_empty_mode() {
    // Clapeyron UCEP_fit in engine-co2-tridecane-endpoint.json.
    let s = CriticalSeed {
        state: DiagramSeed {
            temperature: 312.897871888933,
            pressure: 8445611.164044688,
            phases: vec![
                phase(Liquid, 0.9990105956940479, 11612.425203439127),
                phase(Liquid, 0.992196238686821, 15053.457126917436),
            ],
        },
        mode: vec![],
    };
    let ep = critical_endpoint(
        &mut PounceBackend,
        &chains(&[CO2, TRIDECANE], 0.),
        &s,
        [Liquid, Vapor],
        &[AdjacentTemperature {
            kelvin: 312.85019146682606,
            error: 0.,
        }],
        1e-5,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert_eq!(ep.side, EndpointSide::Upper);
    matches_state(&ep.result, &s.state);
}

#[test]
fn tridecane_three_phase_starts_keep_distinct_liquids_and_vapor() {
    // Independent teqp VLLE states in engine-co2-tridecane-endpoint.json.
    let m = chains(&[CO2, TRIDECANE], 0.);
    for s in [
        DiagramSeed {
            temperature: 312.67,
            pressure: 8402599.147122355,
            phases: vec![
                phase(Liquid, 0.9948798916699192, 14380.539675891114),
                phase(Liquid, 0.9964472923419376, 13760.178936891274),
                phase(Vapor, 0.9996030366013756, 10244.824841678103),
            ],
        },
        DiagramSeed {
            temperature: 312.7767992600546,
            pressure: 8422742.62055746,
            phases: vec![
                phase(Liquid, 0.9932873113299377, 14820.952127451721),
                phase(Liquid, 0.9978144683776893, 12924.937059487567),
                phase(Vapor, 0.9994946378420412, 10589.386363816964),
            ],
        },
    ] {
        let mut o = opts(Temperature, s.temperature + 0.0001);
        o.arc.options.initial_step = 0.001;
        o.arc.maximum_step = 0.001;
        o.arc.temperature = [80., 800.];
        let mut out = SegmentResult::default();
        three_phase_line(
            &mut PounceBackend,
            &m,
            &s,
            FixedSection::Neither,
            &o,
            &mut DriverLimits::default(),
            &mut out,
        )
        .unwrap();
        matches_state(&out.path.states[0], &s);
    }
}

#[test]
fn hexadecane_pure_lifts_and_on_bound_lever() {
    let mut o = diagram_options(false);
    o.line.arc.temperature = [160., 1000.];
    o.line.arc.pressure = [1., 2e8];
    o.line.arc.options.max_steps = 1;
    o.max_branches = 1;
    let mut out = GlobalDiagram::default();
    global_phase_diagram(
        &mut PounceBackend,
        &chains(&[CO2, HEXADECANE], 0.),
        [&chains(&[CO2], 0.), &chains(&[HEXADECANE], 0.)],
        &[],
        &o,
        &mut DriverLimits::default(),
        &mut out,
    )
    .unwrap();
    for floor in [1e-5, 5e-6, 2.5e-6] {
        let (_, _, r) = out
            .lifts
            .iter()
            .find(|(i, f, _)| *i == 0 && *f == floor)
            .unwrap();
        let r = r.as_ref().unwrap();
        assert!(r.success && r.residual_norm <= 1e-10);
    }
    let r = &out.lines[0].path.states[0];
    assert!(r.success && r.residual_norm <= 1e-10);
    same(r.state.as_ref().unwrap().phases[0].composition[1], 1e-5);
}

fn c1(m: &HelmholtzModel, s: &CriticalSeed, o: &LineOptions) -> continuation::ContinuationResult {
    let mut out = SegmentResult::default();
    critical_line(
        &mut PounceBackend,
        m,
        s,
        o,
        &mut DriverLimits::default(),
        &mut out,
    )
    .unwrap();
    out.path
}

#[test]
fn hexadecane_c1_sections_match_fixed_critical_points() {
    // engine-critical-loci.csv holds the two fixed witnesses. Preserve the
    // supplied minority fractions, including the seed's simplex residual.
    let m = chains(&[CO2, HEXADECANE], 0.);
    for (t, p, d, x, mode, goal) in [
        (
            310.67155476158655,
            8119404.106552084,
            10208.46637154221,
            [0.9999477326024437, 5.2267397556260406e-5],
            vec![0.9975813803338145, 0.06950819815878334],
            DiagramSeed {
                temperature: 310.75347340040463,
                pressure: 8131127.135844023,
                phases: vec![phase(Liquid, 0.9999355603660571, 10251.045698499469)],
            },
        ),
        (
            310.28145156149424,
            8064560.965926035,
            10025.650712429184,
            [0.9999994349359159, 5.650641785592829e-7],
            vec![0.9999741311163026, 0.007192850491678931],
            DiagramSeed {
                temperature: 311.254735530446,
                pressure: 8204749.692657215,
                phases: vec![phase(Liquid, 0.9998445974096666, 10563.419655893413)],
            },
        ),
    ] {
        let s = CriticalSeed {
            state: DiagramSeed {
                temperature: t,
                pressure: p,
                phases: vec![PhaseSeed {
                    kind: Liquid,
                    composition: x.into(),
                    density: d,
                }],
            },
            mode,
        };
        let mut o = opts(Lever(0), goal.phases[0].composition[0] - x[0]);
        o.floor = 1e-9;
        o.arc.temperature = [80., 800.];
        o.arc.pressure = [1e3, 2e8];
        o.arc.options.initial_step = 0.15;
        o.arc.maximum_step = 0.15;
        o.arc.options.max_steps = 400;
        o.arc.sign = -1.;
        let path = c1(&m, &s, &o);
        assert!(path.success(), "{:?}", path.stop);
        matches_state(path.states.last().unwrap(), &goal);
        if x[1] < 1e-6 {
            let cold = &path.states[0];
            let warm = continue_compiled(
                &cold.compiled,
                &cold.warm_start(),
                &mut PounceBackend,
                &mut DriverLimits::default(),
            )
            .unwrap();
            for (r, kind) in [(cold, AttemptKind::Cold), (&warm, AttemptKind::Warm)] {
                assert_eq!(r.attempts.last().unwrap().kind, kind);
                assert!(r.success && r.residual_norm <= 1e-10);
                same(
                    r.solver_settings.as_ref().unwrap().bound_push,
                    5.650641785592829e-9,
                );
            }
        }
    }
}

#[test]
fn methane_pentane_advances_from_retained_c1_state() {
    // engine-global-summary.json, with density from the fixed control.
    let m = chains(&[(1., 3.7039, 150.03), (2.6896, 3.7729, 231.2)], 0.);
    let x = vec![0.9999899957876877, 1.0004212312301694e-5];
    let s = CriticalSeed {
        state: DiagramSeed {
            temperature: 191.41520496312805,
            pressure: 4676465.24620068,
            phases: vec![PhaseSeed {
                kind: Liquid,
                composition: x,
                density: 9232.394095411426,
            }],
        },
        mode: vec![],
    };
    let mut o = diagram_options(true).line;
    o.monitor.as_mut().unwrap().cadence = 10;
    o.arc.temperature = [100., 1000.];
    o.arc.pressure = [1., 2e8];
    o.arc.sign = -1.;
    o.arc.options.max_steps = 1;
    let path = c1(&m, &s, &o);
    let next = &path.states[1];
    assert!(next.success && next.residual_norm <= 1e-10);
    assert!(
        next.state.as_ref().unwrap().phases[0].composition[0] < s.state.phases[0].composition[0]
    );
}

#[test]
fn ordinary_liquid_split_keeps_cold_push_and_polymer_clamp() {
    // R6, 60% of the rich phase's segments from polymer.
    let m = chains(&[(3.0576, 3.7983, 236.77), (10000., 3.8, 200.)], 0.05);
    let mut a = gibbs::inputs(&m, vec![1. - 1e-5, 1e-5]);
    a.specification.temperature = Intensive::Fixed(300.);
    a.specification.pressure = Intensive::Fixed(5e6);
    let mut left = gibbs::phase(Liquid, Free, &[0, 1]);
    left.composition_guess = vec![1. - 1e-8, 1e-8];
    let mut right = left.clone();
    right.name = "rich".into();
    let rich = 0.6 / 10000. / (0.6 / 10000. + 0.4 / 3.0576);
    right.composition_guess = vec![1. - rich, rich];
    let c = gibbs::compile(&m, DeclaredTopology::new(left, vec![right]).unwrap(), a);
    let r = solve_compiled(&c).unwrap();
    assert!(r.success);
    let settings = r.solver_settings.as_ref().unwrap();
    assert_eq!(settings.bound_push, 1e-2);
    assert_eq!(settings.options.bound_push, None);
    assert_eq!(r.clamped_species.len(), 1);
    let clamp = &r.clamped_species[0];
    assert_eq!((clamp.phase, clamp.species), (0, 1));
}
