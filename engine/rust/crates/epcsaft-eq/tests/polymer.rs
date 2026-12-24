//! A12. Invariance of a declared liquid split under relabeling the polymer.
use epcsaft_core::{numerical_policy as policy, physical_constants::GAS_CONSTANT_J_PER_MOL_K as R};
use epcsaft_eq::{
    compile::*,
    declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology},
    driver::*,
    math::{LuControls, Matrix},
    problem::*,
    rows,
    sensitivity::{SensitivityPolicy, linear_error},
};
use epcsaft_props::{
    HelmholtzModel,
    PartialHeatCapacities::Omit,
    surface::{polymer::*, *},
};

const T: f64 = 300.;
const XP: f64 = 1. / 101.;
const ROW: f64 = 1e-10;
// Synthetic homologue, 28 g/mol per segment. Its mass affects only reporting.
const MP: f64 = 2.8;
const MS: f64 = 0.086177;
fn template() -> ParameterDocument {
    let mut d = ParameterDocument {
        component_ids: vec!["hexane".into(), "P".into()],
        base_choice: "pc-saft".into(),
        association_choice: "general-site".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        polar_choice: "none".into(),
        site_ids: vec!["P/A".into(), "P/B".into()],
        site_component: vec![1, 1],
        site_multiplicity: vec![1, 1],
        ..Default::default()
    };
    let mut add = |field: &str, index: &[usize], magnitude: f64, unit: &str| {
        d.entries.push(ParameterEntry {
            field: field.into(),
            identity: format!("{field}/{index:?}"),
            index: index.to_vec(),
            magnitude,
            unit: unit.into(),
        });
    };
    for (i, (mass, m, sigma, epsilon)) in [(MS, 3.0576, 3.7983, 236.77), (MP, 100., 3.8, 200.)]
        .into_iter()
        .enumerate()
    {
        add("charge_number", &[i], 0., "elementary-charge");
        add("molar_mass", &[i], mass, "kilogram / mole");
        add("segment_count", &[i], m, "dimensionless");
        add("sigma_constant", &[i], sigma, "angstrom");
        add("dispersion_energy_over_k", &[i], epsilon, "kelvin");
    }
    add("k_ij", &[0, 1], 0.05, "dimensionless");
    add("association_energy_over_k", &[0, 1], 2000., "kelvin");
    add("association_volume", &[0, 1], 0.02, "dimensionless");
    d
}
fn expanded() -> ParameterDocument {
    let spec = PolymerSpec {
        template: template(),
        parent: "P".into(),
        mass_unit: "kg/mol".into(),
        segments_per_mass: Some((100. / MP, "mol/kg".into())),
        repeat_mass: Some(MP),
    };
    expand_polymer(
        &spec,
        &NumberDistribution::new(vec![MP; 3], vec![1. / 3.; 3]).unwrap(),
    )
    .unwrap()
    .document
}
fn model(d: &ParameterDocument) -> HelmholtzModel {
    HelmholtzModel::new(build_parameters(d).unwrap(), vec![]).unwrap()
}
fn composition(n: usize, xp: f64) -> Vec<f64> {
    let mut x = vec![xp / n as f64; n + 1];
    x[0] = 1. - xp;
    x
}
#[test]
fn fixed_state_requires_both_cross_orientations() {
    let mut d = expanded();
    let base = model(&template());
    let rho = 0.48
        / base
            .packing_fraction_coefficient(T, &composition(1, XP))
            .unwrap();
    let state = |m: &HelmholtzModel, n| m.state(T, rho, &composition(n, XP), false, Omit).unwrap();
    let a = state(&base, 1);
    let b = state(&model(&d), 3);
    let pressure = (a.pressure - b.pressure).abs() / (rho * R * T);
    let energy = (a.residual_helmholtz - b.residual_helmholtz).abs();
    let deviations = |s: &epcsaft_props::State| {
        let sites = s
            .site_fractions
            .iter()
            .enumerate()
            .map(|(i, x)| (x / a.site_fractions[i / 3] - 1.).abs())
            .fold(0., f64::max);
        let phi = s
            .log_fugacity_coefficient
            .as_ref()
            .unwrap()
            .iter()
            .enumerate()
            .map(|(i, x)| {
                (x.unwrap() / a.log_fugacity_coefficient.as_ref().unwrap()[i.min(1)].unwrap() - 1.)
                    .abs()
            })
            .fold(0., f64::max);
        (sites, phi)
    };
    assert_eq!(b.site_fractions.len(), 6);
    let (sites, phi) = deviations(&b);
    // Site-major expansion orders all A sites before all B sites.
    d.entries
        .retain(|e| !e.field.starts_with("association_") || e.index[0] <= e.index[1] - 3);
    let (bad_x, bad_phi) = deviations(&state(&model(&d), 3));
    eprintln!(
        "A12 rho={rho} P={} dP/rhoRT={pressure:e} da/RT={energy:e} rel X={sites:e} phi={phi:e} missing reverse X={bad_x:e} phi={bad_phi:e}",
        a.pressure
    );
    assert!(pressure <= 1e-13 && energy <= 1e-13 * a.residual_helmholtz.abs() + 1e-12 / (R * T));
    assert!(sites <= 1e-13 && phi <= 1e-13);
    assert!(bad_x > 1e-13 && bad_phi > 1e-13);
}
fn inputs(m: &HelmholtzModel, values: Vec<f64>) -> DeclaredInputs {
    let f = &m.parameters().fixed;
    DeclaredInputs {
        model: ModelKind::Helmholtz,
        species: f
            .charge_number
            .iter()
            .enumerate()
            .map(|(i, &charge)| Species {
                id: format!("s{i}"),
                charge,
                molar_mass_kg_per_mol: f.molar_mass_kg_per_mol.get(i).copied().filter(|v| *v > 0.),
            })
            .collect(),
        specification: Specification {
            temperature: Intensive::Fixed(T),
            pressure: Intensive::Fixed(5e6),
            targets: vec![],
        },
        feed: Feed {
            kind: FeedKind::Amounts,
            values,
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
                composition_sum: 1e-12,
                reaction_charge: f64::EPSILON.sqrt(),
                row: ROW,
            },
            packing_floor: f64::MIN_POSITIVE,
            packing_ceiling: 0.74,
            phase_disappearance_amount: 1e-8,
        },
        limits: Default::default(),
    }
}
fn split(d: ParameterDocument) -> Vec<([f64; 3], Vec<f64>)> {
    let n = d.component_ids.len() - 1;
    let m = model(&d);
    let phase = |name: &str, xp| PhaseSpec {
        name: name.into(),
        kind: PhaseKind::Liquid,
        amount: AmountKind::Free,
        support: (0..=n).collect(),
        composition_guess: composition(n, xp),
        packing_guess: None,
    };
    let topology = DeclaredTopology::new(phase("lean", 1e-6), vec![phase("rich", 0.1)]).unwrap();
    let input = inputs(&m, composition(n, XP));
    let c = compile_declared(
        &CompiledModel::Helmholtz(m),
        &DeclaredProblem::new(topology, input).unwrap(),
    )
    .unwrap();
    let r = try_solve_compiled(
        &c,
        &StartPoint::coordinates(cold_start(&c).unwrap()),
        &mut epcsaft_eq::nlp::PounceBackend,
        &mut DriverLimits::default(),
    )
    .unwrap();
    eprintln!(
        "A12 N={n} residual={:e} rows={:?} failure={:?} clamped={:?}",
        r.residual_norm, r.numerical_residuals, r.failure, r.clamped_species
    );
    assert!(
        r.success && r.requested_tolerance_met && r.mechanical_slope_ok && r.reduced_hessian_ok
    );
    let at = r.state.unwrap();
    let dim = at.point.len();
    let jac = rows::jacobian_at(&c, &at, false).unwrap();
    // The driver applies ROW to classified residuals. In this neutral
    // system classification is diagonal at a fixed solved point.
    let scales = rows::classified_residuals(&c, &at, &vec![1.; dim]);
    let floors: Vec<_> = scales.iter().map(|s| ROW / s).collect();
    let j = Matrix::new(dim, dim, jac).unwrap();
    let mut phases = vec![];
    let feed_mass = MS * (1. - XP) + MP * XP;
    for (phase, block) in at.phases.iter().zip(c.layout().phases()) {
        let xp = phase.composition[1..].iter().sum::<f64>();
        let mass = MS * phase.composition[0] + MP * xp;
        let w = MP * xp / mass;
        let values = [phase.amount * xp, w, phase.amount * mass / feed_mass];
        // y is log mole fraction, phase amount is a linear coordinate.
        let mut g = Matrix::from_fn(3, dim, |_, _| 0.);
        let amount = block.amount.unwrap();
        g[(0, amount)] = xp;
        g[(2, amount)] = mass / feed_mass;
        for (i, k) in block.composition.clone().enumerate() {
            let x = phase.composition[i];
            let dm = if i == 0 { MS * x } else { MP * x };
            let dx = if i == 0 { 0. } else { x };
            g[(0, k)] = phase.amount * dx;
            g[(1, k)] = (MP * dx - w * dm) / mass;
            g[(2, k)] = phase.amount * dm / feed_mass;
        }
        let tol = policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value;
        let error = linear_error(
            &j,
            &vec![1.; dim],
            &vec![0.; dim],
            &floors,
            &g,
            SensitivityPolicy {
                lu: LuControls {
                    pivot_tolerance: dim as f64 * f64::EPSILON,
                    residual_tolerance: tol,
                },
                action_backward_error: tol,
                condition_limit: None,
                polish_correction_limit: policy::EQUILIBRIUM_POLISH_CORRECTION.value,
            },
        )
        .unwrap();
        phases.push((values, error.floor));
    }
    phases.sort_by(|a, b| a.0[1].total_cmp(&b.0[1]));
    eprintln!("A12 N={n} [polymer mol, polymer mass fraction, phase mass fraction] {phases:?}");
    assert!(phases[0].0[1] < MP * XP / feed_mass && phases[1].0[1] > MP * XP / feed_mass);
    phases
}
#[test]
fn a12_declared_two_liquid_split() {
    for ((a, da), (b, db)) in split(template()).into_iter().zip(split(expanded())) {
        for k in 0..3 {
            assert!(
                (a[k] - b[k]).abs() <= da[k] + db[k],
                "{a:?} vs {b:?} at {da:?} + {db:?}"
            );
        }
    }
}
