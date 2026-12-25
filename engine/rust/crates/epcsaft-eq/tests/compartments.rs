//! S11 mechanics and charge reduction on manufactured phase supports.
use AmountKind::Free;
use PhaseKind::{Liquid, Vapor};
use epcsaft_core::{
    Jet, Scalar,
    physical_constants::{GAS_CONSTANT_J_PER_MOL_K as R, MOLAR_CHARGE_C_PER_MOL as F},
};
use epcsaft_eq::{
    compile::*,
    declared::{membrane::*, *},
    math::Matrix,
};
use epcsaft_props::HelmholtzModel;
#[path = "common/gibbs.rs"]
#[allow(dead_code)]
mod gibbs;
use gibbs::*;

fn close(a: f64, b: f64) {
    assert!(
        a.is_finite()
            && b.is_finite()
            && (a - b).abs() <= 1e-12_f64.max(1e-10 * a.abs().max(b.abs())),
        "{a} != {b}"
    );
}
fn pair(a: &[usize], b: &[usize]) -> DeclaredTopology {
    let mut inside = phase(Liquid, Free, b);
    inside.name = "inside".into();
    DeclaredTopology::new(phase(Liquid, Free, a), vec![inside]).unwrap()
}
fn membrane() -> (DeclaredTopology, DeclaredInputs, [CompartmentSpec; 2]) {
    let a = inputs(&model(&[0, 1, -1, -1]), vec![10., 0.3, 0.2, 0.1]);
    let specs = [
        CompartmentSpec::default(),
        CompartmentSpec {
            offset: PressureOffset::Fixed(-1e5),
            confined_carriers: vec![3],
        },
    ];
    (pair(&[0, 1, 2], &[0, 1, 2, 3]), a, specs)
}
#[test]
fn work_and_rigid_volume_actions_use_absolute_pressure() {
    type J = Jet<f64, 4>;
    let (t, p, v) = (298.15, 5e6, 18e-6);
    let offset = J::seed(-2e5, &[1., 0.]);
    let volume = J::seed(v, &[0., 1.]);
    let pressure = phase_pressure(J::constant(p), offset).unwrap();
    let work = pressure_work(pressure, volume, J::constant(t));
    close(work.center(), 4.8e6 * v / (R * t));
    close(work.lanes()[1], v / (R * t));
    close(work.lanes()[2], 4.8e6 / (R * t));
    close(work.mixed(), 1. / (R * t));
    close(relative_pressure(3e5, offset.center()), -5e5);
    let row = volume_residual(J::seed(2., &[1., 0.]), volume, J::constant(2. * v));
    close(row.center(), 0.);
    close(row.lanes()[1], 0.5);
    close(row.mixed(), 1. / (2. * v));
}
#[test]
fn carrier_counts_once_and_donnan_orientation_reverses() {
    let (top, a, specs) = membrane();
    validate_compartments(&top, &a, &specs).unwrap();
    let feed = a.feed.values.clone();
    let charges = |p: usize| specs[p].confined_charge(&a.species, &feed).unwrap();
    close(charges(0), 0.);
    close(charges(1), -0.1);
    close(feed[1] - feed[2] + charges(1), 0.);
    let direction = [0., 1., 0., 1.];
    let lifted: Vec<_> = feed
        .iter()
        .zip(direction)
        .map(|(&n, d)| Jet::<f64, 2>::seed(n, &[d]))
        .collect();
    close(
        specs[1]
            .confined_charge(&a.species, &lifted)
            .unwrap()
            .mixed(),
        -1.,
    );
    let gauges =
        ChargeGauges::analyze(top.phases(), &a.species, &Matrix::identity(4), &feed).unwrap();
    assert_eq!(gauges.gauges, [0]);
    assert_eq!(gauges.independent, [1]);
    let t = 298.15;
    let delta = 1_f64.asinh();
    let mut x = vec![vec![0.8, 0.1, 0.1, 0.], vec![0.6, 0.2, 0.1, 0.1]];
    let v = gauges.voltage(t, &[0., delta], &x, 0, 1).unwrap().unwrap();
    close(v, -R * t * delta / F);
    close(
        gauges.voltage(t, &[0., delta], &x, 1, 0).unwrap().unwrap(),
        -v,
    );
    x[1] = vec![1., 0., 0., 0.];
    assert_eq!(gauges.voltage(t, &[0., delta], &x, 0, 1).unwrap(), None);
}

#[test]
fn disconnected_ionic_components_require_independent_neutral_inventories() {
    let a = inputs(&model(&[0, 1, -1, 1, -1]), vec![1., 0.1, 0.1, 0.3, 0.3]);
    let top = pair(&[0, 1, 2], &[0, 3, 4]);
    let b = Matrix::identity(5);
    let gauges = ChargeGauges::analyze(top.phases(), &a.species, &b, &a.feed.values).unwrap();
    assert_eq!(gauges.gauges, [0, 1]);
    assert!(gauges.independent.is_empty());
    let x = [vec![0.8, 0.1, 0.1, 0., 0.], vec![0.4, 0., 0., 0.3, 0.3]];
    assert_eq!(gauges.voltage(298., &[0., 0.], &x, 0, 1).unwrap(), None);
    let imbalanced = [1., 0.1, 0.3, 0.3, 0.1];
    assert!(ChargeGauges::analyze(top.phases(), &a.species, &b, &imbalanced).is_err());
    // A reaction interconverting the two cations leaves one global
    // redundancy. Dropping both local equations would lose charge closure.
    let reacting = Matrix::from_fn(4, 5, |i, j| f64::from([0, 1, 2, 1, 3][j] == i));
    let coupled = ChargeGauges::analyze(top.phases(), &a.species, &reacting, &imbalanced).unwrap();
    assert_eq!(coupled.independent.len(), 1);
    assert_eq!(coupled.voltage(298., &[0., 1.], &x, 0, 1).unwrap(), None);
    let dependent = Matrix::from_fn(2, 5, |_, _| 1.);
    assert!(ChargeGauges::analyze(top.phases(), &a.species, &dependent, &imbalanced).is_err());
}

#[test]
fn osmotic_compartment_and_rigid_volume_source_refusals() {
    let a = inputs(&model(&[0, 1, -1, 0]), vec![10., 0.2, 0.2, 1.]);
    let top = pair(&[0], &[0, 1, 2, 3]);
    let mut specs = [CompartmentSpec::default(), CompartmentSpec::default()];
    let free = PressureOffset::Free {
        guess_pa: -1e5,
        volume_m3: 0.001,
    };
    specs[1].offset = free;
    validate_compartments(&top, &a, &specs).unwrap();
    let gauge = ChargeGauges::analyze(
        top.phases(),
        &a.species,
        &Matrix::identity(4),
        &a.feed.values,
    )
    .unwrap();
    assert_eq!(
        gauge
            .voltage(
                280.,
                &[0., 0.],
                &[vec![1., 0., 0., 0.], vec![0.7, 0.1, 0.1, 0.1]],
                0,
                1
            )
            .unwrap(),
        None
    );
    let mut reacting = a.clone();
    reacting.source_reference = Some(NeutralReference {
        solvent_index: Some(0),
        solute_molality_ratios: vec![0., 1., 1., 1.],
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    });
    let mut law = reaction(&[0., 1., 1., -1.], 1.);
    law.reference = Some(ReactionReference {
        reference_pressure_pa: None,
        source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
    });
    reacting.reactions.push(law);
    assert!(validate_compartments(&top, &reacting, &specs).is_err());
    validate_compartments(
        &top,
        &reacting,
        &[CompartmentSpec::default(), CompartmentSpec::default()],
    )
    .unwrap();
    reacting.reactions[0]
        .reference
        .as_mut()
        .unwrap()
        .reference_pressure_pa = Some(1e5);
    validate_compartments(&top, &reacting, &specs).unwrap();
    specs[0].offset = free;
    assert!(validate_compartments(&top, &a, &specs).is_err());
    specs[0].offset = PressureOffset::default();
    for offset in [
        PressureOffset::Fixed(-5e6),
        PressureOffset::Fixed(f64::NAN),
        PressureOffset::Free {
            guess_pa: 0.,
            volume_m3: 0.,
        },
        PressureOffset::Free {
            guess_pa: -5e6,
            volume_m3: 1.,
        },
    ] {
        specs[1].offset = offset;
        assert!(validate_compartments(&top, &a, &specs).is_err());
    }
}

#[test]
fn reject_mobile_reactive_or_uncompensated_carrier_and_lost_phase() {
    let (top, a, specs) = membrane();
    let mobile = pair(&[0, 1, 2, 3], &[0, 1, 2, 3]);
    assert!(validate_compartments(&mobile, &a, &specs).is_err());
    let vapor = DeclaredTopology::new(
        phase(Liquid, Free, &[0, 1, 2]),
        vec![phase(Vapor, Free, &[0, 1, 2, 3])],
    )
    .unwrap();
    assert!(validate_compartments(&vapor, &a, &specs).is_err());
    let mut bad = specs.clone();
    for ids in [vec![0], vec![3, 3], vec![4]] {
        bad[1].confined_carriers = ids;
        assert!(validate_compartments(&top, &a, &bad).is_err());
    }
    let mut missing = a.clone();
    missing.feed.values[3] = 0.;
    missing.feed.values[1] = 0.2;
    assert!(validate_compartments(&top, &missing, &specs).is_err());
    let neutral = inputs(&model(&[0, 1, -1, -1, 1]), vec![10., 0., 0.2, 0.1, 0.3]);
    let restricted = pair(&[0, 2, 4], &[0, 1, 3]);
    assert!(
        matches!(validate_compartments(&restricted, &neutral, &specs),
        Err(DeclaredError::InvalidInput(detail)) if detail.contains("carrier has no countercharge"))
    );
    let mut ideal = a.clone();
    ideal.model = ModelKind::IdealGas;
    assert!(validate_compartments(&top, &ideal, &specs).is_err());
    let mut reactive = a.clone();
    reactive.reactions.push(reaction(&[0., 0., 1., -1.], 1.));
    assert!(matches!(validate_compartments(&top,&reactive,&specs),
        Err(DeclaredError::InvalidInput(detail)) if detail.contains("carrier inventory")));
    let mut solid = a.clone();
    solid.source_reference = Some(NeutralReference {
        solvent_index: Some(0),
        solute_molality_ratios: vec![0., 2., 1., 1.],
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    });
    let mut dissolution = reaction(&[0., 1., 0., 1.], 1.);
    dissolution.reference = Some(ReactionReference {
        reference_pressure_pa: Some(1e5),
        source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
    });
    solid.solids.push(SolidSpec {
        cage: None,
        dissolution,
        molar_volume_m3_per_mol: 1e-5,
        amount: Free,
        pressure_min_pa: None,
        pressure_max_pa: None,
    });
    assert!(matches!(validate_compartments(&top,&solid,&specs),
        Err(DeclaredError::InvalidInput(detail)) if detail.contains("carrier inventory")));
    specs[1].check_amount(1., 10., &a.policy).unwrap();
    assert!(specs[1].check_amount(1e-8, 10., &a.policy).is_err());
}
