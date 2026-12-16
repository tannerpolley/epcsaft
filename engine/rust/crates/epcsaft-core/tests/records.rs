use epcsaft_core::{identity::*, parameters::*};
#[test]
fn declarations_and_dimensions() {
    let missing = Declared::<PolarFamily>::default();
    assert!(!missing.is(PolarFamily::None));
    assert!(missing.require("polar").is_err());
    assert!(Declared::from(PolarFamily::None).declared());
    let mut p = Parameters::<f64> {
        fixed: FixedParameters {
            ideal_gas: true,
            molar_mass_kg_per_mol: vec![1.0, 2.0],
            site_component: vec![1, 0, 1],
            ..Default::default()
        }
        .into(),
        segment_count: vec![1.0],
        ..Default::default()
    };
    assert_eq!((p.component_count(), p.site_count()), (2, 3));
    assert_eq!(p.fixed.pathway_loading, [-1, -1]);
    std::sync::Arc::make_mut(&mut p.fixed).ideal_gas = false;
    assert_eq!(p.component_count(), 1);
}
#[test]
fn form_predicates() {
    use PermittivityForm::*;
    for (i, v) in [
        IonSuppression,
        ComponentMixing,
        DensityTemperature,
        DipolarPerturbation,
        SolventMoleWeighting,
        DensityTemperatureIonSuppression,
        DensityTemperatureSusceptibilitySuppression,
        SolventVolumeWeighting,
        DensityTemperatureArithmetic,
        FullSpeciesMoleWeighting,
        SolventVolumeWeightingIonSuppression,
        LocalFieldDensity,
        LocalFieldDensityIonSuppression,
    ]
    .into_iter()
    .enumerate()
    {
        let n = i + 1;
        let form = v.into();
        assert_eq!(v as usize, n);
        assert_eq!(local_field_permittivity(form), matches!(n, 12 | 13));
        assert_eq!(local_field_ion_suppression(form), n == 13);
        assert_eq!(volume_weighted_permittivity(form), matches!(n, 8 | 11));
        assert_eq!(solvent_weighted_permittivity(form), matches!(n, 5 | 8 | 11));
        assert_eq!(ion_only_permittivity(form), matches!(n, 2 | 10));
        assert_eq!(
            density_temperature_ion_suppression(form),
            matches!(n, 6 | 7)
        );
        assert_eq!(
            density_temperature_permittivity(form),
            matches!(n, 3 | 6 | 7 | 9)
        );
        assert_eq!(
            condensed_only_permittivity(form),
            matches!(n, 1 | 2 | 5 | 6 | 8 | 10 | 11)
        );
    }
    use ElectrolyteForm::*;
    for (i, v) in [
        Screening,
        ScreeningCharging,
        Msa,
        MsaCharging,
        SymmetricBiMsa,
    ]
    .into_iter()
    .enumerate()
    {
        assert_eq!(v as usize, i + 1);
        assert_eq!(msa_screening(v.into()), i >= 2);
        assert_eq!(has_charging(v.into()), matches!(i, 1 | 3))
    }
}
#[test]
fn ion_records_and_chunk_order() {
    let r = IonMixing {
        form: ElectrostaticMixing::Local,
        additional_solvents: vec![4],
        kernel: IonMixingKernel::X,
        counter_ions: vec![3, 5],
        reference_density_kg_per_m3: f64::from_bits(0x3ff1000200030004),
        reference_packing_fraction: -0.0,
        ..IonMixing::new(0, 1, 2, 3)
    };
    assert_eq!(r.triple_count(), 2);
    assert!(r.dry(&[0.0, 1.0, 1.0, 1.0, -0.0]));
    assert!(!r.dry(&[0.0, 1.0, 1.0, 1.0, 1.0]));
    assert!(r.unsymmetrical(&[0, 1, 2, -1]));
    let p = FixedParameters {
        cation_mixing: vec![r],
        ..Default::default()
    };
    assert!(p.local_mixing());
    assert_eq!(
        p.form_identity(),
        [
            0, 0, 0, 0, 0, 1, 2, 3, -9, 2, 0, 2, 3, 5, 4, 3, 2, 0x3ff1, 0, 0, 0, 0x8000, -3, 3, -1,
            -1, 1, 4
        ]
    )
}
#[test]
fn graph_words_and_reciprocal_slots() {
    let mut groups = SegmentGroups {
        rows: vec![
            SegmentRow::default(),
            SegmentRow {
                component: 1,
                ..Default::default()
            },
        ],
        site_rows: vec![1, 0],
        ..Default::default()
    };
    let pair = SegmentPair { k: 1.0, l: -1.0 };
    groups.pairs.insert((0, 1), pair);
    groups.pairs.insert((0, 0), pair);
    assert_eq!(groups.pair(1, 0), pair);
    assert_eq!(groups.pair(0, 0), SegmentPair::default());
    let graph = ChargeGraph {
        energy: ChargeEnergy::ChargedHardChain,
        chains: vec![ChargeChain {
            denominator: -0.0,
            ..Default::default()
        }],
    };
    let mut p = FixedParameters {
        charge_graph: Some(graph.into()),
        groups: Some(groups.into()),
        k_ij_qq_declared: vec![0],
        ..Default::default()
    };
    assert!(p.charged_chain());
    let mut expected = vec![0, 0, 0, 0, -11, 1, 1, 0, 0];
    expected.extend(if cfg!(target_endian = "little") {
        [0, i32::MIN]
    } else {
        [i32::MIN, 0]
    });
    expected.extend([-10, 2, 0, 0, 1, 1, 0, -6, 0, -7]);
    assert_eq!(p.form_identity(), expected);
    std::sync::Arc::make_mut(p.charge_graph.as_mut().unwrap()).chains[0].denominator = 0.0;
    assert_ne!(p.form_identity(), expected)
}
#[test]
fn exact_dot_spans_underflow_overflow_and_carry() {
    let tiny = f64::from_bits(1);
    let huge = f64::MAX;
    assert!(!bitwise_equal(&[-0.0], &[0.0]));
    assert!(bitwise_equal(&[f64::NAN], &[f64::NAN]));
    let a = [huge, huge, tiny, -huge, -huge, -tiny];
    assert!(exact_zero_dot(&a, &a.map(f64::abs)).unwrap());
    assert!(!exact_zero_dot(&a[..5], &a.map(f64::abs)[..5]).unwrap());
    assert!(!exact_zero_dot(&[1.0 + f64::EPSILON, -1.0], &[1.0 - f64::EPSILON, 1.0]).unwrap());
    assert!(exact_zero_dot(&[0.0], &[f64::NAN]).is_err());
    assert!(exact_zero_dot(&[], &[1.0]).is_err())
}
