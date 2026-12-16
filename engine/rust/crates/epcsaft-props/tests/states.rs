//! One-mole SI chart identities and reference-state changes.
use PartialHeatCapacities::*;
use PropertyObservable::*;
use epcsaft_core::{
    Failure, Parameters,
    convergence::Stop,
    numerical_policy::DENSITY_STRUCTURE_ROUNDOFF,
    parameters::{ChargeCenter, ChargeChain, ChargeGraph, ChargeLink},
    physical_constants::{GAS_CONSTANT_J_PER_MOL_K as R, NUMBER_DENSITY_PER_ANGSTROM3},
};
use epcsaft_eos::ideal::{Anchor, Correlation, Form, Interval};
use epcsaft_props::{
    density::{DensityBranch::*, DensityError, DensityStructureError as Structure},
    surface::{ParameterDocument, ParameterEntry, build_parameters},
    thermochemistry::evaluate_ideal_properties,
    *,
};
use std::sync::Arc;

fn parameters(n: usize) -> Parameters {
    let mut d = ParameterDocument {
        component_ids: (0..n).map(|i| format!("c{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    for i in 0..n {
        let a = i as f64;
        for (field, magnitude, unit) in [
            ("charge_number", 0., "elementary-charge"),
            ("molar_mass", 18. + 10. * a, "gram / mole"),
            ("segment_count", 1.9597 - 0.7 * a, "dimensionless"),
            ("sigma_constant", 3.5356 - 0.3 * a, "angstrom"),
            ("dispersion_energy_over_k", 207.19 - 50. * a, "kelvin"),
        ] {
            d.entries.push(ParameterEntry {
                field: field.into(),
                identity: format!("{field}/{i}"),
                magnitude,
                unit: unit.into(),
                index: vec![i],
            })
        }
        for j in 0..i {
            d.entries.push(ParameterEntry {
                field: "k_ij".into(),
                identity: format!("k/{i}/{j}"),
                magnitude: 0.04,
                unit: "dimensionless".into(),
                index: vec![i, j],
            })
        }
    }
    build_parameters(&d).unwrap()
}
fn thermal(n: usize) -> ThermochemistryRecord {
    let interval = |cp| Interval {
        lower: 200.,
        upper: 500.,
        lower_inclusive: true,
        upper_inclusive: true,
        correlation: Correlation {
            source_pressure: 200000.,
            form: Form::Polynomial(
                vec![cp],
                Anchor {
                    t: 300.,
                    h: 1000.,
                    s: 40.,
                },
            ),
        },
    };
    ThermochemistryRecord {
        standard_pressure: 100000.,
        component_intervals: (0..n)
            .map(|i| vec![interval(35. + 6. * i as f64)])
            .collect(),
        formation_references: (0..n)
            .map(|i| {
                Some(FormationReference {
                    enthalpy_basis: CaloricBasis::NonFormation,
                    entropy_basis: CaloricBasis::NonFormation,
                    reference_state: "anchor".into(),
                    reference_temperature: 300.,
                    enthalpy_offset: Some(100. + 200. * i as f64),
                    entropy_offset: Some(2.),
                })
            })
            .collect(),
    }
}
fn model(n: usize) -> HelmholtzModel {
    HelmholtzModel::with_options(parameters(n), vec![], Some(thermal(n)), Default::default())
        .unwrap()
}
fn close(a: f64, b: f64) {
    // Gamma_16 per response assembly, allowing for four composed identities.
    assert!(
        (a - b).abs() <= 4. * DENSITY_STRUCTURE_ROUNDOFF.value * a.abs().max(b.abs()).max(1.),
        "{a} != {b}"
    );
}
#[test]
fn mixture_euler_responses_and_basis() {
    let m = model(2);
    let x = [0.25, 0.75];
    let t = 320.;
    let s = m.state(t, 400., &x, true, Include).unwrap();
    let read = |q| s.caloric(q).unwrap();
    let cp = read(TotalIsobaricHeatCapacity);
    let cv = read(TotalIsochoricHeatCapacity);
    let h = read(TotalEnthalpy);
    let u = read(TotalInternalEnergy);
    let entropy = read(TotalEntropy);
    close(s.total_gibbs.unwrap(), h - t * entropy);
    close(s.total_helmholtz.unwrap(), u - t * entropy);
    close(h - u, s.pressure * s.molar_volume());
    for (partials, total) in [
        (&s.partial_molar_volume, s.molar_volume()),
        (&s.partial_molar_enthalpy, h),
        (&s.partial_molar_internal_energy, u),
        (&s.partial_molar_entropy, entropy),
        (&s.partial_molar_isobaric_heat_capacity, cp),
        (&s.partial_molar_isochoric_heat_capacity, cv),
    ] {
        let a = partials.as_ref().unwrap();
        close(x[0] * a[0].unwrap() + x[1] * a[1].unwrap(), total)
    }
    let kt = s.isothermal_compressibility.unwrap();
    let ks = s.isentropic_compressibility.unwrap();
    close(s.heat_capacity_ratio.unwrap(), cp / cv);
    close(kt / ks, cp / cv);
    close(
        s.speed_of_sound.unwrap().powi(2) * ks * s.mass_density().unwrap(),
        1.,
    );
    close(
        s.joule_thomson_coefficient.unwrap() * cp,
        s.molar_volume() * (t * s.isobaric_expansivity.unwrap() - 1.),
    );
    close(
        cp - cv,
        t * s.molar_volume() * s.isobaric_expansivity.unwrap().powi(2) / kt,
    );
    close(
        s.caloric_on_basis(CaloricQuantity::Gibbs, CaloricBasis::Formation, true)
            .unwrap(),
        (h + 250. - t * (entropy + 2.)) / 0.0255,
    );
    close(
        s.caloric_on_basis(CaloricQuantity::Enthalpy, CaloricBasis::NonFormation, false)
            .unwrap(),
        h,
    );
    let terms = m.log_fugacity_terms(t, 400., &x).unwrap();
    for i in 0..2 {
        close(
            terms.hard_chain[i].unwrap() + terms.dispersion[i].unwrap()
                - terms.log_compressibility_factor,
            s.log_fugacity_coefficient.as_ref().unwrap()[i].unwrap(),
        );
    }
    let a = m.state(t, 400., &[1., 0.], true, Omit).unwrap();
    assert_eq!(a.fugacity.unwrap()[1], Some(0.));
    assert!(a.partial_molar_entropy.unwrap()[1].is_none());
    assert!(a.partial_molar_isobaric_heat_capacity.is_none());
}
#[test]
fn pressure_chart_keeps_target_reference_at_public_density_floor() {
    let m = model(1);
    let t = 87.48019017432647;
    let p = 0.0007837213701088095;
    let batch = m
        .states(&[t], &[p], &[vec![1.]], true, Liquid, false, 1, Omit)
        .unwrap();
    assert_eq!(
        batch.status,
        [StateStatus::PressurePrecisionLimited],
        "{:?}",
        batch.cause
    );
    let s = batch.rows[0].as_ref().unwrap();
    assert!(
        s.density_pressure_closure
            .as_ref()
            .unwrap()
            .witness
            .is_some()
    );
    assert_ne!(s.pressure, p);
    close(
        s.compressibility_factor,
        s.pressure / (R * t * s.molar_density),
    );
    close(
        s.log_fugacity_coefficient.as_ref().unwrap()[0].unwrap(),
        s.residual_chemical_potential_over_rt[0].unwrap() - (p / (R * t * s.molar_density)).ln(),
    );
    assert_eq!(
        s.thermochemistry_status,
        ThermochemistryStatus::OutsideInterval
    );
    assert!(s.caloric(TotalEnthalpy).is_none());
}
#[test]
fn stable_central_values_survive_nonpositive_pressure() {
    let s = model(1).state(150., 6000., &[1.], false, Omit).unwrap();
    assert!(s.pressure < 0. && s.residual_helmholtz.is_finite());
    assert!(s.log_fugacity_coefficient.is_none() && s.residual_gibbs.is_none());
    assert!(s.caloric(ResidualEnthalpy).unwrap().is_finite());
}
#[test]
fn ordered_broadcast_and_failure_categories() {
    let m = model(2);
    let run = |workers| {
        m.states(
            &[300., 320., -1., 300., 350.],
            &[123.],
            &[vec![0.25, 0.75]],
            false,
            Vapor,
            true,
            workers,
            Include,
        )
        .unwrap()
    };
    let a = run(1);
    let b = run(3);
    use StateStatus::*;
    assert_eq!(
        a.status,
        [Available, Available, ParameterError, Available, Available]
    );
    assert_eq!(a.status, b.status);
    for (x, y) in a.rows.iter().zip(b.rows) {
        if let Some(s) = x {
            let r = y.unwrap();
            assert_eq!(s.pressure.to_bits(), r.pressure.to_bits());
            assert_eq!(s.calorics, r.calorics);
            assert_eq!(
                s.partial_molar_isobaric_heat_capacity,
                r.partial_molar_isobaric_heat_capacity
            )
        } else {
            assert!(y.is_none())
        }
    }
    assert!(
        m.states(&[300.; 2], &[1.], &[vec![1.]], false, Vapor, false, 2, Omit)
            .is_err()
    );
    assert!(
        m.states(
            &[300.; 2],
            &[1.; 3],
            &[vec![0.5; 2]],
            false,
            Vapor,
            false,
            2,
            Omit
        )
        .is_err()
    );
    for (failure, status) in [
        (Failure::Declaration("bad".into(), None), DeclarationError),
        (Failure::Convergence(Box::default()), ConvergenceError),
        (Failure::Domain("outside".into()), DomainError),
        (Failure::Arithmetic("nonfinite"), EosError),
    ] {
        assert_eq!(StateStatus::from_error(&failure.into()), status)
    }
    assert_eq!(
        StateStatus::from_error(&DensityError::Structure(Box::new(Structure {
            message: "fold".into(),
            first_numerical_failure: None,
            unresolved_pressure_extremum: true
        }))),
        DensityStructureError
    );
    assert_eq!(StateStatus::from_stop(Stop::Stalled), ConvergenceError);
}
#[test]
fn reaction_sources_density_conversion_and_missing_coverage() {
    let law = ReactionLogPolynomial {
        a: 1.,
        b: 2.,
        c: 3.,
        d: 4.,
        e: 5.,
        f: 6.,
        reference_temperature: 2.,
        temperature_min: 1.,
        temperature_max: 2.,
        standard_state_id: "density".into(),
    };
    let r = evaluate_reaction_properties(&law, 2.).unwrap();
    close(r.ln_k, 35.25);
    close(r.derivative, 27.75);
    close(r.second_derivative, 13.625);
    close(r.third_derivative, -3.75);
    assert!(evaluate_reaction_properties(&law, 2.1).is_err());
    let mut record = thermal(2);
    let t = 300.;
    let rt = R * t;
    let r = reaction_thermochemistry_density(&record, &[-1., 2.], t).unwrap();
    let g = 1000. - t * 40. + rt * (rt / 200000.).ln();
    close(r.gibbs, g);
    close(r.enthalpy, 1000. - rt);
    close(r.heat_capacity, 47. - R);
    close(r.gibbs_derivatives[1], (g - r.enthalpy) / t);
    close(r.gibbs_derivatives[2], -r.heat_capacity / t);
    close(r.gibbs_derivatives[3], r.heat_capacity / (t * t));
    close(r.ln_k_density - r.ln_k_pressure, -(rt / 100000.).ln());
    record.component_intervals[1].clear();
    for temp in [200., 500.] {
        let a = evaluate_ideal_properties(&record, temp, 1., &[1., 0.])
            .unwrap()
            .value
            .unwrap();
        close(
            a[2],
            40. + 35. * (temp / 300.).ln() - R * (R * temp / 200000.).ln(),
        );
    }
    let unavailable = reaction_thermochemistry_density(&record, &[-1., 1.], t).unwrap();
    assert_eq!(unavailable.status, ThermochemistryStatus::MissingRecord);
    assert!(unavailable.gibbs_derivatives.iter().all(|d| d.is_nan()));
}
#[test]
fn pure_neutral_hessians_and_charge_chain() {
    let m = model(1);
    let t = 320.;
    let rho = 250.;
    let a = m
        .neutral_property(
            t,
            rho,
            NeutralProperty::ResidualHelmholtz,
            DerivativeOrder::Hessian,
        )
        .unwrap();
    let p = m
        .neutral_property(t, rho, NeutralProperty::Pressure, DerivativeOrder::Hessian)
        .unwrap();
    let s = m.state(t, rho, &[1.], false, Include).unwrap();
    close(p.value, R * t * rho * (1. + rho * a.gradient[1]));
    close(
        p.gradient[1],
        R * t * (1. + 2. * rho * a.gradient[1] + rho * rho * a.hessian[3]),
    );
    close(
        p.gradient[0],
        p.value / t + R * t * rho * rho * a.hessian[1],
    );
    close(p.gradient[1], s.pressure_density_derivative);
    assert_eq!(
        s.partial_molar_isobaric_heat_capacity.as_ref().unwrap()[0],
        s.caloric(TotalIsobaricHeatCapacity)
    );
    let mut params = parameters(1);
    let center = |numerator| ChargeCenter {
        row: 0,
        numerator,
        gaussian_width: None,
    };
    Arc::make_mut(&mut params.fixed).charge_graph = Some(Arc::new(ChargeGraph {
        chains: vec![ChargeChain {
            component: 0,
            denominator: 1.,
            centers: vec![center(1.), center(-1.)],
            links: vec![ChargeLink {
                length: 3.,
                charged_bond: None,
            }],
        }],
        ..Default::default()
    }));
    let m = HelmholtzModel::new(params, vec![]).unwrap();
    let f = m.charge_form_factor(0., rho, &[1.], 3).unwrap();
    assert_eq!(f.omega, [0.]);
    assert_eq!(f.omega_derivatives, [vec![0.], vec![6.], vec![0.]]);
    close(f.q_derivatives[1], 6. * rho * NUMBER_DENSITY_PER_ANGSTROM3);
}

#[test]
fn dielectric_series_and_ion_free_face() {
    use epcsaft_core::parameters::{ElectrolyteForm, IonicDispersion, PermittivityForm};
    let mut p = parameters(3);
    let f = Arc::make_mut(&mut p.fixed);
    f.charge_number = vec![0, 1, -1];
    f.ionic_dispersion = IonicDispersion::AllIonPairs.into();
    f.electrolyte_form = ElectrolyteForm::Screening.into();
    f.permittivity_form = PermittivityForm::DensityTemperature.into();
    p.packing_diameter_angstrom = vec![0., 2.6, 2.6];
    p.screening_diameter_angstrom = vec![0., 2.7, 2.7];
    p.dielectric_volume_m3_per_mol = vec![0.000036, 0., 0.];
    p.dielectric_temperature_k = vec![500., 0., 0.];
    let m = HelmholtzModel::new(
        p,
        vec![ActiveParameter {
            family: ParameterFamily::DielectricTemperature,
            indices: vec![0],
        }],
    )
    .unwrap();
    let x = [vec![0.8, 0.], vec![0.1, 0.], vec![0.1, 0.]];
    let eps = m
        .bulk_relative_permittivity_series(&[300., 1.], &[500., 2.], &x, &[1.])
        .unwrap();
    close(eps[0], 1. + 500. * 0.8 * 0.000036 * (500. / 300. - 1.));
    close(
        eps[1],
        0.8 * 0.000036 * (2. * (500. / 300. - 1.) + 500. * (1. - 500. / 300.) / 300.),
    );
    let s = m.state(300., 500., &[1., 0., 0.], false, Omit).unwrap();
    assert_eq!(
        s.component_property_status[1],
        PropertyActionStatus::IonicInsertion
    );
    assert!(s.residual_chemical_potential_over_rt[1].is_none());
    close(
        s.pressure,
        m.state_pressure(300., 500., &[1., 0., 0.]).unwrap(),
    );
    assert!(
        m.virial_coefficients(300., &[1., 0., 0.], false, false)
            .is_err()
    );
}
#[test]
fn pressure_batch_matches_serial_across_isotherms() {
    let m = model(1);
    let run = |workers| {
        m.states(
            &[300., 300., 300., 330., 330.],
            &[100000., 100000., 200000., 200000., 100000.],
            &[vec![1.]],
            true,
            Vapor,
            false,
            workers,
            Omit,
        )
        .unwrap()
    };
    let serial = run(1);
    let parallel = run(2);
    assert_eq!(serial.status, [StateStatus::Available; 5]);
    assert_eq!(serial.status, parallel.status);
    for (a, b) in serial.rows.into_iter().zip(parallel.rows) {
        let a = a.unwrap();
        let b = b.unwrap();
        assert_eq!(a.molar_density.to_bits(), b.molar_density.to_bits());
        assert_eq!(a.pressure.to_bits(), b.pressure.to_bits());
        assert_eq!(a.log_fugacity_coefficient, b.log_fugacity_coefficient);
        assert!(a.density_pressure_closure.unwrap().requested_tolerance_met);
    }
}

#[test]
fn isobaric_capacity_and_active_columns_match_neighboring_pressure_states() {
    let m = HelmholtzModel::with_options(
        parameters(2),
        vec![ActiveParameter {
            family: ParameterFamily::SigmaConstant,
            indices: vec![0],
        }],
        Some(thermal(2)),
        Default::default(),
    )
    .unwrap();
    let t = 320.;
    let at = |model: &HelmholtzModel, t, partial| {
        model
            .state_at_pressure(t, 600000., &[0.25, 0.75], Vapor, None, true, false, partial)
            .unwrap()
    };
    let s = at(&m, t, Include);
    // A centered difference balances relative roundoff/h and h² truncation.
    let h = DENSITY_STRUCTURE_ROUNDOFF.value.cbrt();
    let verify = |exact: f64, plus: f64, minus: f64, scale: f64| {
        let difference = (plus - minus) / (2. * h * scale);
        let roundoff = DENSITY_STRUCTURE_ROUNDOFF.value * (plus.abs() + minus.abs()) / (h * scale);
        let truncation = h * h * exact.abs();
        assert!(
            (exact - difference).abs() <= roundoff + truncation,
            "{exact} vs {difference}"
        );
    };
    let high = at(&m, t * (1. + h), Omit);
    let low = at(&m, t * (1. - h), Omit);
    let sigma = m.active_parameter_values()[0];
    let shifted = |factor| at(&m.with_active_values(&[sigma * factor]).unwrap(), t, Omit);
    let plus = shifted(1. + h);
    let minus = shifted(1. - h);
    verify(
        s.density_parameter_derivative[0].unwrap(),
        plus.molar_density,
        minus.molar_density,
        sigma,
    );
    for i in 0..2 {
        verify(
            s.partial_molar_isobaric_heat_capacity.as_ref().unwrap()[i].unwrap(),
            high.partial_molar_enthalpy.as_ref().unwrap()[i].unwrap(),
            low.partial_molar_enthalpy.as_ref().unwrap()[i].unwrap(),
            t,
        );
        verify(
            s.log_fugacity_parameter_derivative[i].unwrap(),
            plus.log_fugacity_coefficient.as_ref().unwrap()[i].unwrap(),
            minus.log_fugacity_coefficient.as_ref().unwrap()[i].unwrap(),
            sigma,
        );
    }
}
