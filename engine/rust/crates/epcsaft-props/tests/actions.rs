use epcsaft_core::parameters::*;
use epcsaft_props::{
    actions::{PropertyActionStatus::*, PropertyObservable::*, *},
    density::DensityBranch::*,
    *,
};
use std::sync::Arc;

mod common;
use common::model;

fn near(a: f64, b: f64, rel: f64) {
    assert!((a - b).abs() <= rel * a.abs().max(b.abs()), "{a} vs {b}")
}
#[test]
fn labelled_energy_and_heat_capacity_through_fifth_order() {
    let m = model(&[0], |_| {});
    let v = 0.001;
    let d = vec![100., 0., 0.];
    let f = |t, k| {
        if k == 0 {
            m.evaluate(t, v, &[1.], DerivativeOrder::Value)
                .unwrap()
                .value
        } else {
            m.residual_energy_action(t, v, &[1.], &vec![d.clone(); k])
                .unwrap()
                .action
                .unwrap()
        }
    };
    for k in 1..=5 {
        near(
            f(300., k),
            (f(300.01, k - 1) - f(299.99, k - 1)) / 0.0002,
            1e-7,
        )
    }
    assert_eq!(
        m.residual_energy_action(300., v, &[1.], &vec![d.clone(); 6])
            .unwrap()
            .status,
        EnergyOrderUnavailable
    );
    let g = m
        .repeated_direction_energy_gradient(300., v, &[1.], &d, &[0])
        .unwrap();
    near(g.gradient[0] * 100., f(300., 3), 1e-12);
    let (_, h) = m
        .contracted_energy_hessian(
            300.,
            v,
            &[1.],
            &vec![d.clone(); 3],
            std::slice::from_ref(&d),
        )
        .unwrap();
    near(h[0], f(300., 5), 1e-12);
    let a = DensityActionDirection {
        temperature: 100.,
        composition: vec![0.],
        ..Default::default()
    };
    let cv = |t, k| {
        m.density_actions(
            t,
            1. / v,
            &[1.],
            &[ResidualIsochoricHeatCapacity],
            &vec![a.clone(); k],
        )
        .unwrap()
        .results
        .remove(0)
    };
    let third = cv(300., 3);
    assert_eq!(third.energy_order, 5);
    near(
        third.action.unwrap(),
        (cv(300.01, 2).action.unwrap() - cv(299.99, 2).action.unwrap()) / 0.0002,
        1e-7,
    )
}
#[test]
fn implicit_density_and_amount_chart() {
    let m = model(&[0, 0], |_| {});
    let x = [0.4, 0.6];
    let p = 1e5;
    let a = PressureActionDirection {
        temperature: 1.,
        composition: vec![0.; 2],
        ..Default::default()
    };
    let b = PressureActionDirection {
        pressure: p,
        composition: vec![0.; 2],
        ..Default::default()
    };
    let obs = [Pressure, ResidualEnthalpy, ResidualIsobaricHeatCapacity];
    let batch = m
        .pressure_first_actions(360., p, &x, Vapor, &obs, &[a.clone(), b.clone()])
        .unwrap();
    near(
        batch[0].results[1].action.unwrap(),
        batch[0].results[2].value.unwrap(),
        1e-11,
    );
    assert_eq!(batch[1].results[0].action, Some(p));
    assert_eq!(batch[1].results[0].energy_order, 0);
    let check = m
        .pressure_action_difference(360., p, &x, Vapor, &[ResidualEnthalpy], &a, 0.01, 1e-6, 1.)
        .unwrap();
    assert_eq!(check[0].status, "passed", "{:?}", check[0]);
    let density = |p| {
        m.pressure_actions(360., p, &x, Vapor, &[], &[])
            .unwrap()
            .molar_density
            .unwrap()
    };
    near(
        batch[1].density_action[0],
        (density(p + 10.) - density(p - 10.)) / 0.0002,
        1e-7,
    );
    let cv = |t, k| {
        m.pressure_actions(
            t,
            p,
            &x,
            Vapor,
            &[ResidualIsochoricHeatCapacity],
            &vec![a.clone(); k],
        )
        .unwrap()
        .results
        .remove(0)
    };
    near(
        cv(360., 3).action.unwrap(),
        (cv(360.01, 2).action.unwrap() - cv(359.99, 2).action.unwrap()) / 0.02,
        1e-6,
    );
    let dense = m
        .pressure_derivatives(360., p, &x, Vapor, &obs, &[a.clone(), b.clone()], true)
        .unwrap();
    let slope = |p| {
        m.pressure_actions(360., p, &x, Vapor, &obs, std::slice::from_ref(&a))
            .unwrap()
            .results[1]
            .action
            .unwrap()
    };
    near(
        dense.hessian[1][0][1].action.unwrap(),
        (slope(p + 10.) - slope(p - 10.)) / 0.0002,
        1e-7,
    );
    let j = m
        .log_fugacity_amount_jacobian(360., p, &x, Vapor, 2.)
        .unwrap()
        .jacobian;
    near(j[0][1].action.unwrap(), j[1][0].action.unwrap(), 1e-10);
    let f = m
        .thermodynamic_factor(360., p, &x, Vapor, 2., &[1], &[])
        .unwrap();
    near(
        f.gamma[0][0].unwrap(),
        1. + 2. * x[0] * (j[0][0].action.unwrap() - j[0][1].action.unwrap()),
        1e-13,
    );
    assert!(
        m.pressure_actions(360., p, &x, Vapor, &[Pressure, Pressure], &[])
            .is_err()
    );
    assert!(
        m.pressure_actions(360., p, &x, Vapor, &obs, &vec![b; 4])
            .is_err()
    )
}
#[test]
fn exact_join_and_transverse_bond() {
    let m = model(&[0, 1, 1, -1], |p| {
        let f = Arc::make_mut(&mut p.fixed);
        f.cation_mixing.push(IonMixing {
            participants: [0, 1, 2, -1],
            kernel: IonMixingKernel::L,
            form: ElectrostaticMixing::None,
            reference_density_kg_per_m3: 1024. * (0.75 * f.molar_mass_kg_per_mol[0]),
            ..Default::default()
        });
        p.cation_pair_mixing = vec![0.4]
    });
    let x = [0.75, 0.0625, 0.0625, 0.125];
    for direction in [
        vec![1., 0., 0., 0., 0., 0.],
        vec![0., 1. / 1024., 0., 0., 0., 0.],
    ] {
        for k in 1..=5 {
            let r = m
                .residual_energy_action(310., 1. / 1024., &x, &vec![direction.clone(); k])
                .unwrap();
            if k == 5 {
                assert_eq!(r.status, EnergyOrderUnavailable);
                assert!(r.action.is_none());
            } else {
                assert_eq!(r.status, Available);
                assert!(r.action.unwrap().is_finite());
            }
        }
    }
    let column = DensityActionDirection {
        temperature: 1.,
        composition: vec![0.; 4],
        ..Default::default()
    };
    let rows = m
        .density_actions(
            310.,
            1024.,
            &x,
            &[Pressure, ResidualIsochoricHeatCapacity],
            &vec![column; 3],
        )
        .unwrap()
        .results;
    assert_eq!(rows[0].status, Available);
    assert_eq!(rows[1].status, EnergyOrderUnavailable);
    assert!(rows[1].value.is_some() && rows[1].action.is_none());
    let charge = DensityActionDirection {
        composition: vec![-1., 1., 0., 0.],
        ..Default::default()
    };
    assert!(
        m.density_actions(310., 1024., &x, &[Pressure], &[charge])
            .is_err()
    );
    let m = model(&[0, 1, -1], |p| {
        Arc::make_mut(&mut p.fixed).charge_graph = Some(Arc::new(ChargeGraph {
            energy: ChargeEnergy::ChargedHardChain,
            chains: vec![ChargeChain {
                component: 0,
                denominator: 2.,
                centers: [1., -1.]
                    .map(|numerator| ChargeCenter {
                        row: 0,
                        numerator,
                        gaussian_width: None,
                    })
                    .to_vec(),
                links: vec![ChargeLink {
                    length: 2.,
                    charged_bond: Some(SegmentBond {
                        first: 0,
                        second: 0,
                        count: 1.,
                    }),
                }],
            }],
        }))
    });
    let d = DensityActionDirection {
        composition: vec![-2., 1., 1.],
        ..Default::default()
    };
    let r = m
        .density_actions(310., 1000., &[1., 0., 0.], &[Pressure], &[d])
        .unwrap();
    assert_eq!(r.results[0].status, IonicInsertion)
}

#[test]
fn thermal_response_and_active_coordinates() {
    use epcsaft_eos::ideal::{Anchor, Correlation, Form, Interval};
    let fluid = model(&[0], |_| {});
    let cp = 32.;
    let record = ThermochemistryRecord {
        standard_pressure: 1e5,
        formation_references: vec![],
        component_intervals: vec![vec![Interval {
            lower: 250.,
            upper: 500.,
            lower_inclusive: true,
            upper_inclusive: true,
            correlation: Correlation {
                source_pressure: 1e5,
                form: Form::Polynomial(
                    vec![cp],
                    Anchor {
                        t: 300.,
                        h: 0.,
                        s: 0.,
                    },
                ),
            },
        }]],
    };
    let active = ActiveParameter {
        family: ParameterFamily::SigmaConstant,
        indices: vec![0],
    };
    let m = HelmholtzModel::with_options(
        fluid.parameters().clone(),
        vec![active.clone()],
        Some(record),
        Default::default(),
    )
    .unwrap();
    let thermal = PressureActionDirection {
        temperature: 1.,
        composition: vec![0.],
        ..Default::default()
    };
    let obs = [
        TotalGibbs,
        TotalEntropy,
        TotalIsobaricHeatCapacity,
        TotalEnthalpy,
        ResidualIsobaricHeatCapacity,
        SpeedOfSound,
        JouleThomsonCoefficient,
    ];
    let a = m
        .pressure_actions(
            360.,
            1e5,
            &[1.],
            Vapor,
            &obs,
            std::slice::from_ref(&thermal),
        )
        .unwrap()
        .results;
    assert!(a.iter().all(|v| v.status == Available), "{a:?}");
    near(a[0].action.unwrap(), -a[1].value.unwrap(), 1e-11);
    near(a[2].value.unwrap(), a[3].action.unwrap(), 1e-11);
    near(a[2].value.unwrap() - a[4].value.unwrap(), cp, 1e-13);
    let column = PressureActionDirection {
        parameter: vec![ParameterActionDirection {
            coordinate: active,
            value: 1.,
        }],
        composition: vec![0.],
        ..Default::default()
    };
    let val = |s| {
        m.with_active_values(&[s])
            .unwrap()
            .pressure_actions(360., 1e5, &[1.], Vapor, &obs, &[])
            .unwrap()
            .results
    };
    let plus = val(3.20001);
    let minus = val(3.19999);
    let actions = m
        .pressure_actions(360., 1e5, &[1.], Vapor, &obs, &[column])
        .unwrap();
    for i in [0, 5, 6] {
        near(
            actions.results[i].action.unwrap(),
            (plus[i].value.unwrap() - minus[i].value.unwrap()) / 0.00002,
            1e-6,
        )
    }
    let endpoint = m
        .density_actions(
            250.,
            10.,
            &[1.],
            &[IdealEnthalpy],
            &[DensityActionDirection {
                temperature: 1.,
                composition: vec![0.],
                ..Default::default()
            }],
        )
        .unwrap();
    assert_eq!(endpoint.results[0].status, ThermalBoundary);
    assert_eq!(endpoint.results[0].value, Some(-50. * cp));
}
#[test]
fn implicit_site_series_and_adjoint_error() {
    let m = model(&[0], |p| {
        let f = Arc::make_mut(&mut p.fixed);
        f.site_component = vec![0, 0];
        f.site_multiplicity = vec![1, 1];
        f.association_active = vec![0, 1, 1, 0];
        p.association_energy_over_k = vec![0., 1800., 1800., 0.];
        p.association_volume = vec![0., 0.03, 0.03, 0.];
    });
    let t = 300.;
    let v = 0.001;
    let mut sites = m
        .evaluate(t, v, &[1.], DerivativeOrder::Value)
        .unwrap()
        .site_fractions;
    let path = [vec![t, v, 1.], vec![100., 0., 0.], vec![0., 0., 0.]];
    let errors = m.residual_coefficient_errors(&path, &sites).unwrap();
    assert!(errors.iter().all(|&a| a.is_finite() && a > 0.));
    sites[0] *= 0.999;
    let perturbed = m.residual_coefficient_errors(&path, &sites).unwrap();
    assert!(perturbed[1] > errors[1] * 1e6);
    let f = |t, k| {
        m.residual_energy_action(t, v, &[1.], &vec![path[1].clone(); k])
            .unwrap()
            .action
            .unwrap()
    };
    near(f(t, 5), (f(t + 0.01, 4) - f(t - 0.01, 4)) / 0.0002, 1e-6)
}

#[test]
fn ion_free_screening_mixed_with_diameter_has_regular_limit() {
    use epcsaft_core::physical_constants::{NUMBER_DENSITY_PER_ANGSTROM3, PI};
    let coordinate = ActiveParameter {
        family: ParameterFamily::DebyeHuckelDiameter,
        indices: vec![1],
    };
    let m = HelmholtzModel::new(
        model(&[0, 1, -1], |_| {}).parameters().clone(),
        vec![coordinate.clone()],
    )
    .unwrap();
    let salt = DensityActionDirection {
        composition: vec![-2., 1., 1.],
        ..Default::default()
    };
    let diameter = DensityActionDirection {
        composition: vec![0.; 3],
        parameter: vec![ParameterActionDirection {
            coordinate,
            value: 1.,
        }],
        ..Default::default()
    };
    let (t, rho) = (310., 1000.);
    let rows = |d: &[DensityActionDirection]| {
        m.density_actions(t, rho, &[1., 0., 0.], &[LogFugacityCoefficient], d)
            .unwrap()
            .results
    };
    let singular = rows(std::slice::from_ref(&salt));
    assert_eq!(singular[1].status, IonicInsertion);
    assert!(singular[1].action.is_none() && singular[1].value.is_some());
    // The finite-size term is pi*r*l_B^2*(x+ + x-)*(d+*x+ + d-*x-).
    // Differentiating in d+, one ion amount, and a salt pair gives weights 3 and 1.
    let length = epcsaft_eos::electrolyte::screening_length(t, 78.);
    let scale = PI * rho * NUMBER_DENSITY_PER_ANGSTROM3 * length.powi(2);
    for d in [[salt.clone(), diameter.clone()], [diameter, salt]] {
        let mixed = rows(&d);
        near(mixed[1].action.unwrap(), 3. * scale, 1e-12);
        near(mixed[2].action.unwrap(), scale, 1e-12);
    }
}

#[test]
fn pressure_columns_share_local_refusal_without_reselecting_a_cold_root() {
    let m = model(&[0], |_| {});
    let dirs = [1., 2.].map(|pressure| PressureActionDirection {
        pressure,
        composition: vec![0.],
        ..Default::default()
    });
    let obs = [Pressure, ResidualEnthalpy];
    let call = |anchor, workers| {
        m.pressure_action_batches(360., 1e5, &[1.], Vapor, &obs, &dirs, anchor, Some(workers))
            .unwrap()
    };
    assert!(call(None, 1)[0].molar_density.is_some());
    for workers in [1, 2] {
        for (batch, dir) in call(Some(1e-30), workers).iter().zip(&dirs) {
            assert!(batch.molar_density.is_none() && batch.density_action.is_empty());
            assert_eq!(batch.density_status, DensityUnavailable);
            assert!(batch.density_message.contains("left_domain"));
            assert_eq!(batch.results[0].action, Some(dir.pressure));
            assert_eq!(batch.results[1].status, DensityUnavailable);
        }
    }
}

// At fixed T, d²Cv/dP² = (Cv_VV - Cv_V P_VV/P_V)/P_V².
// Reconstruct the action from independent, wider Helmholtz contractions.
fn wide_cv_pp(
    m: &HelmholtzModel,
    temperature: f64,
    pressure: f64,
    fractions: &[f64],
    dp: f64,
) -> f64 {
    use epcsaft_core::{Scalar, WiderFloat as W, physical_constants::GAS_CONSTANT_J_PER_MOL_K};
    use epcsaft_props::density::DensityRequest;
    let root = m
        .density_root(
            temperature,
            pressure,
            fractions,
            DensityRequest {
                branch: Vapor,
                ..Default::default()
            },
        )
        .unwrap();
    let t = W::from_f64(temperature);
    let v = W::ONE / W::from_f64(root.molar_density);
    let x = fractions
        .iter()
        .copied()
        .map(W::from_f64)
        .collect::<Vec<_>>();
    let mut dt = vec![W::ZERO; x.len() + 2];
    let mut dv = dt.clone();
    dt[0] = W::ONE;
    dv[1] = W::ONE;
    let f = |directions: &[&[W]]| m.residual_contraction(t, v, &x, directions).unwrap();
    let r = W::from_f64(GAS_CONSTANT_J_PER_MOL_K);
    let two = W::from_f64(2.);
    let pv = -r * t * (W::ONE / (v * v) + f(&[&dv, &dv]));
    let pvv = r * t * (two / (v * v * v) - f(&[&dv, &dv, &dv]));
    let cv_v = -r * (two * t * f(&[&dt, &dv]) + t * t * f(&[&dt, &dt, &dv]));
    let cv_vv = -r * (two * t * f(&[&dt, &dv, &dv]) + t * t * f(&[&dt, &dt, &dv, &dv]));
    let vp = W::from_f64(dp) / pv;
    ((cv_vv - cv_v * pvv / pv) * vp * vp).checked_f64().unwrap()
}

#[test]
fn binary_heat_capacity_and_energy_action_orders() {
    let (t, p) = (360., 1e5);
    for order in [[0, 1], [1, 0]] {
        let x = order.map(|i| [0.4, 0.6][i]);
        let m = model(&[0, 0], |params| {
            params.segment_count = order.map(|i| 1.9597 - 0.7 * i as f64).to_vec();
            params.sigma_constant = order.map(|i| 3.5356 - 0.3 * i as f64).to_vec();
            params.dispersion_energy_over_k = order.map(|i| 207.19 - 50. * i as f64).to_vec();
            params.k_ij = vec![0., 0.04, 0.04, 0.];
        });
        let dp = PressureActionDirection {
            pressure: p,
            composition: vec![0.; 2],
            ..Default::default()
        };
        let dense = m
            .pressure_derivatives(
                t,
                p,
                &x,
                Vapor,
                &[ResidualIsochoricHeatCapacity],
                &[dp],
                true,
            )
            .unwrap();
        let cv_pp = &dense.hessian[0][0][0];
        assert_eq!(cv_pp.energy_order, 4);
        near(cv_pp.action.unwrap(), wide_cv_pp(&m, t, p, &x, p), 1e-12);

        let dt = vec![1., 0., 0., 0.];
        for k in [5, 6] {
            let action = m
                .residual_energy_action(t, 1. / 400., &x, &vec![dt.clone(); k])
                .unwrap();
            if k == 5 {
                assert_eq!(action.status, Available);
                assert!(action.action.unwrap().is_finite());
            } else {
                assert_eq!(action.status, EnergyOrderUnavailable);
                assert!(action.action.is_none());
            }
        }
    }
}

#[test]
fn permittivity_actions_follow_the_declared_series() {
    use PermittivityForm::*;
    let x = [0.96, 0.02, 0.02];
    let dx = vec![-0.02, 0.01, 0.01];
    let fractions = x
        .iter()
        .zip(&dx)
        .map(|(&a, &b)| vec![a, b])
        .collect::<Vec<_>>();
    for form in [
        SolventMoleWeighting,
        FullSpeciesMoleWeighting,
        SolventVolumeWeighting,
        SolventVolumeWeightingIonSuppression,
        ComponentMixing,
        IonSuppression,
        DensityTemperature,
        DensityTemperatureArithmetic,
        DensityTemperatureIonSuppression,
        DensityTemperatureSusceptibilitySuppression,
        DipolarPerturbation,
        LocalFieldDensity,
        LocalFieldDensityIonSuppression,
    ] {
        let base = model(&[0, 1, -1], |p| {
            let f = Arc::make_mut(&mut p.fixed);
            f.permittivity_form = form.into();
            let pairs = |v| vec![0., v, v, v, 0., 0., v, 0., 0.];
            if local_field_permittivity(f.permittivity_form) {
                f.relative_permittivity.fill(0.);
                p.ion_suppression_coefficient.fill(0.);
                f.local_field_cross_even = vec![0.; 9];
                f.local_field_cross_odd = vec![0.; 9];
                f.charging_shell_loading_volume = vec![0.; 9];
                f.charging_shell_thickness = vec![0.; 9];
                f.local_field_b = vec![0.; 3];
                f.local_field_d = vec![0.; 3];
                f.local_field_e = vec![0.; 3];
                f.local_field_reference_temperature = vec![0.; 3];
                f.local_field_suppression_volume =
                    pairs(if form == LocalFieldDensityIonSuppression {
                        8e-5
                    } else {
                        0.
                    });
                f.local_field_order = vec![0, 1, 2];
                f.local_field_orientation_law = vec![
                    OrientationLaw::WaterReference,
                    OrientationLaw::None,
                    OrientationLaw::None,
                ];
                f.local_field_dipole = vec![6.138e-30, 0., 0.];
                f.local_field_polarizability = vec![1.636e-40, 0., 0.];
                f.local_field_reducing_volume = vec![0.; 3];
            } else if solvent_weighted_permittivity(f.permittivity_form) {
                f.permittivity_solvent = vec![1, 0, 0];
                f.permittivity_solvent_normalized = form != SolventMoleWeighting;
                f.solvent_molar_volume_m3_per_mol = vec![1.8e-5, 0., 0.];
                if form == SolventVolumeWeightingIonSuppression {
                    f.ion_solvent_suppression_coefficient = pairs(1.);
                }
            } else if density_temperature_permittivity(f.permittivity_form) {
                p.dielectric_volume_m3_per_mol = vec![0.001, 0., 0.];
                p.dielectric_temperature_k = vec![900., 0., 0.];
            } else if form == DipolarPerturbation {
                f.dipole_scaling_dipole_unit2 = vec![2., 0., 0.];
                f.polarizability_scaling_angstrom3 = vec![1., 0., 0.];
                f.correlation_integral_parameter = vec![0.5, 0., 0.];
            } else if matches!(form, ComponentMixing | FullSpeciesMoleWeighting) {
                f.relative_permittivity = vec![78., 8., 12.];
            }
        });
        let coordinate = ActiveParameter {
            family: if form == DensityTemperature {
                ParameterFamily::DielectricTemperature
            } else {
                ParameterFamily::DispersionEnergyOverK
            },
            indices: vec![0],
        };
        let m = HelmholtzModel::new(base.parameters().clone(), vec![coordinate.clone()]).unwrap();
        let parameter = vec![ParameterActionDirection {
            coordinate,
            value: 2.,
        }];
        let obs = [BulkRelativePermittivity];
        let check = |row: &PropertyActionResult, rho, drho, order| {
            let expected = m
                .bulk_relative_permittivity_series(&[310., 3.], &[rho, drho], &fractions, &[2.])
                .unwrap();
            near(row.value.unwrap(), expected[0], 1e-12);
            near(row.action.unwrap(), expected[1], 1e-12);
            assert_eq!(row.energy_order, order);
        };
        let d = DensityActionDirection {
            temperature: 3.,
            molar_density: 20.,
            composition: dx.clone(),
            parameter: parameter.clone(),
        };
        let batch = m.density_actions(310., 10000., &x, &obs, &[d]).unwrap();
        check(&batch.results[0], 10000., 20., 0);
        if matches!(form, DensityTemperature | LocalFieldDensity) {
            let d = PressureActionDirection {
                temperature: 3.,
                pressure: 1e6,
                composition: dx.clone(),
                parameter,
            };
            let batch = m
                .pressure_actions(310., 5e7, &x, Liquid, &obs, &[d])
                .unwrap();
            check(
                &batch.results[0],
                batch.molar_density.unwrap(),
                batch.density_action[0],
                2,
            );
        }
    }
}

#[test]
fn permittivity_at_zero_salt_only_inherits_pressure_closure_restrictions() {
    let m = model(&[0, 1, -1], |_| {});
    let x = [1., 0., 0.];
    let obs = [BulkRelativePermittivity];
    let dx = vec![-2., 1., 1.];
    for order in 1..=2 {
        let density = m
            .density_actions(
                310.,
                1000.,
                &x,
                &obs,
                &vec![
                    DensityActionDirection {
                        composition: dx.clone(),
                        ..Default::default()
                    };
                    order
                ],
            )
            .unwrap();
        near(
            density.results[0].action.unwrap(),
            if order == 1 { -265.2 } else { 1803.36 },
            1e-12,
        );
        let pressure = m
            .pressure_actions(
                310.,
                1e5,
                &x,
                Vapor,
                &obs,
                &vec![
                    PressureActionDirection {
                        composition: dx.clone(),
                        ..Default::default()
                    };
                    order
                ],
            )
            .unwrap();
        if order == 1 {
            near(pressure.results[0].action.unwrap(), -265.2, 1e-12);
        } else {
            assert_eq!(pressure.results[0].status, IonicInsertion);
        }
    }
}
