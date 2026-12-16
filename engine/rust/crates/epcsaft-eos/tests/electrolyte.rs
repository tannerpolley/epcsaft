//! Independent energy-side checks of the electrolyte contribution and its actions.
use epcsaft_core::{
    Failure, Jet, Parameters, Scalar, Taylor, WiderFloat,
    implicit::Lanes,
    numerical_policy::{
        ION_MIXING_JOIN_HIGH, ION_MIXING_JOIN_LOW, PAIRING_SERIES_LAST_M, PAIRING_SERIES_MAX_B,
    },
    parameters::*,
    physical_constants::*,
};
use epcsaft_eos::{
    born::charging_work,
    charge_graph,
    dielectric::{self, DielectricUseMode, LocalFieldResponse},
    dispersion,
    electrolyte::*,
    geometry::Geometry,
};
use std::sync::Arc;

fn close(a: f64, b: f64) {
    assert!(
        a.is_finite() && b.is_finite() && (a - b).abs() <= 1e-12 * b.abs(),
        "{a:e} != {b:e}"
    );
}
fn state<S: Scalar>(t: S, rho: S, x: Vec<S>) -> Geometry<S> {
    Geometry {
        t,
        rho,
        r: rho * S::from_f64(NUMBER_DENSITY_PER_ANGSTROM3),
        x,
        ..Default::default()
    }
}
fn salt<S: Scalar>(form: ElectrolyteForm) -> Parameters<S> {
    let c = S::from_f64;
    Parameters {
        fixed: Arc::new(FixedParameters {
            charge_number: vec![0, 1, -1],
            electrolyte_form: form.into(),
            permittivity_form: PermittivityForm::IonSuppression.into(),
            molar_mass_kg_per_mol: vec![0.0180153, 0.023, 0.035],
            relative_permittivity: vec![78.09, 0., 0.],
            site_component: vec![1, 2],
            solvation_factor: vec![1.5, 1., 1.],
            charging_c_shell: 1.,
            ..Default::default()
        }),
        charging_c_dielectric: S::ONE,
        ionic_region_relative_permittivity: c(15.),
        ion_suppression_coefficient: vec![S::ZERO; 3],
        screening_diameter_angstrom: vec![S::ZERO, c(2.1), c(3.9)],
        msa_diameter_angstrom: vec![S::ZERO, c(3.25), c(5.75)],
        charging_diameter_angstrom: vec![S::ZERO, c(3.445), c(4.1)],
        contact_distance_angstrom: vec![S::ZERO, c(4.25), c(4.25), S::ZERO],
        ..Default::default()
    }
}

fn quadrature(n: usize, f: impl Fn(f64) -> f64) -> f64 {
    (0..=n)
        .map(|i| {
            let weight = if i == 0 || i == n {
                1.
            } else if i % 2 == 0 {
                2.
            } else {
                4.
            };
            weight * f(i as f64 / n as f64)
        })
        .sum::<f64>()
        / (3. * n as f64)
}

#[test]
fn finite_size_integrals_and_actions() {
    for s in [0., 5e-4, 2e-3, 0.19, 0.21, 0.5] {
        let chi = finite_size_chi(Taylor::<f64, 3>::seed(s, 1.));
        for (k, scale) in [3., -3., 6.].into_iter().enumerate() {
            let reference = scale
                * quadrature(4000, |t| {
                    t.powi(2 + k as i32) / (1. + s * t).powi(1 + k as i32)
                });
            assert!((chi.derivative(k) - reference).abs() <= [1e-12, 1e-11, 1e-9][k]);
        }
    }
}

#[test]
fn multivalent_screening_and_radial_work() {
    let mut p = Parameters {
        fixed: Arc::new(FixedParameters {
            charge_number: vec![0, 0, 1, -2],
            molar_mass_kg_per_mol: vec![0.018, 0.046, 0.023, 0.071],
            electrolyte_form: ElectrolyteForm::ScreeningCharging.into(),
            permittivity_form: PermittivityForm::IonSuppression.into(),
            relative_permittivity: vec![70., 55., 12., 18.],
            permittivity_term_component: vec![0, 1],
            permittivity_term_power: vec![1, 2],
            permittivity_reference_temperature_k: vec![300.; 4],
            solvation_factor: vec![1.2, 0.8, 1.1, 1.3],
            charging_c_shell: 1.,
            ..Default::default()
        }),
        screening_diameter_angstrom: vec![0., 0., 2.1, 3.9],
        charging_diameter_angstrom: vec![0., 0., 3.2, 5.1],
        permittivity_term_coefficient: vec![0.02, -0.01],
        ion_suppression_coefficient: vec![0., 0., 5., 8.],
        ionic_region_relative_permittivity: 15.,
        charging_c_dielectric: 1.,
        ..Default::default()
    };
    let g = state(320., 9000., vec![0.4, 0.3, 0.2, 0.1]);
    let actual = prepare_screening(&g, &p, &g.x, false, &mut Default::default()).unwrap();
    let eps = (0.4 * 0.018 * 70.4 + 0.3 * 0.046 * 51.) / (0.4 * 0.018 + 0.3 * 0.046) / 2.8;
    close(actual.epsilon, eps);
    let vacuum = ELEMENTARY_CHARGE_C.powi(2)
        / (4.
            * PI
            * VACUUM_PERMITTIVITY_F_PER_M
            * PARTICLE_THERMAL_ENERGY_J_PER_K
            * g.t
            * ANGSTROM_M);
    let ell = vacuum / eps;
    let k = (4. * PI * g.r * ell * 0.6).sqrt();
    let chi = |d| 3. * quadrature(4000, |t| t * t / (1. + k * d * t));
    close(
        actual.screening,
        -ell * k * (0.2 * chi(2.1) + 0.4 * chi(3.9)) / 3.,
    );
    let response = LocalFieldResponse {
        epsilon: eps,
        susceptibility: 0.,
    };
    let mix = 0.4 * 1.2 + 0.3 * 0.8 + 0.2 * 1.1 + 0.1 * 1.3;
    let radial = |z, d| {
        let outer = d * (1. + (mix - 1.) / z);
        (1. - 1. / eps) / outer + (1. - 1. / 15.) * (1. / d - 1. / outer)
    };
    close(
        charging_work(&g, &p, &response).unwrap(),
        -vacuum * (0.2 * radial(1., 3.2) + 0.4 * radial(2., 5.1)),
    );
    Arc::make_mut(&mut p.fixed).electrolyte_form = ElectrolyteForm::Screening.into();
    assert_eq!(charging_work(&g, &p, &response).unwrap(), 0.);
    assert_eq!(actual.length, 0.);
    assert_eq!(actual.inverse, 0.);
}

#[test]
fn selected_empty_shell_has_unexpanded_insertion_tangent() {
    type J = Jet<f64, 4>;
    let mut p = salt::<J>(ElectrolyteForm::ScreeningCharging);
    let f = Arc::make_mut(&mut p.fixed);
    f.charging_solvation_membership = vec![0, 1, 1];
    f.solvation_factor = vec![1.5, 2., 3.];
    let g = state(
        J::from_f64(300.),
        J::from_f64(1000.),
        vec![J::ONE, J::seed(0., &[1., 0.]), J::seed(0., &[0., 1.])],
    );
    let response = LocalFieldResponse {
        epsilon: J::from_f64(70.),
        susceptibility: J::ZERO,
    };
    let work = charging_work(&g, &p, &response).unwrap();
    close(
        work.get(1),
        -screening_length(300., 1.) * (1. - 1. / 70.) / 3.445,
    );
    assert_eq!(work.mixed(), 0.);
    Arc::make_mut(&mut p.fixed)
        .charging_solvation_membership
        .clear();
    let mut invalid = g;
    invalid.x.fill(J::ZERO);
    assert!(matches!(
        charging_work(&invalid, &p, &response),
        Err(Failure::Domain(_))
    ));
    Arc::make_mut(&mut p.fixed).solvation_factor[0] = 0.;
    invalid.x[0] = J::ONE;
    assert!(matches!(
        charging_work(&invalid, &p, &response),
        Err(Failure::Domain(_))
    ));
}

#[test]
fn ion_free_regular_part_is_only_the_quadratic_remainder() {
    type J = Jet<f64, 4>;
    for form in [
        ElectrolyteForm::Screening,
        ElectrolyteForm::Msa,
        ElectrolyteForm::SymmetricBiMsa,
    ] {
        let mut p = salt::<J>(form);
        if form == ElectrolyteForm::SymmetricBiMsa {
            p.msa_diameter_angstrom[1] = p.msa_diameter_angstrom[2];
        }
        let face = [1., 0., 0.];
        let g = state(
            J::from_f64(300.),
            J::from_f64(40000.),
            vec![J::ONE, J::seed(0., &[1., 0.]), J::seed(0., &[0., 1.])],
        );
        let mut work = ScreeningWork::default();
        let ordinary = prepare_screening(&g, &p, &face, false, &mut work).unwrap();
        assert_eq!(ordinary.screening.mixed(), 0.);
        let field = prepare_screening(&g, &p, &face, true, &mut work).unwrap();
        let l = screening_length(300., 78.09);
        let (sum, product) = match form {
            ElectrolyteForm::Screening => (6., 0.),
            ElectrolyteForm::Msa => (9., 3.25 * 5.75),
            _ => (11.5, 5.75 * 5.75),
        };
        close(
            field.screening.mixed(),
            PI * g.r.center() * l * (l * sum + product),
        );
        assert_eq!(field.screening.get(1), 0.);
        assert!(field.primitive_density.is_none());
    }
}

#[test]
fn primitive_density_handoff_and_reused_screening_work() {
    let mut p = salt(ElectrolyteForm::Msa);
    p.msa_diameter_angstrom = vec![0., 4.75, 4.75];
    let mut work = ScreeningWork::default();
    let mut g = state(298.15, 45000., vec![0.96, 0.02, 0.02]);
    let primitive = prepare_screening(&g, &p, &g.x, false, &mut work).unwrap();
    let kappa = (4. * PI * primitive.length * g.r * 0.04).sqrt();
    let gamma = kappa / (1. + (1. + 2. * 4.75 * kappa).sqrt());
    close(primitive.inverse, gamma);
    close(
        primitive.screening,
        -gamma.powi(3) * (2. + 3. * gamma * 4.75) / (3. * PI * g.r),
    );
    Arc::make_mut(&mut p.fixed).electrolyte_form = ElectrolyteForm::SymmetricBiMsa.into();
    let pending = prepare_screening(&g, &p, &g.x, false, &mut work).unwrap();
    close(
        pending.primitive_density.unwrap(),
        primitive.screening * g.r,
    );
    assert_eq!(
        (pending.screening, pending.inverse, pending.coupling),
        (0., 0., 0.)
    );
    g.r = 0.;
    g.rho = 0.;
    let vacuum = prepare_screening(&g, &p, &g.x, false, &mut work).unwrap();
    assert!(vacuum.primitive_density.is_none());
    assert_eq!(vacuum.length, primitive.length);
    let f = Arc::make_mut(&mut p.fixed);
    f.charge_number.fill(0);
    f.permittivity_form = Declared::default();
    let inactive = prepare_screening(&g, &p, &g.x, false, &mut work).unwrap();
    assert_eq!(inactive.epsilon, 0.);
    assert_eq!(inactive.length, 0.);
}

#[test]
fn charged_state_solvent_requirement_and_ion_only_exception() {
    let mut p = salt(ElectrolyteForm::Screening);
    let g = state(300., 1000., vec![0., 0.5, 0.5]);
    let mut work = ScreeningWork::default();
    assert!(
        matches!(prepare_screening(&g,&p,&g.x,false,&mut work),Err(Failure::Domain(msg)) if msg.contains("solvent mass"))
    );
    let f = Arc::make_mut(&mut p.fixed);
    f.relative_permittivity = vec![78.09, 15., 25.];
    for form in [
        PermittivityForm::ComponentMixing,
        PermittivityForm::FullSpeciesMoleWeighting,
    ] {
        Arc::make_mut(&mut p.fixed).permittivity_form = form.into();
        let field = prepare_screening(&g, &p, &g.x, false, &mut work).unwrap();
        close(field.epsilon, 20.);
        assert!(field.screening < 0.);
    }
}

#[test]
fn gas_safe_charging_keeps_sub_ulp_susceptibility_and_competing_shells() {
    type T = Taylor<f64, 3>;
    let mut p = salt::<T>(ElectrolyteForm::ScreeningCharging);
    let f = Arc::make_mut(&mut p.fixed);
    f.permittivity_form = PermittivityForm::LocalFieldDensity.into();
    f.local_field_order = vec![0, 1, 2];
    f.local_field_dipole = vec![6.138e-30, 0., 0.];
    f.local_field_polarizability = vec![1.636e-40, 0., 0.];
    f.local_field_orientation_law = vec![
        OrientationLaw::WaterReference,
        OrientationLaw::None,
        OrientationLaw::None,
    ];
    f.local_field_reducing_volume = vec![0.; 3];
    f.charging_shell_loading_volume = vec![0.; 9];
    f.charging_shell_loading_volume[3] = 1e-4;
    f.charging_shell_thickness = vec![0.; 9];
    f.charging_shell_thickness[3] = 0.7;
    f.charging_shell_dielectric_fraction = 0.2;
    let t = 298.15;
    let slope = PARTICLES_PER_MOL * 0.96 / VACUUM_PERMITTIVITY_F_PER_M
        * (1.636e-40 + 6.138e-30_f64.powi(2) / (3. * PARTICLE_THERMAL_ENERGY_J_PER_K * t));
    let expected = -screening_length(t, 1.) * slope * 0.02 * (1. / 3.445 + 1. / 4.1);
    let at = |rho, p: &Parameters<T>| {
        let g = state(
            T::from_f64(t),
            rho,
            [0.96, 0.02, 0.02].map(T::from_f64).to_vec(),
        );
        let response = dielectric::response(
            g.t,
            g.rho,
            &g.x,
            p,
            DielectricUseMode::State,
            &mut Default::default(),
        )
        .unwrap();
        (response, charging_work(&g, p, &response).unwrap())
    };
    let mut direct = T::ZERO;
    for form in [ChargingWorkForm::DirectGasSafe, ChargingWorkForm::C1Shell] {
        Arc::make_mut(&mut p.fixed).charging_work_form = form;
        let rho = 2f64.powi(-55) / slope;
        let (response, value) = at(T::from_f64(rho), &p);
        assert_eq!(response.epsilon.center(), 1.);
        assert!(response.susceptibility.center() > 0.);
        close(value.center() / rho, expected);
        let (_, series) = at(T::seed(0., 1.), &p);
        assert_eq!(series.center(), 0.);
        close(series.derivative(1), expected);
        if form == ChargingWorkForm::DirectGasSafe {
            direct = series;
        } else {
            close(
                series.get(2) - direct.get(2),
                screening_length(t, 1.) * slope * 0.02 / 3.445 * 0.8 * 0.7 * 1e-4 * 0.96,
            );
        }
    }
    let g = state(
        T::from_f64(t),
        T::from_f64(40000.),
        vec![T::ONE, T::ZERO, T::ZERO],
    );
    let local = prepare_screening(&g, &p, &[1., 0., 0.], false, &mut Default::default()).unwrap();
    assert!(local.epsilon.center() > 1. && local.susceptibility.center() > 0.);
    assert_eq!(local.screening.center(), 0.);
}

#[test]
fn positive_series_all_actions_and_tail_at_the_cap() {
    let last = PAIRING_SERIES_LAST_M.value as i32;
    let cap = PAIRING_SERIES_MAX_B.value;
    let a = 4.25;
    assert_eq!(pair_volume(0., a).unwrap(), 0.);
    for b in [-f64::MIN_POSITIVE, cap.next_up(), f64::NAN] {
        assert!(matches!(pair_volume(b, a), Err(Failure::Domain(_))));
    }
    for b in [1., 2f64.next_down(), 2., 2f64.next_up(), 7., cap] {
        let v = pair_volume(Taylor::<f64, 6>::seed(b, 1.), Taylor::from_f64(a)).unwrap();
        for k in 0..=5 {
            // Forward sum of the differentiated radial integral. The
            // factorial and denominator are independent of the Horner form.
            let term = |m: i32| {
                let degree = 2 * m - k;
                if degree < 0 {
                    return 0.;
                }
                let factorial = (1..=degree).map(f64::from).product::<f64>();
                b.powi(degree) / (factorial * (2 * m - 3) as f64)
            };
            let sum = (2..=last).map(term).sum::<f64>();
            close(v.derivative(k as usize), 8. * PI * a.powi(3) * sum);
            if b == cap {
                let ratio = cap * cap / ((2 * last + 4 - k) * (2 * last + 3 - k)) as f64;
                assert!(ratio < 1. && term(last + 1) / ((1. - ratio) * sum) <= f64::EPSILON / 2.);
            }
        }
    }
}

#[test]
fn independent_pair_distances_contacts_and_insertion() {
    let mut p = salt(ElectrolyteForm::Screening);
    Arc::make_mut(&mut p.fixed).charge_number = vec![0, 2, -2];
    let g = state(298.15, 60000., vec![0.98, 0.01, 0.01]);
    let mut work = ScreeningWork::default();
    for form in [ElectrolyteForm::Screening, ElectrolyteForm::Msa] {
        Arc::make_mut(&mut p.fixed).electrolyte_form = form.into();
        let field = prepare_screening(&g, &p, &g.x, false, &mut work).unwrap();
        let volume = pair_volume(4. * field.length / 4.25, 4.25).unwrap();
        let strength = pair_strength(&field, 1.15, &[], &p, 1).unwrap();
        close(strength, pair_strength(&field, 1.15, &[], &p, 2).unwrap());
        let mut off = p.clone();
        off.contact_distance_angstrom.clear();
        let bare = prepare_screening(&g, &off, &g.x, false, &mut work).unwrap();
        assert_eq!(bare.screening, field.screening);
        assert_eq!(bare.epsilon, field.epsilon);
        let exponent = if form == ElectrolyteForm::Screening {
            let k = (32. * PI * field.length * g.r * 0.01).sqrt();
            -4. * field.length * k / (1. + 4.25 * k)
        } else {
            let (d, e) = (3.25_f64, 5.75_f64);
            let n = g.r * 0.01;
            let c = PI / (2. * (1. - PI * n * (d.powi(3) + e.powi(3)) / 6.));
            let u = 1. / (1. + field.inverse * d);
            let v = 1. / (1. + field.inverse * e);
            let coupling =
                c * 2. * n * (d * u - e * v) / (1. + c * n * (d.powi(3) * u + e.powi(3) * v));
            close(field.coupling, coupling);
            let qi = (2. - coupling * d * d) * u;
            let qj = (-2. - coupling * e * e) * v;
            close(
                field.inverse.powi(2),
                PI * field.length * n * (qi * qi + qj * qj),
            );
            let mut fallback = p.clone();
            fallback.msa_diameter_angstrom.clear();
            close(
                pair_strength(&field, 1.15, &p.msa_diameter_angstrom, &fallback, 1).unwrap(),
                strength,
            );
            -field.length * (qi * qj + 4.) / 4.5
        };
        close(strength, volume * 1.15 * exponent.exp());
        let insertion = state(298.15, 45000., vec![0.98, 0., 0.02]);
        let field = prepare_screening(&insertion, &p, &insertion.x, false, &mut work).unwrap();
        assert!(pair_strength(&field, 1.15, &[], &p, 1).unwrap() > 0.);
    }
    assert!(matches!(
        pair_strength(&Screening::default(), 1., &[], &p, 4),
        Err(Failure::Shape(_))
    ));
}

#[test]
fn paired_contacts_use_common_physical_diameter_and_reject_invalid_operands() {
    let mut p = salt(ElectrolyteForm::SymmetricBiMsa);
    let mut field = Screening {
        length: 7.14,
        inverse: 0.2,
        ..Default::default()
    };
    let eval = |p: &Parameters, field: &Screening<f64>, g| pair_strength(field, g, &[], p, 1);
    assert!(eval(&p, &field, 1.).is_err()); // d < a
    p.msa_diameter_angstrom = vec![0., 4.75, 4.75];
    for g in [1f64.next_down(), f64::NAN, f64::INFINITY] {
        assert!(eval(&p, &field, g).is_err());
    }
    let ratio = eval(&p, &field, 1.).unwrap() / pair_volume(7.14 / 4.25, 4.25).unwrap();
    close(
        ratio,
        (-7.14 / 4.75 * (1. - 1. / (1.0_f64 + 0.2 * 4.75).powi(2))).exp(),
    );
    field.inverse = 0.;
    close(
        eval(&p, &field, 1.).unwrap(),
        pair_volume(7.14 / 4.25, 4.25).unwrap(),
    );
    field.length = 0.;
    assert!(eval(&p, &field, 1.).is_err());
}

#[test]
fn primitive_and_dilute_point_ion_limit() {
    let mut p = salt(ElectrolyteForm::Msa);
    p.msa_diameter_angstrom.clear();
    p.screening_diameter_angstrom = vec![0., 2.8232, 2.756];
    let mut work = ScreeningWork::default();
    for xi in [1e-4, 1e-6, 1e-8, 1e-10] {
        let mut g = state(298.15, 24000., vec![1. - 2. * xi, xi, xi]);
        g.sigma = p.screening_diameter_angstrom.clone();
        Arc::make_mut(&mut p.fixed).electrolyte_form = ElectrolyteForm::Msa.into();
        let field = prepare_screening(&g, &p, &g.x, false, &mut work).unwrap();
        let primitive = field.screening * g.r;
        Arc::make_mut(&mut p.fixed).electrolyte_form = ElectrolyteForm::Screening.into();
        let dilute = prepare_screening(&g, &p, &g.x, false, &mut work)
            .unwrap()
            .screening
            * g.r;
        let n = g.r * xi;
        let k = (8. * PI * field.length * n).sqrt();
        let limit = -k.powi(3) / (12. * PI);
        let (a, b) = (g.sigma[1], g.sigma[2]);
        let size = k * k * n * (a + b) / 4.;
        let coupling =
            PI * (n * (a + b)).powi(2) / (2. * (1. - PI * n * (a.powi(3) + b.powi(3)) / 6.));
        let roundoff = 32. * f64::EPSILON * limit.abs();
        assert!((primitive - limit).abs() <= field.length * (size + coupling) + roundoff);
        assert!((primitive - dilute).abs() <= field.length * (2. * size + coupling) + roundoff);
    }
}

#[test]
fn charge_sequence_long_paths_and_reversal() {
    for n in [1, 2, 4, 8, 56, 128] {
        let mut chain = ChargeChain {
            component: 0,
            denominator: 3.,
            centers: (0..n)
                .map(|i| ChargeCenter {
                    row: 0,
                    numerator: if i % 2 == 0 { 2. } else { -2. },
                    gaussian_width: Some(0.2 + 0.003 * i as f64),
                })
                .collect(),
            links: (1..n)
                .map(|i| ChargeLink {
                    length: 1.7 + 0.01 * i as f64,
                    charged_bond: None,
                })
                .collect(),
        };
        for k in [0., 0.01, 0.3, 1.5] {
            let weight = |i: usize| {
                let c = &chain.centers[i];
                c.numerator / 3. * (-0.5 * (k * c.gaussian_width.unwrap()).powi(2)).exp()
            };
            let mut sum = 0.;
            for i in 0..n {
                sum += weight(i).powi(2);
                let mut product = 1.;
                for j in i + 1..n {
                    let t = k * chain.links[j - 1].length;
                    if t != 0. {
                        product *= t.sin() / t;
                    }
                    sum += 2. * weight(i) * weight(j) * product;
                }
            }
            let value = charge_graph::chain_form_factor(&chain, k);
            assert!((sum - value).abs() <= 1e-12 * sum.abs().max(1.));
            chain.links.reverse();
            chain.centers.reverse();
            assert!(
                (charge_graph::chain_form_factor(&chain, k) - value).abs()
                    <= 1e-12 * value.abs().max(1.)
            );
        }
    }
}

fn brine<S: Scalar>(kernel: IonMixingKernel, local: bool) -> Parameters<S> {
    let c = S::from_f64;
    Parameters {
        fixed: Arc::new(FixedParameters {
            charge_number: vec![0, 1, 2, -1],
            molar_mass_kg_per_mol: vec![0.01801528, 0.00694, 0.024305, 0.035453],
            cation_mixing: vec![IonMixing {
                participants: [0, 1, 2, 3],
                form: if local {
                    ElectrostaticMixing::Local
                } else {
                    ElectrostaticMixing::None
                },
                kernel,
                counter_ions: vec![3],
                reference_density_kg_per_m3: 500.,
                ..Default::default()
            }],
            ..Default::default()
        }),
        cation_pair_mixing: vec![c(-0.2)],
        cation_triple_mixing: vec![c(0.02)],
        ..Default::default()
    }
}
fn mixing<S: Lanes>(g: &Geometry<S>, p: &Parameters<S>, length_m: S) -> Result<S, Failure> {
    let input = MixingInputs { g, p, length_m };
    dispersion::cation_mixing(
        g.t,
        &g.x,
        p,
        g,
        |i, k, m| mixing_record(i, k, m, &input),
        |i, s, m| unequal_increment(i, s, m, &input),
    )
}

#[test]
fn liquid_plateau_dry_vapor_and_local_limits() {
    for kernel in [IonMixingKernel::L, IonMixingKernel::X] {
        for term in 1..=3 {
            type T = Taylor<f64, 5>;
            let mut p = brine::<T>(kernel, term == 3);
            if term != 1 {
                p.cation_pair_mixing[0] = T::ZERO;
            }
            if term != 2 {
                p.cation_triple_mixing[0] = T::ZERO;
            }
            let energy = |rho, x: [f64; 4]| {
                let g = state(T::from_f64(298.15), rho, x.map(T::from_f64).to_vec());
                mixing(&g, &p, T::from_f64(7e-10)).unwrap()
            };
            let wet = [0.95, 0.01, 0.01, 0.03];
            let vacuum = energy(T::seed(0., 1.), wet);
            assert!(vacuum.coefficients().iter().all(|&v| v == 0.));
            let dry = |w| energy(T::from_f64(30000.), [w, 0.2, 0.2, 0.6 - w]).center();
            assert_eq!(dry(0.), 0.);
            let power = if term == 3 { 32. } else { 16. };
            assert!((dry(2e-8) / dry(1e-8) - power).abs() < 1e-4);
            for liquid in [true, false] {
                let reduced = |d: f64| {
                    let (rho, x, power) = if liquid {
                        (
                            30000.,
                            [1. - 5. * d, d, d, 3. * d],
                            if term == 2 { 3 } else { 2 },
                        )
                    } else {
                        (d, wet, if term == 1 { 5 } else { 6 })
                    };
                    energy(T::from_f64(rho), x).center() / d.powi(power)
                };
                let (lo, mid, hi) = (reduced(1e-24), reduced(1e-20), reduced(1e-16));
                if term != 3 {
                    close(hi / lo, 1.);
                } else {
                    assert!(((lo - mid) / (mid - hi) - 1.).abs() < 1e-5 && lo.abs() > mid.abs());
                }
            }
            if kernel == IonMixingKernel::L && term != 3 {
                let plateau = energy(T::seed(40000., 40000.), wet);
                assert!(plateau.derivative(1).abs() <= 1e-12 * plateau.center().abs());
            }
        }
    }
}

#[test]
fn exact_join_support_including_reciprocal_round_trip() {
    let x = [0.875, 0.025, 0.025, 0.075];
    let t = 298.15;
    let mut p = brine(IonMixingKernel::L, false);
    let f = Arc::make_mut(&mut p.fixed);
    f.molar_mass_kg_per_mol[0] = 0.0180153;
    f.cation_mixing[0].reference_density_kg_per_m3 = 1.6236289125000003;
    assert_eq!(mixing_energy_order(t, 103., &x, &p, 0.), 5);
    assert_eq!(mixing_energy_order(t, 1. / (1. / 103.), &x, &p, 0.), 4);
    for target in [
        0.,
        -1.,
        ION_MIXING_JOIN_LOW.value,
        ION_MIXING_JOIN_HIGH.value,
    ] {
        let mut p = brine(
            if target == 0. {
                IonMixingKernel::L
            } else {
                IonMixingKernel::X
            },
            target != 0.,
        );
        let mut rho = 128.;
        let l = screening_length(t, if target == 2. { 78.09 / 2. } else { 78.09 }) * ANGSTROM_M;
        if target <= 0. {
            Arc::make_mut(&mut p.fixed).cation_mixing[0].reference_density_kg_per_m3 =
                rho * (p.fixed.molar_mass_kg_per_mol[0] * x[0]);
        } else {
            let product = if target == 2. { 2. } else { 4. };
            let wave = target / (product * l);
            let factor = 8. * PI * PARTICLES_PER_MOL * l;
            let ionic = |r: f64| r * (x[1] + 4. * x[2] + x[3]) * 0.5;
            rho = wave * wave / (factor * ionic(1.));
            for _ in 0..8 {
                let y = product * l * (factor * ionic(1. / (1. / rho))).sqrt();
                if y == target {
                    break;
                }
                rho = if y < target {
                    rho.next_up()
                } else {
                    rho.next_down()
                };
            }
            rho = 1. / (1. / rho);
        }
        for scale in [0.99, 1., 1.01, 1.] {
            assert_eq!(
                mixing_energy_order(t, 1. / (1. / (rho * scale)), &x, &p, l),
                if scale == 1. { 4 } else { 5 }
            );
        }
        if target <= 0. {
            let f = Arc::make_mut(&mut p.fixed);
            f.cation_mixing[0].kernel = IonMixingKernel::X;
            f.charge_number[2] = 1;
            assert_eq!(mixing_energy_order(t, rho, &x, &p, l), 5);
        }
    }
}

// Independent log-radius integral of x^k F^(k), with a series for the
// differentiated exponential remainder where the subtraction is ill-conditioned.
fn integral_reference(x: f64, k: i32) -> f64 {
    let integrand = |u: f64| {
        let y = u.exp();
        let q = x * (-y).exp() / y;
        let value = if q < 3. {
            let mut term = (-q).powi(k) / ((k + 1) * (k + 2) * (k + 3)) as f64;
            let mut sum = 0.;
            for n in 0..48 {
                sum += term;
                term *= -q * (n + k + 1) as f64 / ((n + 1) * (n + k + 4)) as f64;
            }
            sum
        } else {
            let e = (-q).exp();
            let mut g = (1. - e) / q;
            for j in 1..=k {
                g = j as f64 * g - q.powi(j - 1) * e;
            }
            let h = ((k + 1) as f64 * g - q.powi(k) * e) / q;
            let l = ((k + 2) as f64 * h - q.powi(k) * e) / q;
            if k % 2 == 0 {
                0.5 * (g - 2. * h + l)
            } else {
                -0.5 * (g - 2. * h + l)
            }
        };
        (-3. * y).exp() * value
    };
    let end = 60f64.ln();
    let mut start = x.min(1.).ln() - 90.;
    let mut sum = 0.;
    while start < end {
        let width = (end - start).min(2.);
        sum += width * quadrature(128, |t| integrand(start + width * t));
        start += width;
    }
    sum
}

#[test]
fn integral_actions_across_both_overlaps() {
    let mut grid = vec![1e-100, 1e-32, 1e-16, 0.02, 0.03, 24., 32.];
    grid.extend((-12..=4).map(|j| 10f64.powi(j)));
    for join in [0.5, 1., 2.] {
        for offset in [-1e-8, 0., 1e-8] {
            grid.push(join * (1. + offset));
        }
    }
    for x in grid {
        for local in [false, true] {
            let action = scaled_mixing_integral(Taylor::<f64, 5>::seed(x, x), local);
            for k in 0..=if local { 4 } else { 3 } {
                let expected = integral_reference(x, k);
                let observed = action.derivative(k as usize);
                let error = (observed / expected - 1.).abs();
                assert!(
                    error <= if k == 3 { 8e-12 } else { 1e-12 },
                    "x={x:e}, k={k}, local={local}, {observed:e} vs {expected:e}, relative error {error:e}"
                );
            }
            if x <= 1e-16 {
                close(-6. * action.center() - x.ln(), 0.4197102851378421);
            }
        }
    }
}

#[test]
fn legacy_solvent_subset_extensivity_and_slope_action() {
    type J = Jet<f64, 4>;
    let mut p = brine::<J>(IonMixingKernel::Legacy, false);
    let f = Arc::make_mut(&mut p.fixed);
    f.molar_mass_kg_per_mol.extend([0.046, 0.044]);
    f.charge_number.extend([0, 0]);
    let r = &mut f.cation_mixing[0];
    r.additional_solvents = vec![4];
    r.form = ElectrostaticMixing::Unsymmetrical;
    r.slope_law = 0;
    let extensive = |spectator: f64, scale: J| {
        let n = [0.8, 0.01, 0.01, 0.03, 0.15, spectator].map(|x| J::from_f64(x) * scale);
        let total = n.iter().fold(J::ZERO, |a, &b| a + b);
        let mut g = state(
            J::from_f64(308.15),
            J::from_f64(30000.),
            n.map(|x| x / total).to_vec(),
        );
        g.laws = vec![J::seed(0.411, &[0., 1.])];
        total * mixing(&g, &p, J::ZERO).unwrap()
    };
    let a = extensive(0., J::seed(1., &[1., 0.]));
    let b = extensive(2., J::seed(1., &[1., 0.]));
    close(a.center(), b.center());
    close(a.get(1), a.center());
    close(a.get(2), a.mixed());
    close(a.get(2), b.get(2));
    assert_ne!(a.get(2), 0.);
}

#[test]
fn sparse_triples_keep_counter_order_and_parameter_actions() {
    type J = Jet<f64, 4>;
    let mut p = brine::<J>(IonMixingKernel::L, false);
    let f = Arc::make_mut(&mut p.fixed);
    f.charge_number.push(-2);
    f.molar_mass_kg_per_mol.push(0.09606);
    f.cation_mixing[0].counter_ions.push(4);
    // A dry legacy record with an absent participant still owns slot zero.
    f.charge_number.extend([0, 1]);
    f.molar_mass_kg_per_mol.extend([0.018, 0.00694]);
    f.cation_mixing.insert(0, IonMixing::new(5, 6, 2, 3));
    p.cation_pair_mixing.insert(0, J::ZERO);
    p.cation_triple_mixing = vec![
        J::from_f64(7.),
        J::seed(0.02, &[1., 0.]),
        J::seed(-0.03, &[0., 1.]),
    ];
    for sulfate in [0., 0.005, 0.01, 0.015] {
        let x = [
            0.95 + sulfate,
            0.01,
            0.01,
            0.03 - 2. * sulfate,
            sulfate,
            0.,
            0.,
        ];
        let g = state(
            J::from_f64(298.15),
            J::from_f64(40000.),
            x.map(J::from_f64).to_vec(),
        );
        let actual = mixing(&g, &p, J::ZERO).unwrap();
        let product = x[1] * x[2] / (x[0] * p.fixed.molar_mass_kg_per_mol[0]).powi(2);
        close(actual.get(1), product * x[3]);
        close(actual.get(2), product * x[4]);
        let mut reversed = p.clone();
        Arc::make_mut(&mut reversed.fixed).cation_mixing[1]
            .counter_ions
            .reverse();
        reversed.cation_triple_mixing.swap(1, 2);
        assert_eq!(
            mixing(&g, &reversed, J::ZERO).unwrap().lanes(),
            actual.lanes()
        );
    }
}

#[test]
fn additive_contact_and_differentiated_local_length() {
    type J = Jet<f64, 4>;
    let mut p = brine::<J>(IonMixingKernel::X, true);
    let f = Arc::make_mut(&mut p.fixed);
    f.cation_mixing[0].contact = IonMixingContact::Additive;
    f.cation_mixing[0].reference_packing_fraction = 0.25;
    let mut g = state(
        J::seed(298.15, &[1., 0.]),
        J::from_f64(30000.),
        [0.95, 0.01, 0.01, 0.03].map(J::from_f64).to_vec(),
    );
    g.d = vec![
        J::from_f64(3.),
        J::seed(2.5, &[0., 1.]),
        J::from_f64(2.5),
        J::from_f64(2.5),
    ];
    g.ratio = J::from_f64(0.37);
    g.zeta[2] = J::from_f64(0.08);
    g.eta = J::from_f64(0.21);
    let eps = J::seed(78.09, &[0., 1.]);
    let l = screening_length(g.t, eps) * J::from_f64(ANGSTROM_M);
    let combined = mixing(&g, &p, l).unwrap();
    Arc::make_mut(&mut p.fixed).cation_mixing[0].form = ElectrostaticMixing::None;
    let contact = mixing(&g, &p, J::ZERO).unwrap();
    let h = g.d[1] * g.d[2] / (g.d[1] + g.d[2]);
    let contact_value = |eta: J, zeta: J| {
        let w = J::ONE / (J::ONE - eta);
        let z = h * zeta * w;
        w * (J::ONE + z) * (J::ONE + z + z)
    };
    let reference = J::from_f64(0.25);
    let ratio = contact_value(g.eta, g.zeta[2]) / contact_value(reference, reference * g.ratio);
    Arc::make_mut(&mut p.fixed).cation_mixing[0].contact = IonMixingContact::Unity;
    let plain = mixing(&g, &p, J::ZERO).unwrap();
    close(contact.get(2), (plain * ratio).get(2));
    assert_ne!(contact.get(2), 0.);
    Arc::make_mut(&mut p.fixed).cation_mixing[0].form = ElectrostaticMixing::Local;
    let local = mixing(&g, &p, l).unwrap() - plain;
    close(combined.mixed(), local.mixed());
    assert_ne!(local.mixed(), 0.);
    // Length varies as 1/(T epsilon), hence the temperature and dielectric
    // directions must agree after conversion to logarithmic derivatives.
    close(298.15 * local.get(1), 78.09 * local.get(2));
}

#[test]
fn wider_repeated_and_series_screening_actions_through_fifth_order() {
    fn energy<S: Lanes>(t: S) -> S {
        let g = state(
            t,
            S::from_f64(25000.),
            [0.96, 0.02, 0.02].map(S::from_f64).to_vec(),
        );
        let p = salt(ElectrolyteForm::MsaCharging);
        let field =
            prepare_screening(&g, &p, &[0.96, 0.02, 0.02], false, &mut Default::default()).unwrap();
        field.screening
            + charging_work(
                &g,
                &p,
                &LocalFieldResponse {
                    epsilon: field.epsilon,
                    susceptibility: field.susceptibility,
                },
            )
            .unwrap()
    }
    let t = WiderFloat::from_f64(298.15);
    let first = WiderFloat::from_f64(20.);
    let repeated = energy(Jet::<WiderFloat, 32>::seed(t, &[first; 5]));
    let series = energy(Taylor::<WiderFloat, 6>::seed(t, first));
    for order in 0..=5 {
        close(
            repeated.get((1 << order) - 1).checked_f64().unwrap(),
            series.derivative(order).checked_f64().unwrap(),
        );
    }
}
