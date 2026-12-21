//! Independent checks of the extensive TVn chart and coupled paired field.
use epcsaft_core::{
    Failure, Jet, Parameters, Scalar, Taylor, WiderFloat, convergence::Stop, implicit::Lanes,
    numerical_policy::DENSITY_ROOT_RESIDUAL, parameters::*,
};
use epcsaft_eos::{State, Workspace, availability, bimsa::*, energy, helmholtz::IdealRequest};
use std::sync::Arc;

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-12 * a.abs().max(b.abs()), "{a} != {b}");
}
fn input<S: Scalar>(p: S, m: S, k: S) -> PairedInputs<S> {
    PairedInputs {
        positive: p,
        negative: m,
        lambda: S::from_f64(7.),
        diameter: S::from_f64(4.),
        strength: k,
    }
}

#[test]
fn independent_free_and_bound_populations() {
    for (p, m, k) in [
        (0.001, 0.001, 0.),
        (0., 0.001, 200.),
        (0.001, 0., 200.),
        (0.001, 0.0007, 200.),
        (0.001, 0.001, 1e15),
    ] {
        let i = input(p, m, k);
        let mut work = PairedWork::default();
        let b = paired_field(&i, &mut work).unwrap();
        let root = work.root.unwrap();
        assert_eq!(root.convergence.stop, Stop::Converged);
        assert_eq!(
            root.convergence.iterations + 1,
            root.convergence.evaluations
        );
        assert_eq!(root.convergence.criterion, Some(DENSITY_ROOT_RESIDUAL));
        assert!(root.slope > 0. && root.lower <= b.u && b.u <= root.upper);
        assert!(root.scaled_residual <= DENSITY_ROOT_RESIDUAL.value);
        let h = 1. + b.u;
        let delta = k * ((7. / 4.) * (1. / (h * h) - 1.)).exp();
        let diff = (p - m) * 0.5;
        if p * m > 0. {
            close(b.bonds, delta * (b.free_mean + diff) * (b.free_mean - diff));
        }
        close(b.bonds + b.free_mean, (p + m) * 0.5);
        close(
            b.u * b.u * h.powi(3),
            2. * std::f64::consts::PI * 7. * 16. * ((p + m) * 0.5 * b.u + b.free_mean),
        );
        if p * m * k == 0. {
            assert_eq!(b.bonds, 0.);
            close(b.u, b.unpaired);
            assert_eq!(b.change, 0.);
        } else {
            assert!(b.u < b.unpaired && b.change > 0.);
        }
        if k > 1e10 {
            assert!(b.free_mean > 0. && b.free_mean < 1e-8);
        }
    }
}

#[test]
fn weak_limit_keeps_strength_tangent_and_wider_density() {
    type J = Jet<f64, 4>;
    let i = input(
        J::from_f64(0.001),
        J::from_f64(0.001),
        J::seed(0., &[1., 1.]),
    );
    let b = paired_field(&i, &mut Default::default()).unwrap();
    assert_eq!(b.u.center(), b.unpaired.center());
    assert!(b.u.get(1) < 0. && b.bonds.get(1) > 0.);
    assert_eq!(b.change.get(1), 0.);
    assert!(b.change.mixed() > 0.);
    type W = WiderFloat;
    let c = W::ONE.scalbn(-1200);
    let b = paired_field(&input(c, c, W::ZERO), &mut Default::default()).unwrap();
    assert!(b.u > W::ZERO && b.u == b.unpaired && b.free_mean == c);
}

#[test]
fn implicit_lanes_and_failure_retain_solved_degrees() {
    type T = Taylor<f64, 6>;
    type J = Jet<f64, 32>;
    fn run<S: Lanes<Real = f64>>(z: S) -> PairedField<S> {
        let p = S::from_f64(0.001);
        let i = input(
            p * (S::ONE + z + z * z),
            p * (S::ONE - z),
            S::from_f64(200.),
        );
        let mut w = PairedWork::default();
        let b = paired_field(&i, &mut w).unwrap();
        let residual = field(b.u, &i).residual;
        for lane in 0..S::COUNT {
            assert!(w.scaled_residual.get(lane) <= DENSITY_ROOT_RESIDUAL.value);
            assert!(residual.get(lane).abs() <= 1e-12 * b.u.center());
        }
        b
    }
    let series = run(T::seed(0., 1.));
    let mixed = run(J::seed(0., &[1.; 5]));
    for i in 0..32 {
        let d = J::degree(i);
        close(series.u.derivative(d), mixed.u.get(i));
        close(series.bonds.derivative(d), mixed.bonds.get(i));
        close(series.change.derivative(d), mixed.change.get(i));
    }
    let mut w = PairedWork::default();
    let mut i = input(T::seed(0.001, 0.001), T::from_f64(0.001), T::from_f64(200.));
    let good = paired_field(&i, &mut w).unwrap();
    i.strength.set(4, f64::NAN);
    assert!(paired_field(&i, &mut w).is_err());
    assert_eq!(&good.u.coefficients()[..4], &w.u.coefficients()[..4]);
    assert!(w.residual.get(4).is_nan());
    i.positive = T::from_f64(-1.);
    assert!(matches!(paired_field(&i, &mut w), Err(Failure::Domain(_))));
    assert!(w.root.is_none());
}

fn salt<S: Scalar>() -> Parameters<S> {
    let v = |a: &[f64]| a.iter().copied().map(S::from_f64).collect();
    let mut p = Parameters {
        segment_count: v(&[1.2, 1., 1.]),
        sigma_constant: v(&[2.8, 2.85, 2.75]),
        dispersion_energy_over_k: v(&[340., 230., 170.]),
        k_ij: vec![S::ZERO; 9],
        l_ij: vec![S::ZERO; 9],
        packing_diameter_angstrom: v(&[0., 2.5, 2.4]),
        msa_diameter_angstrom: v(&[0., 4.75, 4.75]),
        ion_suppression_coefficient: vec![S::ZERO; 3],
        association_energy_over_k: vec![S::ZERO; 4],
        association_volume: vec![S::ZERO; 4],
        contact_distance_angstrom: v(&[0., 3.5, 3.5, 0.]),
        ..Default::default()
    };
    let f = Arc::make_mut(&mut p.fixed);
    f.charge_number = vec![0, 1, -1];
    f.molar_mass_kg_per_mol = vec![0.018, 0.023, 0.035];
    f.relative_permittivity = vec![78., 0., 0.];
    f.electrolyte_form = ElectrolyteForm::SymmetricBiMsa.into();
    f.permittivity_form = PermittivityForm::IonSuppression.into();
    f.ionic_dispersion = IonicDispersion::ExcludeSameSign.into();
    f.site_component = vec![1, 2];
    f.site_multiplicity = vec![1, 1];
    f.association_active = vec![0, ASSOCIATION_ION_PAIR_EDGE, ASSOCIATION_ION_PAIR_EDGE, 0];
    p
}
fn mechanical<S: Scalar>() -> IdealRequest<S> {
    IdealRequest {
        density_scale: S::ONE,
        clamp: true,
        intervals: None,
        pressure: 1e5,
    }
}

#[test]
fn transverse_site_and_field_contractions() {
    type J = Jet<f64, 4>;
    let mut p = salt::<J>();
    // Equal packing diameters hold the contact fixed under charge exchange.
    p.packing_diameter_angstrom[2] = p.packing_diameter_angstrom[1];
    for (plus, minus) in [(0.025, 0.025), (0.03, 0.02)] {
        for axis in 0..3 {
            let d = if axis == 0 { 0.01 } else { 0. };
            let s = State::new(
                J::from_f64(310.),
                J::from_f64(1. / 24000.),
                vec![
                    J::from_f64(0.95),
                    J::seed(plus, &[d, d]),
                    J::seed(minus, &[-d, -d]),
                ],
            );
            for (slot, seed) in [(1, axis == 1), (2, axis == 1)] {
                p.contact_distance_angstrom[slot] = J::seed(3.5, &[f64::from(seed); 2]);
            }
            for slot in [1, 2] {
                p.msa_diameter_angstrom[slot] = J::seed(4.75, &[f64::from(axis == 2); 2]);
            }
            let mut w = Workspace::default();
            let result = energy(&s, &p, &mut w).unwrap();
            let inputs = w.inputs.unwrap();
            let b = field(w.paired.u, &inputs);
            assert!(result.residual.mixed() != 0.);
            for (density, x) in [inputs.positive, inputs.negative]
                .into_iter()
                .zip(result.site_fraction)
            {
                let bonded = density * (J::ONE - x);
                for i in 0..4 {
                    assert!(
                        (bonded.get(i) - b.bonds.get(i)).abs() <= 1e-12 * inputs.positive.center()
                    );
                }
            }
            if axis == 0 && plus == minus {
                assert_eq!(w.paired.u.get(1), 0.);
                assert!(w.paired.u.mixed() > 0.);
            }
        }
    }
}

#[test]
fn extensive_scaling_permutation_and_lower_order_retention() {
    let mut p = salt();
    let mut s = State::new(310., 1. / 24000., vec![0.95, 0.03, 0.02]);
    s.ideal = Some(mechanical());
    let mut w = Workspace::default();
    let a = energy(&s, &p, &mut w).unwrap();
    s.volume *= 3.;
    for n in &mut s.amounts {
        *n *= 3.;
    }
    let b = energy(&s, &p, &mut w).unwrap();
    close(b.residual, 3. * a.residual);
    close(b.total.unwrap(), 3. * a.total.unwrap());
    close(b.screening, a.screening);
    s.amounts.swap(1, 2);
    for v in [
        &mut p.sigma_constant,
        &mut p.dispersion_energy_over_k,
        &mut p.packing_diameter_angstrom,
    ] {
        v.swap(1, 2);
    }
    let f = Arc::make_mut(&mut p.fixed);
    f.charge_number.swap(1, 2);
    f.molar_mass_kg_per_mol.swap(1, 2);
    f.site_component.swap(0, 1);
    let permuted = energy(&s, &p, &mut w).unwrap();
    close(b.residual, permuted.residual);
    s.order = 6;
    let status = availability(&s, &p, &mut w).unwrap();
    assert!(matches!(
        status.status,
        Err(Failure::Unavailable { order: 6, .. })
    ));
    assert_eq!(w.last.unwrap().residual, permuted.residual);
}

#[test]
fn last_terms_commit_only_completed_points_and_clear_optional_fields() {
    let mut p = salt::<f64>();
    let mut s = State::new(310., 1. / 24000., vec![0.95, 0.03, 0.02]);
    s.ideal = Some(mechanical());
    let mut w = Workspace::default();
    let prior = energy(&s, &p, &mut w).unwrap();
    assert_eq!(prior.site_fraction.len(), 2);
    assert!(prior.ideal.is_some() && prior.total.is_some() && prior.ideal_thermal.is_none());

    // Reject a new point in dispersion, after solving its association sites.
    s.ideal = None;
    s.volume *= 2.;
    p.k_ij.clear();
    assert!(matches!(
        energy(&s, &p, &mut w),
        Err(Failure::Shape("k_ij"))
    ));
    let last = w.last.as_ref().unwrap();
    assert_ne!(w.association.sites, prior.site_fraction);
    assert_eq!(last.site_fraction, prior.site_fraction);
    assert_eq!(last.total, prior.total);
    assert_eq!(last.response.screening, prior.response.screening);

    // A successful site-free evaluation must replace both optional outputs
    // and the support status, even when their storage was previously populated.
    Arc::make_mut(&mut p.fixed).ideal_gas = true;
    let gas = energy(&s, &p, &mut w).unwrap();
    // Cycle back to the first buffer, which previously held a complete
    // electrolyte point with sites and an ideal request.
    assert!(gas.site_fraction.is_empty() && gas.total.is_none());
    let gas = energy(&s, &p, &mut w).unwrap();
    assert!(gas.site_fraction.is_empty());
    assert!(gas.ideal.is_none() && gas.ideal_mechanical.is_none() && gas.total.is_none());
    assert!(gas.availability.status.is_ok() && gas.availability.total.is_none());
    assert_eq!(
        [gas.residual, gas.association, gas.response.screening],
        [0.; 3]
    );
}

#[test]
fn ideal_derivatives_and_absent_reference() {
    type J = Jet<f64, 4>;
    let mut p = Parameters::<J>::default();
    let f = Arc::make_mut(&mut p.fixed);
    f.ideal_gas = true;
    f.molar_mass_kg_per_mol = vec![0.018, 0.035];
    let mut s = State::new(
        J::from_f64(310.),
        J::seed(0.002, &[1., 0.]),
        vec![J::seed(0.4, &[0., 1.]), J::from_f64(0.6)],
    );
    s.ideal = Some(mechanical());
    let mut w = Workspace::default();
    let a = energy(&s, &p, &mut w).unwrap();
    assert_eq!(a.residual.lanes(), &[0.; 4]);
    let ideal = a.total.unwrap();
    close(ideal.get(1), -500.);
    close(ideal.get(2), 200_f64.ln());
    close(ideal.mixed(), -500.);
    s.ideal.as_mut().unwrap().intervals = Some(vec![vec![], vec![]]);
    let b = energy(&s, &p, &mut w).unwrap();
    assert!(b.ideal.is_none() && b.total.is_none() && b.ideal_mechanical.is_some());
    assert!(matches!(
        b.availability.ideal_failure,
        Some(Failure::Unavailable { .. })
    ));
}

#[test]
fn wider_reuse_repeats_value_gradient_and_full_hessian() {
    type W = WiderFloat;
    type J = Jet<W, 4>;
    // Same aqueous packet and A/B/A centers as association_refinement_checks.
    let mut p = salt::<J>();
    let values = |v: &[f64]| v.iter().copied().map(J::from_f64).collect::<Vec<_>>();
    p.segment_count = values(&[1.2047, 1., 1.]);
    p.sigma_constant = values(&[2.7927, 2.8232, 2.756]);
    p.sigma_term_amplitude = values(&[10.11, -1.417]);
    p.dispersion_energy_over_k = values(&[353.95, 230., 170.]);
    p.packing_diameter_angstrom = values(&[0., 2.484416, 2.42528]);
    p.screening_diameter_angstrom = p.packing_diameter_angstrom.clone();
    p.charging_diameter_angstrom = values(&[0., 3.445, 4.1]);
    p.msa_diameter_angstrom.clear();
    p.contact_distance_angstrom.clear();
    p.ion_suppression_coefficient = values(&[0., 7.01, 7.01]);
    p.ionic_region_relative_permittivity = J::from_f64(8.);
    p.association_energy_over_k = values(&[0., 2425.7, 2425.7, 0.]);
    p.association_volume = values(&[0., 0.04509, 0.04509, 0.]);
    p.k_ij = values(&[0., -0.3, 0., -0.3, 0., 0.8, 0., 0.8, 0.]);
    let f = Arc::make_mut(&mut p.fixed);
    f.molar_mass_kg_per_mol = vec![0.0180153, 0.02298977, 0.0354527];
    f.sigma_term_component = vec![0, 0];
    f.sigma_term_exponent = vec![-0.01775, -0.01146];
    f.solvation_factor = vec![1.5, 1., 1.];
    f.relative_permittivity[0] = 78.09;
    f.electrolyte_form = ElectrolyteForm::ScreeningCharging.into();
    f.site_component = vec![0, 0];
    f.association_active = vec![0, 1, 1, 0];
    let mut work = Workspace::default();
    let mut evaluate = |t: f64, rho: f64, amounts: [f64; 3]| {
        let mut out = vec![];
        for i in 0..5 {
            for j in i..5 {
                let v = [t, 1. / rho, amounts[0], amounts[1], amounts[2]];
                let seed = |k: usize| {
                    J::seed(
                        W::from_f64(v[k]),
                        &[
                            W::from_f64(f64::from(k == i) * v[k] / 16.),
                            W::from_f64(f64::from(k == j) * v[k] / 16.),
                        ],
                    )
                };
                let s = State::new(seed(0), seed(1), (2..5).map(seed).collect());
                let result = energy(&s, &p, &mut work).unwrap();
                let r = work.association.diagnostics.refinement.as_ref().unwrap();
                assert!(matches!(r.stop, Stop::Converged | Stop::ConvergedToFloor));
                assert!(r.residual <= r.floor.unwrap());
                let [value, di, dj, hessian] = *result.residual.lanes();
                let si = W::from_f64(v[i] / 16.);
                let sj = W::from_f64(v[j] / 16.);
                out.push([value, di / si, dj / sj, hessian / (si * sj)]);
            }
        }
        out
    };
    let a = evaluate(298.15, 54000., [0.95, 0.025, 0.025]);
    let b = evaluate(330., 43000., [0.75, 0.125, 0.125]);
    assert_ne!(a, b);
    assert_eq!(a, evaluate(298.15, 54000., [0.95, 0.025, 0.025]));
}

#[test]
fn triple_offsets_survive_the_full_assembly() {
    let mut p = Parameters {
        segment_count: vec![1.; 6],
        sigma_constant: vec![3.; 6],
        dispersion_energy_over_k: vec![200.; 6],
        k_ij: vec![0.; 36],
        l_ij: vec![0.; 36],
        packing_diameter_angstrom: vec![2.5; 6],
        screening_diameter_angstrom: vec![3.; 6],
        ion_suppression_coefficient: vec![0.; 6],
        cation_pair_mixing: vec![0.; 2],
        cation_triple_mixing: vec![0.01, 0.02, 0.05],
        ..Default::default()
    };
    let f = Arc::make_mut(&mut p.fixed);
    f.molar_mass_kg_per_mol = vec![0.018; 6];
    f.charge_number = vec![0, 1, 1, 1, -1, -1];
    f.relative_permittivity = vec![78., 0., 0., 0., 0., 0.];
    f.permittivity_form = PermittivityForm::IonSuppression.into();
    f.electrolyte_form = ElectrolyteForm::Screening.into();
    f.ionic_dispersion = IonicDispersion::ExcludeSameSign.into();
    let record = |j, counter_ions| IonMixing {
        participants: [0, 1, j, -1],
        kernel: IonMixingKernel::L,
        form: ElectrostaticMixing::None,
        counter_ions,
        reference_density_kg_per_m3: 100.,
        ..Default::default()
    };
    f.cation_mixing = vec![record(2, vec![4, 5]), record(3, vec![5])];
    let s = State::new(310., 1. / 20000., vec![0.8, 0.04, 0.03, 0.03, 0.06, 0.04]);
    let mut w = Workspace::default();
    let a = energy(&s, &p, &mut w).unwrap();
    let expected = |last: f64| {
        0.04 * (0.03 * (0.06 * 0.01 + 0.04 * 0.02) + 0.03 * 0.04 * last) / (0.8 * 0.018_f64).powi(2)
    };
    close(a.cation_mixing, expected(0.05));
    // Planted offset defect reads the second counter of record 0 twice.
    assert!((a.cation_mixing - expected(0.02)).abs() > 1e-12 * a.cation_mixing.abs());
    Arc::make_mut(&mut p.fixed).cation_mixing.clear();
    p.cation_pair_mixing.clear();
    p.cation_triple_mixing.clear();
    let off = energy(&s, &p, &mut w).unwrap();
    close(a.residual, off.residual + expected(0.05));
}

#[test]
fn endpoint_and_ionic_refusals_leave_independent_parts_available() {
    use epcsaft_eos::ideal::{Anchor, Correlation, Form, Interval};
    type J = Jet<f64, 2>;
    let p = salt::<J>();
    let mut work = Workspace::default();
    let mut s = State::new(
        J::seed(300., &[1.]),
        J::from_f64(1. / 24000.),
        vec![J::ONE, J::ZERO, J::ZERO],
    );
    let mut request = mechanical();
    request.intervals = Some(vec![
        vec![Interval {
            lower: 300.,
            upper: 400.,
            lower_inclusive: true,
            upper_inclusive: true,
            correlation: Correlation {
                source_pressure: 1e5,
                form: Form::Polynomial(
                    vec![30.],
                    Anchor {
                        t: 300.,
                        h: 0.,
                        s: 0.
                    }
                )
            }
        }];
        3
    ]);
    s.ideal = Some(request);
    let a = energy(&s, &p, &mut work).unwrap();
    assert!(a.residual.get(1).is_finite() && a.ideal_mechanical.is_some() && a.total.is_none());
    assert_eq!(a.availability.ideal, Some(0));
    assert!(
        matches!(a.availability.ideal_failure,Some(Failure::Unavailable{cause,..}) if cause=="ThermalBoundary")
    );
    s.temperature = J::from_f64(310.);
    let interior = energy(&s, &p, &mut work).unwrap();
    assert!(interior.ideal_thermal.is_some() && interior.total.is_some());
    s.amounts[1] = J::seed(0., &[1.]);
    s.touched = vec![1];
    assert!(
        matches!(energy(&s,&p,&mut work),Err(Failure::Unavailable{cause,..}) if cause=="IonicInsertion")
    );
    s.regular = true;
    let regular = energy(&s, &p, &mut work).unwrap();
    assert!(
        regular.residual.get(1).is_finite() && regular.ideal.is_none() && regular.total.is_none()
    );
    assert!(work.paired.root.is_none());
}

#[test]
fn assembled_repeated_paths_and_tied_contacts() {
    type J = Jet<f64, 32>;
    type T = Taylor<f64, 6>;
    fn evaluate<S: Lanes<Real = f64>>(z: S) -> [S; 4] {
        let mut p = salt();
        let a = S::from_f64(3.5) + z * S::from_f64(0.1);
        p.contact_distance_angstrom[1] = a;
        p.contact_distance_angstrom[2] = a;
        let s = State::new(
            S::from_f64(310.) + z,
            S::from_f64(1. / 24000.) / (S::ONE + z),
            vec![S::from_f64(0.95), S::from_f64(0.025), S::from_f64(0.025)],
        );
        let mut w = Workspace::default();
        let t = energy(&s, &p, &mut w).unwrap();
        p.contact_distance_angstrom[1] = S::from_f64(3.5);
        assert!(matches!(
            energy(&s, &p, &mut w),
            Err(Failure::Declaration(..))
        ));
        [t.residual, t.association, t.screening, t.site_fraction[0]]
    }
    let jets = evaluate(J::seed(0., &[1.; 5]));
    let series = evaluate(T::seed(0., 1.));
    for (jet, t) in jets.into_iter().zip(series) {
        for mask in 0..32 {
            close(jet.get(mask), t.derivative(J::degree(mask)));
        }
    }
}

#[test]
fn local_field_energy_follows_component_ids() {
    let mut p = salt::<f64>();
    p.association_energy_over_k.clear();
    p.association_volume.clear();
    p.contact_distance_angstrom.clear();
    p.msa_diameter_angstrom.clear();
    p.screening_diameter_angstrom = vec![0., 3., 3.];
    p.charging_diameter_angstrom = vec![0., 3.45, 4.1];
    let f = Arc::make_mut(&mut p.fixed);
    f.site_component.clear();
    f.site_multiplicity.clear();
    f.association_active.clear();
    f.relative_permittivity.fill(0.);
    f.electrolyte_form = ElectrolyteForm::ScreeningCharging.into();
    f.permittivity_form = PermittivityForm::LocalFieldDensityIonSuppression.into();
    f.charging_work_form = ChargingWorkForm::DirectGasSafe;
    f.local_field_order = vec![0, 1, 2];
    f.local_field_orientation_law = vec![
        OrientationLaw::WaterReference,
        OrientationLaw::None,
        OrientationLaw::None,
    ];
    f.local_field_dipole = vec![6.138e-30, 0., 0.];
    f.local_field_polarizability = vec![1.636e-40, 0., 0.];
    f.local_field_reducing_volume = vec![0.; 3];
    f.local_field_suppression_volume = vec![0., 0.0001, 0.0001, 0.0001, 0., 0., 0.0001, 0., 0.];

    let mut s = State::new(310., 1. / 24000., vec![1., 0.1, 0.1]);
    s.ideal = Some(mechanical());
    let raw = s.amounts.iter().sum::<f64>();
    let canonical = s.amounts.iter().rev().sum::<f64>();
    assert_eq!(raw.to_bits().abs_diff(canonical.to_bits()), 1);
    let mut w = Workspace::default();
    let a = energy(&s, &p, &mut w).unwrap();
    assert_eq!(w.geometry.rho.to_bits(), (canonical / s.volume).to_bits());

    s.amounts.reverse();
    for v in [
        &mut p.segment_count,
        &mut p.sigma_constant,
        &mut p.dispersion_energy_over_k,
        &mut p.packing_diameter_angstrom,
        &mut p.screening_diameter_angstrom,
        &mut p.charging_diameter_angstrom,
    ] {
        v.reverse();
    }
    let f = Arc::make_mut(&mut p.fixed);
    f.charge_number.reverse();
    f.molar_mass_kg_per_mol.reverse();
    f.local_field_order.reverse();
    f.local_field_orientation_law.reverse();
    f.local_field_dipole.reverse();
    f.local_field_polarizability.reverse();
    f.local_field_suppression_volume.reverse();
    let b = energy(&s, &p, &mut w).unwrap();
    for (name, x, y) in [
        ("total", a.total.unwrap(), b.total.unwrap()),
        ("residual", a.residual, b.residual),
        ("charging", a.charging, b.charging),
        ("screening", a.screening, b.screening),
        ("dielectric", a.response.epsilon, b.response.epsilon),
    ] {
        assert_eq!(x.to_bits(), y.to_bits(), "{name}: {x} vs {y}");
    }
    for order in [vec![0, 1], vec![0, 1, 3], vec![0, 1, 1]] {
        Arc::make_mut(&mut p.fixed).local_field_order = order;
        assert!(matches!(
            energy(&s, &p, &mut w),
            Err(Failure::Shape("local field order"))
        ));
    }
}
