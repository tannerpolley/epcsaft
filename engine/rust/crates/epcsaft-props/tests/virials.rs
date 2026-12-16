//! The low-density coefficients use the analytic vacuum chart.
use epcsaft_core::{
    Parameters,
    numerical_policy::DENSITY_STRUCTURE_ROUNDOFF,
    physical_constants::{NUMBER_DENSITY_PER_ANGSTROM3, PI},
};
use epcsaft_props::{
    surface::{ParameterDocument, ParameterEntry, build_parameters},
    *,
};
use std::sync::Arc;

fn fluid(energies: &[f64]) -> Parameters {
    let mut d = ParameterDocument {
        component_ids: (0..energies.len()).map(|i| format!("c{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    for (i, &energy) in energies.iter().enumerate() {
        for (field, magnitude, unit) in [
            ("charge_number", 0., "elementary-charge"),
            ("molar_mass", 18., "gram / mole"),
            ("segment_count", 1., "dimensionless"),
            ("sigma_constant", 3.5, "angstrom"),
            ("dispersion_energy_over_k", energy, "kelvin"),
        ] {
            d.entries.push(ParameterEntry {
                field: field.into(),
                identity: format!("{field}/{i}"),
                magnitude,
                unit: unit.into(),
                index: vec![i],
            })
        }
        if i == 1 {
            d.entries.push(ParameterEntry {
                field: "k_ij".into(),
                identity: "k".into(),
                magnitude: 0.,
                unit: "dimensionless".into(),
                index: vec![1, 0],
            })
        }
    }
    build_parameters(&d).unwrap()
}
fn active(family: ParameterFamily, index: usize) -> ActiveParameter {
    ActiveParameter {
        family,
        indices: vec![index],
    }
}
fn close(a: f64, b: f64) {
    assert!(
        (a - b).abs() <= 4. * DENSITY_STRUCTURE_ROUNDOFF.value * a.abs().max(b.abs()),
        "{a} != {b}"
    );
}
#[test]
fn hard_sphere_limit_and_low_density_pressure() {
    let m = HelmholtzModel::new(
        fluid(&[0.]),
        vec![active(ParameterFamily::SigmaConstant, 0)],
    )
    .unwrap();
    let v = m.virial_coefficients(300., &[1.], true, true).unwrap();
    let b = PI / 6. * NUMBER_DENSITY_PER_ANGSTROM3 * (3.5_f64 * 0.88).powi(3);
    close(v.second, 4. * b);
    close(v.third, 10. * b * b);
    close(v.fourth.unwrap(), 18. * b.powi(3));
    let col = &v.parameter_columns[0];
    close(col.second.unwrap(), 3. * v.second / 3.5);
    close(col.third.unwrap(), 6. * v.third / 3.5);
    let rho = 10.;
    let z = m
        .state(300., rho, &[1.], false, PartialHeatCapacities::Omit)
        .unwrap()
        .compressibility_factor;
    let expansion = 1. + rho * (v.second + rho * (v.third + rho * v.fourth.unwrap()));
    // Carnahan-Starling next term is 28 eta^4. Bound the higher powers
    // by evaluating the remaining geometric-series tail analytically.
    let eta = b * rho;
    let remainder = eta.powi(4) * (28. - 44. * eta + 18. * eta * eta) / (1. - eta).powi(3);
    close(z, expansion + remainder);
}
#[test]
fn thermal_and_parameter_actions_obey_reduced_temperature_scaling() {
    let m = HelmholtzModel::new(
        fluid(&[180.]),
        vec![active(ParameterFamily::DispersionEnergyOverK, 0)],
    )
    .unwrap();
    let v = m.virial_coefficients(300., &[1.], false, true).unwrap();
    let a = m
        .virial_coefficient_actions(300., &[1.], 300., &[])
        .unwrap();
    let col = &v.parameter_columns[0];
    close(a.second_action, -180. * col.second.unwrap());
    close(a.third_action, -180. * col.third.unwrap());
    assert!(v.fourth.is_none());
    assert!(
        m.virial_coefficient_actions(300., &[1.], 0., &[1.])
            .is_err()
    );
    let m = HelmholtzModel::new(fluid(&[150., 150.]), vec![]).unwrap();
    let a = m
        .virial_coefficient_actions(300., &[0.5, 0.5], 0., &[1., -1.])
        .unwrap();
    assert_eq!((a.second_action, a.third_action), (0., 0.));
}
#[test]
fn nonsmooth_columns_preserve_central_virials() {
    use VirialParameterStatus::*;
    let check = |p, x: &[f64], axis, expected| {
        let model = HelmholtzModel::new(p, vec![axis]).unwrap();
        let v = model.virial_coefficients(300., x, true, true).unwrap();
        assert!(v.second.is_finite() && v.third.is_finite() && v.fourth.unwrap().is_finite());
        let c = &v.parameter_columns[0];
        assert_eq!(c.status, expected);
        assert!(c.second.is_none() && c.third.is_none());
    };
    check(
        fluid(&[0., 180.]),
        &[0.5, 0.5],
        active(ParameterFamily::DispersionEnergyOverK, 0),
        UnlikeEnergyRoot,
    );
    // The self-pair energy product underflows while its first variation
    // remains nonzero. The center is finite and only the column is refused.
    check(
        fluid(&[f64::MIN_POSITIVE]),
        &[1.],
        active(ParameterFamily::DispersionEnergyOverK, 0),
        Nonfinite,
    );
    let mut p = fluid(&[180.]);
    p.segment_count[0] = 2.;
    p.dipole_moment_dipole_unit = vec![1.];
    Arc::make_mut(&mut p.fixed).polar_family =
        epcsaft_core::parameters::PolarFamily::DipoleDipole.into();
    Arc::make_mut(&mut p.fixed).dipole_count = vec![1.];
    check(
        p,
        &[1.],
        active(ParameterFamily::SegmentCount, 0),
        DipolarChainCap,
    );
    let mut p = fluid(&[180., 150.]);
    p.pathway_weight = vec![0., 0., 0.];
    Arc::make_mut(&mut p.fixed).pathway_loading = [0, 1];
    check(
        p,
        &[1., 0.],
        active(ParameterFamily::PathwayWeight, 1),
        UndefinedLoading,
    );
}
