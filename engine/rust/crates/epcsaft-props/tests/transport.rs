//! Independent formula checks on original synthetic records.
use epcsaft_core::physical_constants::*;
use epcsaft_props::{
    ActiveParameter, HelmholtzModel, ParameterFamily as F, PropertyActionStatus as Status,
    PropertyObservable::*,
    surface::{ParameterDocument, ParameterEntry, build_parameters, fitted_document},
};
fn doc(n: usize) -> ParameterDocument {
    let mut d = ParameterDocument {
        component_ids: (0..n).map(|i| format!("c{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        electrolyte_choice: "none".into(),
        polar_choice: "none".into(),
        permittivity_choice: "none".into(),
        ..Default::default()
    };
    for i in 0..n {
        for (field, value, unit) in [
            ("charge_number", 0., "elementary-charge"),
            ("segment_count", [3., 1.][i], "dimensionless"),
            ("sigma_constant", [3.7, 3.1][i], "angstrom"),
            ("dispersion_energy_over_k", [200., 150.][i], "kelvin"),
            ("molar_mass", [45., 19.][i], "gram / mole"),
        ] {
            d.entries.push(ParameterEntry {
                field: field.into(),
                identity: format!("{i}/{field}"),
                index: vec![i],
                magnitude: value,
                unit: unit.into(),
            })
        }
    }
    if n == 2 {
        d.entries.push(ParameterEntry {
            field: "k_ij".into(),
            identity: "pair".into(),
            index: vec![0, 1],
            magnitude: 0.02,
            unit: "dimensionless".into(),
        })
    }
    d
}
fn row(d: &mut ParameterDocument, i: usize, form: &str, slots: &[&str], v: &[f64]) {
    let rule = if form == "internal_switch" {
        "R6.B2_122_common"
    } else {
        ""
    };
    let identity = format!(
        "synthetic|case{i}|unknown|pc-saft|{rule}|,,,|{0}|{0}",
        d.eos_fingerprint()
    );
    for (slot, &value) in slots.iter().zip(v) {
        d.entries.push(ParameterEntry {
            field: format!("transport.{form}.{slot}"),
            index: vec![i],
            identity: identity.clone(),
            magnitude: value,
            unit: "dimensionless".into(),
        })
    }
}
fn same(a: f64, b: f64) {
    assert!(
        a.is_finite() && b.is_finite() && (a - b).abs() <= 1e-10 * a.abs().max(b.abs()),
        "{a} != {b}"
    )
}
fn omega(t: f64) -> f64 {
    1.16145 / t.powf(0.14874) + 0.52487 / ((0.7732 * t).exp()) + 2.16178 / ((2.43787 * t).exp())
        - 0.0006435 * t.powf(0.14874) * (18.0323 / t.powf(0.7683) - 7.27371).sin()
}
#[test]
fn common_switch_distinguishes_mole_and_segment_weights() {
    let mut d = doc(2);
    let names = ["A", "B", "C", "D"];
    row(
        &mut d,
        0,
        "internal_switch",
        &names,
        &[0.12, -0.2, 0.8, 0.3],
    );
    row(
        &mut d,
        1,
        "internal_switch",
        &names,
        &[-0.3, -0.9, 0.35, -0.1],
    );
    let m = HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap();
    let rows = m
        .density_actions(
            300.,
            3200.,
            &[0.25, 0.75],
            &[ResidualEntropy, ThermalConductivity, SelfDiffusion],
            &[],
        )
        .unwrap()
        .results;
    let s = rows[0].value.unwrap() / (1.5 * GAS_CONSTANT_J_PER_MOL_K);
    let reference = |m: f64, mass: f64, d: f64, e: f64, entropy: f64| {
        let u = 300. / (m * e);
        0.083235 * (300. * m / mass).sqrt() / (d * d * omega(300. / e))
            + 1e-5
                * m
                * m
                * d
                * d
                * d
                * e
                * (0.0470581 * u * u - 0.0167141 * u)
                * (2. * entropy).exp()
    };
    let mix = |a: f64, b: f64| {
        let phi = |ratio: f64, mass: f64| {
            (1. + ratio.sqrt() / mass.powf(0.25)).powi(2) / (8. + 8. * mass).sqrt()
        };
        a / (1. + 3. * phi(a / b, 45. / 19.)) + 3. * b / (3. + phi(b / a, 19. / 45.))
    };
    let base = mix(
        reference(3., 45., 3.7, 200., s),
        reference(1., 19., 3.1, 150., s),
    );
    let log = 0.25 * (0.12 + 0.3 * s * s)
        + 0.75 * (-0.3 - 0.1 * s * s)
        + 0.5 * (-1.1 * s + 1.15 * (1. - s.exp()));
    same(rows[1].value.unwrap(), base * log.exp());
    assert!(
        (base
            - mix(
                reference(3., 45., 3.7, 200., s / 2.),
                reference(1., 19., 3.1, 150., 1.5 * s)
            ))
        .abs()
            > base * 1e-3
    );
    assert_eq!(rows[2].component, Some(0));
    assert_eq!(rows[3].component, Some(1));
    assert!(
        rows[2..]
            .iter()
            .all(|r| r.status == Status::CentralPropertyUnavailable
                && r.diagnostic.is_some()
                && r.value.is_none())
    );
}
#[test]
fn pure_limits_forms_and_fitted_slots() {
    for five in [false, true] {
        let mut d = doc(1);
        let visc = if five {
            "segment_cubic"
        } else {
            "molecular_cubic"
        };
        row(
            &mut d,
            0,
            visc,
            &["A", "B", "C", "D"],
            &[0.1, -0.3, 0.25, -0.05],
        );
        if five {
            row(
                &mut d,
                0,
                "self_five_term",
                &["A", "B", "C", "D4", "E8"],
                &[-0.2, 0.4, 0.7, 0.3, 0.1],
            )
        } else {
            row(&mut d, 0, "self_cubic", &["a", "b", "c"], &[-0.2, 0.4, 0.7])
        }
        let active = vec![
            ActiveParameter {
                family: F::SelfDiffusion,
                indices: vec![if five { 4 } else { 2 }],
            },
            ActiveParameter {
                family: F::SegmentCount,
                indices: vec![0],
            },
        ];
        let model = HelmholtzModel::new(build_parameters(&d).unwrap(), active).unwrap();
        let fitted = model.with_active_values(&[0.77, 2.7]).unwrap();
        let rebuilt = build_parameters(&fitted_document(&d, fitted.parameters()).unwrap()).unwrap();
        assert_eq!(rebuilt.self_diffusion.last(), Some(&0.77));
        assert_eq!(rebuilt.segment_count, [2.7]);
        for row in &rebuilt.fixed.properties.rows {
            assert_eq!(row.origin_eos_fingerprint, d.eos_fingerprint());
            assert_ne!(row.fingerprint, row.origin_eos_fingerprint);
        }
        for rho in [1e-9, 5000.] {
            let q = model
                .density_actions(
                    300.,
                    rho,
                    &[1.],
                    &[Viscosity, SelfDiffusion, ResidualEntropy],
                    &[],
                )
                .unwrap()
                .results;
            let s = q[2].value.unwrap() / (3. * GAS_CONSTANT_J_PER_MOL_K);
            let t = 1.5_f64;
            let w = 1.06036 / t.powf(0.15610)
                + 0.193 / (0.47635 * t).exp()
                + 1.03587 / (1.52996 * t).exp()
                + 1.76474 / (3.89411 * t).exp();
            let sigma2 = (3.7 * ANGSTROM_M).powi(2);
            let eta = 5.
                * (0.045 * PARTICLE_THERMAL_ENERGY_J_PER_K * 300. / (PI * PARTICLES_PER_MOL))
                    .sqrt()
                / (16. * sigma2 * omega(t));
            let reduced = if rho < 1. { 0. } else { s };
            let factor = if five { 3_f64.sqrt() } else { 1. };
            same(
                q[0].value.unwrap() * factor / eta,
                (0.1 - 0.3 * reduced + 0.25 * reduced.powi(2) - 0.05 * reduced.powi(3)).exp(),
            );
            let d0 = 3. * (GAS_CONSTANT_J_PER_MOL_K * 300. / (PI * 0.045)).sqrt()
                / (8. * PARTICLES_PER_MOL * sigma2 * w);
            let s = reduced;
            let exponent = if five {
                -0.2 + 0.4 * s - 0.7 * (1. - s.exp()) * s * s - 0.3 * s.powi(4) - 0.1 * s.powi(8)
            } else {
                -0.2 - 0.4 * (1. - s.exp()) * s * s + 0.7 * s.powi(3)
            };
            same(rho * q[1].value.unwrap(), d0 * exponent.exp() / factor)
        }
    }
}

#[test]
fn stale_native_source_and_pair_identity() {
    use epcsaft_props::actions::RowLayout;
    let pairs: Vec<_> = RowLayout::UnorderedPair
        .rows(3)
        .map(|row| row.pair.unwrap())
        .collect();
    assert_eq!(pairs, [(0, 1), (0, 2), (1, 2)]);
    let mut d = doc(1);
    row(
        &mut d,
        0,
        "molecular_cubic",
        &["A", "B", "C", "D"],
        &[0.1, -0.3, 0.25, -0.05],
    );
    let mut p = build_parameters(&d).unwrap();
    p.sigma_constant[0] += 0.05;
    assert!(HelmholtzModel::new(p, vec![]).is_err());
}

// Schmitt, Hasse & Stephan (2025), doi:10.1038/s41467-025-57780-z, CC BY 4.0.
// SI Table 2 and Source Data Figs. 5a, 7a,b. Values below in 10^-9 m²/s.
// The framework case uses EntropyScaling.jl 107f9b88 test_framework.jl.
fn binary_model(molecules: [[f64; 4]; 2], coeff: &[[f64; 2]], source: &str) -> HelmholtzModel {
    let mut d = doc(2);
    for e in &mut d.entries {
        let [m, sigma, energy, mass] = molecules[e.index[0]];
        e.magnitude = match e.field.as_str() {
            "segment_count" => m,
            "sigma_constant" => sigma,
            "dispersion_energy_over_k" => energy,
            "molar_mass" => mass,
            _ => 0.,
        };
    }
    let hash = d.eos_fingerprint();
    let identity = format!("{source}|binary test|unknown|pc-saft||,,,|{hash}|{hash}");
    let mut add = |index: Vec<usize>, slot: &str, magnitude: f64| {
        d.entries.push(ParameterEntry {
            field: format!("transport.binary_entropy.{slot}"),
            index,
            identity: identity.clone(),
            magnitude,
            unit: "dimensionless".into(),
        })
    };
    let ids = [vec![0], vec![1], vec![0, 1], vec![1, 0]];
    for (index, &[a, b]) in ids[4 - coeff.len()..].iter().zip(coeff) {
        add(index.clone(), "alpha2", a);
        add(index.clone(), "alpha3", b);
    }
    add(vec![0, 1], "xi", 1.);
    HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap()
}

#[test]
fn binary_reference_and_tracer_orientation() {
    use epcsaft_props::density::DensityBranch::{Liquid, Vapor};
    let light = [3.0576, 3.7983, 236.77, 86.18];
    let heavy = [5.306, 3.8959, 249.21, 170.34];
    let aromatic = [2.8149, 3.7169, 285.69, 92.14];
    let example = [
        [-2.5414, -1.9186],
        [-4.6610, -3.2021],
        [-4.0610, -3.4267],
        [-2.5463, -1.8070],
    ];
    let framework = binary_model([light, heavy], &example, "EntropyScaling.jl@107f9b88");
    let source = "10.1038/s41467-025-57780-z";
    let table = [
        [-2.5414, -1.9186],
        [-4.3257, -3.2885],
        [0., -5.3751],
        [0., -3.1396],
    ];
    let alkanes = binary_model([light, heavy], &table, source);
    // Workbook columns C:F are at 308 and 298 K. Supplementary Software
    // example_hexane+dodecane.jl differs from Table 2 in three fits and mass.
    let workbook = binary_model([[3.0576, 3.7983, 236.77, 86.175], heavy], &example, source);
    let pair = binary_model(
        [aromatic, light],
        &[[-4.0978, -1.0285], [-2.6050, -1.5678]],
        source,
    );
    let middle = 0.5050505050505051;
    let off = 0.2525252525252525;
    let x = 0.494949494949495;
    let check = |model: &HelmholtzModel, t, p, x2, phase, target: &[f64]| {
        let o = if target.len() == 1 {
            MaxwellStefanDiffusion
        } else {
            SelfDiffusion
        };
        let rows = model
            .pressure_actions(t, p, &[1. - x2, x2], phase, &[o], &[])
            .unwrap()
            .results;
        assert_eq!(rows.len(), target.len());
        for (r, &expected) in rows.into_iter().zip(target) {
            assert_eq!(r.status, Status::Available, "{r:?}");
            assert!(
                (r.value.unwrap() * 1e9 / expected - 1.).abs() <= 1e-5,
                "{r:?}"
            );
            for q in r.diffusion_references {
                assert!(q.curvature > 0. && q.gradient.abs() <= 1e-12 * q.minimum);
                same(q.start, (2. * q.critical_temperature).ln());
            }
        }
    };
    check(&framework, 298.15, 1e5, 0.75, Liquid, &[1.746913, 1.097029]);
    check(&framework, 298.15, 1e5, 0.4, Liquid, &[1.912959]);
    for (t, x2, target) in [
        (308., middle, [2.58549538, 1.65193511]),
        (298., middle, [2.22907599, 1.42803682]),
        (308., off, [3.36936550, 2.20511738]),
        (298., off, [2.94741590, 1.93453336]),
    ] {
        check(&workbook, t, 1e5, x2, Liquid, &target);
        // At experimental T the SI/example ratio isolates the fit change.
        // All critical, virial, mass and minimum terms cancel.
        let read = |m: &HelmholtzModel| {
            m.pressure_actions(
                t + 0.15,
                1e5,
                &[1. - x2, x2],
                Liquid,
                &[SelfDiffusion, ResidualEntropy],
                &[],
            )
            .unwrap()
            .results
        };
        let a = read(&alkanes);
        let b = read(&framework);
        let v = -a[2].value.unwrap()
            / GAS_CONSTANT_J_PER_MOL_K
            / ((1. - x2) * light[0] + x2 * heavy[0]);
        let change = |i: usize| {
            ((table[i][0] - example[i][0]) * v.powi(2) + (table[i][1] - example[i][1]) * v.powi(3))
                / (1. + 0.6632 * v.ln_1p() + 9.4714 * v)
        };
        for (i, w) in [(0, 1. - x2), (1, x2)] {
            same(
                a[i].value.unwrap() / b[i].value.unwrap(),
                (w * change(i) + (1. - w) * change(2 + i)).exp(),
            );
        }
    }
    for (t, p, phase, target) in [
        (340., 1e5, Liquid, 5.06316449),
        (385., 1e5, Vapor, 4262.31428),
        (540., 4e6, Liquid, 29.7149738),
        (547.18, 4e6, Liquid, 33.8112374),
        (590., 4e6, Vapor, 158.319918),
    ] {
        check(&pair, t, p, x, phase, &[target]);
    }
}
