//! Gross methane and methane/ethane, SI units. The smooth algebra gate is
//! 1e-12. Independent stencils also incur differencing and truncation error.
use epcsaft_core::{
    Failure, Scalar,
    parameters::{ElectrostaticMixing, IonMixing, IonMixingKernel},
    physical_constants::{NUMBER_DENSITY_PER_ANGSTROM3, PI},
};
use epcsaft_eq::{
    critical::{CriticalRecord, HelmholtzModeRecord, Series},
    math::{JacobiControls, Matrix},
    problem::SolvedStateActionStatus::{Available, EnergyOrderUnavailable},
    spinodal::*,
};
use epcsaft_props::{
    DerivativeOrder, HelmholtzModel,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
use std::sync::Arc;

const EIG: JacobiControls = JacobiControls {
    tolerance: f64::EPSILON,
    max_sweeps: 64,
};

fn fluid(n: usize) -> HelmholtzModel {
    let brine = n == 4;
    let mut d = ParameterDocument {
        component_ids: (0..n).map(|i| format!("c{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: if brine {
            "fully-dissociated-debye-huckel"
        } else {
            "none"
        }
        .into(),
        ionic_dispersion_choice: if brine { "all-ion-pairs" } else { "" }.into(),
        permittivity_choice: if brine {
            "ion-specific-suppression"
        } else {
            "none"
        }
        .into(),
        ..Default::default()
    };
    for i in 0..n {
        let q = if brine { [0., 1., 1., -1.][i] } else { 0. };
        let mut add = |field: &str, magnitude: f64, unit: &str| {
            d.entries.push(ParameterEntry {
                field: field.into(),
                identity: format!("{field}{i}"),
                index: vec![i],
                magnitude,
                unit: unit.into(),
            })
        };
        add("charge_number", q, "elementary-charge");
        add(
            "segment_count",
            if brine { 2. } else { [1., 1.6069][i] },
            "dimensionless",
        );
        add(
            "sigma_constant",
            if brine {
                3.2 + 0.1 * i as f64
            } else {
                [3.7039, 3.5206][i]
            },
            "angstrom",
        );
        add(
            "dispersion_energy_over_k",
            if brine {
                180. + 20. * i as f64
            } else {
                [150.03, 191.42][i]
            },
            "kelvin",
        );
        if q == 0. {
            add(
                "molar_mass",
                if brine { 18. } else { [16.043, 30.07][i] },
                "gram / mole",
            );
            if brine {
                add("relative_permittivity", 78., "dimensionless");
            }
        } else {
            add("packing_diameter", 2.6, "angstrom");
            add("debye_huckel_diameter", 2.7, "angstrom");
            add("ion_suppression_coefficient", 1.7, "dimensionless");
        }
        for j in 0..i {
            d.entries.push(ParameterEntry {
                field: "k_ij".into(),
                identity: format!("k{i}{j}"),
                index: vec![i, j],
                magnitude: 0.,
                unit: "dimensionless".into(),
            });
        }
    }
    let mut p = build_parameters(&d).unwrap();
    if brine {
        let f = Arc::make_mut(&mut p.fixed);
        f.cation_mixing.push(IonMixing {
            participants: [0, 1, 2, -1],
            kernel: IonMixingKernel::L,
            form: ElectrostaticMixing::None,
            reference_density_kg_per_m3: 1024. * (0.75 * f.molar_mass_kg_per_mol[0]),
            ..Default::default()
        });
        p.cation_pair_mixing = vec![0.4];
    }
    HelmholtzModel::new(p, vec![]).unwrap()
}

// Exact neutral packing chart for these constant-sigma test fixtures.
// The independent stencil below calls the model's scalar geometry.
fn packing(t: Series, x: &[Series]) -> Result<Series, Failure> {
    let c = Series::constant;
    let mut k = Series::ZERO;
    for (i, &a) in x.iter().enumerate() {
        let d = c([3.7039, 3.5206][i])
            * (Series::ONE - c(0.12) * (c(-3. * [150.03, 191.42][i]) / t).exp());
        k += a * c([1., 1.6069][i]) * d.powi(3);
    }
    Ok(c(PI / 6. * NUMBER_DENSITY_PER_ANGSTROM3) * k)
}

fn reference(chart: &ModeChart, y: &[f64]) -> Vec<f64> {
    let n = chart.model.parameters().component_count();
    let t = y[n + 1];
    let x: Vec<_> = y[..n].iter().map(|v| v.exp()).collect();
    let total = x.iter().sum::<f64>();
    let fractions: Vec<_> = x.iter().map(|v| v / total).collect();
    let v = total
        * chart
            .model
            .packing_fraction_coefficient(t, &fractions)
            .unwrap()
        / y[n].exp();
    let z = if chart.feed.is_empty() {
        &x
    } else {
        chart.feed
    };
    let u = &y[n + 2..];
    let w: Vec<_> = [0., 0.]
        .into_iter()
        .chain(z.iter().zip(u).map(|(a, b)| a.sqrt() * b))
        .collect();
    let h = chart
        .model
        .evaluate(t, v, &x, DerivativeOrder::Hessian)
        .unwrap();
    let mut rows: Vec<_> = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    let a =
                        h.hessian[(i + 2) * (n + 2) + j + 2] + if i == j { 1. / x[i] } else { 0. };
                    (z[i] * z[j]).sqrt() * a * u[j]
                })
                .sum::<f64>()
        })
        .collect();
    rows.push(u.iter().map(|v| v * v).sum::<f64>() - 1.);
    if chart.kind == ModeKind::Critical {
        let f = chart
            .model
            .residual_contraction(t, v, &x, &[&w, &w, &w])
            .unwrap();
        rows.push(f - (0..n).map(|i| w[i + 2].powi(3) / x[i].powi(2)).sum::<f64>());
    }
    rows
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}
fn err(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1.)
}
fn close(a: f64, b: f64) {
    assert!(err(a, b) <= 1e-12, "{a} vs {b}")
}

// Eighth-order Richardson elimination of h², h⁴ and h⁶ in central differences.
// The step is dimensionless, with temperature columns measured in 100 K.
fn stencil(f: impl Fn(f64) -> Vec<f64>) -> Vec<f64> {
    let central = |h: f64| {
        f(h).iter()
            .zip(f(-h))
            .map(|(a, b)| (a - b) / (2. * h))
            .collect::<Vec<_>>()
    };
    // Choose h for sixth order, then cancel its leading truncation term.
    let h = f64::EPSILON.powf(1. / 7.);
    let wide = central(8. * h);
    let a = central(4. * h);
    let b = central(2. * h);
    let c = central(h);
    (0..a.len())
        .map(|i| (4096. * c[i] - 1344. * b[i] + 84. * a[i] - wide[i]) / 2835.)
        .collect()
}

fn derivatives(n: usize, kind: ModeKind, feed: &[f64]) {
    let model = fluid(n);
    let chart = ModeChart {
        model: &model,
        kind,
        feed,
        packing: &packing,
    };
    let (y, d, q) = if n == 1 {
        (
            vec![0., 0.12_f64.ln(), 195., 0.91],
            vec![0.2, -0.36, 17., 0.28],
            vec![-0.14, 0.2, -12., 0.04],
        )
    } else {
        (
            vec![
                0.27_f64.ln(),
                0.73_f64.ln(),
                0.16_f64.ln(),
                260.,
                0.6,
                -0.75,
            ],
            vec![0.23, -0.32, 0.17, 21., 0.37, -0.13],
            vec![-0.15, 0.11, 0.08, -9., -0.2, 0.16],
        )
    };
    let r = chart.residual(&y).unwrap();
    let w = &[0.71, -0.53, 0.47, 0.83][..r.len()];
    for (&a, b) in r.iter().zip(reference(&chart, &y)) {
        close(a, b);
    }
    let jac = chart.jacobian(&y).unwrap();
    let hess = chart.weighted_hessian(&y, w).unwrap();
    let gradient = |point: &[f64]| {
        let j = chart.jacobian(point).unwrap();
        (0..y.len())
            .map(|i| dot(w, &j.column(i)))
            .collect::<Vec<_>>()
    };
    let mut jerr = 0.0_f64;
    let mut herr = 0.0_f64;
    for i in 0..y.len() {
        let scale = if i == n + 1 { 100. } else { 1. };
        let shift = |h: f64| {
            let mut s = y.clone();
            s[i] += scale * h;
            s
        };
        let col = stencil(|h| reference(&chart, &shift(h)));
        for (k, &a) in col.iter().enumerate() {
            jerr = jerr.max(err(a, scale * jac[(k, i)]));
        }
        let col = stencil(|h| gradient(&shift(h)));
        for (k, &a) in col.iter().enumerate() {
            close(hess[(k, i)], hess[(i, k)]);
            herr = herr.max(err(a, scale * hess[(k, i)]));
        }
    }
    let path = chart
        .path(
            &(0..y.len())
                .map(|i| Series::from_coefficients([y[i], d[i], q[i]]))
                .collect::<Vec<_>>(),
        )
        .unwrap();
    let rows = path.series(&model, kind, 2).unwrap();
    assert_eq!(rows.status, Available);
    let capped = path.series(&model, kind, 3).unwrap();
    assert_eq!(capped.status, EnergyOrderUnavailable);
    assert_eq!(capped.coefficients, rows.coefficients);
    assert!(capped.derivative(3).is_none());
    let at = |h: f64| {
        (0..y.len())
            .map(|i| y[i] + h * (d[i] + h * q[i]))
            .collect::<Vec<_>>()
    };
    let first = stencil(|h| reference(&chart, &at(h)));
    let second = stencil(|h| {
        let j = chart.jacobian(&at(h)).unwrap();
        let tangent: Vec<_> = d.iter().zip(&q).map(|(a, b)| a + 2. * h * b).collect();
        (0..r.len()).map(|i| dot(j.row(i), &tangent)).collect()
    });
    let mut serr = 0.0_f64;
    for i in 0..r.len() {
        close(r[i], rows.coefficients[0][i]);
        close(dot(jac.row(i), &d), rows.coefficients[1][i]);
        serr = serr
            .max(err(first[i], rows.coefficients[1][i]))
            .max(err(second[i], rows.derivative(2).unwrap()[i]));
    }
    let hd: Vec<_> = (0..y.len()).map(|i| dot(hess.row(i), &d)).collect();
    close(
        dot(w, &rows.derivative(2).unwrap()),
        dot(&d, &hd) + 2. * dot(&gradient(&y), &q),
    );
    eprintln!(
        "{kind:?} n={n} fixed_feed={} max scaled differences J={jerr:e} H={herr:e} series={serr:e}",
        !feed.is_empty()
    );
    assert!(jerr <= 1e-12 && herr <= 1e-12 && serr <= 1e-12);
    assert_eq!(
        model.counters().maximum_energy_order,
        if kind == ModeKind::Critical { 5 } else { 4 }
    );
}

#[test]
fn pure_and_binary_mode_derivatives() {
    for k in [ModeKind::Spinodal, ModeKind::Critical] {
        derivatives(1, k, &[]);
        derivatives(2, k, &[]);
        derivatives(2, k, &[0.31, 0.69]);
    }
}

#[test]
fn connected_spinodal_scan_and_augmented_rank() {
    let m = fluid(2);
    let x = [0.5, 0.5];
    let nodes: Vec<_> = (0..=80)
        .map(|i| 100. * 200_f64.powf(i as f64 / 80.))
        .chain([1e6])
        .collect();
    let scan = |density_guess, carried| {
        scan_spinodal_brackets(
            &m,
            240.,
            &x,
            SpinodalDeclaration {
                density_guess,
                density_nodes: &nodes,
                mode_guess: &[],
            },
            carried,
            EIG,
        )
        .unwrap()
    };
    let lower = scan(4000., None);
    let upper = scan(13000., None);
    assert_eq!(lower.brackets.len(), 2);
    assert_eq!(lower.finite_limits.len(), 1);
    assert_eq!(lower.finite_limits[0].upper, 1e6);
    // Clapeyron 0.6.29 values retained in equilibrium_critical_envelope_checks.cpp.
    close(lower.seed.unwrap(), 4054.856203725969);
    close(upper.seed.unwrap(), 12859.059488761855);
    let lost = scan_spinodal_brackets(
        &m,
        240.,
        &x,
        SpinodalDeclaration {
            density_guess: 4000.,
            density_nodes: &[3800., 4200.],
            mode_guess: &[],
        },
        Some((&upper, upper.seed.unwrap())),
        EIG,
    )
    .unwrap();
    assert_eq!(lost.brackets.len(), 1);
    assert!(lost.seed.is_none() && lost.selected.is_none());
    assert_eq!(lost.evaluations, 2);
    let tracked = scan(4000., Some((&upper, upper.seed.unwrap())));
    assert_eq!(tracked.seed, upper.seed);
    for search in [lower, upper] {
        let b = search.selected.unwrap();
        let rho = search.seed.unwrap();
        let s = search.spectrum.as_ref().unwrap();
        eprintln!(
            "240 K bracket [{},{}] rho={rho} eigenvalues={:?} evaluations={}",
            b.lower, b.upper, s.eigenvalues, search.evaluations
        );
        assert!(b.lower < rho && rho < b.upper && b.lower_eigenvalue * b.upper_eigenvalue < 0.);
        assert!(s.lowest_eigenvalue().abs() <= 1e-10 && s.second_eigenvalue().unwrap() > s.band);
        let mut reversed: Vec<_> = s.mode.iter().map(|v| -v).collect();
        orient_mode(&mut reversed, Some(&s.mode)).unwrap();
        assert!(dot(&reversed, &s.mode) > 0.);
        let chart = ModeChart {
            model: &m,
            kind: ModeKind::Spinodal,
            feed: &x,
            packing: &packing,
        };
        let mut y = vec![
            x[0].ln(),
            x[1].ln(),
            (m.packing_fraction_coefficient(240., &x).unwrap() * rho).ln(),
            240.,
        ];
        y.extend(&s.mode);
        assert!(chart.residual(&y).unwrap().iter().all(|v| v.abs() < 1e-10));
        // At fixed x,T the unknowns are ln eta and u.
        let j = chart.jacobian(&y).unwrap();
        let a = Matrix::from_fn(3, 3, |i, k| j[(i, [2, 4, 5][k])]);
        let diag = HelmholtzModeRecord::evaluate(s, &s.mode, &a, EIG).unwrap();
        assert_eq!(diag.rank, 3);
        assert!(diag.condition_estimate.is_finite() && diag.backward_error.unwrap() < 1e-12);
        let record = SpinodalRecord::new(diag, search);
        assert!(record.accepted(rho) && !record.accepted(b.lower / 2.));
    }
}

#[test]
fn fourth_order_join_preserves_lower_orders() {
    // Kernel L matches through E4 at the exact solvent mass-density join.
    let m = fluid(4);
    let path = ModePath {
        temperature: Series::seed(310., 1.),
        volume: Series::constant(1. / 1024.),
        x: [0.75, 0.0625, 0.0625, 0.125].map(Series::constant).to_vec(),
        mode: [0.4, 0.3, 0.2, 0.1].map(Series::constant).to_vec(),
        feed: vec![],
        parameters: vec![],
    };
    let critical = path.series(&m, ModeKind::Critical, 2).unwrap();
    assert_eq!(critical.status, EnergyOrderUnavailable);
    assert!(matches!(
        critical.failure,
        Some(Failure::Unavailable { order: 5, .. })
    ));
    assert_eq!(
        critical.coefficients,
        path.series(&m, ModeKind::Critical, 1).unwrap().coefficients
    );
    let spinodal = path.series(&m, ModeKind::Spinodal, 2).unwrap();
    assert_eq!(spinodal.status, Available);
    assert_eq!(spinodal.coefficients.len(), 3);
}

#[test]
fn reject_unresolved_second_mode_and_singular_augmented_system() {
    // Manufactured amount Hessians give M=diag(0,b) at x=(1/2,1/2).
    let x = [0.5, 0.5];
    let mut sign = [0.1, -0.9];
    orient_mode(&mut sign, None).unwrap();
    assert_eq!(sign, [-0.1, 0.9]);
    let mut h = epcsaft_props::HelmholtzDerivatives::default();
    h.gradient = vec![0.; 4];
    h.hessian = vec![0.; 16];
    h.hessian[10] = -2.;
    for (b, rank, accepted) in [
        (1., 2, true),
        (0., 2, false),
        (1., 1, false),
        (-1., 2, false),
    ] {
        h.hessian[15] = 2. * (b - 1.);
        let s = HelmholtzSpectrum::from_hessian(&h, &x, &x, None, EIG).unwrap();
        let a = Matrix::from_fn(2, 2, |i, j| f64::from(i == j && i < rank));
        let diagnostics = HelmholtzModeRecord::evaluate(&s, &[1., 0.], &a, EIG).unwrap();
        assert_eq!(diagnostics.rank, rank);
        let mut record = CriticalRecord {
            diagnostics,
            cubic: 0.,
        };
        assert_eq!(record.accepted(), accepted);
        record.cubic = 1.;
        assert!(!record.accepted());
    }
}
