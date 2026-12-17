#![forbid(unsafe_code)]
mod support_b;
use epcsaft_core::{
    Parameters,
    numerical_policy::{SolverOption, SolverOptions},
};
use epcsaft_eq::declared::ReactionLaw;
use epcsaft_fit::{
    api::{FitCovarianceStatus as C, ObservationStatus as S},
    evaluator::ObservationEvaluator,
    fit::fit_sequence,
    fit_measurement::{
        MeasuredInput as I,
        MeasuredInputKind::{self as M, *},
        MeasurementGroup as G, MeasurementUncertainty as U,
    },
    linear::{Matrix, cholesky, triangular_solve},
    observations::ResidualForm,
};
use epcsaft_props::density::DensityBranch::{Liquid, Vapor};
use support_b::*;
const D: f64 = 0.0045;
const T: [f64; 3] = [300., 320., 340.];
const Y: [f64; 3] = [1.52, 1.59, 1.72];
fn input(kind: M, sigma: f64, lower: f64, upper: f64, species: usize) -> I {
    I {
        kind,
        sigma,
        lower,
        upper,
        species,
        unit: match kind {
            Temperature => "K",
            Pressure => "Pa",
            Molality => "mol/kg",
            MoleFraction => "mol/mol",
        }
        .into(),
    }
}
fn temp(rows: &[usize]) -> G {
    G {
        rows: rows.to_vec(),
        inputs: vec![input(Temperature, 2., 250., 450., 0)],
        ..Default::default()
    }
}
fn linear(shared: bool) -> Request {
    let t = if shared { [320.; 3] } else { T };
    let mut r = intercept(&t, &Y, &[0.02; 3], D, 1e-10);
    r.controls.solver_options = Default::default();
    r.coordinates.coordinates[0] = Coordinate {
        scale: 0.001,
        lower: 0.001,
        upper: 0.01,
        ..rc("reaction_a", RC::D)
    };
    r.uncertainty.as_mut().unwrap().groups = if shared {
        vec![temp(&[0, 1, 2])]
    } else {
        (0..3).map(|i| temp(&[i])).collect()
    };
    for row in &mut r.observations {
        row.reactions[0].law = polynomial(&r.calibration_laws["reaction_a"]);
    }
    r
}
fn ionic() -> (Parameters, Request) {
    let mut p = aqueous();
    p.sigma_constant[1] = 3.2;
    p.packing_diameter_angstrom[1] = 0.88 * 3.2;
    p.screening_diameter_angstrom[1] = 0.88 * 3.2;
    p.charging_diameter_angstrom[1] = 3.5;
    let mut r = request();
    let mut c = coordinate(F::PackingDiameter, &[1], 3., 0.2, 2.4, 4.4);
    c.targets[0].coefficient = 0.88;
    c.targets
        .push(CoordinateTarget::new(F::SigmaConstant, vec![1]));
    c.targets.push(CoordinateTarget {
        family: F::DebyeHuckelDiameter,
        indices: vec![1],
        coefficient: 0.88,
    });
    r.coordinates.coordinates.push(c);
    for kind in [K::MeanIonicActivityCoefficient, K::OsmoticCoefficient] {
        r.observations.push(Observation {
            kind,
            temperature: 298.15,
            pressure: 1e5,
            molality: 0.5,
            composition: vec![1., 0., 0.],
            ion_indices: [1, 2],
            stoichiometry: [1, 1],
            branch: Liquid,
            observed: 1.,
            ..Default::default()
        });
    }
    r.uncertainty = Some(U {
        groups: vec![G {
            rows: vec![0, 1],
            inputs: vec![
                input(Temperature, 0.5, 288.15, 308.15, 0),
                input(Pressure, 2000., 5e4, 1.5e5, 0),
                input(Molality, 0.05, 0.001, 8., 0),
            ],
            ..Default::default()
        }],
        output_sigma: vec![0.005; 2],
        ..Default::default()
    });
    (p, r)
}
fn probe(p: &Parameters, r: &Request, z: &[f64]) {
    let e = columns(p, r, z);
    for c in 0..=z.len() {
        let dir = (0..z.len())
            .map(|i| {
                if c < z.len() {
                    f64::from(i == c)
                } else if i % 2 == 0 {
                    0.37
                } else {
                    -0.23
                }
            })
            .collect::<Vec<_>>();
        let diff = [0.02, 0.01, 0.005].map(|h| {
            let point = |s: f64| {
                let x = z
                    .iter()
                    .zip(&dir)
                    .map(|(v, d)| v + s * d)
                    .collect::<Vec<_>>();
                ObservationEvaluator::new(p, r)
                    .unwrap()
                    .evaluate(&x, false)
                    .unwrap()
                    .weighted
                    .clone()
            };
            point(h)
                .iter()
                .zip(point(-h))
                .map(|(a, b)| (a - b) / (2. * h))
                .collect::<Vec<_>>()
        });
        for (i, v) in e.jacobian.apply(&dir).unwrap().into_iter().enumerate() {
            let fine = (4. * diff[2][i] - diff[1][i]) / 3.;
            let coarse = (4. * diff[1][i] - diff[0][i]) / 3.;
            let tol = 1e-7 + 5e-6 * fine.abs();
            agree(v, fine, tol, 0.);
            agree(fine, coarse, tol / 4., 0.);
        }
    }
}
fn solve(a: &Matrix, b: &[f64]) -> Vec<f64> {
    let l = cholesky(a).unwrap();
    triangular_solve(&l, &triangular_solve(&l, b, false).unwrap(), true).unwrap()
}
fn normal(j: &Matrix) -> Matrix {
    j.transpose().product(j).unwrap()
}
fn variance(j: &Matrix) -> f64 {
    let mut b = vec![0.; j.cols()];
    b[0] = 1.;
    solve(&normal(j), &b)[0]
}
fn step(j: &Matrix, r: &[f64]) -> Vec<f64> {
    solve(&normal(j), &j.transpose().apply(r).unwrap())
}
#[track_caller]
fn scaled(a: f64, b: f64) {
    agree(a, b, 1e-10 * b.abs().max(1.), 0.)
}
fn whiten(x: &[f64], rho: f64) -> Vec<f64> {
    let mut v = x.to_vec();
    for i in 1..x.len() {
        v[i] = (x[i] - rho * x[i - 1]) / (1. - rho * rho).sqrt();
    }
    v
}
fn cost(x: &[f64], rho: f64) -> f64 {
    0.5 * whiten(x, rho).iter().map(|v| v * v).sum::<f64>()
}
#[test]
fn reconciled_intercept_keeps_input_penalties_separate() {
    let mut r = intercept(&T, &[1.47, 1.51, 1.64], &[0.02; 3], D, 1e-12);
    r.uncertainty.as_mut().unwrap().groups = (0..3).map(|i| temp(&[i])).collect();
    let o = epcsaft_fit::fit::fit(&neutral(3), &r, &[]).unwrap();
    let rec = o.reconciliation.as_ref().unwrap();
    assert!(o.settled() && rec.input_cost > 0.);
    scaled(o.data_cost, rec.output_cost);
    scaled(o.final_cost, rec.output_cost + rec.input_cost);
    // Identical independent input and output sigmas give equal weights
    // for the three intercepts y_i - d T_i.
    let mean = [1.47, 1.51, 1.64]
        .iter()
        .zip(T)
        .map(|(y, t)| y - D * t)
        .sum::<f64>()
        / 3.;
    agree(o.physical[0], mean, 1e-13, 0.);
}
fn joint(rho: f64, cov: bool) -> Request {
    let y = [0, 1, 2].map(|i| 0.1 + D * T[i] + [0.02, -0.03, 0.01][i]);
    let mut r = intercept(&T, &y, &[0.02; 3], D, 1e-12);
    let u = r.uncertainty.as_mut().unwrap();
    u.groups = (0..3).map(|i| temp(&[i])).collect();
    let sd = [0.02, 0.02, 0.02, 2., 2., 2.];
    let a = Matrix::from_fn(6, 6, |i, j| {
        rho.powi(i.abs_diff(j) as i32) * if cov { sd[i] * sd[j] } else { 1. }
    });
    if cov {
        u.covariance = Some(a)
    } else {
        u.correlation = Some(a)
    }
    r
}
/// native.regression.measurement-correlation
#[test]
fn check_measurement_correlation() {
    let p = neutral(3);
    for rho in [0., 0.5] {
        for cov in [false, true] {
            let r = joint(rho, cov);
            let o = settled(fit(&p, &r, &[]).unwrap());
            assert_eq!(o.covariance.outcome, C::Available);
            assert!(
                o.covariance.assumption.contains("joint") && o.covariance.variance_factor.is_none()
            );
            let rec = o.reconciliation.unwrap();
            let j = Matrix::from_fn(6, 4, |i, k| {
                if i < 3 && k == 0 {
                    50.
                } else if k == 1 + i % 3 {
                    if i < 3 { D / 0.02 } else { 0.5 }
                } else {
                    0.
                }
            });
            let b = (0..6)
                .map(|i| {
                    if i < 3 {
                        (r.observations[i].observed - D * T[i]) / 0.02
                    } else {
                        0.
                    }
                })
                .collect::<Vec<_>>();
            let jw = Matrix::from_fn(6, 4, |i, k| {
                whiten(&(0..6).map(|a| j[(a, k)]).collect::<Vec<_>>(), rho)[i]
            });
            let best = step(&jw, &whiten(&b, rho));
            let e = j
                .apply(&best)
                .unwrap()
                .iter()
                .zip(b)
                .map(|(x, y)| x - y)
                .collect::<Vec<_>>();
            let raw = o
                .residuals
                .iter()
                .map(|x| x / 0.02)
                .chain(rec.corrections.iter().copied())
                .collect::<Vec<_>>();
            let dx = step(rec.jacobian.as_ref().unwrap(), &whiten(&raw, rho));
            agree(o.physical[0], best[0], 1e-10 + dx[0].abs(), 0.);
            for i in 0..3 {
                agree(
                    rec.values[i] - T[i],
                    best[1 + i],
                    2e-10 + 2. * dx[1 + i].abs(),
                    0.,
                );
                agree(
                    rec.corrections[i],
                    best[1 + i] / 2.,
                    1e-10 + dx[1 + i].abs(),
                    0.,
                );
            }
            scaled(o.final_cost, cost(&e, rho));
            scaled(rec.output_cost, cost(&raw[..3], rho));
            scaled(rec.input_cost, cost(&raw, rho) - cost(&raw[..3], rho));
            for v in [o.covariance.optimizer[0], o.covariance.physical[0]] {
                scaled(v, variance(&jw));
            }
        }
    }
    let r = joint(0.5, false);
    let x = [0., 0.25, -0.5, 0.75];
    let v = columns(&p, &r, &x);
    let q = v.reconciliation.as_ref().unwrap();
    let e = (0..6)
        .map(|i| {
            if i < 3 {
                (D * (T[i] + 2. * x[i + 1]) - r.observations[i].observed) / 0.02
            } else {
                x[i - 2]
            }
        })
        .collect::<Vec<_>>();
    let z = whiten(&e, 0.5);
    for k in 0..4 {
        let raw = (0..6)
            .map(|i| {
                if i < 3 && k == 0 {
                    50.
                } else if k == 1 + i % 3 {
                    if i < 3 { 2. * D / 0.02 } else { 1. }
                } else {
                    0.
                }
            })
            .collect::<Vec<_>>();
        for (i, a) in whiten(&raw, 0.5).iter().enumerate() {
            if i < 3 {
                agree(
                    v.optimizer_gradient[(i, k)],
                    raw[i] * 0.02,
                    if k == 0 { 1e-10 } else { 2e-10 * D },
                    0.,
                );
            }
            scaled(v.weighted[i], z[i]);
            scaled(v.jacobian[(i, k)], *a);
            assert_eq!(q.jacobian.as_ref().unwrap()[(i, k)], v.jacobian[(i, k)]);
        }
    }
    scaled(v.jacobian[(0, 0)], 50.);
    scaled(v.jacobian[(1, 0)], 50. / 3_f64.sqrt());
    scaled(v.cost, cost(&e, 0.5));
    scaled(q.output_cost, cost(&e[..3], 0.5));
    scaled(q.input_cost, v.cost - q.output_cost);
    for i in 0..3 {
        scaled(q.penalties[i], z[i + 3].powi(2));
        assert_eq!(q.corrections[i], x[i + 1]);
    }
    probe(&p, &r, &x);
    for i in 0..6 {
        let mut bad = joint(0.5, i == 5);
        let u = bad.uncertainty.as_mut().unwrap();
        match i {
            0 => u.covariance = u.correlation.clone(),
            1 => u.correlation = Some(Matrix::identity(5)),
            2 => u.correlation.as_mut().unwrap()[(0, 1)] = f64::NAN,
            3 => u.correlation.as_mut().unwrap()[(0, 1)] = 0.6,
            4 => {
                let a = u.correlation.as_mut().unwrap();
                a[(0, 1)] = 1.;
                a[(1, 0)] = 1.;
            }
            _ => u.covariance.as_mut().unwrap()[(0, 0)] *= 1.01,
        }
        reject(
            &p,
            &bad,
            [
                "BothMatrices",
                "Shape",
                "NonFinite",
                "NotSymmetric",
                "NotPositiveDefinite",
                "Diagonal",
            ][i],
        );
    }
    let mut round = r.clone();
    round
        .uncertainty
        .as_mut()
        .unwrap()
        .correlation
        .as_mut()
        .unwrap()[(0, 1)] += 4e-14;
    settled(fit(&p, &round, &[]).unwrap());
    permuted(&p, &r);
    overflow();
}
fn permuted(p: &Parameters, r: &Request) {
    let y = r
        .observations
        .iter()
        .map(|v| v.observed)
        .collect::<Vec<_>>();
    let mut out = vec![];
    for perm in [false, true] {
        let mut a = if perm {
            intercept(
                &[340., 330., 300., 320.],
                &[y[2], 1.6, y[0], y[1]],
                &[0.02; 4],
                D,
                1e-12,
            )
        } else {
            r.clone()
        };
        if perm {
            a.weights = vec![1., 0., 1., 1.];
        }
        let u = a.uncertainty.as_mut().unwrap();
        let order = if perm {
            [2, 0, 1, 3, 4]
        } else {
            [0, 1, 2, 3, 4]
        };
        u.groups = if perm {
            vec![temp(&[2]), temp(&[3]), temp(&[0])]
        } else {
            u.groups.clone()
        };
        u.groups[1].inputs[0] = input(Temperature, 0., 320., 320., 0);
        u.correlation = Some(Matrix::from_fn(5, 5, |i, j| {
            0.5_f64.powi(i32::abs(order[i] - order[j]))
        }));
        out.push(settled(fit(p, &a, &[]).unwrap()));
    }
    let (a, b) = (&out[0], &out[1]);
    let (q, v) = (
        a.reconciliation.as_ref().unwrap(),
        b.reconciliation.as_ref().unwrap(),
    );
    assert_eq!(b.weighted_residuals.len(), 4);
    assert_eq!(b.weighted_residuals[1], 0.);
    let j = v.jacobian.as_ref().unwrap().values();
    assert_eq!(j.len(), 18);
    assert_eq!(&j[3..6], &[0.; 3]);
    assert_eq!(v.column_groups, [0, 2]);
    assert_eq!(v.column_inputs, [0, 0]);
    assert_eq!(v.row_groups, [2, 4, 0, 1, 0, 2]);
    assert_eq!(b.covariance.objective_rows.len(), 5);
    scaled(b.physical[0], a.physical[0]);
    scaled(b.final_cost, a.final_cost);
    scaled(b.covariance.optimizer[0], a.covariance.optimizer[0]);
    scaled(v.output_cost, q.output_cost);
    for i in 0..2 {
        scaled(v.corrections[i], q.corrections[i]);
        scaled(v.penalties[i], q.penalties[i]);
    }
    for (i, k) in [2, 3, 0].into_iter().enumerate() {
        agree(
            b.residuals[k],
            a.residuals[i],
            1e-10 * 0.02_f64.max(a.residuals[i].abs()),
            0.,
        );
    }
}
fn overflow() {
    let mut r = request();
    r.controls.maximum_iterations = 1;
    r.coordinates.coordinates.push(coordinate(
        F::DispersionEnergyOverK,
        &[0],
        191.42,
        10.,
        180.,
        200.,
    ));
    for t in [300., 320.] {
        r.observations.push(Observation {
            form: ResidualForm::Difference,
            observed: if t == 300. { 1e153 } else { -1e153 },
            ..density(t, 1e5, &[1.], Vapor)
        });
    }
    let a = 1. - 1e-12;
    r.uncertainty = Some(U {
        output_sigma: vec![1.; 2],
        correlation: Some(Matrix::new(2, 2, vec![1., a, a, 1.]).unwrap()),
        ..Default::default()
    });
    let p = pure(false);
    let o = fit(&p, &r, &[]).unwrap();
    assert_eq!(o.status, "initial_evaluation_failed");
    assert_eq!((o.trial_failures, o.jacobian_evaluations), (1, 1));
    let f = o.first_numerical_failure.unwrap();
    assert_eq!(f.stop, epcsaft_core::convergence::Stop::Nonfinite);
    assert_eq!(f.cause, "whitened cost not finite");
    assert!(f.rank.is_none());
    r.uncertainty.as_mut().unwrap().correlation = Some(Matrix::new(2, 2, vec![1.; 4]).unwrap());
    let o = fit(&p, &r, &[]).unwrap();
    assert_eq!(o.status, "invalid_setup");
    let f = o.first_numerical_failure.unwrap();
    assert_eq!(f.stop, epcsaft_core::convergence::Stop::Infeasible);
    assert!(f.rank.is_none() && f.residual.is_nan());
}
/// native.regression.measurement-fit
#[test]
fn check_measurement_fit() {
    let p = neutral(3);
    for shared in [false, true] {
        let mut r = linear(shared);
        let mut s = SolverOptions::default();
        for (k, v) in [
            (SolverOption::Function, if shared { 1e-16 } else { 1e-14 }),
            (SolverOption::Gradient, 1e-14),
            (SolverOption::Parameter, 1e-12),
        ] {
            s.set(k, v).unwrap();
        }
        r.controls.solver_options = s;
        let o = settled(fit(&p, &r, &[]).unwrap());
        assert_eq!(o.covariance.outcome, C::Available);
        let q = o.reconciliation.unwrap();
        let t = if shared { [320.; 3] } else { T };
        let dot = |a: [f64; 3], b: [f64; 3]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
        let xy = dot(t, Y);
        let d = dot(Y, Y) - 0.0001 * dot(t, t);
        let slope = if shared {
            Y.iter().sum::<f64>() / 960.
        } else {
            (d + (d * d + 0.0004 * xy * xy).sqrt()) / (2. * xy)
        };
        let n = if shared { 1 } else { 3 };
        let mut j = Matrix::zeros(3 + n, 1 + n);
        let mut cost = 0.;
        for c in 0..n {
            let mut num = t[c] / 4.;
            let mut den = 0.25;
            for (i, y) in Y.iter().enumerate() {
                if shared || i == c {
                    num += slope * y / 0.0004;
                    den += slope * slope / 0.0004;
                }
            }
            let temp = num / den;
            agree(q.values[c], temp, 1e-10 * temp.abs(), 0.);
            cost += 0.5 * ((temp - t[c]) / 2.).powi(2);
            j[(3 + c, 1 + c)] = 1.;
            for (i, y) in Y.iter().enumerate() {
                if shared || i == c {
                    cost += 0.5 * ((slope * temp - y) / 0.02).powi(2);
                    j[(i, 0)] = 0.001 * temp / 0.02;
                    j[(i, c + 1)] = slope * 2. / 0.02;
                }
            }
        }
        let actual = q.jacobian.unwrap();
        let tol = 1e-10 * j.values().iter().fold(1_f64, |a, b| a.max(b.abs()));
        for (&a, &b) in actual.values().iter().zip(j.values()) {
            agree(a, b, tol, 0.);
        }
        agree(o.physical[0], slope, 1e-10, 0.);
        agree(o.final_cost, cost, 1e-10, 0.);
        scaled(o.covariance.optimizer[0], variance(&j));
        assert!(o.covariance.variance_factor.is_none());
        if shared {
            let z = [o.optimizer[0], q.corrections[0]];
            let center = columns(&p, &r, &z);
            let raw = o
                .residuals
                .iter()
                .map(|v| v / 0.02)
                .chain(q.corrections.iter().copied())
                .collect::<Vec<_>>();
            let mut analytic = j.clone();
            let mut residual = vec![];
            for (i, y) in Y.iter().enumerate() {
                analytic[(i, 0)] = 0.001 * q.values[0] / 0.02;
                analytic[(i, 1)] = 2. * o.physical[0] / 0.02;
                residual.push((o.physical[0] * q.values[0] - y) / 0.02);
            }
            residual.push((q.values[0] - 320.) / 2.);
            assert_eq!(center.weighted, raw);
            for i in 0..4 {
                agree(raw[i], residual[i], 1e-10, 0.);
                for k in 0..2 {
                    scaled(actual[(i, k)], analytic[(i, k)]);
                    let value = |d| {
                        let mut x = z;
                        x[k] += d;
                        ObservationEvaluator::new(&p, &r)
                            .unwrap()
                            .evaluate(&x, false)
                            .unwrap()
                            .weighted[i]
                    };
                    let fd = (value(0.02) - value(-0.02)) / 0.04;
                    agree(actual[(i, k)], fd, 1e-7 + 5e-6 * fd.abs(), 0.);
                }
            }
            let dx = step(&actual, &raw);
            for (a, b) in dx.iter().zip(step(&analytic, &residual)) {
                agree(*a, b, 1e-10, 0.);
            }
            let corrected = columns(&p, &r, &[z[0] - dx[0], z[1] - dx[1]]);
            let rec = corrected.reconciliation.unwrap();
            agree(rec.values[0], 320., 320e-10, 0.);
            agree(corrected.chart.physical[0], slope, 1e-10, 0.);
            agree(corrected.cost, cost, 1e-10, 0.);
            let jc = rec.jacobian.unwrap();
            for (&a, &b) in jc.values().iter().zip(j.values()) {
                scaled(a, b);
            }
            scaled(variance(&jc), variance(&j));
        }
    }
}
/// native.regression.measurement-columns
#[test]
fn check_measurement_columns() {
    let (p, mut r) = ionic();
    probe(&p, &r, &[1., 0., 0., 0.]);
    r.observations.truncate(1);
    let a = &mut r.observations[0];
    a.kind = K::Density;
    a.mass_basis = true;
    a.composition = vec![0.98, 0.01, 0.01];
    r.uncertainty = Some(U {
        output_sigma: vec![1.],
        groups: vec![G {
            rows: vec![0],
            inputs: vec![
                input(Pressure, 2000., 5e4, 1.5e5, 0),
                input(MoleFraction, 0.001, 0.005, 0.02, 1),
            ],
            dependent_species: vec![0, 2],
            feed_total_mol: 0.,
        }],
        ..Default::default()
    });
    probe(&p, &r, &[1., 0., 0.]);
    r.observations[0].kind = K::IsobaricHeatCapacity;
    r.observations[0].mass_basis = false;
    r.thermochemistry = Some(p3(3));
    r.uncertainty.as_mut().unwrap().groups[0].inputs.push(input(
        Temperature,
        0.5,
        288.15,
        308.15,
        0,
    ));
    probe(&p, &r, &[1., 0., 0., 0.]);
    r.observations[0].kind = K::EquilibriumIsobaricHeatCapacity;
    r.observations[0].problem = Some(liquid(&model(&p), vec![0.98, 0.01, 0.01], 298.15, 1e5));
    r.uncertainty.as_mut().unwrap().groups[0].feed_total_mol = 1.;
    probe(&p, &r, &[1., 0., 0., 0.]);
    let p = neutral(2);
    let mut r = request();
    r.coordinates
        .coordinates
        .push(coordinate(F::Kij, &[1, 2], 0., 0.01, -0.5, 0.5));
    r.observations.push(Observation {
        kind: K::PartialPressure,
        problem: Some(bubble(&model(&p), 180.)),
        phase: 1,
        species: vec![0],
        ..Default::default()
    });
    r.uncertainty = Some(U {
        output_sigma: vec![10000.],
        groups: vec![G {
            rows: vec![0],
            inputs: vec![
                input(Temperature, 0.2, 165., 195., 0),
                input(MoleFraction, 0.002, 0.05, 0.95, 0),
            ],
            dependent_species: vec![1],
            feed_total_mol: 1.,
        }],
        ..Default::default()
    });
    probe(&p, &r, &[0.; 3]);
    probe(&neutral(3), &linear(false), &[4.5, 0., 0., 0.]);
}
/// native.regression.measurement-reuse
#[test]
fn check_measurement_reuse() {
    let (p, r) = ionic();
    let base = [1., 0., 0., 0.];
    for z in [
        [1., 1., 0., 0.],
        [1., 0., 1., 0.],
        [1., 0., 0., 1.],
        [1., 1., 1., 1.],
    ] {
        let mut e = ObservationEvaluator::new(&p, &r).unwrap();
        e.evaluate(&base, true).unwrap();
        let y = e.evaluate(&z, false).unwrap().predictions.clone();
        let v = e.evaluate(&z, true).unwrap();
        let cold = columns(&p, &r, &z);
        assert_eq!(y, v.predictions);
        assert_eq!(v.statuses, cold.statuses);
        for i in 0..2 {
            let floor = if i == 0 {
                1e-12
            } else {
                1e-12 / (2. * 0.0180153 * (0.5 + 0.05 * z[3]))
            };
            agree(v.predictions[i], cold.predictions[i], floor, 1e-10);
        }
        for (&a, &b) in v.jacobian.values().iter().zip(cold.jacobian.values()) {
            agree(a, b, 1e-7 + 5e-6 * b.abs(), 0.);
        }
    }
    let mut two = r.clone();
    two.observations.extend_from_slice(&r.observations);
    let u = two.uncertainty.as_mut().unwrap();
    u.output_sigma = vec![0.005; 4];
    let mut g = u.groups[0].clone();
    g.rows = vec![2, 3];
    g.inputs[0].sigma = 5.;
    g.inputs[1].sigma = 20000.;
    let mut sep = r.clone();
    sep.uncertainty.as_mut().unwrap().groups[0]
        .inputs
        .clone_from(&g.inputs);
    u.groups.push(g);
    let cold = [columns(&p, &r, &base), columns(&p, &sep, &base)];
    for _ in 0..2 {
        let v = columns(&p, &two, &[1., 0., 0., 0., 0., 0., 0.]);
        let q = v.reconciliation.unwrap();
        for i in 0..4 {
            let a = &cold[i / 2];
            assert_eq!(v.predictions[i], a.predictions[i % 2]);
            for c in 0..6 {
                let j = q.column_inputs[c];
                if two.uncertainty.as_ref().unwrap().groups[q.column_groups[c]].rows[0] / 2 == i / 2
                {
                    let b = a.jacobian[(i % 2, 1 + j)];
                    agree(v.jacobian[(i, c + 1)], b, 1e-7 + 5e-6 * b.abs(), 0.);
                    assert_eq!(
                        v.optimizer_gradient[(i, c + 1)],
                        a.optimizer_gradient[(i % 2, 1 + j)]
                    );
                }
            }
        }
        two.uncertainty.as_mut().unwrap().groups.reverse();
    }
}
/// native.regression.prediction-reaction-law
#[test]
fn check_prediction_reaction_law() {
    let p = neutral(3);
    let mut r = linear(false);
    let mut poly = r.observations[0].clone();
    poly.temperature = 350.;
    let mut scalar = poly.clone();
    scalar.reactions[0].law = ReactionLaw::EquilibriumConstant(1.);
    let o = fit(&p, &r, &[scalar, poly.clone()]).unwrap();
    assert_eq!(o.covariance.outcome, C::Available);
    assert_eq!(o.prediction_uncertainty.len(), 2);
    let a = &o.prediction_uncertainty[0];
    assert_eq!(
        (a.outcome, a.observation_status),
        (C::Unavailable, S::InadmissibleTrial)
    );
    assert!(
        a.value.is_none() && a.variance.is_none() && a.message.contains("scalar K admits only A")
    );
    let b = &o.prediction_uncertainty[1];
    assert_eq!(
        (b.outcome, b.observation_status),
        (C::Available, S::Available)
    );
    assert!(b.value.is_some() && b.variance.unwrap() > 0.);
    let run = |r: &Request, row: Observation| {
        let a = fit_sequence(&p, r, &[vec![4.5]], 100, 600., &[row]).unwrap();
        assert_eq!(a.len(), 1);
        assert!(a[0].usable && a[0].covariance.outcome == C::Available);
        assert_eq!(a[0].prediction_uncertainty.len(), 1);
        a[0].prediction_uncertainty[0].clone()
    };
    let a = run(&r, poly.clone());
    r.calibration_laws.get_mut("reaction_a").unwrap().d = 0.;
    for row in r.observations.iter_mut().chain([&mut poly]) {
        row.reactions[0].law = polynomial(&r.calibration_laws["reaction_a"]);
    }
    let b = run(&r, poly);
    assert_eq!(
        (b.outcome, b.observation_status),
        (C::Available, S::Available)
    );
    assert_eq!(b.value.unwrap(), a.value.unwrap());
    assert_eq!(b.variance.unwrap(), a.variance.unwrap());
}
#[track_caller]
fn reject(p: &Parameters, r: &Request, cause: &str) {
    let o = fit(p, r, &[]).unwrap();
    assert_eq!(o.status, "invalid_setup", "{cause} {}", o.message);
    assert!(o.message.contains(cause), "{} vs {cause}", o.message);
}
/// native.regression.measurement-admission
#[test]
fn check_measurement_admission() {
    let p = neutral(3);
    let mut face = request();
    face.coordinates
        .coordinates
        .push(coordinate(F::SegmentCount, &[0], 1., 0.1, 0.5, 5.));
    let x = [0.30000000000000004, 0.2, 0.49999999999999994];
    assert!(x[2] - (0.8 - x[0]) < 0.);
    face.observations.push(Observation {
        form: ResidualForm::Difference,
        ..density(400., 1e5, &x, Vapor)
    });
    face.uncertainty = Some(U {
        groups: vec![G {
            rows: vec![0],
            inputs: vec![input(MoleFraction, 0.002, 0., 0.8, 0)],
            dependent_species: vec![2],
            feed_total_mol: 0.,
        }],
        output_sigma: vec![1.],
        ..Default::default()
    });
    assert_eq!(
        ObservationEvaluator::new(&p, &face)
            .unwrap()
            .evaluate(&[0., 0.], false)
            .unwrap()
            .statuses[0],
        S::Available
    );
    let r = linear(false);
    for (i, cause) in [
        "OutputSigma",
        "InputSigma",
        "Unit",
        "Shape",
        "Shape",
        "RelativeWeight",
        "OverlappingGroups",
        "DuplicateInput",
    ]
    .into_iter()
    .enumerate()
    {
        let mut a = r.clone();
        let u = a.uncertainty.as_mut().unwrap();
        match i {
            0 => u.output_sigma.clear(),
            1 => u.groups[0].inputs[0].sigma = -1.,
            2 => u.groups[0].inputs[0].unit = "C".into(),
            3 => u.correlation = Some(Matrix::zeros(0, 0)),
            4 => u.covariance = Some(Matrix::zeros(0, 0)),
            5 => a.weights = vec![1., 2., 1.],
            6 => u.groups[1].rows = vec![0],
            _ => {
                let v = u.groups[0].inputs[0].clone();
                u.groups[0].inputs.push(v);
            }
        }
        reject(&p, &a, cause);
    }
    let (salt, mut a) = ionic();
    a.observations[0].form = ResidualForm::LogRatio;
    reject(&salt, &a, "ResidualForm");
    a.observations[0].form = ResidualForm::Difference;
    a.observations[1].pressure += 1.;
    reject(&salt, &a, "ConflictingState");
    a.observations[1].pressure -= 1.;
    for rows in [vec![0, 1], vec![1, 0]] {
        let g = &mut a.uncertainty.as_mut().unwrap().groups[0];
        g.rows = rows;
        g.inputs = vec![input(Molality, 0.05, 0., 8., 0)];
        reject(&salt, &a, "MolalityDomain");
    }
    a.observations.truncate(1);
    a.observations[0].kind = K::Density;
    a.observations[0].composition = vec![0.98, 0.01, 0.01];
    a.uncertainty = Some(U {
        groups: vec![G {
            rows: vec![0],
            inputs: vec![input(MoleFraction, 0.001, 0., 0.6, 1)],
            dependent_species: vec![0, 2],
            feed_total_mol: 0.,
        }],
        output_sigma: vec![1.],
        ..Default::default()
    });
    reject(&salt, &a, "FeedBox");
    let bin = neutral(2);
    let mut a = request();
    a.coordinates
        .coordinates
        .push(coordinate(F::Kij, &[1, 2], 0., 0.01, -0.5, 0.5));
    a.observations.push(Observation {
        kind: K::EquilibriumPressure,
        problem: Some(bubble(&model(&bin), 180.)),
        ..Default::default()
    });
    a.uncertainty = Some(U {
        output_sigma: vec![1.],
        groups: vec![G {
            rows: vec![0],
            inputs: vec![input(Pressure, 1000., 1e4, 1e6, 0)],
            ..Default::default()
        }],
        ..Default::default()
    });
    reject(&bin, &a, "UnsupportedInput");
    let mut weighted = r.clone();
    weighted.uncertainty = None;
    weighted.weights = vec![2500.; 3];
    let mut zero = r.clone();
    for g in &mut zero.uncertainty.as_mut().unwrap().groups {
        g.inputs[0].sigma = 0.;
    }
    let run = |r: &Request| settled(fit(&p, r, &[]).unwrap());
    let a = run(&weighted);
    let b = run(&zero);
    assert!(b.reconciliation.unwrap().corrections.is_empty());
    assert_eq!(a.physical, b.physical);
    assert_eq!(a.predictions, b.predictions);
    assert_eq!(a.weighted_residuals, b.weighted_residuals);
    assert_eq!(a.optimizer_jacobian, b.optimizer_jacobian);
    assert_eq!(a.covariance.optimizer, b.covariance.optimizer);
    assert!(a.covariance.variance_factor.is_some() && b.covariance.variance_factor.is_none());
    weighted.weights.clear();
    let a = run(&weighted);
    weighted.uncertainty = Some(Default::default());
    let b = run(&weighted);
    assert_eq!(a.physical, b.physical);
    assert_eq!(a.predictions, b.predictions);
    assert_eq!(a.optimizer_jacobian, b.optimizer_jacobian);
    assert_eq!(a.residual_evaluations, b.residual_evaluations);
    assert_eq!(a.jacobian_evaluations, b.jacobian_evaluations);
    assert_eq!(a.covariance.optimizer, b.covariance.optimizer);
    assert_eq!(a.covariance.variance_factor, b.covariance.variance_factor);
    let mut a = r.clone();
    a.weights = vec![1., 1., 0.];
    let o = run(&a);
    assert_eq!(o.reconciliation.unwrap().corrections.len(), 2);
    assert_eq!(o.statuses[2], S::Available);
    assert!(o.predictions[2].is_finite());
    let mut a = r.clone();
    a.uncertainty.as_mut().unwrap().groups[0].inputs[0].upper = 300.1;
    assert_eq!(run(&a).covariance.outcome, C::ActiveBound);
    let mut a = r.clone();
    a.observations.truncate(1);
    let u = a.uncertainty.as_mut().unwrap();
    u.output_sigma.truncate(1);
    u.groups.truncate(1);
    a.coordinates.coordinates.push(Coordinate {
        scale: 0.1,
        lower: -1.,
        upper: 1.,
        ..rc("reaction_a", RC::A)
    });
    let o = fit(&p, &a, &a.observations).unwrap();
    assert!(
        o.usable && o.covariance.outcome == C::RankDeficient && o.covariance.optimizer.is_empty()
    );
    assert_eq!(o.prediction_uncertainty.len(), 1);
    let v = &o.prediction_uncertainty[0];
    assert!(v.outcome == C::RankDeficient && v.value.is_some() && v.variance.is_none());
    propagation(&p, &r);
}
fn propagation(p: &Parameters, r: &Request) {
    let mut a = intercept(&T, &Y, &[0.02; 3], D, 1e-12);
    a.coordinates
        .coordinates
        .push(r.coordinates.coordinates[0].clone());
    let mut row = r.observations[0].clone();
    row.temperature = 350.;
    for absolute in [true, false] {
        if !absolute {
            a.uncertainty = None;
        }
        let train = fit(p, &a, &[]).unwrap();
        let o = fit(
            p,
            &a,
            &[Observation {
                observed: -10.,
                form: ResidualForm::LogRatio,
                ..row.clone()
            }],
        )
        .unwrap();
        assert_eq!(o.optimizer, train.optimizer);
        assert_eq!(o.predictions, train.predictions);
        assert_eq!(o.optimizer_jacobian, train.optimizer_jacobian);
        assert_eq!(o.final_cost, train.final_cost);
        assert_eq!(
            (o.iterations, o.residual_evaluations, o.jacobian_evaluations),
            (
                train.iterations,
                train.residual_evaluations,
                train.jacobian_evaluations
            )
        );
        assert_eq!(o.covariance.outcome, C::Available);
        assert_eq!(o.covariance.optimizer, train.covariance.optimizer);
        assert_eq!(o.prediction_uncertainty.len(), 1);
        let v = &o.prediction_uncertainty[0];
        assert_eq!(
            (v.outcome, v.observation_status),
            (C::Available, S::Available)
        );
        let c = &o.covariance.optimizer;
        let g = 350. * 0.001;
        let scale = if absolute {
            1.
        } else {
            let f = o.covariance.variance_factor.unwrap();
            assert_ne!(f, 1.);
            f
        };
        let terms = [c[0], (c[1] + c[2]) * g, c[3] * g * g];
        assert!(terms[1].abs() > terms[0].abs() / 2.);
        let round = f64::EPSILON * scale * terms.iter().map(|x| x.abs()).sum::<f64>();
        agree(
            v.variance.unwrap(),
            scale * terms.iter().sum::<f64>(),
            16. * round,
            0.,
        );
        let mut point = a.clone();
        point.observations = vec![row.clone()];
        point.uncertainty = None;
        let h = 0.125;
        let [u, w] = [0, 1].map(|i| {
            let f = |d| {
                let mut x = o.optimizer.clone();
                x[i] += d;
                ObservationEvaluator::new(p, &point)
                    .unwrap()
                    .evaluate(&x, false)
                    .unwrap()
                    .predictions[0]
            };
            (f(h) - f(-h)) / (2. * h)
        });
        agree(
            v.variance.unwrap(),
            scale * (u * u * c[0] + u * w * (c[1] + c[2]) + w * w * c[3]),
            128. * round * v.value.unwrap().abs() / h,
            0.,
        );
    }
    a.observations.truncate(2);
    let o = fit(p, &a, &[row]).unwrap();
    assert!(o.covariance.outcome == C::Available && o.covariance.variance_factor.is_none());
    let v = &o.prediction_uncertainty[0];
    assert!(v.outcome == C::MissingVarianceFactor && v.value.is_some() && v.variance.is_none());
}
