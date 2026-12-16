//! #621 E0. Smooth analytic parity uses #610's 1e-12 target. LU controls
//! match the small-system witnesses, action and polish limits match native policy.
use epcsaft_eq::math::{LuControls, Matrix};
use epcsaft_eq::sensitivity::*;

const POLICY: SensitivityPolicy = SensitivityPolicy {
    lu: LuControls {
        pivot_tolerance: 1e-14,
        residual_tolerance: 1e-12,
    },
    action_backward_error: 1e-10,
    condition_limit: None,
    polish_correction_limit: 1e-12,
};

fn matrix<const M: usize, const N: usize>(a: [[f64; N]; M]) -> Matrix {
    Matrix::from_fn(M, N, |i, j| a[i][j])
}

fn close(actual: &[f64], expected: &[f64]) {
    assert_eq!(actual.len(), expected.len());
    for (&x, &y) in actual.iter().zip(expected) {
        assert!((x - y).abs() <= 1e-12, "{x} vs {y}");
    }
}

fn factor(a: &Matrix) -> EquilibratedFactor {
    EquilibratedFactor::new(a, POLICY).unwrap()
}

// With w = u-v, R = (w-p-q², v-w²-qw-w³) at (p,q)=(1/2,0).
// Exact solution w=p+q², v=w²+qw+w³, u=w+v. Form residual coefficients from
// previously solved lanes only, independently of the closed-form derivatives.
fn path(f: &EquilibratedFactor, d: &[f64], order: usize) -> Result<Vec<Solve>, SensitivityError> {
    f.directional(order, |k, lanes| {
        let w = |i: usize| lanes[i].value[0] - lanes[i].value[1];
        Ok(match k {
            1 => vec![-d[0], -0.5 * d[1]],
            2 => vec![-d[1].powi(2), -2.5 * w(0).powi(2) - d[1] * w(0)],
            3 => vec![0.0, -5.0 * w(0) * w(1) - d[1] * w(1) - w(0).powi(3)],
            _ => unreachable!(),
        })
    })
}

#[test]
fn coupled_implicit_taylor_lanes_and_mixed_derivatives() {
    let f = factor(&matrix([[1., -1.], [-1.75, 2.75]]));
    let a = [2., -0.5];
    let b = [-1., 3.];
    let c = [0.25, 1.];
    let lanes = path(&f, &a, 3).unwrap();
    close(&directional_derivative(&lanes[..1]).unwrap(), &[5.25, 3.25]);
    close(
        &directional_derivative(&lanes[..2]).unwrap(),
        &[19.375, 18.875],
    );
    close(&directional_derivative(&lanes).unwrap(), &[62.25, 62.25]);
    for (directions, expected) in [
        (vec![&a[..], &b[..]], [-11.75, -8.75]),
        (vec![&a[..], &b[..], &c[..]], [49.25, 49.25]),
        (vec![&c[..], &a[..], &b[..]], [49.25, 49.25]),
    ] {
        let k = directions.len();
        let mut calls = 0;
        let actual = mixed_derivative(&directions, |d| {
            calls += 1;
            Ok(path(&f, d, k)?.pop().unwrap().value)
        })
        .unwrap();
        assert_eq!(calls, 1 << (k - 1));
        close(&actual, &expected);
    }
}

#[test]
fn binary_equilibration_condition_and_adjoint_duality() {
    let large = 2.0_f64.powi(26);
    let small = large.recip();
    // Each orientation exercises a different sequence of row and column scalings.
    let j = matrix([[small, 0.5 * large], [0.25 * small, large]]);
    let f = factor(&j);
    let info = f.diagnostics();
    assert_eq!(info.rank, 2);
    assert_eq!(info.classification, Classification::FullRank);
    assert_eq!(info.column, [large, small]);
    assert_eq!(info.row, [1., 1.]);
    close(
        &[
            info.matrix_norm,
            info.inverse_norm.unwrap(),
            info.condition.unwrap(),
        ],
        &[1.5, 12. / 7., 18. / 7.],
    );
    let r = [-2., -2.25];
    let tangent = f.tangent(&r).unwrap();
    close(&tangent.value, &[large, 2. * small]);
    let g = [small, large];
    close(&f.adjoint(&g).unwrap().value, &[6. / 7., 4. / 7.]);
    let direct = g[0] * tangent.value[0] + g[1] * tangent.value[1];
    close(&[f.adjoint_action(&g, &r).unwrap()], &[direct]);
    let transposed = factor(&j.transpose());
    assert_eq!(transposed.diagnostics().row, [large * large / 2., 1.]);
    close(&transposed.solve(&g).unwrap().value, &[6. / 7., 4. / 7.]);
    close(
        &transposed.adjoint(&[2., 2.25]).unwrap().value,
        &[large, 2. * small],
    );
}

#[test]
fn compensated_correction_recovers_small_difference_in_both_orientations() {
    // Determinant -1, with individual determinant products near 1e8.
    let f = factor(&matrix([[10001., 10000.], [10000., 9999.]]));
    for solve in [f.solve(&[1., 1.]), f.adjoint(&[1., 1.])] {
        let result = solve.unwrap();
        close(&result.value, &[1., -1.]);
        assert!(result.diagnostics.backward_error <= POLICY.action_backward_error);
    }
}

#[test]
fn dependent_rows_zero_lines_and_condition_limit_retain_rank_evidence() {
    for j in [
        matrix([[2., 3.], [4., 6.]]),
        matrix([[2., 3.], [0., 0.]]),
        matrix([[2., 0.], [4., 0.]]),
    ] {
        let f = factor(&j);
        assert_eq!(
            f.diagnostics().classification,
            Classification::RankDeficient
        );
        assert_eq!(f.diagnostics().condition, None);
        for attempted in [f.solve(&[0., 0.]), f.adjoint(&[0., 0.])] {
            assert_eq!(
                attempted.unwrap_err(),
                SensitivityError::RankDeficient { rank: 1 }
            );
        }
    }
    let f = EquilibratedFactor::new(
        &matrix([[1., 1.], [1., 1. + 1e-7]]),
        SensitivityPolicy {
            condition_limit: Some(1e6),
            ..POLICY
        },
    )
    .unwrap();
    assert_eq!(f.diagnostics().rank, 2);
    assert_eq!(
        f.diagnostics().classification,
        Classification::IllConditioned
    );
    assert!(
        matches!(f.solve(&[1.,0.]),Err(SensitivityError::IllConditioned{condition}) if condition>1e6)
    );
}

#[test]
fn backward_error_is_relative_even_for_tiny_rhs_and_zero_is_exact() {
    let f = EquilibratedFactor::new(
        &matrix([[3.]]),
        SensitivityPolicy {
            action_backward_error: 0.,
            ..POLICY
        },
    )
    .unwrap();
    assert_eq!(f.solve(&[0.]).unwrap().diagnostics.backward_error, 0.);
    // 1 - 3 * fl(1/3) is 2^-54, although a rounded multiply gives exactly 1.
    for rhs in [1., 2.0_f64.powi(-80)] {
        // Dr = 1 in the forward defect and Dc = 1/4 in the adjoint.
        for (solve, exponent) in [(f.solve(&[rhs]), -54), (f.adjoint(&[rhs]), -56)] {
            let SensitivityError::BackwardErrorExceeded(info) = solve.unwrap_err() else {
                panic!()
            };
            assert_eq!(info.backward_error, 2.0_f64.powi(-55));
            assert_eq!(info.residual, [rhs * 2.0_f64.powi(exponent)]);
        }
    }
}

#[test]
fn overflow_and_invalid_inputs_are_not_rank_defects() {
    for x in [f64::from_bits(1), f64::INFINITY, f64::NAN] {
        assert_eq!(
            EquilibratedFactor::new(&matrix([[x]]), POLICY).unwrap_err(),
            SensitivityError::Overflow
        );
    }
    let f = factor(&matrix([[f64::MAX]]));
    assert_eq!(f.diagnostics().column, [f64::MIN_POSITIVE]);
    assert_eq!(f.solve(&[]).unwrap_err(), SensitivityError::Dimension);
    let f = factor(&matrix([[f64::MIN_POSITIVE]]));
    assert_eq!(
        f.solve(&[f64::MAX]).unwrap_err(),
        SensitivityError::Overflow
    );
    assert_eq!(
        f.directional(4, |_, _| unreachable!()).unwrap_err(),
        SensitivityError::InvalidInput
    );
}

#[test]
fn projection_uses_orthogonal_complement_of_redundant_constraints() {
    let j = matrix([[1., 2., -1.], [2., 4., -2.]]);
    let basis = null_space(&j, POLICY.lu).unwrap();
    assert_eq!(basis.cols(), 2);
    for i in 0..2 {
        let v = basis.column(i);
        close(&[v[0] + 2. * v[1] - v[2]], &[0.]);
    }
    close(
        &project_tangent(&j, &[3., 1., -1.], POLICY.lu).unwrap(),
        &[2., -1., 0.],
    );
    close(
        &project_tangent(&Matrix::identity(2), &[3., 1.], POLICY.lu).unwrap(),
        &[0., 0.],
    );
}

#[test]
fn error_projection_separates_signed_correction_row_floors_and_defect() {
    // G J^-1 = [[1/2,-1/4], [1/2,3/4]] for either choice of h.
    let j = matrix([[2., 1.], [0., 2.]]);
    let g = matrix([[1., 0.], [1., 2.]]);
    for h in [[1., 1.], [0.125, 16.]] {
        let e = linear_error(&j, &h, &[2., 4.], &[0.5, 0.25], &g, POLICY).unwrap();
        close(&e.correction, &[0., -4.]);
        close(&e.floor, &[0.3125, 0.4375]);
        close(&e.defect, &[0., 0.]);
        close(&e.radius, &[0.3125, 4.4375]);
    }
    let e = linear_error(
        &matrix([[3.]]),
        &[1.],
        &[1.],
        &[0.],
        &matrix([[3.]]),
        POLICY,
    )
    .unwrap();
    assert_eq!(e.defect, [2.0_f64.powi(-54)]);
    assert_eq!(
        linear_error(&j, &[1., 1.], &[0., 0.], &[0., -1.], &g, POLICY).unwrap_err(),
        SensitivityError::InvalidInput
    );
}

#[test]
fn clamp_probe_excludes_own_component_and_duals_but_checks_scaled_primals() {
    let f = factor(&matrix([[0., 1., 0.], [1., -0.5, 0.], [0., -9., 1.]]));
    let h = [2., 1., 1.];
    let first = ClampedRow {
        row: 1,
        component: 0,
        solvent_ratio_phase: Some(0),
    };
    let second = ClampedRow {
        row: 0,
        component: 1,
        solvent_ratio_phase: Some(1),
    };
    let probes = f.probe_clamps(&[first], 2, &h).unwrap();
    assert_eq!(probes[0].magnitude, 0.);
    let error = f.probe_clamps(&[first, second], 2, &h).unwrap_err();
    assert_eq!(
        error,
        SensitivityError::ClampDependent(ClampProbe {
            row: 0,
            component: 1,
            magnitude: 0.25
        })
    );
    let f = factor(&matrix([[0., 1., 0.], [1., 0., 0.], [0., -9., 1.]]));
    assert_eq!(f.probe_clamps(&[second], 2, &h).unwrap()[0].magnitude, 0.);
    let same_phase = ClampedRow {
        solvent_ratio_phase: Some(0),
        ..second
    };
    assert_eq!(
        f.probe_clamps(&[first, same_phase], 2, &h).unwrap_err(),
        SensitivityError::ClampedSolventRatio { phase: 0 }
    );
}

#[test]
fn physical_chart_product_tail_survives_projection_cancellation() {
    // fl(3 * fl(1/3)) = 1. The exact product is 1 - 2^-54.
    let e = linear_error(
        &matrix([[3., 0.], [0., 1.]]),
        &[1. / 3., 1.],
        &[-1., 1.],
        &[0., 0.],
        &matrix([[3., 1.]]),
        POLICY,
    )
    .unwrap();
    let tail = 2.0_f64.powi(-54);
    assert_eq!(e.solve.residual, [tail, 0.]);
    assert_eq!(e.correction, [-tail]);
    assert_eq!(e.defect, [tail]);
    assert_eq!(e.radius, [2. * tail]);
}

#[test]
fn higher_order_refusal_keeps_lower_coefficients() {
    let f = factor(&Matrix::identity(1));
    let failure = f
        .directional(3, |k, _| {
            Ok(vec![if k == 3 { f64::INFINITY } else { k as f64 }])
        })
        .unwrap_err();
    assert_eq!(failure.classification(), Some(Classification::Overflow));
    let SensitivityError::HigherOrder { completed, .. } = failure else {
        panic!()
    };
    assert_eq!(completed.len(), 2);
    assert_eq!(completed[0].value, [-1.]);
    assert_eq!(completed[1].value, [-2.]);
}
