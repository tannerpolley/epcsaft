//! Analytic Eq. 3.63 witnesses, including the native solid_complementarity cases.
use epcsaft_eq::boundary_event::*;
use epcsaft_eq::math::{MathError, Matrix};
use epcsaft_eq::solid_lcp::*;

// Native EQUILIBRIUM_ACTION_BACKWARD_ERROR and the workspace LU test cutoff.
// Check analytic values separately at #621's smooth parity tolerance.
const CONTROLS: LcpControls = LcpControls {
    pivot_tolerance: 1e-14,
    action_backward_error: 1e-10,
    amount_tolerance: 0.0,
    max_subsets: 100,
};

fn matrix<const N: usize, const M: usize>(rows: [[f64; M]; N]) -> Matrix {
    Matrix::from_fn(N, M, |i, j| rows[i][j])
}

fn close(x: f64, y: f64) {
    assert!((x - y).abs() <= 1e-12 * y.abs().max(1.), "{x} vs {y}");
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn substitute(h: &[f64], m: &Matrix, u: &[f64]) {
    for (i, &x) in u.iter().enumerate() {
        let d = h[i] + dot(m.row(i), u);
        assert!(x >= 0. && d >= -1e-12);
        close(x * d, 0.);
    }
}

#[test]
fn one_and_two_entering_solids_and_a_rescaled_row() {
    let m = matrix([[2., 1.], [1., 2.]]);
    let one = solid_lcp(&[-1., -0.25], &m, CONTROLS).unwrap();
    assert_eq!(one.status, LcpStatus::Unique);
    assert_eq!(one.branches[0].entering, [0]);
    assert_eq!(one.branches[0].amount_slopes, [0.5, 0.]);
    assert_eq!(one.branches[0].dual_slopes, [0., 0.25]);

    let both = solid_lcp(&[-1., -1.], &m, CONTROLS).unwrap();
    assert_eq!(both.status, LcpStatus::Unique);
    let pair = &both.branches[0];
    assert_eq!(pair.entering, [0, 1]);
    assert!(pair.backward_error <= CONTROLS.action_backward_error);
    for i in 0..2 {
        close(pair.amount_slopes[i], 1. / 3.);
        close(pair.dual_slopes[i], 0.);
    }
    let scaled = solid_lcp(&[-1., -1e-16], &matrix([[1., 0.], [0., 1e-16]]), CONTROLS).unwrap();
    assert_eq!(scaled.status, LcpStatus::Unique);
    assert_eq!(scaled.branches[0].amount_slopes, [1., 1.]);
    assert_eq!(scaled.branches[0].dual_slopes, [0., 0.]);
}

#[test]
fn grazing_is_a_smaller_support_and_positive_slack_blocks_a_ray() {
    let grazing = solid_lcp(&[0., 1.], &matrix([[2., 1.], [1., 2.]]), CONTROLS).unwrap();
    assert_eq!(grazing.status, LcpStatus::Grazing);
    assert!(grazing.branches[0].entering.is_empty());
    let blocked = solid_lcp(&[-1., 1e-16], &matrix([[1., 0.], [0., 0.]]), CONTROLS).unwrap();
    assert_eq!(blocked.status, LcpStatus::Unique);
    assert!(blocked.families.is_empty());
    assert_eq!(blocked.branches[0].amount_slopes, [1., 0.]);
    assert!(blocked.singular_subsets > 0);
}

#[test]
fn proportional_ties_retain_both_vertices_in_declaration_order() {
    for (a, b) in [(1., 1.), (1., 2.), (2., 1.)] {
        let m = matrix([[a * a, a * b], [a * b, b * b]]);
        let result = solid_lcp(&[-a, -b], &m, CONTROLS).unwrap();
        assert_eq!(result.status, LcpStatus::Multiple);
        assert_eq!(result.singular_subsets, 1);
        assert_eq!(result.branches.len(), 2);
        assert_eq!(result.branches[0].amount_slopes, [1. / a, 0.]);
        assert_eq!(result.branches[1].amount_slopes, [0., 1. / b]);
        assert_eq!(result.families.len(), 1);
        let face = &result.families[0];
        assert_eq!(face.vertices, [0, 1]);
        assert!(face.rays.is_empty());
        assert_eq!(face.null_space.len(), 1);
        assert_eq!(face.invariants.len(), 1);
        assert_eq!(face.totals.len(), 1);
        close(face.invariants[0][0] / face.totals[0], a);
        close(face.invariants[0][1] / face.totals[0], b);
        close(dot(&[a, b], &face.null_space[0]), 0.);
        substitute(&[-a, -b], &m, &[0.25 / a, 0.75 / b]);
    }
}

#[test]
fn unbounded_face_spans_vertex_differences_and_kernel_rays() {
    let m = matrix([
        [1., 1., 0., 0.],
        [1., 1., 0., 0.],
        [0., 0., 1., -2.],
        [0., 0., -2., 4.],
    ]);
    let h = [-1., -1., 0., 0.];
    let result = solid_lcp(&h, &m, CONTROLS).unwrap();
    assert_eq!(result.status, LcpStatus::Multiple);
    assert_eq!(result.families.len(), 1);
    let f = &result.families[0];
    assert_eq!(f.vertices, [0, 1]);
    assert_eq!(f.rays.len(), 1);
    assert_eq!(f.rays[0], [0., 0., 1., 0.5]);
    assert_eq!(f.null_space.len(), 2);
    assert_eq!(f.invariants.len(), 2);
    for (row, &total) in f.invariants.iter().zip(&f.totals) {
        close(dot(row, &f.rays[0]), 0.);
        for &j in &f.vertices {
            close(dot(row, &result.branches[j].amount_slopes), total);
        }
    }
    for t in [0., 1., 1e6] {
        substitute(&h, &m, &[0.25, 0.75, t, 0.5 * t]);
    }
}

#[test]
fn changing_dual_rays_must_be_mutually_complementary() {
    let m = matrix([[0., 1.], [1., 0.]]);
    let result = solid_lcp(&[0., 0.], &m, CONTROLS).unwrap();
    assert_eq!(result.status, LcpStatus::Multiple);
    // Each axis is a solution. Their sum violates both complementary rows.
    assert_eq!(result.families.len(), 2);
    for f in &result.families {
        assert_eq!(f.vertices, [0]);
        assert_eq!(f.rays.len(), 1);
        substitute(&[0., 0.], &m, &f.rays[0]);
    }
    assert_ne!(result.families[0].rays, result.families[1].rays);
    let incompatible = solid_lcp(&[0., 1.], &matrix([[0., 0.], [-1., 1.]]), CONTROLS).unwrap();
    assert!(incompatible.families.is_empty());
}

#[test]
fn distinct_duals_are_separate_solutions_and_inconsistency_needs_complete_search() {
    let separate = solid_lcp(&[1.], &matrix([[-1.]]), CONTROLS).unwrap();
    assert_eq!(separate.status, LcpStatus::Multiple);
    assert_eq!(separate.branches.len(), 2);
    assert!(separate.families.is_empty());
    let m = matrix([[0., 0.], [0., 1.]]);
    let impossible = solid_lcp(&[-1., 1.], &m, CONTROLS).unwrap();
    assert!(impossible.branches.is_empty());
    assert_eq!(impossible.status, LcpStatus::Inconsistent);
    assert!(impossible.singular_subsets > 0);
    for forcing in [-1., 1.] {
        let partial = solid_lcp(
            &[forcing, 1.],
            &m,
            LcpControls {
                max_subsets: 1,
                ..CONTROLS
            },
        )
        .unwrap();
        assert_eq!(partial.status, LcpStatus::BudgetTruncated);
        assert_eq!(partial.subsets_examined, 1);
        assert_eq!(partial.branches.len(), usize::from(forcing > 0.));
    }
}

fn event() -> BoundaryEvent<'static> {
    BoundaryEvent {
        fixed_tp: true,
        qualified_parent: true,
        coincident_fluid_event: false,
        weak_solids: &[1, 4],
        listed_solids: &[1, 4],
    }
}

#[test]
fn forward_slopes_on_both_sides_satisfy_the_original_rows() {
    let result = solid_boundary_actions(
        event(),
        BoundaryLinearization {
            jacobian: &matrix([[2.]]),
            f_q_v: &[4.],
            f_u: &matrix([[-2., 2.]]),
            d_q_v: &[1., -0.5],
            d_w: &matrix([[1.], [-1.]]),
            d_u: &Matrix::identity(2),
        },
        CONTROLS,
    )
    .unwrap();
    assert_eq!(result.status, BoundaryStatus::Transverse);
    assert_eq!(result.forcing_h, [-1., 1.5]);
    assert_eq!(result.reduced_matrix_m, matrix([[2., -1.], [-1., 2.]]));
    for (q, side) in [(-0.125, &result.before), (0.125, &result.after)] {
        let branch = &side.incident.branches[0];
        let u = &branch.amount_slopes;
        let d = &branch.dual_slopes;
        let w = side.regular_slopes[0][0];
        // Re-solve the active original equation and the material row at q.
        let amounts = if q < 0. {
            [0., -0.75 * q]
        } else {
            [0.5 * q, 0.]
        };
        for i in 0..2 {
            close(q * u[i], amounts[i]);
            assert!(q * d[i] >= 0.);
            close(amounts[i] * q * d[i], 0.);
        }
        close(2. * w + 4. - 2. * u[0] + 2. * u[1], 0.);
        close(d[0], 1. + w + u[0]);
        close(d[1], -0.5 - w + u[1]);
    }
}

fn reduced<'a>(h: &'a [f64], m: &'a Matrix) -> BoundaryActionResult {
    solid_boundary_actions(
        event(),
        BoundaryLinearization {
            jacobian: &Matrix::identity(0),
            f_q_v: &[],
            f_u: &matrix::<0, 2>([]),
            d_q_v: h,
            d_w: &matrix([[], []]),
            d_u: m,
        },
        CONTROLS,
    )
    .unwrap()
}

#[test]
fn before_side_converts_the_entire_family_and_leaves_no_unique_action() {
    let tie = reduced(&[1., 1.], &matrix([[1., 1.], [1., 1.]]));
    assert_eq!(tie.status, BoundaryStatus::SimultaneousEvents);
    let before = &tie.before.incident;
    assert_eq!(before.branches.len(), 2);
    assert_eq!(before.families[0].totals, [-1.]);
    assert_eq!(before.branches[0].amount_slopes, [-1., 0.]);
    assert_eq!(tie.after.incident.branches[0].dual_slopes, [1., 1.]);
    let ray = reduced(&[0., 0.], &matrix([[0., 0.], [0., 1.]]));
    assert_eq!(ray.before.incident.families[0].rays, [[-1., 0.]]);
    assert_eq!(ray.after.incident.families[0].rays, [[1., 0.]]);
}

#[test]
fn admission_singular_chart_and_shared_budget_are_distinct() {
    let run = |event, jacobian, limit| {
        solid_boundary_actions(
            event,
            BoundaryLinearization {
                jacobian: &matrix([[jacobian]]),
                f_q_v: &[0.],
                f_u: &matrix([[0., 0.]]),
                d_q_v: &[1., 1.],
                d_w: &matrix([[0.], [0.]]),
                d_u: &Matrix::identity(2),
            },
            LcpControls {
                max_subsets: limit,
                ..CONTROLS
            },
        )
    };
    for ev in [
        BoundaryEvent {
            coincident_fluid_event: true,
            ..event()
        },
        BoundaryEvent {
            listed_solids: &[1],
            ..event()
        },
    ] {
        assert_eq!(
            run(ev, 1., 8).unwrap_err(),
            BoundaryError::SimultaneousEvents
        );
    }
    assert_eq!(
        run(
            BoundaryEvent {
                listed_solids: &[4, 1],
                ..event()
            },
            1.,
            8
        )
        .unwrap_err(),
        BoundaryError::InvalidWeakList
    );
    assert_eq!(
        run(event(), 0., 8).unwrap_err(),
        BoundaryError::SingularJacobian
    );
    let partial = run(event(), 1., 5).unwrap();
    assert_eq!(partial.status, BoundaryStatus::BudgetTruncated);
    assert_eq!(partial.before.incident.status, LcpStatus::Unique);
    assert_eq!(partial.after.incident.subsets_examined, 1);
    assert_eq!(partial.after.incident.status, LcpStatus::BudgetTruncated);
    assert_eq!(
        run(event(), 1., 8).unwrap().status,
        BoundaryStatus::Transverse
    );
}

#[test]
fn invalid_inputs_are_not_classified_as_physical_inconsistency() {
    assert_eq!(
        solid_lcp(&[0.], &Matrix::identity(2), CONTROLS).unwrap_err(),
        MathError::Dimension
    );
    assert_eq!(
        solid_lcp(&[0.], &matrix([[f64::NAN]]), CONTROLS).unwrap_err(),
        MathError::NonFinite
    );
    assert_eq!(
        solid_lcp(
            &[0.],
            &Matrix::identity(1),
            LcpControls {
                action_backward_error: -1.,
                ..CONTROLS
            }
        )
        .unwrap_err(),
        MathError::InvalidInput
    );
}

#[test]
fn unresolved_pivots_and_amount_signs_do_not_prove_inconsistency() {
    // The exact solution is (1,1). Both singleton supports have negative
    // slack, while the second pivot lies below the chosen rank cutoff.
    let delta = 1e-9;
    let singular = solid_lcp(
        &[-2., -2. - delta],
        &matrix([[1., 1.], [1., 1. + delta]]),
        LcpControls {
            pivot_tolerance: 1e-8,
            ..CONTROLS
        },
    )
    .unwrap();
    assert_eq!(singular.status, LcpStatus::Singular);
    assert!(singular.branches.is_empty());
    assert_eq!(singular.singular_subsets, 1);

    let small = solid_lcp(
        &[-1e-16],
        &Matrix::identity(1),
        LcpControls {
            amount_tolerance: f64::EPSILON,
            ..CONTROLS
        },
    )
    .unwrap();
    assert_eq!(small.status, LcpStatus::Grazing);
    assert!(small.branches.is_empty());
    assert_eq!(small.unresolved_amounts[0].amount_slopes, [1e-16]);
}
