//! Analytic small-system and equilibrium amount-program witnesses for #621.
use epcsaft_eq::math::*;
const INF: f64 = f64::INFINITY;

const T: f64 = 1e-12;
const LU: LuControls = LuControls {
    pivot_tolerance: 1e-14,
    residual_tolerance: T,
};
const CONTROLS: SimplexControls = SimplexControls {
    lu: LU,
    feasibility_tolerance: T,
    optimality_tolerance: T,
    ray_tolerance: T,
    row_scale_cap: 1e12,
    max_iterations: 100,
};
const JACOBI: JacobiControls = JacobiControls {
    tolerance: 1e-14,
    max_sweeps: 50,
};

fn matrix<const M: usize, const N: usize>(rows: [[f64; N]; M]) -> Matrix {
    Matrix::from_fn(M, N, |i, j| rows[i][j])
}
fn close(x: f64, y: f64) {
    assert!((x - y).abs() <= T, "{x} vs {y}");
}
fn same(x: &[f64], y: &[f64]) {
    assert_eq!(x.len(), y.len());
    for (&a, &b) in x.iter().zip(y) {
        close(a, b);
    }
}
fn dot(a: &[f64], x: &[f64]) -> f64 {
    assert_eq!(a.len(), x.len());
    a.iter().zip(x).map(|(a, x)| a * x).sum()
}
fn mul(a: &Matrix, x: &[f64]) -> Vec<f64> {
    (0..a.rows()).map(|i| dot(a.row(i), x)).collect()
}
fn orthogonal(q: &Matrix) {
    assert_eq!(q.rows(), q.cols());
    for i in 0..q.cols() {
        for j in 0..q.cols() {
            close(dot(&q.column(i), &q.column(j)), f64::from(i == j));
        }
    }
}

#[test]
fn complete_pivots_reconstruct_rectangular_zero_and_deficient_matrices() {
    let wide = matrix([[0., 2., 4., 1.], [3., 0., 6., 2.], [3., 2., 10., 3.]]);
    for (a, rank) in [
        (wide.clone(), 2),
        (wide.transpose(), 2),
        (matrix([[0., 1., 2.], [3., 5., 4.]]), 2),
        (matrix([[0., 0., 0.], [0., 0., 0.]]), 0),
        (matrix([[0., 3., 4.], [1., 2., 1.], [2., 6., 8.]]), 3),
    ] {
        let lu = FullPivLU::factor(&a, LU).unwrap();
        assert_eq!(lu.rank(), rank);
        let f = lu.packed();
        for (i, &r) in lu.row_permutation().iter().enumerate() {
            for (j, &c) in lu.column_permutation().iter().enumerate() {
                let product = (0..=i.min(j))
                    .map(|k| {
                        let l = if i == k { 1.0 } else { f[(i, k)] };
                        l * f[(k, j)]
                    })
                    .sum();
                close(product, a[(r, c)]);
            }
        }
        let kernel = lu.kernel().unwrap();
        assert_eq!(kernel.cols(), a.cols() - rank);
        assert_eq!(
            FullPivLU::factor(&kernel, LU).unwrap().rank(),
            kernel.cols()
        );
        for j in 0..kernel.cols() {
            same(&mul(&a, &kernel.column(j)), &vec![0.; a.rows()]);
        }
        let image = lu.image();
        assert_eq!(FullPivLU::factor(&image, LU).unwrap().rank(), rank);
        for j in 0..rank {
            same(&image.column(j), &a.column(lu.column_permutation()[j]));
        }
        let rhs = mul(&a, &vec![1.; a.cols()]);
        same(&mul(&a, &lu.solve(&rhs).unwrap()), &rhs);
        let at = a.transpose();
        let rhs = mul(&at, &vec![1.; at.cols()]);
        same(&mul(&at, &lu.solve_transpose(&rhs).unwrap()), &rhs);
    }
}

#[test]
fn checked_solve_and_ill_conditioned_rank_transition() {
    let a = matrix([[0., 1e-13], [1., 0.]]);
    let lu = FullPivLU::factor(&a, LU).unwrap();
    assert_eq!(lu.rank(), 2);
    same(&lu.solve(&[2e-13, -3.]).unwrap(), &[-3., 2.]);
    same(&lu.solve_transpose(&[-3., 2e-13]).unwrap(), &[2., -3.]);
    let truncated = FullPivLU::factor(
        &a,
        LuControls {
            pivot_tolerance: T,
            ..LU
        },
    )
    .unwrap();
    assert_eq!(truncated.rank(), 1);
    assert_eq!(truncated.solve(&[1., 1.]), Err(MathError::Residual));
    let zero = FullPivLU::factor(&matrix([[0.]]), LU).unwrap();
    assert_eq!(zero.solve(&[1.]), Err(MathError::Residual));
    assert_eq!(zero.solve(&[]), Err(MathError::Dimension));
}

#[test]
fn large_forcing_preserves_the_unforced_equation() {
    // The first elimination mixes 1e9 into the zero RHS. Without refinement
    // the unscaled second equation has a residual of about 1.1e-8.
    let a = matrix([[3., 2., 1.], [1., 1., 0.], [1., 0., 2.]]);
    let lu = FullPivLU::factor(&a, LU).unwrap();
    let x = lu.solve(&[1e9, 0., 2e9]).unwrap();
    assert!((x[0] + x[1]).abs() < 1e-14);
    same(&x, &[0., 0., 1e9]);
}

#[test]
fn pivoted_qr_and_minimum_norm_least_squares() {
    // Third row is the sum of the first two. The left-null component of
    // b is [1,1,-1], and minimum norm requires x[2] = x[0] + x[1].
    let a = matrix([[1., 0., 1.], [0., 1., 1.], [1., 1., 2.]]);
    let qr = PivotedQr::factor(&a, LU).unwrap();
    assert_eq!(qr.rank, 2);
    assert_eq!(qr.permutation[0], 2);
    orthogonal(&qr.q);
    for j in 0..a.cols() {
        same(&mul(&qr.q, &qr.r.column(j)), &a.column(qr.permutation[j]));
    }
    same(&qr.minimum_norm(&[5., 6., 8.]).unwrap(), &[1., 2., 3.]);
}

#[test]
fn curvature_and_indefinite_kkt_systems() {
    let l = cholesky(&matrix([[4., 2.], [2., 10.]]), LU).unwrap();
    same(l.row(0), &[2., 0.]);
    same(l.row(1), &[1., 3.]);
    let kkt = matrix([[0., 2.], [2., 0.]]);
    assert_eq!(cholesky(&kkt, LU), Err(MathError::NotPositiveDefinite));
    same(&solve_symmetric(&kkt, &[4., -2.], LU).unwrap(), &[-1., 2.]);
    let a = matrix([[2., 1., 0.], [1., 2., 1.], [0., 1., 2.]]);
    let (values, vectors) = symmetric_eigen(&a, JACOBI).unwrap();
    same(&values, &[2. - 2f64.sqrt(), 2., 2. + 2f64.sqrt()]);
    orthogonal(&vectors);
    for (j, &lambda) in values.iter().enumerate() {
        let v = vectors.column(j);
        same(
            &mul(&a, &v),
            &v.iter().map(|x| lambda * x).collect::<Vec<_>>(),
        );
    }
}

#[test]
fn rectangular_svd_preserves_both_null_spaces_and_small_modes() {
    let wide = matrix([[1., 0., 1., 0.], [0., 1., 1., 0.], [1., 1., 2., 0.]]);
    for a in [&wide, &wide.transpose()] {
        same(&check_svd(a, 2), &[3., 1., 0.]);
    }
    let tiny = check_svd(&matrix([[1., 0.], [0., 1e-15]]), 2);
    close(tiny[1] / 1e-15, 1.);
}

fn optimal(lp: LinearProgram<'_>, value: f64) -> SimplexResult {
    let out = lp.solve(CONTROLS);
    assert_eq!(out.status, SimplexStatus::Optimal, "{out:?}");
    same(&mul(lp.a, &out.x), lp.b);
    close(dot(lp.c, &out.x), value);
    let mut dual = dot(lp.b, &out.y);
    for (j, &x) in out.x.iter().enumerate() {
        let r = lp.c[j] - dot(&lp.a.column(j), &out.y);
        close(out.reduced_costs[j], r);
        let (lo, hi) = (lp.lower[j], lp.upper[j]);
        assert!(lo - T <= x && x <= hi + T);
        match out.basis[j] {
            BasisStatus::Basic | BasisStatus::Free => close(r, 0.),
            BasisStatus::Lower => {
                close(x, lo);
                assert!(r >= -T);
            }
            BasisStatus::Upper => {
                close(x, hi);
                assert!(r <= T);
            }
            BasisStatus::Fixed => {
                close(x, hi);
                close(x, lo);
            }
        }
        if lo.is_finite() {
            close(r.max(0.) * (x - lo), 0.);
            dual += r.max(0.) * lo;
        } else {
            assert!(r <= T);
        }
        if hi.is_finite() {
            close(r.min(0.) * (hi - x), 0.);
            dual += r.min(0.) * hi;
        } else {
            assert!(r >= -T);
        }
    }
    close(dual, value);
    out
}

#[test]
fn shifted_reflected_free_and_fixed_coordinates_restore_costs_and_duals() {
    let a = matrix([[1., 1., 1., 1., 0.], [0., 1., 0., 0., 1.]]);
    let lp = LinearProgram {
        a: &a,
        b: &[-2., 4.],
        c: &[1., -3., 2., 7., 1.],
        lower: &[-INF, -INF, -2., 1., 0.],
        upper: &[INF, 3., 6., 1., INF],
    };
    let out = optimal(lp, -9.);
    same(&out.x, &[-4., 3., -2., 1., 1.]);
    same(&out.y, &[1., 1.]);
    assert_eq!(out.basis[3], BasisStatus::Fixed);
}

#[test]
fn bound_flips_and_empty_row_space() {
    let a = Matrix::new(0, 3, vec![]).unwrap();
    let lp = LinearProgram {
        a: &a,
        b: &[],
        c: &[-2., 1., 0.],
        lower: &[-1., 2., -INF],
        upper: &[3., INF, INF],
    };
    let out = optimal(lp, -4.);
    same(&out.x, &[3., 2., 0.]);
    assert_eq!(
        out.basis,
        [BasisStatus::Upper, BasisStatus::Lower, BasisStatus::Free]
    );
    assert_eq!(out.iterations, 1);
}

#[test]
fn phase_one_separates_box_from_rows_in_original_coordinates() {
    let a = matrix([[1., 1., 0.], [-1., 1., 1.]]);
    let lp = LinearProgram {
        a: &a,
        b: &[4., 1.],
        c: &[0.; 3],
        lower: &[-INF, -1., 2.],
        upper: &[INF, 1., 2.],
    };
    let out = lp.solve(CONTROLS);
    let SimplexStatus::Infeasible { dual_ray: y } = out.status else {
        panic!("{out:?}")
    };
    close(dot(&a.column(0), &y), 0.);
    let support = [-1., 1.]
        .iter()
        .map(|&x| dot(&mul(&a, &[0., x, 2.]), &y))
        .fold(-INF, f64::max);
    assert!(dot(lp.b, &y) > support + T);
}

#[test]
fn redundant_equations_keep_original_dual_order_and_detect_inconsistency() {
    let a = matrix([[1., 1.], [-2., -2.], [0., 0.]]);
    let lp = LinearProgram {
        a: &a,
        b: &[2., -4., 0.],
        c: &[3., 2.],
        lower: &[0.; 2],
        upper: &[INF; 2],
    };
    same(&optimal(lp, 4.).x, &[0., 2.]);
    let bad = LinearProgram {
        b: &[2., -5., 0.],
        ..lp
    };
    let SimplexStatus::Infeasible { dual_ray: y } = bad.solve(CONTROLS).status else {
        panic!()
    };
    assert!(dot(&a.column(0), &y) <= T && dot(bad.b, &y) > T);
}

#[test]
fn improving_ray_has_feasible_base_and_respects_one_sided_bounds() {
    let a = matrix([[1., 1., 1., 1.]]);
    let lp = LinearProgram {
        a: &a,
        b: &[2.],
        c: &[-1., 1., 0., 0.],
        lower: &[1., -INF, 0., 2.],
        upper: &[INF, 3., 5., 2.],
    };
    let out = lp.solve(CONTROLS);
    let SimplexStatus::Unbounded { primal_ray: d } = out.status else {
        panic!("{out:?}")
    };
    same(&mul(&a, &d), &[0.]);
    assert!(dot(lp.c, &d) < -T && d[0] >= 0. && d[1] <= 0.);
    same(&d[2..], &[0., 0.]);
    for t in [0., 1., 1e6] {
        let x: Vec<_> = out.x.iter().zip(&d).map(|(v, r)| v + t * r).collect();
        same(&mul(&a, &x), lp.b);
        assert!(
            x.iter()
                .enumerate()
                .all(|(j, &v)| lp.lower[j] <= v && v <= lp.upper[j])
        );
    }
}

#[test]
fn bland_order_terminates_on_beales_degenerate_cycle() {
    let a = matrix([
        [0.5, -5.5, -2.5, 9., 1., 0., 0.],
        [0.5, -1.5, -0.5, 1., 0., 1., 0.],
        [1., 0., 0., 0., 0., 0., 1.],
    ]);
    let lp = LinearProgram {
        a: &a,
        b: &[0., 0., 1.],
        c: &[-10., 57., 9., 24., 0., 0., 0.],
        lower: &[0.; 7],
        upper: &[INF; 7],
    };
    let out = optimal(lp, -1.);
    same(&out.x[..4], &[1., 0., 1., 0.]);
    let limited = lp.solve(SimplexControls {
        max_iterations: 1,
        ..CONTROLS
    });
    assert_eq!(limited.status, SimplexStatus::IterationLimit);
    assert_eq!(limited.iterations, 1);
}

#[test]
fn frozen_assemblage_maximizes_favorable_product_and_recovers_trace_shadow_price() {
    // Two present components, incoming 1:2 solid limited by the second balance.
    let a = matrix([[1., 0., 1.], [0., 1., 2.]]);
    let lp = LinearProgram {
        a: &a,
        b: &[1., 0.5],
        c: &[0., 0., -1.],
        lower: &[0.; 3],
        upper: &[INF; 3],
    };
    same(&optimal(lp, -0.25).x, &[0.75, 0., 0.25]);
    let trace = LinearProgram {
        c: &[0., 0., -1e-16],
        ..lp
    };
    let out = optimal(trace, -0.25e-16);
    same(&out.x, &[0.75, 0., 0.25]);
    close(out.y[1] / 1e-16, -0.5);
}

#[test]
fn donor_transfer_respects_each_phases_charge_and_available_cells() {
    // Separate neutral withdrawals require equal cation/anion amounts per phase.
    let a = matrix([
        [1., 0., 1., 0., -1.],
        [1., -1., 0., 0., 0.],
        [0., 0., 1., -1., 0.],
    ]);
    let lp = LinearProgram {
        a: &a,
        b: &[0.; 3],
        c: &[0., 0., 0., 0., -1.],
        lower: &[0.; 5],
        upper: &[0.3, 0.2, 0.1, 0.4, INF],
    };
    same(&optimal(lp, -0.3).x, &[0.2, 0.2, 0.1, 0.1, 0.3]);
}

#[test]
fn inventory_bounds_exclude_unsupported_species_and_enforce_fraction_floor() {
    // Homogeneous inventories and sum(x)=1, last variable is scaled inverse total.
    let a = matrix([
        [1., 0., 1., 0., -2.],
        [0., 1., 1., 1., -1.],
        [1., 1., 1., 1., 0.],
    ]);
    let lp = LinearProgram {
        a: &a,
        b: &[0., 0., 1.],
        c: &[0., 0., -1., 0., 0.],
        lower: &[0.1, 0.1, 0.1, 0., 0.],
        upper: &[INF, INF, INF, 0., INF],
    };
    same(&optimal(lp, -0.35).x, &[0.55, 0.1, 0.35, 0., 0.45]);
    let zero = matrix([[1., 1., 0.], [0., 0., 1.]]);
    let lp = LinearProgram {
        a: &zero,
        b: &[1., 0.],
        c: &[0., 0., -1.],
        lower: &[0.; 3],
        upper: &[INF; 3],
    };
    same(&optimal(lp, 0.).y, &[0., -1.]);
}

#[test]
fn invalid_and_uncertified_results_are_numerical_failures() {
    let a = matrix([[1., -1.]]);
    let lp = LinearProgram {
        a: &a,
        b: &[0.],
        c: &[-1., 0.],
        lower: &[0.; 2],
        upper: &[INF; 2],
    };
    assert_eq!(
        lp.solve(SimplexControls {
            ray_tolerance: 2.,
            ..CONTROLS
        })
        .status,
        SimplexStatus::NumericalFailure
    );
    assert_eq!(
        LinearProgram {
            b: &[f64::NAN],
            ..lp
        }
        .solve(CONTROLS)
        .status,
        SimplexStatus::NumericalFailure
    );
}

#[test]
fn bounded_vertices_match_independent_enumeration_with_signed_rows() {
    // For x0 - 2*x1 + x2 = b every vertex fixes at least two coordinates.
    // Sweep all integral b across the feasible interval including both ends.
    let a = matrix([[1., -2., 1.]]);
    let lower = [-2., -1., 0.];
    let upper = [1., 2., 2.];
    for b in -6..=5 {
        for cost in [[-2., 1., 3.], [1., 2., -1.], [0., 1., 0.]] {
            let lp = LinearProgram {
                a: &a,
                b: &[f64::from(b)],
                c: &cost,
                lower: &lower,
                upper: &upper,
            };
            let mut best = INF;
            for j in 0..3 {
                for mask in 0..8 {
                    let mut x = std::array::from_fn::<_, 3, _>(|k| {
                        if mask & (1 << k) == 0 {
                            lower[k]
                        } else {
                            upper[k]
                        }
                    });
                    x[j] += (lp.b[0] - dot(a.row(0), &x)) / a[(0, j)];
                    if lower[j] <= x[j] && x[j] <= upper[j] {
                        best = best.min(dot(&cost, &x));
                    }
                }
            }
            optimal(lp, best);
        }
    }
}

#[test]
fn a_tiny_coefficient_on_an_infinite_interval_cannot_certify_infeasibility() {
    // The capped scaled coefficient is 1e-18, below the pricing tolerance,
    // but x=1e30 is feasible. A positive dual has infinite support here.
    let a = matrix([[1e-30]]);
    let lp = LinearProgram {
        a: &a,
        b: &[1.],
        c: &[0.],
        lower: &[0.],
        upper: &[INF],
    };
    let out = lp.solve(CONTROLS);
    assert_eq!(out.status, SimplexStatus::NumericalFailure);
    // Raising the caller's cap resolves pricing and recovers the feasible point.
    let resolved = lp.solve(SimplexControls {
        row_scale_cap: 1e20,
        ..CONTROLS
    });
    assert_eq!(resolved.status, SimplexStatus::Optimal);
    close(resolved.x[0] * 1e-30, 1.);
}

#[test]
fn rank_counts_a_late_pivot_after_growth_in_the_trailing_block() {
    // Complete pivot magnitudes are 1, 8e-15 and 1.6e-14.
    let a = matrix([[1., 0., 0.], [0., 8e-15, 8e-15], [0., 8e-15, -8e-15]]);
    let lu = FullPivLU::factor(&a, LU).unwrap();
    assert_eq!(lu.rank(), 2);
    assert_eq!(lu.image().column(1), a.column(2));
    same(&lu.kernel().unwrap().column(0), &[0., 1., 0.]);
    same(&lu.solve(&[1., 8e-15, -8e-15]).unwrap(), &[1., 0., 1.]);
}

const PIVOT_CASES: [(f64, f64, f64); 4] = [
    (0.3, 0.7, 0.3),
    (0.7, 0.3, 0.9),
    (0.9, 0.7, 1.1),
    (1.1, 0.3, 0.7),
];

#[test]
fn proportional_column_leaves_degenerate_basic_at_zero() {
    for (p, q, r) in PIVOT_CASES {
        let lp = LinearProgram {
            a: &matrix([[p, q, 1.3 * p], [q, r, 1.3 * q]]),
            b: &[p, q],
            c: &[0., 0., -1.],
            lower: &[0.; 3],
            upper: &[INF; 3],
        };
        same(&optimal(lp, -1. / 1.3).x, &[0., 0., 1. / 1.3]);
    }
}

fn nonnegative_ray(lp: LinearProgram<'_>) -> Vec<f64> {
    let out = lp.solve(CONTROLS);
    let SimplexStatus::Unbounded { primal_ray } = out.status else {
        panic!("{out:?}");
    };
    assert!(primal_ray.iter().all(|&v| v >= 0.));
    assert!(dot(lp.c, &primal_ray) < 0.);
    for (i, &b) in lp.b.iter().enumerate() {
        let scale = b.abs().max(1.);
        close(dot(lp.a.row(i), &out.x) / scale, b / scale);
        close(dot(lp.a.row(i), &primal_ray) / scale, 0.);
    }
    primal_ray
}

#[test]
fn opposite_proportional_column_has_no_blocking_basic() {
    for (p, q, r) in PIVOT_CASES {
        let lp = LinearProgram {
            a: &matrix([[p, q, -1.3 * p], [q, r, -1.3 * q]]),
            b: &[p + q, q + r],
            c: &[0., 0., -1.],
            lower: &[0.; 3],
            upper: &[INF; 3],
        };
        let d = nonnegative_ray(lp);
        close(d[0] / d[2], 1.3);
        close(d[1] / d[2], 0.);
    }
}

#[test]
fn inconsistent_decimal_rows_certify_with_infinite_bounds() {
    for (a, b) in [
        (matrix([[0.3, 0.7], [0.9, 2.1]]), vec![1., 4.]),
        (
            matrix([[0.3, 0.7, 0.1], [0.9, 2.1, 0.3], [0.1, 0.2, 1.]]),
            vec![1., 4., 1.],
        ),
    ] {
        for lower in [0., -INF] {
            let lp = LinearProgram {
                a: &a,
                b: &b,
                c: &vec![0.; a.cols()],
                lower: &vec![lower; a.cols()],
                upper: &vec![INF; a.cols()],
            };
            let out = lp.solve(CONTROLS);
            let SimplexStatus::Infeasible { dual_ray } = out.status else {
                panic!("{out:?}")
            };
            assert!(dot(&b, &dual_ray) > T);
            for j in 0..a.cols() {
                close(dot(&a.column(j), &dual_ray), 0.);
            }
        }
    }
}

#[test]
fn recession_survives_large_balance_units() {
    nonnegative_ray(LinearProgram {
        a: &matrix([[0.3e5, 0.7e5, -1.1e5], [0.7e5, 0.3e5, -1.7e5]]),
        b: &[1e5, 1e5],
        c: &[0., 0., -1.],
        lower: &[0.; 3],
        upper: &[INF; 3],
    });
}

#[test]
fn trace_cost_certifies_strict_descent() {
    nonnegative_ray(LinearProgram {
        a: &matrix([[1., -1.]]),
        b: &[0.],
        c: &[-1e-16, 0.],
        lower: &[0.; 2],
        upper: &[INF; 2],
    });
}

#[test]
fn large_costs_restore_shadow_prices_and_strong_duality() {
    let lp = LinearProgram {
        a: &matrix([[0.3, 0.7, 1.], [0.7, 0.3, 0.5]]),
        b: &[1., 1.],
        c: &[-1.3e5, -2.7e5, -1.9e5],
        lower: &[0.; 3],
        upper: &[INF; 3],
    };
    let out = lp.solve(CONTROLS);
    assert_eq!(out.status, SimplexStatus::Optimal, "{out:?}");
    same(&out.x, &[1., 1., 0.]);
    close(out.y[0] / -375000., 1.);
    close(out.y[1] / -25000., 1.);
    close(out.reduced_costs[2] / 197500., 1.);
    let primal = dot(lp.c, &out.x);
    close(primal / -400000., 1.);
    close(dot(lp.b, &out.y) / primal, 1.);
}

#[test]
fn inverse_column_preserves_an_isolated_balance_after_cancellation() {
    // Nearly equal columns give a large inverse response. Complete pivoting
    // mixes it into the isolated third row, whose exact solution is zero.
    let gap = 2.0_f64.powi(-36);
    let a = matrix([[1., 1., 1.3125], [1.25, 1.25 + gap, 0.75], [0., 0., 0.75]]);
    let lu = FullPivLU::factor(&a, LU).unwrap();
    let x = lu.solve(&[1., 0., 0.]).unwrap();
    let response = 1.25 / gap;
    assert!((x[0] - (response + 1.)).abs() <= T * response);
    assert!((x[1] + response).abs() <= T * response);
    assert!((0.75 * x[2]).abs() <= T);
}

#[test]
fn refinement_rejects_an_unrepresentable_exact_solution() {
    // The rounded product 3 * fl(1/3) is one, but its exact defect is 2^-54.
    let controls = LuControls {
        residual_tolerance: 0.,
        ..LU
    };
    let lu = FullPivLU::factor(&matrix([[3.]]), controls).unwrap();
    assert_eq!(lu.solve(&[1.]), Err(MathError::Residual));
}

#[test]
#[ignore = "manual allocation microbenchmark"]
fn measure_simplex() {
    // Two candidate columns per balance. Phase II replaces every phase I basic.
    let a = Matrix::from_fn(12, 24, |i, j| f64::from(i == j % 12));
    let cost = std::array::from_fn::<_, 24, _>(|j| f64::from(j < 12));
    let lp = LinearProgram {
        a: &a,
        b: &[1.; 12],
        c: &cost,
        lower: &[0.; 24],
        upper: &[INF; 24],
    };
    let repeats = std::env::var("EQ_REPEATS").map_or(1, |n| n.parse::<usize>().unwrap());
    for _ in 0..repeats {
        let result = std::hint::black_box(lp.solve(CONTROLS));
        assert_eq!(result.status, SimplexStatus::Optimal);
        assert_eq!(result.iterations, 24);
    }
}

const STRICT: JacobiControls = JacobiControls {
    tolerance: f64::EPSILON,
    max_sweeps: 200,
};

#[test]
fn jacobi_cancellation_at_machine_precision() {
    let mut cases = vec![
        matrix([[29., -3.], [25., 15.], [9., 2.]]),
        matrix([[75., 15.], [33., 69.], [18., 14.]]),
    ];
    for (mut s, transpose) in [(747219768_u32, false), (2572497934, true)] {
        let mut r = Matrix::identity(6);
        for j in 0..6 {
            r[(j, j)] -= 0.12 * j as f64;
            for i in 0..j {
                s = s.wrapping_mul(1664525).wrapping_add(1013904223);
                r[(i, j)] = 0.8 * (f64::from(s) / 4294967296.0 - 0.5);
            }
        }
        if transpose {
            r = r.transpose();
        }
        let padded = Matrix::from_fn(10, 6, |i, j| if i < 6 { r[(i, j)] } else { 0. });
        cases.extend([r, padded.transpose(), padded]);
    }
    for a in &cases {
        check_svd(a, a.rows().min(a.cols()));
    }
}

fn check_svd(a: &Matrix, rank: usize) -> Vec<f64> {
    let Svd { u, values, v } = Svd::factor(a, STRICT).unwrap();
    let (m, n) = (a.rows(), a.cols());
    assert_eq!(values.len(), m.min(n));
    assert!(values.windows(2).all(|s| s[0] >= s[1]));
    assert!(values.iter().all(|&s| s.is_finite() && s >= 0.));
    // Binary64 roundoff accumulated over dimension-length products,
    // with headroom for the rotations, QR completion and verification.
    let tol = 8. * m.max(n) as f64 * f64::EPSILON;
    let norm = (0..m)
        .map(|i| a.row(i).iter().map(|x| x.abs()).sum::<f64>())
        .fold(0., f64::max);
    for (q, dim) in [(&u, m), (&v, n)] {
        assert_eq!((q.rows(), q.cols()), (dim, dim));
        for i in 0..dim {
            let err = (0..dim)
                .map(|j| (dot(&q.column(i), &q.column(j)) - f64::from(i == j)).abs())
                .sum::<f64>();
            assert!(err <= tol, "orthogonality {err}");
        }
    }
    for i in 0..m {
        let err = (0..n)
            .map(|j| {
                let entry = values
                    .iter()
                    .enumerate()
                    .map(|(k, s)| u[(i, k)] * s * v[(j, k)])
                    .sum::<f64>();
                (entry - a[(i, j)]).abs()
            })
            .sum::<f64>();
        assert!(err <= tol * norm, "reconstruction {err}");
        let null = (rank..n)
            .map(|j| dot(a.row(i), &v.column(j)).abs())
            .sum::<f64>();
        assert!(null <= tol * norm, "null space {null}");
    }
    values
}

#[test]
fn jacobi_scale_and_sweep_limits() {
    for scale in [1e-250, 1e250] {
        let s = check_svd(&matrix([[3. * scale, scale], [scale, 3. * scale]]), 2);
        assert!((s[0] / scale - 4.).abs() <= 16. * f64::EPSILON);
        assert!((s[1] / scale - 2.).abs() <= 16. * f64::EPSILON);
    }
    for (x, y) in [
        (1e100, 1e-100),
        (1e200, 1e-200),
        (1., 1e-10),
        (1., 1. - f64::EPSILON),
        (1., 1.),
    ] {
        let s = check_svd(&matrix([[x, y], [x, -y]]), 2);
        for (value, scale) in [(s[0], x), (s[1], y)] {
            assert!((value / scale - 2_f64.sqrt()).abs() <= 8. * f64::EPSILON);
        }
    }
    for (x, y) in [(1e100, 1e-100), (1e200, 1e-200)] {
        let s = check_svd(&matrix([[x, y], [0., y]]), 2);
        assert!((s[1] / y - 1.).abs() <= 8. * f64::EPSILON);
    }
    let a = matrix([[1., 1.], [0., 1.]]);
    assert_eq!(
        Svd::factor(
            &a,
            JacobiControls {
                max_sweeps: 1,
                ..STRICT
            }
        )
        .unwrap_err(),
        MathError::IterationLimit
    );
}

#[test]
fn jacobi_deflates_dependent_columns() {
    let a = matrix([[0., 0., 0.], [-1., 5., -5.], [3., -7., 7.]]);
    check_svd(&a, 2);
    check_svd(&a.transpose(), 2);
}

#[test]
fn jacobi_deflates_hydrate_redistribution_mode() {
    let a = matrix([
        [0.8141486867189717, 0., 2.],
        [0.09292565664051418, 1., 1.],
        [0.09292565664051418, 1., 1.],
    ]);
    check_svd(&a, 2);
    check_svd(&a.transpose(), 2);
}

#[test]
fn jacobi_deflates_before_null_space_completion() {
    let a = matrix([[-1., 2., -2.], [-3., 6., -6.]]);
    check_svd(&a, 1);
    check_svd(&a.transpose(), 1);
}
