use epcsaft_core::implicit::{Lanes, lift};
use epcsaft_core::{Failure, Jet, Scalar, Taylor};

// All solutions and residuals in these manufactured systems are dyadic.
// Exact zero is required in each dimensionless residual row.
fn check_zero<L: Lanes<Real = f64>>(lane: usize, residual: &[L]) -> Result<(), Failure> {
    if residual.iter().any(|r| r.get(lane) != 0.) {
        return Err(Failure::Unavailable {
            order: L::degree(lane),
            cause: "nonzero manufactured residual".into(),
        });
    }
    Ok(())
}

fn root<L: Lanes<Real = f64>>(x: L, expected: impl Fn(usize) -> f64) {
    let mut y = [L::constant(2.)];
    for i in 1..L::COUNT {
        y[0].set(i, f64::NAN);
    }
    let inverse_slope = 1. / (2. * y[0].center());
    let mut evaluations = 0;
    let mut solves = 0;
    let mut checked = Vec::new();
    lift(
        &mut y,
        &mut [L::ZERO],
        &mut [0.],
        |values, residual| {
            evaluations += 1;
            assert_eq!(values[0].center(), 2.);
            residual[0] = values[0] * values[0] - x;
            Ok(())
        },
        |rhs| {
            solves += 1;
            rhs[0] *= inverse_slope;
            Ok(())
        },
        |i, residual| {
            checked.push(i);
            check_zero(i, residual)
        },
    )
    .unwrap();
    assert_eq!(evaluations, 2 * L::DEGREE);
    assert_eq!(solves, L::COUNT - 1);
    let mut order: Vec<_> = (1..L::COUNT).collect();
    order.sort_by_key(|&i| L::degree(i));
    assert_eq!(checked, order);
    for i in 0..L::COUNT {
        assert_eq!(y[0].get(i), expected(i), "lane {i}");
    }
}

fn coupled<L: Lanes<Real = f64>>(w: L, square: impl Fn(usize) -> f64) {
    let mut x = L::constant(6.);
    for i in 1..L::COUNT {
        x.set(i, 2. * i as f64);
    }
    let mut y = [L::constant(5.), L::ONE];
    // Inverse of the single central Jacobian of (y+z-x, y-z-w²).
    let inverse = [[0.5, 0.5], [0.5, -0.5]];
    let mut solves = 0;
    lift(
        &mut y,
        &mut [L::ZERO; 2],
        &mut [0.; 2],
        |v, r| {
            r[0] = v[0] + v[1] - x;
            r[1] = v[0] - v[1] - w * w;
            Ok(())
        },
        |rhs| {
            solves += 1;
            let solution = inverse.map(|row| row[0] * rhs[0] + row[1] * rhs[1]);
            rhs.copy_from_slice(&solution);
            Ok(())
        },
        check_zero,
    )
    .unwrap();
    assert_eq!(solves, L::COUNT - 1);
    for i in 0..L::COUNT {
        assert_eq!(y[0].get(i), (x.get(i) + square(i)) / 2.);
        assert_eq!(y[1].get(i), (x.get(i) - square(i)) / 2.);
    }
}

fn systems<const N: usize, const K: usize>() {
    let directions = [1., -1., 1., -1., 1.];
    let x = Jet::<f64, N>::seed(4., &directions[..K - 1]);
    root(x, |mask| {
        let sign = if (mask & 0b01010).count_ones() % 2 == 0 {
            1.
        } else {
            -1.
        };
        sign * [
            2.,
            1. / 4.,
            -1. / 32.,
            3. / 256.,
            -15. / 2048.,
            105. / 16384.,
        ][mask.count_ones() as usize]
    });
    // w has unit single and pair lanes. In w² each triple splits as
    // single + pair six ways, and each quartet as pair + pair six ways.
    let w = Jet::<f64, N>::from_lanes(core::array::from_fn(|i| match i.count_ones() {
        0 => 2.,
        1 | 2 => 1.,
        _ => 0.,
    }));
    coupled(w, |mask| {
        [4., 4., 6., 6., 6., 0.][mask.count_ones() as usize]
    });

    // (2 + t - t² + t³ + t⁵)² through degree five.
    let path = [2., 1., -1., 1., 0., 1.];
    let square = [4., 4., -3., 2., 3., 2.];
    root(
        Taylor::<f64, K>::from_coefficients(square[..K].try_into().unwrap()),
        |i| path[i],
    );
    coupled(
        Taylor::<f64, K>::from_coefficients(path[..K].try_into().unwrap()),
        |i| square[i],
    );
}

#[test]
fn positive_root_and_coupled_rows_reuse_central_factors() {
    root(4., |_| 2.);
    systems::<2, 2>();
    systems::<4, 3>();
    systems::<8, 4>();
    systems::<16, 5>();
    systems::<32, 6>();
}

#[test]
fn shape_and_support_refusals_precede_solving() {
    type J = Jet<f64, 4>;
    let mut y = [J::seed(3., &[1., 2.])];
    for (nr, nb) in [(0, 1), (1, 0)] {
        let failure = lift(
            &mut y,
            &mut [J::ZERO][..nr],
            &mut [0.][..nb],
            |_, _| panic!(),
            |_| panic!(),
            |_, _| panic!(),
        );
        assert!(matches!(failure, Err(Failure::Shape(_))));
        assert_eq!(y[0].lanes(), &[3., 1., 2., 0.]);
    }
    let refusal = Failure::Unavailable {
        order: 1,
        cause: "missing support".into(),
    };
    let failure = lift(
        &mut y,
        &mut [J::ZERO],
        &mut [0.],
        |_, _| Err(refusal.clone()),
        |_| panic!(),
        |_, _| panic!(),
    );
    assert_eq!(failure, Err(refusal));
    assert_eq!(y[0].lanes(), &[3., 0., 0., 0.]);
}

#[test]
fn singular_jacobian_retains_forcing() {
    type T = Taylor<f64, 6>;
    let mut y = [T::ZERO];
    let mut r = [T::ZERO];
    let mut b = [0.];
    let failure = lift(
        &mut y,
        &mut r,
        &mut b,
        |values, residual| {
            residual[0] = values[0] * values[0] - T::seed(0., 1.);
            Ok(())
        },
        |_| Err(Failure::Arithmetic("rank zero")),
        |_, _| panic!(),
    );
    assert_eq!(failure, Err(Failure::Arithmetic("rank zero")));
    assert_eq!(b, [1.]);
    assert_eq!(r[0].coefficients(), &[0., -1., 0., 0., 0., 0.]);
    assert_eq!(y[0].center(), 0.);
}

#[test]
fn residual_miss_keeps_failed_and_prior_lanes() {
    type T = Taylor<f64, 6>;
    let mut y = [T::constant(2.)];
    let mut r = [T::ZERO];
    let mut solves = 0;
    let failure = lift(
        &mut y,
        &mut r,
        &mut [0.],
        |values, residual| {
            residual[0] = values[0] * values[0] - T::seed(4., 1.);
            // Unrequested higher orders cannot invalidate an earlier degree.
            residual[0].set(5, f64::NAN);
            Ok(())
        },
        |rhs| {
            solves += 1;
            rhs[0] /= 4.;
            if solves == 2 {
                rhs[0] += 1.;
            }
            Ok(())
        },
        check_zero,
    );
    assert!(matches!(
        failure,
        Err(Failure::Unavailable { order: 2, .. })
    ));
    assert_eq!(solves, 2);
    assert_eq!(y[0].coefficients(), &[2., 0.25, 1. - 1. / 64., 0., 0., 0.]);
    assert_eq!(r[0].get(2), 4.);
}

#[test]
fn nonfinite_required_lanes_are_rejected_at_each_boundary() {
    type J = Jet<f64, 2>;
    for stage in 0..3 {
        let mut evaluations = 0;
        let mut solves = 0;
        let failure = lift(
            &mut [J::ONE],
            &mut [J::ZERO],
            &mut [0.],
            |_, r| {
                r[0] = J::seed(
                    0.,
                    &[if stage == 2 * evaluations {
                        f64::NAN
                    } else {
                        0.
                    }],
                );
                evaluations += 1;
                Ok(())
            },
            |rhs| {
                solves += 1;
                if stage == 1 {
                    rhs[0] = f64::INFINITY;
                }
                Ok(())
            },
            |_, _| panic!(),
        );
        assert!(matches!(failure, Err(Failure::Arithmetic(_))));
        assert_eq!(evaluations, if stage == 2 { 2 } else { 1 });
        assert_eq!(solves, usize::from(stage != 0));
    }
}
