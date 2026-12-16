use epcsaft_core::implicit::Lanes;
use epcsaft_core::{Base, Failure, Jet, Scalar, Taylor, WiderFloat};

// The smooth parity rule of #610. Algebraic zeros and small nonzero values
// have no common absolute tolerance.
#[track_caller]
fn close(actual: f64, reference: f64) {
    assert!(
        actual.is_finite()
            && (actual - reference).abs() <= 1e-12 * actual.abs().max(reference.abs()),
        "{actual} vs {reference}"
    );
}

fn center(i: usize) -> f64 {
    if i.is_multiple_of(2) { 1.0 } else { -2.0 }
}

// A sorted list of factors is equivalent to one tuple of multiplicities.
fn multisets(m: usize, buffer: &mut [usize], start: usize, visit: &mut impl FnMut(&[usize])) {
    if start == buffer.len() {
        visit(buffer);
        return;
    }
    let first = if start == 0 { 0 } else { buffer[start - 1] };
    for i in first..m {
        buffer[start] = i;
        multisets(m, buffer, start + 1, visit);
    }
}

// Direct product rule. Assign each label to a different factor and use
// central values on all unmatched factors. Integer-valued data are exact.
fn assignments(factors: &[usize], directions: &[[f64; 5]; 5], mask: usize) -> f64 {
    let Some((&i, rest)) = factors.split_first() else {
        return f64::from(mask == 0);
    };
    if mask.count_ones() as usize > factors.len() {
        return 0.0;
    }
    let mut sum = center(i) * assignments(rest, directions, mask);
    for (j, &weight) in directions[i].iter().enumerate() {
        let bit = 1 << j;
        if mask & bit != 0 && weight != 0.0 {
            sum += weight * assignments(rest, directions, mask ^ bit);
        }
    }
    sum
}

fn monomial<B: Base, const N: usize>(factors: &[usize], directions: &[[f64; 5]; 5]) {
    let d = Jet::<B, N>::order();
    let mut value = Jet::<B, N>::ONE;
    for &i in factors {
        value *= Jet::seed(B::from_f64(center(i)), &directions[i].map(B::from_f64)[..d]);
    }
    for (mask, &lane) in value.lanes().iter().enumerate() {
        assert_eq!(
            lane,
            B::from_f64(assignments(factors, directions, mask)),
            "{factors:?}, mask {mask}, {directions:?}"
        );
    }
    assert_eq!(value.mixed(), value.lanes()[N - 1]);
}

fn basis(labels: &[usize]) -> [[f64; 5]; 5] {
    let mut directions = [[0.0; 5]; 5];
    for (bit, &i) in labels.iter().enumerate() {
        directions[i][bit] = 1.0;
    }
    directions
}

fn permutations(labels: &mut [usize], start: usize, visit: &mut impl FnMut(&[usize])) {
    if start == labels.len() {
        visit(labels);
        return;
    }
    for i in start..labels.len() {
        labels.swap(start, i);
        permutations(labels, start + 1, visit);
        labels.swap(start, i);
    }
}

fn products<B: Base, const N: usize, const K: usize>() {
    let d = K - 1;
    let dense = core::array::from_fn(|i| core::array::from_fn(|j| ((i + 2 * j) % 3) as f64 - 1.0));
    let repeated = dense.map(|row| [row[0]; 5]);
    for m in 1..=5 {
        for count in 0..=5 {
            multisets(m, &mut [0; 5][..count], 0, &mut |factors| {
                multisets(m, &mut [0; 5][..d], 0, &mut |labels| {
                    monomial::<B, N>(factors, &basis(labels));
                });
                monomial::<B, N>(factors, &dense);
                monomial::<B, N>(factors, &[[0.0; 5]; 5]);
                let mut series = Taylor::<B, K>::ONE;
                for &i in factors {
                    series *= Taylor::seed(B::from_f64(center(i)), B::from_f64(repeated[i][0]));
                }
                for j in 0..K {
                    assert_eq!(
                        series.derivative(j),
                        B::from_f64(assignments(factors, &repeated, (1 << j) - 1))
                    );
                }
            });
        }
    }
    for (factors, mut labels) in [
        ([0; 5], [0; 5]),
        ([0, 1, 2, 3, 4], [0, 1, 2, 3, 4]),
        ([0, 0, 0, 1, 1], [0, 1, 0, 1, 0]),
    ] {
        permutations(&mut labels[..d], 0, &mut |order| {
            monomial::<B, N>(&factors, &basis(order))
        });
    }
}

#[test]
fn polynomial_actions_match_injective_assignments() {
    products::<f64, 2, 2>();
    products::<f64, 4, 3>();
    products::<f64, 8, 4>();
    products::<f64, 16, 5>();
    products::<f64, 32, 6>();
}

#[test]
fn wide_polynomial_actions_match_injective_assignments() {
    products::<WiderFloat, 2, 2>();
    products::<WiderFloat, 4, 3>();
    products::<WiderFloat, 8, 4>();
    products::<WiderFloat, 16, 5>();
    products::<WiderFloat, 32, 6>();
}

// Ordinary derivatives with respect to x at x=2, before path substitution.
fn functions<L: Scalar>(x: L, mut check: impl FnMut(L, [f64; 6])) {
    let z = 2.0_f64;
    let e = z.exp();
    let (s, c) = z.sin_cos();
    let (sh, ch) = (z.sinh(), z.cosh());
    check(x.exp(), [e; 6]);
    check(x.expm1(), [z.exp_m1(), e, e, e, e, e]);
    check(x.sin(), [s, c, -s, -c, s, c]);
    check(x.cos(), [c, -s, -c, s, c, -s]);
    check(x.sinh(), [sh, ch, sh, ch, sh, ch]);
    check(x.cosh(), [ch, sh, ch, sh, ch, sh]);
    check(x.log(), [z.ln(), 0.5, -0.25, 0.25, -0.375, 0.75]);
    check(
        x.log1p(),
        [
            z.ln_1p(),
            1. / 3.,
            -1. / 9.,
            2. / 27.,
            -6. / 81.,
            24. / 243.,
        ],
    );
    check(x.recip(), [0.5, -0.25, 0.25, -0.375, 0.75, -1.875]);
    check(
        x.sqrt(),
        [1., 1. / 4., -1. / 16., 3. / 64., -15. / 256., 105. / 1024.].map(|v| v * z.sqrt()),
    );
    check(
        x.pow(L::from_f64(1.5)),
        [1., 3. / 4., 3. / 16., -3. / 64., 9. / 256., -45. / 1024.].map(|v| v * z.powf(1.5)),
    );
    check(x.powi(-2), [0.25, -0.25, 0.375, -0.75, 1.875, -5.625]);
    check(x.abs(), [2., 1., 0., 0., 0., 0.]);
    check((-x).abs(), [2., 1., 0., 0., 0., 0.]);

    // Closed derivatives of exp(x ln x) using g'=a, g''=1/2,
    // g'''=-1/4, g''''=1/4 and g'''''=-3/8 for g=x ln x.
    let a = 1.0 + z.ln();
    check(
        x.pow(x),
        [
            1.,
            a,
            a * a + 0.5,
            a.powi(3) + 1.5 * a - 0.25,
            a.powi(4) + 3. * a * a - a + 1.,
            a.powi(5) + 5. * a.powi(3) - 2.5 * a * a + 5. * a - 1.625,
        ]
        .map(|v| 4. * v),
    );
}

fn elementary<B: Base, const N: usize, const K: usize>(project: fn(B) -> f64) {
    let dirs = &[-B::ONE; 5][..K - 1];
    let x = Jet::<B, N>::seed(B::from_f64(2.), dirs);
    functions(x, |value, derivatives| {
        for (mask, &lane) in value.lanes().iter().enumerate() {
            let j = mask.count_ones() as usize;
            close(project(lane), derivatives[j] * (-1.0_f64).powi(j as i32));
        }
    });
    functions(
        Taylor::<B, K>::seed(B::from_f64(2.), -B::ONE),
        |value, derivatives| {
            for (j, &reference) in derivatives[..K].iter().enumerate() {
                close(
                    project(value.derivative(j)),
                    reference * (-1.0_f64).powi(j as i32),
                );
            }
        },
    );
    let path = [2., 1., -1., 1., 0., 1.];
    let t = Taylor::<B, K>::from_coefficients(path.map(B::from_f64)[..K].try_into().unwrap());
    functions(t, |value, [f, a, b, c, d, e]| {
        // Extract coefficients after substituting t - t² + t³ + t⁵.
        let reference = [
            f,
            a,
            b - 2. * a,
            c - 6. * b + 6. * a,
            d - 12. * c + 36. * b,
            e - 20. * d + 120. * c - 120. * b + 120. * a,
        ];
        for (j, &expected) in reference[..K].iter().enumerate() {
            close(project(value.derivative(j)), expected);
        }
    });
    assert_eq!(
        project(t.derivative(K - 1)),
        [2., 1., -2., 6., 0., 120.][K - 1]
    );
    for small in [2.0_f64.powi(-40), -2.0_f64.powi(-40)] {
        let jet = Jet::<B, N>::seed(B::from_f64(small), dirs);
        let series = Taylor::<B, K>::seed(B::from_f64(small), -B::ONE);
        for (j, v, log) in [
            (jet.expm1(), series.expm1(), false),
            (jet.log1p(), series.log1p(), true),
        ] {
            assert_eq!(
                project(j.center()),
                if log { small.ln_1p() } else { small.exp_m1() }
            );
            assert_eq!(v.center(), j.center());
            for (mask, &lane) in j.lanes().iter().enumerate().skip(1) {
                let n = mask.count_ones();
                let reference = if log {
                    -f64::from((1..n).product::<u32>()) / (1. + small).powi(n as i32)
                } else {
                    (-1.0_f64).powi(n as i32) * small.exp()
                };
                close(project(lane), reference);
                close(project(v.derivative(n as usize)), reference);
            }
        }
    }
    boundaries(x, project);
    boundaries(t, project);
}

#[test]
fn affine_and_nonlinear_actions_match_analytic_derivatives() {
    elementary::<f64, 2, 2>(|x| x);
    elementary::<f64, 4, 3>(|x| x);
    elementary::<f64, 8, 4>(|x| x);
    elementary::<f64, 16, 5>(|x| x);
    elementary::<f64, 32, 6>(|x| x);
}

#[test]
fn wide_affine_and_nonlinear_actions_match_analytic_derivatives() {
    elementary::<WiderFloat, 2, 2>(|x| x.checked_f64().unwrap());
    elementary::<WiderFloat, 4, 3>(|x| x.checked_f64().unwrap());
    elementary::<WiderFloat, 8, 4>(|x| x.checked_f64().unwrap());
    elementary::<WiderFloat, 16, 5>(|x| x.checked_f64().unwrap());
    elementary::<WiderFloat, 32, 6>(|x| x.checked_f64().unwrap());
}

fn boundaries<L: Lanes>(x: L, project: fn(L::Real) -> f64) {
    let mut zero = x;
    zero.set(0, -L::Real::ZERO);
    for value in [zero.abs(), zero.sqrt(), zero.pow(L::from_f64(0.5))] {
        assert_eq!(value.center(), L::Real::ZERO);
        assert!(!value.is_finite());
        assert!((1..L::COUNT).all(|i| !value.get(i).is_finite()));
    }
    assert_eq!(project(zero.abs().center()).to_bits(), 0);
    assert!(L::ZERO.abs().is_finite() && L::ZERO.sqrt().is_finite());
    assert!(!(-x).pow(x).is_finite());
    assert!(!(-x).pow(L::from_f64(0.5)).is_finite());
    assert!(!(-x).sqrt().is_finite());

    let mut same = -x;
    same.set(0, x.center());
    let tie = L::select_less(x, same, || panic!(), || same);
    let less = L::select_less(-x, x, || x, || panic!());
    let mut q = x * x;
    q /= x;
    let mut difference = q;
    difference += x;
    difference -= x;
    for i in 0..L::COUNT {
        assert_eq!(tie.get(i), same.get(i));
        assert_eq!(less.get(i), x.get(i));
        assert_eq!(difference.get(i), x.get(i));
        assert_eq!(
            (-x).pow(L::from_f64(-3.)).get(i),
            (-x).recip().powi(3).get(i)
        );
        assert_eq!(zero.pow(L::from_f64(2.)).get(i), (zero * zero).get(i));
        assert_eq!(zero.powi(0).get(i), L::ONE.get(i));
    }
    let mut unit = L::ONE;
    unit.set(1, L::Real::ONE);
    for power in [unit.powi(i32::MIN), unit.pow(L::from_f64(i32::MIN as f64))] {
        assert!(power.is_finite());
        assert_eq!(power.get(1), L::Real::from_f64(i32::MIN as f64));
    }
    for p in [2.0_f64.powi(31), 2.0_f64.powi(64)] {
        let power = (-unit).pow(L::from_f64(p));
        assert_eq!(power.get(1), L::Real::from_f64(p));
        assert!(zero.pow(L::from_f64(p)).is_finite());
    }
    let mut bad = x;
    bad.set(L::COUNT - 1, L::Real::from_f64(f64::NAN));
    assert!(!bad.is_finite());
}

#[test]
fn scaled_increments_avoid_reciprocal_overflow() {
    // The fourth binomial coefficient times this seed overflows, but the
    // first derivative is finite. A structural zero must discard that term.
    let slope = 1e306;
    let jet = Jet::<f64, 32>::seed(1., &[slope; 5]).pow(Jet::constant(10.5));
    let series = Taylor::<f64, 6>::seed(1., slope).pow(Taylor::constant(10.5));
    close(jet.get(1), 10.5 * slope);
    close(series.derivative(1), 10.5 * slope);
    let z = 2.0_f64.powi(-600);
    let x = Jet::<f64, 32>::seed(z, &[z; 5]);
    let t = Taylor::<f64, 6>::seed(z, z);
    for (jet, series, reference) in [
        (x.log(), t.log(), 24.),
        (x.sqrt(), t.sqrt(), z.sqrt() * 105. / 32.),
        (
            x.pow(Jet::constant(1.5)),
            t.pow(Taylor::constant(1.5)),
            -45. / 32. * z.powf(1.5),
        ),
    ] {
        close(jet.mixed(), reference);
        close(series.derivative(5), reference);
    }
}

#[test]
fn base_operations_and_seed_contract() {
    functions(2.0_f64, |v, derivatives| assert_eq!(v, derivatives[0]));
    assert_eq!(f64::select_less(1., 1., || panic!(), || 2.), 2.);
    assert_eq!(f64::select_less(0., 1., || 3., || panic!()), 3.);
    assert!(!Scalar::is_finite(f64::NAN));
    let h = f64::EPSILON;
    assert_eq!((1. + h).mul_sub_residual(1. - h, 1.), Ok(-h * h));
    assert_eq!(f64::MAX.mul_sub_residual(2., f64::MAX), Ok(f64::MAX));
    assert!(f64::MAX.mul_sub_residual(2., 0.).is_err());
    assert!(matches!(
        Jet::<f64, 8>::try_seed(1., &[1.; 2]),
        Err(Failure::Shape(_))
    ));
    assert!(matches!(
        Jet::<f64, 8>::try_seed(1., &[1.; 4]),
        Err(Failure::Shape(_))
    ));
    assert_eq!(Jet::seed(2., &[3., 5.]).lanes(), &[2., 3., 5., 0.]);
}
