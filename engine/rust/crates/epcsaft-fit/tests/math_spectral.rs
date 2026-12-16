use epcsaft_fit::{
    Error,
    covariance::{covariance, inverse_information, prediction_uncertainty, propagate},
    information::{Columns, InformationStatus, conditional_information, project_information},
    linear::{FullPivotLu, Matrix, augmented_qr, cholesky, least_squares, triangular_solve},
    spectral::{SpectralControls, svd, symmetric_eigen},
};

const S: SpectralControls = SpectralControls {
    tolerance: 8.0 * f64::EPSILON,
    relative_cutoff: 1e-14,
    max_sweeps: 100,
};
fn matrix(rows: usize, cols: usize, values: &[f64]) -> Matrix {
    Matrix::new(rows, cols, values.to_vec()).unwrap()
}
fn times(a: &Matrix, b: &Matrix) -> Matrix {
    a.product(b).unwrap()
}
// Dimensionless analytic identities use the parent matrix scale at zeros.
fn close(a: &Matrix, b: &Matrix) {
    assert_eq!((a.rows(), a.cols()), (b.rows(), b.cols()));
    let scale = b.values().iter().map(|x| x.abs()).fold(0.0, f64::max);
    for (&x, &y) in a.values().iter().zip(b.values()) {
        assert!((x - y).abs() <= 1e-12 * scale, "{x} vs {y}, scale {scale}");
    }
}
fn orthogonal(q: &Matrix) {
    close(&times(&q.transpose(), q), &Matrix::identity(q.cols()))
}

#[test]
fn cholesky_and_both_triangles() {
    let a = matrix(3, 3, &[4., 2., -2., 2., 10., 5., -2., 5., 9.]);
    let l = cholesky(&a).unwrap();
    close(&l, &matrix(3, 3, &[2., 0., 0., 1., 3., 0., -1., 2., 2.]));
    close(&times(&l, &l.transpose()), &a);
    let y = triangular_solve(&l, &[4., 17., 12.], false).unwrap();
    assert_eq!(triangular_solve(&l, &y, true).unwrap(), [1., 1., 1.]);
    assert_eq!(
        cholesky(&matrix(2, 2, &[1., 2., 2., 1.])),
        Err(Error::NotPositiveDefinite)
    );
    assert_eq!(
        cholesky(&matrix(2, 2, &[1., 2., 3., 4.])),
        Err(Error::NotSymmetric)
    );
}

#[test]
fn pivoted_factors_admit_permutations_and_report_rank_loss() {
    let a = matrix(3, 3, &[0., 2., 1., 0., 0., 5., -3., 1., 0.]);
    let b = [3., -5., -7.];
    let lu = FullPivotLu::factor(&a, S.relative_cutoff).unwrap();
    assert_eq!(lu.rank, 3);
    assert_eq!(lu.solve(&b).unwrap(), [3., 2., -1.]);
    let deficient = matrix(3, 3, &[1., 2., 3., 2., 4., 6., 3., 6., 9.]);
    let lu = FullPivotLu::factor(&deficient, S.relative_cutoff).unwrap();
    assert_eq!(lu.rank, 1);
    assert_eq!(lu.solve(&b), Err(Error::Singular));
    let rhs = [2., 4., 6.];
    let qr = least_squares(&deficient, &rhs, S.relative_cutoff).unwrap();
    assert_eq!(qr.rank, 1);
    close(
        &matrix(3, 1, &deficient.apply(&qr.solution).unwrap()),
        &matrix(3, 1, &rhs),
    );
    let wide = matrix(2, 3, &[1., 0., 0., 0., 0., 2.]);
    let qr = least_squares(&wide, &[2., 4.], S.relative_cutoff).unwrap();
    assert_eq!(qr.rank, 2);
    assert_eq!(qr.solution, [2., 0., 2.]);
    let empty = Matrix::zeros(0, 0);
    assert!(
        FullPivotLu::factor(&empty, S.relative_cutoff)
            .unwrap()
            .solve(&[])
            .unwrap()
            .is_empty()
    );
    assert_eq!(
        least_squares(&Matrix::zeros(0, 3), &[], S.relative_cutoff)
            .unwrap()
            .solution,
        [0.; 3]
    );
}

#[test]
fn qr_normal_residual_and_augmented_diagonal() {
    let j = matrix(3, 2, &[1., -2., 1., 0., 1., 2.]);
    let q = least_squares(&j, &[1., 4., 4.], S.relative_cutoff).unwrap();
    close(&matrix(2, 1, &q.solution), &matrix(2, 1, &[3., 0.75]));
    let damped = augmented_qr(&j, &[1., 4., 4.], &[2., 1.], 2., S.relative_cutoff).unwrap();
    close(
        &matrix(2, 1, &damped.solution),
        &matrix(2, 1, &[-9. / 11., -0.6]),
    );
    let scaled = matrix(2, 2, &[1e120, 0., 0., 1e-120]);
    let q = least_squares(&scaled, &[2e120, -3e-120], 0.0).unwrap();
    assert_eq!(q.rank, 2);
    close(&matrix(2, 1, &q.solution), &matrix(2, 1, &[2., -3.]));
}

fn spectral_identities(a: &Matrix, rank: usize) {
    let d = svd(a, S).unwrap();
    assert_eq!(d.rank, rank, "{:?}", d.singular_values);
    assert_eq!(d.v.cols(), a.cols());
    assert_eq!(d.u.cols(), a.rows().min(a.cols()));
    orthogonal(&d.u);
    orthogonal(&d.v);
    assert!(d.singular_values.windows(2).all(|x| x[0] >= x[1]));
    let sigma = Matrix::from_fn(d.u.cols(), a.cols(), |i, j| {
        if i == j { d.singular_values[i] } else { 0. }
    });
    close(&times(&times(&d.u, &sigma), &d.v.transpose()), a);
    let pinv = d.pseudoinverse().unwrap();
    let left = times(a, &pinv);
    let right = times(&pinv, a);
    close(&times(&left, a), a);
    close(&times(&right, &pinv), &pinv);
    close(&left, &left.transpose());
    close(&right, &right.transpose());
    for j in 0..a.cols() {
        let mut k = 0;
        for i in 1..a.cols() {
            if d.v[(i, j)].abs() > d.v[(k, j)].abs() {
                k = i
            }
        }
        assert!(d.v[(k, j)] >= 0.0);
    }
}

#[test]
fn thin_svd_full_right_and_four_penrose_identities() {
    let tall = matrix(4, 3, &[1., 2., 3., 4., -1., 2., 0., 2., -1., -1., 1., 3.]);
    let dependent = matrix(4, 3, &[1., 2., 3., 0., 1., 1., 2., 1., 3., -2., 1., -1.]);
    let rank_one = matrix(3, 3, &[1., 2., 3., 2., 4., 6., 3., 6., 9.]);
    for (a, r) in [
        (tall, 3),
        (dependent, 2),
        (rank_one, 1),
        (Matrix::zeros(4, 2), 0),
        (Matrix::zeros(0, 3), 0),
        (Matrix::zeros(0, 0), 0),
    ] {
        spectral_identities(&a, r);
        spectral_identities(&a.transpose(), r);
    }
}

#[test]
fn svd_extreme_scaling_and_strict_cutoff() {
    let unit = f64::from_bits(1);
    let tiny = svd(&matrix(2, 1, &[3. * unit, 4. * unit]), S).unwrap();
    assert_eq!(tiny.singular_values, [5. * unit]);
    orthogonal(&tiny.u);
    for scale in [1e-180, 1e180] {
        let a = matrix(2, 2, &[3. * scale, 4. * scale, 4. * scale, -3. * scale]);
        spectral_identities(&a, 2);
        let d = svd(&a, S).unwrap();
        assert!(
            d.singular_values
                .iter()
                .all(|&x| (x / scale - 5.).abs() < 1e-12)
        );
    }
    let a = matrix(3, 3, &[1., 0., 0., 0., 1e-14, 0., 0., 0., 1e-100]);
    let d = svd(&a, S).unwrap();
    assert_eq!(d.rank, 1);
    assert_eq!(d.singular_values, [1., 1e-14, 1e-100]);
    assert_eq!(
        d.pseudoinverse().unwrap(),
        matrix(3, 3, &[1., 0., 0., 0., 0., 0., 0., 0., 0.])
    );
    assert!(matches!(
        svd(&matrix(1, 1, &[f64::NAN]), S),
        Err(Error::NonFinite)
    ));
    assert!(matches!(
        svd(
            &matrix(2, 2, &[1., 1., 0., 1.]),
            SpectralControls { max_sweeps: 1, ..S }
        ),
        Err(Error::SweepLimit)
    ));
}

#[test]
fn symmetric_indefinite_and_tied_eigenspace() {
    // 2I − 11ᵀ has a repeated positive eigenvalue and a negative direction.
    let a = matrix(3, 3, &[1., -1., -1., -1., 1., -1., -1., -1., 1.]);
    let d = symmetric_eigen(&a, S).unwrap();
    close(&matrix(3, 1, &d.values), &matrix(3, 1, &[2., 2., -1.]));
    orthogonal(&d.vectors);
    let span = Matrix::from_fn(3, 2, |i, j| d.vectors[(i, j)]);
    close(
        &times(&span, &span.transpose()),
        &Matrix::from_fn(3, 3, |i, j| f64::from(i == j) - 1. / 3.),
    );
    let diag = Matrix::from_fn(3, 3, |i, j| if i == j { d.values[i] } else { 0. });
    close(
        &times(&times(&d.vectors, &diag), &d.vectors.transpose()),
        &a,
    );
    assert!(
        symmetric_eigen(&Matrix::zeros(0, 0), S)
            .unwrap()
            .values
            .is_empty()
    );
}

#[test]
fn parameter_and_prediction_covariance_keep_nuisance_and_prior_rows() {
    let j = matrix(2, 2, &[1., 1., 0., 1.]);
    let c = covariance(&j, None, S).unwrap();
    close(&c.matrix, &matrix(2, 2, &[2., -1., -1., 1.]));
    let g = matrix(1, 2, &[2., 1.]);
    close(&propagate(&c.matrix, &g).unwrap(), &matrix(1, 1, &[5.]));
    assert!(
        (prediction_uncertainty(&c.matrix, g.values(), 4.).unwrap() - 20_f64.sqrt()).abs() < 1e-12
    );
    let alias = matrix(1, 2, &[1., 1.]);
    assert!(matches!(covariance(&alias, None, S), Err(Error::Singular)));
    let augmented = covariance(&alias, Some(&matrix(1, 2, &[0., 1.])), S).unwrap();
    assert_eq!(augmented.data_rank, 1);
    close(&augmented.matrix, &c.matrix);
}

#[test]
fn signed_information_distinguishes_negative_null_and_spd() {
    let j = matrix(3, 2, &[2., 0., 0., 2., 1., 1.]);
    let inverse = |weights: &[f64]| inverse_information(&j, weights, S, f64::EPSILON);
    close(
        &inverse(&[1., 1., -1.]).unwrap(),
        &matrix(2, 2, &[0.375, 0.125, 0.125, 0.375]),
    );
    assert_eq!(inverse(&[1., 1., -2.]), Err(Error::Singular));
    assert_eq!(inverse(&[1., 1., -3.]), Err(Error::Indefinite));
    assert_eq!(inverse(&[1., 0., -1.]), Err(Error::Indefinite));
    assert_eq!(inverse(&[0., 0., 0.]), Err(Error::Singular));
}

#[test]
fn conditional_schur_complement_with_duplicate_nuisance_and_scaling() {
    // Remove the first row direction. Remaining scaled B rows are (2,1),(0,3).
    let j = matrix(3, 4, &[4., 5., 1., 2., 2., 1., 0., 0., 0., 3., 0., 0.]);
    let columns = Columns {
        column_scales: &[2., 1., 1., 1.],
        interest: &[0, 1],
        nuisance: &[2, 3],
        scales: &[2., 1.],
        active_bounds: &[2, 3],
    };
    let result = conditional_information(&j, None, &columns, S).unwrap();
    assert_eq!((result.data.rank, result.data.nuisance_rank), (2, 1));
    close(&result.data.information, &matrix(2, 2, &[4., 2., 2., 10.]));
    close(
        &result.tangent.information,
        &matrix(2, 2, &[20., 22., 22., 35.]),
    );
    assert_eq!(result.tangent.nuisance_rank, 0);
}

#[test]
fn alias_rank_uses_parent_norm_and_prior_can_separate() {
    let columns = Columns {
        column_scales: &[1., 1.],
        interest: &[0],
        nuisance: &[1],
        scales: &[1.],
        active_bounds: &[0],
    };
    for perturbation in [0., 1e-15] {
        let j = matrix(2, 2, &[1., 1., 1. + perturbation, 1.]);
        let views =
            conditional_information(&j, Some(&matrix(1, 2, &[0., 1.])), &columns, S).unwrap();
        assert_eq!(views.data.status, InformationStatus::RankDeficient);
        assert_eq!(views.tangent.status, InformationStatus::NoFreeInterest);
        assert_eq!(views.augmented.unwrap().status, InformationStatus::FullRank);
    }
    assert_eq!(
        project_information(&Matrix::zeros(0, 2), &columns, S)
            .unwrap()
            .status,
        InformationStatus::EmptyData
    );
}

#[test]
fn rank_one_outer_products_recover_only_the_generating_spans() {
    // Several proportional but nonidentical columns stress the null-space
    // completion after multiple Jacobi rotations.
    let a = Matrix::from_fn(7, 5, |i, j| (i as f64 - 2.) * (j as f64 + 3.));
    spectral_identities(&a, 1);
    spectral_identities(&a.transpose(), 1);
}
