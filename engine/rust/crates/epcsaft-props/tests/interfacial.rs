//! Whole-matrix inertia, complete pivoting and a noncentral border.
use epcsaft_core::math::{Factor, Matrix, bordered_chain};
use epcsaft_props::interfacial::{Error, inertia};

#[test]
fn pair_minors_are_insufficient() {
    let c = Matrix::new(3, 3, vec![1., 0.9, 0.9, 0.9, 1., 0.1, 0.9, 0.1, 1.]).unwrap();
    assert!(matches!(
        inertia(&c),
        Err(Error::Invalid("indefinite influence matrix"))
    ));
    for beta in [0.1, 0.5, 1., 1.9] {
        let c = Matrix::new(2, 2, vec![1., 1. - beta, 1. - beta, 1.]).unwrap();
        let values = inertia(&c).unwrap();
        assert!((values[0] - (1. - (1. - beta).abs())).abs() < 1e-12);
    }
    let singular = Matrix::new(2, 2, vec![1., -1., -1., 1.]).unwrap();
    assert!(matches!(
        inertia(&singular),
        Err(Error::Invalid("unsupported semidefinite influence rank"))
    ));
    assert_eq!(
        inertia(&Matrix::from_fn(3, 3, |_, _| 1.)).unwrap(),
        [0., 0., 3.]
    );
}
#[test]
fn chain_matches_independent_dense_rows() {
    let n = 5;
    let blocks = vec![Matrix::new(1, 1, vec![2.]).unwrap(); n];
    let links = vec![Matrix::new(1, 1, vec![-1.]).unwrap(); n - 1];
    let rhs = vec![vec![1.]; n];
    let result = bordered_chain(&blocks, &links, &rhs, 1, &[1.], 0.25, 1e-14).unwrap();
    let dense = Matrix::from_fn(n + 1, n + 1, |i, j| {
        if i == n || j == n {
            f64::from(i.min(j) == 1)
        } else if i == j {
            2.
        } else if i.abs_diff(j) == 1 {
            -1.
        } else {
            0.
        }
    });
    let lu = Factor::new(&dense, 1e-14).unwrap();
    let (v, error) = lu.solve(&[1., 1., 1., 1., 1., 0.25]).unwrap();
    assert!(error < 1e-12 && result.backward_error < 1e-12 && result.positive_on_constraint);
    assert!((result.multiplier - v[n]).abs() < 1e-12);
    for (x, y) in result.x.iter().zip(v) {
        assert!((x[0] - y).abs() < 1e-12)
    }
}
