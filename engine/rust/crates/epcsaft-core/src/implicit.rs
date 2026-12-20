//! Implicit differentiation with a caller-owned central factorization.

use crate::{Failure, Scalar, WiderFloat};

pub(crate) mod sealed {
    pub trait Sealed {}
}

/// Physical charts must be identified by layout, not by lane count or order.
/// Label masks and factorial-normalized Taylor series are general jets.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ChartKind {
    Scalar,
    FirstChart,
    PartialStateChart,
    FullStateChart,
    GeneralJet,
}

/// Coefficient access in storage order. Physical axes are zero-based and
/// local to a sweep. Use `get` and `set` with the returned lane indices.
pub trait Lanes: Scalar + sealed::Sealed {
    const COUNT: usize;
    const DEGREE: usize;
    const CHART: ChartKind = ChartKind::GeneralJet;
    /// Number of packed physical axes, zero for scalars and general jets.
    const AXES: usize = 0;
    /// Nonzero for square-zero label masks, never for factorial Taylor lanes.
    const LABELS: usize = 0;

    fn first_lane(axis: usize) -> usize {
        assert!(axis < Self::AXES);
        axis + 1
    }

    /// Raw second derivative, including on the diagonal (no factorial).
    /// Missing entries, including omitted partial columns, are not zeros.
    fn pair_lane(_i: usize, _j: usize) -> Option<usize> {
        None
    }

    /// Visit each represented lower-triangle entry as (lane, row, column).
    fn pairs(_visit: impl FnMut(usize, usize, usize)) {}

    fn degree(index: usize) -> usize;
    fn get(&self, index: usize) -> Self::Real;
    fn set(&mut self, index: usize, value: Self::Real);
}

impl sealed::Sealed for f64 {}

impl Lanes for f64 {
    const COUNT: usize = 1;
    const DEGREE: usize = 0;
    const CHART: ChartKind = ChartKind::Scalar;

    fn degree(index: usize) -> usize {
        assert_eq!(index, 0);
        0
    }

    fn get(&self, index: usize) -> Self {
        assert_eq!(index, 0);
        *self
    }

    fn set(&mut self, index: usize, value: Self) {
        assert_eq!(index, 0);
        *self = value;
    }
}

impl sealed::Sealed for WiderFloat {}

impl Lanes for WiderFloat {
    const COUNT: usize = 1;
    const DEGREE: usize = 0;
    const CHART: ChartKind = ChartKind::Scalar;

    fn degree(index: usize) -> usize {
        assert_eq!(index, 0);
        0
    }

    fn get(&self, index: usize) -> Self {
        assert_eq!(index, 0);
        *self
    }

    fn set(&mut self, index: usize, value: Self) {
        assert_eq!(index, 0);
        *self = value;
    }
}

/// Lift an admitted central solution. The caller captures active inputs in
/// `evaluate`, reuses the central Jacobian in `solve`, and checks scaled rows
/// for the specified lane in `check`. On failure retain all computed evidence.
pub fn lift<L: Lanes>(
    y: &mut [L],
    residual: &mut [L],
    rhs: &mut [L::Real],
    evaluate: impl FnMut(&[L], &mut [L]) -> Result<(), Failure>,
    solve: impl FnMut(&mut [L::Real]) -> Result<(), Failure>,
    check: impl FnMut(usize, &[L]) -> Result<(), Failure>,
) -> Result<(), Failure> {
    lift_rows(y, residual, rhs, evaluate, solve, check, false)
}

/// With fixed inputs the checked residual at degree d is also the forcing
/// for degree d+1. Every solved lane still gets an independent row check.
pub fn lift_rows<L: Lanes>(
    y: &mut [L],
    residual: &mut [L],
    rhs: &mut [L::Real],
    mut evaluate: impl FnMut(&[L], &mut [L]) -> Result<(), Failure>,
    mut solve: impl FnMut(&mut [L::Real]) -> Result<(), Failure>,
    mut check: impl FnMut(usize, &[L]) -> Result<(), Failure>,
    reuse_checked_rows: bool,
) -> Result<(), Failure> {
    if y.len() != residual.len() || y.len() != rhs.len() {
        return Err(Failure::Shape("implicit solve workspace width mismatch"));
    }
    for value in y.iter_mut() {
        *value = L::constant(value.center());
    }
    for degree in 1..=L::DEGREE {
        // All lanes of this degree depend only on the lower degrees and
        // their own linear term. One forcing evaluation suffices for all.
        let lanes = || (1..L::COUNT).filter(|&i| L::degree(i) == degree);
        if degree == 1 || !reuse_checked_rows {
            evaluate(y, residual)?;
        }
        for i in lanes() {
            for (b, r) in rhs.iter_mut().zip(residual.iter()) {
                *b = -r.get(i);
            }
            if !rhs.iter().all(|b| b.is_finite()) {
                return Err(Failure::Arithmetic("nonfinite implicit forcing"));
            }
            solve(rhs)?;
            if !rhs.iter().all(|b| b.is_finite()) {
                return Err(Failure::Arithmetic("nonfinite implicit solution"));
            }
            for (value, &b) in y.iter_mut().zip(rhs.iter()) {
                value.set(i, b);
            }
        }
        evaluate(y, residual)?;
        for i in lanes() {
            if !residual.iter().all(|r| r.get(i).is_finite()) {
                return Err(Failure::Arithmetic("nonfinite implicit residual"));
            }
            check(i, residual)?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Base, Jet, Taylor, jet::FirstJet};

    #[test]
    fn general_directions_are_not_physical_axes() {
        fn check<L: Lanes>(kind: ChartKind) {
            assert_eq!(L::CHART, kind);
            assert_eq!(L::AXES, 0);
            assert_eq!(L::pair_lane(0, 0), None);
            L::pairs(|_, _, _| panic!("unexpected physical pair"));
        }
        check::<f64>(ChartKind::Scalar);
        check::<WiderFloat>(ChartKind::Scalar);
        check::<Jet<f64, 4>>(ChartKind::GeneralJet);
        check::<Taylor<f64, 4>>(ChartKind::GeneralJet);
    }

    #[test]
    fn one_forcing_and_check_pass_for_all_first_directions() {
        // y² = x at y = 2 has dy = dx / 4, exactly representable here.
        fn root<L: Lanes>(x: L) -> L {
            let mut y = [x];
            y[0].set(0, L::Real::from_f64(2.));
            let (mut evaluations, mut solves, mut checks) = (0, 0, 0);
            lift_rows(
                &mut y,
                &mut [L::ZERO],
                &mut [L::Real::ZERO],
                |y, r| {
                    evaluations += 1;
                    r[0] = y[0] * y[0] - x;
                    Ok(())
                },
                |b| {
                    solves += 1;
                    b[0] /= L::Real::from_f64(4.);
                    Ok(())
                },
                |i, r| {
                    checks += 1;
                    assert_eq!(i, checks);
                    assert_eq!(r[0].get(i), L::Real::ZERO);
                    Ok(())
                },
                true,
            )
            .unwrap();
            assert_eq!(
                (evaluations, solves, checks),
                (2, L::COUNT - 1, L::COUNT - 1)
            );
            y[0]
        }
        fn compare<B: Base, const N: usize>() {
            let mut x = FirstJet::<B, N>::from_f64(4.);
            for i in 1..N {
                x.set(i, B::from_f64(i as f64 - 3.));
            }
            let y = root(x);
            for i in 1..N {
                let single = root(Jet::from_lanes([x.center(), x.get(i)]));
                assert_eq!([y.center(), y.get(i)], *single.lanes());
            }
        }
        fn charts<B: Base>() {
            compare::<B, 2>();
            compare::<B, 3>();
            compare::<B, 4>();
            compare::<B, 5>();
            compare::<B, 6>();
            compare::<B, 7>();
            compare::<B, 8>();
            compare::<B, 11>();
        }
        charts::<f64>();
        charts::<WiderFloat>();
    }
}
