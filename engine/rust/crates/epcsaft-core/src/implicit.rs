//! Implicit differentiation with a caller-owned central factorization.

use crate::{Failure, Scalar, WiderFloat};

pub(crate) mod sealed {
    pub trait Sealed {}
}

/// Coefficient access in increasing mask or series-index order.
pub trait Lanes: Scalar + sealed::Sealed {
    const COUNT: usize;
    const DEGREE: usize;
    fn degree(index: usize) -> usize;
    fn get(self, index: usize) -> Self::Real;
    fn set(&mut self, index: usize, value: Self::Real);
}

impl sealed::Sealed for f64 {}

impl Lanes for f64 {
    const COUNT: usize = 1;
    const DEGREE: usize = 0;

    fn degree(index: usize) -> usize {
        assert_eq!(index, 0);
        0
    }

    fn get(self, index: usize) -> Self {
        assert_eq!(index, 0);
        self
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

    fn degree(index: usize) -> usize {
        assert_eq!(index, 0);
        0
    }

    fn get(self, index: usize) -> Self {
        assert_eq!(index, 0);
        self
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
