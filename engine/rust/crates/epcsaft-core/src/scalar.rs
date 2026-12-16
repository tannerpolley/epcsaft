use crate::convergence::Failure;
use core::ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Sub, SubAssign};

pub trait Scalar:
    Copy
    + core::fmt::Debug
    + Send
    + Sync
    + 'static
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
    + AddAssign
    + SubAssign
    + MulAssign
    + DivAssign
{
    type Real: Base;
    const ZERO: Self;
    const ONE: Self;
    fn constant(x: Self::Real) -> Self;
    fn from_f64(x: f64) -> Self;
    fn center(self) -> Self::Real;
    fn is_finite(self) -> bool;
    fn recip(self) -> Self;
    fn sqrt(self) -> Self;
    fn exp(self) -> Self;
    fn expm1(self) -> Self;
    fn log(self) -> Self;
    fn log1p(self) -> Self;
    fn pow(self, exponent: Self) -> Self;
    fn powi(self, exponent: i32) -> Self;
    fn sin(self) -> Self;
    fn cos(self) -> Self;
    fn abs(self) -> Self;
    fn sinh(self) -> Self;
    fn cosh(self) -> Self;
    fn select_less(
        left: Self,
        right: Self,
        yes: impl FnOnce() -> Self,
        no: impl FnOnce() -> Self,
    ) -> Self;
}

pub trait Base: Scalar<Real = Self> + PartialOrd {
    const EPSILON: Self;
    const INFINITY: Self;
    fn mul_sub_residual(self, b: Self, p: Self) -> Result<Self, Failure>;
}

impl Scalar for f64 {
    type Real = f64;
    const ZERO: Self = 0.0;
    const ONE: Self = 1.0;

    fn constant(x: Self::Real) -> Self {
        x
    }

    fn from_f64(x: f64) -> Self {
        x
    }

    fn center(self) -> Self::Real {
        self
    }

    fn is_finite(self) -> bool {
        f64::is_finite(self)
    }

    fn recip(self) -> Self {
        f64::recip(self)
    }

    fn sqrt(self) -> Self {
        f64::sqrt(self)
    }

    fn exp(self) -> Self {
        f64::exp(self)
    }

    fn expm1(self) -> Self {
        f64::exp_m1(self)
    }

    fn log(self) -> Self {
        f64::ln(self)
    }

    fn log1p(self) -> Self {
        f64::ln_1p(self)
    }

    fn pow(self, exponent: Self) -> Self {
        f64::powf(self, exponent)
    }

    fn powi(self, exponent: i32) -> Self {
        f64::powi(self, exponent)
    }

    fn sin(self) -> Self {
        f64::sin(self)
    }

    fn cos(self) -> Self {
        f64::cos(self)
    }

    fn abs(self) -> Self {
        f64::abs(self)
    }

    fn sinh(self) -> Self {
        f64::sinh(self)
    }

    fn cosh(self) -> Self {
        f64::cosh(self)
    }

    fn select_less(
        left: Self,
        right: Self,
        yes: impl FnOnce() -> Self,
        no: impl FnOnce() -> Self,
    ) -> Self {
        if left < right { yes() } else { no() }
    }
}

impl Base for f64 {
    const EPSILON: Self = f64::EPSILON;
    const INFINITY: Self = f64::INFINITY;

    fn mul_sub_residual(self, b: Self, p: Self) -> Result<Self, Failure> {
        let residual = self.mul_add(b, -p);
        if residual.is_finite() {
            Ok(residual)
        } else {
            Err(Failure::Arithmetic("product residual outside f64 range"))
        }
    }
}
