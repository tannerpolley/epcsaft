use crate::convergence::Failure;
use crate::implicit::Lanes;
use crate::jet::{FirstJet, StateJet};
use crate::{Jet, Taylor};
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
    /// A known stationary value, when the representation can certify it.
    fn constant_value(&self) -> Option<Self::Real> {
        None
    }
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
    /// Only set for bases with set-valued comparisons. The ordinary
    /// monomorphizations retain their single-branch evaluation.
    const ENCLOSURE: bool = false;
    fn hull(self, _other: Self) -> Self {
        self
    }
    fn exact_integer(self) -> Option<(u64, usize)> {
        integer_exponent(self)
    }
    const EPSILON: Self;
    const INFINITY: Self;

    /// Add a separately rounded convolution term (never a fused multiply-add).
    #[inline]
    fn accumulate_product(&mut self, a: Self, b: Self) {
        *self += a * b;
    }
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

    fn constant_value(&self) -> Option<Self> {
        Some(*self)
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
        if left.center() < right.center() {
            yes()
        } else {
            no()
        }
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

// Ordinary derivatives divided by j!, including the native function value.
// For logarithms and powers use delta/z as the argument so that z^(-j)
// need never be represented separately from the input directions.
pub(crate) type Coefficients<B> = [B; 6];

pub(crate) trait Convolution: Lanes {
    // During composition the right operand is a formal increment. Omit its
    // structural zero so an overflowing, unused term cannot enter a lower
    // derivative through infinity times zero.
    fn product(self, rhs: Self, increment: bool) -> Self;

    #[inline]
    fn product_assign(&mut self, rhs: &Self) {
        *self = self.product(*rhs, false);
    }

    #[inline]
    fn quotient_assign(&mut self, rhs: &Self) {
        *self = Div::div(*self, *rhs);
    }

    fn compose_increment(mut self, h: Coefficients<Self::Real>, scale: Self::Real) -> Self {
        self.set(0, Self::Real::ZERO);
        if scale != Self::Real::ONE {
            for i in 1..Self::COUNT {
                self.set(i, self.get(i) / scale);
            }
        }

        let mut result = Self::constant(h[Self::DEGREE]);
        for j in (0..Self::DEGREE).rev() {
            result = result.product(self, true);
            result.set(0, h[j]);
        }
        result
    }
}

fn is_constant<L: Lanes>(x: L) -> bool {
    (1..L::COUNT).all(|i| x.get(i) == L::Real::ZERO)
}

fn singular<L: Lanes>(center: L::Real) -> L {
    let mut result = L::constant(center);
    for i in 1..L::COUNT {
        result.set(i, L::Real::INFINITY);
    }
    result
}

fn compose<L: Convolution>(x: L, h: Coefficients<L::Real>, scale: L::Real) -> L {
    if is_constant(x) {
        return L::constant(h[0]);
    }
    x.compose_increment(h, scale)
}

fn exponential<L: Convolution>(x: L, amplitude: L::Real, center: L::Real) -> L {
    let mut h = [amplitude; 6];
    for j in 1..=L::DEGREE {
        h[j] = h[j - 1] / L::Real::from_f64(j as f64);
    }
    h[0] = center;
    compose(x, h, L::Real::ONE)
}

fn logarithm<L: Convolution>(x: L, z: L::Real, center: L::Real) -> L {
    let mut h = [L::Real::ONE; 6];
    h[0] = center;
    for j in 2..=L::DEGREE {
        h[j] = -h[j - 1] * L::Real::from_f64((j - 1) as f64) / L::Real::from_f64(j as f64);
    }
    compose(x, h, z)
}

fn binomial<L: Convolution>(x: L, p: L::Real, center: L::Real) -> L {
    if x.center() == L::Real::ZERO && !is_constant(x) {
        return singular(center);
    }
    let mut h = [center; 6];
    for j in 1..=L::DEGREE {
        let ratio = (p - L::Real::from_f64((j - 1) as f64)) / L::Real::from_f64(j as f64);
        h[j] = h[j - 1] * ratio;
    }
    compose(x, h, x.center())
}

// Circular and hyperbolic functions satisfy f'' = -f and f'' = f respectively.
fn paired<L: Convolution>(x: L, center: L::Real, first: L::Real, sign: L::Real) -> L {
    let mut h = [center; 6];
    h[1] = first;
    for j in 2..=L::DEGREE {
        h[j] = sign * h[j - 2] / L::Real::from_f64((j * (j - 1)) as f64);
    }
    compose(x, h, L::Real::ONE)
}

// Compare in the base precision. Narrowing even once can turn a fractional
// wider exponent into an integer, admitting an invalid negative base.
fn integer_exponent<B: Base>(p: B) -> Option<(u64, usize)> {
    if !p.is_finite() {
        return None;
    }
    // Both supported bases have at most 64 significand bits. Factor out
    // trailing powers of two first for exponents outside the u64 range.
    let mut magnitude = p.abs();
    let mut shift = 0;
    let limit = B::from_f64((1_u128 << 64) as f64);
    while magnitude >= limit {
        magnitude *= B::from_f64(0.5);
        shift += 1;
    }
    let mut bit = 1_u64;
    while bit < (1 << 63) && B::from_f64((bit * 2) as f64) <= magnitude {
        bit *= 2;
    }
    let mut n = 0;
    while bit != 0 {
        let weight = B::from_f64(bit as f64);
        if weight <= magnitude {
            magnitude -= weight;
            n += bit;
        }
        bit /= 2;
    }
    (magnitude == B::ZERO).then_some((n, shift))
}

fn integer_power<L: Lanes>(x: L, negative: bool, mut n: u64, shift: usize, center: L::Real) -> L {
    let mut factor = if negative { x.recip() } else { x };
    for _ in 0..shift {
        factor *= factor;
    }
    let mut result = L::ONE;
    while n != 0 {
        if n & 1 != 0 {
            result *= factor;
        }
        n >>= 1;
        if n != 0 {
            factor *= factor;
        }
    }
    result.set(0, center);
    result
}

fn power<L: Convolution>(x: L, p: L) -> L {
    let center = x.center().pow(p.center());
    if is_constant(p) {
        if let Some((n, shift)) = p.center().exact_integer() {
            return integer_power(x, p.center() < L::Real::ZERO, n, shift, center);
        }
        return binomial(x, p.center(), center);
    }
    if x.center() <= L::Real::ZERO {
        return singular(center);
    }
    // compose discards the constant term of p log(x). Using the native
    // amplitude avoids rounding the center through log and exp.
    exponential(p * x.log(), center, center)
}

fn absolute<L: Lanes>(x: L) -> L {
    let center = x.center();
    if center < L::Real::ZERO {
        -x
    } else if center > L::Real::ZERO {
        x
    } else if is_constant(x) {
        L::constant(center.abs())
    } else {
        singular(center.abs())
    }
}

// Only multiplication and triangular division depend on the choice of
// coefficient algebra. Keep the operator and Scalar wiring identical.
macro_rules! impl_scalar {
    ($ty:ident, $new:ident, $values:ident $(, $inline:meta)?) => {
        impl<B: Base, const N: usize> Add for $ty<B, N> {
            type Output = Self;
            #[inline]
            fn add(self, rhs: Self) -> Self {
                Self::$new(core::array::from_fn(|i| self.get(i) + rhs.get(i)))
            }
        }

        impl<B: Base, const N: usize> Sub for $ty<B, N> {
            type Output = Self;
            #[inline]
            fn sub(self, rhs: Self) -> Self {
                Self::$new(core::array::from_fn(|i| self.get(i) - rhs.get(i)))
            }
        }

        impl<B: Base, const N: usize> Mul for $ty<B, N> {
            type Output = Self;
            $(#[$inline])?
            fn mul(self, rhs: Self) -> Self {
                self.product(rhs, false)
            }
        }

        impl<B: Base, const N: usize> Neg for $ty<B, N> {
            type Output = Self;
            fn neg(self) -> Self {
                Self::$new(self.$values().map(Neg::neg))
            }
        }

        impl<B: Base, const N: usize> AddAssign for $ty<B, N> {
            #[inline]
            fn add_assign(&mut self, rhs: Self) {
                for i in 0..N {
                    self.set(i, self.$values()[i] + rhs.$values()[i]);
                }
            }
        }

        impl<B: Base, const N: usize> SubAssign for $ty<B, N> {
            #[inline]
            fn sub_assign(&mut self, rhs: Self) {
                for i in 0..N {
                    self.set(i, self.$values()[i] - rhs.$values()[i]);
                }
            }
        }

        impl<B: Base, const N: usize> MulAssign for $ty<B, N> {
            #[inline]
            fn mul_assign(&mut self, rhs: Self) {
                self.product_assign(&rhs);
            }
        }

        impl<B: Base, const N: usize> DivAssign for $ty<B, N> {
            #[inline]
            fn div_assign(&mut self, rhs: Self) {
                self.quotient_assign(&rhs);
            }
        }

        impl<B: Base, const N: usize> Scalar for $ty<B, N> {
            type Real = B;
            const ZERO: Self = Self::$new([B::ZERO; N]);
            const ONE: Self = {
                let mut coefficients = [B::ZERO; N];
                coefficients[0] = B::ONE;
                Self::$new(coefficients)
            };

            fn constant(x: B) -> Self {
                let mut value = Self::ZERO;
                value.set(0, x);
                value
            }

            fn from_f64(x: f64) -> Self {
                Self::constant(B::from_f64(x))
            }

            fn center(self) -> B {
                self.get(0)
            }

            #[inline]
            fn constant_value(&self) -> Option<B> {
                self.$values()[1..].iter().all(|&v| v == B::ZERO).then_some(self.get(0))
            }

            fn is_finite(self) -> bool {
                // All lanes are normally finite. A branchless reduction lets
                // wide packed charts check several lanes at a time.
                self.$values().iter().fold(true, |ok, v| ok & v.is_finite())
            }

            fn recip(self) -> Self {
                Self::ONE / self
            }

            fn sqrt(self) -> Self {
                binomial(self, B::from_f64(0.5), self.center().sqrt())
            }

            fn exp(self) -> Self {
                let center = self.center().exp();
                exponential(self, center, center)
            }

            fn expm1(self) -> Self {
                exponential(self, self.center().exp(), self.center().expm1())
            }

            fn log(self) -> Self {
                logarithm(self, self.center(), self.center().log())
            }

            fn log1p(self) -> Self {
                logarithm(self, B::ONE + self.center(), self.center().log1p())
            }

            fn pow(self, exponent: Self) -> Self {
                power(self, exponent)
            }

            fn powi(self, exponent: i32) -> Self {
                integer_power(
                    self,
                    exponent < 0,
                    u64::from(exponent.unsigned_abs()),
                    0,
                    self.center().powi(exponent),
                )
            }

            fn sin(self) -> Self {
                paired(self, self.center().sin(), self.center().cos(), -B::ONE)
            }

            fn cos(self) -> Self {
                paired(self, self.center().cos(), -self.center().sin(), -B::ONE)
            }

            fn abs(self) -> Self {
                absolute(self)
            }

            fn sinh(self) -> Self {
                paired(self, self.center().sinh(), self.center().cosh(), B::ONE)
            }

            fn cosh(self) -> Self {
                paired(self, self.center().cosh(), self.center().sinh(), B::ONE)
            }

            fn select_less(
                left: Self,
                right: Self,
                yes: impl FnOnce() -> Self,
                no: impl FnOnce() -> Self,
            ) -> Self {
                if B::ENCLOSURE && left.center().partial_cmp(&right.center()).is_none() {
                    let (a, b) = (yes(), no());
                    Self::$new(core::array::from_fn(|i| a.get(i).hull(b.get(i))))
                } else if left.center() < right.center() {
                    yes()
                } else {
                    no()
                }
            }
        }
    };
}

impl_scalar!(Jet, from_lanes, lanes);
impl_scalar!(Taylor, from_coefficients, coefficients);
impl_scalar!(FirstJet, from_lanes, lanes, inline(always));
impl_scalar!(StateJet, from_lanes, lanes, inline(always));
