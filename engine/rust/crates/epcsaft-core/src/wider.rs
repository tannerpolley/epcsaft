//! Binary arithmetic with a 64-bit significand and gradual underflow.
mod elementary;
mod limbs;
use crate::{Base, Failure, Scalar};
use core::{cmp::Ordering, ops::*};
use limbs::{combine, shift, top};

const MIN: i32 = -16382;
const SPECIAL: i32 = 16384;
const HIGH: u64 = 1 << 63;

/// Finite values have magnitude `significand * 2^(exponent - 63)`.
/// The leading bit is explicit. Only the minimum exponent allows it
/// to be clear, including both signed zeros.
#[derive(Clone, Copy, Debug)]
pub struct WiderFloat {
    negative: bool,
    exponent: i32,
    significand: u64,
}

fn jam(x: u128, n: u32) -> u128 {
    if n >= 128 {
        return (x != 0) as u128;
    }
    (x >> n) | ((x & ((1u128 << n) - 1) != 0) as u128)
}

/// Round an integer divided by 2^n once, including a possible carry.
fn rounded(x: u128, n: u32) -> u128 {
    if n == 0 {
        return x;
    }
    // Jamming into the guard itself would turn a value below half into a tie.
    let whole = x.checked_shr(n).unwrap_or(0);
    let guard = x.checked_shr(n - 1).unwrap_or(0) & 1;
    let tail = n > 1 && (n > 128 || x & ((1u128 << (n - 1)) - 1) != 0);
    whole + u128::from(guard != 0 && (tail || whole & 1 != 0))
}

impl WiderFloat {
    const NAN: Self = Self::new(false, SPECIAL, 1);
    const fn new(negative: bool, exponent: i32, significand: u64) -> Self {
        Self {
            negative,
            exponent,
            significand,
        }
    }
    /// Admit only canonical finite encodings.
    pub fn from_parts(negative: bool, exponent: i32, significand: u64) -> Result<Self, Failure> {
        if !(MIN..SPECIAL).contains(&exponent) || (exponent != MIN && significand < HIGH) {
            return Err(Failure::Arithmetic("invalid finite wider scalar encoding"));
        }
        Ok(Self::new(negative, exponent, significand))
    }
    /// Exponent 16384 represents infinity (0) or quiet NaN (1).
    pub fn parts(self) -> (bool, i32, u64) {
        (self.negative, self.exponent, self.significand)
    }
    pub fn is_nan(self) -> bool {
        self.exponent == SPECIAL && self.significand != 0
    }
    pub fn is_infinite(self) -> bool {
        self.exponent == SPECIAL && self.significand == 0
    }
    pub fn is_sign_negative(self) -> bool {
        self.negative
    }
    fn zero(self) -> bool {
        self.exponent == MIN && self.significand == 0
    }
    fn signed(self, negative: bool) -> Self {
        Self { negative, ..self }
    }

    fn normalized(self) -> (i32, u64) {
        let n = self.significand.leading_zeros();
        (
            self.exponent - n as i32,
            self.significand.checked_shl(n).unwrap_or(0),
        )
    }

    /// x * 2^scale. The low bit may contain a sticky tail if at least
    /// two bits will be discarded. Underflow precedes rounding.
    fn pack(negative: bool, x: u128, scale: i32) -> Self {
        if x == 0 {
            return Self::ZERO.signed(negative);
        }
        let leading = 127 - x.leading_zeros() as i32;
        let mut e = (leading + scale).max(MIN);
        let discard = e - 63 - scale;
        let m = if discard > 0 {
            rounded(x, discard as u32)
        } else {
            x << (-discard)
        };
        if m > u64::MAX as u128 {
            e += 1;
        }
        if e >= SPECIAL {
            Self::INFINITY.signed(negative)
        } else {
            Self::new(
                negative,
                e,
                if m > u64::MAX as u128 { HIGH } else { m as u64 },
            )
        }
    }
    pub fn scalbn(self, n: i32) -> Self {
        if !self.is_finite() || self.zero() {
            return self;
        }
        let (e, m) = self.normalized();
        // Below half the smallest subnormal the result is always zero.
        let shifted = e.saturating_add(n).clamp(MIN - 65, SPECIAL);
        Self::pack(self.negative, m as u128, shifted - 63)
    }
    /// Reject nonfinite results and complete loss of a nonzero input.
    pub fn checked_f64(self) -> Result<f64, Failure> {
        let error = Failure::Arithmetic("outside f64 range");
        if !self.is_finite() {
            return Err(error);
        }
        let sign = (self.negative as u64) << 63;
        if self.zero() {
            return Ok(f64::from_bits(sign));
        }
        let (e, m) = self.normalized();
        if e > 1023 {
            return Err(error);
        }
        let bits = (((e.max(-1022) + 1022) as u64) << 52)
            + rounded(m as u128, (11 + (-1022 - e).max(0)) as u32) as u64;
        if bits == 0 || bits >= 0x7ff0_0000_0000_0000 {
            return Err(error);
        }
        Ok(f64::from_bits(sign | bits))
    }
    fn magnitude(self) -> (i32, u64) {
        (self.exponent, self.significand)
    }
}

impl PartialEq for WiderFloat {
    fn eq(&self, b: &Self) -> bool {
        !self.is_nan()
            && self.magnitude() == b.magnitude()
            && (self.negative == b.negative || self.zero())
    }
}
impl PartialOrd for WiderFloat {
    fn partial_cmp(&self, b: &Self) -> Option<Ordering> {
        if self.is_nan() || b.is_nan() {
            None
        } else if self.zero() && b.zero() {
            Some(Ordering::Equal)
        } else if self.negative != b.negative {
            Some(b.negative.cmp(&self.negative))
        } else if self.negative {
            Some(b.magnitude().cmp(&self.magnitude()))
        } else {
            Some(self.magnitude().cmp(&b.magnitude()))
        }
    }
}
impl Neg for WiderFloat {
    type Output = Self;
    fn neg(self) -> Self {
        if self.is_nan() {
            self
        } else {
            self.signed(!self.negative)
        }
    }
}
impl Add for WiderFloat {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        if self.is_nan() || b.is_nan() || (self.is_infinite() && self == -b) {
            return Self::NAN;
        }
        let (a, b) = if self.magnitude() >= b.magnitude() {
            (self, b)
        } else {
            (b, self)
        };
        if a.is_infinite() {
            return a;
        }
        let (ea, ma) = a.normalized();
        let (eb, mb) = b.normalized();
        let x = (ma as u128) << 3;
        let y = jam((mb as u128) << 3, (ea - eb) as u32);
        let result = if a.negative == b.negative {
            x + y
        } else {
            x - y
        };
        Self::pack(a.negative && (result != 0 || b.negative), result, ea - 66)
    }
}
impl Sub for WiderFloat {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        self + (-b)
    }
}
impl Mul for WiderFloat {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let sign = self.negative != b.negative;
        if self.is_nan()
            || b.is_nan()
            || self.zero() && b.is_infinite()
            || self.is_infinite() && b.zero()
        {
            return Self::NAN;
        }
        if self.is_infinite() || b.is_infinite() {
            return Self::INFINITY.signed(sign);
        }
        Self::pack(
            sign,
            self.significand as u128 * b.significand as u128,
            self.exponent + b.exponent - 126,
        )
    }
}
impl Div for WiderFloat {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        let sign = self.negative != b.negative;
        if self.is_nan()
            || b.is_nan()
            || self.zero() && b.zero()
            || self.is_infinite() && b.is_infinite()
        {
            return Self::NAN;
        }
        if self.is_infinite() || b.zero() {
            return Self::INFINITY.signed(sign);
        }
        if self.zero() || b.is_infinite() {
            return Self::ZERO.signed(sign);
        }
        let (ea, ma) = self.normalized();
        let (eb, mb) = b.normalized();
        // Scale the quotient into [2^63, 2^64). The exact remainder
        // supplies the guard and sticky bits. Let pack handle subnormal
        // shifts before rounding so a tie is rounded only once.
        let bits = if ma < mb { 64 } else { 63 };
        let n = (ma as u128) << bits;
        let d = mb as u128;
        let q = n / d;
        let twice = (n % d) << 1;
        let tail = (u128::from(twice >= d) << 1) | u128::from(twice != 0 && twice != d);
        Self::pack(sign, (q << 2) | tail, ea - eb - bits - 2)
    }
}
macro_rules! assign {
    ($trait:ident, $method:ident, $op:tt) => {
        impl $trait for WiderFloat {
            fn $method(&mut self, b: Self) {
                *self = *self $op b;
            }
        }
    };
}
assign!(AddAssign, add_assign, +);
assign!(SubAssign, sub_assign, -);
assign!(MulAssign, mul_assign, *);
assign!(DivAssign, div_assign, /);

impl Base for WiderFloat {
    const EPSILON: Self = Self::new(false, -63, HIGH);
    const INFINITY: Self = Self::new(false, SPECIAL, 0);
    fn mul_sub_residual(self, b: Self, p: Self) -> Result<Self, Failure> {
        let error = Failure::Arithmetic("product residual outside wider scalar range");
        if !self.is_finite() || !b.is_finite() || !p.is_finite() {
            return Err(error);
        }
        let sign = self.negative != b.negative;
        let product = self.significand as u128 * b.significand as u128;
        if product == 0 {
            return Ok(Self::ZERO.signed(sign) - p);
        }
        let scale = self.exponent + b.exponent - 126;
        let ep = scale + 127 - product.leading_zeros() as i32;
        let e = if p.zero() {
            ep
        } else {
            ep.max(p.normalized().0)
        };
        // Bit 190 leaves one carry bit. Close cancellation keeps every
        // product bit. Remote operands contribute a sticky low bit.
        let a = shift::<3>(&[product as u64, (product >> 64) as u64], e - 190 - scale);
        let c = shift::<3>(&[p.significand], e - 190 - (p.exponent - 63));
        let (result, negative) = if sign != p.negative {
            (combine(a, c, false).0, sign)
        } else if limbs::cmp(&a, &c).is_lt() {
            (combine(c, a, true).0, !sign)
        } else {
            (combine(a, c, true).0, sign)
        };
        let Some(bit) = top(&result) else {
            return Ok(Self::ZERO);
        };
        let [lo, hi] = shift(&result, bit - 127);
        let exponent = e - 190 + bit;
        if exponent >= SPECIAL || (exponent == SPECIAL - 1 && hi == u64::MAX && lo != 0) {
            return Err(error);
        }
        Ok(Self::pack(
            negative,
            ((hi as u128) << 64) | lo as u128,
            exponent - 127,
        ))
    }
}

impl Scalar for WiderFloat {
    type Real = Self;
    const ZERO: Self = Self::new(false, MIN, 0);
    const ONE: Self = Self::new(false, 0, HIGH);
    fn constant(x: Self) -> Self {
        x
    }
    fn center(self) -> Self {
        self
    }
    fn from_f64(x: f64) -> Self {
        let bits = x.to_bits();
        let sign = bits >> 63 != 0;
        let e = ((bits >> 52) & 2047) as i32;
        let m = bits & ((1 << 52) - 1);
        match e {
            2047 if m == 0 => Self::INFINITY.signed(sign),
            2047 => Self::NAN,
            0 => Self::pack(sign, m as u128, -1074),
            _ => Self::new(sign, e - 1023, HIGH | (m << 11)),
        }
    }
    fn is_finite(self) -> bool {
        self.exponent != SPECIAL
    }
    fn recip(self) -> Self {
        Self::ONE / self
    }
    fn abs(self) -> Self {
        self.signed(false)
    }
    fn sqrt(self) -> Self {
        if self.zero() {
            return self;
        }
        if self.negative || self.is_nan() {
            return Self::NAN;
        }
        if self.is_infinite() {
            return self;
        }
        let (e, m) = self.normalized();
        let radicand = (m as u128) << (63 + (e & 1));
        let root = radicand.isqrt();
        let up = radicand - root * root > root;
        Self::pack(false, root + up as u128, e.div_euclid(2) - 63)
    }
    fn exp(self) -> Self {
        elementary::exp(self, false)
    }
    fn expm1(self) -> Self {
        elementary::exp(self, true)
    }
    fn log(self) -> Self {
        elementary::log(self, false)
    }
    fn log1p(self) -> Self {
        elementary::log(self, true)
    }
    fn pow(self, y: Self) -> Self {
        elementary::pow(self, y)
    }
    fn powi(self, y: i32) -> Self {
        self.pow(Self::pack(y < 0, y.unsigned_abs() as u128, 0))
    }
    fn sin(self) -> Self {
        elementary::trig(self, false)
    }
    fn cos(self) -> Self {
        elementary::trig(self, true)
    }
    fn sinh(self) -> Self {
        elementary::hyperbolic(self, false)
    }
    fn cosh(self) -> Self {
        elementary::hyperbolic(self, true)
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

#[cfg(test)]
mod division_tests {
    use super::*;

    // Original restoring division, retained only as a bitwise reference
    // for finite operands with nonzero denominator.
    fn restoring(a: WiderFloat, b: WiderFloat) -> WiderFloat {
        let (ea, ma) = a.normalized();
        let (eb, mb) = b.normalized();
        let (mut r, d) = (ma as u128, mb as u128);
        let mut q = 0;
        for _ in 0..67 {
            q <<= 1;
            if r >= d {
                q |= 1;
                r -= d;
            }
            r <<= 1;
        }
        WiderFloat::pack(
            a.negative != b.negative,
            q | u128::from(r != 0),
            ea - eb - 66,
        )
    }

    #[test]
    fn quotient_matches_restoring_division() {
        let check = |a: WiderFloat, b: WiderFloat| {
            assert_eq!((a / b).parts(), restoring(a, b).parts(), "{a:?} / {b:?}");
        };
        // Include half a minimum subnormal, both tie parities, the
        // subnormal/normal transition, powers of two and overflow.
        let mut edges = vec![];
        for e in [MIN, MIN + 1, -1, 0, 1, 63, 64, SPECIAL - 1] {
            for m in [1, 3, 5, HIGH - 1, HIGH, HIGH + 1, u64::MAX - 1, u64::MAX] {
                if e == MIN || m >= HIGH {
                    edges.push(WiderFloat::new(false, e, m));
                }
            }
        }
        for &a in &edges {
            for &b in &edges {
                check(a, b);
                check(-a, -b);
            }
        }
        let mut seed = 0x6d11_938e_8d2e_ac93u64;
        let mut sample = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for _ in 0..20_000 {
            let mut operand = || {
                let bits = sample();
                let e = MIN + (bits % (SPECIAL - MIN) as u64) as i32;
                WiderFloat::new(bits & HIGH != 0, e, sample() | HIGH)
            };
            let (a, b) = (operand(), operand());
            check(a, b);
            check(WiderFloat::new(a.negative, MIN, a.significand >> 1), b);
        }
    }
}
