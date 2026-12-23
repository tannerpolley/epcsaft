//! Closed real enclosures. Binary operations and sqrt are correctly rounded
//! IEEE operations followed by one outward step. No libm error bound is
//! assumed. Invalid domains return the entire line and force subdivision.
use crate::{Base, Failure, Scalar};
use core::{cmp::Ordering, ops::*};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Interval {
    lo: f64,
    hi: f64,
}

impl Interval {
    // See the integer enclosure proof below.
    const LOG_TWO: Self = Self {
        lo: f64::from_bits(0x3fe62e42fefa39ef),
        hi: f64::from_bits(0x3fe62e42fefa39f0),
    };
    pub const WHOLE: Self = Self {
        lo: f64::NEG_INFINITY,
        hi: f64::INFINITY,
    };
    pub fn new(lo: f64, hi: f64) -> Self {
        if lo <= hi {
            Self { lo, hi }
        } else {
            Self::WHOLE
        }
    }
    pub fn point(x: f64) -> Self {
        Self::new(x, x)
    }
    pub fn lower(self) -> f64 {
        self.lo
    }
    pub fn upper(self) -> f64 {
        self.hi
    }
    pub fn contains(self, x: f64) -> bool {
        self.lo <= x && x <= self.hi
    }
    pub fn intersect(self, b: Self) -> Option<Self> {
        let lo = self.lo.max(b.lo);
        let hi = self.hi.min(b.hi);
        (lo <= hi).then_some(Self { lo, hi })
    }
    fn outward(lo: f64, hi: f64) -> Self {
        Self::new(lo.next_down(), hi.next_up())
    }

    // exp(r), 0 <= r <= 1/2. From term 17 onward the ratio is
    // at most 1/36. Twice term 17 bounds the entire positive tail.
    fn exp_at(x: f64) -> Self {
        if x == 0. {
            return Self::ONE;
        }
        // e > 5/2 and (5/2)^4 > 2^5, hence exp(1024) > 2^1280.
        // Its reciprocal lies below the least binary64 subnormal.
        let limit = f64::from(f64::MAX_EXP);
        if x > limit {
            return Self::new(f64::MAX, f64::INFINITY);
        }
        if x < -limit {
            return Self::new(0., 0_f64.next_up());
        }
        let mut r = x.abs();
        let mut k = 0;
        while r + r > 1. {
            r *= 0.5;
            k += 1;
        }
        let r = Self::point(r);
        let mut term = Self::ONE;
        let mut s = term;
        for j in 1..=16 {
            term = term * r / Self::point(j as f64);
            s += term;
        }
        let tail = term * r / Self::point(17.) * Self::point(2.);
        s += Self::new(0., tail.hi);
        if x < 0. {
            s = s.recip();
        }
        for _ in 0..k {
            s *= s;
            s.lo = s.lo.max(0.);
        }
        s
    }

    // x = m 2^k exactly, 1 <= m < 2. Use ln(m) = 2 atanh(z),
    // z=(m-1)/(m+1) in [0,1/3]. The tail from z^41/41 is
    // bounded by twice its first term since z² <= 1/9.
    fn log_at(mut x: f64) -> Self {
        if x == f64::INFINITY {
            return Self::point(x);
        }
        if x == 1. {
            return Self::ZERO;
        }
        let mut k = 0;
        if x < f64::MIN_POSITIVE {
            x *= (1_u64 << 52) as f64;
            k -= 52;
        }
        k += (x.to_bits() >> 52) as i32 - 1023;
        let m = Self::point(f64::from_bits(
            (x.to_bits() & ((1 << 52) - 1)) | 1_f64.to_bits(),
        ));
        let z = (m - Self::ONE) / (m + Self::ONE);
        let zz = z * z;
        let mut term = z;
        let mut sum = z;
        for j in 1..20 {
            term *= zz;
            sum += term / Self::point((2 * j + 1) as f64);
        }
        let tail = term * zz * Self::point(2.) / Self::point(41.);
        Self::point(k as f64) * Self::LOG_TWO + Self::point(2.) * (sum + Self::new(0., tail.hi))
    }
}
impl PartialOrd for Interval {
    fn partial_cmp(&self, b: &Self) -> Option<Ordering> {
        if self.hi < b.lo {
            Some(Ordering::Less)
        } else if self.lo > b.hi {
            Some(Ordering::Greater)
        } else if self.lo == self.hi && self == b {
            Some(Ordering::Equal)
        } else {
            None
        }
    }
}
impl Add for Interval {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        if self == Self::ZERO {
            return b;
        }
        if b == Self::ZERO {
            return self;
        }
        Self::outward(self.lo + b.lo, self.hi + b.hi)
    }
}
impl Neg for Interval {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.hi, -self.lo)
    }
}
impl Sub for Interval {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        self + (-b)
    }
}
impl Mul for Interval {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        if self == Self::ONE {
            return b;
        }
        if b == Self::ONE {
            return self;
        }
        if self == Self::ZERO && b.is_finite() || b == Self::ZERO && self.is_finite() {
            return Self::ZERO;
        }
        let a = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        if a.iter().any(|x| x.is_nan()) {
            return Self::WHOLE;
        }
        Self::outward(
            a.into_iter().fold(f64::INFINITY, f64::min),
            a.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
}
impl Div for Interval {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        Mul::mul(self, b.recip())
    }
}
macro_rules! assign {
    ($trait:ident,$method:ident,$op:tt) => {
        impl $trait for Interval {fn $method(&mut self,b:Self){*self=*self $op b;}}
    }
}
assign!(AddAssign,add_assign,+);
assign!(SubAssign,sub_assign,-);
assign!(MulAssign,mul_assign,*);
assign!(DivAssign,div_assign,/);
impl Base for Interval {
    const ENCLOSURE: bool = true;
    const EPSILON: Self = Self {
        lo: f64::EPSILON,
        hi: f64::EPSILON,
    };
    const INFINITY: Self = Self::WHOLE;
    fn hull(self, b: Self) -> Self {
        Self::new(self.lo.min(b.lo), self.hi.max(b.hi))
    }
    fn exact_integer(self) -> Option<(u64, usize)> {
        if self.lo == self.hi {
            self.lo.exact_integer()
        } else {
            None
        }
    }
    fn mul_sub_residual(self, b: Self, p: Self) -> Result<Self, Failure> {
        let r = self * b - p;
        if r.is_finite() {
            Ok(r)
        } else {
            Err(Failure::Arithmetic("unbounded product residual"))
        }
    }
}
impl Scalar for Interval {
    type Real = Self;
    const ZERO: Self = Self { lo: 0., hi: 0. };
    const ONE: Self = Self { lo: 1., hi: 1. };
    fn constant(x: Self) -> Self {
        x
    }
    fn from_f64(x: f64) -> Self {
        Self::point(x)
    }
    fn center(self) -> Self {
        self
    }
    fn constant_value(&self) -> Option<Self> {
        Some(*self)
    }
    fn is_finite(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite()
    }
    fn recip(self) -> Self {
        if self.contains(0.) {
            Self::WHOLE
        } else {
            Self::outward(1. / self.hi, 1. / self.lo)
        }
    }
    fn sqrt(self) -> Self {
        if self.lo < 0. {
            Self::WHOLE
        } else {
            Self::new(self.lo.sqrt().next_down().max(0.), self.hi.sqrt().next_up())
        }
    }
    fn exp(self) -> Self {
        Self::new(Self::exp_at(self.lo).lo, Self::exp_at(self.hi).hi)
    }
    fn expm1(self) -> Self {
        self.exp() - Self::ONE
    }
    fn log(self) -> Self {
        if self.lo <= 0. {
            Self::WHOLE
        } else {
            Self::new(Self::log_at(self.lo).lo, Self::log_at(self.hi).hi)
        }
    }
    fn log1p(self) -> Self {
        (Self::ONE + self).log()
    }
    fn pow(self, p: Self) -> Self {
        if p.lo == p.hi && p.lo == p.lo as i32 as f64 {
            self.powi(p.lo as i32)
        } else if self.lo > 0. {
            (self.log() * p).exp()
        } else {
            Self::WHOLE
        }
    }
    fn powi(self, n: i32) -> Self {
        let mut v = if n < 0 { self.recip() } else { self };
        let mut n = n.unsigned_abs();
        let mut y = Self::ONE;
        while n > 0 {
            if n & 1 != 0 {
                y *= v;
            }
            n >>= 1;
            v *= v;
        }
        y
    }
    // No trigonometric term in the supported neutral EOS.
    fn sin(self) -> Self {
        Self::new(-1., 1.)
    }
    fn cos(self) -> Self {
        Self::new(-1., 1.)
    }
    fn sinh(self) -> Self {
        (self.exp() - (-self).exp()) / Self::point(2.)
    }
    fn cosh(self) -> Self {
        (self.exp() + (-self).exp()) / Self::point(2.)
    }
    fn abs(self) -> Self {
        if self.lo >= 0. {
            self
        } else if self.hi <= 0. {
            -self
        } else {
            Self::new(0., self.hi.max(-self.lo))
        }
    }
    fn select_less(
        left: Self,
        right: Self,
        yes: impl FnOnce() -> Self,
        no: impl FnOnce() -> Self,
    ) -> Self {
        if left.hi < right.lo {
            yes()
        } else if left.lo >= right.hi {
            no()
        } else {
            yes().hull(no())
        }
    }
}

#[test]
fn binary_log_constant_brackets_atanh_series() {
    // In units of 2^-90, round each of 20 positive terms down and up
    // using exact integer division. Bound the remainder by twice term 21.
    let term = |k: u32| (2_u128 << 90) / ((k as u128) * 3_u128.pow(k));
    let lo = (1..40).step_by(2).map(term).sum::<u128>();
    let hi = lo + 20 + 2 * (term(41) + 1);
    let scaled = |x: f64| (x * ((1_u128 << 90) as f64)) as u128;
    assert!(scaled(Interval::LOG_TWO.lo) <= lo && hi <= scaled(Interval::LOG_TWO.hi));
}
