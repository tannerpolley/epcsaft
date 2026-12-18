//! Labelled mixed derivatives in the algebra of square-zero directions.

use crate::implicit::{Lanes, sealed};
use crate::scalar::{Coefficients, Convolution};
use crate::{Base, Failure, Scalar};
use core::ops::Div;

/// Lane `s` holds the derivative for the subset of labels in that bit mask.
/// Repeated directions still have distinct labels.
///
/// ```compile_fail
/// use epcsaft_core::{Jet, Scalar};
/// const BAD: Jet<f64, 3> = Jet::ZERO;
/// ```
#[derive(Clone, Copy, Debug)]
pub struct Jet<B: Base, const N: usize> {
    lanes: [B; N],
}

impl<B: Base, const N: usize> Jet<B, N> {
    pub const fn from_lanes(lanes: [B; N]) -> Self {
        const {
            assert!(matches!(N, 2 | 4 | 8 | 16 | 32));
        }
        Self { lanes }
    }

    pub fn lanes(&self) -> &[B; N] {
        &self.lanes
    }

    pub const fn order() -> usize {
        N.trailing_zeros() as usize
    }

    /// Panics if the number of directions differs from the order.
    pub fn seed(center: B, directions: &[B]) -> Self {
        Self::try_seed(center, directions).expect("one direction per jet label")
    }

    pub fn try_seed(center: B, directions: &[B]) -> Result<Self, Failure> {
        if directions.len() != Self::order() {
            return Err(Failure::Shape("one direction per jet label"));
        }
        let mut value = Self::constant(center);
        for (bit, &direction) in directions.iter().enumerate() {
            value.lanes[1 << bit] = direction;
        }
        Ok(value)
    }

    pub fn mixed(self) -> B {
        self.lanes[N - 1]
    }
}

impl<B: Base, const N: usize> sealed::Sealed for Jet<B, N> {}

impl<B: Base, const N: usize> Lanes for Jet<B, N> {
    const COUNT: usize = N;
    const DEGREE: usize = Self::order();

    fn degree(index: usize) -> usize {
        index.count_ones() as usize
    }

    fn get(self, index: usize) -> B {
        self.lanes[index]
    }

    fn set(&mut self, index: usize, value: B) {
        self.lanes[index] = value;
    }
}

impl<B: Base, const N: usize> Convolution for Jet<B, N> {
    fn product(self, rhs: Self, increment: bool) -> Self {
        let mut product = Self::ZERO;
        // Enumerate the nonempty right subsets in the same order as
        // the descending left masks. The first term is absent for a
        // formal increment, even when the left coefficient is infinite.
        for (s, lane) in product.lanes.iter_mut().enumerate() {
            if !increment {
                *lane = self.lanes[s] * rhs.lanes[0];
            }
            let mut u = s;
            while u != 0 {
                u = (u - 1) & s;
                *lane += self.lanes[u] * rhs.lanes[s ^ u];
            }
        }
        product
    }
}

impl<B: Base, const N: usize> Div for Jet<B, N> {
    type Output = Self;

    fn div(self, rhs: Self) -> Self {
        let mut q = Self::constant(self.center() / rhs.center());
        for s in 1..N {
            let mut sum = B::ZERO;
            let mut u = s;
            while u != 0 {
                sum += rhs.lanes[u] * q.lanes[s ^ u];
                u = (u - 1) & s;
            }
            q.lanes[s] = (self.lanes[s] - sum) / rhs.center();
        }
        q
    }
}

/// Pack the center, first derivatives and lower triangle in row order.
/// The partial state chart (9, 12 or 15 lanes) retains just the T and V
/// columns of the triangle. Full charts use (width + 1)(width + 2)/2 lanes.
/// Keep each contraction in the same summation order as a two-label Jet.
#[derive(Clone, Copy, Debug)]
pub struct StateJet<B: Base, const N: usize>([B; N]);

impl<B: Base, const N: usize> StateJet<B, N> {
    const PARTIAL: bool = matches!(N, 9 | 12 | 15);
    pub const WIDTH: usize = match N {
        9 | 12 | 15 => N / 3,
        10 => 3,
        21 => 5,
        28 => 6,
        36 => 7,
        66 => 10,
        _ => panic!("unsupported state jet layout"),
    };

    pub const fn from_lanes(lanes: [B; N]) -> Self {
        const {
            assert!(Self::PARTIAL || N == (Self::WIDTH + 1) * (Self::WIDTH + 2) / 2);
        }
        Self(lanes)
    }

    pub fn lanes(&self) -> &[B; N] {
        &self.0
    }

    pub fn seed(value: B, axis: usize) -> Self {
        assert!(axis < Self::WIDTH);
        let mut result = Self::constant(value);
        result.0[axis + 1] = B::ONE;
        result
    }

    #[inline(always)]
    pub fn pairs(mut visit: impl FnMut(usize, usize, usize)) {
        if !Self::PARTIAL {
            // Expose the static row lengths to the vectorizer.
            let mut row = |i: usize| {
                if i < Self::WIDTH {
                    let start = Self::WIDTH + 1 + i * (i + 1) / 2;
                    for j in 0..i + 1 {
                        visit(start + j, i, j);
                    }
                }
            };
            row(0);
            row(1);
            row(2);
            row(3);
            row(4);
            row(5);
            row(6);
            row(7);
            row(8);
            row(9);
            return;
        }
        visit(Self::WIDTH + 1, 0, 0);
        for i in 1..Self::WIDTH {
            visit(Self::WIDTH + 2 * i, i, 0);
            visit(Self::WIDTH + 2 * i + 1, i, 1);
        }
    }
}

impl<B: Base, const N: usize> sealed::Sealed for StateJet<B, N> {}

impl<B: Base, const N: usize> Lanes for StateJet<B, N> {
    const COUNT: usize = N;
    const DEGREE: usize = 2;

    fn degree(index: usize) -> usize {
        usize::from(index != 0) + usize::from(index > Self::WIDTH)
    }
    fn get(self, index: usize) -> B {
        self.0[index]
    }
    fn set(&mut self, index: usize, value: B) {
        self.0[index] = value;
    }
}

// Allow inlining for constant factors in products. Separate
// formal increments so the inner loop never multiplies by their zero center.
impl<B: Base, const N: usize> StateJet<B, N> {
    #[inline]
    fn full_product<const INCREMENT: bool>(&self, rhs: &Self) -> Self {
        self.multiply(rhs, INCREMENT)
    }
    #[inline(always)]
    fn stationary(a: &[B; N]) -> bool {
        a[1..=Self::WIDTH]
            .iter()
            .fold(true, |zero, &x| zero & (x == B::ZERO))
    }
    #[inline(always)]
    fn multiply(&self, rhs: &Self, increment: bool) -> Self {
        let (a, b) = (&self.0, &rhs.0);
        // If either first variation vanishes, the Hessian cross terms
        // vanish together, even when the second variation does not.
        if !Self::PARTIAL && !increment && (Self::stationary(a) || Self::stationary(b)) {
            let mut c = core::array::from_fn(|i| a[i] * b[0] + a[0] * b[i]);
            c[0] = a[0] * b[0];
            return Self(c);
        }
        let start = |k: usize| if increment { B::ZERO } else { a[k] * b[0] };
        let mut c = [B::ZERO; N];
        c[0] = start(0);
        for i in 1..Self::WIDTH + 1 {
            c[i] = start(i) + a[0] * b[i];
        }
        Self::pairs(|k, i, j| {
            c[k] = start(k) + a[j + 1] * b[i + 1] + a[i + 1] * b[j + 1] + a[0] * b[k];
        });
        Self(c)
    }
}

impl<B: Base, const N: usize> Convolution for StateJet<B, N> {
    #[inline(always)]
    fn product(self, rhs: Self, increment: bool) -> Self {
        if Self::PARTIAL {
            self.multiply(&rhs, increment)
        } else if increment {
            self.full_product::<true>(&rhs)
        } else {
            self.full_product::<false>(&rhs)
        }
    }

    fn compose_increment(mut self, h: Coefficients<B>, scale: B) -> Self {
        if scale != B::ONE {
            for lane in &mut self.0[1..] {
                *lane /= scale;
            }
        }
        // Expand the two Horner steps in labelled order. Each diagonal
        // receives both cross terms since h[2] already includes 1/2!.
        let x = &self.0;
        let mut out = [B::ZERO; N];
        out[0] = h[0];
        for i in 1..=Self::WIDTH {
            out[i] = h[1] * x[i];
        }
        Self::pairs(|k, i, j| {
            out[k] = (h[2] * x[j + 1]) * x[i + 1] + (h[2] * x[i + 1]) * x[j + 1] + h[1] * x[k];
        });
        Self(out)
    }
}

impl<B: Base, const N: usize> Div for StateJet<B, N> {
    type Output = Self;
    #[inline(always)]
    fn div(self, rhs: Self) -> Self {
        if Self::PARTIAL {
            self.quotient(&rhs)
        } else {
            self.full_div(&rhs)
        }
    }
}

impl<B: Base, const N: usize> StateJet<B, N> {
    #[inline(never)]
    fn full_div(&self, rhs: &Self) -> Self {
        self.quotient(rhs)
    }
    #[inline(always)]
    fn quotient(&self, rhs: &Self) -> Self {
        let (a, b) = (&self.0, &rhs.0);
        let mut q = [B::ZERO; N];
        q[0] = a[0] / b[0];
        for i in 1..Self::WIDTH + 1 {
            q[i] = (a[i] - (B::ZERO + b[i] * q[0])) / b[0];
        }
        Self::pairs(|k, i, j| {
            let sum = B::ZERO + b[k] * q[0] + b[j + 1] * q[i + 1] + b[i + 1] * q[j + 1];
            q[k] = (a[k] - sum) / b[0];
        });
        Self(q)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Walk the chart independently of pairs(), including both copies of a
    // repeated label and a nonzero input Hessian.
    fn compare<B: Base, const N: usize>() {
        fn expressions<S: Scalar>(a: S, b: S) -> [S; 5] {
            let mut sum = a;
            sum += b;
            let product = sum * b;
            sum -= product;
            [
                a.log(),
                b.sqrt(),
                (a * b).log1p() / (a + b.sqrt()),
                sum,
                a / b,
            ]
        }
        let width = StateJet::<B, N>::WIDTH;
        let varying = StateJet::<B, N>::from_lanes(core::array::from_fn(|i| {
            B::from_f64((i as f64 + 2.25) / 3.)
        }));
        let mut stationary = varying;
        stationary.0[1..=width].fill(B::ZERO);
        let small = StateJet::from_lanes(varying.0.map(|x| x * B::from_f64(1e-150)));
        for (a, b) in [
            (varying, stationary),
            (stationary, StateJet::constant(B::from_f64(2.))),
            (varying, small),
        ] {
            let packed = expressions(a, b);
            let mut k = width + 1;
            for i in 1..=width {
                let columns = if matches!(N, 9 | 12 | 15) {
                    i.min(2)
                } else {
                    i
                };
                for j in 1..=columns {
                    let project =
                        |v: StateJet<B, N>| Jet::from_lanes([v.0[0], v.0[i], v.0[j], v.0[k]]);
                    for (state, pair) in packed.iter().zip(expressions(project(a), project(b))) {
                        assert_eq!(project(*state).lanes(), pair.lanes(), "N={N}, ({i},{j})");
                    }
                    k += 1;
                }
            }
            assert_eq!(k, N);
        }
    }

    #[test]
    fn packed_state_columns_match_labelled_jets() {
        fn charts<B: Base>() {
            compare::<B, 9>();
            compare::<B, 10>();
            compare::<B, 12>();
            compare::<B, 15>();
            compare::<B, 21>();
            compare::<B, 28>();
            compare::<B, 36>();
            compare::<B, 66>();
        }
        charts::<f64>();
        charts::<crate::WiderFloat>();
    }
}
