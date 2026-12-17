//! Labelled mixed derivatives in the algebra of square-zero directions.

use crate::implicit::{Lanes, sealed};
use crate::scalar::Convolution;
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

/// The state chart needs T and V columns of the Hessian, but no amount-amount
/// entries. Pack the first derivatives followed by (TT, VT, VV, n₁T, n₁V, …).
/// Keep each contraction in the same summation order as a two-label Jet.
#[derive(Clone, Copy, Debug)]
pub struct StateJet<B: Base, const N: usize>([B; N]);

impl<B: Base, const N: usize> StateJet<B, N> {
    pub const WIDTH: usize = N / 3;

    pub const fn from_lanes(lanes: [B; N]) -> Self {
        const {
            assert!(matches!(N, 9 | 12 | 15));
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

impl<B: Base, const N: usize> Convolution for StateJet<B, N> {
    #[inline(always)]
    fn product(self, rhs: Self, increment: bool) -> Self {
        let (a, b) = (self.0, rhs.0);
        let mut c = if increment {
            [B::ZERO; N]
        } else {
            a.map(|v| v * b[0])
        };
        for i in 1..=Self::WIDTH {
            c[i] += a[0] * b[i];
        }
        Self::pairs(|k, i, j| {
            c[k] += a[j + 1] * b[i + 1];
            c[k] += a[i + 1] * b[j + 1];
            c[k] += a[0] * b[k];
        });
        Self(c)
    }
}

impl<B: Base, const N: usize> Div for StateJet<B, N> {
    type Output = Self;
    #[inline(always)]
    fn div(self, rhs: Self) -> Self {
        let (a, b) = (self.0, rhs.0);
        let mut q = [B::ZERO; N];
        q[0] = a[0] / b[0];
        for i in 1..=Self::WIDTH {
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

    // Compare every packed column with its independently labelled contraction.
    // Distinct seeds exercise both repeated labels and off-diagonal terms.
    fn compare<const N: usize>() {
        fn expression<S: Scalar>(a: S, b: S) -> S {
            (a * b).log1p() / (a + b.sqrt())
        }
        let mut a = StateJet::<f64, N>::constant(0.75);
        let mut b = StateJet::<f64, N>::constant(2.);
        let width = StateJet::<f64, N>::WIDTH;
        for i in 1..=width {
            a.set(i, i as f64);
            b.set(i, -(i as f64).powi(2));
        }
        let packed = expression(a, b);
        let mut k = width + 1;
        for i in 1..=width {
            for j in 1..=i.min(2) {
                let project =
                    |v: StateJet<f64, N>| Jet::<f64, 4>::seed(v.center(), &[v.get(i), v.get(j)]);
                let pair = expression(project(a), project(b));
                assert_eq!(packed.get(i), pair.get(1));
                assert_eq!(packed.get(k), pair.mixed());
                k += 1;
            }
        }
    }

    #[test]
    fn packed_state_columns_match_labelled_jets() {
        compare::<9>();
        compare::<12>();
        compare::<15>();
    }
}
