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
