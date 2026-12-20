//! Truncated univariate series with factorial-normalized coefficients.

use crate::implicit::{Lanes, sealed};
use crate::scalar::Convolution;
use crate::{Base, Scalar};
use core::ops::Div;

/// `K` includes the constant term. The highest derivative order is `K - 1`.
///
/// ```compile_fail
/// use epcsaft_core::Taylor;
/// const BAD: Taylor<f64, 7> = Taylor::from_coefficients([0.0; 7]);
/// ```
#[derive(Clone, Copy, Debug)]
pub struct Taylor<B: Base, const K: usize> {
    coeff: [B; K],
}

impl<B: Base, const K: usize> Taylor<B, K> {
    pub const fn from_coefficients(coeff: [B; K]) -> Self {
        const {
            assert!(K >= 2 && K <= 6);
        }
        Self { coeff }
    }

    pub fn coefficients(&self) -> &[B; K] {
        &self.coeff
    }

    pub fn seed(center: B, slope: B) -> Self {
        let mut value = Self::constant(center);
        value.coeff[1] = slope;
        value
    }

    pub fn derivative(self, j: usize) -> B {
        let coefficient = self.coeff[j];
        coefficient * B::from_f64((1..=j).product::<usize>() as f64)
    }
}

impl<B: Base, const K: usize> sealed::Sealed for Taylor<B, K> {}

impl<B: Base, const K: usize> Lanes for Taylor<B, K> {
    const COUNT: usize = K;
    const DEGREE: usize = K - 1;

    fn degree(index: usize) -> usize {
        index
    }

    fn get(&self, index: usize) -> B {
        self.coeff[index]
    }

    fn set(&mut self, index: usize, value: B) {
        self.coeff[index] = value;
    }
}

impl<B: Base, const K: usize> Convolution for Taylor<B, K> {
    fn product(self, rhs: Self, increment: bool) -> Self {
        let mut product = Self::ZERO;
        if !increment {
            product.coeff[0] = self.coeff[0] * rhs.coeff[0];
        }
        // Each series has at most five nonconstant coefficients. Constant
        // degrees let the compiler remove the triangular loop bounds and
        // vectorize independent coefficients without reassociating sums.
        let mut coefficient = |s: usize| {
            if s < K {
                let mut sum = B::ZERO;
                for u in 0..s {
                    sum += self.coeff[u] * rhs.coeff[s - u];
                }
                if !increment {
                    sum += self.coeff[s] * rhs.coeff[0];
                }
                product.coeff[s] = sum;
            }
        };
        coefficient(1);
        coefficient(2);
        coefficient(3);
        coefficient(4);
        coefficient(5);
        product
    }
}

impl<B: Base, const K: usize> Div for Taylor<B, K> {
    type Output = Self;

    fn div(self, rhs: Self) -> Self {
        let mut q = Self::constant(self.center() / rhs.center());
        for s in 1..K {
            let mut sum = B::ZERO;
            for u in 1..=s {
                sum += rhs.coeff[u] * q.coeff[s - u];
            }
            q.coeff[s] = (self.coeff[s] - sum) / rhs.center();
        }
        q
    }
}
