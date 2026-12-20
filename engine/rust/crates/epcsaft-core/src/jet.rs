//! Labelled mixed derivatives in the algebra of square-zero directions.

use crate::implicit::{ChartKind, Lanes, sealed};
use crate::scalar::{Coefficients, Convolution};
use crate::{Base, Failure, Scalar};
use core::ops::{AddAssign, Div, SubAssign};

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
    const LABELS: usize = Self::order();

    fn degree(index: usize) -> usize {
        index.count_ones() as usize
    }

    fn get(&self, index: usize) -> B {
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
                lane.accumulate_product(self.lanes[u], rhs.lanes[s ^ u]);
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

/// One center followed by independent physical first derivatives. All
/// products of two directions vanish, including distinct directions.
///
/// ```compile_fail
/// use epcsaft_core::{Scalar, jet::FirstJet};
/// const BAD: FirstJet<f64, 12> = FirstJet::ZERO;
/// ```
#[derive(Clone, Copy, Debug)]
pub struct FirstJet<B: Base, const N: usize>([B; N]);

impl<B: Base, const N: usize> FirstJet<B, N> {
    pub const WIDTH: usize = N - 1;

    pub const fn from_lanes(lanes: [B; N]) -> Self {
        const { assert!(matches!(Self::WIDTH, 1..=7 | 10)) };
        Self(lanes)
    }

    pub fn lanes(&self) -> &[B; N] {
        &self.0
    }

    pub fn seed(value: B, axis: usize) -> Self {
        let mut result = Self::constant(value);
        result.0[Self::first_lane(axis)] = B::ONE;
        result
    }
}

impl<B: Base, const N: usize> sealed::Sealed for FirstJet<B, N> {}

impl<B: Base, const N: usize> Lanes for FirstJet<B, N> {
    const COUNT: usize = N;
    const DEGREE: usize = 1;
    const CHART: ChartKind = ChartKind::FirstChart;
    const AXES: usize = Self::WIDTH;

    fn degree(index: usize) -> usize {
        usize::from(index != 0)
    }
    fn get(&self, index: usize) -> B {
        self.0[index]
    }
    fn set(&mut self, index: usize, value: B) {
        self.0[index] = value;
    }
}

impl<B: Base, const N: usize> AddAssign<&Self> for FirstJet<B, N> {
    #[inline]
    fn add_assign(&mut self, rhs: &Self) {
        for (a, &b) in self.0.iter_mut().zip(&rhs.0) {
            *a += b;
        }
    }
}

impl<B: Base, const N: usize> SubAssign<&Self> for FirstJet<B, N> {
    #[inline]
    fn sub_assign(&mut self, rhs: &Self) {
        for (a, &b) in self.0.iter_mut().zip(&rhs.0) {
            *a -= b;
        }
    }
}

impl<B: Base, const N: usize> Convolution for FirstJet<B, N> {
    #[inline(always)]
    fn product(mut self, rhs: Self, increment: bool) -> Self {
        self.multiply(&rhs, increment);
        self
    }

    #[inline]
    fn product_assign(&mut self, rhs: &Self) {
        self.multiply(rhs, false);
    }

    #[inline]
    fn quotient_assign(&mut self, rhs: &Self) {
        self.0[0] /= rhs.0[0];
        for i in 1..N {
            let sum = B::ZERO + rhs.0[i] * self.0[0];
            self.0[i] = (self.0[i] - sum) / rhs.0[0];
        }
    }

    #[inline]
    fn compose_increment(mut self, h: Coefficients<B>, scale: B) -> Self {
        self.0[0] = h[0];
        for x in &mut self.0[1..] {
            // Scale the direction first, as in Jet's Horner step. Retain
            // the initial zero addition for the sign of a zero derivative.
            let dx = if scale == B::ONE { *x } else { *x / scale };
            *x = B::ZERO + h[1] * dx;
        }
        self
    }
}

impl<B: Base, const N: usize> Div for FirstJet<B, N> {
    type Output = Self;

    #[inline]
    fn div(mut self, rhs: Self) -> Self {
        self.quotient_assign(&rhs);
        self
    }
}

impl<B: Base, const N: usize> FirstJet<B, N> {
    #[inline]
    fn multiply(&mut self, rhs: &Self, increment: bool) {
        let (a, b) = (&mut self.0, &rhs.0);
        let start = |x| if increment { B::ZERO } else { x * b[0] };
        for i in 1..N {
            a[i] = start(a[i]) + a[0] * b[i];
        }
        a[0] = start(a[0]);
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
        6 => 2,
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
        let mut result = Self::constant(value);
        result.0[Self::first_lane(axis)] = B::ONE;
        result
    }

    fn row_start(i: usize) -> usize {
        if Self::PARTIAL && i > 0 {
            Self::WIDTH + 2 * i
        } else {
            Self::WIDTH + 1 + i * (i + 1) / 2
        }
    }

    #[inline(always)]
    pub fn pairs(mut visit: impl FnMut(usize, usize, usize)) {
        if !Self::PARTIAL {
            // Expose the static row lengths to the vectorizer.
            let mut row = |i: usize| {
                if i < Self::WIDTH {
                    let start = Self::row_start(i);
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
        visit(Self::row_start(0), 0, 0);
        for i in 1..Self::WIDTH {
            visit(Self::row_start(i), i, 0);
            visit(Self::row_start(i) + 1, i, 1);
        }
    }
}

impl<B: Base, const N: usize> sealed::Sealed for StateJet<B, N> {}

impl<B: Base, const N: usize> Lanes for StateJet<B, N> {
    const COUNT: usize = N;
    const DEGREE: usize = 2;
    const CHART: ChartKind = if Self::PARTIAL {
        ChartKind::PartialStateChart
    } else {
        ChartKind::FullStateChart
    };
    const AXES: usize = Self::WIDTH;

    fn pair_lane(i: usize, j: usize) -> Option<usize> {
        let (row, col) = (i.max(j), i.min(j));
        (row < Self::WIDTH && (!Self::PARTIAL || col < 2)).then(|| Self::row_start(row) + col)
    }

    #[inline(always)]
    fn pairs(visit: impl FnMut(usize, usize, usize)) {
        Self::pairs(visit);
    }

    fn degree(index: usize) -> usize {
        usize::from(index != 0) + usize::from(index > Self::WIDTH)
    }
    fn get(&self, index: usize) -> B {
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

    #[inline]
    fn product_assign(&mut self, rhs: &Self) {
        *self = self.multiply(rhs, false);
    }

    #[inline]
    fn quotient_assign(&mut self, rhs: &Self) {
        *self = self.quotient(rhs);
    }

    #[inline]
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
    #[inline(always)]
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

    #[test]
    fn sparse_wider_products_keep_zero_signs_and_nonfinite_terms() {
        use crate::WiderFloat as W;
        let z = W::ZERO;
        let inf = W::INFINITY;
        let nan = W::from_f64(f64::NAN);
        let a = Jet::from_lanes([W::ONE, -z, z, -z]);
        for b in [W::ONE, -W::ONE, z, -z, inf, nan] {
            for d in [z, -z, inf, nan] {
                let rhs = Jet::from_lanes([b, d, -z, d]);
                let [x, y, u, v] = *a.lanes();
                let expected = [
                    x * b,
                    y * b + x * d,
                    u * b + x * -z,
                    v * b + u * d + y * -z + x * d,
                ];
                assert_eq!((a * rhs).lanes().map(W::parts), expected.map(W::parts));
            }
        }
        // Formal increments omit the entire right-center term.
        assert_eq!(
            Jet::from_lanes([inf, W::ONE])
                .product(Jet::from_lanes([z, W::ONE]), true)
                .lanes()
                .map(W::parts),
            [z.parts(), inf.parts()]
        );
    }

    fn first_columns<B: Base, const N: usize, T: Eq + core::fmt::Debug>(bits: fn(B) -> T) {
        fn expressions<S: Scalar>(a: S, b: S) -> [S; 16] {
            let flat = a - S::constant(a.center());
            [
                a + b,
                a - b,
                -a,
                a * b,
                a / b,
                a / (b * S::from_f64(1e-150)),
                a.exp(),
                a.expm1(),
                a.log(),
                a.log1p(),
                a.sqrt(),
                a.powi(-3),
                a.pow(S::from_f64(1.25)),
                a.sin(),
                a.cos(),
                flat * flat,
            ]
        }
        let a = FirstJet::<B, N>::from_lanes(core::array::from_fn(|i| {
            B::from_f64(i as f64 + 2.25) / B::from_f64(3.)
        }));
        let b = FirstJet::from_lanes(core::array::from_fn(|i| {
            B::from_f64(1.125 - i as f64) / B::from_f64(7.)
        }));
        assert_eq!(FirstJet::<B, N>::CHART, ChartKind::FirstChart);
        assert_eq!(FirstJet::<B, N>::AXES, N - 1);
        assert_eq!(FirstJet::<B, N>::pair_lane(0, 0), None);
        for (x, y) in [
            (a, b),
            (FirstJet::constant(a.center()), b),
            (a, FirstJet::ONE),
        ] {
            let packed = expressions(x, y);
            let mut product = x;
            product *= y;
            assert_eq!(product.lanes().map(bits), packed[3].lanes().map(bits));
            let mut quotient = x;
            quotient /= y;
            assert_eq!(quotient.lanes().map(bits), packed[4].lanes().map(bits));
            let mut sum = x;
            sum += &y;
            assert_eq!(sum.lanes(), packed[0].lanes());
            let mut diff = x;
            diff -= &y;
            assert_eq!(diff.lanes(), packed[1].lanes());
            for i in 1..N {
                let project = |v: FirstJet<B, N>| Jet::from_lanes([v.center(), v.get(i)]);
                for (v, reference) in packed.iter().zip(expressions(project(x), project(y))) {
                    assert_eq!(
                        project(*v).lanes().map(bits),
                        reference.lanes().map(bits),
                        "N={N}, lane {i}"
                    );
                }
            }
        }
        for i in 0..N - 1 {
            let seed = FirstJet::<B, N>::seed(a.center(), i);
            assert_eq!(seed.get(i + 1), B::ONE);
            assert_eq!(
                seed.lanes()[1..].iter().filter(|&&v| v != B::ZERO).count(),
                1
            );
        }
    }

    #[test]
    fn first_charts_match_independent_labelled_sweeps() {
        fn charts<B: Base, T: Eq + core::fmt::Debug>(bits: fn(B) -> T) {
            first_columns::<B, 2, _>(bits);
            first_columns::<B, 3, _>(bits);
            first_columns::<B, 4, _>(bits);
            first_columns::<B, 5, _>(bits);
            first_columns::<B, 6, _>(bits);
            first_columns::<B, 7, _>(bits);
            first_columns::<B, 8, _>(bits);
            first_columns::<B, 11, _>(bits);
        }
        charts(f64::to_bits);
        charts(crate::WiderFloat::parts);
    }

    // Walk the chart independently of pairs(), including both copies of a
    // repeated label and a nonzero input Hessian.
    fn compare<B: Base, const N: usize>() {
        fn expressions<S: Scalar>(a: S, b: S) -> [S; 7] {
            let mut sum = a;
            sum += b;
            let product = sum * b;
            sum -= product;
            let mut in_place = a;
            in_place *= b;
            let mut quotient = a;
            quotient /= b;
            [
                a.log(),
                b.sqrt(),
                (a * b).log1p() / (a + b.sqrt()),
                sum,
                a / b,
                in_place,
                quotient,
            ]
        }
        let width = StateJet::<B, N>::WIDTH;
        let partial = matches!(N, 9 | 12 | 15);
        let kind = if partial {
            ChartKind::PartialStateChart
        } else {
            ChartKind::FullStateChart
        };
        assert_eq!(StateJet::<B, N>::CHART, kind);
        assert_eq!(StateJet::<B, N>::AXES, width);
        let mut lanes = Vec::new();
        <StateJet<B, N> as Lanes>::pairs(|k, i, j| lanes.push((k, i, j)));
        assert_eq!(lanes.len(), N - width - 1);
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
                assert_eq!(StateJet::<B, N>::first_lane(i - 1), i);
                for j in 1..=i {
                    let lane = StateJet::<B, N>::pair_lane(i - 1, j - 1);
                    assert_eq!(lane, StateJet::<B, N>::pair_lane(j - 1, i - 1));
                    if partial && j > 2 {
                        assert_eq!(lane, None);
                        continue;
                    }
                    assert_eq!(lane, Some(k));
                    assert_eq!(lanes[k - width - 1], (k, i - 1, j - 1));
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
            compare::<B, 6>();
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
