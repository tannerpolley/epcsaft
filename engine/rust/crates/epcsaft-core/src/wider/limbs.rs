//! Little-endian integer operations shared by the fused residual and reduction.
use core::cmp::Ordering;

pub(super) fn top(a: &[u64]) -> Option<i32> {
    let i = a.iter().rposition(|&x| x != 0)?;
    Some((64 * i + 63) as i32 - a[i].leading_zeros() as i32)
}

/// Extract bits [start, start+64), zero extending on either side.
pub(super) fn window(a: &[u64], start: i32) -> u64 {
    let index = start.div_euclid(64);
    let shift = start.rem_euclid(64);
    let word = |i: i32| a.get(i as usize).copied().unwrap_or(0);
    let mut v = word(index) >> shift;
    if shift != 0 {
        v |= word(index + 1) << (64 - shift);
    }
    v
}

pub(super) fn below(a: &[u64], end: i32) -> bool {
    if end <= 0 {
        return false;
    }
    let n = (end / 64) as usize;
    a[..n.min(a.len())].iter().any(|&x| x != 0)
        || a.get(n).is_some_and(|&x| x & ((1 << (end % 64)) - 1) != 0)
}

pub(super) fn cmp(a: &[u64], b: &[u64]) -> Ordering {
    a.iter().rev().cmp(b.iter().rev())
}

/// Subtraction returns the low limbs even when an implicit high carry is borrowed.
pub(super) fn combine<const N: usize>(
    mut a: [u64; N],
    b: [u64; N],
    subtract: bool,
) -> ([u64; N], bool) {
    let mut carry = false;
    for (x, y) in a.iter_mut().zip(b) {
        (*x, carry) = if subtract {
            x.borrowing_sub(y, carry)
        } else {
            x.carrying_add(y, carry)
        };
    }
    (a, carry)
}

pub(super) fn shift<const N: usize>(a: &[u64], distance: i32) -> [u64; N] {
    let mut out = core::array::from_fn(|i| window(a, distance + 64 * i as i32));
    out[0] |= below(a, distance) as u64;
    out
}

pub(super) fn product(a: [u64; 3], b: [u64; 3]) -> [u64; 6] {
    let mut result = [0; 6];
    for (i, x) in a.into_iter().enumerate() {
        let mut carry = 0;
        for (j, y) in b.into_iter().enumerate() {
            let v = x as u128 * y as u128 + result[i + j] as u128 + carry;
            result[i + j] = v as u64;
            carry = v >> 64;
        }
        result[i + 3] = carry as u64;
    }
    result
}
