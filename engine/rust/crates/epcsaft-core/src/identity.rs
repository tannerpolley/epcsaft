use crate::Failure;

pub fn bitwise_equal(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
}

// A finite magnitude is below 2^1024. Products in units of 2^-2148
// therefore need 4196 bits, plus the carry from at most usize::MAX terms.
const LIMBS: usize = (4196 + usize::BITS as usize).div_ceil(64);
fn decode(x: f64) -> (u128, usize) {
    let bits = x.to_bits();
    let exp = ((bits >> 52) & 2047) as usize;
    let fraction = bits & ((1 << 52) - 1);
    let hidden = u64::from(exp != 0) << 52;
    ((fraction | hidden).into(), exp.saturating_sub(1))
}
fn add_word(sum: &mut [u64], mut word: u64) {
    for limb in sum {
        let (value, carry) = limb.overflowing_add(word);
        *limb = value;
        if !carry {
            return;
        }
        word = 1;
    }
    debug_assert_eq!(word, 0);
}
pub fn exact_zero_dot(a: &[f64], b: &[f64]) -> Result<bool, Failure> {
    if a.len() != b.len() {
        return Err(Failure::Shape("dot product lengths differ"));
    }
    let mut positive = [0; LIMBS];
    let mut negative = [0; LIMBS];
    for (&x, &y) in a.iter().zip(b) {
        if !x.is_finite() || !y.is_finite() {
            return Err(Failure::Arithmetic("nonfinite dot product operand"));
        }
        let sum = if x.is_sign_negative() == y.is_sign_negative() {
            &mut positive
        } else {
            &mut negative
        };
        let (m, e) = decode(x);
        let (n, f) = decode(y);
        let product = m * n;
        let offset = (e + f) / 64;
        let shift = (e + f) % 64;
        for (i, word) in [product as u64, (product >> 64) as u64]
            .into_iter()
            .enumerate()
        {
            add_word(&mut sum[offset + i..], word << shift);
            if shift != 0 {
                add_word(&mut sum[offset + i + 1..], word >> (64 - shift))
            }
        }
    }
    Ok(positive == negative)
}
