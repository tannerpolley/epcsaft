use epcsaft_core::{Base, Failure, Scalar, WiderFloat as W, linear_error::*};
const H: u64 = 1 << 63;

fn read(field: &str) -> W {
    match field {
        "+inf" => W::INFINITY,
        "-inf" => -W::INFINITY,
        "nan" => W::from_f64(f64::NAN),
        "." => W::ZERO,
        _ => {
            let (e, m) = field[1..].split_once(':').unwrap();
            W::from_parts(
                field.starts_with('-'),
                e.parse().unwrap(),
                u64::from_str_radix(m, 16).unwrap(),
            )
            .unwrap()
        }
    }
}
fn accepts(x: W, left: &str, right: &str) -> bool {
    [left, right].iter().any(|s| read(s).parts() == x.parts())
}

#[test]
fn directed_reference_intervals() {
    let mut count = 0;
    let mut failures = Vec::new();
    for line in include_str!("data/wider.tsv")
        .lines()
        .filter(|s| !s.starts_with('#'))
    {
        let fields: Vec<_> = line.split('\t').collect();
        let &[op, a, b, c, _, _, left, right] = fields.as_slice() else {
            panic!("{line}")
        };
        let (a, b, c) = (read(a), read(b), read(c));
        let value = match op {
            "res" => product_residual(a, b, c),
            _ => Ok(match op {
                "add" => a + b,
                "sub" => a - b,
                "mul" => a * b,
                "div" => a / b,
                "sqrt" => a.sqrt(),
                "exp" => a.exp(),
                "expm1" => a.expm1(),
                "log" => a.log(),
                "log1p" => a.log1p(),
                "pow" => a.pow(b),
                "sin" => a.sin(),
                "cos" => a.cos(),
                "sinh" => a.sinh(),
                "cosh" => a.cosh(),
                _ => panic!("{op}"),
            }),
        };
        let passed = if left == "range" {
            value
                == Err(Failure::Arithmetic(
                    "product residual outside wider scalar range",
                ))
        } else {
            value.as_ref().is_ok_and(|&x| accepts(x, left, right))
        };
        if !passed {
            failures.push(format!("{line} => {value:?}"));
        }
        count += 1;
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    assert_eq!(count, 404);
    assert!(!accepts(
        W::ONE + W::EPSILON,
        "+0:8000000000000000",
        "+0:8000000000000000"
    ));
}

#[test]
fn representation_and_single_round_export() {
    for (e, m) in [(-16383, H), (-16381, 0), (0, H - 1), (16384, 0), (16384, 1)] {
        assert!(W::from_parts(false, e, m).is_err());
    }
    for x in [
        0.0,
        -0.0,
        1.0,
        -1.0,
        f64::from_bits(1),
        f64::from_bits((1 << 52) - 1),
        f64::MIN_POSITIVE,
        f64::MAX,
        -f64::MAX,
    ] {
        assert_eq!(W::from_f64(x).checked_f64().unwrap().to_bits(), x.to_bits());
    }
    let half = W::ONE.scalbn(-53);
    assert_eq!((W::ONE + half).checked_f64(), Ok(1.0));
    assert_eq!(
        (W::ONE + half + W::EPSILON).checked_f64(),
        Ok(1.0 + f64::EPSILON)
    );
    assert_eq!(
        (W::ONE + half + half + half).checked_f64(),
        Ok(1.0 + 2.0 * f64::EPSILON)
    );
    assert_eq!(
        W::from_f64(3.0).scalbn(-1075).checked_f64(),
        Ok(f64::from_bits(2))
    );
    for x in [
        W::ONE.scalbn(-1075),
        W::ONE.scalbn(1200),
        W::INFINITY,
        W::from_f64(f64::NAN),
        W::from_f64(f64::MAX) + W::ONE.scalbn(970),
    ] {
        assert!(x.checked_f64().is_err());
    }
    assert_eq!(W::ONE.scalbn(i32::MAX), W::INFINITY);
    assert_eq!((-W::ONE).scalbn(i32::MIN).parts(), (-W::ZERO).parts());
    assert_eq!((W::ONE + W::EPSILON) - W::ONE, W::EPSILON);
    assert_eq!(W::from_f64(2.0).powi(1200).parts(), (false, 1200, H));
    assert_eq!((-W::ONE).powi(i32::MIN), W::ONE);
    assert_eq!(-W::ZERO, W::ZERO);
    assert!((-W::ZERO).is_sign_negative());
    assert_eq!(W::from_f64(f64::NAN).partial_cmp(&W::ZERO), None);
    assert!(W::from_parts(true, -16382, 1).unwrap() < -W::ZERO);
}

fn linear_cases<B: Base>() {
    let (z, u, e) = (B::ZERO, B::ONE, B::EPSILON);
    let two = u + u;
    assert_eq!(backward_error(z, z, z, z), z);
    assert_eq!(backward_error(u, z, u, z), B::INFINITY);
    assert_eq!(backward_error(two, two, two, two), u / (two + u));
    assert_eq!(product_residual(u + e, u - e, u), Ok(-(e * e)));
    let mut out = [z; 2];
    compensated_defect(
        &[u + e, z, z, z, u, -u],
        &[u - e, u, u],
        &[u, e / two],
        &mut out,
    )
    .unwrap();
    assert_eq!(out, [e * e, e / two]);
    canonical_row_floor(&[-two, u, z, z], &[u, two], &[z, two], &[z, e], &mut out).unwrap();
    assert_eq!(out, [two * e / (u - two * e) * (two + two), e + two * e]);
    assert!(matches!(
        compensated_defect(&[u], &[u], &[u], &mut out),
        Err(Failure::Shape(_))
    ));
    assert!(matches!(
        canonical_row_floor(&[u], &[u], &[u, u], &[u, u], &mut out),
        Err(Failure::Shape(_))
    ));
    assert!(matches!(
        compensated_defect(&[B::INFINITY], &[u], &[u], &mut out[..1]),
        Err(Failure::Arithmetic(_))
    ));
}
#[test]
fn linear_error_in_each_base() {
    linear_cases::<f64>();
    linear_cases::<W>();
}

// Audit the actual reduction digits without publishing private constants.
// The certificate uses fixed-point integers in units of 2^-16960, one
// full limb beyond the last digit of the range reduction table.
const FRACTION: usize = 265;
type Integer = Vec<u64>;
fn digits(name: &str) -> Integer {
    let source = include_str!("../src/wider/elementary.rs");
    let definition = source.split_once(&format!("const {name}:")).unwrap().1;
    let definition = definition
        .split_once('=')
        .unwrap()
        .1
        .split_once(';')
        .unwrap()
        .0;
    definition
        .split("0x")
        .skip(1)
        .map(|s| {
            let end = s.find(|c: char| !c.is_ascii_hexdigit()).unwrap();
            u64::from_str_radix(&s[..end], 16).unwrap()
        })
        .collect()
}
fn power(n: usize) -> Integer {
    let mut x = vec![0; n / 64 + 1];
    x[n / 64] = 1 << (n % 64);
    x
}
fn adjust(a: &mut [u64], b: &[u64], subtract: bool) {
    let mut carry = false;
    for (i, x) in a.iter_mut().enumerate() {
        let y = b.get(i).copied().unwrap_or(0);
        (*x, carry) = if subtract {
            x.borrowing_sub(y, carry)
        } else {
            x.carrying_add(y, carry)
        };
    }
    assert!(!carry);
}
fn divide(a: &mut [u64], d: u64) {
    let mut r = 0u128;
    for x in a.iter_mut().rev() {
        r = (r << 64) + *x as u128;
        *x = (r / d as u128) as u64;
        r %= d as u128;
    }
}
fn times(a: &[u64], b: &[u64]) -> Integer {
    let mut product = vec![0; a.len() + b.len()];
    for (i, &x) in a.iter().enumerate() {
        let mut r = 0;
        for (j, &y) in b.iter().enumerate() {
            r += x as u128 * y as u128 + product[i + j] as u128;
            product[i + j] = r as u64;
            r >>= 64;
        }
        product[i + b.len()] = r as u64;
    }
    product
}
fn less(a: &[u64], b: &[u64]) -> bool {
    let normalize = |x: &[u64]| x.iter().rposition(|&i| i != 0).map_or(0, |i| i + 1);
    let (m, n) = (normalize(a), normalize(b));
    m < n || (m == n && a[..m].iter().rev().cmp(b[..n].iter().rev()).is_lt())
}

// atan(1/d) alternates, atanh(1/d) is positive. Repeated division
// floors the exact powers. Dividing by the odd index then floors the
// exact term, so each error is < 1 unit. At the first zero power the
// remaining tail is < 1 unit (alternating), or < 2 (geometric).
fn series(d: u64, alternating: bool) -> Integer {
    let mut term = power(64 * FRACTION);
    divide(&mut term, d);
    let mut sum = vec![0; term.len()];
    for j in 0..64 * FRACTION {
        if term.iter().all(|&x| x == 0) {
            return sum;
        }
        let mut part = term.clone();
        divide(&mut part, 2 * j as u64 + 1);
        adjust(&mut sum, &part, alternating && j % 2 == 1);
        divide(&mut term, d * d);
    }
    panic!("series failed to reach the certified tail");
}

fn bounds(x: &[u64]) -> (Integer, Integer) {
    // Even the larger coefficient sum, 16 + 4, times the maximum
    // number of term errors and both tails is below 2^19 units.
    let (mut lo, mut hi) = (x.to_vec(), x.to_vec());
    adjust(&mut lo, &[1 << 19], true);
    adjust(&mut hi, &[1 << 19], false);
    (lo, hi)
}

fn certify_nearest(name: &str, numerator: &[u64], denominator: &[u64]) {
    let m = digits(name);
    assert_eq!(m.len(), 3);
    let mut lower = times(&m, &[2]);
    let mut upper = lower.clone();
    adjust(&mut lower, &[1], true);
    adjust(&mut upper, &[1], false);
    let twice = times(numerator, &[2]);
    assert!(
        less(&times(&lower, denominator), &twice),
        "{name} below rounding cell"
    );
    assert!(
        less(&twice, &times(&upper, denominator)),
        "{name} above rounding cell"
    );
}

#[test]
fn exp2_grid_rounds_to_nearest() {
    // Compare (2m ± 1)^64 with 2^(192*64 + j) in exact integers.
    let grid = digits("EXP2");
    assert_eq!(grid.len(), 3 * 64);
    for (j, m) in grid.chunks_exact(3).enumerate() {
        let exact = power(192 * 64 + j);
        for lower in [true, false] {
            let mut edge = times(m, &[2]);
            adjust(&mut edge, &[1], lower);
            for _ in 0..6 {
                edge = times(&edge, &edge);
            }
            assert!(
                if lower {
                    less(&edge, &exact)
                } else {
                    less(&exact, &edge)
                },
                "cell {j}"
            );
        }
    }
}

#[test]
fn reduction_constant_intervals() {
    let unit = power(64 * FRACTION);
    let mut pi = times(&series(5, true), &[16]);
    adjust(&mut pi, &times(&series(239, true), &[4]), true);
    let (lo, hi) = bounds(&pi);
    let table = digits("TWO_OVER_PI");
    assert_eq!(table.len(), 264);
    let mut next = table.clone();
    adjust(&mut next, &[1], false);
    let target = power(64 * FRACTION + 16897);
    assert!(less(&times(&table, &hi), &target));
    assert!(less(&target, &times(&next, &lo)));
    for endpoint in [lo, hi] {
        certify_nearest("HALF_PI", &times(&endpoint, &power(190)), &unit);
    }
    let (lo, hi) = bounds(&times(&series(3, false), &[2]));
    for endpoint in [lo, hi] {
        certify_nearest("LN_2", &times(&endpoint, &power(192)), &unit);
        certify_nearest("INV_LN_2", &times(&unit, &power(191)), &endpoint);
    }
}

// A convergent minimizes |q*x - p| up to the next denominator.
// Euclidean remainders are these distances in units of 2^-320.
// Keep 320 fractional bits of the lower endpoint. For q <= 2^65
// truncation costs < 2^-255, and the table width costs <= 2^-511.
// Proving all distances > 2^-199 thus exceeds even the worst required
// separation, 2^(16383 + 2 - 16896 + 193) = 2^-318.
fn convergents_separated(mut b: [u64; 6]) -> bool {
    const LIMIT: u128 = 1 << 65;
    let mut a = [0, 0, 0, 0, 0, 1];
    let (mut qa, mut qb) = (0u128, 1u128);
    let bits = |x: &[u64; 6]| {
        x.iter()
            .rposition(|&w| w != 0)
            .map_or(0, |i| 64 * i + 64 - x[i].leading_zeros() as usize)
    };
    while qb <= LIMIT {
        if bits(&b) <= 122 {
            return false;
        }
        while a.iter().rev().cmp(b.iter().rev()).is_ge() {
            let mut n = bits(&a) - bits(&b);
            if n > 66 {
                return true;
            }
            let shifted = |n: usize| -> [u64; 6] {
                let mut out = [0; 6];
                for (i, word) in out.iter_mut().enumerate().skip(n / 64) {
                    let j = i - n / 64;
                    *word = b[j] << (n % 64);
                    if j > 0 && !n.is_multiple_of(64) {
                        *word |= b[j - 1] >> (64 - n % 64);
                    }
                }
                out
            };
            let mut divisor = shifted(n);
            if divisor.iter().rev().cmp(a.iter().rev()).is_gt() {
                n -= 1;
                divisor = shifted(n);
            }
            if qb > ((LIMIT - qa) >> n) {
                return true;
            }
            qa += qb << n;
            adjust(&mut a, &divisor, true);
        }
        (a, b) = (b, a);
        (qa, qb) = (qb, qa);
    }
    true
}

#[test]
fn no_ambiguous_quadrants_or_short_remainders() {
    let mut table = digits("TWO_OVER_PI");
    table.push(0);
    table.push(0);
    for e in -1..=16383 {
        let cut = (16896 + 63 - e - 320) as usize;
        let mut b = [0; 6];
        for (i, w) in b[..5].iter_mut().enumerate() {
            let j = cut / 64 + i;
            *w = (((table[j + 1] as u128) << 64 | table[j] as u128) >> (cut % 64)) as u64;
        }
        assert!(convergents_separated(b), "uncertified exponent {e}");
    }
    assert!(!convergents_separated([0, 0, 0, 0, H, 0]));
}
