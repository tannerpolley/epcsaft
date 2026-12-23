//! Ideal mechanical chart and fixed-source thermal correlations in SI molar units.
use crate::geometry::live;
use epcsaft_core::{
    Base, Failure, Scalar, implicit::Lanes, interval::Interval as I,
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};

#[derive(Debug, Clone, Copy)]
pub struct Anchor {
    pub t: f64,
    pub h: f64,
    pub s: f64,
}
#[derive(Debug, Clone)]
pub enum Form {
    Polynomial(Vec<f64>, Anchor),
    ScaledTemperatureEight([f64; 8], f64),
    DimensionlessSeven([f64; 7]),
    DimensionlessNine([f64; 9]),
    OscillatorSum(Vec<f64>, Anchor),
    ScaledPolynomial([f64; 7], Anchor),
    HyperbolicFive([f64; 5], Anchor),
}
#[derive(Debug, Clone)]
pub struct Correlation {
    pub form: Form,
    pub source_pressure: f64,
}
#[derive(Debug, Clone)]
pub struct Interval {
    pub lower: f64,
    pub upper: f64,
    pub lower_inclusive: bool,
    pub upper_inclusive: bool,
    pub correlation: Correlation,
}
#[derive(Debug, Clone, Copy)]
pub struct Thermal<S> {
    pub cp: S,
    pub h: S,
    pub s: S,
}

/// Convex ideal term h(t)=t(ln(t/s)-1), with h(0)=0 and h(s)=-s.
pub fn mechanical_range(t: I, s: I) -> I {
    if t.lower() < 0. || s.lower() <= 0. {
        return I::WHOLE;
    }
    let endpoint = |v: f64| {
        if v == 0. {
            I::ZERO
        } else {
            let x = I::point(v);
            x * ((x / s).log() - I::ONE)
        }
    };
    let mut range = endpoint(t.lower()).hull(endpoint(t.upper()));
    if let Some(min) = s.intersect(t) {
        range = range.hull(-min);
    }
    range
}

pub fn mechanical<S: Lanes>(n: &[S], v: S, rho0: S, clamp: bool) -> Result<S, Failure> {
    if [v, rho0]
        .iter()
        .any(|x| !x.is_finite() || x.center() <= S::Real::ZERO)
    {
        return Err(Failure::Domain("invalid ideal mechanical scale".into()));
    }
    let scale = v.log() + rho0.log();
    let mut sum = S::ZERO;
    let floor = S::from_f64(f64::MIN_POSITIVE);
    for &a in n {
        if !a.is_finite() || a.center() < S::Real::ZERO {
            return Err(Failure::Domain("invalid ideal amount".into()));
        }
        if a.center() == S::Real::ZERO {
            if live(a) {
                return Err(Failure::Unavailable {
                    order: S::DEGREE,
                    cause: "ideal insertion at zero amount".into(),
                });
            }
            continue;
        }
        let arg = if S::Real::ENCLOSURE && clamp {
            S::select_less(a, floor, || floor, || a)
        } else if clamp && a.center() < floor.center() {
            floor
        } else {
            a
        };
        sum += a * (arg.log() - scale - S::ONE);
    }
    Ok(sum)
}

impl Interval {
    fn contains(&self, t: f64) -> bool {
        (t > self.lower || self.lower_inclusive && t == self.lower)
            && (t < self.upper || self.upper_inclusive && t == self.upper)
    }
}
fn positive(v: f64) -> bool {
    v.is_finite() && v > 0.
}
fn invalid(message: &str) -> Failure {
    Failure::Declaration(message.into(), None)
}
fn validate(c: &Correlation) -> Result<Option<Anchor>, Failure> {
    use Form::*;
    if !positive(c.source_pressure) {
        return Err(invalid("invalid ideal source pressure"));
    }
    let (a, anchor): (&[f64], _) = match &c.form {
        Polynomial(a, r) | OscillatorSum(a, r) => (a, Some(*r)),
        ScaledPolynomial(a, r) => (a, Some(*r)),
        HyperbolicFive(a, r) => (a, Some(*r)),
        ScaledTemperatureEight(a, _) => (a, None),
        DimensionlessSeven(a) => (a, None),
        DimensionlessNine(a) => (a, None),
    };
    if a.is_empty() {
        return Err(invalid("missing ideal coefficients"));
    }
    if !a.iter().all(|v| v.is_finite()) {
        return Err(invalid("nonfinite ideal coefficient"));
    }
    match &c.form {
        OscillatorSum(a, _) => {
            if a.len() < 4 || !a.len().is_multiple_of(2) || a[0] <= 0. {
                return Err(invalid(
                    "expected positive source gas constant and complete oscillator pairs",
                ));
            }
            if a[3..].iter().step_by(2).any(|&v| v <= 0.) {
                return Err(invalid("nonpositive oscillator temperature"));
            }
        }
        ScaledPolynomial(a, _) if a[2] <= 0. => {
            return Err(invalid("nonpositive Wilhoit temperature scale"));
        }
        ScaledTemperatureEight(_, h) if !h.is_finite() => {
            return Err(invalid("missing Shomate formation enthalpy"));
        }
        _ => {}
    }
    if anchor.is_some_and(|r| !positive(r.t) || !r.h.is_finite() || !r.s.is_finite()) {
        return Err(invalid("invalid ideal thermal anchor"));
    }
    Ok(anchor)
}
pub fn validate_intervals(intervals: &[Interval]) -> Result<(), Failure> {
    if intervals.is_empty() {
        return Err(invalid("missing ideal intervals"));
    }
    let mut order = intervals.iter().collect::<Vec<_>>();
    for i in &order {
        if !positive(i.lower) || !positive(i.upper) || i.upper <= i.lower {
            return Err(invalid("invalid ideal interval"));
        }
        if validate(&i.correlation)?.is_some_and(|r| !i.contains(r.t)) {
            return Err(invalid("ideal anchor outside its correlation interval"));
        }
    }
    order.sort_by(|a, b| a.lower.total_cmp(&b.lower));
    if order
        .windows(2)
        .any(|w| w[0].upper != w[1].lower || w[0].upper_inclusive == w[1].lower_inclusive)
    {
        return Err(invalid("overlapping or gapped ideal intervals"));
    }
    Ok(())
}
pub fn interval(intervals: &[Interval], t: f64) -> Option<&Interval> {
    intervals.iter().find(|i| i.contains(t))
}

// Integral of the centered polynomial divided by T. Only the selected
// representation is evaluated, so inactive log and tail arguments stay finite.
fn entropy<S: Scalar>(a: &[f64], t: S, tr: f64) -> S {
    let c = S::from_f64;
    let dt = t - c(tr);
    let u = dt / c(tr);
    let negative = u.center() < S::Real::ZERO;
    let mag = if negative { -dt } else { dt };
    let log = if mag.center() + mag.center() < c(tr).center() {
        u.log1p()
    } else {
        t.log() - c(tr.ln())
    };
    let mut result = c(a[0]) * log;
    let digits = f64::MANTISSA_DIGITS as usize + 2;
    for (k, &coeff) in a.iter().enumerate().skip(1) {
        if coeff == 0. {
            continue;
        }
        let mut amplitude = c(coeff);
        for _ in 0..k {
            amplitude *= mag
        }
        let moment = if negative {
            let v = -u;
            let cross = c((-1. / k as f64).exp());
            let tail = if v.center() < cross.center() {
                let terms = (digits + (3. * ((k + 1) as f64).log2()).ceil() as usize) * (k + 1);
                let mut sum = S::ZERO;
                for j in (0..terms).rev() {
                    sum = c(1. / (k + j + 1) as f64) + v * sum
                }
                v * sum
            } else {
                let mut power = S::ONE;
                let mut tail = -log;
                for j in 1..=k {
                    power *= v;
                    tail -= power / c(j as f64)
                }
                tail / power
            };
            if k % 2 == 0 { -tail } else { tail }
        } else if u.center() < S::Real::ONE {
            let ratio = u / (S::ONE + u);
            let mut term = c(1. / (k + 1) as f64);
            let mut sum = term;
            for j in 0..digits {
                term *= ratio * c((j + 1) as f64) / c((k + j + 2) as f64);
                sum += term
            }
            sum * ratio
        } else {
            let inv = c(tr) / dt;
            let mut m = log;
            for j in 1..=k {
                m = c(1. / j as f64) - m * inv
            }
            m
        };
        result += amplitude * moment;
    }
    result
}
fn oscillator<S: Scalar>(v: &mut Thermal<S>, t: S, weight: f64, u: S, half: S, even: bool) {
    let q = (-u).exp();
    let den = if even { S::ONE + q } else { -(-u).expm1() };
    let ratio = u * (-half).exp() / den;
    let tail = u * q / den;
    let w = S::from_f64(weight);
    v.cp += w * ratio * ratio;
    v.h += w * t * tail;
    v.s += w * if even {
        tail + q.log1p()
    } else {
        tail - den.log()
    };
}
fn scaled<S: Scalar>(a: &[f64; 7], t: S, tr: f64) -> Thermal<S> {
    let c = S::from_f64;
    let b = a[2];
    let dc = a[1] - a[0];
    let coefficients = [1. - a[3], a[3] - a[4], a[4] - a[5], a[5] - a[6], a[6]];
    let y = t / (t + c(b));
    let complement = c(b) / (t + c(b));
    let mut powers = [S::ONE; 7];
    for j in 1..=6 {
        powers[j] = powers[j - 1] * y
    }
    // Positive tails for small y, then descend together without subtraction.
    let (mut l, mut h) = if y.center() + y.center() < S::Real::ONE {
        let (mut l, mut h) = (S::ZERO, S::ZERO);
        for n in (7..=100).rev() {
            let n = f64::from(n);
            l = c(1. / n) + y * l;
            h = c((n - 6.) / n) + y * h
        }
        (powers[6] * (c(1. / 6.) + y * l), powers[6] * y * h)
    } else {
        let mut direct = (t / c(b)).log1p();
        for (j, &p) in powers.iter().enumerate().take(6).skip(1) {
            direct -= p / c(j as f64)
        }
        (direct, powers[6] / complement - c(6.) * direct)
    };
    let mut v = Thermal {
        cp: c(a[0]),
        h: c(a[0]) * t,
        s: c(a[0]) * (t / c(tr)).log(),
    };
    for j in (2..=6).rev() {
        let coeff = dc * coefficients[j - 2];
        v.cp += c(coeff) * powers[j];
        v.h += c(coeff * b) * h;
        v.s += c(coeff) * l;
        h += l;
        l += powers[j - 1] / c((j - 1) as f64);
    }
    v
}
fn dimensionless<S: Scalar>(a: &[f64], t: S) -> Thermal<S> {
    let c = S::from_f64;
    let p = &a[a.len() - 7..];
    let t2 = t * t;
    let t3 = t2 * t;
    let t4 = t3 * t;
    let l = t.log();
    let mut cp = c(p[0]);
    let mut h = cp * t;
    let mut s = cp * l;
    if a.len() == 9 {
        cp = c(a[0]) / t2 + c(a[1]) / t + cp;
        h = -c(a[0]) / t + c(a[1]) * l + h;
        s = -c(a[0]) / (c(2.) * t2) - c(a[1]) / t + s
    }
    Thermal {
        cp: c(R) * (cp + c(p[1]) * t + c(p[2]) * t2 + c(p[3]) * t3 + c(p[4]) * t4),
        h: c(R)
            * (h + c(p[1]) * t2 / c(2.)
                + c(p[2]) * t3 / c(3.)
                + c(p[3]) * t4 / c(4.)
                + c(p[4]) * t4 * t / c(5.)
                + c(p[5])),
        s: c(R)
            * (s + c(p[1]) * t
                + c(p[2]) * t2 / c(2.)
                + c(p[3]) * t3 / c(3.)
                + c(p[4]) * t4 / c(4.)
                + c(p[6])),
    }
}
pub fn thermal<S: Scalar>(
    correlation: &Correlation,
    t: S,
    pressure: f64,
) -> Result<Thermal<S>, Failure> {
    use Form::*;
    validate(correlation)?;
    if !t.is_finite() || t.center() <= S::Real::ZERO || !positive(pressure) {
        return Err(Failure::Domain("invalid ideal thermal state".into()));
    }
    let c = S::from_f64;
    let mut result = match &correlation.form {
        Polynomial(a, r) => {
            let dt = t - c(r.t);
            let mut cp = S::ZERO;
            let mut dh = S::ZERO;
            for (k, &ak) in a.iter().enumerate().rev() {
                cp = cp * dt + c(ak);
                dh = dh * dt + c(ak / (k + 1) as f64)
            }
            Thermal {
                cp,
                h: c(r.h) + dt * dh,
                s: c(r.s) + entropy(a, t, r.t),
            }
        }
        ScaledTemperatureEight(a, hf) => {
            let t = t / c(1000.);
            let t2 = t * t;
            let t3 = t2 * t;
            let t4 = t3 * t;
            let [a, b, d, e, f, h, g, k] = a.map(c);
            Thermal {
                cp: a + b * t + d * t2 + e * t3 + f / t2,
                h: c(*hf)
                    + c(1000.)
                        * (a * t + b * t2 / c(2.) + d * t3 / c(3.) + e * t4 / c(4.) - f / t + h
                            - k),
                s: a * t.log() + b * t + d * t2 / c(2.) + e * t3 / c(3.) - f / (c(2.) * t2) + g,
            }
        }
        DimensionlessSeven(a) => dimensionless(a, t),
        DimensionlessNine(a) => dimensionless(a, t),
        OscillatorSum(_, r) | ScaledPolynomial(_, r) | HyperbolicFive(_, r) => {
            let terms = |t: S| match &correlation.form {
                ScaledPolynomial(a, _) => scaled(a, t, r.t),
                OscillatorSum(a, _) => {
                    let mut v = Thermal {
                        cp: c(a[1]),
                        h: c(a[1]) * t,
                        s: c(a[1]) * (t / c(r.t)).log(),
                    };
                    for pair in a[2..].chunks_exact(2) {
                        let u = c(pair[1]) / t;
                        oscillator(&mut v, t, pair[0], u, c(0.5) * u, false)
                    }
                    Thermal {
                        cp: c(a[0]) * v.cp,
                        h: c(a[0]) * v.h,
                        s: c(a[0]) * v.s,
                    }
                }
                HyperbolicFive(a, _) => {
                    let mut v = Thermal {
                        cp: c(a[0]),
                        h: c(a[0]) * t,
                        s: c(a[0]) * t.log(),
                    };
                    for (i, pair) in a[1..].chunks_exact(2).enumerate() {
                        let energy = pair[1].abs();
                        if energy == 0. {
                            if i == 0 {
                                let w = c(pair[0]);
                                v.cp += w;
                                v.h += w * t;
                                v.s += w * t.log()
                            }
                            continue;
                        }
                        let half = c(energy) / t;
                        oscillator(&mut v, t, pair[0], c(2.) * half, half, i == 1);
                    }
                    v
                }
                _ => unreachable!(),
            };
            let v = terms(t);
            let anchor = terms(c(r.t));
            let shift = |offset, now, reference| {
                if matches!(correlation.form, HyperbolicFive(..)) {
                    c(offset) + now - reference
                } else {
                    c(offset) + (now - reference)
                }
            };
            Thermal {
                cp: v.cp,
                h: shift(r.h, v.h, anchor.h),
                s: shift(r.s, v.s, anchor.s),
            }
        }
    };
    result.s -= c(R) * (c(pressure).log() - c(correlation.source_pressure).log());
    if ![result.cp, result.h, result.s]
        .iter()
        .all(|v| v.is_finite())
    {
        return Err(Failure::Arithmetic("nonfinite ideal thermal result"));
    }
    Ok(result)
}
