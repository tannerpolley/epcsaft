//! Connected density intervals. All endpoints are public representable densities.
use super::*;
use epcsaft_core::{
    Base,
    convergence::{WorkLimit, refusal},
    parameters::*,
    physical_constants::*,
};
use epcsaft_eos::{
    dielectric::{self, DielectricUseMode},
    electrolyte::screening_length,
    geometry, multipole,
};
use std::ops::*;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DensityInterval {
    pub lower: f64,
    pub upper: f64,
}
impl DensityInterval {
    pub fn contains(self, rho: f64) -> bool {
        self.lower <= rho && rho <= self.upper
    }
}
#[derive(Clone, Debug)]
pub struct DensityDomain {
    pub geometric_cap: f64,
    pub packing_coefficient: f64,
    pub offered: DensityInterval,
    pub intervals: Vec<DensityInterval>,
    pub unresolved: Option<Convergence>,
    pub minimum_b: f64,
}
impl DensityDomain {
    fn retain(&mut self, lower: f64, upper: f64) {
        if lower > upper {
            return;
        }
        if let Some(last) = self.intervals.last_mut()
            && (last.upper >= lower || (self.unresolved.is_none() && last.upper.next_up() >= lower))
        {
            last.upper = last.upper.max(upper)
        } else {
            self.intervals.push(DensityInterval { lower, upper })
        }
    }
    fn gap(&mut self, reason: String, residual: f64) {
        self.unresolved.get_or_insert_with(|| Convergence {
            residual,
            ..refusal(reason, WorkLimit::None)
        });
    }
}
fn boundary(
    mut inside: f64,
    mut outside: f64,
    mut admitted: impl FnMut(f64) -> Result<bool, Failure>,
) -> Result<(f64, f64), Failure> {
    loop {
        let r = mid(inside, outside);
        if r == inside || r == outside {
            return Ok((inside, outside));
        }
        if admitted(r)? {
            inside = r
        } else {
            outside = r
        }
    }
}
fn response<S: Scalar>(p: &Parameters<S>, t: f64, r: S, x: &[S]) -> Result<S, Failure> {
    Ok(dielectric::response(
        S::from_f64(t),
        r,
        x,
        p,
        DielectricUseMode::Interval,
        &mut Default::default(),
    )?
    .epsilon)
}
pub fn density_bounds(
    p: &Parameters,
    t: f64,
    target: f64,
    x: &[f64],
    ws: &mut DensityWorkspace,
) -> Result<DensityDomain, Failure> {
    validate(p, t, x)?;
    if !positive(target) {
        return Err(Failure::Declaration("invalid target pressure".into(), None));
    }
    let local = local_field_permittivity(p.fixed.permittivity_form);
    let amount = if local {
        p.fixed
            .local_field_order
            .iter()
            .rev()
            .map(|&i| x[i])
            .sum::<f64>()
    } else {
        x.iter().sum()
    };
    let x: Vec<_> = x.iter().map(|v| v / amount).collect();
    let mut cap = f64::MAX;
    let mut coefficient = 0.;
    if !p.fixed.ideal_gas {
        let g = &mut ws.geometry;
        geometry::prepare(t, 0., &x, p, geometry::Mode::Vacuum, g)?;
        coefficient = g.m_moments[3] * (PI / 6.) * NUMBER_DENSITY_PER_ANGSTROM3;
        if !positive(coefficient) {
            return Err(Failure::Domain("invalid packing coefficient".into()));
        }
        cap = policy::CLOSE_PACKING_FRACTION.value / coefficient;
        if msa_screening(p.fixed.electrolyte_form) {
            let d = if p.msa_diameter_angstrom.is_empty() {
                &g.sigma
            } else {
                &p.msa_diameter_angstrom
            };
            let volume = x
                .iter()
                .enumerate()
                .filter(|(i, _)| p.fixed.charge_number[*i] != 0)
                .map(|(i, &v)| v * d[i] * d[i] * d[i])
                .sum::<f64>();
            if volume > 0. {
                cap = cap.min((6. / PI) / (volume * NUMBER_DENSITY_PER_ANGSTROM3))
            }
        }
    }
    let mut domain = DensityDomain {
        geometric_cap: cap,
        packing_coefficient: coefficient,
        offered: DensityInterval {
            lower: target / (R * t) * policy::DENSITY_LOWER_FRACTION.value,
            upper: cap,
        },
        intervals: vec![],
        unresolved: None,
        minimum_b: f64::INFINITY,
    };
    if local {
        local_cap(p, t, &x, &mut domain)?
    }
    domain.offered.upper = domain.geometric_cap * policy::DENSITY_UPPER_FRACTION.value;
    let DensityInterval { lower, upper } = domain.offered;
    if !p.fixed.ideal_gas && (!positive(lower) || lower >= upper) {
        // A diagnostic grid uses the geometric cap independently of P/RT.
        // Only the root search requires a nonempty pressure scan interval.
        return Ok(domain);
    }
    if p.contact_distance_angstrom.is_empty() {
        domain.retain(lower, upper)
    } else {
        pair_domain(p, t, &x, amount, &mut domain)?
    }
    Ok(domain)
}

// Outward arithmetic for the EOS dielectric kernel. The two interval orders
// test necessary and sufficient positivity of the orientation polynomial.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Range<const POSSIBLE: bool = false>(f64, f64);
impl<const P: bool> Range<P> {
    fn out(l: f64, h: f64) -> Self {
        Self(l.next_down(), h.next_up())
    }
    fn excludes_zero(self) -> bool {
        self.0 > 0. || self.1 < 0.
    }
    fn monotone(self, f: impl Fn(f64) -> f64) -> Self {
        Self::out(f(self.0), f(self.1))
    }
}
impl<const P: bool> PartialOrd for Range<P> {
    fn partial_cmp(&self, b: &Self) -> Option<std::cmp::Ordering> {
        if P {
            // The necessary test compares upper endpoints against zero.
            return self
                .1
                .partial_cmp(&b.1)
                .map(|c| c.then_with(|| self.0.total_cmp(&b.0)));
        }
        if self == b {
            return Some(std::cmp::Ordering::Equal);
        }
        if self.1 < b.0 {
            return Some(std::cmp::Ordering::Less);
        }
        if self.0 > b.1 {
            return Some(std::cmp::Ordering::Greater);
        }
        None
    }
}
impl<const P: bool> Add for Range<P> {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        if self == Self::ZERO {
            return b;
        }
        if b == Self::ZERO {
            return self;
        }
        Self::out(self.0 + b.0, self.1 + b.1)
    }
}
impl<const P: bool> Neg for Range<P> {
    type Output = Self;
    fn neg(self) -> Self {
        Self(-self.1, -self.0)
    }
}
impl<const P: bool> Sub for Range<P> {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        self + (-b)
    }
}
impl<const P: bool> Mul for Range<P> {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        if self == Self::ZERO || b == Self::ZERO {
            return Self::ZERO;
        }
        let v = [self.0 * b.0, self.0 * b.1, self.1 * b.0, self.1 * b.1];
        Self::out(
            v.into_iter().fold(f64::INFINITY, f64::min),
            v.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
}
impl<const P: bool> Div for Range<P> {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        self.mul(b.recip())
    }
}
macro_rules! assign {
    ($trait:ident, $name:ident, $op:tt) => {
        impl<const P:bool> $trait for Range<P> {
            fn $name(&mut self, other:Self) {
                *self = *self $op other;
            }
        }
    };
}
assign!(AddAssign,add_assign,+);
assign!(SubAssign,sub_assign,-);
assign!(MulAssign,mul_assign,*);
assign!(DivAssign,div_assign,/);
impl<const P: bool> Scalar for Range<P> {
    type Real = Self;
    const ZERO: Self = Self(0., 0.);
    const ONE: Self = Self(1., 1.);
    fn constant(v: Self) -> Self {
        v
    }
    fn from_f64(v: f64) -> Self {
        Self(v, v)
    }
    fn center(self) -> Self {
        self
    }
    fn is_finite(self) -> bool {
        self.0.is_finite() && self.1.is_finite()
    }
    fn recip(self) -> Self {
        if self.excludes_zero() {
            Self::out(1. / self.1, 1. / self.0)
        } else {
            Self(f64::NEG_INFINITY, f64::INFINITY)
        }
    }
    fn sqrt(self) -> Self {
        self.monotone(|x| x.max(0.).sqrt())
    }
    fn exp(self) -> Self {
        self.monotone(f64::exp)
    }
    fn expm1(self) -> Self {
        self.monotone(f64::exp_m1)
    }
    fn log(self) -> Self {
        self.monotone(f64::ln)
    }
    fn log1p(self) -> Self {
        self.monotone(f64::ln_1p)
    }
    fn pow(self, b: Self) -> Self {
        (b * self.log()).exp()
    }
    fn powi(self, n: i32) -> Self {
        let v = (0..n.unsigned_abs()).fold(Self::ONE, |v, _| v * self);
        if n < 0 { v.recip() } else { v }
    }
    fn sin(self) -> Self {
        Self(-1., 1.)
    }
    fn cos(self) -> Self {
        Self(-1., 1.)
    }
    fn abs(self) -> Self {
        if self.0 >= 0. {
            self
        } else if self.1 <= 0. {
            -self
        } else {
            Self(0., self.1.max(-self.0))
        }
    }
    fn sinh(self) -> Self {
        self.monotone(f64::sinh)
    }
    fn cosh(self) -> Self {
        self.abs().monotone(f64::cosh)
    }
    fn select_less(
        a: Self,
        b: Self,
        yes: impl FnOnce() -> Self,
        no: impl FnOnce() -> Self,
    ) -> Self {
        if a < b { yes() } else { no() }
    }
}
impl<const P: bool> Base for Range<P> {
    const EPSILON: Self = Self(f64::EPSILON, f64::EPSILON);
    const INFINITY: Self = Self(f64::INFINITY, f64::INFINITY);
    fn mul_sub_residual(self, b: Self, p: Self) -> Result<Self, Failure> {
        Ok(self * b - p)
    }
}

fn local_cap(p: &Parameters, t: f64, x: &[f64], domain: &mut DensityDomain) -> Result<(), Failure> {
    let f = &p.fixed;
    let optical = f
        .local_field_order
        .iter()
        .map(|&i| {
            x[i] * (PARTICLES_PER_MOL * f.local_field_polarizability[i]
                / (3. * VACUUM_PERMITTIVITY_F_PER_M))
        })
        .sum::<f64>();
    if optical > 0. {
        domain.geometric_cap = domain.geometric_cap.min(1. / optical)
    }
    let geometric = domain.geometric_cap;
    for &i in &f.local_field_order {
        if f.local_field_orientation_law[i] != OrientationLaw::WaterReference {
            continue;
        }
        // Only g>0 limits this polynomial. Suppress the independent optical,
        // cross and dipole factors to query the EOS orientation guard in isolation.
        let mut isolated = p.clone();
        let fixed = std::sync::Arc::make_mut(&mut isolated.fixed);
        fixed.local_field_polarizability.fill(0.);
        fixed.local_field_dipole.fill(0.);
        fixed.local_field_cross_even.fill(0.);
        fixed.local_field_cross_odd.fill(0.);
        fixed.local_field_orientation_law.fill(OrientationLaw::None);
        fixed.local_field_orientation_law[i] = OrientationLaw::WaterReference;
        let wide = constants::<W>(&isolated);
        let wx: Vec<_> = x.iter().copied().map(W::from_f64).collect();
        let valid = |r| response(&wide, t, W::from_f64(r), &wx).is_ok();
        response(&wide, t, W::ZERO, &wx)?;
        let sure = constants::<Range>(&isolated);
        let possible = constants::<Range<true>>(&isolated);
        let sx: Vec<_> = x.iter().copied().map(Range::from_f64).collect();
        let px: Vec<_> = x.iter().copied().map(Range::from_f64).collect();
        let mut stack = vec![(0_f64.next_up(), geometric)];
        let mut cells = 0;
        let mut bands: Vec<DensityInterval> = Vec::new();
        // Isolate the zero sets by evaluating the EOS polynomial on outward
        // intervals. Merge adjacent indeterminate cells before wider replay.
        while let Some((lo, hi)) = stack.pop() {
            cells += 1;
            if cells > policy::DENSITY_DIAGNOSTIC_MAX_EVALUATIONS.value as usize {
                domain.gap(
                    format!("unresolved R8-97 orientation domain [{lo},{hi}]"),
                    hi - lo,
                );
                domain.geometric_cap = domain.geometric_cap.min(lo);
                break;
            }
            if response(&sure, t, Range(lo, hi), &sx).is_ok()
                || response(&possible, t, Range(lo, hi), &px).is_err()
            {
                continue;
            }
            let m = mid(lo, hi);
            if lo < m && m < hi {
                stack.push((m, hi));
                stack.push((lo, m));
            } else if let Some(last) = bands.last_mut()
                && last.upper == lo
            {
                last.upper = hi;
            } else {
                bands.push(DensityInterval {
                    lower: lo,
                    upper: hi,
                });
            }
        }
        for band in bands {
            let DensityInterval {
                lower: lo,
                upper: hi,
            } = band;
            let left = valid(lo);
            let right = valid(hi);
            // A rounded enclosure can leave short, same-sign islands next
            // to a simple zero. Resolve every public coordinate in those
            // islands before treating one as a disconnected domain.
            if left == right {
                let mut r = lo.next_up();
                while r < hi && valid(r) == left {
                    r = r.next_up()
                }
                if r == hi {
                    continue;
                }
            }
            if !left || right {
                domain.gap(
                    format!("unresolved or disconnected R8-97 orientation domain [{lo},{hi}]"),
                    hi - lo,
                );
                domain.geometric_cap = domain.geometric_cap.min(lo);
                break;
            }
            let mut outside = boundary(lo, hi, |r| Ok(valid(r)))?.1;
            if response(&isolated, t, outside.next_down(), x).is_err() {
                outside = boundary(0., outside, |r| Ok(response(&isolated, t, r, x).is_ok()))?.1;
            }
            domain.geometric_cap = domain.geometric_cap.min(outside);
        }
    }
    Ok(())
}

fn pair_domain(
    p: &Parameters,
    t: f64,
    x: &[f64],
    amount: f64,
    domain: &mut DensityDomain,
) -> Result<(), Failure> {
    let f = &p.fixed;
    let limit = policy::PAIRING_SERIES_MAX_B.value;
    let mapped = |r: f64| amount / (1. / r);
    let epsilon = |r| response(p, t, r, x);
    let coupling = |r| -> Result<f64, Failure> {
        let e = epsilon(r)?;
        if !positive(e) {
            return Ok(f64::INFINITY);
        }
        let length = screening_length(t, e);
        let n = p.site_count();
        let mut largest: f64 = 0.;
        for (k, &edge) in f.association_active.iter().enumerate() {
            if edge != ASSOCIATION_ION_PAIR_EDGE {
                continue;
            }
            let z = |site: usize| f.charge_number[f.site_component[site] as usize] as f64;
            largest = largest.max(-z(k / n) * z(k % n) * length / p.contact_distance_angstrom[k]);
        }
        Ok(largest)
    };
    let worst = |r| Ok::<_, Failure>(coupling(r)?.max(coupling(mapped(r))?));
    let DensityInterval { lower, upper } = domain.offered;
    let local = local_field_permittivity(f.permittivity_form);
    let dipole = f
        .permittivity_form
        .is(PermittivityForm::DipolarPerturbation);
    let constant = if local {
        !f.local_field_order.iter().any(|&i| {
            x[i] > 0. && (f.local_field_dipole[i] > 0. || f.local_field_polarizability[i] > 0.)
        })
    } else {
        !dipole && !density_temperature_permittivity(f.permittivity_form)
    };
    if constant {
        domain.minimum_b = coupling(lower)?;
        if domain.minimum_b <= limit {
            domain.retain(lower, upper)
        }
        return Ok(());
    }
    let series = constants::<Taylor<f64, 4>>(p);
    let xs: Vec<_> = x.iter().copied().map(Taylor::from_f64).collect();
    let derivative =
        |r, k| Ok::<_, Failure>(response(&series, t, Taylor::seed(r, 1.), &xs)?.derivative(k));
    let enclosure = constants::<Taylor<Range, 3>>(p);
    let xi: Vec<_> = x.iter().copied().map(Taylor::from_f64).collect();
    let mut stack = vec![(lower, upper)];
    let mut cells = 0;
    while let Some((l, h)) = stack.pop() {
        let mut cuts = vec![l, h];
        let order = if local {
            cells += 1;
            if cells > policy::DENSITY_DIAGNOSTIC_MAX_EVALUATIONS.value as usize {
                domain.gap(
                    format!("local-field ion-pair isolation budget [{l},{h}]"),
                    h - l,
                );
                break;
            }
            let r = Taylor::seed(Range(l.min(mapped(l)), h.max(mapped(h))), Range::ONE);
            let enclosed = response(&enclosure, t, r, &xi);
            match enclosed {
                Ok(v) if v.derivative(1).excludes_zero() => 0,
                Ok(v) if v.derivative(2).excludes_zero() => 1,
                _ => {
                    let m = mid(l, h);
                    if m == l || m == h {
                        domain.gap(
                            format!("unresolved local-field ion-pair stationary point [{l},{h}]"),
                            worst(l).unwrap_or(f64::INFINITY) / limit - 1.,
                        );
                        continue;
                    }
                    stack.push((m, h));
                    stack.push((l, m));
                    continue;
                }
            }
        } else if dipole {
            match sign(derivative(0., 1)?) {
                -1 => 3,
                1 => 1,
                _ => 0,
            }
        } else {
            0
        };
        for k in (1..=order).rev() {
            let old = cuts.clone();
            for pair in old.windows(2) {
                for trip in [false, true].into_iter().take(if local { 2 } else { 1 }) {
                    let side = |r| derivative(if trip { mapped(r) } else { r }, k).map(sign);
                    let left = side(pair[0])?;
                    if left * side(pair[1])? < 0 {
                        let (a, b) = boundary(pair[0], pair[1], |r| Ok(side(r)? == left))?;
                        cuts.extend([a, b]);
                    }
                }
            }
            cuts.sort_by(f64::total_cmp);
            cuts.dedup();
        }
        for pair in cuts.windows(2) {
            let (mut lo, mut hi) = (pair[0], pair[1]);
            let mut admitted = |r| {
                let b = worst(r)?;
                domain.minimum_b = domain.minimum_b.min(b);
                Ok::<_, Failure>(b <= limit)
            };
            let a = admitted(lo)?;
            let b = admitted(hi)?;
            if local {
                let difference = |r| Ok::<_, Failure>(sign(epsilon(r)? - epsilon(mapped(r))?));
                let side = difference(lo)?;
                if side * difference(hi)? < 0 {
                    let (u, v) = boundary(lo, hi, |r| Ok(difference(r)? == side))?;
                    admitted(u)?;
                    admitted(v)?;
                }
                let mut excluded = false;
                for trip in [false, true] {
                    let inside =
                        |r| Ok::<_, Failure>(coupling(if trip { mapped(r) } else { r })? <= limit);
                    match (inside(lo)?, inside(hi)?) {
                        (false, false) => {
                            excluded = true;
                            break;
                        }
                        (true, false) => hi = boundary(lo, hi, inside)?.0,
                        (false, true) => lo = boundary(hi, lo, inside)?.0,
                        _ => {}
                    }
                }
                if excluded {
                    continue;
                }
                while lo < hi && !admitted(lo)? {
                    lo = lo.next_up()
                }
                while hi > lo && !admitted(hi)? {
                    hi = hi.next_down()
                }
                if !admitted(lo)? || !admitted(hi)? {
                    continue;
                }
            } else {
                match (a, b) {
                    (false, false) => continue,
                    (true, false) => hi = boundary(lo, hi, &mut admitted)?.0,
                    (false, true) => lo = boundary(hi, lo, &mut admitted)?.0,
                    _ => {}
                }
            }
            domain.retain(lo, hi)
        }
    }
    Ok(())
}

fn pole<B: Base>(h: &[B; 5]) -> bool {
    let z = B::ZERO;
    let one = B::ONE;
    let two = B::from_f64(2.);
    let three = B::from_f64(3.);
    let four = B::from_f64(4.);
    if h[0].abs() > h[1..].iter().fold(z, |s, v| s + v.abs()) {
        return false;
    }
    let side = |v: B| {
        if v > z {
            1
        } else if v < z {
            -1
        } else {
            0
        }
    };
    let test = |u| side((((h[4] * u + h[3]) * u + h[2]) * u + h[1]) * u + h[0]) != side(h[0]);
    if h[0] == z || test(-one) || test(one) {
        return true;
    }
    let slope = |u| ((four * h[4] * u + three * h[3]) * u + two * h[2]) * u + h[1];
    let mut cuts = [-one, one, one, one];
    let (a, b, c) = (B::from_f64(6.) * h[4], three * h[3], h[2]);
    let disc = b * b - four * a * c;
    if disc >= z {
        let q = -(b + if b < z { -disc.sqrt() } else { disc.sqrt() }) / two;
        let clamp = |v| {
            if v < -one {
                -one
            } else if v > one {
                one
            } else {
                v
            }
        };
        if a != z {
            cuts[1] = clamp(q / a)
        }
        if q != z {
            cuts[2] = clamp(c / q)
        }
        if cuts[1] > cuts[2] {
            cuts.swap(1, 2)
        }
    }
    for pair in cuts.windows(2) {
        let (mut l, mut r) = (pair[0], pair[1]);
        if test(r) {
            return true;
        }
        let s = side(slope(l));
        if s * side(slope(r)) >= 0 {
            continue;
        }
        loop {
            let m = l + (r - l) / two;
            if test(m) {
                return true;
            }
            if m == l || m == r || slope(m) == z {
                break;
            }
            if side(slope(m)) == s { l = m } else { r = m }
        }
    }
    false
}
pub(super) fn polar_path<B: Base>(
    p: &Parameters,
    t: f64,
    x: &[f64],
) -> Option<Box<multipole::PolarPath<Taylor<B, 5>>>> {
    if p.fixed.dipole_count.is_empty() && p.fixed.quadrupole_count.is_empty() {
        return None;
    }
    Some(Box::new(multipole::PolarPath::new(
        Taylor::from_f64(t),
        x.iter().copied().map(Taylor::from_f64).collect(),
        constants(p),
    )))
}
pub(super) fn polar<B: Base>(
    path: Option<&mut multipole::PolarPath<Taylor<B, 5>>>,
    lo: f64,
    hi: f64,
) -> Result<(), Failure> {
    let Some(path) = path else {
        return Ok(());
    };
    if lo == hi {
        return Ok(());
    }
    let rho = Taylor::<B, 5>::seed(B::from_f64((lo + hi) * HALF), B::from_f64((hi - lo) * HALF));
    let (terms, r) = path.at(rho)?;
    for (name, term) in [("DQ", terms.dq), ("QQ", terms.qq), ("DD", terms.dd)] {
        if term.a2.center() == B::ZERO && term.a3.center() == B::ZERO {
            continue;
        }
        let h = (term.a2 - term.a3) / r;
        if !h.is_finite() || pole(h.coefficients()) {
            return Err(Failure::Domain(format!(
                "{name} Pade pole bracket [{lo}, {hi}]"
            )));
        }
    }
    Ok(())
}
pub fn require_polar_interval(
    p: &Parameters,
    t: f64,
    x: &[f64],
    lo: f64,
    hi: f64,
) -> Result<(), Failure> {
    polar(polar_path::<f64>(p, t, x).as_deref_mut(), lo, hi)
}
pub fn verify_wider_polar_interval(
    p: &Parameters,
    t: f64,
    x: &[f64],
    lo: f64,
    hi: f64,
) -> Result<(), Failure> {
    polar(polar_path::<W>(p, t, x).as_deref_mut(), lo, hi)
}
