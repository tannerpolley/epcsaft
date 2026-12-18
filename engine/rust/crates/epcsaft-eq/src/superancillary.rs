//! Certified pure coexistence interpolation on a closed temperature interval.
//! A failed reference is never replaced by an interpolated value.
use crate::{
    boundary::refused,
    driver::DriverLimits,
    layout::Coordinate,
    nlp::NlpBackend,
    problem::*,
    pure_saturation::{critical, saturation_reference},
    sensitivity::{QualifiedState, equilibrium_numerical_estimates},
};
use epcsaft_core::{
    Base, Scalar, WiderFloat as Wide, numerical_policy as p,
    physical_constants::{GAS_CONSTANT_J_PER_MOL_K as R, PI},
};
use epcsaft_props::HelmholtzModel;
use std::collections::BTreeMap;

const N: usize = 16;
type Series = [f64; N + 1];
fn fit(samples: &Series) -> Series {
    let center = samples[N / 2];
    std::array::from_fn(|k| {
        let sum = samples
            .iter()
            .enumerate()
            .map(|(j, y)| {
                let angle = PI * (k * (N - j)) as f64 / N as f64;
                let w = if j == 0 || j == N { 0.5 } else { 1. };
                (y - center) * angle.cos() * w
            })
            .sum::<f64>();
        let scale = if k == 0 || k == N { 1. } else { 2. };
        sum * scale / N as f64 + if k == 0 { center } else { 0. }
    })
}
fn eval(c: &Series, x: f64) -> f64 {
    let (mut u, mut v) = (0., 0.);
    for &a in c[1..].iter().rev() {
        (u, v) = (2. * x * u - v + a, u)
    }
    x * u - v + c[0]
}
fn derivative(c: &Series) -> Series {
    let mut d = [0.; N + 1];
    for k in (1..=N).rev() {
        d[k - 1] = 2. * k as f64 * c[k] + d.get(k + 1).copied().unwrap_or(0.)
    }
    d[0] /= 2.;
    d
}
fn lower(c: &Series) -> f64 {
    c[0] - c[1..].iter().map(|v| v.abs()).sum::<f64>()
}
fn resolved(c: &Series, tol: f64) -> bool {
    let scale = c.iter().map(|x| x.abs()).fold(0., f64::max);
    c[N - 2..].iter().all(|v| v.abs() <= tol * scale)
}
fn remainder(mut c: Series) -> Series {
    let mut r = [0.; N + 1];
    for k in (3..=N).rev() {
        r[k - 2] = -4. * c[k];
        c[k - 2] -= r[k - 2] / 2.;
        c[if k > 3 { k - 4 } else { 1 }] += r[k - 2] / 4.
    }
    r[0] = -2. * c[2];
    r
}
fn lerp(a: f64, b: f64, x: f64) -> f64 {
    (1. - x) * a + x * b
}
#[derive(Clone, Copy, Debug)]
pub struct SaturationValues {
    pub liquid_density: f64,
    pub vapor_density: f64,
    pub pressure: f64,
}
#[derive(Clone, Copy)]
struct Sample {
    value: SaturationValues,
    error: [f64; 4],
}
struct Interval {
    lo: f64,
    hi: f64,
    pl: f64,
    ph: f64,
    liquid: Series,
    vapor: Series,
    rem: Series,
    slope: Series,
}
impl Interval {
    fn log_p(&self, x: f64) -> f64 {
        lerp(self.pl.ln(), self.ph.ln(), (x + 1.) / 2.) + (1. - x) * (1. + x) * eval(&self.rem, x)
    }
    fn at(&self, t: f64) -> SaturationValues {
        let x = 2. * ((t - self.lo) / (self.hi - self.lo)) - 1.;
        SaturationValues {
            liquid_density: eval(&self.liquid, x),
            vapor_density: eval(&self.vapor, x).exp(),
            pressure: if t == self.lo {
                self.pl
            } else if t == self.hi {
                self.ph
            } else {
                self.log_p(x).exp().clamp(self.pl, self.ph)
            },
        }
    }
    fn inverse(&self, p: f64) -> f64 {
        if p == self.pl {
            return self.lo;
        }
        if p == self.ph {
            return self.hi;
        }
        let mut l = -1.;
        let mut h = 1.;
        let mut x = 0.;
        loop {
            let f = self.log_p(x) - p.ln();
            if f == 0. {
                break;
            }
            if f > 0. {
                h = x
            } else {
                l = x
            }
            let y = x - f / eval(&self.slope, x);
            let next = if y > l && y < h { y } else { (l + h) / 2. };
            if next == x || next == l || next == h {
                break;
            }
            x = next;
        }
        lerp(self.lo, self.hi, (x + 1.) / 2.)
    }
}
pub struct Superancillary {
    intervals: Vec<Interval>,
    /// Maximum relative errors in liquid density, vapor density, P(T), T(P).
    pub combined: [f64; 4],
    pub discrepancy: [f64; 4],
    pub reference_uncertainty: [f64; 4],
    pub reference_count: usize,
    pub critical_temperature: f64,
}
impl Superancillary {
    pub fn interval_count(&self) -> usize {
        self.intervals.len()
    }
    pub fn at_temperature(&self, t: f64) -> Option<SaturationValues> {
        let i = self
            .intervals
            .get(self.intervals.partition_point(|s| s.hi < t))?;
        (t >= i.lo && t <= i.hi).then(|| i.at(t))
    }
    pub fn temperature_at_pressure(&self, p: f64) -> Option<f64> {
        let i = self
            .intervals
            .get(self.intervals.partition_point(|s| s.ph < p))?;
        (p >= i.pl && p <= i.ph).then(|| i.inverse(p))
    }
}
struct Builder<'a> {
    backend: &'a mut dyn NlpBackend,
    model: &'a HelmholtzModel,
    work: &'a mut DriverLimits,
    tol: f64,
    nodes: BTreeMap<u64, Sample>,
    out: Superancillary,
}
impl Builder<'_> {
    fn sample(&mut self, t: f64) -> Result<Sample> {
        if let Some(s) = self.nodes.get(&t.to_bits()) {
            return Ok(*s);
        }
        let s = saturation_reference(self.backend, self.model, t, self.work)?;
        let r = &s.central;
        let pressure = s.pressure;
        let state = QualifiedState::new(&r.compiled, r.coordinates());
        let estimate = equilibrium_numerical_estimates(&state).map_err(refused)?;
        require(
            estimate.wider_residual_available,
            "wider saturation residual unavailable",
        )?;
        let eps = f64::EPSILON;
        let mut density_error = 0_f64;
        for i in 0..2 {
            let j = r
                .compiled
                .layout()
                .column(Coordinate::LogPacking(i))
                .unwrap();
            density_error = density_error.max(estimate.coordinates.radius[j].exp_m1() + eps)
        }
        let mut pe = 0_f64;
        for (i, rho) in [s.liquid_density, s.vapor_density].into_iter().enumerate() {
            // The liquid is an independent closure check. Only the vapor
            // propagates the solved density error into the reported pressure.
            let k = Wide::from_f64;
            let rho = k(rho);
            let point = self
                .model
                .pure_isothermal(k(t), Wide::ONE / rho, Wide::ONE)
                .map_err(refused)?;
            let slope = point.pressure_density_derivative;
            require(
                slope > Wide::ZERO && point.pressure > Wide::ZERO,
                "unresolved pressure closure",
            )?;
            let unit = Wide::EPSILON;
            let floor = k(R)
                * k(t)
                * (point.derivative.gradient_floor
                    + unit * (rho + point.derivative.gradient[1].abs()))
                + unit * point.pressure.abs();
            let closure = ((point.pressure - k(pressure)).abs() + floor)
                .checked_f64()
                .map_err(refused)?;
            let uncertainty = if i == 1 {
                density_error
            } else {
                unit.checked_f64().map_err(refused)?
            };
            let error = closure + (rho * slope).checked_f64().map_err(refused)? * uncertainty;
            require(nonnegative(error), "unresolved pressure uncertainty")?;
            pe = pe.max(error);
        }
        pe += eps * pressure;
        let slope = s.dp_dt() * (1. - 2. * s.tangent_condition * s.backward_error.max(eps));
        require(positive(slope), "unresolved pressure tangent")?;
        let error = [
            density_error,
            density_error,
            pe / pressure,
            pe / slope / t + eps,
        ];
        if !error.iter().all(|&v| v <= self.tol) {
            return Err(refused(("reference exceeds uncertainty budget", t, error)));
        }
        let sample = Sample {
            value: SaturationValues {
                liquid_density: s.liquid_density,
                vapor_density: s.vapor_density,
                pressure,
            },
            error,
        };
        self.nodes.insert(t.to_bits(), sample);
        Ok(sample)
    }
    fn interval(&mut self, lo: f64, hi: f64) -> Result<bool> {
        let node = |j: f64| lerp(lo, hi, (1. - (PI * j / N as f64).cos()) / 2.);
        let mut samples = [[0.; N + 1]; 3];
        let mut combined = [0_f64; 4];
        let mut reference = combined;
        let mut discrepancy = combined;
        let mut observe = |s: Sample, d: [f64; 4]| {
            for k in 0..4 {
                combined[k] = combined[k].max(s.error[k] + d[k]);
                reference[k] = reference[k].max(s.error[k]);
                discrepancy[k] = discrepancy[k].max(d[k]);
            }
        };
        let mut last = 0.;
        for (j, t) in (0..=N).map(|j| node(j as f64)).enumerate() {
            require(t > last, "coincident Lobatto nodes")?;
            last = t;
            let s = self.sample(t)?;
            observe(s, [0.; 4]);
            samples[0][j] = s.value.liquid_density;
            samples[1][j] = s.value.vapor_density.ln();
            samples[2][j] = s.value.pressure.ln();
        }
        let [liquid, vapor, pressure] = samples.each_ref().map(fit);
        if ![liquid, vapor, pressure]
            .iter()
            .all(|c| resolved(c, self.tol))
        {
            return Ok(false);
        }
        let pl = self.sample(lo)?.value.pressure;
        let ph = self.sample(hi)?.value.pressure;
        let rem = remainder(pressure);
        let mut exact = [0.; N + 1];
        exact[0] = (pl.ln() + ph.ln() + rem[0]) / 2.;
        exact[1] = (ph.ln() - pl.ln()) / 2.;
        exact[2] = -rem[0] / 2.;
        for k in 1..=N - 2 {
            exact[k] += rem[k] / 2.;
            exact[k + 2] -= rem[k] / 4.;
            exact[k.abs_diff(2)] -= rem[k] / 4.
        }
        let slope = derivative(&exact);
        let guard = f64::EPSILON * (N * N) as f64 * rem.iter().map(|x| x.abs()).sum::<f64>();
        if !(ph > pl
            && lower(&slope) > guard
            && lower(&liquid) > 0.
            && lower(&vapor) > f64::from_bits(1).ln()
            && -lower(&vapor.map(|x| -x)) < f64::MAX.ln())
        {
            return Ok(false);
        }
        let interval = Interval {
            lo,
            hi,
            pl,
            ph,
            liquid,
            vapor,
            rem,
            slope,
        };
        for j in 0..N {
            let t = node(j as f64 + 0.5);
            let s = self.sample(t)?;
            let a = interval.at(t);
            let v = s.value;
            if !(v.pressure > pl && v.pressure < ph) {
                return Ok(false);
            }
            let d = [
                a.liquid_density / v.liquid_density,
                a.vapor_density / v.vapor_density,
                a.pressure / v.pressure,
                interval.inverse(v.pressure) / t,
            ]
            .map(|x| (x - 1.).abs());
            if !d.iter().all(|x| x.is_finite()) {
                return Ok(false);
            }
            observe(s, d)
        }
        if combined.iter().any(|&v| v > self.tol) {
            return Ok(false);
        }
        for (out, values) in [
            (&mut self.out.combined, combined),
            (&mut self.out.discrepancy, discrepancy),
            (&mut self.out.reference_uncertainty, reference),
        ] {
            for (x, v) in out.iter_mut().zip(values) {
                *x = x.max(v)
            }
        }
        self.out.intervals.push(interval);
        Ok(true)
    }
    fn split(&mut self, lo: f64, hi: f64, n: usize) -> Result<()> {
        if self.interval(lo, hi)? {
            return Ok(());
        }
        let mid = (lo + hi) / 2.;
        require(
            n > 0 && mid > lo && mid < hi,
            "unresolved Chebyshev interval",
        )?;
        self.split(lo, mid, n - 1)?;
        self.split(mid, hi, n - 1)
    }
}
pub fn build_superancillary(
    backend: &mut dyn NlpBackend,
    model: &HelmholtzModel,
    t_min: f64,
    t_max: impl Into<Option<f64>>,
    tol: impl Into<Option<f64>>,
    work: &mut DriverLimits,
) -> Result<Superancillary> {
    let tol = tol.into().unwrap_or(p::SUPERANCILLARY_RELATIVE_ERROR.value);
    require(
        model.parameters().fixed.charge_graph.is_none(),
        "superancillary does not support an explicit charge graph",
    )?;
    let upper = t_max.into().unwrap_or(f64::MAX);
    require(
        positive(t_min) && positive(upper) && upper > t_min && positive(tol) && tol < 1.,
        "superancillary interval or tolerance",
    )?;
    let mut builder = Builder {
        backend,
        model,
        work,
        tol,
        nodes: BTreeMap::new(),
        out: Superancillary {
            intervals: vec![],
            combined: [0.; 4],
            discrepancy: [0.; 4],
            reference_uncertainty: [0.; 4],
            reference_count: 0,
            critical_temperature: 0.,
        },
    };
    let a = builder.sample(t_min)?.value;
    let mut probe = (t_min * (1. + p::SUPERANCILLARY_SEED_STEP.value)).min(upper);
    let mut remaining = p::SUPERANCILLARY_MAX_SPLITS.value as usize;
    let b = loop {
        match builder.sample(probe) {
            Ok(s) => break s.value,
            Err(e @ (DeclaredError::DriverDefect(_) | DeclaredError::Budget(_))) => return Err(e),
            Err(e) => {
                let next = (probe + t_min) / 2.;
                if remaining == 0 || next <= t_min || next >= probe {
                    return Err(e);
                }
                remaining -= 1;
                probe = next;
            }
        }
    };
    let gap = |s: SaturationValues| s.liquid_density - s.vapor_density;
    let mean = |s: SaturationValues| (s.liquid_density + s.vapor_density) / 2.;
    require(gap(a) > gap(b), "nondecreasing density gap")?;
    let f = gap(b).powi(2) / ((gap(a) - gap(b)) * (gap(a) + gap(b)));
    let seed = [
        probe + f * (probe - t_min),
        b.pressure,
        lerp(mean(a), mean(b), 1. + f),
    ];
    let (tc, _) = critical(builder.backend, model, Some(seed), builder.work)?;
    let hi = upper.min(tc * p::SUPERANCILLARY_CRITICAL_RATIO.value);
    require(tc > probe && hi > t_min, "critical limit outside interval")?;
    builder.out.critical_temperature = tc;
    builder.split(t_min, hi, p::SUPERANCILLARY_MAX_SPLITS.value as usize)?;
    builder.out.reference_count = builder.nodes.len();
    Ok(builder.out)
}
