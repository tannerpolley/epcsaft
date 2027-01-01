//! Michelsen modified tangent plane, dimensionless on the fugacity basis.
use crate::{
    math::{JacobiControls, LuControls, MathError, Matrix, cholesky, symmetric_eigen},
    problem::PhaseKind,
};
use epcsaft_core::{
    Failure,
    convergence::Convergence,
    numerical_policy::{
        DENSITY_ANCHOR_LOG_WINDOW, EQUILIBRIUM_MAX_ITERATIONS, EQUILIBRIUM_POLISH_CORRECTION,
        EQUILIBRIUM_POLISH_STEPS, EQUILIBRIUM_ROW_RESIDUAL, TANGENT_PLANE_STEP_HALVINGS,
        TANGENT_PLANE_SUBSTITUTIONS,
    },
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_props::{
    DerivativeOrder, HelmholtzModel,
    density::{DensityBranch, DensityError, DensityRequest, DensityRoot, DensityStart},
};

/// Trial starts still enumerate the requested label. A local anchor is
/// eligible only after the last two densities agree within the owner's
/// window. A rejected attempt always retries cold in this call.
pub(super) fn continuation_root(
    m: &HelmholtzModel,
    t: f64,
    p: f64,
    x: &[f64],
    branch: DensityBranch,
    start: DensityStart,
) -> Result<DensityRoot, DensityError> {
    let solve = |start| {
        m.density_root(
            t,
            p,
            x,
            DensityRequest {
                branch,
                start,
                ..Default::default()
            },
        )
    };
    if !matches!(start, DensityStart::Automatic)
        && let Ok(r) = solve(start)
        && r.regular()
        && r.branch == branch
        && !matches!(start,DensityStart::Anchor(rho) if (r.molar_density/rho).ln().abs()>epcsaft_core::numerical_policy::DENSITY_ANCHOR_LOG_WINDOW.value)
    {
        return Ok(r);
    }
    solve(DensityStart::Automatic)
}

pub(super) fn density_start(rho: f64, previous: Option<f64>) -> DensityStart {
    if previous.is_some_and(|old| {
        (rho / old).ln().abs() <= epcsaft_core::numerical_policy::DENSITY_ANCHOR_LOG_WINDOW.value
    }) {
        DensityStart::Anchor(rho)
    } else {
        DensityStart::Trial(rho)
    }
}

#[derive(Debug)]
pub enum TpdError {
    Budget,
    InvalidAmounts,
    InvalidPlane,
    ChargedSupport,
    Density(DensityError),
    Model(Failure),
    NonFinite,
}

pub struct TangentPlane<'a> {
    pub model: &'a HelmholtzModel,
    pub temperature: f64,
    pub pressure: f64,
    pub kind: PhaseKind,
    /// Full component order, ln(x_ref) + ln(phi_ref).
    pub d: Vec<f64>,
}

#[derive(Debug)]
pub struct TpdPoint {
    /// Full component order. Zeros are outside the fixed trial support.
    pub w: Vec<f64>,
    pub x: Vec<f64>,
    pub density: f64,
    pub tm: f64,
    pub tpd: f64,
    pub support: Vec<usize>,
    /// Derivatives with respect to positive W, in support order.
    pub gradient: Vec<f64>,
    pub first_numerical_failure: Option<Convergence>,
}

impl TpdPoint {
    pub fn residual(&self) -> f64 {
        self.gradient.iter().fold(0.0, |a, b| a.max(b.abs()))
    }
    /// Project a signed reference-plane perturbation onto molar TPD/RT.
    pub fn project_plane(&self, delta: &[f64]) -> Option<f64> {
        if delta.len() != self.x.len() {
            return None;
        }
        let value = -self
            .support
            .iter()
            .map(|&i| self.x[i] * delta[i])
            .sum::<f64>();
        value.is_finite().then_some(value)
    }
}

#[derive(Debug, Default)]
pub struct TpdSearch {
    pub point: Option<TpdPoint>,
    /// Lowest accepted TPD before point, on the unlimited shifted plane.
    pub(super) lowest: Option<TpdPoint>,
    pub iterations: usize,
    pub evaluations: usize,
    pub hessian_calls: usize,
    pub factorizations: usize,
    pub accepted_newton: usize,
    pub shifted_steps: usize,
    pub step_reductions: usize,
    pub rejected_descent: usize,
    pub rejected_alpha: usize,
    pub first_factor_error: Option<MathError>,
    pub first_numerical_failure: Option<Convergence>,
    pub error: Option<TpdError>,
}
impl TpdSearch {
    pub(super) fn retained(self) -> Option<TpdPoint> {
        [self.point, self.lowest]
            .into_iter()
            .flatten()
            .filter(|p| p.tpd.is_finite() && p.tpd < 0.)
            .min_by(|a, b| a.tpd.total_cmp(&b.tpd))
    }

    pub fn converged(&self) -> bool {
        self.error.is_none()
            && self
                .point
                .as_ref()
                .is_some_and(|p| p.residual() <= EQUILIBRIUM_ROW_RESIDUAL.value)
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Plane {
    Feed,
    Shifted,
    Margin,
}

pub(crate) struct MarginMinimum {
    pub point: TpdPoint,
    pub saddle: bool,
    pub first_factor_error: Option<MathError>,
}

struct Direction {
    // Solve for the negative of the step, preserving the original triangular solve.
    y: Vec<f64>,
    shifted: bool,
}

impl Direction {
    fn amounts(&self, p: &TpdPoint, scale: f64) -> Option<Vec<f64>> {
        let mut w = p.w.clone();
        for (&i, y) in p.support.iter().zip(&self.y) {
            let half = w[i].sqrt() - 0.5 * scale * y;
            if !half.is_finite() || half <= 0.0 || half * half == 0.0 {
                return None;
            }
            w[i] = half * half;
        }
        Some(w)
    }
}

fn factor(h: &Matrix, out: &mut TpdSearch) -> Result<Matrix, MathError> {
    out.factorizations += 1;
    cholesky(
        h,
        LuControls {
            pivot_tolerance: 0.0,
            residual_tolerance: EQUILIBRIUM_ROW_RESIDUAL.value,
        },
    )
    .inspect_err(|&e| {
        out.first_factor_error.get_or_insert(e);
    })
}

fn direction(
    h: &Matrix,
    b: &[f64],
    safeguard: bool,
    out: &mut TpdSearch,
) -> Result<Direction, MathError> {
    let n = b.len();
    let mut y = vec![0.; n];
    match factor(h, out) {
        Ok(l) => {
            for i in 0..n {
                y[i] = (b[i] - (0..i).map(|j| l[(i, j)] * y[j]).sum::<f64>()) / l[(i, i)];
            }
            for i in (0..n).rev() {
                y[i] = (y[i] - (i + 1..n).map(|j| l[(j, i)] * y[j]).sum::<f64>()) / l[(i, i)];
            }
            Ok(Direction { y, shifted: false })
        }
        Err(MathError::NotPositiveDefinite) if safeguard => {
            out.factorizations += 1;
            let (lambda, v) = symmetric_eigen(
                h,
                JacobiControls {
                    tolerance: f64::EPSILON,
                    max_sweeps: EQUILIBRIUM_MAX_ITERATIONS.value as usize,
                },
            )?;
            let scale = (0..n)
                .flat_map(|i| h.row(i))
                .map(|x| x.abs())
                .fold(0., f64::max);
            let mu = lambda[0].abs().max(f64::EPSILON.sqrt() * scale) - lambda[0];
            for j in 0..n {
                let c = (0..n).map(|i| v[(i, j)] * b[i]).sum::<f64>() / (lambda[j] + mu);
                for i in 0..n {
                    y[i] += v[(i, j)] * c;
                }
            }
            Ok(Direction { y, shifted: true })
        }
        Err(e) => Err(e),
    }
}

impl<'a> TangentPlane<'a> {
    /// T in K, P in Pa. The trial branch can differ from the parent branch.
    pub fn from_feed(
        model: &'a HelmholtzModel,
        temperature: f64,
        pressure: f64,
        parent: PhaseKind,
        x: &[f64],
        kind: PhaseKind,
    ) -> Result<Self, TpdError> {
        model.validate_composition(x).map_err(TpdError::Model)?;
        let mut plane = Self {
            model,
            temperature,
            pressure,
            kind: parent,
            d: vec![0.0; x.len()],
        };
        let p = plane.evaluate(x)?;
        plane.d.fill(f64::NEG_INFINITY);
        for (&i, g) in p.support.iter().zip(p.gradient) {
            plane.d[i] = g;
        }
        plane.kind = kind;
        Ok(plane)
    }

    pub fn evaluate(&self, w: &[f64]) -> Result<TpdPoint, TpdError> {
        self.evaluate_plane(w, Plane::Feed, None, DensityStart::Automatic)
    }
    /// Restore the stationary trial amounts on a separately closed pressure root.
    pub(super) fn shifted_stationarity(
        &self,
        x: &[f64],
        density: f64,
    ) -> Result<TpdPoint, TpdError> {
        let mut p =
            self.evaluate_plane(x, Plane::Shifted, Some(density), DensityStart::Automatic)?;
        let k = p
            .support
            .iter()
            .zip(&p.gradient)
            .map(|(&i, g)| p.x[i] * g)
            .sum::<f64>();
        let scale = (-k).exp();
        for (&i, g) in p.support.iter().zip(&mut p.gradient) {
            *g -= k;
            p.w[i] = p.x[i] * scale;
            if !p.w[i].is_finite() || p.w[i] <= 0. || !g.is_finite() {
                return Err(TpdError::NonFinite);
            }
        }
        p.tm = 1. - scale;
        Ok(p)
    }

    fn evaluate_plane(
        &self,
        w: &[f64],
        plane: Plane,
        initial: Option<f64>,
        start: DensityStart,
    ) -> Result<TpdPoint, TpdError> {
        let total = w.iter().sum::<f64>();
        let params = self.model.parameters();
        if !total.is_finite()
            || total <= 0.0
            || w.len() != params.component_count()
            || w.iter().any(|&v| v < 0.0)
        {
            return Err(TpdError::InvalidAmounts);
        }
        let support: Vec<_> = (0..w.len()).filter(|&i| w[i] > 0.0).collect();
        if self.d.len() != w.len() || support.iter().any(|&i| !self.d[i].is_finite()) {
            return Err(TpdError::InvalidPlane);
        }
        if support.iter().any(|&i| params.fixed.charge_number[i] != 0) {
            return Err(TpdError::ChargedSupport);
        }
        let x: Vec<_> = w.iter().map(|v| v / total).collect();
        let branch = match self.kind {
            PhaseKind::Liquid => DensityBranch::Liquid,
            PhaseKind::Vapor => DensityBranch::Vapor,
        };
        let (density, failure) = if let Some(density) = initial {
            (density, None)
        } else {
            let root = continuation_root(
                self.model,
                self.temperature,
                self.pressure,
                &x,
                branch,
                start,
            )
            .map_err(TpdError::Density)?;
            (root.molar_density, root.first_numerical_failure)
        };
        if plane == Plane::Margin && support.iter().any(|&i| x[i] == 0.) {
            return Err(TpdError::InvalidAmounts);
        }
        let f = self
            .model
            .evaluate(
                self.temperature,
                1.0 / density,
                &x,
                if plane == Plane::Margin {
                    DerivativeOrder::IsothermalPhaseGradient
                } else {
                    DerivativeOrder::FixedParameterGradient
                },
            )
            .map_err(TpdError::Model)?;
        let ln_z = (self.pressure / (density * R * self.temperature)).ln();
        let mut gradient = Vec::with_capacity(support.len());
        let mut dot = 0.0;
        let mut tpd = 0.0;
        for &i in &support {
            let ln_phi = f.gradient[2 + i] - ln_z;
            let g = if plane == Plane::Shifted {
                w[i].ln() + f.gradient[2 + i] + density.ln() + self.d[i]
            } else {
                w[i].ln() + ln_phi - self.d[i]
            };
            gradient.push(g);
            dot += w[i] * g;
            tpd += x[i]
                * if plane == Plane::Shifted {
                    g - total.ln()
                } else {
                    x[i].ln() + ln_phi - self.d[i]
                };
        }
        let tm = 1.0 + dot - total;
        if !tm.is_finite() || !tpd.is_finite() {
            return Err(TpdError::NonFinite);
        }
        Ok(TpdPoint {
            w: w.to_vec(),
            x,
            density,
            tm,
            tpd,
            support,
            gradient,
            first_numerical_failure: failure.or(f.first_numerical_failure),
        })
    }

    fn hessian(&self, p: &TpdPoint, out: &mut TpdSearch) -> Result<Matrix, TpdError> {
        out.hessian_calls += 1;
        let v = 1.0 / p.density;
        let f = self
            .model
            .evaluate(
                self.temperature,
                v,
                &p.x,
                DerivativeOrder::IsothermalPhaseHessian,
            )
            .map_err(TpdError::Model)?;
        if out.first_numerical_failure.is_none() {
            out.first_numerical_failure = f.first_numerical_failure;
        }
        let width = f.gradient.len();
        let h = |i: usize, j: usize| f.hessian[i * width + j];
        let pv = -h(1, 1) - 1.0 / (v * v);
        let pi = |i| 1.0 / v - h(i, 1);
        let total = p.w.iter().sum::<f64>();
        let root: Vec<_> = p.support.iter().map(|&i| p.w[i].sqrt()).collect();
        let n = root.len();
        // Mirror the lower triangle for the exact symmetry contract. The
        // g/2 term is the second derivative of W(alpha)=alpha²/4.
        let a = Matrix::from_fn(n, n, |a, b| {
            let (i, j) = (2 + p.support[a.max(b)], 2 + p.support[a.min(b)]);
            let jac = h(i, j) + 1.0 + pi(i) * pi(j) / pv;
            let diagonal = if a == b {
                1.0 + 0.5 * p.gradient[a]
            } else {
                0.0
            };
            diagonal + jac * (root[a] * root[b]) / total
        });
        Ok(a)
    }

    pub(super) fn curvature(&self, p: &TpdPoint, out: &mut TpdSearch) -> Result<(), TpdError> {
        let h = self.hessian(p, out)?;
        factor(&h, out)
            .map(|_| ())
            .map_err(|_| TpdError::InvalidPlane)
    }

    fn newton(
        &self,
        p: &TpdPoint,
        out: &mut TpdSearch,
        safeguard: bool,
    ) -> Result<Result<Direction, MathError>, TpdError> {
        let h = self.hessian(p, out)?;
        let b: Vec<_> = p
            .support
            .iter()
            .zip(&p.gradient)
            .map(|(&i, g)| p.w[i].sqrt() * g)
            .collect();
        Ok(direction(&h, &b, safeguard, out))
    }

    pub fn minimize(&self, seed: &[f64]) -> TpdSearch {
        self.search(seed, Plane::Feed, None, None)
    }
    /// One cold stationary trial. Only the final curvature decides saddle
    /// status. An earlier rejected Newton step remains search history.
    pub(crate) fn minimize_margin(&self, seed: &[f64]) -> Result<MarginMinimum, TpdError> {
        let mut out = self.search(seed, Plane::Margin, None, None);
        if let Some(e) = out.error.take() {
            return Err(e);
        }
        let mut result = MarginMinimum {
            point: out.point.take().ok_or(TpdError::InvalidPlane)?,
            saddle: false,
            first_factor_error: out.first_factor_error,
        };
        if result.point.residual() <= EQUILIBRIUM_ROW_RESIDUAL.value {
            // Keep failed intermediate factorizations separate from the final test.
            let mut polish = TpdSearch::default();
            let mut curvature = self.newton(&result.point, &mut polish, false)?;
            if let Ok(step) = &curvature
                && let Some(w) = step.amounts(&result.point, 1.)
            {
                let q = self.evaluate_plane(&w, Plane::Margin, None, DensityStart::Automatic)?;
                if q.residual() < result.point.residual() {
                    result.point = q;
                    curvature = self.newton(&result.point, &mut polish, false)?;
                }
            }
            match curvature {
                Err(MathError::NotPositiveDefinite) => result.saddle = true,
                Err(_) => return Err(TpdError::NonFinite),
                Ok(_) => {}
            }
        }
        Ok(result)
    }
    // The equilibrium driver has the density-gauge offset (standard minus
    // plane) directly. Avoid subtracting and restoring ln(P/RT) in each trial.
    pub(super) fn minimize_shifted(
        &self,
        seed: &[f64],
        density: f64,
        limits: Option<&crate::driver::DriverLimits>,
    ) -> TpdSearch {
        // Ordinary binary trials already have a closed starting root.
        // A path carries a density from a different parent state. It can
        // only be used as an anchor, never as the new pressure root.
        self.search(
            seed,
            Plane::Shifted,
            (limits.is_some() || seed.len() == 2).then_some(density),
            limits,
        )
    }
    fn search(
        &self,
        seed: &[f64],
        plane: Plane,
        initial: Option<f64>,
        limits: Option<&crate::driver::DriverLimits>,
    ) -> TpdSearch {
        let mut out = TpdSearch::default();
        let safeguard = plane == Plane::Shifted && limits.is_some();
        let at = |w: &[f64], out: &mut TpdSearch, anchor| {
            if limits.is_some_and(|l| l.expired() || out.evaluations >= l.remaining.evaluations) {
                return Err(TpdError::Budget);
            }
            out.evaluations += 1;
            let first = initial.filter(|_| out.evaluations == 1);
            let p = if limits.is_some() {
                self.evaluate_plane(w, plane, None, first.map_or(anchor, DensityStart::Anchor))?
            } else {
                self.evaluate_plane(w, plane, first, anchor)?
            };
            if out.first_numerical_failure.is_none() {
                out.first_numerical_failure = p.first_numerical_failure.clone();
            }
            Ok::<_, TpdError>(p)
        };
        let mut p = match at(seed, &mut out, DensityStart::Automatic) {
            Ok(p) => p,
            Err(e) => {
                out.error = Some(e);
                return out;
            }
        };
        let mut last = None::<f64>;
        while p.residual() > EQUILIBRIUM_ROW_RESIDUAL.value
            && out.iterations < (EQUILIBRIUM_MAX_ITERATIONS.value as usize)
        {
            if limits.is_some_and(|l| {
                l.expired()
                    || out.iterations >= l.remaining.iterations
                    || out.hessian_calls >= l.remaining.hessian_calls
                    || out.evaluations >= l.remaining.evaluations
            }) {
                out.error = Some(TpdError::Budget);
                break;
            }
            out.iterations += 1;
            let anchor = if initial.is_some() {
                density_start(p.density, last)
            } else {
                DensityStart::Automatic
            };
            last = Some(p.density);
            let next = (|| {
                if out.iterations > TANGENT_PLANE_SUBSTITUTIONS.value as usize
                    && let Ok(step) = self.newton(&p, &mut out, safeguard)?
                    && (!safeguard || step.y.iter().all(|v| v.is_finite()))
                {
                    let halvings = if safeguard {
                        TANGENT_PLANE_STEP_HALVINGS.value as usize
                    } else {
                        0
                    };
                    let mut scale = 1.;
                    for k in 0..=halvings {
                        if k != 0 {
                            out.step_reductions += 1;
                            scale *= 0.5;
                        }
                        let Some(w) = step.amounts(&p, scale) else {
                            out.rejected_alpha += 1;
                            continue;
                        };
                        let q = match at(&w, &mut out, anchor) {
                            Ok(q) => q,
                            Err(
                                TpdError::Density(_)
                                | TpdError::Model(_)
                                | TpdError::NonFinite
                                | TpdError::InvalidAmounts,
                            ) if safeguard => continue,
                            Err(e) => return Err(e),
                        };
                        if q.tm <= p.tm {
                            out.accepted_newton += 1;
                            out.shifted_steps += usize::from(step.shifted);
                            return Ok(q);
                        }
                        out.rejected_descent += 1;
                    }
                }
                let mut w = p.w.clone();
                for (&i, g) in p.support.iter().zip(&p.gradient) {
                    w[i] *= (-g).exp();
                    if plane == Plane::Margin && !w[i].is_finite() {
                        return Err(TpdError::NonFinite);
                    }
                    if w[i] <= 0.0 {
                        return Err(TpdError::InvalidAmounts);
                    }
                }
                at(&w, &mut out, anchor)
            })();
            match next {
                Ok(q) => {
                    let old = std::mem::replace(&mut p, q);
                    if plane == Plane::Shifted
                        && limits.is_none()
                        && out.lowest.as_ref().is_none_or(|v| old.tpd <= v.tpd)
                    {
                        out.lowest = Some(old);
                    }
                }
                Err(e) => {
                    out.error = Some(e);
                    break;
                }
            }
        }
        // A stationary saddle is not a monitor minimum. Reuse the exact
        // pressure-eliminated Hessian and its Cholesky test at the final point.
        if let Some(l) = limits
            && out.error.is_none()
            && p.residual() <= EQUILIBRIUM_ROW_RESIDUAL.value
        {
            if l.expired()
                || out.hessian_calls >= l.remaining.hessian_calls
                || out.evaluations >= l.remaining.evaluations
            {
                out.error = Some(TpdError::Budget);
            } else {
                out.evaluations += 1;
                match self.newton(&p, &mut out, false) {
                    Err(e) => out.error = Some(e),
                    Ok(Err(_)) => out.error = Some(TpdError::InvalidPlane),
                    Ok(Ok(step)) => {
                        // Small gradients can still leave a large position error near
                        // criticality. Retain the last verified minimum on any refusal.
                        let window = DENSITY_ANCHOR_LOG_WINDOW.value;
                        let cap = l
                            .remaining
                            .iterations
                            .min(EQUILIBRIUM_MAX_ITERATIONS.value as usize);
                        let correction = |step: &Direction, p: &TpdPoint| {
                            let w = step.amounts(p, 1.)?;
                            let relative = p
                                .support
                                .iter()
                                .map(|&i| (w[i] - p.w[i]).abs() / p.w[i])
                                .fold(0., f64::max);
                            Some((w, relative))
                        };
                        let tol = EQUILIBRIUM_ROW_RESIDUAL.value;
                        let mut proposal = correction(&step, &p);
                        let mut verified = None;
                        for _ in 0..EQUILIBRIUM_POLISH_STEPS.value as usize {
                            // Preserve a clearly negative basin's endpoint. It also
                            // seeds the three-phase solve at a bracketed appearance.
                            let uncertainty = p.residual().clamp(64. * f64::EPSILON, tol);
                            if p.tpd < -uncertainty {
                                break;
                            }
                            let Some((w, relative)) = proposal else { break };
                            if !relative.is_finite()
                                || relative <= EQUILIBRIUM_POLISH_CORRECTION.value
                            {
                                break;
                            }
                            let total = w.iter().sum::<f64>();
                            if !w
                                .iter()
                                .zip(&p.x)
                                .all(|(wi, xi)| (wi / total - xi).abs() <= window)
                                || l.expired()
                                || out.iterations >= cap
                                || out.evaluations + 2 > l.remaining.evaluations
                                || out.hessian_calls >= l.remaining.hessian_calls
                            {
                                break;
                            }
                            let Ok(q) = at(&w, &mut out, DensityStart::Anchor(p.density)) else {
                                break;
                            };
                            if (q.density / p.density).ln().abs() > window
                                || (p.tpd < 0. && q.tpd - p.tpd > uncertainty)
                            {
                                break;
                            }
                            out.evaluations += 1;
                            let previous = out.first_factor_error;
                            let Ok(Ok(next)) = self.newton(&q, &mut out, false) else {
                                out.first_factor_error = previous;
                                break;
                            };
                            let following = correction(&next, &q);
                            // The quadratic total-amount remainder can raise the gradient
                            // while position converges. Strict contraction below 1/2
                            // excludes the critical 2/3 rate. A double root approaches
                            // 1/2 from either side, so it can still pass.
                            const DOUBLE_ROOT_CONTRACTION: f64 = 0.5;
                            if !(q.residual() < p.residual()
                                || following
                                    .as_ref()
                                    .is_some_and(|(_, c)| *c < DOUBLE_ROOT_CONTRACTION * relative))
                            {
                                break;
                            }
                            out.iterations += 1;
                            out.accepted_newton += 1;
                            let old = std::mem::replace(&mut p, q);
                            if old.residual() <= tol {
                                verified = Some(old);
                            }
                            proposal = following;
                        }
                        if p.residual() > tol
                            && let Some(old) = verified
                        {
                            p = old;
                        }
                    }
                }
            }
        }
        out.point = Some(p);
        out
    }
}

#[cfg(test)]
mod step_tests {
    use super::*;

    #[test]
    fn shift_only_changes_the_proposal() {
        let h = Matrix::from_fn(2, 2, |i, j| if i == j { 1. } else { 2. });
        let mut out = TpdSearch::default();
        let b = [2., -1.];
        let step = direction(&h, &b, true, &mut out).unwrap();
        // Direction stores minus the alpha increment.
        assert!(step.shifted && b[0] * step.y[0] + b[1] * step.y[1] > 0.);
        assert_eq!(out.factorizations, 2);
        assert!(matches!(
            factor(&h, &mut out),
            Err(MathError::NotPositiveDefinite)
        ));
    }

    #[test]
    fn positive_curvature_does_not_require_a_feasible_next_step() {
        // Synthetic stationary endpoint with a very soft trace direction.
        let p = TpdPoint {
            w: vec![1., 1e-20],
            x: vec![1., 1e-20],
            density: 1.,
            tm: 0.,
            tpd: 0.,
            support: vec![0, 1],
            gradient: vec![0., EQUILIBRIUM_ROW_RESIDUAL.value],
            first_numerical_failure: None,
        };
        let h = Matrix::from_fn(2, 2, |i, j| {
            if i != j {
                0.
            } else if i == 0 {
                1.
            } else {
                1e-12
            }
        });
        let mut out = TpdSearch::default();
        let step = direction(&h, &[0., p.w[1].sqrt() * p.gradient[1]], true, &mut out).unwrap();
        assert!(step.amounts(&p, 1.).is_none());
        assert!(factor(&h, &mut out).is_ok());
    }
}
