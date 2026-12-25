//! Ordinary and labelled isothermal volume derivatives, pressure publication
//! and representability on the public binary64 chart.
use super::*;
use epcsaft_core::{
    Base,
    convergence::{Stop, classify},
    implicit::Lanes,
    trace::retain_first,
};
use epcsaft_eos::{State, Terms, association, energy, helmholtz::VolumePath};

#[derive(Clone, Debug)]
pub struct DensityPressureWitness {
    pub precision_bits: usize,
    pub lower_density: f64,
    pub upper_density: f64,
    pub lower_residual_pa: f64,
    pub upper_residual_pa: f64,
    pub pressure_uncertainty_pa: f64,
    pub lower_log_packing: Option<f64>,
    pub upper_log_packing: Option<f64>,
}
#[derive(Clone, Debug)]
pub struct DensityPressureClosure {
    pub target_pressure_pa: f64,
    pub achieved_pressure_pa: f64,
    pub signed_residual_pa: f64,
    pub relative_residual: f64,
    pub relative_tolerance: f64,
    pub requested_tolerance_met: bool,
    pub witness: Option<DensityPressureWitness>,
}
#[derive(Clone, Debug, Default)]
pub struct PressurePoint {
    pub density: f64,
    pub pressure: f64,
    pub slope: f64,
    pub curvature: f64,
    pub uncertainty: f64,
    pub site_uncertainty: f64,
    pub association_refinement: Option<Convergence>,
    pub first_numerical_failure: Option<Convergence>,
}
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Sample {
    pub rho: f64,
    pub pressure: f64,
    pub slope: f64,
    pub curvature: f64,
    pub uncertainty: f64,
    pub site: f64,
    pub fold_gap: Option<f64>,
}
impl Sample {
    pub fn point(self) -> PressurePoint {
        PressurePoint {
            density: self.rho,
            pressure: self.pressure,
            slope: self.slope,
            curvature: self.curvature,
            uncertainty: self.uncertainty,
            site_uncertainty: self.site,
            ..Default::default()
        }
    }
    pub fn gap(self, target: f64) -> f64 {
        self.fold_gap.unwrap_or(self.pressure - target)
    }
}
pub fn pressure_limit(rho: f64, rt: f64, target: f64, tol: f64) -> f64 {
    (tol * rho * rt).min(policy::DENSITY_PRESSURE_RELATIVE_RESIDUAL.value * target)
}
pub fn pressure_roundoff(rt: f64, rho: f64, phi_v: f64) -> f64 {
    policy::DENSITY_STRUCTURE_ROUNDOFF.value * rt * (rho.abs() + phi_v.abs())
}
pub fn pressure_cancellation(p: f64, u: f64) -> bool {
    u >= policy::DENSITY_PRESSURE_RELATIVE_RESIDUAL.value * p.abs()
}
pub fn pressure_publication_replay(p: &PressurePoint, rt: f64, tol: f64) -> bool {
    let half_step = (p.density.next_up() - p.density) * p.slope.abs() * HALF;
    let conditioning =
        policy::DENSITY_STRUCTURE_ROUNDOFF.value * p.density * p.slope.abs() + p.site_uncertainty;
    let u = p.uncertainty.max(conditioning);
    // Search and state publication each assemble the pressure independently.
    u + u + half_step >= pressure_limit(p.density, rt, p.pressure.abs(), tol)
}
pub fn pressure_closure(
    p: &PressurePoint,
    rt: f64,
    target: f64,
    tol: f64,
) -> DensityPressureClosure {
    let r = p.pressure - target;
    DensityPressureClosure {
        target_pressure_pa: target,
        achieved_pressure_pa: p.pressure,
        signed_residual_pa: r,
        relative_residual: r.abs() / target,
        relative_tolerance: policy::DENSITY_PRESSURE_RELATIVE_RESIDUAL.value,
        requested_tolerance_met: r.abs() + p.uncertainty
            <= pressure_limit(p.density, rt, target, tol),
        witness: None,
    }
}
pub fn classify_pressure(
    p: &PressurePoint,
    c: &DensityPressureClosure,
    criterion: policy::Tolerance,
    rt: f64,
    budget_hit: bool,
) -> Stop {
    let tol = policy::Tolerance {
        value: pressure_limit(p.density, rt, c.target_pressure_pa, criterion.value),
        ..criterion
    };
    let floor = c
        .witness
        .as_ref()
        .map(|w| (w.upper_residual_pa - w.lower_residual_pa) * HALF + p.uncertainty);
    classify(
        c.signed_residual_pa.abs() + p.uncertainty,
        &tol,
        floor,
        None,
        budget_hit,
        None,
        false,
    )
}
pub fn pressure_witness(
    lo: &PressurePoint,
    hi: &PressurePoint,
    rt: f64,
    target: f64,
    tol: f64,
    log_packing: Option<(f64, f64)>,
) -> Option<DensityPressureWitness> {
    let (a, b) = log_packing.unwrap_or((lo.density, hi.density));
    let width = hi.density - lo.density;
    let curve = lo.curvature.abs().max(hi.curvature.abs());
    if !(width > 0. && a < b && a.next_up() == b && lo.slope.min(hi.slope) > width * curve) {
        return None;
    }
    let defect = ((hi.pressure - lo.pressure) - width * (lo.slope + hi.slope) * HALF).abs()
        + width * width * curve;
    let (l, h) = (lo.pressure - target, hi.pressure - target);
    (l + lo.uncertainty + defect < -pressure_limit(lo.density, rt, target, tol)
        && h - hi.uncertainty - defect > pressure_limit(hi.density, rt, target, tol))
    .then_some(DensityPressureWitness {
        precision_bits: u64::BITS as usize,
        lower_density: lo.density,
        upper_density: hi.density,
        lower_residual_pa: l,
        upper_residual_pa: h,
        pressure_uncertainty_pa: lo.uncertainty.max(hi.uncertainty),
        lower_log_packing: log_packing.map(|v| v.0),
        upper_log_packing: log_packing.map(|v| v.1),
    })
}

type Series = Taylor<f64, 4>;
type Extended = Taylor<W, 4>;
fn w(v: f64) -> W {
    W::from_f64(v)
}
fn amounts<S: Scalar>(x: &[f64]) -> Vec<S> {
    x.iter().copied().map(S::from_f64).collect()
}

// Match the seven addends in helmholtz::assemble before cancellation.
fn residual_volume_terms<B: Base>(t: &Terms<Taylor<B, 4>>) -> [B; 7] {
    [
        t.hard_chain,
        t.dispersion,
        t.screening,
        t.charging,
        t.association,
        t.dipolar,
        t.cation_mixing,
    ]
    .map(|term| term.derivative(1))
}

pub(super) fn ordinary(path: &mut VolumePath<Series>, t: f64, rho: f64) -> Result<Sample, Failure> {
    let rt = R * t;
    let e = crate::workspace::with_trace_span("pressure_series_residual", || {
        crate::workspace::trace_probe("requested_order", (Series::DEGREE - 1) as f64, 0);
        path.residual_energy_only(Series::seed(1. / rho, 1.))
    })?;
    let p = path.parameters();
    let scratch = path.scratch();
    let pressure = rt * (rho - e.derivative(1));
    let slope = rt * (1. + e.derivative(2) / (rho * rho));
    let curvature = -rt
        * (e.derivative(3) / ((rho * rho) * (rho * rho))
            + 2. * e.derivative(2) / (rho * rho * rho));
    if !pressure.is_finite() || !slope.is_finite() {
        return Err(Failure::Arithmetic("nonfinite density evaluation"));
    }
    let a = &scratch.association;
    let mut site = 0.;
    if let Some(factor) = &a.jacobian {
        let record = &a.diagnostics.record;
        let f = &p.fixed;
        if !f.site_pathway.is_empty() || !f.site_correction.is_empty() {
            let correction = factor.solve(
                &a.products
                    .residuals
                    .iter()
                    .map(|v| -v.center())
                    .collect::<Vec<_>>(),
            );
            let g = &scratch.geometry;
            let gradient = association::site_gradient(
                path.amounts()
                    .iter()
                    .copied()
                    .fold(Series::ZERO, |sum, v| sum + v),
                g.r,
                &g.x,
                f,
                &a.sites,
                &a.delta,
                g.pathway_weights.unwrap_or([Series::ZERO; 2]),
            );
            site = rt
                * gradient
                    .iter()
                    .zip(correction)
                    .map(|(v, d)| (v.derivative(1) * d).abs())
                    .sum::<f64>();
        } else {
            let sensitivity = a.volume_sensitivity(&scratch.geometry.x, f);
            site = rt * sensitivity.abs() * record.residual.max(record.floor.unwrap_or_default());
        }
    }
    let uncertainty = if p.fixed.ideal_gas {
        0.
    } else {
        let scale = scratch.last.as_deref().map_or_else(
            || (rho - pressure / rt).abs(),
            |t| residual_volume_terms(t).into_iter().map(f64::abs).sum(),
        );
        pressure_roundoff(rt, rho, scale) + site
    };
    Ok(Sample {
        rho,
        pressure,
        slope,
        curvature,
        uncertainty,
        site,
        fold_gap: None,
    })
}
/// Pressure and its first two density derivatives from a one-mole volume series.
pub fn isothermal_pressure_series(
    p: &Parameters,
    t: f64,
    rho: f64,
    x: &[f64],
    ws: &mut DensityWorkspace,
) -> Result<PressurePoint, Failure> {
    validate(p, t, x)?;
    if !positive(rho) {
        return Err(Failure::Domain("invalid density".into()));
    }
    ws.evaluations += 1;
    let mut path = VolumePath::new(Series::from_f64(t), amounts(x), constants(p));
    let mut point = ordinary(&mut path, t, rho)?.point();
    point.first_numerical_failure = path.scratch().association.diagnostics.first.clone();
    Ok(point)
}
/// Independent raw labelled E3 and E4 volume derivatives of residual A/(RT).
pub fn labelled_volume_derivatives(
    p: &Parameters,
    t: f64,
    rho: f64,
    x: &[f64],
    ws: &mut DensityWorkspace,
) -> Result<[W; 2], Failure> {
    validate(p, t, x)?;
    if !positive(rho) {
        return Err(Failure::Domain("invalid density".into()));
    }
    let v = W::ONE / w(rho);
    let s3 = State::new(Jet::from_f64(t), Jet::seed(v, &[W::ONE; 3]), amounts(x));
    let s4 = State::new(Jet::from_f64(t), Jet::seed(v, &[W::ONE; 4]), amounts(x));
    ws.third.association.request_sweep(&p.fixed, false);
    let third = energy(&s3, &constants(p), &mut ws.third)?.residual.mixed();
    let fourth = energy(&s4, &constants(p), &mut ws.fourth)?.residual.mixed();
    Ok([third, fourth])
}

fn max(a: W, b: W) -> W {
    if a > b { a } else { b }
}
fn dot(a: &[W], b: &[W]) -> W {
    a.iter().zip(b).fold(W::ZERO, |s, (&x, &y)| s + x * y)
}
// Propagate the observed mass-action defects through the central factorization.
// A failed inverse enclosure must never certify a pressure floor.
fn site_error(
    p: &Parameters<Extended>,
    scratch: &Workspace<Extended>,
    v: W,
) -> Result<f64, Failure> {
    let a = &scratch.association;
    let n = a.sites.len();
    if n == 0 {
        return Ok(0.);
    }
    let factor = a
        .jacobian
        .as_ref()
        .ok_or(Failure::Shape("missing site Jacobian"))?;
    let g = &scratch.geometry;
    let f = &p.fixed;
    let weight =
        |i: usize| g.x[f.site_component[i] as usize].center() * w(f.site_multiplicity[i] as f64);
    let scale = a
        .sites
        .iter()
        .fold(W::ONE, |m, s| max(m, (s.derivative(1) / s.center()).abs()));
    let eps = w(n as f64) * W::EPSILON;
    let matrix = || vec![vec![W::ZERO; n]; n];
    let (mut j0, mut j1, mut k0, mut k1, mut inv) =
        (matrix(), matrix(), matrix(), matrix(), matrix());
    let (mut b0, mut b1) = (vec![W::ZERO; n], vec![W::ZERO; n]);
    for i in 0..n {
        let mut unit = vec![0.; n];
        unit[i] = 1.;
        for (row, value) in inv.iter_mut().zip(factor.solve(&unit)) {
            row[i] = w(value)
        }
        b0[i] = a.products.residuals[i].center().abs() + eps;
        b1[i] = a.products.residuals[i].derivative(1).abs() + eps * scale;
        for j in 0..n {
            let strength = g.r * Extended::constant(weight(j)) * a.delta[i * n + j];
            let column = a.sites[i] * strength;
            k0[i][j] = strength.center().abs();
            k1[i][j] = strength.derivative(1).abs();
            j0[i][j] = column.center();
            j1[i][j] = column.derivative(1);
        }
        j0[i][i] += W::ONE + a.products.q[i].center();
        j1[i][i] += a.products.q[i].derivative(1);
    }
    let mut defect = W::ZERO;
    let mut magnitude = W::ZERO;
    for (i, row) in inv.iter().enumerate() {
        let (mut d, mut m) = (W::ZERO, W::ZERO);
        for (j, _) in j0.iter().enumerate() {
            let mut y = W::ZERO;
            for k in 0..n {
                let term = row[k] * j0[k][j];
                y += term;
                m += term.abs()
            }
            d += (if i == j { W::ONE } else { W::ZERO } - y).abs();
        }
        defect = max(defect, d);
        magnitude = max(magnitude, m)
    }
    let contraction = defect + eps * magnitude;
    if contraction >= W::ONE || !contraction.is_finite() {
        return Ok(f64::INFINITY);
    }
    let bound = |rhs: &[W]| {
        let mut radii: Vec<_> = inv
            .iter()
            .map(|r| dot(&r.iter().map(|v| v.abs()).collect::<Vec<_>>(), rhs))
            .collect();
        let extra = contraction / (W::ONE - contraction) * radii.iter().copied().fold(W::ZERO, max);
        for r in &mut radii {
            *r += extra
        }
        radii
    };
    let d0 = bound(&b0);
    let rhs: Vec<_> = j1
        .iter()
        .zip(&b1)
        .map(|(row, &b)| row.iter().zip(&d0).fold(b, |s, (v, &r)| s + v.abs() * r))
        .collect();
    let d1 = bound(&rhs);
    let gradient = association::site_gradient(
        Extended::ONE,
        g.r,
        &g.x,
        f,
        &a.sites,
        &a.delta,
        g.pathway_weights.unwrap_or([Extended::ZERO; 2]),
    );
    let mut error = W::ZERO;
    for i in 0..n {
        let q0 = dot(&k0[i], &d0);
        let q1 = dot(&k0[i], &d1) + dot(&k1[i], &d0);
        let s = a.sites[i];
        let lower = s.center() - d0[i];
        if d0[i] * q0 > b0[i]
            || d1[i] * q0 + d0[i] * q1 > b1[i]
            || lower <= W::ZERO
            || (a.products.q[i].center() > W::ZERO && s.center() + d0[i] > W::ONE)
        {
            return Ok(f64::INFINITY);
        }
        let g0 = gradient[i].center().abs() + weight(i) * b0[i] / lower;
        let g1 = gradient[i].derivative(1).abs()
            + weight(i) / lower * (b1[i] + b0[i] * (s.derivative(1).abs() + d1[i]) / lower);
        error += g1 * d0[i] + g0 * d1[i];
    }
    (error / v.abs()).checked_f64()
}

#[derive(Clone)]
pub(super) struct WidePoint {
    pub rho: W,
    pub pressure: W,
    slope: W,
    curve: W,
    exported: PressurePoint,
}
// Stationarity makes X - (X0 + X1 u) = O(u²) contribute only O(u⁴)
// to the energy. Keep the full interaction series but solve just these two
// site lanes. Pathway corrections and coupled paired fields use the full EOS.
fn volume_energy(
    s: &State<Extended>,
    p: &Parameters<Extended>,
    options: &SolverOptions,
    ws: &mut DensityWorkspace,
) -> Result<Extended, Failure> {
    use epcsaft_core::parameters::ElectrolyteForm;
    use epcsaft_eos::{association_plan, electrolyte};
    let f = &p.fixed;
    if p.site_count() == 0
        || !f.site_pathway.is_empty()
        || !f.site_correction.is_empty()
        || f.electrolyte_form.is(ElectrolyteForm::SymmetricBiMsa)
    {
        return Ok(energy(s, p, &mut ws.wide)?.residual);
    }
    let mut reference = p.clone();
    std::sync::Arc::make_mut(&mut reference.fixed)
        .site_component
        .clear();
    let terms = energy(s, &reference, &mut ws.wide)?;
    let g = &ws.wide.geometry;
    let a = &mut ws.wide.association;
    association::edges(g.t, p, g, a)?;
    association::delta(
        p,
        g,
        &a.edges,
        |slot, contact| electrolyte::pair_strength(&terms.response, contact, &g.sigma, p, slot),
        &mut a.delta,
    )?;
    let centers = |values: &[Extended]| {
        values
            .iter()
            .map(|v| v.center().checked_f64())
            .collect::<Result<Vec<_>, _>>()
    };
    let center = association::Center {
        t: g.t.center().checked_f64()?,
        rho: g.rho.center().checked_f64()?,
        r: g.r.center().checked_f64()?,
        eta: g.eta.center().checked_f64()?,
        mode: g.mode,
        x: &centers(&g.x)?,
        p: f,
        delta: &centers(&a.delta)?,
    };
    let plan = association_plan::classify(f, &vec![false; f.association_active.len()]).checked(p);
    let work = &mut ws.site_linear;
    let sites = association::solve_sites(
        &center,
        &plan,
        options,
        None,
        plan.one_partner_per_site,
        work,
    )?;
    association::factor(&center, &sites, work)?;
    work.sites.extend(sites.into_iter().map(Taylor::from_f64));
    let linear = |v: Extended| Taylor::seed(v.center(), v.derivative(1));
    let project = |v: &[Extended]| v.iter().copied().map(linear).collect::<Vec<_>>();
    let inputs = association::Inputs {
        t: linear(g.t),
        rho: linear(g.rho),
        r: linear(g.r),
        eta: linear(g.eta),
        mode: g.mode,
        x: &project(&g.x),
        p: f,
        delta: &project(&a.delta),
    };
    association::refine_wider(&inputs, true, work)?;
    a.diagnostics = work.diagnostics.clone();
    a.jacobian = work.jacobian.take();
    a.sites.extend(
        work.sites
            .iter()
            .map(|v| Extended::seed(v.center(), v.derivative(1))),
    );
    association::products(g.r, &g.x, f, &a.sites, &a.delta, &mut a.products);
    let association = association::energy(&g.x, f, &a.sites, &a.products, [Extended::ZERO; 2]);
    let total = s
        .amounts
        .iter()
        .copied()
        .fold(Extended::ZERO, |sum, v| sum + v);
    Ok(terms.residual + total * association)
}
pub(super) fn wide(
    p: &Parameters<Extended>,
    t: f64,
    rho: W,
    x: &[f64],
    options: &SolverOptions,
    ws: &mut DensityWorkspace,
) -> Result<WidePoint, Failure> {
    ws.evaluations += 1;
    ws.wider_evaluations += 1;
    let rt = w(R) * w(t);
    let v = W::ONE / rho;
    let total = x.iter().fold(W::ZERO, |sum, &xi| sum + w(xi));
    let fractions = x
        .iter()
        .map(|&xi| Extended::constant(w(xi) / total))
        .collect();
    let s = State::new(Extended::from_f64(t), Extended::seed(v, v), fractions);
    // The EOS lift solves the center and every required site coefficient in
    // wider arithmetic. Reuse its products, Jacobian and refinement record.
    let e = volume_energy(&s, p, options, ws)?;
    let av = e.derivative(1) / v;
    let pressure = rt * (rho - av);
    let slope = rt * (W::ONE + e.derivative(2));
    let curve = -rt * v * (e.derivative(3) + w(2.) * e.derivative(2));
    let site = rt.checked_f64()? * site_error(p, &ws.wide, v)?;
    // Recover the operation count in the policy gamma_n = n u / (1 - n u).
    let binary = policy::DENSITY_STRUCTURE_ROUNDOFF.value;
    let operations = (binary / (1. + binary) / f64::EPSILON).round();
    let gamma = w(operations) * W::EPSILON;
    let scale = ws.wide.last.as_deref().map_or_else(
        || av.abs(),
        |last| {
            // volume_energy may have added association after the reference EOS.
            // The wider lane seeds a relative volume increment.
            let local = (e - last.residual).derivative(1).abs();
            (residual_volume_terms(last)
                .into_iter()
                .fold(W::ZERO, |s, term| s + term.abs())
                + local)
                / v
        },
    );
    let roundoff = gamma / (W::ONE - gamma) * rt * (rho.abs() + scale);
    let value = pressure.checked_f64()?;
    let exported = PressurePoint {
        density: rho.checked_f64()?,
        pressure: value,
        slope: slope.checked_f64()?,
        curvature: curve.checked_f64()?,
        uncertainty: if p.fixed.ideal_gas {
            0.
        } else {
            roundoff.checked_f64()? + site + (value.abs().next_up() - value.abs()) * HALF
        },
        site_uncertainty: site,
        association_refinement: ws.wide.association.diagnostics.refinement.clone(),
        first_numerical_failure: ws.wide.association.diagnostics.first.clone(),
    };
    Ok(WidePoint {
        rho,
        pressure,
        slope,
        curve,
        exported,
    })
}
pub fn wider_pressure(
    p: &Parameters,
    t: f64,
    rho: f64,
    x: &[f64],
    ws: &mut DensityWorkspace,
) -> Result<PressurePoint, Failure> {
    validate(p, t, x)?;
    if !positive(rho) {
        return Err(Failure::Domain("invalid density".into()));
    }
    Ok(wide(&constants(p), t, w(rho), x, &SolverOptions::default(), ws)?.exported)
}
#[derive(Clone, Debug)]
pub struct PressureRefinement {
    pub point: PressurePoint,
    pub witness: Option<DensityPressureWitness>,
    pub iterations: usize,
    pub cause: String,
}
#[derive(Clone, Copy, Debug)]
pub struct RefinementRequest {
    pub target: f64,
    pub start: f64,
    pub interval: DensityInterval,
}
pub fn density_refine_pressure(
    p: &Parameters,
    options: &SolverOptions,
    t: f64,
    x: &[f64],
    request: RefinementRequest,
    ws: &mut DensityWorkspace,
) -> Result<PressureRefinement, Failure> {
    validate(p, t, x)?;
    let RefinementRequest {
        target,
        start,
        interval,
    } = request;
    if !positive(start) || !positive(target) || !interval.contains(start) {
        return Err(Failure::Domain(
            "invalid pressure refinement interval".into(),
        ));
    }
    let rt = R * t;
    let tol = options.value(SolverOption::Density);
    let params = constants(p);
    let mut first = None;
    let mut evaluate = |r| {
        let q = wide(&params, t, r, x, options, ws)?;
        retain_first(
            &mut first,
            q.exported.first_numerical_failure.clone(),
            false,
        );
        Ok::<_, Failure>(q)
    };
    let connected = |a: &WidePoint, b: &WidePoint| {
        let limit = (b.rho - a.rho).abs() * max(a.curve.abs(), b.curve.abs());
        a.slope > limit && b.slope > limit
    };
    let mut q = evaluate(w(start))?;
    let mut best = q.exported.clone();
    let mut exports = BTreeMap::from([(start.to_bits(), q.clone())]);
    let (mut left, mut right) = (None, None);
    let mut witness = None;
    let mut iterations = 0;
    let mut cause = "wider density refinement did not resolve a connected pressure bracket";
    while iterations < MAX && q.slope > W::ZERO {
        let residual = q.pressure - w(target);
        if residual <= W::ZERO {
            left = Some(q.rho)
        }
        if residual >= W::ZERO {
            right = Some(q.rho)
        }
        let mut next = q.rho - residual / q.slope;
        let mut adjacent = false;
        if let (Some(l), Some(h)) = (left, right) {
            if !(next > l && next < h) {
                next = (l + h) * w(HALF)
            }
            adjacent = l.checked_f64()?.next_up() == h.checked_f64()?;
        }
        let mut published = |r: f64| -> Result<WidePoint, Failure> {
            if let Some(cached) = exports.get(&r.to_bits()) {
                return Ok(cached.clone());
            }
            let s = evaluate(w(r))?;
            if s.slope > W::ZERO
                && (s.exported.pressure - target).abs() < (best.pressure - target).abs()
            {
                best = s.exported.clone()
            }
            exports.insert(r.to_bits(), s.clone());
            Ok(s)
        };
        let rho = q.rho.checked_f64()?;
        if next.checked_f64()? == rho || adjacent {
            let center = published(rho)?;
            if center.pressure == w(target) {
                best = center.exported;
                cause = "";
                break;
            }
            let neighbor = if center.pressure < w(target) {
                rho.next_up()
            } else {
                rho.next_down()
            };
            if !interval.contains(neighbor) {
                break;
            }
            require_polar_interval(p, t, x, rho.min(neighbor), rho.max(neighbor))?;
            let other = published(neighbor)?;
            let (a, b) = if rho < neighbor {
                (&center, &other)
            } else {
                (&other, &center)
            };
            if a.pressure <= w(target) && b.pressure >= w(target) && connected(a, b) {
                let (lo, hi) = (&a.exported, &b.exported);
                let l = pressure_closure(lo, rt, target, tol);
                let h = pressure_closure(hi, rt, target, tol);
                let left_best = l.signed_residual_pa.abs() <= h.signed_residual_pa.abs();
                let use_left = if l.requested_tolerance_met != h.requested_tolerance_met {
                    l.requested_tolerance_met
                } else {
                    left_best
                };
                best = if use_left { lo } else { hi }.clone();
                cause = "";
                if !l.requested_tolerance_met && !h.requested_tolerance_met {
                    witness = pressure_witness(lo, hi, rt, target, tol, None);
                    if witness.is_none() {
                        cause = "wider pressure uncertainty or local pressure step leaves the density floor unresolved"
                    }
                }
                break;
            }
            next = other.rho;
        }
        if next < w(interval.lower) || next > w(interval.upper) || next == q.rho {
            break;
        }
        let public = next.checked_f64()?;
        require_polar_interval(p, t, x, rho.min(public), rho.max(public))?;
        let trial = if next == w(public) {
            published(public)?
        } else {
            evaluate(next)?
        };
        if !connected(&q, &trial) {
            break;
        }
        q = trial;
        iterations += 1;
    }
    if iterations == MAX {
        cause = "wider density refinement reached its iteration limit"
    }
    best.first_numerical_failure = first;
    Ok(PressureRefinement {
        point: best,
        witness,
        iterations,
        cause: cause.into(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{HelmholtzModel, surface::asl_record::PropertyAslRecord};
    use epcsaft_core::parameters::{
        ElectrolyteForm, ElectrostaticMixing, FixedParameters, IonMixing, IonMixingKernel,
        IonicDispersion, PermittivityForm, PolarFamily,
    };
    use std::sync::Arc;

    fn brine() -> HelmholtzModel {
        PropertyAslRecord::decode(include_str!(
            "../../../../../tests/fixtures/asl/property.v5.txt"
        ))
        .unwrap()
        .model
        .build_model()
        .unwrap()
    }

    fn fluid(charges: &[i32]) -> Parameters {
        let n = charges.len();
        Parameters {
            fixed: Arc::new(FixedParameters {
                charge_number: charges.to_vec(),
                molar_mass_kg_per_mol: vec![0.018; n],
                ..Default::default()
            }),
            segment_count: vec![2.; n],
            sigma_constant: vec![3.8; n],
            dispersion_energy_over_k: vec![200.; n],
            k_ij: vec![0.; n * n],
            l_ij: vec![0.; n * n],
            packing_diameter_angstrom: vec![0.; n],
            ..Default::default()
        }
    }

    #[test]
    fn wider_roundoff_includes_local_association() {
        let mut p = fluid(&[0]);
        p.segment_count[0] = 1000.;
        let f = Arc::make_mut(&mut p.fixed);
        f.site_component = vec![0, 0];
        f.site_multiplicity = vec![500, 500];
        f.association_active = vec![0, 1, 1, 0];
        p.association_energy_over_k = vec![0., 2000., 2000., 0.];
        p.association_volume = vec![0., 0.02, 0.02, 0.];
        let t = 450.;
        let mut ws = DensityWorkspace::default();
        let rho = density_root(
            &p,
            &Default::default(),
            t,
            1e5,
            &[1.],
            DensityRequest {
                branch: DensityBranch::Liquid,
                ..Default::default()
            },
            &mut ws,
        )
        .unwrap()
        .molar_density;
        let mut path = VolumePath::new(Series::from_f64(t), amounts(&[1.]), constants(&p));
        ordinary(&mut path, t, rho).unwrap();
        let last = path.scratch().last.as_deref().unwrap();
        let scale = residual_volume_terms(last)
            .into_iter()
            .map(f64::abs)
            .sum::<f64>();
        let association = last.association.derivative(1).abs();
        let q = wider_pressure(&p, t, rho, &[1.], &mut ws).unwrap();
        let n_eps = 16. * W::EPSILON.checked_f64().unwrap();
        let factor = n_eps / (1. - n_eps) * R * t;
        let lower = factor * (rho + scale) * (1. - 1e-6);
        let half_ulp = (q.pressure.abs().next_up() - q.pressure.abs()) * HALF;
        println!(
            "rho={rho} association={} scale={} u={} site={} lower={lower}",
            R * t * association,
            R * t * (rho + scale),
            q.uncertainty,
            q.site_uncertainty
        );
        // The public pressure rounding alone cannot mask a missing site term.
        assert!(factor * (rho + scale - association) + half_ulp < lower);
        assert!(q.uncertainty - q.site_uncertainty >= lower);
    }

    #[test]
    fn residual_volume_terms_cover_each_assembled_contribution() {
        let mut seen = [false; 7];
        let mut check = |name: &str, p: &Parameters, x: &[f64], slots: &[usize]| {
            let t = 298.15;
            let mut path = VolumePath::new(Series::from_f64(t), amounts(x), constants(p));
            ordinary(&mut path, t, 1024.).unwrap();
            let last = path.scratch().last.as_deref().unwrap();
            let terms = residual_volume_terms(last);
            let scale = terms.into_iter().map(f64::abs).sum::<f64>();
            let bound = policy::DENSITY_STRUCTURE_ROUNDOFF.value * scale;
            let error = (terms.into_iter().sum::<f64>() - last.residual.derivative(1)).abs();
            println!("{name}: terms={terms:?} error={error} bound={bound}");
            assert!(error <= bound, "{name}");
            for &k in slots {
                assert!(terms[k].abs() > bound, "{name}: slot {k}");
                seen[k] = true;
            }
        };
        let salt = brine();
        let x = [0.98, 0.01, 0.01];
        check("brine", salt.parameters(), &x, &[0, 1, 2, 4]);

        let mut polar = fluid(&[0]);
        let f = Arc::make_mut(&mut polar.fixed);
        f.polar_family = PolarFamily::DipoleDipole.into();
        f.dipole_count = vec![1.];
        polar.dipole_moment_dipole_unit = vec![1.];
        check("dipolar", &polar, &[1.], &[5]);

        let mut born = salt.parameters().clone();
        let f = Arc::make_mut(&mut born.fixed);
        f.electrolyte_form = ElectrolyteForm::ScreeningCharging.into();
        f.permittivity_form = PermittivityForm::DensityTemperature.into();
        f.solvation_factor = vec![1.; 3];
        born.ionic_region_relative_permittivity = 15.;
        born.dielectric_temperature_k = vec![600., 0., 0.];
        born.dielectric_volume_m3_per_mol = vec![0.0015, 0., 0.];
        born.charging_diameter_angstrom = vec![0., 3.445, 4.1];
        check("Born", &born, &x, &[3]);

        let mut mixed = fluid(&[0, 1, 1, -1]);
        let f = Arc::make_mut(&mut mixed.fixed);
        f.electrolyte_form = ElectrolyteForm::Screening.into();
        f.permittivity_form = PermittivityForm::IonSuppression.into();
        f.relative_permittivity = vec![78., 0., 0., 0.];
        f.ionic_dispersion = IonicDispersion::AllIonPairs.into();
        f.cation_mixing.push(IonMixing {
            participants: [0, 1, 2, -1],
            kernel: IonMixingKernel::X,
            form: ElectrostaticMixing::None,
            reference_density_kg_per_m3: 1024. * 0.75 * f.molar_mass_kg_per_mol[0],
            ..Default::default()
        });
        mixed.packing_diameter_angstrom = vec![0., 2.6, 2.6, 2.6];
        mixed.screening_diameter_angstrom = vec![0., 2.7, 2.7, 2.7];
        mixed.ion_suppression_coefficient = vec![0., 1.7, 1.7, 1.7];
        mixed.cation_pair_mixing = vec![0.4];
        check(
            "cation mixing",
            &mixed,
            &[0.75, 0.0625, 0.0625, 0.125],
            &[6],
        );
        assert!(seen.into_iter().all(|v| v));
    }

    #[test]
    fn isotherm_matches_labelled_volume_axes_across_packing_and_cancellation() {
        let model = brine();
        let (t, x) = (298.15, [0.98, 0.01, 0.01]);
        let mut p = model.parameters().clone();
        let mut ws = DensityWorkspace::default();
        let cap = density_bounds(&p, t, 1e5, &x, &mut ws)
            .unwrap()
            .geometric_cap;
        let liquid = model
            .density_root(
                t,
                1.,
                &x,
                DensityRequest {
                    branch: DensityBranch::Liquid,
                    ..Default::default()
                },
            )
            .unwrap()
            .molar_density;
        for density_dependent in [false, true] {
            if density_dependent {
                std::sync::Arc::make_mut(&mut p.fixed).permittivity_form =
                    PermittivityForm::DensityTemperature.into();
                p.dielectric_temperature_k = vec![600., 0., 0.];
                p.dielectric_volume_m3_per_mol = vec![0.0015, 0., 0.];
            }
            let mut path = VolumePath::new(Series::from_f64(t), amounts(&x), constants(&p));
            for rho in [20., liquid, cap * 0.999999, liquid] {
                let q = ordinary(&mut path, t, rho).unwrap();
                if !density_dependent && rho == liquid {
                    assert!(pressure_cancellation(q.pressure, q.uncertainty));
                }
                let state = State::new(
                    Jet::<f64, 8>::from_f64(t),
                    Jet::seed(1. / rho, &[1.; 3]),
                    amounts(&x),
                );
                let phi = energy(&state, &constants(&p), &mut Default::default())
                    .unwrap()
                    .residual;
                let rt = R * t;
                let a = phi.get(1);
                let b = phi.get(3) / rho.powi(2);
                let c = phi.mixed() / rho.powi(4);
                // Compare on the contributing scales, including cancellation
                // of ideal and residual pressure at the low-pressure liquid.
                for (got, reference, scale) in [
                    (q.pressure, rt * (rho - a), rt * (rho + a.abs())),
                    (q.slope, rt * (1. + b), rt * (1. + b.abs())),
                    (
                        q.curvature,
                        -rt * (c + 2. * b / rho),
                        rt * (c.abs() + 2. * b.abs() / rho),
                    ),
                ] {
                    assert!(
                        (got - reference).abs() <= 1e-12 * scale,
                        "{rho}: {got} vs {reference}"
                    );
                }
            }
        }
    }

    #[test]
    fn third_site_coefficient_carries_the_finite_defect_and_correction_chain() {
        let mut p = brine().parameters().clone();
        // Couple both sites to defeat the exact reciprocal-pair reduction,
        // then accept a deliberately loose mass-action center.
        std::sync::Arc::make_mut(&mut p.fixed)
            .association_active
            .fill(1);
        p.association_energy_over_k.fill(1800.);
        p.association_volume.fill(0.03);
        let loose = policy::Tolerance {
            value: 1e-3,
            ..policy::ASSOCIATION_RESIDUAL
        };
        for corrected in [false, true] {
            if corrected {
                std::sync::Arc::make_mut(&mut p.fixed).site_correction = vec![1, 0];
            }
            let mut path = VolumePath::new(
                Series::from_f64(300.),
                amounts(&[0.98, 0.01, 0.01]),
                constants(&p),
            )
            .with_association_criterion(loose);
            let v = 1. / 40000.;
            path.residual(Series::seed(v, v)).unwrap();
            let w = path.scratch();
            let (a, g) = (&w.association, &w.geometry);
            let mut truncated = a.sites.clone();
            for y in &mut truncated {
                y.set(3, 0.);
            }
            let mut rows = association::Products::default();
            association::products(g.r, &g.x, &p.fixed, &truncated, &a.delta, &mut rows);
            let without =
                association::energy(&g.x, &p.fixed, &truncated, &rows, [Series::ZERO; 2]).get(3);
            let gradient = association::site_gradient(
                Series::ONE,
                g.r,
                &g.x,
                &p.fixed,
                &a.sites,
                &a.delta,
                [Series::ZERO; 2],
            );
            let chain: f64 = gradient
                .iter()
                .zip(&a.sites)
                .map(|(d, y)| d.center() * y.get(3))
                .sum();
            let full = w.last.as_ref().unwrap().association.get(3);
            assert!(
                chain.abs() > 1e-12 * full.abs(),
                "chain={chain} full={full}"
            );
            assert!((full - (without + chain)).abs() <= 1e-12 * full.abs().max(1.));
        }
    }

    #[test]
    fn reused_search_matches_fresh_roots_after_rebinding_and_refusals() {
        let first = brine();
        let mut params = first.parameters().clone();
        params.dispersion_energy_over_k[0] *= 1.02;
        let mut options = SolverOptions::default();
        options
            .set(
                SolverOption::Association,
                2. * policy::ASSOCIATION_RESIDUAL.value,
            )
            .unwrap();
        let second = HelmholtzModel::with_options(params.clone(), vec![], None, options).unwrap();
        let mut ws = crate::Workspace::default();
        let request = DensityRequest {
            branch: DensityBranch::Liquid,
            sibling: true,
            ..Default::default()
        };
        let x = [0.98, 0.01, 0.01];
        let compare = |a: DensityRoot, b: DensityRoot| {
            assert_eq!(a.molar_density.to_bits(), b.molar_density.to_bits());
            assert_eq!(a.branch, b.branch);
            assert_eq!(a.pressure_residual.to_bits(), b.pressure_residual.to_bits());
            assert_eq!(a.convergence.evaluations, b.convergence.evaluations);
            assert_eq!(a.convergence.stop, b.convergence.stop);
            assert_eq!(
                a.sibling.unwrap().molar_density,
                b.sibling.unwrap().molar_density
            );
        };
        ws.density
            .reuse_isotherm_samples(Some(first.association_plan()));
        for (model, t, composition) in [
            (&first, 298.15, x),
            (&first, 298.15, x),
            (&first, 305., x),
            (&first, 305., [1., 0., 0.]),
            (&second, 305., x),
            (&first, 298.15, x),
        ] {
            let root = model
                .density_root_with_workspace(t, 1e5, &composition, request, &mut ws)
                .unwrap();
            let mut fresh = crate::Workspace::default();
            compare(
                root,
                model
                    .density_root_with_workspace(t, 1e5, &composition, request, &mut fresh)
                    .unwrap(),
            );
            assert_eq!(
                ws.density.wider_evaluations,
                fresh.density.wider_evaluations
            );
            assert_eq!(
                ws.density
                    .volume
                    .as_ref()
                    .unwrap()
                    .path
                    .scratch()
                    .association
                    .criterion,
                Some(model.solver_options().criterion(SolverOption::Association))
            );
        }
        assert!(
            first
                .density_root_with_workspace(298.15, -1., &x, request, &mut ws)
                .is_err()
        );
        let opts = first.solver_options();
        let report = density_diagnostics(
            &params,
            opts,
            298.15,
            1e5,
            &x,
            &DensityDiagnosticRequest {
                max_evaluations: 1,
                nodes: vec![1., 2., 3.],
                ..Default::default()
            },
            &mut ws.density,
        )
        .unwrap();
        assert_eq!(report.evaluations, 1);
        assert_eq!(report.stop, "density diagnostic budget exhausted");
        for energy in [340., 345.] {
            params.dispersion_energy_over_k[0] = energy;
            compare(
                density_root(&params, opts, 298.15, 1e5, &x, request, &mut ws.density).unwrap(),
                density_root(
                    &params,
                    opts,
                    298.15,
                    1e5,
                    &x,
                    request,
                    &mut Default::default(),
                )
                .unwrap(),
            );
        }
        compare(
            first
                .density_root_with_workspace(298.15, 1e5, &x, request, &mut ws)
                .unwrap(),
            first.density_root(298.15, 1e5, &x, request).unwrap(),
        );
    }
}
