//! Connected pure isotherm scans. A missing loop seeds a critical solve only
//! when the next declared cut contains the corresponding slope minimum.
use crate::{
    boundary::{boundary_start, correct, densities, refused},
    comparison::*,
    driver::*,
    nlp::PounceBackend,
    problem::*,
    pure_saturation::critical_system,
    rows,
    sensitivity::{equilibrium_numerical_estimates, project_numerical_estimate},
};
use epcsaft_core::numerical_policy as policy;
use epcsaft_props::{HelmholtzModel, density::*};

pub struct DensityPathologyIsotherm {
    pub temperature_k: f64,
    pub diagnostics: DensityDiagnostics,
}
impl DensityPathologyIsotherm {
    pub fn loop_pairs(&self) -> &[DensityLoopPair] {
        &self.diagnostics.loop_pairs
    }
}
#[derive(Default)]
pub struct DensityPathologyCriticalCandidate {
    pub temperature_bracket_k: [f64; 2],
    pub source_fold_indices: [usize; 2],
    pub result: Option<EquilibriumResult>,
    pub confirmed: bool,
    pub cause: String,
    pub temperature_estimate: NumericalEstimate,
    pub density_estimate: NumericalEstimate,
}
#[derive(Default)]
pub struct DensityPathologyReport {
    pub probe_pressure_pa: f64,
    pub isotherms: Vec<DensityPathologyIsotherm>,
    pub critical_candidates: Vec<DensityPathologyCriticalCandidate>,
    pub additional_dense_loop: bool,
    pub multiple_critical_points: bool,
    pub partial: bool,
    pub stop: &'static str,
}

pub fn vanished_loop(
    down: &DensityDiagnosticPoint,
    up: &DensityDiagnosticPoint,
    upper: &DensityPathologyIsotherm,
) -> Option<[f64; 2]> {
    let d = &upper.diagnostics;
    let (lo, hi) = (down.packing_fraction, up.packing_fraction);
    for pair in &d.loop_pairs {
        if d.spinodals.get(pair.downward_fold)?.packing_fraction <= hi
            && d.spinodals.get(pair.upward_fold)?.packing_fraction >= lo
        {
            return None;
        }
    }
    let mut iter = d.samples.iter().filter(|p| p.declared);
    let mut left = iter.next()?;
    for p in iter {
        if p.linked
            && left.mechanical_sign > 0
            && p.mechanical_sign > 0
            && left.pressure_density_curvature < 0.
            && p.pressure_density_curvature > 0.
            && left.packing_fraction <= hi
            && p.packing_fraction >= lo
        {
            return Some([lo.min(left.packing_fraction), hi.max(p.packing_fraction)]);
        }
        left = p;
    }
    None
}

fn nodes(m: &HelmholtzModel, t: f64, p: f64) -> Result<Vec<f64>> {
    let domain = m.density_bounds(t, p, &[1.]).map_err(refused)?;
    let lo = policy::DENSITY_DIAGNOSTIC_LOWER.value;
    let hi = domain.geometric_cap * policy::DENSITY_UPPER_FRACTION.value;
    let n = policy::DENSITY_DIAGNOSTIC_NODES.value as usize - 1;
    let mut grid = (0..=n)
        .map(|i| (lo.ln() + (hi.ln() - lo.ln()) * i as f64 / n as f64).exp())
        .collect::<Vec<_>>();
    grid[0] = lo;
    grid[n] = hi;
    if !m.parameters().fixed.ideal_gas {
        // Dense packing sentinels of native properties/density.cpp.
        for eta in [
            0.480, 0.505, 0.530, 0.555, 0.580, 0.605, 0.630, 0.655, 0.680, 0.705, 0.730,
        ] {
            let rho = eta / domain.packing_coefficient;
            if lo < rho && rho < hi {
                grid.push(rho)
            }
        }
        grid.sort_by(f64::total_cmp);
        grid.dedup();
    }
    Ok(grid)
}
fn estimate(absolute: f64, chart: f64) -> NumericalEstimate {
    let available = absolute.is_finite() && chart.is_finite();
    NumericalEstimate {
        absolute,
        chart,
        available,
        resolved: available,
        cause: if available {
            ""
        } else {
            "nonfinite_projection"
        }
        .into(),
    }
}
impl DensityPathologyCriticalCandidate {
    fn solve(
        &mut self,
        m: &HelmholtzModel,
        p: f64,
        eta: f64,
        window: [f64; 2],
        w: &mut DriverLimits,
    ) -> Result<()> {
        let [lo, hi] = self.temperature_bracket_k;
        let t = (lo + hi) / 2.;
        let k = m.packing_fraction_coefficient(t, &[1.]).map_err(refused)?;
        let c = critical_system(m, t, p, eta / k)?;
        let r = self
            .result
            .insert(match crate::driver::structural_refusal(&c) {
                Some(r) => r,
                None => correct(&mut PounceBackend, &c, &boundary_start(&c)?, w)?,
            });
        if !r.success || !r.requested_tolerance_met || !r.converged {
            self.cause = r
                .failure
                .as_ref()
                .map(description)
                .unwrap_or_else(|| "critical endpoint unresolved".into());
            return Ok(());
        }
        if w.expired() {
            return Err(DeclaredError::Budget(None));
        }
        let at = r
            .state
            .as_ref()
            .ok_or_else(|| refused("missing critical state"))?;
        let (tc, rho) = (at.temperature, densities(at)[0]);
        let e = equilibrium_numerical_estimates(&r.action_state()).map_err(refused)?;
        let g = rows::critical_gradients(&c, at)?;
        let projected = project_numerical_estimate(&e, &g).map_err(refused)?;
        let dt = projected.radius[0] + f64::EPSILON * tc.abs();
        let chart = projected.radius[1] + f64::EPSILON;
        let drho = rho * chart.exp_m1();
        self.temperature_estimate = estimate(dt, dt);
        self.density_estimate = estimate(drho, chart);
        let coefficient = m.packing_fraction_coefficient(tc, &[1.]).map_err(refused)?;
        self.confirmed = self.temperature_estimate.resolved
            && self.density_estimate.resolved
            && lo < tc - dt
            && tc + dt < hi
            && window[0] < (rho - drho) * coefficient
            && (rho + drho) * coefficient < window[1];
        if !self.confirmed {
            self.cause =
                "critical temperature, packing neighborhood or uncertainty unresolved".into()
        }
        Ok(())
    }
    fn distinct(&self, other: &Self) -> bool {
        let state = |c: &Self| {
            let at = c.result.as_ref().unwrap().state.as_ref().unwrap();
            (at.temperature, densities(at)[0])
        };
        let (a, b) = (state(self), state(other));
        let different = |q, x, y, ea, eb| {
            compare_equilibrium_quantity(
                q,
                x,
                y,
                0.,
                ea,
                eb,
                Default::default(),
                ComparisonMode::EstimatedError,
            )
            .judgment
                == "failed"
        };
        different(
            Quantity::Linear,
            a.0,
            b.0,
            &self.temperature_estimate,
            &other.temperature_estimate,
        ) || different(
            Quantity::Positive,
            a.1,
            b.1,
            &self.density_estimate,
            &other.density_estimate,
        )
    }
}
pub fn density_pathology_report(
    model: &HelmholtzModel,
    temperature_nodes: &[f64],
    pressure: f64,
    density_request: &DensityDiagnosticRequest,
    limits: &EquilibriumWorkLimits,
) -> Result<DensityPathologyReport> {
    require(
        model.parameters().component_count() == 1,
        "density pathology report requires a pure model",
    )?;
    require(
        positive(pressure) && temperature_nodes.len() >= 2,
        "density pathology report requires a positive pressure and at least two temperature nodes",
    )?;
    require(
        temperature_nodes.iter().copied().all(positive)
            && temperature_nodes.windows(2).all(|p| p[0] < p[1]),
        "density pathology temperatures must be positive and strictly increasing",
    )?;
    check_limits(limits)?;
    let mut report = DensityPathologyReport {
        probe_pressure_pa: pressure,
        ..Default::default()
    };
    for &t in temperature_nodes {
        let mut request = density_request.clone();
        if request.nodes.is_empty() {
            request.nodes = nodes(model, t, pressure)?
        }
        let diagnostics = model
            .density_diagnostics(t, pressure, &[1.], &request)
            .map_err(refused)?;
        report.partial |= diagnostics.coverage == DensityDiagnosticCoverage::Incomplete;
        report.additional_dense_loop |= diagnostics
            .loop_pairs
            .iter()
            .any(|p| p.kind == DensityLoopKind::Secondary);
        report.isotherms.push(DensityPathologyIsotherm {
            temperature_k: t,
            diagnostics,
        });
    }
    let mut global = DriverLimits::new(limits);
    for cuts in report.isotherms.windows(2) {
        if cuts
            .iter()
            .any(|cut| cut.diagnostics.coverage == DensityDiagnosticCoverage::Incomplete)
        {
            continue;
        }
        let (lower, upper) = (&cuts[0], &cuts[1]);
        let folds = &lower.diagnostics.spinodals;
        for pair in lower.loop_pairs() {
            let (down, up) = (&folds[pair.downward_fold], &folds[pair.upward_fold]);
            let Some(window) = vanished_loop(down, up, upper) else {
                continue;
            };
            let mut candidate = DensityPathologyCriticalCandidate {
                temperature_bracket_k: [lower.temperature_k, upper.temperature_k],
                source_fold_indices: [pair.downward_fold, pair.upward_fold],
                ..Default::default()
            };
            let mut w = attempt_limits(limits, &global);
            if global.exhausted() || w.exhausted() {
                candidate.cause = "critical work budget exhausted".into()
            } else {
                let p = (down.pressure + up.pressure) / 2.;
                let eta = (down.packing_fraction + up.packing_fraction) / 2.;
                match candidate.solve(
                    model,
                    if p > 0. { p } else { pressure },
                    eta,
                    window,
                    &mut w,
                ) {
                    Err(e @ DeclaredError::DriverDefect(_)) => return Err(e),
                    Err(e) => candidate.cause = description(&e),
                    Ok(()) => {}
                }
                global.charge(Work {
                    attempts: 1,
                    iterations: w.consumed.iterations,
                    ..Default::default()
                });
            }
            report.partial |= !candidate.confirmed;
            report.multiple_critical_points |= candidate.confirmed
                && report
                    .critical_candidates
                    .iter()
                    .any(|old| old.confirmed && candidate.distinct(old));
            report.critical_candidates.push(candidate)
        }
    }
    report.stop = if report.partial {
        "partial"
    } else {
        "completed_declared_scan"
    };
    Ok(report)
}
