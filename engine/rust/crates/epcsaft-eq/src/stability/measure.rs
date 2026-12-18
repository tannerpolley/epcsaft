//! Value-only observations on an immutable, solved parent.
use super::trials::*;
use crate::{
    compile::CompiledSystem,
    driver::{DriverLimits, EquilibriumResult},
    nlp::{NlpBackend, PounceBackend},
    problem::*,
};
use epcsaft_core::numerical_policy as policy;
use epcsaft_props::HelmholtzModel;

/// Reconstruct caller compositions once for this model identity and temperature (K).
pub fn prepare_supplied_trials(
    model: &HelmholtzModel,
    t: f64,
    trials: &[PhaseSpec],
) -> Result<PreparedSuppliedTrials> {
    require(
        positive(t) && !trials.is_empty() && trials.iter().all(|p| !p.support.is_empty()),
        "invalid supplied bank or temperature",
    )?;
    let z = &model.parameters().fixed.charge_number;
    let points = trials.iter().map(|p| explicit_seed(p, z)).collect();
    Ok(PreparedSuppliedTrials {
        model: model.clone(),
        temperature: t,
        trials: trials.to_vec(),
        points,
    })
}
/// Evaluate every supplied point at the parent pressure without optimizing it.
/// Standard uncertainties are dimensionless, in species order.
pub fn supplied_trial_measure(
    c: &CompiledSystem,
    result: &EquilibriumResult,
    trials: &PreparedSuppliedTrials,
    standard_uncertainty_over_rt: &[f64],
) -> Result<(StabilityReport, bool)> {
    require(
        std::ptr::eq(model(c)?.parameters(), trials.model.parameters()),
        "prepared trial model mismatch",
    )?;
    require(
        !trials.is_empty() && trials.len() == trials.points.len(),
        "prepared trial count mismatch",
    )?;
    let Some(at) = &result.state else {
        return Ok((
            StabilityReport {
                message: "parent state unavailable".into(),
                ..Default::default()
            },
            false,
        ));
    };
    require(
        at.temperature.to_bits() == trials.temperature.to_bits(),
        "prepared trial temperature mismatch",
    )?;
    let o = StabilityOptions {
        trials: Some(trials.trials.clone()),
        mode: StabilitySearchMode::Supplied,
        standard_uncertainty_over_rt: standard_uncertainty_over_rt.to_vec(),
        ..Default::default()
    };
    let r = run(
        &mut PounceBackend,
        c,
        result,
        &o,
        &mut DriverLimits::default(),
        None,
        Some(trials),
    )?;
    let available = r.supplied_available(trials.len());
    Ok((r, available))
}

fn projection(
    c: &CompiledSystem,
    r: &StabilityReport,
    small: &StabilityTrial,
    large: &StabilityTrial,
) -> Option<&'static str> {
    let mut x = large.composition.clone();
    let z = &c.model().helmholtz()?.parameters().fixed.charge_number;
    let mut omitted = 0.;
    let mut ions = 0.;
    for (i, w) in x.iter_mut().enumerate() {
        if !small.phase.support.contains(&i) {
            omitted += *w;
            ions += *w * f64::from(z[i]).abs();
            *w = 0.;
        }
    }
    let n = x.iter().sum::<f64>();
    for w in &mut x {
        *w /= n;
    }
    if !positive(n)
        || omitted
            .max(ions)
            .max(charge(&x, z).abs())
            .max((x.iter().sum::<f64>() - 1.).abs())
            > policy::COMPOSITION_SUM_TOLERANCE.value
    {
        return Some("omitted species exceed composition or charge resolution");
    }
    let mut value = 0.;
    for (i, v) in x.iter_mut().enumerate() {
        *v -= large.composition[i];
        value += v.abs()
            * ((r.standard_over_rt[i] - r.plane_over_rt[i]).abs()
                + r.plane_uncertainty_over_rt[i]
                + f64::EPSILON * r.plane_over_rt[i].abs());
    }
    for k in 0..c.rank() {
        let row = c.b().row(k);
        if dot(row, &x).abs() > policy::ADDITION_MATERIAL_BALANCE.value * norm(row).max(1.) {
            return Some("omitted species change conserved inventory");
        }
    }
    let resolution = small.quantities["numerical_plane_value_error_over_rt"]
        + large.quantities["numerical_plane_value_error_over_rt"];
    (value > resolution).then_some("omitted species exceed tangent-plane value resolution")
}
/// Dimensionless minimum TPD/RT, or zero for a resolved finite no-descent
/// verdict. A nonempty event precludes a unique smooth action.
pub fn stability_measure(
    backend: &mut dyn NlpBackend,
    c: &CompiledSystem,
    result: &EquilibriumResult,
    options: &ObservationTrials,
    work: &mut DriverLimits,
) -> Result<StabilityMeasure> {
    let o = StabilityOptions {
        mode: StabilitySearchMode::Fitting,
        trials: options.trials.clone(),
        trial_budget: options.trial_budget,
        standard_uncertainty_over_rt: options.standard_uncertainty_over_rt.clone(),
        ..Default::default()
    };
    let mut m = StabilityMeasure {
        report: stability_test(backend, c, result, &o, work)?,
        options: options.clone(),
        ..Default::default()
    };
    let r = &m.report;
    if !r.completed || r.trials.is_empty() {
        m.cause = "incomplete trial schedule".into();
        return Ok(m);
    }
    for (j, t) in r.trials.iter().enumerate() {
        if let Some(&v) = t.quantities.get("tpd_over_rt")
            && m.raw_minimum.is_none_or(|w| v < w)
        {
            m.raw_minimum = Some(v);
            m.minimizing_trial = Some(j);
        }
        if t.quantities.get("optimizer_success") != Some(&1.)
            || (!t.resolved_descent && t.evidence != "no_resolved_descent")
            || !t
                .quantities
                .contains_key("plane_value_error_estimate_over_rt")
        {
            m.cause = format!("undetermined trial {j}: {} {}", t.evidence, t.message);
        }
    }
    if let Some(e) = &r.projection_failure {
        m.cause = format!("parent plane uncertainty unavailable: {e}");
    }
    if !m.cause.is_empty() {
        return Ok(m);
    }
    let best = &r.trials[m.minimizing_trial.unwrap()];
    let err = |t: &StabilityTrial| t.quantities["plane_value_error_estimate_over_rt"];
    m.uncertainty = Some(err(best));
    for (j, t) in r.trials.iter().enumerate() {
        if t.quantities["tpd_over_rt"] - m.raw_minimum.unwrap() <= err(t) + err(best) {
            m.minima.push(j);
            m.coincident_supports |= t.phase.support != best.phase.support;
        }
    }
    if r.no_descent_in_trial_set {
        m.value = Some(0.);
        m.available = true;
    }
    for (k, &i) in m.minima.iter().enumerate() {
        let a = &r.trials[i];
        if a.pivot_only
            || (m.coincident_supports
                && (a.quantities["reconstructed_stationarity_residual"]
                    > c.inputs().policy.tolerances.row
                    || a.quantities["trial_identity_defect_over_rt"].abs()
                        > a.quantities["numerical_plane_value_error_over_rt"]))
        {
            m.event = "stationarity unavailable at reconstructed trial minimum".into();
            break;
        }
        for &j in &m.minima[..k] {
            let b = &r.trials[j];
            let (low, high) = if a.phase.support.len() <= b.phase.support.len() {
                (a, b)
            } else {
                (b, a)
            };
            if !coincident(a, b)
                || a.quantities.get("root_density_side") != b.quantities.get("root_density_side")
                || !low
                    .phase
                    .support
                    .iter()
                    .all(|i| high.phase.support.contains(i))
            {
                m.event = "distinct stationary minima have overlapping value intervals".into();
                break;
            }
            if low.phase.support != high.phase.support
                && let Some(cause) = projection(c, r, low, high)
            {
                m.event = cause.into();
                break;
            }
        }
        if !m.event.is_empty() {
            break;
        }
    }
    if !m.available {
        if m.event.is_empty() {
            m.available = true;
            m.value = m.raw_minimum;
        } else {
            m.cause = m.event.clone();
        }
    }
    Ok(m)
}
