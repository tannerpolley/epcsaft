//! Independent single-structure onsets and fixed-state competition (ADR 0013).
use super::*;
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CageSelection {
    Selected,
    Rejected,
    Undecided,
    SolveFailed,
}

pub struct CageOnset {
    pub result: EquilibriumResult,
    pub selection: CageSelection,
    /// A_H/(RT) at this onset. None denotes an unavailable competitor evaluation.
    pub competitors: BTreeMap<String, Option<f64>>,
}

/// Each candidate owns its solve ledger, including nested work and monitor evaluations.
/// Sorting by identifier makes the returned order independent of declaration order.
pub fn cage_onsets(
    model: &crate::compile::CompiledModel,
    topology: &DeclaredTopology,
    mut inputs: DeclaredInputs,
) -> Result<Vec<CageOnset>> {
    let mut candidates = std::mem::take(&mut inputs.solids);
    candidates.sort_by(|a, b| a.dissolution.name.cmp(&b.dissolution.name));
    require(
        !candidates.is_empty()
            && candidates
                .iter()
                .all(|s| s.cage.is_some() && s.amount == AmountKind::Saturated),
        "cage onsets require Saturated cage hydrates",
    )?;
    require(
        candidates
            .windows(2)
            .all(|s| s[0].dissolution.name != s[1].dissolution.name),
        "duplicate cage hydrate identifier",
    )?;
    let compile =
        |a| crate::compile::compile_declared(model, &DeclaredProblem::new(topology.clone(), a)?);
    let mut onsets = Vec::new();
    for target in &candidates {
        inputs.solids = vec![target.clone()];
        // EquilibriumResult owns a compiled system, including the solid's
        // standard state. For a refused seed, validate the entire declaration
        // at the nearest in-range point solely to construct the empty record.
        // Never solve there or publish that point as an onset.
        let (c, refusal) = match compile(inputs.clone()) {
            Ok(c) => (c, None),
            Err(error) => {
                let mut record = inputs.clone();
                let spec = &mut record.specification;
                let (lo, hi) = target.cage_temperature_bounds();
                let changed_t = bound_record_seed(&mut spec.temperature, lo, hi);
                let changed_p = bound_record_seed(
                    &mut spec.pressure,
                    target.pressure_min_pa.unwrap_or(0.),
                    target.pressure_max_pa.unwrap_or(f64::INFINITY),
                );
                if !changed_t && !changed_p {
                    return Err(error);
                }
                (compile(record)?, Some(error))
            }
        };
        let mut limits = DriverLimits::new(&inputs.limits);
        let mut result = match refusal {
            Some(error) => Err(error),
            None => continue_compiled(&c, &StartPoint::default(), &mut PounceBackend, &mut limits),
        }
        .unwrap_or_else(|error| {
            let mut failed = EquilibriumResult::empty(&c);
            failed.failure = Some(error);
            failed
        });
        let mut competitors = BTreeMap::new();
        let mut selection = CageSelection::SolveFailed;
        if let Some(at) = result.state.as_ref().filter(|_| result.success) {
            selection = CageSelection::Selected;
            for other in &candidates {
                if other.dissolution.name == target.dissolution.name {
                    continue;
                }
                let (t, p) = (at.temperature, at.pressure);
                let mut monitor_affinity = || -> Result<f64> {
                    let mut fixed = inputs.clone();
                    fixed.solids = vec![other.clone()];
                    fixed.freeze_saturation();
                    fixed.specification.temperature = Intensive::Fixed(t);
                    fixed.specification.pressure = Intensive::Fixed(p);
                    let monitor = compile(fixed)?;
                    let point = result.lift_closed(&monitor, &[])?;
                    limits.evaluate()?;
                    let state = rows::prepare_point(&monitor, &point, Default::default())?;
                    let value = rows::solid_affinity(&monitor, &state, 0)?;
                    require(value.is_finite(), "nonfinite competitor affinity")?;
                    Ok(value)
                };
                let affinity = monitor_affinity().ok();
                if affinity.is_some_and(|value| value > inputs.policy.tolerances.row) {
                    selection = CageSelection::Rejected;
                } else if affinity.is_none() && selection != CageSelection::Rejected {
                    selection = CageSelection::Undecided;
                }
                competitors.insert(other.dissolution.name.clone(), affinity);
            }
        }
        result.work_consumed = limits.consumed;
        onsets.push(CageOnset {
            result,
            selection,
            competitors,
        });
    }
    Ok(onsets)
}

fn bound_record_seed(value: &mut Intensive, lo: f64, hi: f64) -> bool {
    let Some(seed) = value.seed().filter(|&v| positive(v)) else {
        return false;
    };
    if lo.is_nan() || hi.is_nan() || lo > hi || (lo..=hi).contains(&seed) {
        return false;
    }
    let bound = seed.clamp(lo, hi);
    *value = if value.is_free() {
        Intensive::Free(Some(bound))
    } else {
        Intensive::Fixed(bound)
    };
    true
}
