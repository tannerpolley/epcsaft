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
    /// A_H/(RT) at this onset. None denotes a competitor outside its domain.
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
        let c = compile(inputs.clone())?;
        let mut limits = DriverLimits::new(&inputs.limits);
        let mut result =
            continue_compiled(&c, &StartPoint::default(), &mut PounceBackend, &mut limits)?;
        let mut competitors = BTreeMap::new();
        let mut selection = CageSelection::SolveFailed;
        if let Some(at) = result.state.as_ref().filter(|_| result.success) {
            selection = CageSelection::Selected;
            for other in &candidates {
                if other.dissolution.name == target.dissolution.name {
                    continue;
                }
                let (t, p) = (at.temperature, at.pressure);
                let (lo, hi) = other.cage_temperature_bounds();
                let affinity = if !(lo..=hi).contains(&t)
                    || other.pressure_min_pa.is_some_and(|v| p < v)
                    || other.pressure_max_pa.is_some_and(|v| p > v)
                {
                    if selection != CageSelection::Rejected {
                        selection = CageSelection::Undecided;
                    }
                    None
                } else {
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
                    if value > inputs.policy.tolerances.row {
                        selection = CageSelection::Rejected;
                    }
                    Some(value)
                };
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
