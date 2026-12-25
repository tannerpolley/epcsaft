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

pub(super) fn absent_columns(
    c: &CompiledSystem,
    i: usize,
) -> impl Iterator<Item = (usize, &Coordinate)> {
    c.layout().columns().iter().enumerate().filter(move |&(_, col)| {
        !matches!(col, Coordinate::SolidAmount(k) | Coordinate::LogCageFraction(k, ..) if *k == i)
    })
}

impl EquilibriumResult {
    /// A solved zero pin already contains the fluid coordinates and material
    /// multipliers. The driver adds cage coordinates only after reclassification.
    pub fn absent_hydrate_start(&self, target: &CompiledSystem) -> Option<StartPoint> {
        let i = target.inputs().free_cage()?;
        if self.compiled.free_cage_declaration() != Some(i)
            || self.compiled.solids()[i].column.is_some()
            || !self.success
        {
            return None;
        }
        absent_columns(target, i)
            .map(|(_, col)| col)
            .eq(self.compiled.layout().columns())
            .then(|| StartPoint::coordinates(self.coordinates().to_vec()))
    }
}

/// Trial fluid inventory after a water-rich liquid has largely entered the
/// lattice. Retain vapor-level water in the remaining fluid, and extrapolate
/// each nonwater species' liquid/vapor enrichment once to seed the new liquid.
pub(super) fn net_inventory(
    c: &CompiledSystem,
    at: &PhasePoint,
    water: usize,
    uptake: &[f64],
    cap: f64,
) -> Result<Option<(CompiledSystem, f64)>> {
    let [a, b] = c.phases() else { return Ok(None) };
    if a.kind == b.kind
        || a.amount != AmountKind::Free
        || b.amount != AmountKind::Free
        || !c.topology().compartments().is_empty()
        || !c.topology().titrants().is_empty()
    {
        return Ok(None);
    }
    let v = usize::from(b.kind == PhaseKind::Vapor);
    let y = &at.phases[v].composition;
    let x = &at.phases[1 - v].composition;
    let h = (c.n_feed()[water] - y[water] * c.feed_total())
        / (1. - y[water] * uptake.iter().sum::<f64>());
    if !(h > 0. && h < cap) {
        return Ok(None);
    }
    let mut inputs = c.inputs().clone();
    inputs.feed.kind = FeedKind::Amounts;
    inputs.feed.values = c
        .n_feed()
        .iter()
        .zip(uptake)
        .map(|(n, q)| n - h * q)
        .collect();
    let mut phases = c.phases().to_vec();
    let support = &phases[1 - v].support;
    if !support.contains(&water) || support.iter().any(|&j| !positive(y[j])) {
        return Ok(None);
    }
    let mut weights = support
        .iter()
        .map(|&j| if j == water { 0. } else { x[j] * x[j] / y[j] })
        .collect::<Vec<_>>();
    let sum = weights.iter().sum::<f64>();
    if !positive(sum) {
        return Ok(None);
    }
    for (&j, w) in support.iter().zip(&mut weights) {
        *w = if j == water {
            y[j]
        } else {
            *w / sum * (1. - y[water])
        };
    }
    phases[1 - v].composition_guess = weights;
    phases[v].composition_guess = phases[v].support.iter().map(|&j| y[j]).collect();
    for phase in &mut phases {
        phase.packing_guess = None;
    }
    let top = DeclaredTopology::new(phases.remove(0), phases)?;
    let problem =
        DeclaredProblem::new(top, inputs)?.with_solid_calorics(c.solid_calorics().to_vec())?;
    Ok(Some((
        crate::compile::compile_declared(c.model(), &problem)?,
        h,
    )))
}
