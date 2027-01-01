//! Immutable compilation of the admitted declaration. Effective supports and
//! reduced balances belong to the compiled system, never to the source request.
use crate::{
    activities::{self, NeutralReferenceReactionDiagnostic, StandardTerm},
    declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology, SolidCalorics, validate_common},
    feed::resolve_feed,
    inventory::{Inventory, InventoryError, Quantity, inventory_bounds},
    layout::{BalanceShape, Condition, Coordinate, Layout, RowKind},
    math::{FullPivLU, LuControls, Matrix, SimplexControls},
    problem::*,
    stoichiometry::{Stoichiometry, StoichiometryControls, product},
};
use crate::{
    declared::{PressureOffset, membrane::ChargeGauges},
    open::{MolalReference, ReferenceRequest, Titrant},
};
use epcsaft_core::{
    identity::exact_zero_dot,
    numerical_policy as policy,
    parameters::{PermittivityForm, density_temperature_ion_suppression},
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_props::{HelmholtzModel, actions::PropertyActionStatus};
use std::sync::Arc;

#[derive(Clone)]
pub(crate) struct OpenStandard {
    pub request: ReferenceRequest,
    pub center: Arc<MolalReference>,
    pub value: f64,
}

#[derive(Clone)]
pub enum CompiledModel {
    Helmholtz(HelmholtzModel),
    IdealGas,
    IdealMoleFraction,
    IdealMolarity {
        solution_volume_m3: f64,
        solvent_index: Option<usize>,
    },
}
impl CompiledModel {
    pub fn helmholtz(&self) -> Option<&HelmholtzModel> {
        if let Self::Helmholtz(m) = self {
            Some(m)
        } else {
            None
        }
    }
    pub fn kind(&self) -> ModelKind {
        match self {
            Self::Helmholtz(m) if !m.parameters().fixed.ideal_gas => ModelKind::Helmholtz,
            Self::IdealGas | Self::Helmholtz(_) => ModelKind::IdealGas,
            Self::IdealMoleFraction => ModelKind::IdealMoleFraction,
            Self::IdealMolarity { .. } => ModelKind::IdealMolarity,
        }
    }
    pub(crate) fn admits_charged_vapor(&self) -> bool {
        self.helmholtz().is_some_and(|m| {
            let form = m.parameters().fixed.permittivity_form;
            form.is(PermittivityForm::DensityTemperature)
                || form.is(PermittivityForm::DensityTemperatureSusceptibilitySuppression)
        })
    }
    pub(crate) fn check_vapor_support(&self, phase: &PhaseSpec, species: &[Species]) -> Result<()> {
        if phase.kind != PhaseKind::Vapor || self.admits_charged_vapor() {
            return Ok(());
        }
        for &i in &phase.support {
            let s = species
                .get(i)
                .ok_or_else(|| DeclaredError::InvalidInput("support index out of range".into()))?;
            if s.charge != 0 {
                let reason = match self
                    .helmholtz()
                    .map(|m| m.parameters().fixed.permittivity_form)
                {
                    Some(f) if f.is(PermittivityForm::DipolarPerturbation) => {
                        "explicit charged vapor under DipolarPerturbation is not numerically qualified"
                    }
                    Some(f) if f.is(PermittivityForm::DensityTemperatureIonSuppression) => {
                        "charged vapor requires a unit vacuum limit of permittivity"
                    }
                    _ => "charged vapor outside the condensed domain of the selected permittivity",
                };
                return Err(DeclaredError::InvalidInput(format!(
                    "vapor phase {} support contains charged component index {i} (z={}); {reason}",
                    phase.name, s.charge
                )));
            }
        }
        Ok(())
    }
    pub fn standard_state_id(&self) -> &'static str {
        match self {
            Self::IdealMoleFraction => activities::IDEAL_MOLE_FRACTION_STANDARD_STATE_ID,
            Self::IdealMolarity { .. } => activities::IDEAL_MOLARITY_STANDARD_STATE_ID,
            _ => activities::EOS_STANDARD_STATE_ID,
        }
    }
}

#[derive(Clone, Debug)]
pub struct CompiledSolid {
    pub column: Option<usize>,
    pub balance: Vec<f64>,
    pub log_k: f64,
    pub log_k_slope: Option<f64>,
    pub present: bool,
    pub reference: NeutralReferenceReactionDiagnostic,
}

#[derive(Clone)]
pub struct CompiledSystem {
    model: CompiledModel,
    problem: Option<DeclaredProblem>,
    inputs: DeclaredInputs,
    topology: DeclaredTopology,
    pub(crate) path: Option<crate::declared::PathCell>,
    condition: Option<Condition>,
    reaction_relaxed_split: bool,
    pub(crate) stability_trial: bool,
    n_feed: Vec<f64>,
    pub(crate) base_feed: Vec<f64>,
    pub(crate) extent_seed: Vec<f64>,
    pub(crate) open_standards: Vec<Option<OpenStandard>>,
    pub(crate) gauges: Option<ChargeGauges>,
    component_charges: Vec<Vec<f64>>,
    // Per-phase ordinal in the fixed-offset block followed by the rigid-volume block.
    pub(crate) compartment_slots: Vec<usize>,
    feed_composition: Vec<f64>,
    feed_total: f64,
    stoichiometry: Arc<Stoichiometry>,
    b: Matrix,
    balance: Vec<f64>,
    conserves_total_moles: bool,
    inventory_restrictions: Vec<Vec<f64>>,
    inventory_upper_bounds: Vec<f64>,
    declared_supports: Vec<Vec<usize>>,
    removed_species: Vec<usize>,
    conserved_traces: Vec<(usize, usize)>,
    layout: Layout,
    log_charge_rows: Vec<(usize, usize)>,
    charge_row: Vec<Option<usize>>,
    solids: Vec<CompiledSolid>,
    /// Retained on the pinned chart too, for solved-state action admission.
    pub(crate) free_cage_declaration: Option<usize>,
    solid_calorics: SolidCalorics,
    standard_gibbs: Vec<f64>,
    fixed_standard: Option<StandardTerm>,
    reference_diagnostics: Vec<NeutralReferenceReactionDiagnostic>,
    molar_targets: Vec<(TargetKind, f64)>,
    ideal_log_k: Vec<f64>,
}

fn invalid(cause: impl std::fmt::Debug) -> DeclaredError {
    DeclaredError::InvalidInput(format!("{cause:?}"))
}
pub(crate) fn lu_controls(matrix: &Matrix) -> LuControls {
    LuControls {
        pivot_tolerance: f64::EPSILON * matrix.rows().max(matrix.cols()) as f64,
        residual_tolerance: policy::COMPOSITION_SUM_TOLERANCE.value,
    }
}
fn rank(m: &Matrix) -> Result<usize> {
    Ok(FullPivLU::factor(m, lu_controls(m))
        .map_err(invalid)?
        .rank())
}

fn check_model(
    model: &CompiledModel,
    a: &DeclaredInputs,
    topology: &DeclaredTopology,
) -> Result<()> {
    require(model.kind() == a.model, "model kind mismatch")?;
    for (i, reaction) in a.reactions.iter().enumerate() {
        if let ReactionLaw::Correlation(c) = &reaction.law
            && reaction.reference.is_none()
            && c.standard_state_id != model.standard_state_id()
        {
            let label = if reaction.name.is_empty() {
                i.to_string()
            } else {
                reaction.name.clone()
            };
            return Err(DeclaredError::InvalidInput(format!(
                "reference-basis-mismatch in reaction {label}"
            )));
        }
    }
    require(
        a.species
            .iter()
            .all(|s| s.molar_mass_kg_per_mol.is_none_or(positive)),
        "invalid molar mass",
    )?;
    if let Some(m) = model.helmholtz() {
        let f = &m.parameters().fixed;
        require(
            a.species.len() == m.parameters().component_count()
                && a.species.iter().enumerate().all(|(i, s)| {
                    f.charge_number.get(i) == Some(&s.charge)
                        && s.molar_mass_kg_per_mol.is_none_or(|v| {
                            f.molar_mass_kg_per_mol
                                .get(i)
                                .is_none_or(|&w| !positive(w) || (w - v).abs() <= f64::EPSILON * w)
                        })
                }),
            "model component order, charges or molar masses disagree",
        )?;
        for phase in topology.phases() {
            model.check_vapor_support(phase, &a.species)?;
        }
    }
    if let CompiledModel::IdealMolarity {
        solution_volume_m3,
        solvent_index,
    } = model
    {
        require(
            positive(*solution_volume_m3)
                && solvent_index.is_none_or(|i| a.species.get(i).is_some_and(|s| s.charge == 0)),
            "invalid molarity volume or solvent",
        )?;
    }
    Ok(())
}

// Recover a candidate rational functional only if the original, unscaled
// reaction equations certify it exactly (stoichiometry.cpp).
fn conserved(mut row: Vec<f64>, reactions: &[ReactionSpec]) -> Result<Vec<f64>> {
    let valid = |v: &[f64]| {
        reactions
            .iter()
            .all(|r| exact_zero_dot(&r.stoichiometry, v).unwrap_or(false))
    };
    if !valid(&row) {
        let cutoff = f64::EPSILON.sqrt() * row.iter().map(|v| v.abs()).fold(0., f64::max);
        let scale = row
            .iter()
            .map(|v| v.abs())
            .filter(|&v| v > cutoff)
            .fold(f64::INFINITY, f64::min);
        require(positive(scale), "invalid conserved functional")?;
        for v in &mut row {
            *v = (*v / scale).round();
        }
        require(valid(&row), "uncertified conserved functional")?;
    }
    Ok(row)
}

fn inventory_limits(
    a: &DeclaredInputs,
    b: &Matrix,
    n: &[f64],
    total: f64,
    x: &[f64],
    supported: &[bool],
    titrants: &[Titrant],
) -> Result<(Vec<f64>, Vec<usize>)> {
    if a.reactions.is_empty() && titrants.is_empty() {
        return Ok((x.to_vec(), (0..n.len()).filter(|&j| n[j] == 0.).collect()));
    }
    // An omitted reaction participant must be proved absent on the full
    // inventory face. Omitting it from the LP would assume that conclusion.
    let participants: Vec<_> = (0..n.len())
        .map(|i| {
            supported[i]
                || a.reactions.iter().any(|r| r.stoichiometry[i] != 0.)
                || titrants.iter().any(|t| t.direction[i] != 0.)
        })
        .collect();
    let indices: Vec<_> = (0..n.len()).filter(|&i| participants[i]).collect();
    let tol = policy::COMPOSITION_SUM_TOLERANCE.value;
    let controls = SimplexControls {
        lu: lu_controls(b),
        feasibility_tolerance: tol,
        optimality_tolerance: tol,
        ray_tolerance: tol,
        row_scale_cap: tol.recip(),
        max_iterations: policy::EQUILIBRIUM_MAX_ITERATIONS.value as usize,
    };
    let totals = product(b, n);
    let inventory = Inventory {
        balances: b,
        totals_mol: &totals,
        feed_total_mol: total,
        supported: &participants,
    };
    let bounds = if titrants.is_empty() {
        inventory_bounds(inventory, &indices, Quantity::Amount, controls)
    } else {
        crate::inventory::open_bounds(inventory, titrants, &indices, controls)
    }
    .map_err(|e| DeclaredError::InvalidInput(format!("infeasible_inventory: {e:?}")))?;
    let mut upper = vec![0.; n.len()];
    let mut removed = vec![];
    for bound in bounds.bounds {
        let i = bound.species;
        let limit = match bound.maximum {
            Ok(v) => v,
            Err(InventoryError::Unbounded(_)) if !a.model.is_ideal_solution() => {
                upper[i] = 1.;
                continue;
            }
            Err(e) => {
                return Err(DeclaredError::InvalidInput(format!(
                    "infeasible_inventory: {e:?}"
                )));
            }
        };
        upper[i] = limit.witness[i];
        if limit.value == 0. {
            let proof = limit
                .conserved_functional
                .ok_or_else(|| invalid("missing inventory certificate"))?;
            let proof = conserved(proof[..n.len()].to_vec(), &a.reactions)?;
            require(
                proof[i] > 0.
                    && proof.iter().copied().all(nonnegative)
                    && exact_zero_dot(&proof, n).map_err(invalid)?
                    && titrants
                        .iter()
                        .all(|t| exact_zero_dot(&proof, &t.direction).unwrap_or(false)),
                "uncertified zero inventory",
            )?;
            require(
                !a.model.is_ideal_solution()
                    || a.reactions.iter().all(|r| r.stoichiometry[i] == 0.),
                "reacting ideal species forced absent",
            )?;
            removed.push(i);
        }
    }
    for &i in &indices {
        require(
            supported[i] || removed.contains(&i),
            &format!("species {i} has no support"),
        )?;
    }
    removed.extend((0..n.len()).filter(|&i| !participants[i]));
    removed.sort_unstable();
    Ok((upper, removed))
}

/// Pivot only on surviving species, retaining the full width of every
/// functional so future control directions can be tested on this face.
fn restrict_balances(
    b: &Matrix,
    reactions: &[ReactionSpec],
    active: &[usize],
    n: &[f64],
    restrictions: &mut Vec<Vec<f64>>,
) -> Result<Matrix> {
    let mut cols = active.to_vec();
    let reduced = Matrix::from_fn(b.rows(), cols.len(), |i, j| b[(i, cols[j])]);
    let count = rank(&reduced)?;
    let mut rows: Vec<_> = (0..b.rows()).map(|i| b.row(i).to_vec()).collect();
    for k in 0..count {
        let (mut pivot, mut pos, mut largest) = (k, 0, 0.);
        for (i, row) in rows.iter().enumerate().skip(k) {
            for (j, &col) in cols.iter().enumerate() {
                if row[col].abs() > largest {
                    (pivot, pos, largest) = (i, j, row[col].abs());
                }
            }
        }
        require(positive(largest), "rank-deficient inventory face")?;
        let col = cols.remove(pos);
        rows.swap(k, pivot);
        let d = rows[k][col];
        for v in &mut rows[k] {
            *v /= d;
        }
        let pivot = rows[k].clone();
        for (i, row) in rows.iter_mut().enumerate() {
            if i == k {
                continue;
            }
            let f = row[col];
            for (v, u) in row.iter_mut().zip(&pivot) {
                *v -= f * u;
            }
            row[col] = 0.;
        }
    }
    for row in rows.drain(count..) {
        let row = conserved(row, reactions)?;
        require(
            active.iter().all(|&i| row[i] == 0.) && exact_zero_dot(&row, n).map_err(invalid)?,
            "infeasible discarded state balance",
        )?;
        restrictions.push(row);
    }
    Ok(Matrix::from_fn(count, b.cols(), |i, j| rows[i][j]))
}

fn effective_topology(
    topology: &DeclaredTopology,
    a: &DeclaredInputs,
    removed: &[usize],
) -> Result<DeclaredTopology> {
    let mut phases = topology.phases().to_vec();
    let opposite = phases.len() == 2 && phases[0].kind != phases[1].kind;
    let free_amount = phases.iter().any(|p| p.amount == AmountKind::Free);
    for (j, p) in phases.iter_mut().enumerate() {
        if let Some(x) = &a.prescribed_liquid_composition {
            if j == 0 {
                p.composition_guess = p.support.iter().map(|&i| x[i]).collect();
            } else if p.composition_guess.len() == x.len() {
                p.composition_guess = p.support.iter().map(|&i| p.composition_guess[i]).collect();
            }
            continue;
        }
        // resolve_support orders the chart in model order. Carry each guess
        // with its species when the input support was permuted.
        if !p.support.is_sorted() {
            if !p.composition_guess.is_empty() {
                let mut pairs: Vec<_> = p
                    .support
                    .iter()
                    .copied()
                    .zip(&p.composition_guess)
                    .collect();
                pairs.sort_unstable_by_key(|v| v.0);
                p.composition_guess = pairs.into_iter().map(|(_, v)| *v).collect();
            }
            p.support.sort_unstable();
        }
        let original = p.support.clone();
        p.support.retain(|i| !removed.contains(i));
        if original.len() != p.support.len() {
            if p.amount == AmountKind::Pinned(0.) {
                let reason = if p.support.is_empty() {
                    Some("empty effective support")
                } else if p.support.iter().any(|&i| a.species[i].charge != 0) {
                    Some("effective incipient support must contain only uncharged species")
                } else if !opposite {
                    Some("requires exactly two phases of opposite liquid/vapor kinds")
                } else if a.specification.temperature.is_free()
                    || !a.specification.pressure.is_free()
                {
                    Some("requires fixed positive T and free P")
                } else if !free_amount {
                    Some("requires one zero pin and one free amount")
                } else {
                    None
                };
                if let Some(reason) = reason {
                    let i = original.iter().find(|i| removed.contains(i)).unwrap();
                    return Err(DeclaredError::InvalidInput(format!(
                        "zero_inventory_incipient_support: component {i} in phase {}: {reason}",
                        p.name
                    )));
                }
            }
            if !p.composition_guess.is_empty() {
                let mut guess: Vec<_> = original
                    .iter()
                    .zip(&p.composition_guess)
                    .filter_map(|(i, &v)| (!removed.contains(i)).then_some(v))
                    .collect();
                let sum = guess.iter().sum::<f64>();
                require(positive(sum), "guess has no surviving species")?;
                for v in &mut guess {
                    *v /= sum;
                }
                p.composition_guess = guess;
            }
        }
    }
    let mut effective = DeclaredTopology::new(phases.remove(0), phases)?;
    effective.titrants.clone_from(&topology.titrants);
    effective.compartments.clone_from(&topology.compartments);
    Ok(effective)
}

pub fn compile_declared(
    model: &CompiledModel,
    problem: &DeclaredProblem,
) -> Result<CompiledSystem> {
    compile(
        model,
        problem.topology(),
        problem.inputs(),
        Some(problem),
        problem.topology().critical.as_ref(),
        (false, false),
        None,
    )
}
pub(crate) fn compile_stability_trial(
    model: &CompiledModel,
    problem: &DeclaredProblem,
) -> Result<CompiledSystem> {
    compile(
        model,
        problem.topology(),
        problem.inputs(),
        Some(problem),
        None,
        (false, true),
        None,
    )
}
/// Internal split declaration used by the stability driver.
pub fn compile_reaction_relaxed_split(
    model: &CompiledModel,
    problem: &DeclaredProblem,
) -> Result<CompiledSystem> {
    require(
        model.kind() == ModelKind::Helmholtz && !problem.inputs().reactions.is_empty(),
        "reaction-relaxed split requires a reacting EOS",
    )?;
    compile(
        model,
        problem.topology(),
        problem.inputs(),
        Some(problem),
        None,
        (true, false),
        None,
    )
}

pub fn compile_special(
    model: &CompiledModel,
    topology: &DeclaredTopology,
    inputs: &DeclaredInputs,
    condition: &Condition,
) -> Result<CompiledSystem> {
    compile(
        model,
        topology,
        inputs,
        None,
        Some(condition),
        (false, false),
        None,
    )
}
pub fn refresh_compiled(c: &CompiledSystem, next: &DeclaredProblem) -> Result<CompiledSystem> {
    require(
        c.problem.as_ref().is_some_and(|p| p.can_refresh_from(next)),
        "changed declaration requires recompilation",
    )?;
    let fresh = compile(
        &c.model,
        next.topology(),
        next.inputs(),
        Some(next),
        next.topology().critical.as_ref(),
        (c.reaction_relaxed_split, c.stability_trial),
        None,
    )?;
    require(
        c.layout.columns() == fresh.layout.columns() && c.layout.rows() == fresh.layout.rows(),
        "inventory face changed during refresh",
    )?;
    Ok(fresh)
}

pub(crate) fn compile_locus(
    model: &CompiledModel,
    top: &DeclaredTopology,
    a: &DeclaredInputs,
    condition: Option<&Condition>,
    locus: crate::layout::loci::Locus,
) -> Result<CompiledSystem> {
    compile(model, top, a, None, condition, (false, false), Some(locus))
}
fn compile(
    model: &CompiledModel,
    source: &DeclaredTopology,
    inputs: &DeclaredInputs,
    problem: Option<&DeclaredProblem>,
    condition: Option<&Condition>,
    (reaction_relaxed_split, stability_trial): (bool, bool),
    locus: Option<crate::layout::loci::Locus>,
) -> Result<CompiledSystem> {
    if inputs.solids.iter().any(|s| s.cage.is_some()) {
        require(
            locus.is_none()
                && condition.is_none()
                && !stability_trial
                && !reaction_relaxed_split
                && source.critical.is_none(),
            "cage hydrate requires fixed TP or onset without stability trials or loci",
        )?;
    }
    let (mut x, mut total) = if let Some(p) = problem {
        (
            p.feed_composition().unwrap_or_default().to_vec(),
            p.total_mol(),
        )
    } else {
        let inventory = validate_common(source, inputs)?;
        if let Some(chart) = locus {
            chart.validate(source, inputs, &inventory.0, condition)?
        } else {
            crate::layout::validate_specification(source, inputs, &inventory.0, condition)?;
        }
        inventory
    };
    let extended = !source.titrants.is_empty() || !source.compartments.is_empty();
    if extended {
        require(
            condition.is_none()
                && !reaction_relaxed_split
                && !stability_trial
                && !inputs.model.is_ideal_solution(),
            "unsupported augmented specification",
        )?;
        if !source.titrants.is_empty() {
            crate::open::validate_titrants(source, inputs, &source.titrants)?;
        } else {
            crate::declared::membrane::validate_compartments(source, inputs, &source.compartments)?;
        }
    }
    check_model(model, inputs, source)?;
    if let Some(m) = model.helmholtz() {
        m.validate_electroneutrality(
            inputs
                .prescribed_liquid_composition
                .as_deref()
                .unwrap_or(&x),
        )
        .map_err(invalid)?;
    }
    let mut a = inputs.clone();
    let n = a.species.len();
    let prescribed = a.prescribed_liquid_composition.is_some();
    let fixed = !a.specification.temperature.is_free() && !a.specification.pressure.is_free();
    let t = a.specification.temperature.seed().unwrap_or(300.);
    let mut molar_targets = vec![];
    for (kind, value) in &mut a.specification.targets {
        if let TargetValue::Molar(v) = value {
            molar_targets.push((*kind, *v));
        }
        let extensive = value.extensive(total)?;
        *value = TargetValue::Extensive(extensive);
        if *kind == TargetKind::Volume && a.specification.pressure == Intensive::Free(None) {
            a.specification.pressure = Intensive::Free(Some(total * R * t / extensive));
        }
    }
    let p = a.specification.pressure.seed().unwrap_or(1e5);
    require(positive(p), "invalid pressure seed")?;
    let charges: Vec<_> = a.species.iter().map(|s| s.charge).collect();
    let nu = activities::reaction_matrix(&a);
    let stoichiometry = Stoichiometry::new(
        &nu,
        &charges,
        StoichiometryControls {
            lu: lu_controls(&nu),
            charge_tolerance: a.policy.tolerances.reaction_charge,
            zero_tolerance: f64::EPSILON.sqrt(),
        },
    )
    .map_err(invalid)?;
    // A redundant equation can have a consistent minimum-norm standard but
    // cannot supply an independent defining row (native balance_basis).
    require(
        stoichiometry.independent().rows() == nu.rows(),
        "dependent reaction set",
    )?;
    let mut b = stoichiometry.balances().clone();
    if matches!(condition, Some(Condition::Azeotrope)) {
        for j in 0..n {
            b[(n - 1, j)] = 1.;
        }
    }
    let mut supported = vec![false; n];
    for phase in source.phases() {
        for &i in &phase.support {
            supported[i] = true;
        }
    }
    let mut restrictions = vec![];
    let mut traces = vec![];
    let mut base_feed = Vec::new();
    let mut extent_seed = Vec::new();
    let (n_feed, upper, removed) = if prescribed {
        let support = &source.phases()[0].support;
        b = Matrix::from_fn(support.len(), n, |i, j| f64::from(support[i] == j));
        (vec![], vec![], vec![])
    } else {
        let mut amounts = resolve_feed(&a.species, &a.feed, &a.policy.tolerances)?;
        // Preserve exact input amounts unless feed_inventory corrected a charge excess.
        if amounts.iter().zip(&x).any(|(v, &y)| v / total != y) {
            amounts = x.iter().map(|v| v * total).collect();
        }
        let (upper, removed) =
            inventory_limits(&a, &b, &amounts, total, &x, &supported, &source.titrants)?;
        if !source.titrants.is_empty() {
            base_feed = amounts;
            extent_seed = source.titrants.iter().map(|t| t.seed).collect();
            amounts = crate::open::affine_feed(&base_feed, &source.titrants, &extent_seed)?;
            if amounts
                .iter()
                .enumerate()
                .any(|(i, &v)| v == 0. && source.titrants.iter().any(|t| t.direction[i] != 0.))
            {
                extent_seed = source
                    .titrants
                    .iter()
                    .map(|t| t.lower.midpoint(t.upper))
                    .collect();
                amounts = crate::open::affine_feed(&base_feed, &source.titrants, &extent_seed)?;
            }
            total = amounts.iter().sum();
            require(
                positive(total) && amounts.iter().copied().all(nonnegative),
                "invalid augmented seed inventory",
            )?;
            x = amounts.iter().map(|v| v / total).collect();
        }
        if !removed.is_empty() {
            let active: Vec<_> = (0..n).filter(|i| !removed.contains(i)).collect();
            b = restrict_balances(&b, &a.reactions, &active, &amounts, &mut restrictions)?;
            if fixed && !a.model.is_ideal_solution() {
                for &i in &removed {
                    if a.reactions.iter().any(|r| r.stoichiometry[i] != 0.)
                        || a.solids
                            .iter()
                            .any(|s| s.dissolution.stoichiometry[i] != 0.)
                    {
                        continue;
                    }
                    let mut destinations = source.phases().iter().enumerate().filter(|(_, ph)| {
                        ph.amount != AmountKind::Pinned(0.) && ph.support.contains(&i)
                    });
                    if let Some((j, _)) = destinations.next()
                        && destinations.next().is_none()
                    {
                        traces.push((i, j));
                    }
                }
            }
        }
        (amounts, upper, removed)
    };
    let topology = effective_topology(source, &a, &removed)?;
    let phases = topology.phases();
    if let CompiledModel::IdealMolarity {
        solvent_index: Some(i),
        ..
    } = model
    {
        require(
            phases[0].support.contains(i),
            "unit-activity solvent absent",
        )?;
    }
    let active: Vec<_> = (0..n)
        .filter(|i| phases.iter().any(|p| p.support.contains(i)))
        .collect();
    let augmented = Matrix::from_fn(b.rows() + 1, active.len(), |i, j| {
        if i == b.rows() {
            1. / (active.len() as f64).sqrt()
        } else {
            b[(i, active[j])]
        }
    });
    let conserves_total_moles = rank(&augmented)? == b.rows();
    require(
        conserves_total_moles || molar_targets.is_empty(),
        "molar targets require a declaration that conserves total moles",
    )?;
    let charged = |p: &PhaseSpec| p.support.iter().any(|&i| charges[i] != 0);
    if !a.reactions.is_empty()
        && a.solids.is_empty()
        && phases.iter().any(charged)
        && phases
            .iter()
            .all(|p| !charged(p) || p.amount == AmountKind::Pinned(0.))
    {
        let z: Vec<_> = charges.iter().map(|&v| f64::from(v)).collect();
        let omit = if removed.is_empty() {
            stoichiometry
                .redundant_charge_row(&n_feed)
                .map_err(invalid)?
        } else if exact_zero_dot(&z, &n_feed).map_err(invalid)? {
            let w = FullPivLU::factor(&b.transpose(), lu_controls(&b))
                .map_err(invalid)?
                .solve(&z);
            w.ok().and_then(|v| {
                (0..v.len()).reduce(|i, j| if v[j].abs() > v[i].abs() { j } else { i })
            })
        } else {
            None
        };
        if let Some(k) = omit {
            b = Matrix::from_fn(b.rows() - 1, n, |i, j| b[(i + usize::from(i >= k), j)]);
            restrictions.push(z);
        }
    }
    let balance = if prescribed {
        vec![]
    } else {
        product(&b, &n_feed)
    };
    require(balance.iter().all(|v| v.is_finite()), "nonfinite balance")?;
    let shape = BalanceShape {
        rank: b.rows(),
        conserves_total_moles,
    };
    let gauges = if extended && phases.iter().any(charged) {
        Some(ChargeGauges::analyze(phases, &a.species, &b, &n_feed)?)
    } else {
        None
    };
    // Each omitted local row is a combination of retained charge and
    // balance rows. Its balance coefficients must annihilate any change
    // of inventory, even if the direction is globally neutral.
    let mut component_charges = Vec::new();
    if let Some(g) = gauges.as_ref().filter(|g| g.gauges.len() > 1) {
        let pairs = phases
            .iter()
            .enumerate()
            .flat_map(|(p, ph)| ph.support.iter().map(move |&i| (p, i)))
            .collect::<Vec<_>>();
        let charge = |p: usize, i: usize, q: usize| if p == q { f64::from(charges[i]) } else { 0. };
        let matrix = Matrix::from_fn(pairs.len(), b.rows() + g.independent.len(), |j, r| {
            let (p, i) = pairs[j];
            if r < b.rows() {
                b[(r, i)]
            } else {
                charge(p, i, g.independent[r - b.rows()])
            }
        });
        let factor = FullPivLU::factor(&matrix, lu_controls(&matrix)).map_err(invalid)?;
        for &q in &g.gauges {
            let rhs = pairs
                .iter()
                .map(|&(p, i)| charge(p, i, q))
                .collect::<Vec<_>>();
            let weights = factor.solve(&rhs).map_err(invalid)?;
            let row = product(&b.transpose(), &weights[..b.rows()]);
            component_charges.push(conserved(row, &a.reactions)?);
        }
    }
    let mut open_standards: Vec<Option<OpenStandard>> = Vec::new();
    let mut columns = Vec::new();
    for (i, titrant) in topology.titrants.iter().enumerate() {
        titrant
            .condition
            .validate(&a.species, &phases[titrant.phase], t, p)?;
        require(
            component_charges
                .iter()
                .all(|row| exact_zero_dot(row, &titrant.direction).unwrap_or(false)),
            "titrant changes disconnected component charge",
        )?;
        let mut d = product(&b, &titrant.direction);
        let norm = d.iter().map(|v| v.abs()).fold(0., f64::max);
        if positive(norm) {
            for v in &mut d {
                *v /= norm;
            }
        }
        columns.push(d);
        let bd = Matrix::from_fn(b.rows(), i + 1, |r, k| columns[k][r]);
        require(
            positive(norm) && rank(&bd)? == i + 1,
            &format!(
                "dependent titrant column {i} ({}) modulo reactions, preceding columns 0..{i}",
                titrant.name
            ),
        )?;
        let standard = if let Some(request) = titrant.condition.reference_request(n)? {
            let m = model
                .helmholtz()
                .ok_or_else(|| invalid("condition requires solvent reference"))?;
            let center = match open_standards.iter().flatten().find(|s| {
                s.request.solvent == request.solvent && s.request.source_pa == request.source_pa
            }) {
                Some(s) => Arc::clone(&s.center),
                None => Arc::new(MolalReference::prepare(
                    m,
                    t,
                    p,
                    request.solvent,
                    request.source_pa,
                )?),
            };
            let value = center
                .taylor(m, &request.weights, &Default::default(), 0)?
                .contraction[0]
                .ok_or_else(|| invalid("missing open reference center"))?;
            Some(OpenStandard {
                request,
                center,
                value,
            })
        } else {
            None
        };
        open_standards.push(standard);
    }
    let mut fixed_slot = 0;
    let mut free_slot = topology.compartments.len() - topology.rigid_count();
    let compartment_slots = topology
        .compartments
        .iter()
        .map(|s| {
            let slot = match s.offset {
                PressureOffset::Fixed(_) => &mut fixed_slot,
                PressureOffset::Free { .. } => &mut free_slot,
            };
            *slot += 1;
            *slot - 1
        })
        .collect();
    let mut layout = if locus.is_some() {
        Layout::build(&topology, &a, shape, condition, None)?
    } else if extended {
        Layout::build(&topology, &a, shape, None, gauges.as_ref())?
    } else if let Some(condition) = condition {
        require(
            b.rows() == phases[0].support.len(),
            "special condition support rank",
        )?;
        Layout::special(&topology, &a, condition)?
    } else if let Some(original) =
        problem.filter(|p| removed.is_empty() && p.topology() == &topology)
    {
        Layout::new(original, shape)?
    } else {
        // A reaction on a certified absent face has no active mass-action row.
        // Retain all source laws for the unreduced standard-state calculation.
        let mut effective = a.clone();
        effective
            .reactions
            .retain(|r| removed.iter().all(|&i| r.stoichiometry[i] == 0.));
        Layout::new(&DeclaredProblem::new(topology.clone(), effective)?, shape)?
    };
    let mut charge_row = vec![None; phases.len()];
    let mut log_charge_rows = vec![];
    for (ordinal, (row, r)) in layout
        .rows()
        .iter()
        .enumerate()
        .filter(|(_, r)| r.kind == RowKind::Electro)
        .enumerate()
    {
        charge_row[r.phase] = Some(ordinal);
        if phases[r.phase].kind == PhaseKind::Vapor {
            log_charge_rows.push((row, r.phase));
        }
    }
    // Trial directions only span the simplex. The parent plane supplies
    // their entire standard term and is not a species reaction law.
    let mut plane;
    let standard_inputs = if stability_trial {
        plane = a.clone();
        plane.reactions.clear();
        &plane
    } else {
        &a
    };
    let series = activities::reaction_standard_series(model, standard_inputs, t, p, 0)?;
    let ideal_log_k = if a.model.is_ideal_solution() {
        series.targets[0].iter().map(|g| -g / (R * t)).collect()
    } else {
        vec![]
    };
    let mut solids = vec![];
    for (i, s) in a.solids.iter().enumerate() {
        if a.specification.temperature.is_free() && s.amount == AmountKind::Saturated {
            require(
                matches!(s.dissolution.law, ReactionLaw::Correlation(_)),
                "saturated solid requires a temperature correlation",
            )?;
        }
        if !fixed && s.amount == AmountKind::Free {
            require(
                matches!(s.dissolution.law, ReactionLaw::Correlation(_))
                    && problem.is_some_and(|d| {
                        epcsaft_props::ideal::interval(&d.solid_calorics()[i], t).is_some()
                    }),
                &format!(
                    "solid {} requires thermal records and a temperature-dependent ln K for PH/PS",
                    s.dissolution.name
                ),
            )?;
        }
        let mut law = activities::solid_log_k_and_slope(
            model
                .helmholtz()
                .ok_or_else(|| invalid("solid requires EOS"))?,
            a.source_reference
                .as_ref()
                .ok_or_else(|| invalid("missing solid reference"))?,
            s,
            t,
            p,
        )?;
        law.reference.reaction_index = i;
        solids.push(CompiledSolid {
            column: layout.column(Coordinate::SolidAmount(i)),
            balance: product(&b, &s.dissolution.stoichiometry),
            log_k: law.log_k,
            log_k_slope: law.log_k_slope,
            present: s.cage.is_some() && s.amount == AmountKind::Free,
            reference: law.reference,
        });
    }
    let path = locus
        .map(|l| l.install(&mut layout, &a, &x, total))
        .transpose()?;
    let system = CompiledSystem {
        path,
        model: model.clone(),
        problem: problem.cloned(),
        free_cage_declaration: a.free_cage(),
        inputs: a,
        topology,
        condition: condition.cloned(),
        reaction_relaxed_split,
        stability_trial,
        n_feed,
        base_feed,
        extent_seed,
        open_standards,
        gauges,
        component_charges,
        compartment_slots,
        feed_composition: x,
        feed_total: total,
        stoichiometry: Arc::new(stoichiometry),
        b,
        balance,
        conserves_total_moles,
        inventory_restrictions: restrictions,
        inventory_upper_bounds: upper,
        declared_supports: source
            .phases()
            .iter()
            .enumerate()
            .map(|(index, p)| {
                if source.omitted_vapors.contains(&index) {
                    (0..n).collect()
                } else {
                    p.support.clone()
                }
            })
            .collect(),
        removed_species: removed,
        conserved_traces: traces,
        layout,
        log_charge_rows,
        charge_row,
        solid_calorics: problem
            .map(|p| p.solid_calorics.clone())
            .unwrap_or_else(|| SolidCalorics(vec![vec![]; solids.len()])),
        solids,
        standard_gibbs: series.gibbs[0].clone(),
        reference_diagnostics: series.standard.reference_diagnostics.clone(),
        fixed_standard: fixed.then_some(series.standard),
        molar_targets,
        ideal_log_k,
    };
    let probe = system.generic_point()?;
    if system.topology.rigid_count() > 0 {
        // At fixed phase compositions the combined columns must resolve all phase
        // amounts. A positive v_p makes each rigid row a scaled unit row.
        let rigid: Vec<_> = system
            .layout
            .rows()
            .iter()
            .filter(|r| r.kind == RowKind::PhaseVolume)
            .collect();
        let coupled = Matrix::from_fn(
            system.rank() + rigid.len(),
            system.phases().len(),
            |i, j| {
                if i >= system.rank() {
                    return f64::from(rigid[i - system.rank()].phase == j);
                }
                system.layout.phases()[j]
                    .composition
                    .clone()
                    .zip(&system.phases()[j].support)
                    .map(|(col, &s)| probe[col].exp() * system.b[(i, s)])
                    .sum()
            },
        );
        require(
            rank(&coupled)? == coupled.cols(),
            "dependent balance and rigid volume phase columns",
        )?;
    }
    Ok(system)
}

impl CompiledSystem {
    pub(crate) fn seed_solid_face(&mut self, seed: &[f64]) {
        for solid in &mut self.solids {
            solid.present = solid
                .column
                .and_then(|j| seed.get(j))
                .is_some_and(|&v| v > 0.);
        }
    }
    pub(crate) fn augmented(&self) -> bool {
        !self.extent_seed.is_empty() || !self.compartment_slots.is_empty()
    }
    pub(crate) fn chart_scale(&self, col: Coordinate) -> f64 {
        match col {
            Coordinate::Lever(i) => {
                let [l, h] = self.path.as_ref().unwrap().levers[i].bounds;
                h - l
            }
            Coordinate::Temperature if self.path.is_some() => self.seed_temperature(),
            Coordinate::Pressure if self.path.is_some() => self.seed_pressure(),
            Coordinate::Titrant(i) => {
                let t = &self.topology.titrants[i];
                t.upper - t.lower
            }
            Coordinate::PressureOffset(p) => {
                self.seed_pressure() + self.topology.compartments[p].offset.seed_pa()
            }
            Coordinate::Amount(_) | Coordinate::SolidAmount(_) => self.feed_total,
            _ => 1.,
        }
    }
    /// Index in the caller's declaration, including a classified absent hydrate.
    pub fn free_cage_declaration(&self) -> Option<usize> {
        self.free_cage_declaration
    }
    pub fn model(&self) -> &CompiledModel {
        &self.model
    }
    pub fn problem(&self) -> Option<&DeclaredProblem> {
        self.problem.as_ref()
    }
    pub fn solid_calorics(&self) -> &[Vec<epcsaft_props::ideal::Interval>] {
        &self.solid_calorics.0
    }
    pub fn with_solid_calorics(
        mut self,
        solid_calorics: Vec<Vec<epcsaft_props::ideal::Interval>>,
    ) -> Result<Self> {
        self.solid_calorics = SolidCalorics::new(solid_calorics, &self.inputs.solids)?;
        if let Some(problem) = &mut self.problem {
            problem.solid_calorics = self.solid_calorics.clone();
        }
        Ok(self)
    }
    /// Effective declaration with targets converted to extensive SI units.
    pub fn inputs(&self) -> &DeclaredInputs {
        &self.inputs
    }
    pub fn topology(&self) -> &DeclaredTopology {
        &self.topology
    }
    pub fn phases(&self) -> &[PhaseSpec] {
        self.topology.phases()
    }
    pub fn condition(&self) -> Option<&Condition> {
        self.condition.as_ref()
    }
    pub fn reaction_relaxed_split(&self) -> bool {
        self.reaction_relaxed_split
    }
    pub fn n_feed(&self) -> &[f64] {
        &self.n_feed
    }
    pub fn feed_total(&self) -> f64 {
        self.feed_total
    }
    pub fn feed_composition(&self) -> &[f64] {
        &self.feed_composition
    }
    pub fn stoichiometry(&self) -> &Stoichiometry {
        &self.stoichiometry
    }
    /// Effective balance matrix, after support and charge reduction.
    pub fn b(&self) -> &Matrix {
        &self.b
    }
    pub fn balance(&self) -> &[f64] {
        &self.balance
    }
    pub fn rank(&self) -> usize {
        self.b.rows()
    }
    pub fn conserves_total_moles(&self) -> bool {
        self.conserves_total_moles
    }
    pub fn inventory_restrictions(&self) -> &[Vec<f64>] {
        &self.inventory_restrictions
    }
    pub fn inventory_upper_bounds(&self) -> &[f64] {
        &self.inventory_upper_bounds
    }
    pub fn declared_supports(&self) -> &[Vec<usize>] {
        &self.declared_supports
    }
    pub fn removed_species(&self) -> &[usize] {
        &self.removed_species
    }
    pub fn conserved_traces(&self) -> &[(usize, usize)] {
        &self.conserved_traces
    }
    pub fn layout(&self) -> &Layout {
        &self.layout
    }
    pub fn log_charge_rows(&self) -> &[(usize, usize)] {
        &self.log_charge_rows
    }
    pub fn charge_row(&self) -> &[Option<usize>] {
        &self.charge_row
    }
    pub fn solids(&self) -> &[CompiledSolid] {
        &self.solids
    }
    pub fn standard_gibbs(&self) -> &[f64] {
        &self.standard_gibbs
    }
    pub fn fixed_standard(&self) -> Option<&StandardTerm> {
        self.fixed_standard.as_ref()
    }
    pub fn reference_diagnostics(&self) -> &[NeutralReferenceReactionDiagnostic] {
        &self.reference_diagnostics
    }
    pub fn molar_targets(&self) -> &[(TargetKind, f64)] {
        &self.molar_targets
    }
    pub fn ideal_log_k(&self) -> &[f64] {
        &self.ideal_log_k
    }
    pub fn seed_temperature(&self) -> f64 {
        self.inputs.specification.temperature.seed().unwrap_or(300.)
    }
    pub fn seed_pressure(&self) -> f64 {
        self.inputs.specification.pressure.seed().unwrap_or(1e5)
    }

    pub fn at_temperature(&self, temperature: f64) -> Result<Self> {
        let a = &self.inputs;
        let phases = self.phases();
        require(
            positive(temperature)
                && self.condition.is_none()
                && a.model == ModelKind::Helmholtz
                && a.species.len() == 1
                && a.source_reference.is_none()
                && a.loading.is_none()
                && a.reactions.is_empty()
                && a.solids.is_empty()
                && !a.specification.temperature.is_free()
                && a.specification.pressure.is_free()
                && phases.len() == 2
                && phases[0].kind != phases[1].kind
                && phases.iter().any(|p| p.amount == AmountKind::Pinned(0.))
                && phases.iter().any(|p| p.amount == AmountKind::Free),
            "at_temperature requires pure fixed-T liquid-vapor saturation",
        )?;
        let original = self
            .problem
            .as_ref()
            .ok_or_else(|| invalid("missing saturation declaration"))?;
        let mut next = original.inputs().clone();
        next.specification.temperature = Intensive::Fixed(temperature);
        refresh_compiled(
            self,
            &DeclaredProblem::new(original.topology().clone(), next)?,
        )
    }

    pub fn phase_offsets(&self) -> Vec<usize> {
        self.layout
            .phases()
            .iter()
            .map(|p| p.composition.start)
            .collect()
    }
    pub fn coordinate_labels(&self) -> Vec<String> {
        use Coordinate::*;
        let name = |i: usize| &self.phases()[i].name;
        self.layout
            .columns()
            .iter()
            .map(|&c| match c {
                LogMoleFraction { phase, species } => {
                    format!("ln x[{},component {species}]", name(phase))
                }
                LogRelativeAmount(i) => format!("ln(n[component {i}]/N_feed)"),
                Amount(i) => format!("n[{}] / mol", name(i)),
                LogPacking(i) => format!("ln eta[{}]", name(i)),
                LogDensity(i) => format!("ln rho[{}] / (mol/m3)", name(i)),
                LogCageFraction(i, m, s) => format!("ln theta[{i},{m},{s}]"),
                SolidAmount(i) => {
                    format!("n_solid[{}] / mol", self.inputs.solids[i].dissolution.name)
                }
                Mode(i) => format!("u[component {i}]"),
                Titrant(i) => format!("extent[{}] / mol", self.topology.titrants[i].name),
                PressureOffset(p) => format!("pressure offset[{}] / Pa", name(p)),
                Lever(i) => format!("lever[{i}]"),
                Loading => "loading".into(),
                Temperature => "T / K".into(),
                Pressure => "P / Pa".into(),
                MoietyDual(i) => format!("lambda[moiety {i}]"),
                ChargeDual(i) => format!("phi[charge row {}]", self.charge_row[i].unwrap()),
            })
            .collect()
    }

    /// Control order begins with T, P, then one feed direction per species.
    pub fn feed_support_status(&self, control: &[f64]) -> Result<PropertyActionStatus> {
        use PropertyActionStatus::*;
        let n = self.n_feed.len();
        require(
            control.len() >= n + 2 && control.iter().all(|v| v.is_finite()),
            "invalid control direction",
        )?;
        let mut feed = control[2..n + 2].to_vec();
        if !self
            .component_charges
            .iter()
            .all(|row| exact_zero_dot(row, &feed).unwrap_or(false))
        {
            return Ok(IonicInsertion);
        }
        for &(i, _) in &self.conserved_traces {
            feed[i] = 0.;
        }
        if !self.inventory_restrictions.is_empty()
            && self
                .inventory_restrictions
                .iter()
                .all(|r| exact_zero_dot(r, &feed).unwrap_or(false))
        {
            return Ok(Available);
        }
        let mut status = Available;
        for &i in &self.removed_species {
            if feed[i] != 0. {
                if self.inputs.species[i].charge != 0 {
                    return Ok(IonicInsertion);
                }
                status = SupportChange;
            }
        }
        Ok(status)
    }

    /// A deterministic nonsymmetric point for rank inspection only.
    pub fn generic_point(&self) -> Result<Vec<f64>> {
        use Coordinate::*;
        let a = &self.inputs;
        let t = self.seed_temperature();
        let p = self.seed_pressure();
        let n = a.species.len();
        let mut weights = vec![];
        let mut packing = vec![];
        for (j, phase) in self.phases().iter().enumerate() {
            let mut w = vec![0.; n];
            let mut eta =
                (0.25 + 0.05 * j as f64).clamp(a.policy.packing_floor, a.policy.packing_ceiling);
            for (i, &species) in phase.support.iter().enumerate() {
                let k = i as f64;
                w[species] = if a.model.is_ideal_solution() {
                    phase.composition_guess.get(i).copied().unwrap_or(
                        self.inventory_upper_bounds[species] / phase.support.len() as f64,
                    )
                } else {
                    1. + 0.37 * k
                        + 0.11 * j as f64
                        + if j > 1 { 0.05 * k.powi(j as i32) } else { 0. }
                };
            }
            if !a.model.is_ideal_solution() {
                if let Some(m) = self.model.helmholtz() {
                    adjust_probe(m, &mut w);
                }
                let total = w.iter().sum::<f64>();
                for v in &mut w {
                    *v /= total;
                }
                if let Some(m) = self
                    .model
                    .helmholtz()
                    .filter(|m| !m.parameters().contact_distance_angstrom.is_empty())
                {
                    (w, eta) = self.pair_probe(m, phase, w, eta, self.phase_seed_pressure(j))?;
                }
            }
            weights.push(w);
            packing.push(eta);
        }
        self.layout.pack(|c| match c {
            LogRelativeAmount(i) => weights[0][i],
            LogMoleFraction { phase, species } => weights[phase][species],
            Amount(_) => 1.,
            LogPacking(j) => packing[j],
            LogDensity(j) => self.phase_seed_pressure(j) / (R * t),
            LogCageFraction(..) => 1.,
            SolidAmount(_) | MoietyDual(_) | ChargeDual(_) => 0.,
            Mode(i) => (1. + 0.29 * i as f64) / (n + 1) as f64,
            Titrant(i) => self.extent_seed[i],
            PressureOffset(p) => self.topology.compartments[p].offset.seed_pa(),
            Lever(_) => 0.,
            Loading => a.loading.as_ref().unwrap().seed,
            Temperature => t,
            Pressure => p,
        })
    }

    fn pair_probe(
        &self,
        m: &HelmholtzModel,
        phase: &PhaseSpec,
        generic: Vec<f64>,
        eta: f64,
        pressure: f64,
    ) -> Result<(Vec<f64>, f64)> {
        let probe = |x: &[f64]| {
            let domain = m
                .density_bounds(self.seed_temperature(), pressure, x)
                .ok()?;
            let k = domain.packing_coefficient;
            let range = domain.intervals.first()?;
            if domain
                .intervals
                .iter()
                .any(|r| eta > k * r.lower && eta < k * r.upper)
            {
                return Some(eta);
            }
            let v = k
                * (range.lower
                    + (range.upper - range.lower) * eta / policy::CLOSE_PACKING_FRACTION.value);
            (self.inputs.policy.packing_floor..=self.inputs.policy.packing_ceiling)
                .contains(&v)
                .then_some(v)
        };
        if let Some(v) = probe(&generic) {
            return Ok((generic, v));
        }
        let from_anchor = |mut anchor: Vec<f64>| {
            let sum = anchor.iter().sum::<f64>();
            if !positive(sum) {
                return None;
            }
            for v in &mut anchor {
                *v /= sum;
            }
            probe(&anchor)?;
            let mut f = 0.5;
            while f > 0. {
                let x: Vec<_> = anchor
                    .iter()
                    .zip(&generic)
                    .map(|(a, b)| (1. - f) * a + f * b)
                    .collect();
                if !phase.support.iter().all(|&i| x[i] > 0.) {
                    break;
                }
                if let Some(v) = probe(&x) {
                    return Some((x, v));
                }
                f *= 0.5;
            }
            None
        };
        let mut guess = vec![0.; generic.len()];
        for (&i, &x) in phase.support.iter().zip(&phase.composition_guess) {
            guess[i] = x;
        }
        if let Some(point) = from_anchor(guess) {
            return Ok(point);
        }
        if !self.feed_composition.is_empty() {
            let mut feed = vec![0.; generic.len()];
            for &i in &phase.support {
                feed[i] = self.feed_composition[i];
            }
            if let Some(point) = from_anchor(feed) {
                return Ok(point);
            }
        }
        let fixed = &m.parameters().fixed;
        if fixed
            .permittivity_form
            .is(PermittivityForm::SolventVolumeWeightingIonSuppression)
        {
            let solvents: Vec<_> = phase
                .support
                .iter()
                .copied()
                .filter(|&i| fixed.permittivity_solvent[i] != 0)
                .collect();
            let eps = m.component_permittivities(self.seed_temperature());
            let best = solvents
                .iter()
                .copied()
                .max_by(|&i, &j| eps[i].total_cmp(&eps[j]))
                .ok_or_else(|| invalid("permittivity has no solvent denominator"))?;
            let mut pure = vec![0.; generic.len()];
            pure[best] = 1.;
            if let Some(point) = from_anchor(pure.clone()) {
                return Ok(point);
            }
            // b is inversely proportional to epsilon. Use the same limiting
            // edge and contact distances as the density-domain calculation.
            let domain = m
                .density_bounds(self.seed_temperature(), pressure, &pure)
                .map_err(invalid)?;
            let limit = eps[best] * domain.minimum_b / policy::PAIRING_SERIES_MAX_B.value;
            // In solvent volume shares N and each ion-vertex D are affine.
            // Include signed solvent edges cut by N=0, then dilute the ion
            // to put D strictly between zero and min(1, N / limit).
            let volume = &fixed.solvent_molar_volume_m3_per_mol;
            for &ion in phase
                .support
                .iter()
                .filter(|&&i| fixed.charge_number[i] != 0)
            {
                let factor = |i: usize| {
                    1. + fixed.ion_solvent_suppression_coefficient[i * generic.len() + ion]
                };
                for &i in solvents.iter().filter(|&&i| eps[i] > 0.) {
                    let d = factor(i);
                    for &j in &solvents {
                        let share = if i == j {
                            0.
                        } else {
                            if eps[j] > 0. {
                                continue;
                            }
                            let cut = eps[i] / (eps[i] - eps[j]);
                            let edge = factor(j);
                            if (1. - cut) * d + cut * edge >= 0. {
                                continue;
                            }
                            (cut + if d > 0. { d / (d - edge) } else { 0. }) / 2.
                        };
                        let n = (1. - share) * eps[i] + share * eps[j];
                        let denominator = (1. - share) * d + share * factor(j);
                        let ceiling = (n / limit).min(1.);
                        if denominator >= ceiling {
                            continue;
                        }
                        let target = (denominator.max(0.) + ceiling) / 2.;
                        let fraction = (1. - target) / (1. - denominator);
                        let mut anchor = vec![0.; generic.len()];
                        anchor[i] = (1. - share) / volume[i];
                        anchor[j] += share / volume[j];
                        let solvent = anchor.iter().sum::<f64>();
                        for &k in &solvents {
                            anchor[k] *= (1. - fraction) / solvent;
                        }
                        anchor[ion] = fraction;
                        if let Some(point) = from_anchor(anchor) {
                            return Ok(point);
                        }
                    }
                }
            }
        } else {
            let neutral = generic
                .iter()
                .zip(&self.inputs.species)
                .map(|(&v, s)| if s.charge == 0 { v } else { 0. })
                .collect();
            if let Some(point) = from_anchor(neutral) {
                return Ok(point);
            }
        }
        Err(invalid(
            "no admitted ion-pair Ebeling b probe for generic rank",
        ))
    }
}

fn adjust_probe(m: &HelmholtzModel, w: &mut [f64]) {
    let params = m.parameters();
    let form = params.fixed.permittivity_form;
    if !(form.is(PermittivityForm::IonSuppression) || density_temperature_ion_suppression(form)) {
        return;
    }
    let total = w.iter().sum::<f64>();
    let mut solute = 0.;
    let mut suppression = 0.;
    for (i, &v) in w.iter().enumerate() {
        if params.fixed.charge_number[i] != 0 {
            solute += v;
            suppression += v / total * params.ion_suppression_coefficient[i];
        }
    }
    let margin = policy::RANK_PROBE_PERMITTIVITY_DENOMINATOR.value;
    if total > solute && 1. + suppression < margin {
        let scale =
            (1. - margin) * (total - solute) / (-suppression * total - (1. - margin) * solute);
        for (i, v) in w.iter_mut().enumerate() {
            if params.fixed.charge_number[i] != 0 {
                *v *= scale;
            }
        }
    }
}

impl CompiledSystem {
    /// Temporary initialization copy. Keep the original declaration and inventory face.
    pub(crate) fn set_seed(
        &mut self,
        mut topology: DeclaredTopology,
        specification: Specification,
    ) {
        if self.augmented() {
            topology.titrants = std::mem::take(&mut self.topology.titrants);
            topology.compartments = std::mem::take(&mut self.topology.compartments);
        }
        self.topology = topology;
        self.inputs.specification = specification;
    }
}

impl CompiledSystem {
    /// Lift a square physical declaration onto a one-dimensional path.
    /// Each tie is expressed in the extended coordinate order.
    pub fn path_cell(
        &self,
        levers: Vec<crate::declared::AffineLever>,
        release: &[Coordinate],
        ties: Vec<crate::declared::Section>,
        section: crate::declared::Section,
    ) -> Result<Self> {
        use Coordinate::*;
        require(
            !self.inputs.solids.iter().any(|s| s.cage.is_some()),
            "cage hydrate continuation is unsupported",
        )?;
        require(
            self.path.is_none()
                && !self.augmented()
                && self.model.helmholtz().is_some()
                && self.inputs.loading.is_none()
                && !matches!(
                    self.condition,
                    Some(Condition::Spinodal { .. } | Condition::Envelope { .. })
                ),
            "path requires a physical declaration without spinodal or loading",
        )?;
        let prescribed = self.inputs.prescribed_liquid_composition.as_deref();
        let base = prescribed.unwrap_or(&self.n_feed);
        let n = base.len();
        if prescribed.is_some() {
            require(
                (levers.len() == 1 && levers[0].composition && release.is_empty())
                    || (levers.is_empty() && release == [Temperature]),
                "prescribed path requires one composition lever or temperature alone",
            )?;
        }
        if release.contains(&Temperature) {
            require(
                self.inputs
                    .solids
                    .iter()
                    .all(|s| matches!(s.dissolution.law, ReactionLaw::Correlation(_))),
                "temperature path requires solid correlations",
            )?;
        }
        require(levers.len() <= 2, "at most two inventory axes")?;
        for l in &levers {
            let [lo, hi] = l.bounds;
            require(
                lo <= 0.
                    && hi >= 0.
                    && positive(hi - lo)
                    && l.direction.len() == n
                    && l.direction.iter().all(|v| v.is_finite())
                    && crate::feed::neutral(&self.inputs.species, &l.direction),
                "invalid lever bounds or charge",
            )?;
            if l.composition {
                require(
                    l.direction.iter().sum::<f64>().abs()
                        <= self.inputs.policy.tolerances.composition_sum * self.feed_total,
                    "composition direction changes feed total",
                )?;
            }
            for q in [lo, hi] {
                let feed: Vec<_> = base
                    .iter()
                    .zip(&l.direction)
                    .map(|(x, d)| x + q * d)
                    .collect();
                require(
                    feed.iter().copied().all(nonnegative)
                        && positive(feed.iter().sum())
                        && feed.iter().zip(base).all(|(x, y)| (*x > 0.) == (*y > 0.)),
                    "lever changes inventory face",
                )?;
            }
        }
        let axes: Vec<_> = levers.iter().filter(|l| l.composition).collect();
        if !axes.is_empty() {
            let projected = Matrix::from_fn(self.rank(), axes.len(), |i, j| {
                self.b
                    .row(i)
                    .iter()
                    .zip(&axes[j].direction)
                    .map(|(a, b)| a * b)
                    .sum()
            });
            require(
                rank(&projected)? == axes.len(),
                "dependent conserved composition axes",
            )?;
        }
        let mut next = self.clone();
        let physical = self
            .problem()
            .map_or(self.inputs(), DeclaredProblem::inputs)
            .specification
            .clone();
        for &coord in release {
            let field = match coord {
                Temperature => &mut next.inputs.specification.temperature,
                Pressure => &mut next.inputs.specification.pressure,
                Amount(i) => {
                    require(
                        self.condition.is_none() && self.conserves_total_moles,
                        "incompatible pin release",
                    )?;
                    next.topology.release_amount(i)?;
                    continue;
                }
                _ => return Err(invalid("release T, P or a pinned amount")),
            };
            require(!field.is_free(), "already free intensive")?;
            *field = Intensive::Free(field.seed());
            next.fixed_standard = None;
        }
        let added: Vec<_> = (0..levers.len())
            .map(Lever)
            .chain(release.iter().copied())
            .collect();
        next.layout.extend_path(&added, ties.len())?;
        let width = next.layout.unknown_count();
        let equations: Vec<_> = ties.iter().chain([&section]).collect();
        for eq in &equations {
            require(
                eq.normal.len() == width
                    && eq.origin.len() == width
                    && eq.normal.iter().chain(&eq.origin).all(|v| v.is_finite()),
                "invalid path equation",
            )?;
        }
        let extra = next
            .layout
            .free_amounts()
            .count()
            .saturating_sub(next.layout.amount_rank() + physical.targets.len());
        require(
            extra == 0
                && !release.iter().any(|&coord| {
                    matches!(coord, Amount(i)
                if self.phases()[i].amount == AmountKind::Pinned(0.))
                })
                || extra == 1
                    && release.iter().any(|&col| {
                        matches!(col, Amount(_))
                            && section.normal[next.layout.column(col).unwrap()] != 0.
                    }),
            "excess phase requires an independent amount section",
        )?;
        // Pins are counted by their defining equations. A zero-pinned solid
        // without a SolidAffinity row removes no intensive freedom.
        let pins = next
            .phases()
            .iter()
            .filter(|f| f.amount != AmountKind::Free)
            .count();
        let solid_pins = next
            .layout
            .rows()
            .iter()
            .filter(|r| {
                r.kind == RowKind::SolidAffinity
                    && next.layout.column(SolidAmount(r.index)).is_none()
            })
            .count();
        let condition = match next.condition {
            Some(Condition::Critical { .. }) => 2,
            Some(Condition::Spinodal { .. }) => 1,
            _ => 0,
        };
        let free = next
            .layout
            .columns()
            .iter()
            .filter(|col| matches!(col, Temperature | Pressure | Lever(_)))
            .count();
        require(
            free == usize::from(prescribed.is_some())
                + pins
                + solid_pins
                + physical.targets.len()
                + condition
                + ties.len()
                + 1,
            "path degrees of freedom",
        )?;
        let normals = Matrix::from_fn(equations.len(), width, |i, j| equations[i].normal[j]);
        require(
            rank(&normals)? == equations.len(),
            "dependent path equations",
        )?;
        next.path = Some(crate::declared::PathCell {
            composition_floor: None,
            levers,
            ties,
            section,
            physical,
            targets: vec![],
            provisional: false,
        });
        Ok(next)
    }

    pub fn with_section(&self, section: crate::declared::Section) -> Result<Self> {
        let mut next = self.clone();
        let n = self.layout.unknown_count();
        require(
            section.normal.len() == n
                && section.origin.len() == n
                && section.normal.iter().any(|a| *a != 0.)
                && section
                    .normal
                    .iter()
                    .chain(&section.origin)
                    .all(|a| a.is_finite()),
            "invalid section",
        )?;
        next.path
            .as_mut()
            .ok_or_else(|| invalid("missing path"))?
            .section = section;
        Ok(next)
    }

    pub(crate) fn frozen_path(&self, at: &crate::rows::PhasePoint) -> Result<Self> {
        let path = self.path.as_ref().unwrap();
        let mut a = self.inputs.clone();
        a.feed.kind = FeedKind::Amounts;
        a.feed.solvent.clear();
        a.feed.values = at.feed.clone();
        a.specification = path.physical.clone();
        a.freeze_saturation();
        let s = &mut a.specification;
        for (v, x) in [
            (&mut s.temperature, at.temperature),
            (&mut s.pressure, at.pressure),
        ] {
            *v = if v.is_free() && !path.physical.targets.is_empty() {
                Intensive::Free(Some(x))
            } else {
                Intensive::Fixed(x)
            };
        }
        for (kind, target) in &mut s.targets {
            if let Some((_, d)) = path.targets.iter().find(|(k, _)| k == kind) {
                let q = at.point[self.layout.column(Coordinate::Lever(0)).unwrap()];
                match target {
                    TargetValue::Molar(x) | TargetValue::Extensive(x) => *x += q * d,
                }
            }
        }
        let fixed = compile_declared(
            self.model(),
            &DeclaredProblem::new(self.topology.clone(), a)?
                .with_solid_calorics(self.solid_calorics().to_vec())?,
        )?;
        require(
            fixed.b() == self.b() && fixed.phases() == self.phases(),
            "path changed conserved support",
        )?;
        let mut fixed = fixed;
        for (s, &present) in fixed.solids.iter_mut().zip(&at.present) {
            s.present = present;
        }
        Ok(fixed)
    }
}

impl CompiledSystem {
    pub(crate) fn switch_vle(&mut self) -> Result<()> {
        require(
            self.path.is_some() && self.phases().len() == 2,
            "invalid VLE passage",
        )?;
        self.topology.switch_vle();
        Ok(())
    }
}

impl CompiledSystem {
    /// Freeze a classified solid face throughout a continuation correction.
    pub fn with_solid_presence(&self, present: &[bool]) -> Result<Self> {
        require(
            self.path.is_some() && present.len() == self.solids.len(),
            "invalid path solid face",
        )?;
        let mut next = self.clone();
        for (s, &active) in next.solids.iter_mut().zip(present) {
            require(
                !active || s.column.is_some(),
                "pinned solid cannot be active",
            )?;
            s.present = active;
        }
        Ok(next)
    }
    pub fn boundary_pin(&self, col: Coordinate) -> Result<Self> {
        require(
            self.condition.is_none() && self.path.is_some(),
            "boundary requires a regular path",
        )?;
        let mut next = self.clone();
        let j = next.layout.boundary_pin(col)?;
        match col {
            Coordinate::Amount(i) => next.topology.pin_zero(i),
            Coordinate::SolidAmount(i) => {
                next.inputs.solids[i].amount = AmountKind::Pinned(0.);
                next.solids[i].present = false;
            }
            _ => unreachable!(),
        }
        for (i, s) in next.solids.iter_mut().enumerate() {
            s.column = next.layout.column(Coordinate::SolidAmount(i));
        }
        for tie in &mut next.path.as_mut().unwrap().ties {
            require(tie.normal[j] == 0., "tie involves pinned amount")?;
            tie.normal.remove(j);
            tie.origin.remove(j);
        }
        Ok(next)
    }
}
