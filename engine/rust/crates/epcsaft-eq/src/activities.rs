//! Standards are in J/mol. The defining equations use g/(RT) on the EOS
//! density gauge. Derivative columns are ordinary partials, not Taylor coefficients.
use crate::{
    compile::{CompiledModel, CompiledSystem, lu_controls},
    declared::DeclaredInputs,
    feed::{check_composition, neutral},
    math::{Matrix, PivotedQr},
    problem::*,
    stoichiometry::product,
};
use epcsaft_core::{identity::exact_zero_dot, physical_constants::GAS_CONSTANT_J_PER_MOL_K as R};
use epcsaft_props::{
    HelmholtzModel, ThermochemistryStatus,
    actions::{PressureActionDirection, PropertyObservable},
    density::DensityBranch,
    evaluate_reaction_properties, reaction_thermochemistry_density,
    reference::{self as refs, SpeciesActivities},
};

pub const EOS_STANDARD_STATE_ID: &str = "eos-helmholtz-coordinate-basis";
pub const IDEAL_MOLE_FRACTION_STANDARD_STATE_ID: &str = "ideal-mole-fraction";
pub const IDEAL_MOLARITY_STANDARD_STATE_ID: &str = "ideal-molarity-1-mol-per-litre";

fn invalid(cause: impl std::fmt::Debug) -> DeclaredError {
    DeclaredError::InvalidInput(format!("{cause:?}"))
}
fn refused(operation: RefusedOperation, detail: impl Into<String>) -> DeclaredError {
    DeclaredError::RefusedOperation {
        operation,
        detail: detail.into(),
    }
}

#[derive(Clone, Debug)]
pub struct NeutralReferenceReactionDiagnostic {
    pub reaction_index: usize,
    pub reference: refs::ReactionDiagnostic,
}
impl NeutralReferenceReactionDiagnostic {
    pub fn partial(&self, t: usize, p: usize) -> Option<f64> {
        self.reference
            .derivatives
            .iter()
            .find(|d| d.temperature_order == t && d.pressure_order == p && d.parameters.is_empty())?
            .value
    }
    fn need(&self, t: usize, p: usize) -> Result<f64> {
        self.partial(t, p).ok_or_else(|| {
            refused(
                RefusedOperation::SourceRecovery,
                format!(
                    "reaction {} reference derivative ({t},{p}) unavailable",
                    self.reaction_index
                ),
            )
        })
    }
}

#[derive(Clone, Debug)]
pub struct StandardTerm {
    /// Species standard g/(RT), indexed by temperature order, then species.
    pub derivative: Vec<Vec<f64>>,
    pub pressure_derivative: Vec<f64>,
    pub pressure_second_derivative: Vec<f64>,
    /// Remaining nonthermal partials, indexed by temperature and pressure orders.
    pub mixed: Vec<(usize, usize, Vec<f64>)>,
    pub reference_diagnostics: Vec<NeutralReferenceReactionDiagnostic>,
}
#[derive(Clone, Debug)]
pub struct ReactionStandardSeries {
    /// Dimensional reaction targets and species Gibbs energies in J/mol/K^k.
    pub targets: Vec<Vec<f64>>,
    pub gibbs: Vec<Vec<f64>>,
    pub standard: StandardTerm,
}

fn declaration(d: &NeutralReference) -> Result<refs::NeutralReferenceDeclaration> {
    Ok(refs::NeutralReferenceDeclaration {
        solvent_index: d.solvent_index.ok_or_else(|| invalid("missing solvent"))?,
        solute_molality_ratios: d.solute_molality_ratios.clone(),
        standard_molality_mol_per_kg: d.standard_molality_mol_per_kg,
        species_reference: d
            .species_reference
            .iter()
            .map(|r| match r {
                SpeciesReference::PureLiquid => refs::SpeciesReference::PureLiquid,
                SpeciesReference::PureGas => refs::SpeciesReference::PureGas,
                SpeciesReference::InfiniteDilution => refs::SpeciesReference::InfiniteDilution,
            })
            .collect(),
    })
}
fn basis(b: ReferenceSourceBasis) -> refs::ReferenceSourceBasis {
    match b {
        ReferenceSourceBasis::CommonMolalityInfiniteDilution => {
            refs::ReferenceSourceBasis::CommonMolalityInfiniteDilution
        }
        ReferenceSourceBasis::RawMoleFractionInfiniteDilution => {
            refs::ReferenceSourceBasis::RawMoleFractionInfiniteDilution
        }
    }
}
fn references(
    model: &HelmholtzModel,
    d: &NeutralReference,
    laws: &[ReactionSpec],
    t: f64,
    p: f64,
    order: usize,
) -> Result<Vec<NeutralReferenceReactionDiagnostic>> {
    let (indices, rows): (Vec<_>, Vec<_>) = laws
        .iter()
        .enumerate()
        .filter_map(|(i, r)| {
            let a = r.reference?;
            Some((
                i,
                refs::ReactionReference {
                    stoichiometry: r.stoichiometry.clone(),
                    reference_pressure_pa: a.reference_pressure_pa,
                    source_basis: basis(a.source_basis),
                },
            ))
        })
        .unzip();
    let values = model
        .reaction_references(t, p, &declaration(d)?, &rows, order)
        .map_err(|e| refused(RefusedOperation::SourceRecovery, format!("{e:?}")))?;
    // A missing pure standard is a declaration refusal, distinct from
    // failure of a higher derivative of an admitted standard.
    for (&row, diagnostic) in indices.iter().zip(values.iter()) {
        for (i, kind) in d.species_reference.iter().enumerate() {
            if *kind == SpeciesReference::InfiniteDilution
                || Some(i) == d.solvent_index
                || laws[row].stoichiometry[i] == 0.
                || diagnostic.species[i].is_some()
            {
                continue;
            }
            let mut x = vec![0.; diagnostic.species.len()];
            x[i] = 1.;
            let branch = if *kind == SpeciesReference::PureGas {
                DensityBranch::Vapor
            } else {
                DensityBranch::Liquid
            };
            let reference = model
                .close_reference(t, diagnostic.reference_pressure_pa, &x, branch)
                .map_err(invalid)?;
            if reference.status == refs::MixingStatus::BranchUnavailable {
                return Err(DeclaredError::InvalidInput(format!(
                    "pure reference species {i}: {} branch not established by the finite search: {}",
                    if branch == DensityBranch::Vapor {
                        "vapor"
                    } else {
                        "liquid"
                    },
                    reference.cause
                )));
            }
        }
    }
    Ok(indices
        .into_iter()
        .zip(values.iter())
        .map(|(reaction_index, r)| NeutralReferenceReactionDiagnostic {
            reaction_index,
            reference: r.clone(),
        })
        .collect())
}

pub(crate) fn log_molal_scale(mass_kg_per_mol: f64, standard_molality: f64) -> f64 {
    (mass_kg_per_mol * standard_molality).ln()
}

pub(crate) fn property_law(c: &ReactionLogPolynomial) -> epcsaft_props::ReactionLogPolynomial {
    let [a, b, cc, d, e, f] = c.coefficients;
    epcsaft_props::ReactionLogPolynomial {
        a,
        b,
        c: cc,
        d,
        e,
        f,
        reference_temperature: c.reference_temperature,
        temperature_min: c.temperature_min,
        temperature_max: c.temperature_max,
        standard_state_id: c.standard_state_id.clone(),
    }
}

fn log_k(r: &ReactionSpec, t: f64, id: &str) -> Result<[f64; 4]> {
    match &r.law {
        ReactionLaw::EquilibriumConstant(k) if positive(*k) => Ok([k.ln(), 0., 0., 0.]),
        ReactionLaw::Correlation(c) => {
            require(
                r.reference.is_some() || c.standard_state_id == id,
                "reaction standard-state mismatch",
            )?;
            let v = evaluate_reaction_properties(&property_law(c), t).map_err(invalid)?;
            Ok([
                v.ln_k,
                v.derivative,
                v.second_derivative,
                v.third_derivative,
            ])
        }
        _ => Err(invalid("expected a positive K or a correlation")),
    }
}

#[derive(Clone, Debug)]
pub struct SolidLogK {
    pub log_k: f64,
    pub log_k_slope: Option<f64>,
    pub reference: NeutralReferenceReactionDiagnostic,
}
/// Density-basis equilibrium constant at the source pressure. The solid
/// pressure correction V_s(P-P_ref)/(RT) belongs to the solid Gibbs row.
pub fn solid_log_k_and_slope(
    model: &HelmholtzModel,
    d: &NeutralReference,
    solid: &SolidSpec,
    t: f64,
    p: f64,
) -> Result<SolidLogK> {
    let r = solid_law(solid);
    require(
        positive(t)
            && positive(p)
            && r.stoichiometry.iter().any(|&v| v != 0.)
            && positive(solid.molar_volume_m3_per_mol)
            && matches!(
                solid.amount,
                AmountKind::Free | AmountKind::Pinned(0.0) | AmountKind::Saturated
            )
            && solid.pressure_min_pa.is_none_or(|v| positive(v) && p >= v)
            && solid.pressure_max_pa.is_none_or(|v| positive(v) && p <= v)
            && r.reference
                .and_then(|a| a.reference_pressure_pa)
                .is_some_and(positive),
        "invalid solid declaration or pressure",
    )?;
    let l = log_k(r, t, EOS_STANDARD_STATE_ID)?;
    let reference = references(model, d, std::slice::from_ref(r), t, p, 1)?.remove(0);
    let log_k = l[0] + reference.reference.log_scale + reference.need(0, 0)?;
    let log_k_slope = match r.law {
        ReactionLaw::Correlation(_) => reference.partial(1, 0).map(|v| v + l[1]),
        _ => None,
    };
    require(
        log_k.is_finite() && log_k_slope.is_none_or(f64::is_finite),
        "nonfinite solid standard",
    )?;
    Ok(SolidLogK {
        log_k,
        log_k_slope,
        reference,
    })
}

fn reaction_target(
    model: &CompiledModel,
    r: &ReactionSpec,
    t: f64,
    reference: Option<&NeutralReferenceReactionDiagnostic>,
    order: usize,
) -> Result<[f64; 4]> {
    let species = if let Some(record) = model
        .helmholtz()
        .and_then(HelmholtzModel::thermochemistry)
        .filter(|_| reference.is_none())
    {
        Some(reaction_thermochemistry_density(record, &r.stoichiometry, t).map_err(invalid)?)
    } else {
        None
    };
    let mut g = [0.; 4];
    match &r.law {
        ReactionLaw::SpeciesThermochemistry if reference.is_none() => {
            let s = species.ok_or_else(|| {
                refused(
                    RefusedOperation::Thermochemistry,
                    format!("{} at {t} K: MissingRecord", r.name),
                )
            })?;
            if s.status != ThermochemistryStatus::Available {
                return Err(refused(
                    RefusedOperation::Thermochemistry,
                    format!("{} at {t} K: {}", r.name, s.cause),
                ));
            }
            return Ok(s.gibbs_derivatives);
        }
        ReactionLaw::AffinityJPerMol(v) if reference.is_none() => g[0] = *v,
        _ => {
            let mut l = log_k(r, t, model.standard_state_id())?;
            if let Some(d) = reference {
                l[0] += d.reference.log_scale;
                for (k, v) in l.iter_mut().enumerate().take(order + 1) {
                    *v += d.need(k, 0)?;
                }
            }
            for k in 0..=3 {
                g[k] = -R * (t * l[k] + if k == 0 { 0. } else { k as f64 * l[k - 1] });
            }
        }
    }
    if let Some(s) = species.filter(|s| s.status == ThermochemistryStatus::Available) {
        let norm = |v: [f64; 4]| v[0].hypot(t * v[1]).hypot(t * t * v[2]);
        let delta = std::array::from_fn(|k| g[k] - s.gibbs_derivatives[k]);
        require(
            norm(delta) <= f64::EPSILON.sqrt() * norm(g).max(1.),
            "reaction inconsistent with species thermochemistry",
        )?;
    }
    Ok(g)
}

pub(crate) fn reaction_matrix(a: &DeclaredInputs) -> Matrix {
    Matrix::from_fn(a.reactions.len(), a.species.len(), |i, j| {
        a.reactions[i].stoichiometry[j]
    })
}

fn check_residual(nu: &Matrix, x: &[f64], rhs: &[f64]) -> Result<()> {
    let norm = |v: &[f64]| v.iter().copied().fold(0f64, f64::hypot);
    let residual = product(nu, x)
        .iter()
        .zip(rhs)
        .fold(0f64, |v, (a, b)| v.hypot(a - b));
    let criterion = f64::EPSILON.sqrt() * norm(rhs).max(1.);
    if !residual.is_finite() || residual > criterion {
        return Err(DeclaredError::InvalidInput(format!(
            "inconsistent standard state: residual {residual}, criterion {criterion}"
        )));
    }
    Ok(())
}

/// Evaluate the same minimum-norm species gauge for the center and each
/// derivative. A supplied species standard is constant in J/mol.
pub fn reaction_standard_series(
    model: &CompiledModel,
    a: &DeclaredInputs,
    t: f64,
    p: f64,
    order: usize,
) -> Result<ReactionStandardSeries> {
    require(
        positive(t) && positive(p) && order <= 3,
        "invalid standard series request",
    )?;
    let n = a.species.len();
    require(
        model.kind() == a.model
            && model
                .helmholtz()
                .is_none_or(|m| m.parameters().component_count() == n),
        "standard series model mismatch",
    )?;
    let laws = &a.reactions;
    let supplied = &a.standard_gibbs_j_per_mol;
    require(
        n > 0
            && laws.iter().all(|r| {
                r.stoichiometry.len() == n
                    && r.stoichiometry.iter().all(|x| x.is_finite())
                    && r.stoichiometry.iter().any(|&v| v != 0.)
            })
            && (supplied.is_empty()
                || (supplied.len() == n
                    && supplied.iter().all(|v| v.is_finite())
                    && a.source_reference.is_none())),
        "invalid standard state dimensions or values",
    )?;
    let diagnostics = if laws.iter().any(|r| r.reference.is_some()) {
        references(
            model
                .helmholtz()
                .ok_or_else(|| invalid("reference requires EOS"))?,
            a.source_reference
                .as_ref()
                .ok_or_else(|| invalid("missing source reference"))?,
            laws,
            t,
            p,
            order,
        )?
    } else {
        vec![]
    };
    let mut targets = vec![vec![0.; laws.len()]; order + 1];
    for (i, r) in laws.iter().enumerate() {
        let g = reaction_target(
            model,
            r,
            t,
            diagnostics.iter().find(|d| d.reaction_index == i),
            order,
        )?;
        if !supplied.is_empty() && a.specification.temperature.is_free() {
            let scale = f64::EPSILON.sqrt() * g[0].abs().max(1.);
            require(
                (1..=3).all(|k| g[k].abs() * t.powi(k as i32) <= scale),
                "temperature-dependent species standards required",
            )?;
        }
        for (k, v) in targets.iter_mut().enumerate() {
            v[i] = g[k];
        }
    }
    let nu = reaction_matrix(a);
    let qr = PivotedQr::factor(&nu, lu_controls(&nu)).map_err(invalid)?;
    let solve = |rhs: &[f64]| qr.minimum_norm(rhs).map_err(invalid);
    let mut gibbs = vec![vec![0.; n]; order + 1];
    if supplied.is_empty() {
        for (v, rhs) in gibbs.iter_mut().zip(&targets) {
            *v = solve(rhs)?;
        }
    } else {
        gibbs[0].clone_from(supplied);
    }
    check_residual(&nu, &gibbs[0], &targets[0])?;
    let mut derivative = gibbs.clone();
    for k in 0..=order {
        for i in 0..n {
            derivative[k][i] = gibbs[k][i] / (R * t)
                - if k == 0 {
                    0.
                } else {
                    k as f64 * derivative[k - 1][i] / t
                };
        }
        if k > 0 && !diagnostics.is_empty() {
            check_residual(&nu, &gibbs[k], &targets[k])?;
        }
    }
    require(
        derivative.iter().flatten().all(|v| v.is_finite()),
        "nonfinite reduced standard",
    )?;
    let mut standard = StandardTerm {
        derivative,
        pressure_derivative: vec![0.; n],
        pressure_second_derivative: vec![0.; n],
        mixed: vec![],
        reference_diagnostics: diagnostics,
    };
    if !standard.reference_diagnostics.is_empty() {
        for b in 1..=order {
            for k in 0..=order - b {
                let mut rhs = vec![0.; laws.len()];
                for d in &standard.reference_diagnostics {
                    rhs[d.reaction_index] = -d.need(k, b)?;
                }
                let v = solve(&rhs)?;
                check_residual(&nu, &v, &rhs)?;
                match (k, b) {
                    (0, 1) => standard.pressure_derivative = v,
                    (0, 2) => standard.pressure_second_derivative = v,
                    _ => standard.mixed.push((k, b, v)),
                }
            }
        }
    }
    Ok(ReactionStandardSeries {
        targets,
        gibbs,
        standard,
    })
}

/// For a solved phase supply the actual density. Independent driving-force
/// snapshots close density on the requested pressure branch.
#[derive(Clone, Copy, Debug)]
pub struct PhaseSnapshot<'a> {
    pub kind: PhaseKind,
    pub temperature: f64,
    pub pressure: f64,
    pub mole_fractions: &'a [f64],
    pub amount_mol: Option<f64>,
    pub molar_density: Option<f64>,
    pub standard_state_id: Option<&'a str>,
}
impl PhaseSnapshot<'_> {
    fn branch(&self) -> DensityBranch {
        match self.kind {
            PhaseKind::Liquid => DensityBranch::Liquid,
            PhaseKind::Vapor => DensityBranch::Vapor,
        }
    }
}

#[derive(Clone, Debug)]
pub struct ReactionActivities {
    pub reaction_index: usize,
    pub species: SpeciesActivities,
    pub basis: &'static str,
    pub log_quotient: Option<f64>,
    pub reference_pressure_pa: Option<f64>,
    pub standard_pressure_pa: Option<f64>,
    pub log_pressure_quotient: Option<f64>,
    /// Independent T, P and normalized amount directions e_j - x.
    pub log_pressure_quotient_actions: Vec<Option<f64>>,
    pub pressure_cause: Option<String>,
}
#[derive(Clone, Debug, PartialEq)]
pub enum DrivingForceStatus {
    Available,
    GaugeDependent,
    StandardUnavailable,
    SpeciesUnavailable,
    PhaseUnavailable,
    Nonfinite,
}
#[derive(Clone, Debug)]
pub struct DrivingForce {
    pub status: DrivingForceStatus,
    pub j_per_mol: Option<f64>,
    pub reduced: Option<f64>,
    pub cause: String,
}
impl DrivingForce {
    fn missing(status: DrivingForceStatus, cause: impl Into<String>) -> Self {
        Self {
            status,
            j_per_mol: None,
            reduced: None,
            cause: cause.into(),
        }
    }
    fn new(v: f64, t: f64) -> Self {
        if !v.is_finite() {
            return Self::missing(DrivingForceStatus::Nonfinite, "nonfinite reduced force");
        }
        let j = R * t * v;
        if !j.is_finite() {
            return Self {
                reduced: Some(v),
                ..Self::missing(DrivingForceStatus::Nonfinite, "nonfinite dimensional force")
            };
        }
        Self {
            status: DrivingForceStatus::Available,
            j_per_mol: Some(j),
            reduced: Some(v),
            cause: String::new(),
        }
    }
}
fn activities(log_activities: Vec<Option<f64>>) -> SpeciesActivities {
    let activities = log_activities
        .iter()
        .map(|v| {
            let x = (*v)?;
            let a = x.exp();
            (positive(a) || x == f64::NEG_INFINITY).then_some(a)
        })
        .collect();
    SpeciesActivities {
        log_activities,
        activities,
    }
}
fn snapshot(
    model: &CompiledModel,
    species: &[Species],
    tol: f64,
    s: &PhaseSnapshot<'_>,
    close: bool,
) -> Result<SpeciesActivities> {
    let x = s.mole_fractions;
    require(
        (x.iter().sum::<f64>() - 1.).abs() <= tol,
        "snapshot mole fractions must sum to one",
    )?;
    check_composition(species, x, tol)?;
    require(
        positive(s.temperature)
            && positive(s.pressure)
            && s.amount_mol
                .is_none_or(|v| if close { positive(v) } else { nonnegative(v) })
            && s.molar_density.is_none_or(positive),
        "invalid snapshot units",
    )?;
    require(
        s.kind != PhaseKind::Vapor
            || model.admits_charged_vapor()
            || species
                .iter()
                .zip(x)
                .all(|(s, &v)| v == 0. || s.charge == 0),
        "charged vapor outside permittivity domain",
    )?;
    if s.standard_state_id
        .is_some_and(|id| id != model.standard_state_id())
    {
        return Err(refused(
            RefusedOperation::SourceRecovery,
            "snapshot standard mismatch",
        ));
    }
    if model.kind().is_ideal_solution() {
        require(
            s.kind == PhaseKind::Liquid,
            "ideal solution requires liquid",
        )?;
    }
    let t = s.temperature;
    let p = s.pressure;
    let mut logs: Vec<_> = x.iter().map(|v| Some(v.ln())).collect();
    match model {
        CompiledModel::Helmholtz(m) => {
            let state = if let Some(rho) = s.molar_density.filter(|_| !close) {
                m.state(t, rho, x, false, Default::default())
                    .map_err(invalid)?
            } else {
                let state = m
                    .state_at_pressure(t, p, x, s.branch(), None, false, false, Default::default())
                    .map_err(|e| refused(RefusedOperation::DensityClosure, format!("{e:?}")))?;
                if let Some(why) = state.density_loop.snapshot_refusal(
                    state.density_branch,
                    state.molar_density,
                    s.branch(),
                    m.parameters(),
                    x,
                ) {
                    return Err(refused(RefusedOperation::DensityClosure, why));
                }
                state
            };
            for (i, v) in logs.iter_mut().enumerate() {
                if x[i] > 0. {
                    *v = state.residual_chemical_potential_over_rt[i]
                        .map(|mu| x[i].ln() + mu - (1. / state.molar_density).ln());
                }
            }
        }
        CompiledModel::IdealGas => {
            require(s.kind == PhaseKind::Vapor, "ideal gas requires vapor")?;
            for v in logs.iter_mut().flatten() {
                *v += (p / (R * t)).ln();
            }
        }
        CompiledModel::IdealMolarity {
            solution_volume_m3,
            solvent_index,
        } => {
            let n = s
                .amount_mol
                .filter(|&v| positive(v))
                .ok_or_else(|| invalid("molarity requires absolute mol"))?;
            require(solvent_index.is_none_or(|i| x[i] > 0.), "absent solvent")?;
            for (i, v) in logs.iter_mut().enumerate() {
                *v = Some(if Some(i) == *solvent_index {
                    0.
                } else {
                    n.ln() + x[i].ln() - solution_volume_m3.ln() - 1000f64.ln()
                });
            }
        }
        CompiledModel::IdealMoleFraction => {}
    }
    Ok(activities(logs))
}
fn log_q(nu: &[f64], species: &SpeciesActivities) -> Option<f64> {
    let q = nu
        .iter()
        .zip(&species.log_activities)
        .filter(|(v, _)| **v != 0.)
        .try_fold(0., |q, (v, a)| Some(q + v * (*a)?))?;
    (!q.is_nan()).then_some(q)
}

fn pressure_columns(
    m: &HelmholtzModel,
    s: &PhaseSnapshot<'_>,
) -> Vec<std::result::Result<Vec<Option<f64>>, String>> {
    let x = s.mole_fractions;
    let directions: Vec<_> = (0..x.len() + 2)
        .map(|k| PressureActionDirection {
            temperature: f64::from(k == 0),
            pressure: f64::from(k == 1),
            composition: x
                .iter()
                .enumerate()
                .map(|(j, x)| if k < 2 { 0. } else { f64::from(k == j + 2) - x })
                .collect(),
            parameter: vec![],
        })
        .collect();
    let obs = [PropertyObservable::LogFugacityCoefficient];
    let values = |b: epcsaft_props::actions::PropertyActionBatch| {
        b.results.into_iter().map(|v| v.action).collect()
    };
    // Neutral directions share one root. Ion insertions can be refused
    // independently without losing temperature or pressure information.
    let neutral: Vec<_> = directions
        .iter()
        .enumerate()
        .filter(|(k, _)| *k < 2 || m.parameters().fixed.charge_number[*k - 2] == 0)
        .collect();
    let batch: Vec<_> = neutral.iter().map(|(_, d)| (*d).clone()).collect();
    let mut columns = vec![None; directions.len()];
    if let Ok(results) =
        m.pressure_first_actions(s.temperature, s.pressure, x, s.branch(), &obs, &batch)
    {
        for ((k, _), b) in neutral.into_iter().zip(results) {
            columns[k] = Some(values(b));
        }
    }
    columns
        .into_iter()
        .zip(directions)
        .map(|(col, d)| match col {
            Some(v) => Ok(v),
            None => m
                .pressure_actions(s.temperature, s.pressure, x, s.branch(), &obs, &[d])
                .map(values)
                .map_err(|e| format!("{e:?}")),
        })
        .collect()
}

/// Report every declared reaction for one physical phase, retaining missing
/// pressure actions separately from the source-basis quotient.
pub fn reaction_activities(
    c: &CompiledSystem,
    s: &PhaseSnapshot<'_>,
) -> Result<Vec<ReactionActivities>> {
    let density = snapshot(
        c.model(),
        &c.inputs().species,
        c.inputs().policy.tolerances.composition_sum,
        s,
        false,
    )?;
    let (t, p) = (s.temperature, s.pressure);
    let a = c.inputs();
    let mut columns = None;
    let diagnostics = if let (Some(m), Some(d)) = (c.model().helmholtz(), &a.source_reference) {
        // Compartments share the declared fixed base pressure for reaction standards.
        let base = if c.topology().compartments().is_empty() {
            p
        } else {
            c.seed_pressure()
        };
        references(m, d, &a.reactions, t, base, 0)?
    } else {
        vec![]
    };
    let mut out = vec![];
    for (i, r) in a.reactions.iter().enumerate() {
        let nu = &r.stoichiometry;
        let mut name = c.model().standard_state_id();
        let diag = diagnostics.iter().find(|d| d.reaction_index == i);
        let species = if let (Some(refd), Some(reference), Some(d)) =
            (diag, r.reference, &a.source_reference)
        {
            let common =
                reference.source_basis == ReferenceSourceBasis::CommonMolalityInfiniteDilution;
            name = if common {
                "common-molality-infinite-dilution; EOS single-ion convention"
            } else {
                "raw-mole-fraction-species-reference; EOS single-ion convention"
            };
            let solvent = d.solvent_index.unwrap();
            let scale = if common {
                log_molal_scale(
                    a.species[solvent].molar_mass_kg_per_mol.unwrap(),
                    d.standard_molality_mol_per_kg,
                )
            } else {
                0.
            };
            activities(
                density
                    .log_activities
                    .iter()
                    .enumerate()
                    .map(|(j, v)| {
                        Some(
                            (*v)?
                                - refd.reference.species[j]?
                                - if j == solvent { 0. } else { scale },
                        )
                    })
                    .collect(),
            )
        } else {
            density.clone()
        };
        let standard_pressure_pa =
            r.reference
                .and_then(|a| a.reference_pressure_pa)
                .or_else(|| {
                    c.model()
                        .helmholtz()?
                        .thermochemistry()
                        .map(|d| d.standard_pressure)
                });
        let dnu = nu.iter().sum::<f64>();
        let log_pressure_quotient = standard_pressure_pa
            .and_then(|p0| Some(log_q(nu, &density)? + dnu * (R * t / p0).ln()));
        let mut pressure_cause = None;
        let mut actions = vec![];
        if let Some(m) = c.model().helmholtz() {
            if log_pressure_quotient.is_some_and(f64::is_finite) {
                for (k, col) in columns
                    .get_or_insert_with(|| pressure_columns(m, s))
                    .iter()
                    .enumerate()
                {
                    let v = col.as_ref().ok().and_then(|v| {
                        nu.iter().enumerate().filter(|(_, w)| **w != 0.).try_fold(
                            if k == 1 { dnu / p } else { 0. },
                            |acc, (j, w)| {
                                let dx = if k < 2 {
                                    0.
                                } else {
                                    f64::from(k == j + 2) / s.mole_fractions[j] - 1.
                                };
                                Some(acc + w * ((*v.get(j)?)? + dx))
                            },
                        )
                    });
                    if v.is_none() {
                        pressure_cause.get_or_insert_with(|| {
                            col.as_ref()
                                .err()
                                .cloned()
                                .unwrap_or_else(|| "log fugacity action unavailable".into())
                        });
                    }
                    actions.push(v);
                }
            } else if standard_pressure_pa.is_none() {
                pressure_cause = Some("standard pressure undeclared".into());
            } else {
                pressure_cause = Some("pressure actions require finite activities".into());
                actions.resize(nu.len() + 2, None);
            }
        }
        out.push(ReactionActivities {
            reaction_index: i,
            log_quotient: log_q(nu, &species),
            species,
            basis: name,
            reference_pressure_pa: diag.map(|d| d.reference.reference_pressure_pa),
            standard_pressure_pa,
            log_pressure_quotient,
            log_pressure_quotient_actions: actions,
            pressure_cause,
        });
    }
    Ok(out)
}

fn driving_snapshot(
    model: &CompiledModel,
    species: &[Species],
    tol: f64,
    s: &PhaseSnapshot<'_>,
    nu: &[f64],
) -> Result<std::result::Result<SpeciesActivities, DrivingForce>> {
    use DrivingForceStatus::*;
    if !neutral(species, nu) {
        return Ok(Err(DrivingForce::missing(
            GaugeDependent,
            "net charge requires electrochemical potential",
        )));
    }
    let values = match snapshot(model, species, tol, s, true) {
        Ok(v) => v,
        Err(DeclaredError::RefusedOperation { operation, detail }) => {
            return Ok(Err(DrivingForce::missing(
                if operation == RefusedOperation::DensityClosure {
                    PhaseUnavailable
                } else {
                    StandardUnavailable
                },
                detail,
            )));
        }
        Err(e) => return Err(e),
    };
    for (i, &v) in nu.iter().enumerate() {
        if v != 0. && !values.log_activities[i].is_some_and(f64::is_finite) {
            return Ok(Err(DrivingForce::missing(
                SpeciesUnavailable,
                format!("absent or unavailable species {i}"),
            )));
        }
    }
    Ok(Ok(values))
}

/// Products-positive reaction affinity, -ΔG, with source transfer applied once.
pub fn reaction_affinity(
    c: &CompiledSystem,
    s: &PhaseSnapshot<'_>,
    reaction_index: usize,
) -> Result<DrivingForce> {
    let a = c.inputs();
    let r = a
        .reactions
        .get(reaction_index)
        .ok_or_else(|| invalid("reaction index"))?;
    snapshot_affinity(
        c.model(),
        &a.species,
        a.policy.tolerances.composition_sum,
        s,
        r,
        a.source_reference.as_ref(),
    )
}

/// A measured snapshot has no equilibrium inventory, independent reaction
/// basis or feasible phase topology. Only its activity convention is needed.
pub fn snapshot_affinity(
    model: &CompiledModel,
    species: &[Species],
    tol: f64,
    s: &PhaseSnapshot<'_>,
    r: &ReactionSpec,
    source: Option<&NeutralReference>,
) -> Result<DrivingForce> {
    let nu = &r.stoichiometry;
    require(
        nu.len() == species.len()
            && nu.iter().all(|v| v.is_finite())
            && nu.iter().any(|&v| v != 0.),
        "reaction requires a finite nonzero stoichiometry",
    )?;
    let values = match driving_snapshot(model, species, tol, s, nu)? {
        Ok(v) => v,
        Err(e) => return Ok(e),
    };
    let t = s.temperature;
    let target = (|| {
        if model.kind().is_ideal_solution()
            && (r.reference.is_some() || matches!(r.law, ReactionLaw::AffinityJPerMol(_)))
        {
            return Err(invalid(
                "ideal solution refuses reaction references and affinities",
            ));
        }
        let d = if r.reference.is_some() {
            Some(
                references(
                    model
                        .helmholtz()
                        .ok_or_else(|| invalid("reference requires EOS"))?,
                    source.ok_or_else(|| invalid("missing source reference"))?,
                    std::slice::from_ref(r),
                    t,
                    s.pressure,
                    0,
                )?
                .remove(0),
            )
        } else {
            None
        };
        reaction_target(model, r, t, d.as_ref(), 0)
    })();
    match target {
        Ok(v) => Ok(DrivingForce::new(
            -v[0] / (R * t) - log_q(nu, &values).unwrap_or(f64::NAN),
            t,
        )),
        Err(e) => Ok(DrivingForce::missing(
            DrivingForceStatus::StandardUnavailable,
            format!("{e:?}"),
        )),
    }
}
pub fn phase_transfer_driving_force(
    c: &CompiledSystem,
    donor: &PhaseSnapshot<'_>,
    receiver: &PhaseSnapshot<'_>,
    transfer: &[f64],
) -> Result<DrivingForce> {
    snapshot_transfer(
        c.model(),
        &c.inputs().species,
        c.inputs().policy.tolerances.composition_sum,
        donor,
        receiver,
        transfer,
    )
}

pub fn snapshot_transfer(
    model: &CompiledModel,
    species: &[Species],
    tol: f64,
    donor: &PhaseSnapshot<'_>,
    receiver: &PhaseSnapshot<'_>,
    transfer: &[f64],
) -> Result<DrivingForce> {
    require(
        donor.temperature == receiver.temperature,
        "phase transfer requires equal temperature",
    )?;
    require(
        model.helmholtz().is_some()
            && transfer.len() == species.len()
            && transfer.iter().all(|v| v.is_finite())
            && transfer.iter().any(|&v| v != 0.),
        "invalid phase transfer",
    )?;
    let from = match driving_snapshot(model, species, tol, donor, transfer)? {
        Ok(v) => v,
        Err(e) => return Ok(e),
    };
    let to = match driving_snapshot(model, species, tol, receiver, transfer)? {
        Ok(v) => v,
        Err(e) => return Ok(e),
    };
    let reduced = transfer
        .iter()
        .enumerate()
        .filter(|(_, v)| **v != 0.)
        .map(|(i, v)| v * (from.log_activities[i].unwrap() - to.log_activities[i].unwrap()))
        .sum();
    Ok(DrivingForce::new(reduced, donor.temperature))
}

pub fn solid_activities(c: &CompiledSystem, amounts_mol: &[f64]) -> Result<Vec<Option<f64>>> {
    require(
        amounts_mol.len() == c.solids().len() && amounts_mol.iter().copied().all(nonnegative),
        "invalid solid amounts",
    )?;
    Ok(amounts_mol
        .iter()
        .map(|&n| (n > 0.).then_some(1.))
        .collect())
}
#[derive(Clone, Debug)]
pub struct SaltMolality {
    pub name: String,
    pub formula: Vec<(usize, u32)>,
    pub molality_mol_per_kg: f64,
}
pub fn salt_solute_molalities(
    model: &HelmholtzModel,
    solvent: usize,
    salts: &[SaltMolality],
) -> Result<Vec<f64>> {
    let z: Vec<_> = model
        .parameters()
        .fixed
        .charge_number
        .iter()
        .map(|&z| f64::from(z))
        .collect();
    require(z.get(solvent) == Some(&0.), "expected a neutral solvent")?;
    let mut values = vec![0.; z.len()];
    for salt in salts {
        require(
            nonnegative(salt.molality_mol_per_kg) && !salt.formula.is_empty(),
            "invalid salt recipe",
        )?;
        let mut counts = vec![0.; z.len()];
        for &(i, n) in &salt.formula {
            require(
                i < z.len() && z[i] != 0. && n > 0 && counts[i] == 0.,
                "expected distinct ions and positive counts",
            )?;
            counts[i] = f64::from(n);
            values[i] += counts[i] * salt.molality_mol_per_kg;
        }
        require(
            exact_zero_dot(&counts, &z).map_err(invalid)?,
            &format!("{} formula unit must be electroneutral", salt.name),
        )?;
    }
    require(
        values.iter().all(|v| v.is_finite()),
        "salt molality overflow",
    )?;
    Ok(values)
}
/// Complete only the requested caloric columns. The density-gauge reaction
/// target is g(T), so the ideal enthalpy constraint is g - T g' + Δν RT.
pub fn phase_caloric(
    c: &CompiledSystem,
    state: &epcsaft_props::State,
    pressure: f64,
    quantity: epcsaft_props::CaloricQuantity,
    basis: epcsaft_props::CaloricBasis,
    mass: bool,
) -> Result<f64> {
    use epcsaft_props::{CaloricBasis::*, CaloricQuantity::*, ideal};
    let a = c.inputs();
    let x = &state.composition;
    let t = state.temperature;
    let label = |q| match q {
        Enthalpy => "enthalpy",
        Entropy => "entropy",
        Gibbs => "Gibbs energy",
    };
    let context = |i: usize, q| {
        format!(
            "species {} {} on {basis:?} basis",
            a.species[i].id,
            label(q)
        )
    };
    let record = c
        .model()
        .helmholtz()
        .and_then(|m| m.thermochemistry())
        .ok_or_else(|| {
            DeclaredError::InvalidInput(format!(
                "{}: missing thermal record",
                context(x.iter().position(|v| *v > 0.).unwrap_or(0), quantity)
            ))
        })?;
    let nu = reaction_matrix(a);
    let required = |i: usize| x[i] > 0. || (0..nu.rows()).any(|r| nu[(r, i)] != 0.);
    let missing: Vec<_> = (0..x.len())
        .filter(|&i| required(i) && record.component_intervals[i].is_empty())
        .collect();
    if c.reference_diagnostics().is_empty()
        && missing.is_empty()
        && (basis == Declared
            || a.reactions
                .iter()
                .all(|r| r.law == ReactionLaw::SpeciesThermochemistry))
    {
        return state
            .caloric_on_basis(quantity, basis, mass)
            .map_err(|e| DeclaredError::InvalidInput(e.to_string()));
    }
    let metadata = |i: usize| record.formation_references.get(i).and_then(Option::as_ref);
    let mut anchor = None;
    let mut thermal = vec![[0.; 2]; x.len()];
    for (i, v) in thermal.iter_mut().enumerate().filter(|(i, _)| required(*i)) {
        if basis != Declared {
            if let Some(reference) = metadata(i) {
                let key = (&reference.reference_state, reference.reference_temperature);
                require(
                    anchor.is_none_or(|a| a == key),
                    &format!(
                        "{}: incompatible reacting anchor reference state or temperature",
                        context(i, quantity)
                    ),
                )?;
                anchor = Some(key);
            } else if !missing.contains(&i) {
                return Err(DeclaredError::InvalidInput(format!(
                    "{}: missing formation reference declaration",
                    context(i, quantity)
                )));
            }
        }
        if missing.contains(&i) {
            continue;
        }
        let interval = ideal::interval(&record.component_intervals[i], t).ok_or_else(|| {
            DeclaredError::InvalidInput(format!(
                "{}: temperature outside thermal interval",
                context(i, quantity)
            ))
        })?;
        let value =
            ideal::thermal(&interval.correlation, t, record.standard_pressure).map_err(invalid)?;
        *v = [value.h, value.s];
    }
    let factor = |indices: &[usize]| {
        let m = Matrix::from_fn(nu.rows(), indices.len(), |r, j| nu[(r, indices[j])]);
        PivotedQr::factor(&m, lu_controls(&m)).map_err(invalid)
    };
    let qr = factor(&missing)?;
    if qr.rank < missing.len() {
        let charge: Vec<_> = a.species.iter().map(|s| s.charge as f64).collect();
        require(
            qr.rank + 1 == missing.len()
                && charge.iter().any(|&z| z != 0.)
                && charge
                    .iter()
                    .enumerate()
                    .all(|(i, &z)| z == 0. || missing.contains(&i))
                && (0..nu.rows()).all(|r| exact_zero_dot(nu.row(r), &charge).unwrap_or(false)),
            &format!(
                "{}: missing thermal record, undetermined neutral caloric reference",
                context(missing[0], quantity)
            ),
        )?;
    }
    let series = reaction_standard_series(c.model(), a, t, pressure, 1)?;
    let mut result = 0.;
    for (j, term) in [Enthalpy, Entropy].into_iter().enumerate() {
        if quantity != Gibbs && quantity != term {
            continue;
        }
        let mut values: Vec<_> = thermal.iter().map(|v| v[j]).collect();
        let dot = |r: usize, v: &[f64]| crate::stoichiometry::dot(nu.row(r), v);
        let consistent = |r: usize, v: &[f64], target: f64| {
            let scale = nu
                .row(r)
                .iter()
                .zip(v)
                .fold(target.abs(), |s, (a, b)| s + (a * b).abs());
            (dot(r, v) - target).abs() <= f64::EPSILON.sqrt() * scale.max(1.)
        };
        if basis != Declared {
            let mut offsets = vec![0.; x.len()];
            let mut unknown = vec![];
            for i in (0..x.len()).filter(|&i| required(i)) {
                let (curve, offset) = metadata(i).map_or((Declared, None), |v| {
                    if j == 0 {
                        (v.enthalpy_basis, v.enthalpy_offset)
                    } else {
                        (v.entropy_basis, v.entropy_offset)
                    }
                });
                if let Some(v) = offset {
                    offsets[i] = v
                } else {
                    unknown.push(i)
                }
                if missing.contains(&i) {
                    continue;
                }
                require(
                    curve != Declared,
                    &format!("{}: untagged thermal curve", context(i, term)),
                )?;
                if curve != basis {
                    let d = offset.ok_or_else(|| {
                        DeclaredError::InvalidInput(format!(
                            "{}: missing formation offset",
                            context(i, term)
                        ))
                    })?;
                    values[i] += if basis == Formation { d } else { -d };
                }
            }
            if missing.iter().any(|i| !unknown.contains(i)) {
                let rhs: Vec<_> = (0..nu.rows()).map(|r| -dot(r, &offsets)).collect();
                for (&i, v) in unknown
                    .iter()
                    .zip(factor(&unknown)?.minimum_norm(&rhs).map_err(invalid)?)
                {
                    offsets[i] = v
                }
                for r in 0..nu.rows() {
                    if let Some(&i) = missing
                        .iter()
                        .find(|&&i| nu[(r, i)] != 0. && !unknown.contains(&i))
                    {
                        require(
                            consistent(r, &offsets, 0.),
                            &format!("{}: contradictory anchor offset", context(i, term)),
                        )?;
                    }
                }
            }
        }
        let targets: Vec<_> = (0..nu.rows())
            .map(|r| {
                let dn = nu.row(r).iter().sum::<f64>();
                if j == 0 {
                    series.targets[0][r] - t * series.targets[1][r] + dn * R * t
                } else {
                    -series.targets[1][r] + dn * R * (1. + (R * t / record.standard_pressure).ln())
                }
            })
            .collect();
        let rhs: Vec<_> = targets
            .iter()
            .enumerate()
            .map(|(r, target)| target - dot(r, &values))
            .collect();
        for (&i, v) in missing.iter().zip(qr.minimum_norm(&rhs).map_err(invalid)?) {
            values[i] = v
        }
        for (r, &target) in targets.iter().enumerate() {
            require(
                consistent(r, &values, target),
                &format!(
                    "supplied records inconsistent with reaction {} on {basis:?} basis",
                    a.reactions[r].name
                ),
            )?;
        }
        let residual = if j == 0 {
            epcsaft_props::PropertyObservable::ResidualEnthalpy
        } else {
            epcsaft_props::PropertyObservable::ResidualEntropy
        };
        let mut total = state
            .caloric(residual)
            .ok_or_else(|| invalid("missing residual caloric"))?;
        for (&xi, v) in x.iter().zip(values).filter(|(xi, _)| **xi > 0.) {
            total += xi
                * (v - if j == 1 {
                    R * (xi * state.molar_density * R * t / record.standard_pressure).ln()
                } else {
                    0.
                });
        }
        result += if j == 1 && quantity == Gibbs {
            -t * total
        } else {
            total
        };
    }
    if mass {
        result = state
            .mass_specific(Some(result))
            .ok_or_else(|| invalid("missing phase molar mass"))?
    }
    require(result.is_finite(), "nonfinite phase caloric")?;
    Ok(result)
}
