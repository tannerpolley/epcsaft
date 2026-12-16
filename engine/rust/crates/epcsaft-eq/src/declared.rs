//! Explicit, immutable equilibrium requests for fitting. No phase discovery or search.
pub use crate::feed::resolve_feed;
use crate::feed::{check_composition, feed_inventory, neutral};
pub use crate::problem::{
    AffineLoading, AmountKind, DeclaredError, EquilibriumPolicy, EquilibriumWorkLimits, Feed,
    FeedKind, Intensive, ModelKind, NeutralReference, PhaseKind, PhaseSpec, ReactionLaw,
    ReactionLogPolynomial, ReactionReference, ReactionSpec, ReferenceSourceBasis, RefusedOperation,
    SolidSpec, SolvedStateActionStatus, SolvedStateObservableKind, Species, SpeciesReference,
    Specification, StabilityDescent, StabilityTrial, TargetKind, TargetValue, Tolerances,
    same_problem_state, same_reaction, solid_law, solved_state_status_name,
};
use crate::problem::{Result, nonnegative, positive, require};
use std::collections::HashSet;

/// An explicit first phase makes an omitted topology unrepresentable.
/// ```compile_fail
/// use epcsaft_eq::declared::DeclaredTopology;
/// let _ = DeclaredTopology::default();
/// ```
/// ```compile_fail
/// use epcsaft_eq::declared::DeclaredTopology;
/// let _ = DeclaredTopology::new(vec![]);
/// ```
/// ```compile_fail
/// use epcsaft_eq::declared::DeclaredTopology;
/// let _ = DeclaredTopology { phases: vec![] };
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct DeclaredTopology {
    phases: Vec<PhaseSpec>,
}

impl DeclaredTopology {
    pub fn new(first: PhaseSpec, rest: Vec<PhaseSpec>) -> Result<Self> {
        let phases: Vec<_> = std::iter::once(first).chain(rest).collect();
        let mut names = HashSet::new();
        for p in &phases {
            require(
                !p.name.trim().is_empty() && names.insert(&p.name),
                "empty or duplicate phase name",
            )?;
            let mut seen = HashSet::new();
            require(
                !p.support.is_empty() && p.support.iter().all(|i| seen.insert(i)),
                "empty or duplicate phase support",
            )?;
            if let AmountKind::Pinned(x) = p.amount {
                require((0.0..=1.0).contains(&x), "invalid pinned fraction")?;
            }
            require(
                p.packing_guess.is_none_or(positive)
                    && p.composition_guess.iter().copied().all(nonnegative),
                "invalid phase guess",
            )?;
        }
        Ok(Self { phases })
    }
    pub fn phases(&self) -> &[PhaseSpec] {
        &self.phases
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct DeclaredInputs {
    pub model: ModelKind,
    pub species: Vec<Species>,
    pub specification: Specification,
    pub feed: Feed,
    pub prescribed_liquid_composition: Option<Vec<f64>>,
    pub reactions: Vec<ReactionSpec>,
    pub standard_gibbs_j_per_mol: Vec<f64>,
    pub source_reference: Option<NeutralReference>,
    pub solids: Vec<SolidSpec>,
    pub loading: Option<AffineLoading>,
    pub policy: EquilibriumPolicy,
    pub limits: EquilibriumWorkLimits,
}

#[derive(Clone, Debug, PartialEq)]
pub struct DeclaredProblem {
    topology: DeclaredTopology,
    inputs: DeclaredInputs,
    total_mol: f64,
    composition: Vec<f64>,
}

impl DeclaredProblem {
    pub fn new(topology: DeclaredTopology, mut inputs: DeclaredInputs) -> Result<Self> {
        inputs.specification.targets.sort_by_key(|(k, _)| *k);
        let (composition, total_mol) = validate_common(&topology, &inputs)?;
        crate::layout::validate_specification(&topology, &inputs, &composition, None)?;
        Ok(Self {
            topology,
            inputs,
            total_mol,
            composition,
        })
    }
    pub fn topology(&self) -> &DeclaredTopology {
        &self.topology
    }
    pub fn inputs(&self) -> &DeclaredInputs {
        &self.inputs
    }
    /// No inventory is present for a prescribed composition.
    pub fn feed_composition(&self) -> Option<&[f64]> {
        (!self.composition.is_empty()).then_some(&self.composition)
    }
    /// A prescribed liquid uses the unit molar evaluation basis.
    pub fn total_mol(&self) -> f64 {
        self.total_mol
    }

    /// Only state values, including existing guesses, may change. A changed
    /// inventory face still requires the compiler to recheck effective supports and rank.
    pub fn can_refresh_from(&self, next: &Self) -> bool {
        let (a, b) = (&self.inputs, &next.inputs);
        let same_seed = |x: Intensive, y: Intensive| {
            x.is_free() == y.is_free() && x.seed().is_some() == y.seed().is_some()
        };
        let (s, t) = (&a.specification, &b.specification);
        a.model == b.model
            && a.species == b.species
            && a.reactions == b.reactions
            && a.standard_gibbs_j_per_mol == b.standard_gibbs_j_per_mol
            && a.source_reference == b.source_reference
            && a.solids == b.solids
            && a.loading == b.loading
            && a.policy == b.policy
            && a.limits == b.limits
            && (!a.reactions.is_empty()
                || self
                    .composition
                    .iter()
                    .zip(&next.composition)
                    .all(|(&x, &y)| (x == 0.0) == (y == 0.0)))
            && a.feed.kind == b.feed.kind
            && a.feed.solvent == b.feed.solvent
            && a.feed.solvent_mass_kg == b.feed.solvent_mass_kg
            && a.prescribed_liquid_composition.is_some()
                == b.prescribed_liquid_composition.is_some()
            && same_seed(s.temperature, t.temperature)
            && same_seed(s.pressure, t.pressure)
            && s.targets.len() == t.targets.len()
            && s.targets.iter().zip(&t.targets).all(|((k, x), (l, y))| {
                k == l && std::mem::discriminant(x) == std::mem::discriminant(y)
            })
            && self.topology.phases.len() == next.topology.phases.len()
            && self
                .topology
                .phases
                .iter()
                .zip(&next.topology.phases)
                .all(|(x, y)| {
                    x.name == y.name
                        && x.kind == y.kind
                        && x.support == y.support
                        && x.amount == y.amount
                        && x.composition_guess.len() == y.composition_guess.len()
                        && x.packing_guess.is_some() == y.packing_guess.is_some()
                })
    }

    pub fn refresh_problem(&self, next: Self) -> Result<Self> {
        require(
            self.can_refresh_from(&next),
            "changed declaration requires recompilation",
        )?;
        Ok(next)
    }
}

pub(crate) fn validate_common(
    topology: &DeclaredTopology,
    a: &DeclaredInputs,
) -> Result<(Vec<f64>, f64)> {
    let policy = a.policy;
    let tol = policy.tolerances;
    require(
        nonnegative(tol.composition_sum)
            && nonnegative(tol.reaction_charge)
            && positive(tol.row)
            && positive(policy.packing_floor)
            && policy.packing_floor < policy.packing_ceiling
            && policy.packing_ceiling <= 1.0
            && positive(policy.phase_disappearance_amount),
        "invalid equilibrium policy",
    )?;
    require(
        a.limits.seconds.is_none_or(positive) && a.limits.attempt_seconds.is_none_or(positive),
        "invalid work limits",
    )?;
    let mut ids = HashSet::new();
    let n = a.species.len();
    require(
        n != 0
            && a.species
                .iter()
                .all(|s| !s.id.trim().is_empty() && ids.insert(&s.id)),
        "empty or duplicate species identifier",
    )?;
    let mut covered = vec![false; n];
    for p in topology.phases() {
        let mut plus = false;
        let mut minus = false;
        for &i in &p.support {
            require(i < n, "support index outside species list")?;
            covered[i] = true;
            plus |= a.species[i].charge > 0;
            minus |= a.species[i].charge < 0;
        }
        require(plus == minus, "phase support has only one charge sign")?;
        require(
            p.packing_guess
                .is_none_or(|v| (policy.packing_floor..=policy.packing_ceiling).contains(&v)),
            "packing guess outside domain",
        )?;
        let guess = &p.composition_guess;
        require(
            guess.is_empty()
                || ((guess.len() == p.support.len()
                    || (a.prescribed_liquid_composition.is_some() && guess.len() == n))
                    && (guess.iter().sum::<f64>() - 1.0).abs() <= tol.composition_sum),
            "invalid composition guess",
        )?;
    }
    let spec = &a.specification;
    require(
        spec.temperature.seed().is_none_or(positive) && spec.pressure.seed().is_none_or(positive),
        "invalid intensive or seed",
    )?;
    require(
        a.standard_gibbs_j_per_mol.is_empty()
            || (a.standard_gibbs_j_per_mol.len() == n
                && a.standard_gibbs_j_per_mol.iter().all(|v| v.is_finite())
                && a.source_reference.is_none()),
        "invalid standard Gibbs data",
    )?;
    if let Some(r) = &a.source_reference {
        require(
            r.solvent_index.is_some_and(|i| {
                i < n
                    && a.species[i].charge == 0
                    && a.species[i].molar_mass_kg_per_mol.is_some_and(positive)
            }) && r.solute_molality_ratios.len() == n
                && positive(r.standard_molality_mol_per_kg)
                && (r.species_reference.is_empty()
                    || (r.species_reference.len() == n
                        && r.species_reference
                            .iter()
                            .zip(&a.species)
                            .all(|(&basis, s)| {
                                basis == SpeciesReference::InfiniteDilution || s.charge == 0
                            })))
                && r.solute_molality_ratios.iter().enumerate().all(|(i, &v)| {
                    if Some(i) == r.solvent_index {
                        v == 0.0
                    } else {
                        positive(v)
                    }
                })
                && neutral(&a.species, &r.solute_molality_ratios),
            "invalid neutral reference",
        )?;
    }
    for r in &a.reactions {
        validate_law(a, r, &covered, false)?;
    }
    let mut names = HashSet::new();
    for solid in &a.solids {
        let law = solid_law(solid);
        require(
            !law.name.trim().is_empty()
                && names.insert(&law.name)
                && !topology.phases().iter().any(|p| p.name == law.name),
            "empty or duplicate solid identifier",
        )?;
        validate_law(a, law, &covered, true)?;
        require(
            matches!(solid.amount, AmountKind::Free | AmountKind::Pinned(0.0))
                && positive(solid.molar_volume_m3_per_mol)
                && law
                    .reference
                    .and_then(|r| r.reference_pressure_pa)
                    .is_some()
                && matches!(
                    law.law,
                    ReactionLaw::EquilibriumConstant(_) | ReactionLaw::Correlation(_)
                ),
            "invalid solid law, volume or pin",
        )?;
        require(
            spec.pressure.seed().is_some_and(|p| {
                solid.pressure_min_pa.is_none_or(|v| positive(v) && p >= v)
                    && solid.pressure_max_pa.is_none_or(|v| positive(v) && p <= v)
            }),
            "solid outside pressure interval",
        )?;
    }
    let (composition, total) = if let Some(x) = &a.prescribed_liquid_composition {
        check_composition(&a.species, x, tol.composition_sum)?;
        (Vec::new(), 1.0)
    } else {
        let (x, total) = feed_inventory(&a.species, &a.feed, &tol)?;
        require(
            x.iter()
                .zip(&covered)
                .all(|(&v, &present)| present || v == 0.0),
            "fed species has no phase support",
        )?;
        (x, total)
    };
    for &(kind, value) in &spec.targets {
        let target = value.extensive(total)?;
        require(
            kind != TargetKind::Volume || positive(target),
            "invalid volume target",
        )?;
    }
    Ok((composition, total))
}

fn validate_law(a: &DeclaredInputs, r: &ReactionSpec, covered: &[bool], solid: bool) -> Result<()> {
    let nu = &r.stoichiometry;
    require(
        nu.len() == a.species.len()
            && nu
                .iter()
                .zip(covered)
                .all(|(&v, &present)| v.is_finite() && (v == 0.0 || present))
            && nu.iter().any(|&v| v != 0.0),
        "invalid or unsupported stoichiometry",
    )?;
    let scale = if solid {
        1.0
    } else {
        nu.iter().map(|v| v.abs()).sum::<f64>().max(1.0)
    };
    let charge = nu
        .iter()
        .zip(&a.species)
        .map(|(v, s)| v * f64::from(s.charge))
        .sum::<f64>();
    require(
        scale.is_finite() && charge.abs() <= a.policy.tolerances.reaction_charge * scale,
        "reaction violates charge conservation",
    )?;
    if let Some(reference) = r.reference {
        require(
            a.source_reference.is_some()
                && reference.reference_pressure_pa.is_none_or(positive)
                && neutral(&a.species, nu),
            "invalid reaction reference",
        )?;
    }
    let valid = match &r.law {
        ReactionLaw::EquilibriumConstant(k) => positive(*k),
        ReactionLaw::AffinityJPerMol(v) => v.is_finite(),
        ReactionLaw::Correlation(c) => {
            c.coefficients.iter().all(|v| v.is_finite())
                && !c.standard_state_id.is_empty()
                && positive(c.reference_temperature)
                && positive(c.temperature_min)
                && positive(c.temperature_max)
                && c.temperature_min <= c.temperature_max
                && a.specification
                    .temperature
                    .seed()
                    .is_none_or(|v| (c.temperature_min..=c.temperature_max).contains(&v))
        }
        ReactionLaw::SpeciesThermochemistry => {
            r.reference.is_none()
                && a.source_reference.is_none()
                && a.solids.is_empty()
                && !a.specification.temperature.is_free()
                && !a.specification.pressure.is_free()
        }
    };
    require(valid, "invalid reaction target or temperature interval")
}
