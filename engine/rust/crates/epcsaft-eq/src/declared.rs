//! Explicit, immutable equilibrium requests for fitting. No phase discovery or search.
pub mod membrane;
pub use crate::feed::resolve_feed;
use crate::feed::{check_composition, feed_inventory, neutral};
use crate::open::Titrant;
pub use crate::problem::{
    AffineLoading, AmountKind, DeclaredError, EquilibriumPolicy, EquilibriumWorkLimits, Feed,
    FeedKind, Intensive, ModelKind, NeutralReference, PhaseKind, PhaseSpec, ReactionLaw,
    ReactionLogPolynomial, ReactionReference, ReactionSpec, ReferenceSourceBasis, RefusedOperation,
    SolidSpec, SolvedStateActionStatus, SolvedStateObservableKind, Species, SpeciesReference,
    Specification, StabilityDescent, StabilityTrial, TargetKind, TargetValue, Tolerances,
    same_problem_state, same_reaction, solid_law, solved_state_status_name,
};
use crate::problem::{Result, nonnegative, positive, require};
use epcsaft_props::ideal::{self, Interval};
pub use membrane::{CompartmentSpec, PressureOffset};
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
    pub(crate) titrants: Vec<Titrant>,
    pub(crate) compartments: Vec<CompartmentSpec>,
    pub(crate) omitted_vapors: Vec<usize>,
    pub(crate) critical: Option<crate::layout::Condition>,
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
            require(
                p.amount != AmountKind::Saturated,
                "Saturated is only valid for solids",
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
        Ok(Self {
            phases,
            titrants: Vec::new(),
            compartments: Vec::new(),
            omitted_vapors: Vec::new(),
            critical: None,
        })
    }
    pub(crate) fn extension_state(&self, a: &DeclaredInputs) -> Result<(f64, f64)> {
        let spec = &a.specification;
        require(
            self.critical.is_none()
                && a.loading.is_none()
                && a.prescribed_liquid_composition.is_none()
                && spec.targets.is_empty()
                && self.phases.iter().all(|p| p.amount == AmountKind::Free),
            "open or compartment cell requires free phases without path conditions",
        )?;
        validate_common(self, a)?;
        match (spec.temperature, spec.pressure) {
            (Intensive::Fixed(t), Intensive::Fixed(p)) => Ok((t, p)),
            _ => Err(DeclaredError::InvalidInput(
                "open or compartment cell requires fixed T,P".into(),
            )),
        }
    }

    pub(crate) fn with_titrants(
        mut self,
        a: &DeclaredInputs,
        titrants: Vec<Titrant>,
    ) -> Result<Self> {
        crate::open::validate_titrants(&self, a, &titrants)?;
        self.titrants = titrants;
        Ok(self)
    }

    pub(crate) fn with_compartments(
        mut self,
        a: &DeclaredInputs,
        compartments: Vec<CompartmentSpec>,
    ) -> Result<Self> {
        membrane::validate_compartments(&self, a, &compartments)?;
        self.compartments = compartments;
        Ok(self)
    }

    /// Resolve omitted vapor supports before charge and reference admission.
    /// The caller still supplies starts in the original model-wide coordinates.
    pub fn resolve_phases(
        model: &CompiledModel,
        species: &[Species],
        mut phases: Vec<PhaseSpec>,
    ) -> Result<Self> {
        let mut omitted_vapors = Vec::new();
        for (index, phase) in phases.iter_mut().enumerate() {
            if phase.kind == PhaseKind::Vapor && phase.support.is_empty() {
                phase.support = species
                    .iter()
                    .enumerate()
                    .filter_map(|(i, s)| (s.charge == 0).then_some(i))
                    .collect();
                if phase.support.len() != species.len() {
                    omitted_vapors.push(index);
                    if phase.composition_guess.len() == species.len() {
                        phase.composition_guess = phase
                            .support
                            .iter()
                            .map(|&i| phase.composition_guess[i])
                            .collect();
                    }
                }
            }
            require(
                !phase.support.is_empty(),
                &format!("empty support in phase {}", phase.name),
            )?;
            model.check_vapor_support(phase, species)?;
        }
        let mut phases = phases.into_iter();
        let first = phases
            .next()
            .ok_or_else(|| DeclaredError::InvalidInput("no phases declared".into()))?;
        let mut topology = Self::new(first, phases.collect())?;
        topology.omitted_vapors = omitted_vapors;
        Ok(topology)
    }
    /// Seed for one declared critical state. The full specification is checked
    /// when the feed and free intensives are bound in DeclaredProblem::new.
    pub fn with_critical_state(mut self, density_guess: f64, mode_guess: Vec<f64>) -> Self {
        self.critical = Some(crate::layout::Condition::Critical {
            density_guess,
            mode_guess,
        });
        self
    }
    pub(crate) fn rigid_count(&self) -> usize {
        self.compartments
            .iter()
            .filter(|s| matches!(s.offset, PressureOffset::Free { .. }))
            .count()
    }
    pub fn titrants(&self) -> &[Titrant] {
        &self.titrants
    }
    pub fn compartments(&self) -> &[CompartmentSpec] {
        &self.compartments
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

impl DeclaredInputs {
    pub(crate) fn free_cage(&self) -> Option<usize> {
        self.solids
            .iter()
            .position(|s| s.cage.is_some() && s.amount == AmountKind::Free)
    }

    pub(crate) fn cage_onset(&self) -> Option<&SolidSpec> {
        self.solids
            .iter()
            .find(|s| s.cage.is_some() && s.amount == AmountKind::Saturated)
    }
    pub(crate) fn saturated(&self) -> bool {
        self.solids
            .iter()
            .any(|s| s.amount == AmountKind::Saturated)
    }
    pub(crate) fn admits_solids(&self, spec: &Specification) -> bool {
        use crate::problem::FlashPair::*;
        matches!(spec.pair(), Some(Tp | Ph | Ps))
            || (self.saturated()
                && self.solids.iter().all(|s| s.amount != AmountKind::Free)
                && spec.targets.is_empty())
    }
    pub(crate) fn freeze_saturation(&mut self) {
        for s in &mut self.solids {
            if s.amount == AmountKind::Saturated {
                s.amount = AmountKind::Pinned(0.);
            }
        }
    }
}

#[derive(Clone, Debug)]
pub(crate) struct SolidCalorics(pub(crate) Vec<Vec<Interval>>);

impl SolidCalorics {
    pub(crate) fn new(intervals: Vec<Vec<Interval>>, solids: &[SolidSpec]) -> Result<Self> {
        require(
            intervals.len() == solids.len(),
            "solid caloric list length must match solids",
        )?;
        for (sequence, solid) in intervals.iter().zip(solids).filter(|(s, _)| !s.is_empty()) {
            require(
                solid.cage.is_none(),
                "cage hydrate calorics are unsupported",
            )?;
            ideal::validate_intervals(sequence).map_err(|e| match e {
                epcsaft_core::Failure::Declaration(message, _) => {
                    DeclaredError::InvalidInput(message)
                }
                other => DeclaredError::InvalidInput(format!("{other:?}")),
            })?;
        }
        Ok(Self(intervals))
    }
}

// Ideal correlations are owned by the EOS crate and do not implement PartialEq.
// Include every coefficient and reference anchor in the refresh identity.
impl PartialEq for SolidCalorics {
    fn eq(&self, other: &Self) -> bool {
        fn form_data(form: &ideal::Form) -> (&[f64], [f64; 3]) {
            use ideal::Form::*;
            let anchor = |r: &ideal::Anchor| [r.t, r.h, r.s];
            match form {
                Polynomial(a, r) | OscillatorSum(a, r) => (a, anchor(r)),
                ScaledTemperatureEight(a, h) => (a, [*h, 0., 0.]),
                DimensionlessSeven(a) => (a, [0.; 3]),
                DimensionlessNine(a) => (a, [0.; 3]),
                ScaledPolynomial(a, r) => (a, anchor(r)),
                HyperbolicFive(a, r) => (a, anchor(r)),
            }
        }
        self.0.len() == other.0.len()
            && self.0.iter().zip(&other.0).all(|(a, b)| {
                a.len() == b.len()
                    && a.iter().zip(b).all(|(x, y)| {
                        let (f, g) = (&x.correlation.form, &y.correlation.form);
                        x.lower == y.lower
                            && x.upper == y.upper
                            && x.lower_inclusive == y.lower_inclusive
                            && x.upper_inclusive == y.upper_inclusive
                            && x.correlation.source_pressure == y.correlation.source_pressure
                            && std::mem::discriminant(f) == std::mem::discriminant(g)
                            && form_data(f) == form_data(g)
                    })
            })
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct DeclaredProblem {
    topology: DeclaredTopology,
    inputs: DeclaredInputs,
    total_mol: f64,
    composition: Vec<f64>,
    pub(crate) solid_calorics: SolidCalorics,
}

impl DeclaredProblem {
    pub fn new(mut topology: DeclaredTopology, mut inputs: DeclaredInputs) -> Result<Self> {
        // Supplied trials may also be declared as parents. A model-width
        // guess must vanish outside its declared support.
        for (i, phase) in topology.phases.iter_mut().enumerate() {
            if i == 0
                && let Some(x) = &inputs.prescribed_liquid_composition
            {
                phase.composition_guess = x.clone();
            }
            let n = inputs.species.len();
            if phase.composition_guess.len() == n && phase.support.len() < n {
                require(
                    phase.support.iter().all(|&i| i < n)
                        && phase
                            .composition_guess
                            .iter()
                            .enumerate()
                            .all(|(i, &x)| x == 0. || phase.support.contains(&i)),
                    "composition guess outside support",
                )?;
                phase.composition_guess = phase
                    .support
                    .iter()
                    .map(|&i| phase.composition_guess[i])
                    .collect();
            }
        }
        inputs.specification.targets.sort_by_key(|(k, _)| *k);
        let (composition, total_mol) = validate_common(&topology, &inputs)?;
        crate::layout::validate_specification(
            &topology,
            &inputs,
            &composition,
            topology.critical.as_ref(),
        )?;
        let solid_calorics = SolidCalorics(vec![vec![]; inputs.solids.len()]);
        Ok(Self {
            topology,
            inputs,
            total_mol,
            composition,
            solid_calorics,
        })
    }
    pub fn with_solid_calorics(
        mut self,
        solid_calorics: Vec<Vec<epcsaft_props::ideal::Interval>>,
    ) -> Result<Self> {
        self.solid_calorics = SolidCalorics::new(solid_calorics, &self.inputs.solids)?;
        Ok(self)
    }
    pub fn solid_calorics(&self) -> &[Vec<epcsaft_props::ideal::Interval>] {
        &self.solid_calorics.0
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
            && self.solid_calorics == next.solid_calorics
            && self.topology.titrants == next.topology.titrants
            && self.topology.compartments == next.topology.compartments
            && self.topology.omitted_vapors == next.topology.omitted_vapors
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
            && self.topology.critical.is_some() == next.topology.critical.is_some()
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

impl SolidSpec {
    pub(crate) fn guest_intervals(&self) -> impl Iterator<Item = (usize, usize, f64, f64)> + '_ {
        self.cage
            .iter()
            .flat_map(|c| c.cages.iter().enumerate())
            .flat_map(|(m, site)| {
                site.guests.iter().filter_map(move |g| match g.occupancy {
                    epcsaft_props::GuestOccupancy::TwoParameter {
                        temperature_min_k,
                        temperature_max_k,
                        ..
                    } => Some((m, g.species_index, temperature_min_k, temperature_max_k)),
                    epcsaft_props::GuestOccupancy::Excluded => None,
                })
            })
    }

    pub(crate) fn cage_temperature_bounds(&self) -> (f64, f64) {
        let interval = match &self.dissolution.law {
            ReactionLaw::Correlation(p) => (p.temperature_min, p.temperature_max),
            _ => (f64::EPSILON, f64::INFINITY),
        };
        self.guest_intervals()
            .fold(interval, |(l, h), (_, _, lo, hi)| (l.max(lo), h.min(hi)))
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
        require(plus == minus, "support z sign in phase")?;
        require(
            p.packing_guess
                .is_none_or(|v| (policy.packing_floor..=policy.packing_ceiling).contains(&v)),
            "packing guess outside domain",
        )?;
        let guess = &p.composition_guess;
        require(
            guess.is_empty()
                || ((guess.len() == p.support.len()
                    || (a.prescribed_liquid_composition.is_some() && guess.len() == n)
                    || (guess.len() == n
                        && guess
                            .iter()
                            .enumerate()
                            .all(|(j, &x)| x == 0. || p.support.contains(&j))))
                    && guess.iter().copied().all(nonnegative)
                    && positive(guess.iter().sum::<f64>())),
            "invalid composition guess",
        )?;
    }
    let spec = &a.specification;
    for (name, value) in [
        ("temperature", spec.temperature),
        ("pressure", spec.pressure),
    ] {
        if value.seed().is_some_and(|x| !positive(x)) {
            let suffix = if value.is_free() { " guess" } else { "" };
            return Err(DeclaredError::InvalidInput(format!(
                "invalid {name}{suffix}"
            )));
        }
    }
    if a.solids.iter().any(|s| s.cage.is_some()) {
        if let Some(i) = a.free_cage() {
            require(
                !a.solids[i + 1..]
                    .iter()
                    .any(|s| s.cage.is_some() && s.amount == AmountKind::Free),
                "more than one Free cage hydrate",
            )?;
            require(
                !a.solids
                    .iter()
                    .any(|s| s.cage.is_none() && s.amount == AmountKind::Free),
                "Free pure solid cannot accompany a Free cage hydrate",
            )?;
            require(
                spec.pair() == Some(crate::problem::FlashPair::Tp),
                "Free cage hydrate requires fixed T and P",
            )?;
        }
        if a.saturated() {
            require(
                a.solids.iter().all(|s| s.cage.is_some()),
                "pure solids cannot accompany cage onset",
            )?;
            require(
                a.solids.len() == 1,
                "cage onset needs exactly one Saturated cage hydrate and no monitors",
            )?;
            require(
                a.reactions.is_empty(),
                "reactions cannot accompany cage onset",
            )?;
            require(
                !(spec.temperature.is_free() && spec.pressure.is_free()),
                "cage onset excludes two free intensives",
            )?;
            require(
                matches!(
                    spec.pair(),
                    Some(crate::problem::FlashPair::Px | crate::problem::FlashPair::Tx)
                ),
                "Saturated cage hydrate requires Px or Tx without caloric targets",
            )?;
        } else {
            require(
                spec.pair() == Some(crate::problem::FlashPair::Tp),
                "Pinned(0) cage hydrate requires fixed T and P",
            )?;
        }
    }
    require(
        a.solids.is_empty() || a.admits_solids(spec),
        "solids require fixed T and P, a PH/PS specification or a saturation boundary",
    )?;
    for (i, (kind, _)) in spec.targets.iter().enumerate() {
        require(
            !spec.targets[..i].iter().any(|(k, _)| k == kind),
            &format!("duplicate {kind:?} target: a target cannot be both extensive and molar"),
        )?;
    }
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
        let admit = |ok, reason: &str| {
            if ok {
                Ok(())
            } else {
                Err(DeclaredError::InvalidInput(format!(
                    "solid {}: {reason}",
                    law.name
                )))
            }
        };
        admit(
            matches!(
                solid.amount,
                AmountKind::Free | AmountKind::Pinned(0.0) | AmountKind::Saturated
            ),
            "amount must be Free or Pinned(0) or Saturated",
        )?;
        admit(
            match law.law {
                ReactionLaw::EquilibriumConstant(k) => positive(k),
                ReactionLaw::Correlation(_) => true,
                _ => false,
            },
            "needs exactly one of a positive equilibrium constant or a correlation",
        )?;
        admit(
            a.source_reference.is_some()
                && law
                    .reference
                    .and_then(|r| r.reference_pressure_pa)
                    .is_some_and(positive),
            "needs a neutral reference and reference_pressure_pa, the source standard pressure",
        )?;
        admit(
            positive(solid.molar_volume_m3_per_mol),
            "molar volume must be positive and finite",
        )?;
        let (lo, hi) = (solid.pressure_min_pa, solid.pressure_max_pa);
        admit(
            lo.is_none_or(positive) && hi.is_none_or(positive),
            "pressure bounds must be positive and finite",
        )?;
        admit(
            lo.zip(hi).is_none_or(|(a, b)| a <= b),
            "pressure_min_pa must not exceed pressure_max_pa",
        )?;
        admit(
            spec.pressure
                .seed()
                .is_some_and(|p| lo.is_none_or(|v| p >= v) && hi.is_none_or(|v| p <= v)),
            "pressure outside reaction correlation",
        )?;
        if let Some(cage) = &solid.cage {
            let reference = a.source_reference.as_ref().unwrap();
            let water = reference.solvent_index.unwrap();
            admit(
                reference.species_reference.get(water) == Some(&SpeciesReference::PureLiquid)
                    && law.stoichiometry.len() == n
                    && law
                        .stoichiometry
                        .iter()
                        .enumerate()
                        .all(|(i, &v)| v == f64::from(i == water)),
                "cage hydrate requires unit PureLiquid lattice water stoichiometry",
            )?;
            let eligible = (0..n)
                .filter(|&i| i != water && a.species[i].charge == 0)
                .collect::<Vec<_>>();
            cage.validate_for_species(water, &eligible).map_err(|err| {
                DeclaredError::InvalidInput(format!("solid {}: {err:?}", law.name))
            })?;
            let (lower, upper) = solid.cage_temperature_bounds();
            admit(
                !spec.temperature.is_free() || lower < upper,
                "empty cage temperature interval",
            )?;
            let t = spec.temperature.seed().ok_or_else(|| {
                DeclaredError::InvalidInput("cage onset requires a temperature seed".into())
            })?;
            for (m, j, lo, hi) in solid.guest_intervals() {
                if !(lo..=hi).contains(&t) {
                    return Err(DeclaredError::InvalidInput(format!(
                        "solid {} cage {m} guest {}: T={t} K outside [{lo}, {hi}] K",
                        law.name, a.species[j].id
                    )));
                }
            }
        }
        validate_law(a, law, &covered, true)?;
        if matches!(&law.law, ReactionLaw::Correlation(c) if c.standard_state_id == crate::solids::PURE_LIQUID_STANDARD)
        {
            let reference = a.source_reference.as_ref().unwrap();
            let mut terms = law
                .stoichiometry
                .iter()
                .enumerate()
                .filter(|(_, v)| **v != 0.);
            admit(
                terms.next().is_some_and(|(i, &v)| {
                    let basis = reference.species_reference.get(i);
                    v == 1.
                        && (basis == Some(&SpeciesReference::PureLiquid)
                            || (reference.solvent_index == Some(i)
                                && basis != Some(&SpeciesReference::PureGas)))
                }) && terms.next().is_none()
                    && law.reference.is_some_and(|r| {
                        r.source_basis == ReferenceSourceBasis::RawMoleFractionInfiniteDilution
                    }),
                "pure liquid standard requires one unit coefficient and a pure liquid mole fraction reference",
            )?;
        }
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
            "infeasible_inventory: fed species has no phase support",
        )?;
        (x, total)
    };
    for &(kind, value) in &spec.targets {
        let target = value.extensive(total)?;
        require(
            kind != TargetKind::Volume || positive(target),
            "volume specification requires positive finite total volume",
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
                .all(|(&v, &present)| v.is_finite() && (!solid || v == 0.0 || present))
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
            require(
                c.coefficients.iter().all(|v| v.is_finite())
                    && positive(c.reference_temperature)
                    && positive(c.temperature_min)
                    && positive(c.temperature_max)
                    && c.temperature_min <= c.temperature_max,
                "invalid reaction correlation",
            )?;
            require(
                !c.standard_state_id.is_empty(),
                "missing standard-state identity",
            )?;
            if let Some(t) = a.specification.temperature.seed()
                && !(c.temperature_min..=c.temperature_max).contains(&t)
            {
                let interval = if solid {
                    "interval"
                } else {
                    "temperature interval"
                };
                let cause = format!(
                    "temperature outside reaction correlation; T={t:.6} K; {interval}=[{:.6},{:.6}] K",
                    c.temperature_min, c.temperature_max
                );
                return Err(DeclaredError::InvalidInput(
                    if !solid && r.reference.is_some() {
                        format!("reference_unavailable: reaction {} {cause}", r.name)
                    } else {
                        cause
                    },
                ));
            }
            true
        }
        ReactionLaw::SpeciesThermochemistry => {
            r.reference.is_none()
                && a.source_reference.is_none()
                && a.solids.is_empty()
                && !a.specification.temperature.is_free()
                && !a.specification.pressure.is_free()
        }
    };
    require(valid, "invalid reaction target")
}

pub use crate::compile::CompiledModel;
pub use crate::driver::{Attempt, DriverLimits, Work};
pub use crate::loading::SaturationSearch;
pub use crate::rows::PhasePoint;
pub use crate::sensitivity::{
    EquilibriumNumericalEstimates, SolvedStateActionBatch, SolvedStateActionDirection,
    SolvedStateActionValue, SolvedStateCaloricCenter, SolvedStateObservable,
};
pub use crate::stability::{
    ObservationTrials, PreparedSuppliedTrials, StabilityMeasure, StabilityReport,
    same_stability_options,
};
use crate::{compile, driver, loading, nlp::NlpBackend, sensitivity, stability};
use std::sync::Arc;

/// Only a declaration can create this system. Refresh preserves the coordinate layout.
/// ```compile_fail
/// use epcsaft_eq::{compile::CompiledSystem, declared::DeclaredSystem};
/// fn convert(raw: CompiledSystem) -> DeclaredSystem { raw.into() }
/// ```
pub struct DeclaredSystem {
    inner: compile::CompiledSystem,
    lineage: Arc<()>,
}
impl DeclaredSystem {
    pub fn problem(&self) -> &DeclaredProblem {
        self.inner.problem().expect("compiled declaration")
    }
    pub fn phases(&self) -> &[PhaseSpec] {
        self.inner.phases()
    }
    pub fn feed_total(&self) -> f64 {
        self.inner.feed_total()
    }
    pub fn coordinate_labels(&self) -> Vec<String> {
        self.inner.coordinate_labels()
    }
    pub fn coordinate_start(&self, coordinates: Vec<f64>) -> Result<DeclaredStart> {
        require(
            coordinates.len() == self.inner.layout().unknown_count()
                && coordinates.iter().all(|x| x.is_finite()),
            "invalid declared start",
        )?;
        Ok(DeclaredStart {
            inner: driver::StartPoint::coordinates(coordinates),
            lineage: self.lineage.clone(),
        })
    }
}
pub struct DeclaredStart {
    inner: driver::StartPoint,
    lineage: Arc<()>,
}
pub fn compile_problem(model: &CompiledModel, p: &DeclaredProblem) -> Result<DeclaredSystem> {
    Ok(DeclaredSystem {
        inner: compile::compile_declared(model, p)?,
        lineage: Arc::new(()),
    })
}
pub fn refresh_problem(c: &DeclaredSystem, p: &DeclaredProblem) -> Result<DeclaredSystem> {
    Ok(DeclaredSystem {
        inner: compile::refresh_compiled(&c.inner, p)?,
        lineage: c.lineage.clone(),
    })
}

/// The driver retains the exact compiled identity alongside the classified point.
pub struct DeclaredResult {
    inner: driver::EquilibriumResult,
    lineage: Arc<()>,
}
/// Only a successful driver endpoint can supply an observation.
/// ```compile_fail
/// use epcsaft_eq::declared::{DeclaredResult, SolvedDeclared};
/// fn forge(r: &DeclaredResult) -> SolvedDeclared<'_> { SolvedDeclared { result: r } }
/// ```
pub struct SolvedDeclared<'a> {
    result: &'a DeclaredResult,
}
impl DeclaredResult {
    pub fn diagnostics(&self) -> &driver::EquilibriumResult {
        &self.inner
    }
    pub fn success(&self) -> bool {
        self.inner.success
    }
    pub fn state(&self) -> Option<&PhasePoint> {
        // A coalesced endpoint is retained as driver evidence only.
        self.inner.state.as_ref().filter(|_| {
            !matches!(
                self.inner.topology_event,
                driver::TopologyEvent::Coalescence(..)
            )
        })
    }
    pub fn coordinates(&self) -> &[f64] {
        self.inner.coordinates()
    }
    pub fn residual_norm(&self) -> f64 {
        self.inner.residual_norm
    }
    pub fn requested_tolerance_met(&self) -> bool {
        self.inner.requested_tolerance_met
    }
    pub fn attempts(&self) -> &[Attempt] {
        &self.inner.attempts
    }
    pub fn solver_status(&self) -> &'static str {
        if !self.inner.success {
            "FAILED"
        } else if self
            .inner
            .attempts
            .last()
            .is_some_and(|attempt| attempt.kind == driver::AttemptKind::Newton)
        {
            "NEWTON_CONVERGED"
        } else {
            "SUCCESS"
        }
    }
    pub fn work_consumed(&self) -> Work {
        self.inner.work_consumed
    }
    /// The earliest numerical record, including a recovered inner solve.
    pub fn first_failure(&self) -> Option<&epcsaft_core::convergence::Convergence> {
        self.inner.first_numerical_failure.as_ref()
    }
    /// The first unsuccessful driver attempt, including fast-path refusals.
    pub fn first_attempt_error(&self) -> Option<&DeclaredError> {
        self.inner.first_failure.as_ref()
    }
    pub fn failure(&self) -> Option<&DeclaredError> {
        self.inner.failure.as_ref()
    }
    pub fn warm_start(&self) -> DeclaredStart {
        DeclaredStart {
            inner: self.inner.warm_start(),
            lineage: self.lineage.clone(),
        }
    }
    pub fn qualified(&self) -> Result<SolvedDeclared<'_>> {
        if !self.success() || self.state().is_none() {
            return Err(self.failure().cloned().unwrap_or_else(|| {
                DeclaredError::RefusedOperation {
                    operation: RefusedOperation::CentralSolve,
                    detail: "unqualified equilibrium endpoint".into(),
                }
            }));
        }
        Ok(SolvedDeclared { result: self })
    }
}
impl<'a> SolvedDeclared<'a> {
    pub fn state(&self) -> &'a PhasePoint {
        self.result.state().expect("qualified endpoint")
    }
    fn descriptor(&self) -> sensitivity::QualifiedState<'a> {
        let mut state = self.result.inner.action_state();
        // The fit holds declared pins fixed. Keep the full incident face in
        // the driver for explicit boundary actions that release those pins.
        let solids = state.system.solids();
        state.weak_solids.retain(|&i| solids[i].column.is_some());
        state
    }
}

impl driver::EquilibriumResult {
    pub fn action_state(&self) -> sensitivity::QualifiedState<'_> {
        let r = self;
        let mut q = sensitivity::QualifiedState::new(&r.compiled, r.coordinates());
        q.classified_residual_norm = r.residual_norm;
        q.raw_residual_norm = r.raw_residuals.iter().map(|v| v.abs()).fold(0.0, f64::max);
        q.active_solids = r.active_solids.clone();
        q.ties = r.tie_groups().to_vec();
        if let Some(face) = &r.solid_candidate {
            q.weak_solids = face.weak.iter().map(|w| w.solid).collect();
        }
        q.clamped_rows = r
            .state
            .iter()
            .flat_map(|s| &s.clamped)
            .enumerate()
            .filter_map(|(i, v)| v.map(|_| i))
            .collect();
        q
    }
}
/// Solve a compiled declared equilibrium problem through the injected backend.
/// Continuation and phase-discovery entry points are never exported here.
/// ```compile_fail
/// use epcsaft_eq::declared::recover_from_source;
/// let _ = recover_from_source;
/// ```
pub fn try_solve_compiled(
    b: &mut dyn NlpBackend,
    c: &DeclaredSystem,
    start: Option<&DeclaredStart>,
    work: &mut DriverLimits,
) -> Result<DeclaredResult> {
    let critical = c.problem().topology().critical.is_some();
    let cold;
    let start = if let Some(s) = start {
        require(
            Arc::ptr_eq(&c.lineage, &s.lineage),
            "start from another declaration",
        )?;
        &s.inner
    } else {
        cold = if critical {
            crate::boundary::boundary_start(&c.inner)?
        } else {
            driver::StartPoint::default()
        };
        &cold
    };
    if critical {
        return Ok(DeclaredResult {
            inner: crate::boundary::correct(b, &c.inner, start, work)?,
            lineage: c.lineage.clone(),
        });
    }
    let mut source_recovery = crate::source::source_recovery;
    Ok(DeclaredResult {
        inner: driver::solve_compiled_with_recovery(
            &c.inner,
            start,
            b,
            work,
            Some(&mut source_recovery),
        )?,
        lineage: c.lineage.clone(),
    })
}

// Loading records own separate compiled cells. Keep their raw driver results private.
pub struct LoadingReport {
    pub search: SaturationSearch,
    pub rejected_loadings: Vec<f64>,
    pub work_at_entry: Work,
    pub work: Work,
    pub first_numerical_failure: Option<epcsaft_core::convergence::Convergence>,
    pub refusal_convergence: Option<epcsaft_core::convergence::Convergence>,
    pub refused_operation: Option<RefusedOperation>,
    pub nodes: Vec<LoadingNode>,
    pub candidates: Vec<LoadingCandidate>,
    pub groups: Vec<Vec<usize>>,
    pub brackets: Vec<[usize; 2]>,
    pub unresolved: Vec<DeclaredError>,
    pub rejected: Vec<DeclaredResult>,
    pub complete: bool,
    pub accepted: Option<usize>,
}
pub struct LoadingNode {
    pub action: SolvedStateActionBatch,
    pub action_seconds: f64,
    pub estimate_seconds: f64,
    pub prior_start: &'static str,
    pub driver_attempts: usize,
    pub local_estimates: EquilibriumNumericalEstimates,
    pub loading: f64,
    pub state: DeclaredResult,
    pub mismatch: f64,
    pub slope: f64,
    pub pressure_error: f64,
    pub loading_error: f64,
}
pub struct LoadingCandidate {
    pub loading_column: usize,
    pub state: DeclaredResult,
    pub loading: f64,
    pub radius: Vec<f64>,
    pub admitted: bool,
}
impl LoadingNode {
    pub fn diagnostics(&self) -> &driver::EquilibriumResult {
        self.state.diagnostics()
    }
}
impl LoadingCandidate {
    pub fn diagnostics(&self) -> &driver::EquilibriumResult {
        self.state.diagnostics()
    }
}
pub fn search_loading(
    b: &mut dyn NlpBackend,
    c: &DeclaredSystem,
    search: &SaturationSearch,
    work: &mut DriverLimits,
) -> Result<LoadingReport> {
    let entry = work.budget_spent();
    let r = loading::search_loading(b, &c.inner, search, work)?;
    let wrap = |inner| DeclaredResult {
        inner,
        lineage: Arc::new(()),
    };
    let first_numerical_failure = r
        .rejected
        .iter()
        .chain(r.nodes.iter().map(|n| &n.state))
        .chain(r.candidates.iter().map(|n| &n.state))
        .find_map(|v| v.first_numerical_failure.clone());
    let refusal_convergence = r
        .unresolved
        .first()
        .map(|e| epcsaft_core::convergence::refusal(format!("{e:?}"), work.work_limit()));
    Ok(LoadingReport {
        search: search.clone(),
        work_at_entry: entry,
        work: Work {
            iterations: work.consumed.iterations - entry.iterations,
            evaluations: work.budget_spent().evaluations - entry.evaluations,
            attempts: work.consumed.attempts - entry.attempts,
            hessian_calls: work.consumed.hessian_calls - entry.hessian_calls,
        },
        first_numerical_failure,
        refusal_convergence,
        rejected_loadings: r.rejected_loadings,
        refused_operation: r.refused_operation.or_else(|| {
            r.unresolved
                .first()
                .map(|_| RefusedOperation::SearchRootSelection)
        }),
        nodes: r
            .nodes
            .into_iter()
            .map(|n| LoadingNode {
                action: n.action,
                action_seconds: n.action_seconds,
                estimate_seconds: n.estimate_seconds,
                prior_start: n.prior_start,
                driver_attempts: n.driver_attempts,
                local_estimates: n.local_estimates,
                loading: n.loading,
                state: wrap(n.state),
                mismatch: n.mismatch,
                slope: n.slope,
                pressure_error: n.pressure_error,
                loading_error: n.loading_error,
            })
            .collect(),
        candidates: r
            .candidates
            .into_iter()
            .map(|n| LoadingCandidate {
                loading_column: n.loading_column,
                state: wrap(n.state),
                loading: n.loading,
                radius: n.radius,
                admitted: n.admitted,
            })
            .collect(),
        groups: r.groups,
        brackets: r.brackets,
        unresolved: r.unresolved,
        rejected: r.rejected.into_iter().map(wrap).collect(),
        complete: r.complete,
        accepted: r.accepted,
    })
}
pub fn equilibrium_numerical_estimates(
    s: &SolvedDeclared<'_>,
) -> Result<EquilibriumNumericalEstimates> {
    sensitivity::equilibrium_numerical_estimates(&s.descriptor()).map_err(|status| {
        DeclaredError::RefusedOperation {
            operation: RefusedOperation::SolvedStateAction,
            detail: format!("{status:?}"),
        }
    })
}
/// Results are direction-major, in requested row order within each direction.
pub fn solved_state_first_actions<'a>(
    s: &SolvedDeclared<'a>,
    rows: &[SolvedStateObservable],
    dirs: &[SolvedStateActionDirection],
    cache: &mut SolvedStateCaloricCenter<'a>,
) -> Result<SolvedStateActionBatch> {
    require(!dirs.is_empty(), "missing first action direction")?;
    let mut batches =
        sensitivity::solved_state_first_actions(&s.descriptor(), rows, dirs, cache)?.into_iter();
    let mut batch = batches.next().expect("one batch per direction");
    for next in batches {
        batch.results.extend(next.results);
        batch.maximum_backward_error = batch
            .maximum_backward_error
            .max(next.maximum_backward_error);
        batch.used_adjoint |= next.used_adjoint;
    }
    Ok(batch)
}
/// A mixed derivative uses one direction per order.
pub fn solved_state_actions<'a>(
    s: &SolvedDeclared<'a>,
    rows: &[SolvedStateObservable],
    dirs: &[SolvedStateActionDirection],
    order: usize,
    cache: &mut SolvedStateCaloricCenter<'a>,
) -> Result<SolvedStateActionBatch> {
    require(
        order == dirs.len(),
        "action order and direction count differ",
    )?;
    if order == 1 {
        return solved_state_first_actions(s, rows, dirs, cache);
    }
    sensitivity::solved_state_actions(&s.descriptor(), rows, dirs)
}
pub fn prepare_supplied_trials(
    model: &CompiledModel,
    t: f64,
    trials: &[PhaseSpec],
) -> Result<PreparedSuppliedTrials> {
    stability::prepare_supplied_trials(
        model.helmholtz().ok_or_else(|| {
            DeclaredError::InvalidInput("stability requires Helmholtz model".into())
        })?,
        t,
        trials,
    )
}
pub fn stability_measure(
    b: &mut dyn NlpBackend,
    s: &SolvedDeclared<'_>,
    o: &ObservationTrials,
    work: &mut DriverLimits,
) -> Result<StabilityMeasure> {
    let r = &s.result.inner;
    stability::stability_measure(b, &r.compiled, r, o, work)
}
pub fn supplied_trial_measure(
    s: &SolvedDeclared<'_>,
    trials: &PreparedSuppliedTrials,
    standard_uncertainty_over_rt: &[f64],
) -> Result<(StabilityReport, bool)> {
    let r = &s.result.inner;
    stability::supplied_trial_measure(&r.compiled, r, trials, standard_uncertainty_over_rt)
}
pub fn reaction_rank(
    species: &[Species],
    reactions: &[ReactionSpec],
    policy: &EquilibriumPolicy,
) -> Result<usize> {
    use crate::stoichiometry::{Stoichiometry, StoichiometryControls};
    require(
        !species.is_empty()
            && reactions
                .iter()
                .all(|r| r.stoichiometry.len() == species.len()),
        "invalid reaction dimensions",
    )?;
    let nu = crate::math::Matrix::from_fn(reactions.len(), species.len(), |i, j| {
        reactions[i].stoichiometry[j]
    });
    let charges: Vec<_> = species.iter().map(|s| s.charge).collect();
    let basis = Stoichiometry::new(
        &nu,
        &charges,
        StoichiometryControls {
            lu: compile::lu_controls(&nu),
            charge_tolerance: policy.tolerances.reaction_charge,
            zero_tolerance: f64::EPSILON.sqrt(),
        },
    )
    .map_err(|e| DeclaredError::InvalidInput(format!("{e:?}")))?;
    Ok(basis.independent().rows())
}

/// An affine inventory direction in mol per unit coordinate, measured from
/// the declared inventory at zero. Composition directions conserve total mol.
#[derive(Clone, Debug, PartialEq)]
pub struct AffineLever {
    pub direction: Vec<f64>,
    pub bounds: [f64; 2],
    pub composition: bool,
}

/// Linear equation in physical defining coordinates, evaluated about a
/// reference point to avoid subtracting large dimensional dot products.
#[derive(Clone, Debug, PartialEq)]
pub struct Section {
    pub normal: Vec<f64>,
    pub origin: Vec<f64>,
}
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct PathCell {
    pub composition_floor: Option<f64>,
    pub levers: Vec<AffineLever>,
    pub ties: Vec<Section>,
    pub section: Section,
    pub physical: Specification,
    pub targets: Vec<(TargetKind, f64)>,
    /// Internal provisional extension for bracketing absent-solid affinities.
    pub provisional: bool,
}

impl DeclaredTopology {
    pub(crate) fn pin_zero(&mut self, i: usize) {
        self.phases[i].amount = AmountKind::Pinned(0.);
    }
    pub(crate) fn release_amount(&mut self, i: usize) -> Result<()> {
        let phase = self
            .phases
            .get_mut(i)
            .ok_or_else(|| DeclaredError::InvalidInput("unknown phase pin".into()))?;
        require(
            matches!(phase.amount, AmountKind::Pinned(_)),
            "require a phase pin",
        )?;
        phase.amount = AmountKind::Free;
        Ok(())
    }
    pub(crate) fn switch_vle(&mut self) {
        for phase in &mut self.phases {
            phase.kind = match phase.kind {
                PhaseKind::Liquid => PhaseKind::Vapor,
                PhaseKind::Vapor => PhaseKind::Liquid,
            };
        }
    }
}

#[cfg(test)]
mod extension_tests {
    use super::*;
    use crate::{
        compile::{CompiledSystem, compile_declared},
        open::OpenCondition,
    };
    use AmountKind::Free;
    use PhaseKind::{Liquid, Vapor};
    use epcsaft_props::HelmholtzModel;
    #[allow(dead_code)]
    mod fixture {
        include!("../tests/common/gibbs.rs");
    }

    #[test]
    fn cannot_attach_both_families_in_either_order() {
        let model = fixture::model(&[0, 0]);
        let a = fixture::inputs(&model, vec![1., 1.]);
        let topology = fixture::one(2);
        let additions = vec![Titrant {
            name: "dose".into(),
            direction: vec![0., 1.],
            lower: 0.,
            upper: 1.,
            seed: 0.5,
            phase: 0,
            condition: OpenCondition::Fugacity {
                species: 1,
                target_pa: 1e5,
            },
        }];
        let compartments = vec![CompartmentSpec {
            offset: PressureOffset::Fixed(1e5),
            ..Default::default()
        }];
        let open = topology
            .clone()
            .with_titrants(&a, additions.clone())
            .unwrap();
        let confined = topology
            .with_compartments(&a, compartments.clone())
            .unwrap();
        assert!(open.with_compartments(&a, compartments).is_err());
        assert!(confined.with_titrants(&a, additions).is_err());
    }
}
