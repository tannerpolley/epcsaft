//! S10. Phase and species indices are resolved ordinals in the declared system.
mod condition;
mod reference;
pub use condition::{ConditionState, ConditionValue};
pub use reference::{MolalReference, ReferenceRequest};

use crate::{
    activities::property_law,
    declared::*,
    feed::neutral,
    problem::{Result, nonnegative, positive, require},
};
use epcsaft_core::{Scalar, identity::exact_zero_dot};
use std::collections::HashSet;

#[derive(Clone, Debug, PartialEq)]
pub struct Titrant {
    pub name: String,
    pub direction: Vec<f64>,
    pub lower: f64,
    pub upper: f64,
    pub seed: f64,
    pub phase: usize,
    pub condition: OpenCondition,
}

#[derive(Clone, Debug, PartialEq)]
pub enum OpenCondition {
    Fugacity {
        species: usize,
        target_pa: f64,
    },
    PartialPressure {
        species: usize,
        target_pa: f64,
    },
    WaterActivity {
        solvent: usize,
        target: f64,
    },
    PH {
        solvent: usize,
        hydrogen: usize,
        target: f64,
    },
    Redox {
        reaction: Box<HalfReaction>,
        standard: RedoxStandard,
        target: RedoxTarget,
    },
    LoadingRatio {
        numerator: Vec<f64>,
        denominator: Vec<f64>,
        target: f64,
    },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum RedoxTarget {
    Pe(f64),
    EhV(f64),
}

impl RedoxTarget {
    pub fn new(pe: Option<f64>, eh_v: Option<f64>) -> Result<Self> {
        match (pe, eh_v) {
            (Some(v), None) if v.is_finite() => Ok(Self::Pe(v)),
            (None, Some(v)) if v.is_finite() => Ok(Self::EhV(v)),
            _ => Err(DeclaredError::InvalidInput(
                "expected exactly one finite pe or Eh (V)".into(),
            )),
        }
    }
}

/// K and the requested readout must use exactly the same convention.
#[derive(Clone, Debug, PartialEq)]
pub struct RedoxStandard {
    pub standard_state_id: String,
    pub solvent: usize,
    pub reference: ReactionReference,
    pub electrode_reference: String,
}

#[derive(Clone, Debug, PartialEq)]
pub struct HalfReaction {
    /// Products positive, excluding the electron.
    pub stoichiometry: Vec<f64>,
    pub nu_e: f64,
    pub law: ReactionLaw,
    pub standard: RedoxStandard,
}

impl HalfReaction {
    fn log_k<S: Scalar<Real = f64>>(&self, t: S) -> Result<S> {
        match &self.law {
            ReactionLaw::EquilibriumConstant(k) if positive(*k) => Ok(S::from_f64(k.ln())),
            ReactionLaw::Correlation(c)
                if c.standard_state_id == self.standard.standard_state_id =>
            {
                let law = property_law(c);
                epcsaft_props::evaluate_reaction_properties(&law, t.center())
                    .map_err(|e| DeclaredError::InvalidInput(format!("half reaction: {e:?}")))?;
                epcsaft_props::thermochemistry::reaction_log_value(&law, t, 0)
                    .map_err(|e| DeclaredError::InvalidInput(format!("half reaction: {e:?}")))
            }
            _ => Err(DeclaredError::InvalidInput(
                "expected positive K or matching half-reaction correlation".into(),
            )),
        }
    }

    fn validate(
        &self,
        species: &[Species],
        phase: &PhaseSpec,
        standard: &RedoxStandard,
        t: f64,
    ) -> Result<()> {
        require(
            &self.standard == standard
                && !standard.standard_state_id.trim().is_empty()
                && !standard.electrode_reference.trim().is_empty()
                && standard.reference.source_basis
                    == ReferenceSourceBasis::CommonMolalityInfiniteDilution
                && standard
                    .reference
                    .reference_pressure_pa
                    .is_none_or(positive),
            "invalid or mismatched redox standard",
        )?;
        let mut z: Vec<_> = species.iter().map(|s| f64::from(s.charge)).collect();
        z.push(-1.);
        let mut nu = self.stoichiometry.clone();
        nu.push(self.nu_e);
        require(
            self.nu_e != 0.
                && exact_zero_dot(&nu, &z).unwrap_or(false)
                && self
                    .stoichiometry
                    .iter()
                    .enumerate()
                    .all(|(i, &v)| v == 0. || phase.support.contains(&i)),
            "invalid electron balance or half-reaction support",
        )?;
        self.log_k(t)?;
        Ok(())
    }
}

impl OpenCondition {
    pub fn target(&self) -> f64 {
        match *self {
            Self::Fugacity { target_pa, .. } | Self::PartialPressure { target_pa, .. } => target_pa,
            Self::WaterActivity { target, .. }
            | Self::PH { target, .. }
            | Self::LoadingRatio { target, .. }
            | Self::Redox {
                target: RedoxTarget::Pe(target) | RedoxTarget::EhV(target),
                ..
            } => target,
        }
    }
    /// Also used after reachable-face reduction.
    pub fn validate(&self, species: &[Species], phase: &PhaseSpec, t: f64, p: f64) -> Result<()> {
        let present = |i: usize| i < species.len() && phase.support.contains(&i);
        let liquid = |w: usize| {
            phase.kind == PhaseKind::Liquid
                && present(w)
                && species[w].charge == 0
                && species[w].molar_mass_kg_per_mol.is_some_and(positive)
        };
        let target = self.target();
        require(
            positive(t) && positive(p) && target.is_finite(),
            "invalid open condition state or target",
        )?;
        let valid = match self {
            Self::Fugacity { species: i, .. } => present(*i) && positive(target),
            Self::PartialPressure { species: i, .. } => {
                phase.kind == PhaseKind::Vapor && present(*i) && positive(target) && target <= p
            }
            Self::WaterActivity { solvent, .. } => liquid(*solvent) && positive(target),
            Self::PH {
                solvent, hydrogen, ..
            } => liquid(*solvent) && present(*hydrogen) && species[*hydrogen].charge == 1,
            Self::Redox {
                reaction, standard, ..
            } => {
                reaction.validate(species, phase, standard, t)?;
                liquid(standard.solvent)
            }
            Self::LoadingRatio {
                numerator,
                denominator,
                ..
            } => {
                nonnegative(target)
                    && [numerator, denominator].iter().all(|w| {
                        w.len() == species.len()
                            && w.iter().copied().all(nonnegative)
                            && w.iter().any(|&v| v > 0.)
                            && w.iter().enumerate().all(|(i, &v)| v == 0. || present(i))
                    })
            }
        };
        require(
            valid,
            "invalid open condition target, phase, species or weights",
        )
    }
}

/// Joint finite box in mol. Each component and the total have their own minimizing corner.
pub fn validate_titrants(
    topology: &DeclaredTopology,
    a: &DeclaredInputs,
    titrants: &[Titrant],
) -> Result<()> {
    let (t, p) = topology.extension_state(a)?;
    require(
        a.feed.kind == FeedKind::Amounts
            && !titrants.is_empty()
            && topology.compartments.is_empty(),
        "titrants require an amounts feed without compartment declarations",
    )?;
    let mut minima = a.feed.values.clone();
    let mut total = minima.iter().sum::<f64>();
    let mut names = HashSet::new();
    for k in titrants {
        require(
            !k.name.trim().is_empty() && names.insert(&k.name),
            "duplicate or empty titrant name",
        )?;
        require(
            k.direction.len() == a.species.len()
                && k.direction.iter().all(|v| v.is_finite())
                && k.direction.iter().any(|&v| v != 0.)
                && neutral(&a.species, &k.direction),
            "invalid or charged titrant direction",
        )?;
        require(
            k.lower.is_finite()
                && k.upper.is_finite()
                && k.lower < k.upper
                && (k.lower..=k.upper).contains(&k.seed),
            "invalid titrant bounds or seed",
        )?;
        let minimum = |d: f64| -> Result<f64> {
            let (lo, hi) = (d * k.lower, d * k.upper);
            require(
                lo.is_finite() && hi.is_finite(),
                "titrant inventory overflow",
            )?;
            Ok(lo.min(hi))
        };
        for (n, &d) in minima.iter_mut().zip(&k.direction) {
            *n += minimum(d)?;
        }
        total += minimum(k.direction.iter().sum())?;
        let phase = topology
            .phases()
            .get(k.phase)
            .ok_or_else(|| DeclaredError::InvalidInput("unknown titrant phase".into()))?;
        k.condition.validate(&a.species, phase, t, p)?;
    }
    require(
        minima.into_iter().all(nonnegative) && positive(total),
        "negative inventory or empty feed in joint titrant box",
    )
}

pub fn affine_feed<S: Scalar>(base: &[S], titrants: &[Titrant], extents: &[S]) -> Result<Vec<S>> {
    require(titrants.len() == extents.len(), "titrant extent count")?;
    let mut feed = base.to_vec();
    for (k, &xi) in titrants.iter().zip(extents) {
        crate::loading::add_direction(&mut feed, xi, &k.direction)?;
    }
    Ok(feed)
}
