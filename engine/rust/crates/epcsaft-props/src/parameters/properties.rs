//! Native property slot layout, EOS binding and admission.
use super::{ParameterFamily as F, require};
use Form::*;
use epcsaft_core::{Failure, Parameters, parameters::PropertyForm as Form};
use std::{collections::BTreeSet, sync::Arc};

pub(crate) fn specification(form: Form) -> (F, &'static [&'static str]) {
    match form {
        MolecularCubic | SegmentCubic => (F::Viscosity, &["A", "B", "C", "D"]),
        InternalSwitch => (F::ThermalConductivity, &["A", "B", "C", "D"]),
        SelfCubic => (F::SelfDiffusion, &["a", "b", "c"]),
        SelfFiveTerm => (F::SelfDiffusion, &["A", "B", "C", "D4", "E8"]),
        BinaryPure | BinaryTracer => (F::BinaryDiffusion, &["alpha2", "alpha3"]),
        BinaryPair => (F::BinaryCorrection, &["xi"]),
        Geometric | ExplicitPairs => (F::Influence, &["c"]),
        InfluencePair => (F::InfluenceCorrection, &["beta"]),
    }
}

// Bind the admitted numeric basis as well as the wire identity. A caller
// can construct a new native model from cloned arrays without a document.
fn basis(p: &Parameters) -> u64 {
    use std::hash::{DefaultHasher, Hash, Hasher};
    let mut h = DefaultHasher::new();
    let f = &p.fixed;
    f.form_identity().hash(&mut h);
    f.charge_number.hash(&mut h);
    f.site_component.hash(&mut h);
    f.site_multiplicity.hash(&mut h);
    f.association_active.hash(&mut h);
    for values in [
        &f.molar_mass_kg_per_mol,
        &f.sigma_term_exponent,
        &f.k_ij_reference_temperature_k,
    ] {
        for v in values {
            v.to_bits().hash(&mut h)
        }
    }
    for family in F::ALL.into_iter().take(F::Viscosity as usize) {
        let v = family.values(p);
        v.len().hash(&mut h);
        for a in v {
            a.to_bits().hash(&mut h)
        }
    }
    h.finish()
}

pub fn rebind(p: &mut Parameters) {
    if !p.fixed.properties.rows.is_empty() {
        let hash = basis(p);
        if p.fixed.properties.native_binding != hash {
            Arc::make_mut(&mut p.fixed).properties.native_binding = hash;
        }
    }
}

pub fn validate(p: &Parameters) -> Result<(), Failure> {
    let records = &p.fixed.properties;
    let n = p.component_count();
    if !records.rows.is_empty() {
        require(
            !p.fixed.ideal_gas
                && records.component_ids.len() == n
                && records.component_ids.iter().all(|s| !s.is_empty())
                && records.component_ids.iter().collect::<BTreeSet<_>>().len() == n,
            "invalid property components",
        )?;
    }
    let mut counts = [0; F::ALL.len()];
    let mut seen = BTreeSet::new();
    let mut influence = None;
    for r in &records.rows {
        let (family, names) = specification(r.form);
        let pair = matches!(r.form, BinaryTracer | BinaryPair | InfluencePair);
        let ix = &r.components;
        require(
            ix.len() == 1 + usize::from(pair)
                && ix.iter().all(|&i| i < n)
                && (!pair || ix[0] != ix[1] && (r.form == BinaryTracer || ix[0] < ix[1]))
                && seen.insert((family, ix)),
            "invalid or duplicate property support",
        )?;
        require(
            [
                &r.source,
                &r.locator,
                &r.domain,
                &r.eos_basis,
                &r.fingerprint,
            ]
            .iter()
            .all(|s| !s.trim().is_empty())
                && r.fingerprint == records.rows[0].fingerprint
                && r.eos_basis == "pc-saft"
                && r.mixture_rule
                    == if r.form == InternalSwitch {
                        "R6.B2_122_common"
                    } else {
                        ""
                    },
            "invalid property source, EOS basis or mixture rule",
        )?;
        if matches!(r.form, Geometric | ExplicitPairs | InfluencePair) {
            let geometric = r.form == Geometric;
            require(
                *influence.get_or_insert(geometric) == geometric,
                "incompatible influence forms",
            )?;
        }
        let count = &mut counts[family as usize];
        require(*count == r.offset, "property slot map")?;
        *count += names.len();
    }
    if !records.rows.is_empty() {
        require(
            records.native_binding == basis(p),
            "stale native EOS binding",
        )?;
    }
    for family in F::ALL.into_iter().skip(F::Viscosity as usize) {
        let v = family.values(p);
        require(
            v.len() == counts[family as usize]
                && v.iter()
                    .all(|a| a.is_finite() && (family != F::Influence || *a > 0.)),
            "invalid property coefficients",
        )?;
    }
    Ok(())
}

/// Match family slots by component ID and coefficient name on phase projection.
pub fn property_coordinates(p: &Parameters, family: F) -> Vec<(Vec<String>, String)> {
    let mut coordinates = vec![];
    for row in &p.fixed.properties.rows {
        let (owner, names) = specification(row.form);
        if owner != family {
            continue;
        }
        let mut ids = row
            .components
            .iter()
            .map(|&i| p.fixed.properties.component_ids[i].clone())
            .collect::<Vec<_>>();
        if matches!(row.form, BinaryPair | InfluencePair) {
            ids.sort_unstable()
        }
        coordinates.extend(names.iter().map(|name| (ids.clone(), name.to_string())));
    }
    coordinates
}
