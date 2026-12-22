//! The document carries one entry per named coefficient. The field selects
//! the form and slot, the index selects support and identity binds the source.
use super::{ParameterDocument, ParameterEntry};
use crate::{
    ParameterFamily as F,
    parameters::{
        invalid,
        properties::{rebind, specification, validate},
        require,
    },
};
use Form::*;
use epcsaft_core::{
    Failure, Parameters,
    parameters::{PropertyForm as Form, PropertyRow},
};
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

pub fn is_property(e: &ParameterEntry) -> bool {
    e.field.starts_with("transport.") || e.field.starts_with("influence.")
}

impl ParameterDocument {
    /// FNV-1a over length-framed EOS declarations. This is a reproducible
    /// parameter identity, not an authentication mechanism. The ASL model
    /// carries site ownership and multiplicity but no display names.
    pub fn eos_fingerprint(&self) -> String {
        let mut h = 0xcbf29ce484222325u64;
        let mut add = |s: &str| {
            for b in (s.len() as u64).to_le_bytes().into_iter().chain(s.bytes()) {
                h = (h ^ u64::from(b)).wrapping_mul(0x100000001b3);
            }
        };
        for s in [
            &self.base_choice,
            &self.association_choice,
            &self.electrolyte_choice,
            &self.ionic_dispersion_choice,
            &self.permittivity_choice,
            &self.polar_choice,
        ] {
            add(s)
        }
        add(self.association_volume_scale.as_deref().unwrap_or_default());
        add(self.dipole_chain_policy.as_deref().unwrap_or_default());
        add(&self.component_ids.len().to_string());
        for id in &self.component_ids {
            add(id)
        }
        add(&format!("{:?}", self.site_component));
        add(&format!("{:?}", self.site_multiplicity));
        for e in self.entries.iter().filter(|e| !is_property(e)) {
            add(&e.field);
            add(&e.identity);
            add(&format!("{:?}", e.index));
            add(&e.unit);
            add(&format!("{:016x}", e.magnitude.to_bits()));
        }
        format!("eos1-{h:016x}")
    }
}

fn property_bounds(limits: &str) -> Result<[Option<f64>; 4], Failure> {
    use super::{DomainBound, DomainLimit::*, DomainParameters, DomainQuantity::*, admit_domains};
    let mut bounds = [None; 4];
    let mut values = Vec::new();
    let mut indices = Vec::new();
    let mut limits = limits.split(',');
    for (i, (quantity, limit)) in [
        (Temperature, Minimum),
        (Temperature, Maximum),
        (Pressure, Minimum),
        (Pressure, Maximum),
    ]
    .into_iter()
    .enumerate()
    {
        let field = limits
            .next()
            .ok_or_else(|| invalid("missing property domain limit"))?;
        if field.is_empty() {
            continue;
        }
        let (value, unit) = field
            .split_once(':')
            .ok_or_else(|| invalid("invalid property domain limit"))?;
        values.push(DomainBound {
            packet: String::new(),
            domain_id: String::new(),
            solute: String::new(),
            unit: unit.into(),
            quantity,
            limit,
            solvent: 0,
            solutes: vec![],
            bound: value
                .parse()
                .map_err(|_| invalid("invalid property domain limit"))?,
        });
        indices.push(i);
    }
    require(limits.next().is_none(), "extra property domain limit")?;
    let admitted = admit_domains(
        DomainParameters {
            charge_number: &[],
            molar_mass_kg_per_mol: &[],
            local_field_permittivity: false,
            has_iapws_r897_orientation: false,
        },
        values,
    )
    .map_err(invalid)?;
    for (i, b) in indices.into_iter().zip(admitted.values()) {
        bounds[i] = Some(b.bound);
    }
    Ok(bounds)
}

pub fn bind(
    d: &ParameterDocument,
    p: &mut Parameters,
    transfer: &mut impl FnMut(usize, F, usize, f64, f64),
) -> Result<(), Failure> {
    let mut rows = Vec::<PropertyRow>::new();
    let mut seen = BTreeMap::new();
    let mut slots = BTreeSet::new();
    let mut fingerprint = None;
    for (number, e) in d.entries.iter().enumerate().filter(|(_, e)| is_property(e)) {
        let (prefix, name) = e.field.rsplit_once('.').unwrap();
        let form = match prefix {
            "transport.molecular_cubic" => MolecularCubic,
            "transport.segment_cubic" => SegmentCubic,
            "transport.internal_switch" => InternalSwitch,
            "transport.self_cubic" => SelfCubic,
            "transport.self_five_term" => SelfFiveTerm,
            "transport.binary_entropy" if name == "xi" => BinaryPair,
            "transport.binary_entropy" if e.index.len() == 1 => BinaryPure,
            "transport.binary_entropy" => BinaryTracer,
            "influence.geometric" => Geometric,
            "influence.explicit_pairs" if name == "beta" => InfluencePair,
            "influence.explicit_pairs" => ExplicitPairs,
            _ => return Err(invalid("unknown transport or influence form")),
        };
        let (family, names) = specification(form);
        let k = names
            .iter()
            .position(|&s| s == name)
            .ok_or_else(|| invalid("unknown property coefficient"))?;
        let unit = if family == F::Influence {
            "J*m**5/mol**2"
        } else {
            "dimensionless"
        };
        require(
            e.unit == unit && e.magnitude.is_finite(),
            "invalid property coefficient or unit",
        )?;
        require(
            e.index.iter().all(|&i| i < d.component_ids.len()),
            "undeclared property partner",
        )?;
        let mut components = e.index.clone();
        if matches!(form, BinaryPair | InfluencePair) {
            components.sort_unstable()
        }
        let fields = e.identity.split('|').collect::<Vec<_>>();
        let [source, locator, domain, basis, rule, limits, origin, hash] = fields.as_slice() else {
            return Err(invalid("property source identity"));
        };
        require(
            *hash == fingerprint.get_or_insert_with(|| d.eos_fingerprint()),
            "stale EOS fingerprint",
        )?;
        require(
            origin.len() == 21
                && origin.starts_with("eos1-")
                && origin[5..].bytes().all(|b| b.is_ascii_hexdigit()),
            "invalid origin EOS fingerprint",
        )?;
        let bounds = property_bounds(limits)?;
        let mut row = PropertyRow {
            origin_eos_fingerprint: origin.to_string(),
            bounds,
            form,
            components: components.clone(),
            offset: 0,
            source: source.to_string(),
            locator: locator.to_string(),
            domain: domain.to_string(),
            eos_basis: basis.to_string(),
            mixture_rule: rule.to_string(),
            fingerprint: hash.to_string(),
        };
        let idx = *seen.entry((family, components)).or_insert_with(|| {
            row.offset = family.values(p).len();
            family.slots(p, row.offset + names.len());
            rows.push(row.clone());
            rows.len() - 1
        });
        row.offset = rows[idx].offset;
        require(
            rows[idx] == row && slots.insert((idx, k)),
            "duplicate or conflicting property declaration",
        )?;
        let slot = row.offset + k;
        family.slots(p, 0)[slot] = e.magnitude;
        transfer(number, family, slot, 1., e.magnitude);
    }
    if !rows.is_empty() {
        require(
            slots.len() == rows.iter().map(|r| specification(r.form).1.len()).sum(),
            "missing property slots",
        )?;
        let fixed = Arc::make_mut(&mut p.fixed);
        fixed.properties.component_ids = d.component_ids.clone();
        fixed.properties.rows = rows;
        rebind(p);
        validate(p)?;
    }
    Ok(())
}

pub fn refresh(d: &mut ParameterDocument) {
    if !d.entries.iter().any(is_property) {
        return;
    }
    let hash = d.eos_fingerprint();
    for e in d.entries.iter_mut().filter(|e| is_property(e)) {
        if let Some((prefix, _)) = e.identity.rsplit_once('|') {
            e.identity = format!("{prefix}|{hash}")
        }
    }
}
