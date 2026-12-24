//! Native declarations of competitor-cross-check C4 and the five-component
//! khudaida-2026-figure-2-electrolyte-lle/7 document, in packet order.
use epcsaft_props::{
    HelmholtzModel,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
#[rustfmt::skip]
pub fn c4() -> HelmholtzModel {
    let mut d = ParameterDocument {
        component_ids: ["water", "pentanol"].map(String::from).to_vec(),
        site_ids: ["water/a", "water/b", "pentanol/a", "pentanol/b"].map(String::from).to_vec(),
        site_component: vec![0, 0, 1, 1],
        site_multiplicity: vec![1, 1, 1, 1],
        base_choice: "pc-saft".into(),
        association_choice: "general-site".into(),
        electrolyte_choice: "none".into(),
        ionic_dispersion_choice: "".into(),
        permittivity_choice: "none".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    let mut add = |identity:&str,field:&str,index:&[usize],magnitude,unit:&str| {
        d.entries.push(ParameterEntry {
            identity:identity.into(),
            field:field.into(),index:index.to_vec(),magnitude,unit:unit.into(),
        });
    };
    add("component/water/molar_mass", "molar_mass", &[0], 0.01801528, "kilogram / mole");
    add("component/water/charge_number", "charge_number", &[0], 0.0, "elementary-charge");
    add("component/water/segment_count", "segment_count", &[0], 1.0656, "dimensionless");
    add("component/water/segment_diameter", "sigma_constant", &[0], 3.0007, "angstrom");
    add("component/water/dispersion_energy_over_k", "dispersion_energy_over_k", &[0], 366.51, "kelvin");
    add("component/pentanol/molar_mass", "molar_mass", &[1], 0.08814818, "kilogram / mole");
    add("component/pentanol/charge_number", "charge_number", &[1], 0.0, "elementary-charge");
    add("component/pentanol/segment_count", "segment_count", &[1], 3.626, "dimensionless");
    add("component/pentanol/segment_diameter", "sigma_constant", &[1], 3.4508, "angstrom");
    add("component/pentanol/dispersion_energy_over_k", "dispersion_energy_over_k", &[1], 247.28, "kelvin");
    add("pair/water/pentanol/k", "k_ij", &[0, 1], 0.016, "dimensionless");
    add("assoc/water/energy", "association_energy_over_k", &[0, 1], 2500.7, "kelvin");
    add("assoc/water/volume", "association_volume", &[0, 1], 0.034868, "dimensionless");
    add("assoc/pentanol/energy", "association_energy_over_k", &[2, 3], 2252.1, "kelvin");
    add("assoc/pentanol/volume", "association_volume", &[2, 3], 0.010319, "dimensionless");
    add("wolbach-sandler", "association_combining_rule", &[0, 3, 0, 1, 2, 3], 0.0, "dimensionless");
    add("wolbach-sandler", "association_combining_rule", &[2, 1, 0, 1, 2, 3], 0.0, "dimensionless");
    HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap()
}

// Each fixture can also be included alone by an integration test.
#[allow(clippy::duplicate_mod)]
#[path = "packet.rs"]
mod packet;
pub fn try_khudaida_document() -> Option<ParameterDocument> {
    let d = packet::load(
        "khudaida-2026-figure-2-electrolyte-lle/7",
        6, // Packet revision 7 retains parameter document version 6.
        [
            "water",
            "ethanol",
            "isobutanol",
            "sodium-cation",
            "chloride-anion",
        ],
    )?;
    assert_eq!(d.entries.len(), 69);
    Some(d)
}
pub fn khudaida_document() -> ParameterDocument {
    try_khudaida_document().unwrap()
}
pub fn try_khudaida() -> Option<HelmholtzModel> {
    let d = try_khudaida_document()?;
    Some(HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap())
}
pub fn khudaida() -> HelmholtzModel {
    try_khudaida().unwrap()
}
