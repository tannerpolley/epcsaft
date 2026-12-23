//! Water, sodium and sulfate from held-cameretti-sadowski-2008/4.
//! The ordered parameter entries follow the single packet's native document.
use epcsaft_props::{
    HelmholtzModel,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
#[rustfmt::skip]
pub fn model() -> HelmholtzModel {
    let mut d = ParameterDocument {
        component_ids: ["water", "sodium-cation", "sulfate-anion"].map(String::from).to_vec(),
        site_ids: ["water/a", "water/b"].map(String::from).to_vec(),
        site_component: vec![0, 0],
        site_multiplicity: vec![1, 1],
        base_choice: "pc-saft".into(),
        association_choice: "general-site".into(),
        electrolyte_choice: "fully-dissociated-debye-huckel".into(),
        ionic_dispersion_choice: "exclude-same-sign-ion-pairs".into(),
        permittivity_choice: "solvent-only".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    let mut add = |field:&str,index:&[usize],magnitude,unit:&str| {
        d.entries.push(ParameterEntry {
            identity:format!("{field}/{index:?}"),
            field:field.into(),index:index.to_vec(),magnitude,unit:unit.into(),
        });
    };
    add("molar_mass", &[0], 18.01528, "gram / mole");
    add("charge_number", &[0], 0.0, "elementary-charge");
    add("dispersion_energy_over_k", &[0], 353.9449, "kelvin");
    add("segment_count", &[0], 1.204659, "dimensionless");
    add("charge_number", &[1], 1.0, "elementary-charge");
    add("debye_huckel_diameter", &[1], 2.4122, "angstrom");
    add("dispersion_energy_over_k", &[1], 646.0504, "kelvin");
    add("packing_diameter", &[1], 2.122736, "angstrom");
    add("segment_count", &[1], 1.0, "dimensionless");
    add("sigma_constant", &[1], 2.4122, "angstrom");
    add("charge_number", &[2], -2., "elementary-charge");
    add("debye_huckel_diameter", &[2], 2.4538, "angstrom");
    add("dispersion_energy_over_k", &[2], 0., "kelvin");
    add("packing_diameter", &[2], 2.159344, "angstrom");
    add("segment_count", &[2], 1., "dimensionless");
    add("sigma_constant", &[2], 2.4538, "angstrom");
    add("relative_permittivity", &[0], 78.09, "dimensionless");
    add("sigma_constant", &[0], 2.7927, "angstrom");
    add("sigma_term_amplitude", &[0, 0], 10.11, "angstrom");
    add("sigma_term_exponent", &[0, 0], -0.01775, "1 / kelvin");
    add("sigma_term_amplitude", &[1, 0], -1.417, "angstrom");
    add("sigma_term_exponent", &[1, 0], -0.01146, "1 / kelvin");
    add("k_ij", &[1, 0], 0., "dimensionless");
    add("k_ij", &[2, 0], 0., "dimensionless");
    add("k_ij", &[2, 1], 1., "dimensionless");
    add("association_energy_over_k", &[0, 1], 2425.6714, "kelvin");
    add("association_volume", &[0, 1], 0.0450989, "dimensionless");
    HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap()
}
