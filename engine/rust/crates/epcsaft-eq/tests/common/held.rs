//! Five-component subset of held-2014-strategy2/2 at 298.15 K.
//! The ordered parameter entries follow the single packet's native document.
use epcsaft_props::{
    HelmholtzModel,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
pub fn model() -> HelmholtzModel {
    chlorides(3)
}
/// Keep water, the requested prefix of Na, K, Mg, and chloride.
pub fn chlorides(cations: usize) -> HelmholtzModel {
    assert!((1..=3).contains(&cations));
    let mut d = document();
    d.component_ids.drain(1 + cations..4);
    // The only site and sigma-term indices are 0 and 1, and stay unchanged.
    d.entries.retain_mut(|e| {
        for i in &mut e.index {
            if *i == 4 {
                *i = 1 + cations;
            } else if *i > cations {
                return false;
            }
        }
        true
    });
    HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap()
}

#[rustfmt::skip]
fn document() -> ParameterDocument {
    let mut d = ParameterDocument {
        component_ids: ["water", "sodium-cation", "potassium-cation", "magnesium-cation", "chloride-anion"].map(String::from).to_vec(),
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
    add("dispersion_energy_over_k", &[0], 353.95, "kelvin");
    add("segment_count", &[0], 1.2047, "dimensionless");
    add("charge_number", &[1], 1.0, "elementary-charge");
    add("debye_huckel_diameter", &[1], 2.484416, "angstrom");
    add("dispersion_energy_over_k", &[1], 230.0, "kelvin");
    add("packing_diameter", &[1], 2.484416, "angstrom");
    add("segment_count", &[1], 1.0, "dimensionless");
    add("sigma_constant", &[1], 2.8232, "angstrom");
    add("charge_number", &[2], 1.0, "elementary-charge");
    add("debye_huckel_diameter", &[2], 2.940696, "angstrom");
    add("dispersion_energy_over_k", &[2], 200.0, "kelvin");
    add("packing_diameter", &[2], 2.940696, "angstrom");
    add("segment_count", &[2], 1.0, "dimensionless");
    add("sigma_constant", &[2], 3.3417, "angstrom");
    add("charge_number", &[3], 2.0, "elementary-charge");
    add("debye_huckel_diameter", &[3], 2.756776, "angstrom");
    add("dispersion_energy_over_k", &[3], 1500.0, "kelvin");
    add("packing_diameter", &[3], 2.756776, "angstrom");
    add("segment_count", &[3], 1.0, "dimensionless");
    add("sigma_constant", &[3], 3.1327, "angstrom");
    add("charge_number", &[4], -1.0, "elementary-charge");
    add("debye_huckel_diameter", &[4], 2.42528, "angstrom");
    add("dispersion_energy_over_k", &[4], 170.0, "kelvin");
    add("packing_diameter", &[4], 2.42528, "angstrom");
    add("segment_count", &[4], 1.0, "dimensionless");
    add("sigma_constant", &[4], 2.756, "angstrom");
    add("relative_permittivity", &[0], 78.09, "dimensionless");
    add("sigma_constant", &[0], 2.7927, "angstrom");
    add("sigma_term_amplitude", &[0, 0], 10.11, "angstrom");
    add("sigma_term_exponent", &[0, 0], -0.01775, "1 / kelvin");
    add("sigma_term_amplitude", &[1, 0], -1.417, "angstrom");
    add("sigma_term_exponent", &[1, 0], -0.01146, "1 / kelvin");
    add("k_ij", &[1, 0], 0.00045485000000011766, "dimensionless");
    add("k_ij", &[4, 1], 0.317, "dimensionless");
    add("k_ij", &[2, 0], 0.19972220000000007, "dimensionless");
    add("k_ij", &[4, 2], 0.064, "dimensionless");
    add("k_ij", &[3, 0], -0.25, "dimensionless");
    add("k_ij", &[4, 3], 0.817, "dimensionless");
    add("k_ij", &[4, 0], -0.25, "dimensionless");
    add("association_energy_over_k", &[0, 1], 2425.7, "kelvin");
    add("association_volume", &[0, 1], 0.0451, "dimensionless");
    d
}
