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

#[rustfmt::skip]
pub fn khudaida_document() -> ParameterDocument {
    let mut d = ParameterDocument {
        component_ids: ["water", "ethanol", "isobutanol", "sodium-cation", "chloride-anion"].map(String::from).to_vec(),
        site_ids: ["ethanol/a", "ethanol/b", "isobutanol/a", "isobutanol/b", "water/a", "water/b"].map(String::from).to_vec(),
        site_component: vec![1, 1, 2, 2, 0, 0],
        site_multiplicity: vec![1, 1, 1, 1, 1, 1],
        base_choice: "pc-saft".into(),
        association_choice: "general-site".into(),
        electrolyte_choice: "born".into(),
        ionic_dispersion_choice: "exclude-same-sign-ion-pairs".into(),
        permittivity_choice: "ion-fraction-suppression".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    let mut add = |identity:&str,field:&str,index:&[usize],magnitude,unit:&str| {
        d.entries.push(ParameterEntry {
            identity:identity.into(),
            field:field.into(),index:index.to_vec(),magnitude,unit:unit.into(),
        });
    };
    add("component/water/molar_mass", "molar_mass", &[0], 18.01528, "gram / mole");
    add("component/water/charge_number", "charge_number", &[0], 0.0, "elementary-charge");
    add("component/water/dispersion_energy_over_k", "dispersion_energy_over_k", &[0], 353.95, "kelvin");
    add("component/water/segment_count", "segment_count", &[0], 1.2047, "dimensionless");
    add("component/water/solvation_factor", "solvation_factor", &[0], 1.5, "dimensionless");
    add("component/ethanol/molar_mass", "molar_mass", &[1], 46.068, "gram / mole");
    add("component/ethanol/charge_number", "charge_number", &[1], 0.0, "elementary-charge");
    add("component/ethanol/dispersion_energy_over_k", "dispersion_energy_over_k", &[1], 198.24, "kelvin");
    add("component/ethanol/segment_count", "segment_count", &[1], 2.3827, "dimensionless");
    add("component/ethanol/solvation_factor", "solvation_factor", &[1], 1.6, "dimensionless");
    add("component/isobutanol/molar_mass", "molar_mass", &[2], 74.1216, "gram / mole");
    add("component/isobutanol/charge_number", "charge_number", &[2], 0.0, "elementary-charge");
    add("component/isobutanol/dispersion_energy_over_k", "dispersion_energy_over_k", &[2], 257.13, "kelvin");
    add("component/isobutanol/segment_count", "segment_count", &[2], 2.844, "dimensionless");
    add("component/isobutanol/segment_diameter", "sigma_constant", &[2], 3.5561, "angstrom");
    add("component/isobutanol/solvation_factor", "solvation_factor", &[2], 1.5, "dimensionless");
    add("component/sodium-cation/molar_mass", "molar_mass", &[3], 22.98, "gram / mole");
    add("component/sodium-cation/charge_number", "charge_number", &[3], 1.0, "elementary-charge");
    add("component/sodium-cation/born_diameter", "born_diameter", &[3], 3.445, "angstrom");
    add("component/sodium-cation/debye_huckel_diameter", "debye_huckel_diameter", &[3], 2.484416, "angstrom");
    add("component/sodium-cation/dispersion_energy_over_k", "dispersion_energy_over_k", &[3], 230.0, "kelvin");
    add("component/sodium-cation/packing_diameter", "packing_diameter", &[3], 2.484416, "angstrom");
    add("component/sodium-cation/segment_count", "segment_count", &[3], 1.0, "dimensionless");
    add("component/sodium-cation/segment_diameter", "sigma_constant", &[3], 2.8232, "angstrom");
    add("component/sodium-cation/solvation_factor", "solvation_factor", &[3], 1.0, "dimensionless");
    add("component/chloride-anion/molar_mass", "molar_mass", &[4], 35.45, "gram / mole");
    add("component/chloride-anion/charge_number", "charge_number", &[4], -1.0, "elementary-charge");
    add("component/chloride-anion/born_diameter", "born_diameter", &[4], 4.1, "angstrom");
    add("component/chloride-anion/debye_huckel_diameter", "debye_huckel_diameter", &[4], 2.42528, "angstrom");
    add("component/chloride-anion/dispersion_energy_over_k", "dispersion_energy_over_k", &[4], 170.0, "kelvin");
    add("component/chloride-anion/packing_diameter", "packing_diameter", &[4], 2.42528, "angstrom");
    add("component/chloride-anion/segment_count", "segment_count", &[4], 1.0, "dimensionless");
    add("component/chloride-anion/segment_diameter", "sigma_constant", &[4], 2.756, "angstrom");
    add("component/chloride-anion/solvation_factor", "solvation_factor", &[4], 1.0, "dimensionless");
    add("component/ethanol/relative_permittivity/constant/constant", "relative_permittivity", &[1], 24.88, "dimensionless");
    add("component/ethanol/segment_diameter/constant/constant", "sigma_constant", &[1], 3.1771, "angstrom");
    add("component/isobutanol/relative_permittivity/constant/constant", "relative_permittivity", &[2], 17.2, "dimensionless");
    add("component/water/relative_permittivity/constant/constant", "relative_permittivity", &[0], 78.09, "dimensionless");
    add("component/water/segment_diameter/constant-plus-sum-of-exponentials/constant", "sigma_constant", &[0], 2.7927, "angstrom");
    add("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/amplitude", "sigma_term_amplitude", &[0, 0], 10.11, "angstrom");
    add("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/exponent_coefficient", "sigma_term_exponent", &[0, 0], -0.01775, "1 / kelvin");
    add("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/amplitude", "sigma_term_amplitude", &[1, 0], -1.417, "angstrom");
    add("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/exponent_coefficient", "sigma_term_exponent", &[1, 0], -0.01146, "1 / kelvin");
    add("pair/chloride-anion/ethanol/k_ij", "k_ij", &[4, 1], 0.8, "dimensionless");
    add("pair/chloride-anion/isobutanol/k_ij", "k_ij", &[4, 2], 0.0, "dimensionless");
    add("pair/chloride-anion/sodium-cation/k_ij", "k_ij", &[4, 3], 0.317, "dimensionless");
    add("pair/chloride-anion/water/k_ij", "k_ij", &[4, 0], -0.3, "dimensionless");
    add("pair/ethanol/isobutanol/k_ij", "k_ij", &[1, 2], 0.00154, "dimensionless");
    add("pair/ethanol/sodium-cation/k_ij", "k_ij", &[1, 3], 0.05, "dimensionless");
    add("pair/ethanol/water/k_ij", "k_ij", &[1, 0], -0.06167, "dimensionless");
    add("pair/isobutanol/sodium-cation/k_ij", "k_ij", &[2, 3], 0.0, "dimensionless");
    add("pair/isobutanol/water/k_ij", "k_ij", &[2, 0], -0.0071, "dimensionless");
    add("pair/sodium-cation/water/k_ij", "k_ij", &[3, 0], -0.3, "dimensionless");
    add("model/electrolyte/c_shell", "born_c_shell", &[], 1.0, "dimensionless");
    add("model/electrolyte/c_dielectric", "born_c_dielectric", &[], 1.0, "dimensionless");
    add("model/relative_permittivity/ion_fraction_suppression_coefficient", "ion_suppression_coefficient", &[], 7.01, "dimensionless");
    add("model/relative_permittivity/ionic_region_relative_permittivity", "ionic_region_relative_permittivity", &[], 8.0, "dimensionless");
    add("association/ethanol/a/ethanol/b/energy_over_k", "association_energy_over_k", &[0, 1], 2653.4, "kelvin");
    add("association/ethanol/a/ethanol/b/volume", "association_volume", &[0, 1], 0.03238, "dimensionless");
    add("wolbach-sandler", "association_combining_rule", &[0, 3, 0, 1, 2, 3], 0.0, "dimensionless");
    add("wolbach-sandler", "association_combining_rule", &[0, 5, 0, 1, 4, 5], 0.0, "dimensionless");
    add("wolbach-sandler", "association_combining_rule", &[1, 2, 0, 1, 2, 3], 0.0, "dimensionless");
    add("wolbach-sandler", "association_combining_rule", &[1, 4, 0, 1, 4, 5], 0.0, "dimensionless");
    add("association/isobutanol/a/isobutanol/b/energy_over_k", "association_energy_over_k", &[2, 3], 2514.3, "kelvin");
    add("association/isobutanol/a/isobutanol/b/volume", "association_volume", &[2, 3], 0.00391, "dimensionless");
    add("wolbach-sandler", "association_combining_rule", &[2, 5, 2, 3, 4, 5], 0.0, "dimensionless");
    add("wolbach-sandler", "association_combining_rule", &[3, 4, 2, 3, 4, 5], 0.0, "dimensionless");
    add("association/water/a/water/b/energy_over_k", "association_energy_over_k", &[4, 5], 2425.7, "kelvin");
    add("association/water/a/water/b/volume", "association_volume", &[4, 5], 0.04509, "dimensionless");
    d
}
pub fn khudaida() -> HelmholtzModel {
    HelmholtzModel::new(build_parameters(&khudaida_document()).unwrap(), vec![]).unwrap()
}
