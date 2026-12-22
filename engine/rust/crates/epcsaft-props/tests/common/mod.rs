//! Synthetic neutral and electrolyte models for property actions.
use epcsaft_props::{
    HelmholtzModel,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};

pub fn model(z: &[i32], configure: impl FnOnce(&mut epcsaft_core::Parameters)) -> HelmholtzModel {
    let mut d = ParameterDocument {
        component_ids: (0..z.len()).map(|i| format!("c{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        ..Default::default()
    };
    if z.iter().any(|&v| v != 0) {
        d.electrolyte_choice = "fully-dissociated-debye-huckel".into();
        d.ionic_dispersion_choice = "all-ion-pairs".into();
        d.permittivity_choice = "ion-specific-suppression".into()
    }
    for (i, &q) in z.iter().enumerate() {
        let mut add = |field: &str, magnitude: f64, unit: &str| {
            d.entries.push(ParameterEntry {
                index: vec![i],
                field: field.into(),
                identity: format!("{field}{i}"),
                magnitude,
                unit: unit.into(),
            })
        };
        add("charge_number", q as f64, "elementary-charge");
        add("segment_count", 2., "dimensionless");
        add("sigma_constant", 3.2 + i as f64 * 0.1, "angstrom");
        add("dispersion_energy_over_k", 180. + 20. * i as f64, "kelvin");
        if q == 0 {
            add("molar_mass", 18., "gram / mole");
            if z.iter().any(|&v| v != 0) {
                add("relative_permittivity", 78., "dimensionless")
            }
        } else {
            add("packing_diameter", 2.6, "angstrom");
            add("debye_huckel_diameter", 2.7, "angstrom");
            add("ion_suppression_coefficient", 1.7, "dimensionless")
        }
        for j in 0..i {
            d.entries.push(ParameterEntry {
                field: "k_ij".into(),
                index: vec![i, j],
                identity: format!("k{i},{j}"),
                magnitude: 0.,
                unit: "dimensionless".into(),
            })
        }
    }
    let mut p = build_parameters(&d).unwrap();
    configure(&mut p);
    HelmholtzModel::new(p, vec![]).unwrap()
}
