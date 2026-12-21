//! Nine-species MEA bubble at 313.15 K. All parameter magnitudes use the listed units.
use epcsaft_eq::declared::*;
use epcsaft_props::{
    HelmholtzModel,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};

#[rustfmt::skip]
fn parameters(d: &mut ParameterDocument) {
    let mut add = |identity: &str, field: &str, index: &[usize], magnitude, unit: &str| {
        d.entries.push(ParameterEntry {
            identity: identity.into(),
            field: field.into(),
            index: index.to_vec(),
            magnitude,
            unit: unit.into(),
        });
    };
    add("component/carbon-dioxide/molar_mass", "molar_mass", &[0], 0.04401, "kilogram / mole");
    add("component/carbon-dioxide/charge_number", "charge_number", &[0], 0.0, "elementary-charge");
    add("component/carbon-dioxide/dispersion_energy_over_k", "dispersion_energy_over_k", &[0], 173.44025, "kelvin");
    add("component/carbon-dioxide/segment_count", "segment_count", &[0], 2.0729, "dimensionless");
    add("component/carbon-dioxide/segment_diameter", "sigma_constant", &[0], 2.7852, "angstrom");
    add("component/carbon-dioxide/solvation_factor", "solvation_factor", &[0], 1.0, "dimensionless");
    add("component/carbon-dioxide/dielectric_volume", "dielectric_volume", &[0], 1e-08, "liter / mole");
    add("component/carbon-dioxide/dielectric_temperature", "dielectric_temperature", &[0], 1403.0, "kelvin");
    add("component/monoethanolamine/molar_mass", "molar_mass", &[1], 0.06108, "kilogram / mole");
    add("component/monoethanolamine/charge_number", "charge_number", &[1], 0.0, "elementary-charge");
    add("component/monoethanolamine/dispersion_energy_over_k", "dispersion_energy_over_k", &[1], 277.174, "kelvin");
    add("component/monoethanolamine/segment_count", "segment_count", &[1], 3.0353, "dimensionless");
    add("component/monoethanolamine/segment_diameter", "sigma_constant", &[1], 3.0435, "angstrom");
    add("component/monoethanolamine/solvation_factor", "solvation_factor", &[1], 1.0, "dimensionless");
    add("component/monoethanolamine/dielectric_volume", "dielectric_volume", &[1], 0.24606106373842634, "liter / mole");
    add("component/monoethanolamine/dielectric_temperature", "dielectric_temperature", &[1], 2439.6166061780514, "kelvin");
    add("component/water/molar_mass", "molar_mass", &[2], 0.01801528, "kilogram / mole");
    add("component/water/charge_number", "charge_number", &[2], 0.0, "elementary-charge");
    add("component/water/dispersion_energy_over_k", "dispersion_energy_over_k", &[2], 415.47578, "kelvin");
    add("component/water/segment_count", "segment_count", &[2], 1.3340338, "dimensionless");
    add("component/water/solvation_factor", "solvation_factor", &[2], 1.5, "dimensionless");
    add("component/water/dielectric_volume", "dielectric_volume", &[2], 0.3777, "liter / mole");
    add("component/water/dielectric_temperature", "dielectric_temperature", &[2], 1403.0, "kelvin");
    add("component/protonated-monoethanolamine/molar_mass", "molar_mass", &[3], 0.06209, "kilogram / mole");
    add("component/protonated-monoethanolamine/charge_number", "charge_number", &[3], 1.0, "elementary-charge");
    add("component/protonated-monoethanolamine/born_diameter", "born_diameter", &[3], 3.53322927146, "angstrom");
    add("component/protonated-monoethanolamine/debye_huckel_diameter", "debye_huckel_diameter", &[3], 3.0668752979568, "angstrom");
    add("component/protonated-monoethanolamine/dispersion_energy_over_k", "dispersion_energy_over_k", &[3], 232.687201645, "kelvin");
    add("component/protonated-monoethanolamine/packing_diameter", "packing_diameter", &[3], 3.0668752979568, "angstrom");
    add("component/protonated-monoethanolamine/segment_count", "segment_count", &[3], 1.0, "dimensionless");
    add("component/protonated-monoethanolamine/segment_diameter", "sigma_constant", &[3], 3.48508556586, "angstrom");
    add("component/protonated-monoethanolamine/solvation_factor", "solvation_factor", &[3], 1.0, "dimensionless");
    add("component/carbamate-anion/molar_mass", "molar_mass", &[4], 0.10408, "kilogram / mole");
    add("component/carbamate-anion/charge_number", "charge_number", &[4], -1.0, "elementary-charge");
    add("component/carbamate-anion/born_diameter", "born_diameter", &[4], 3.54107030822, "angstrom");
    add("component/carbamate-anion/debye_huckel_diameter", "debye_huckel_diameter", &[4], 3.1111830263448, "angstrom");
    add("component/carbamate-anion/dispersion_energy_over_k", "dispersion_energy_over_k", &[4], 453.265244384, "kelvin");
    add("component/carbamate-anion/packing_diameter", "packing_diameter", &[4], 3.1111830263448, "angstrom");
    add("component/carbamate-anion/segment_count", "segment_count", &[4], 1.0, "dimensionless");
    add("component/carbamate-anion/segment_diameter", "sigma_constant", &[4], 3.53543525721, "angstrom");
    add("component/carbamate-anion/solvation_factor", "solvation_factor", &[4], 1.0, "dimensionless");
    add("component/bicarbonate-anion/molar_mass", "molar_mass", &[5], 0.0610168, "kilogram / mole");
    add("component/bicarbonate-anion/charge_number", "charge_number", &[5], -1.0, "elementary-charge");
    add("component/bicarbonate-anion/born_diameter", "born_diameter", &[5], 3.0, "angstrom");
    add("component/bicarbonate-anion/debye_huckel_diameter", "debye_huckel_diameter", &[5], 2.5780480000000003, "angstrom");
    add("component/bicarbonate-anion/dispersion_energy_over_k", "dispersion_energy_over_k", &[5], 70.0, "kelvin");
    add("component/bicarbonate-anion/packing_diameter", "packing_diameter", &[5], 2.5780480000000003, "angstrom");
    add("component/bicarbonate-anion/segment_count", "segment_count", &[5], 1.0, "dimensionless");
    add("component/bicarbonate-anion/segment_diameter", "sigma_constant", &[5], 2.9296, "angstrom");
    add("component/bicarbonate-anion/solvation_factor", "solvation_factor", &[5], 1.0, "dimensionless");
    add("component/carbonate-anion/molar_mass", "molar_mass", &[6], 0.06001, "kilogram / mole");
    add("component/carbonate-anion/charge_number", "charge_number", &[6], -2.0, "elementary-charge");
    add("component/carbonate-anion/born_diameter", "born_diameter", &[6], 3.0, "angstrom");
    add("component/carbonate-anion/debye_huckel_diameter", "debye_huckel_diameter", &[6], 2.149136, "angstrom");
    add("component/carbonate-anion/dispersion_energy_over_k", "dispersion_energy_over_k", &[6], 249.26, "kelvin");
    add("component/carbonate-anion/packing_diameter", "packing_diameter", &[6], 2.149136, "angstrom");
    add("component/carbonate-anion/segment_count", "segment_count", &[6], 1.0, "dimensionless");
    add("component/carbonate-anion/segment_diameter", "sigma_constant", &[6], 2.4422, "angstrom");
    add("component/carbonate-anion/solvation_factor", "solvation_factor", &[6], 1.0, "dimensionless");
    add("component/hydronium-cation/molar_mass", "molar_mass", &[7], 0.01902, "kilogram / mole");
    add("component/hydronium-cation/charge_number", "charge_number", &[7], 1.0, "elementary-charge");
    add("component/hydronium-cation/born_diameter", "born_diameter", &[7], 1.218, "angstrom");
    add("component/hydronium-cation/debye_huckel_diameter", "debye_huckel_diameter", &[7], 3.049552, "angstrom");
    add("component/hydronium-cation/dispersion_energy_over_k", "dispersion_energy_over_k", &[7], 500.0, "kelvin");
    add("component/hydronium-cation/packing_diameter", "packing_diameter", &[7], 3.049552, "angstrom");
    add("component/hydronium-cation/segment_count", "segment_count", &[7], 1.0, "dimensionless");
    add("component/hydronium-cation/segment_diameter", "sigma_constant", &[7], 3.4654, "angstrom");
    add("component/hydronium-cation/solvation_factor", "solvation_factor", &[7], 1.0, "dimensionless");
    add("component/hydroxide-anion/molar_mass", "molar_mass", &[8], 0.01701, "kilogram / mole");
    add("component/hydroxide-anion/charge_number", "charge_number", &[8], -1.0, "elementary-charge");
    add("component/hydroxide-anion/born_diameter", "born_diameter", &[8], 3.08107689400404, "angstrom");
    add("component/hydroxide-anion/debye_huckel_diameter", "debye_huckel_diameter", &[8], 1.775576, "angstrom");
    add("component/hydroxide-anion/dispersion_energy_over_k", "dispersion_energy_over_k", &[8], 650.0, "kelvin");
    add("component/hydroxide-anion/packing_diameter", "packing_diameter", &[8], 1.775576, "angstrom");
    add("component/hydroxide-anion/segment_count", "segment_count", &[8], 1.0, "dimensionless");
    add("component/hydroxide-anion/segment_diameter", "sigma_constant", &[8], 2.0177, "angstrom");
    add("component/hydroxide-anion/solvation_factor", "solvation_factor", &[8], 1.0, "dimensionless");
    add("component/water/segment_diameter/constant-plus-sum-of-exponentials/constant", "sigma_constant", &[2], 2.7176052, "angstrom");
    add("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/amplitude", "sigma_term_amplitude", &[0, 2], 10.11, "angstrom");
    add("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/exponent_coefficient", "sigma_term_exponent", &[0, 2], -0.01775, "1 / kelvin");
    add("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/amplitude", "sigma_term_amplitude", &[1, 2], -1.417, "angstrom");
    add("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/exponent_coefficient", "sigma_term_exponent", &[1, 2], -0.01146, "1 / kelvin");
    add("pair/bicarbonate-anion/hydronium-cation/k_ij", "k_ij", &[5, 7], 0.0, "dimensionless");
    add("pair/carbamate-anion/hydronium-cation/k_ij", "k_ij", &[4, 7], 0.0, "dimensionless");
    add("pair/bicarbonate-anion/carbon-dioxide/k_ij", "k_ij", &[5, 0], 0.0, "dimensionless");
    add("pair/carbamate-anion/carbon-dioxide/k_ij", "k_ij", &[4, 0], 0.0, "dimensionless");
    add("pair/carbon-dioxide/carbonate-anion/k_ij", "k_ij", &[0, 6], 0.0, "dimensionless");
    add("pair/carbon-dioxide/hydronium-cation/k_ij", "k_ij", &[0, 7], 0.0, "dimensionless");
    add("pair/carbon-dioxide/hydroxide-anion/k_ij", "k_ij", &[0, 8], 0.0, "dimensionless");
    add("pair/carbon-dioxide/monoethanolamine/k_ij", "k_ij", &[0, 1], 0.0, "dimensionless");
    add("pair/carbon-dioxide/monoethanolamine/k_ij/reciprocal_temperature_slope", "k_ij_reciprocal_temperature_slope", &[0, 1], 0.0, "kelvin");
    add("pair/carbon-dioxide/monoethanolamine/k_ij/reciprocal_temperature_slope/reference_temperature", "k_ij_reference_temperature", &[0, 1], 313.15, "kelvin");
    add("pair/carbon-dioxide/protonated-monoethanolamine/k_ij", "k_ij", &[0, 3], 0.0, "dimensionless");
    add("pair/carbon-dioxide/water/k_ij", "k_ij", &[0, 2], -0.02424240226792941, "dimensionless");
    add("pair/carbonate-anion/hydronium-cation/k_ij", "k_ij", &[6, 7], 0.0, "dimensionless");
    add("pair/hydronium-cation/hydroxide-anion/k_ij", "k_ij", &[7, 8], 0.0, "dimensionless");
    add("pair/bicarbonate-anion/monoethanolamine/k_ij", "k_ij", &[5, 1], 0.0, "dimensionless");
    add("pair/carbamate-anion/monoethanolamine/k_ij", "k_ij", &[4, 1], 0.0, "dimensionless");
    add("pair/carbonate-anion/monoethanolamine/k_ij", "k_ij", &[6, 1], 0.0, "dimensionless");
    add("pair/hydronium-cation/monoethanolamine/k_ij", "k_ij", &[7, 1], 0.0, "dimensionless");
    add("pair/hydroxide-anion/monoethanolamine/k_ij", "k_ij", &[8, 1], 0.0, "dimensionless");
    add("pair/monoethanolamine/protonated-monoethanolamine/k_ij", "k_ij", &[1, 3], 0.0, "dimensionless");
    add("pair/monoethanolamine/water/k_ij", "k_ij", &[1, 2], -0.08031722618968729, "dimensionless");
    add("pair/bicarbonate-anion/protonated-monoethanolamine/k_ij", "k_ij", &[5, 3], 0.0, "dimensionless");
    add("pair/carbamate-anion/protonated-monoethanolamine/k_ij", "k_ij", &[4, 3], -0.7072858902151943, "dimensionless");
    add("pair/carbonate-anion/protonated-monoethanolamine/k_ij", "k_ij", &[6, 3], 0.0, "dimensionless");
    add("pair/hydroxide-anion/protonated-monoethanolamine/k_ij", "k_ij", &[8, 3], 0.0, "dimensionless");
    add("pair/bicarbonate-anion/water/k_ij", "k_ij", &[5, 2], 0.5, "dimensionless");
    add("pair/carbamate-anion/water/k_ij", "k_ij", &[4, 2], 0.13408074131722733, "dimensionless");
    add("pair/carbonate-anion/water/k_ij", "k_ij", &[6, 2], -0.25, "dimensionless");
    add("pair/hydronium-cation/water/k_ij", "k_ij", &[7, 2], 0.25, "dimensionless");
    add("pair/hydroxide-anion/water/k_ij", "k_ij", &[8, 2], -0.25, "dimensionless");
    add("pair/protonated-monoethanolamine/water/k_ij", "k_ij", &[3, 2], -0.3795540800656849, "dimensionless");
    add("pair/protonated-monoethanolamine/water/k_ij/reciprocal_temperature_slope", "k_ij_reciprocal_temperature_slope", &[3, 2], -112.56775058400221, "kelvin");
    add("pair/protonated-monoethanolamine/water/k_ij/reciprocal_temperature_slope/reference_temperature", "k_ij_reference_temperature", &[3, 2], 313.15, "kelvin");
    add("model/electrolyte/c_shell", "born_c_shell", &[], 1.0, "dimensionless");
    add("model/electrolyte/c_dielectric", "born_c_dielectric", &[], 1.0, "dimensionless");
    add("model/relative_permittivity/ionic_region_relative_permittivity", "ionic_region_relative_permittivity", &[], 8.0, "dimensionless");
    add("association/monoethanolamine/a/monoethanolamine/b/energy_over_k", "association_energy_over_k", &[0, 1], 2586.3, "kelvin");
    add("association/monoethanolamine/a/monoethanolamine/b/volume", "association_volume", &[0, 1], 0.036287, "dimensionless");
    add("association/water/a/water/b/energy_over_k", "association_energy_over_k", &[2, 3], 1725.6848, "kelvin");
    add("association/water/a/water/b/volume", "association_volume", &[2, 3], 0.0461035, "dimensionless");
    add("association/carbon-dioxide/a/water/b/energy_over_k", "association_energy_over_k", &[4, 3], 862.8424, "kelvin");
    add("association/carbon-dioxide/a/water/b/volume", "association_volume", &[4, 3], 0.0461035, "dimensionless");
    add("association/carbon-dioxide/b/water/a/energy_over_k", "association_energy_over_k", &[5, 2], 862.8424, "kelvin");
    add("association/carbon-dioxide/b/water/a/volume", "association_volume", &[5, 2], 0.0461035, "dimensionless");
    add("wolbach-sandler", "association_combining_rule", &[0, 3, 0, 1, 2, 3], 0.0, "dimensionless");
    add("wolbach-sandler", "association_combining_rule", &[1, 2, 0, 1, 2, 3], 0.0, "dimensionless");
    add("no_cross_association/carbon-dioxide/monoethanolamine", "no_cross_association", &[0, 1], 0.0, "dimensionless");
}

pub fn model() -> HelmholtzModel {
    let mut d = ParameterDocument {
        component_ids: [
            "carbon-dioxide",
            "monoethanolamine",
            "water",
            "protonated-monoethanolamine",
            "carbamate-anion",
            "bicarbonate-anion",
            "carbonate-anion",
            "hydronium-cation",
            "hydroxide-anion",
        ]
        .map(String::from)
        .to_vec(),
        site_component: vec![1, 1, 2, 2, 0, 0],
        site_multiplicity: vec![1, 1, 1, 1, 1, 1],
        base_choice: "pc-saft".into(),
        association_choice: "general-site".into(),
        electrolyte_choice: "born".into(),
        ionic_dispersion_choice: "exclude-same-sign-ion-pairs".into(),
        permittivity_choice: "solvent-density-temperature".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    parameters(&mut d);
    HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap()
}

pub fn reactions() -> Vec<ReactionSpec> {
    vec![
        ReactionSpec {
            name: "R1".into(),
            stoichiometry: vec![0.0, 0.0, -2.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0],
            law: ReactionLaw::Correlation(ReactionLogPolynomial {
                coefficients: [3.7290977365566675, -13445.9, -22.4773, 0.0, 0., 0.],
                reference_temperature: 313.15,
                temperature_min: 273.15,
                temperature_max: 498.15,
                standard_state_id: "aqueous-mole-fraction-infinite-dilution-water-v1".into(),
            }),
            reference: Some(ReactionReference {
                reference_pressure_pa: None,
                source_basis: ReferenceSourceBasis::RawMoleFractionInfiniteDilution,
            }),
        },
        ReactionSpec {
            name: "R2".into(),
            stoichiometry: vec![-1.0, 0.0, -2.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0],
            law: ReactionLaw::Correlation(ReactionLogPolynomial {
                coefficients: [
                    20.959245323180852,
                    -11105.640030520277,
                    -36.7816,
                    0.0,
                    0.,
                    0.,
                ],
                reference_temperature: 313.15,
                temperature_min: 293.15,
                temperature_max: 393.15,
                standard_state_id: "aqueous-molality-infinite-dilution-water-v1".into(),
            }),
            reference: Some(ReactionReference {
                reference_pressure_pa: None,
                source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
            }),
        },
        ReactionSpec {
            name: "R3".into(),
            stoichiometry: vec![0.0, 0.0, -1.0, 0.0, 0.0, -1.0, 1.0, 1.0, 0.0],
            law: ReactionLaw::Correlation(ReactionLogPolynomial {
                coefficients: [12.145792981306897, -12431.7, -35.4819, 0.0, 0., 0.],
                reference_temperature: 313.15,
                temperature_min: 273.15,
                temperature_max: 498.15,
                standard_state_id: "aqueous-mole-fraction-infinite-dilution-water-v1".into(),
            }),
            reference: Some(ReactionReference {
                reference_pressure_pa: None,
                source_basis: ReferenceSourceBasis::RawMoleFractionInfiniteDilution,
            }),
        },
        ReactionSpec {
            name: "R4".into(),
            stoichiometry: vec![0.0, 1.0, -1.0, 0.0, -1.0, 1.0, 0.0, 0.0, 0.0],
            law: ReactionLaw::Correlation(ReactionLogPolynomial {
                coefficients: [2.151, -1545.3, 0.0, 0.0, 0., 0.],
                reference_temperature: 313.15,
                temperature_min: 293.15,
                temperature_max: 393.15,
                standard_state_id: "aqueous-molality-infinite-dilution-water-v1".into(),
            }),
            reference: Some(ReactionReference {
                reference_pressure_pa: Some(100000.0),
                source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
            }),
        },
        ReactionSpec {
            name: "R5".into(),
            stoichiometry: vec![0.0, 1.0, -1.0, -1.0, 0.0, 0.0, 0.0, 1.0, 0.0],
            law: ReactionLaw::Correlation(ReactionLogPolynomial {
                coefficients: [
                    2.3424545466714632,
                    -6994.424474742253,
                    0.0,
                    -0.0009848156442735533,
                    0.,
                    0.,
                ],
                reference_temperature: 313.15,
                temperature_min: 293.15,
                temperature_max: 393.15,
                standard_state_id: "aqueous-molality-infinite-dilution-water-v1".into(),
            }),
            reference: Some(ReactionReference {
                reference_pressure_pa: Some(100000.0),
                source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
            }),
        },
    ]
}

pub const TEMPERATURE: f64 = 313.15;

pub fn bubble(m: &HelmholtzModel) -> (DeclaredInputs, PhaseSpec, PhaseSpec) {
    // Start with the unloaded solvent, then add CO2 in mol.
    let mut feed = vec![0.0, 1.0, 7.911062165006594, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
    feed[0] = 0.11;
    let mut a = super::inputs(m, feed);
    a.specification.temperature = Intensive::Fixed(TEMPERATURE);
    a.specification.pressure = Intensive::Free(Some(1734000.0));
    a.source_reference = Some(NeutralReference {
        solvent_index: Some(2),
        solute_molality_ratios: vec![0.125, 0.125, 0.0, 0.625, 0.25, 0.125, 0.125, 0.125, 0.125],
        standard_molality_mol_per_kg: 1.0,
        species_reference: vec![],
    });
    a.reactions = reactions();
    let liquid = PhaseSpec {
        name: "mea-nine-species-liquid".into(),
        kind: PhaseKind::Liquid,
        amount: AmountKind::Free,
        support: vec![0, 1, 2, 3, 4, 5, 6, 7, 8],
        composition_guess: vec![
            3.8375831729536946e-06,
            0.07841941911829836,
            0.8872339891687699,
            0.017177169756338484,
            0.01662184936338647,
            0.0005321487109934178,
            1.1585392864799337e-05,
            4.973258945471279e-12,
            9.012022545270151e-10,
        ],
        packing_guess: None,
    };
    let vapor = PhaseSpec {
        name: "mea-neutral-incipient-vapor".into(),
        kind: PhaseKind::Vapor,
        amount: AmountKind::Pinned(0.0),
        support: vec![0, 1, 2],
        composition_guess: vec![
            0.06320024527196401,
            0.0015096666698379718,
            0.935290088058198,
        ],
        packing_guess: None,
    };
    (a, liquid, vapor)
}
