#![forbid(unsafe_code)]
mod support_b;
use epcsaft_eq::{
    declared::{
        self as eq,
        AmountKind::Free,
        CompiledModel, DeclaredProblem, DeclaredTopology, DriverLimits, Intensive,
        NeutralReference,
        PhaseKind::{Liquid, Vapor},
        PhaseSpec, ReactionLaw, ReactionReference, ReactionSpec,
        ReferenceSourceBasis::*,
        StabilityDescent::*,
    },
    nlp::PounceBackend,
};
use epcsaft_fit::{
    api::{FitAcceptance, FitCandidate, FitOutcome},
    evaluator::ObservationEvaluator,
    fit::{reduce_stability_acceptance, stability_transition},
    observations::{ObservationStatus::*, *},
};
use epcsaft_props::{
    HelmholtzModel, ParameterFamily as PF,
    ideal::{Anchor, Form},
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
use std::sync::Arc;
use support_b::*;
fn mdea_thermal() -> epcsaft_props::ThermochemistryRecord {
    let mut t = p3(8);
    for (i, v) in t.component_intervals.iter_mut().enumerate() {
        let a = &mut v[0];
        (a.lower, a.upper, a.correlation.form) = match i {
            0 => (
                298.,
                1200.,
                Form::ScaledTemperatureEight(
                    [
                        24.99735, 55.18696, -33.69137, 7.948387, -0.136638, -403.6075, 228.2431,
                        -393.5224,
                    ],
                    -393510.,
                ),
            ),
            1 => (
                273.15,
                400.,
                Form::ScaledTemperatureEight(
                    [
                        38.20344032987093,
                        -35.39032930235045,
                        88.5441906376632,
                        -58.385365975467586,
                        -0.034496604106251993,
                        -252.4259791152223,
                        242.00412252690168,
                        -241.826,
                    ],
                    -241826.,
                ),
            ),
            6 => (
                293.,
                423.,
                Form::Polynomial(
                    vec![
                        198.77937643331074,
                        0.6267026135868604,
                        -0.0007369604796696283,
                        1.4073022391475026e-06,
                    ],
                    Anchor {
                        t: 313.15,
                        h: 0.,
                        s: 0.,
                    },
                ),
            ),
            _ => {
                v.clear();
                continue;
            }
        };
    }
    t
}
// Native fixture mea-nominally-unloaded
fn mea() -> (HelmholtzModel, DeclaredProblem) {
    let mut d = ParameterDocument {
        component_ids: vec![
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
        .into_iter()
        .map(String::from)
        .collect(),
        site_component: vec![1, 1, 2, 2, 0, 0],
        site_multiplicity: vec![1, 1, 1, 1, 1, 1],
        base_choice: "pc-saft".into(),
        association_choice: "general-site".into(),
        electrolyte_choice: "born".into(),
        permittivity_choice: "solvent-only".into(),
        ionic_dispersion_choice: "exclude-same-sign-ion-pairs".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    #[rustfmt::skip]
let entries:&[(&str,&str,&[usize],f64,&str)]=&[
("component/carbon-dioxide/molar_mass","molar_mass",&[0],0.04401,"kilogram / mole"),
("component/carbon-dioxide/charge_number","charge_number",&[0],0.0,"elementary-charge"),
("component/carbon-dioxide/dispersion_energy_over_k","dispersion_energy_over_k",&[0],173.44025,"kelvin"),
("component/carbon-dioxide/segment_count","segment_count",&[0],2.0729,"dimensionless"),
("component/carbon-dioxide/segment_diameter","sigma_constant",&[0],2.7852,"angstrom"),
("component/carbon-dioxide/solvation_factor","solvation_factor",&[0],1.0,"dimensionless"),
("component/monoethanolamine/molar_mass","molar_mass",&[1],0.06108,"kilogram / mole"),
("component/monoethanolamine/charge_number","charge_number",&[1],0.0,"elementary-charge"),
("component/monoethanolamine/dispersion_energy_over_k","dispersion_energy_over_k",&[1],277.174,"kelvin"),
("component/monoethanolamine/relative_permittivity","relative_permittivity",&[1],32.0,"dimensionless"),
("component/monoethanolamine/segment_count","segment_count",&[1],3.0353,"dimensionless"),
("component/monoethanolamine/segment_diameter","sigma_constant",&[1],3.0435,"angstrom"),
("component/monoethanolamine/solvation_factor","solvation_factor",&[1],1.0,"dimensionless"),
("component/water/molar_mass","molar_mass",&[2],0.01801528,"kilogram / mole"),
("component/water/charge_number","charge_number",&[2],0.0,"elementary-charge"),
("component/water/dispersion_energy_over_k","dispersion_energy_over_k",&[2],415.47578,"kelvin"),
("component/water/segment_count","segment_count",&[2],1.3340338,"dimensionless"),
("component/water/solvation_factor","solvation_factor",&[2],1.5,"dimensionless"),
("component/protonated-monoethanolamine/molar_mass","molar_mass",&[3],0.06209,"kilogram / mole"),
("component/protonated-monoethanolamine/charge_number","charge_number",&[3],1.0,"elementary-charge"),
("component/protonated-monoethanolamine/born_diameter","born_diameter",&[3],3.53322927146,"angstrom"),
("component/protonated-monoethanolamine/debye_huckel_diameter","debye_huckel_diameter",&[3],3.0668752979568,"angstrom"),
("component/protonated-monoethanolamine/dispersion_energy_over_k","dispersion_energy_over_k",&[3],232.687201645,"kelvin"),
("component/protonated-monoethanolamine/packing_diameter","packing_diameter",&[3],3.0668752979568,"angstrom"),
("component/protonated-monoethanolamine/segment_count","segment_count",&[3],1.0,"dimensionless"),
("component/protonated-monoethanolamine/segment_diameter","sigma_constant",&[3],3.48508556586,"angstrom"),
("component/protonated-monoethanolamine/solvation_factor","solvation_factor",&[3],1.0,"dimensionless"),
("component/carbamate-anion/molar_mass","molar_mass",&[4],0.10408,"kilogram / mole"),
("component/carbamate-anion/charge_number","charge_number",&[4],-1.0,"elementary-charge"),
("component/carbamate-anion/born_diameter","born_diameter",&[4],3.54107030822,"angstrom"),
("component/carbamate-anion/debye_huckel_diameter","debye_huckel_diameter",&[4],3.1111830263448,"angstrom"),
("component/carbamate-anion/dispersion_energy_over_k","dispersion_energy_over_k",&[4],453.265244384,"kelvin"),
("component/carbamate-anion/packing_diameter","packing_diameter",&[4],3.1111830263448,"angstrom"),
("component/carbamate-anion/segment_count","segment_count",&[4],1.0,"dimensionless"),
("component/carbamate-anion/segment_diameter","sigma_constant",&[4],3.53543525721,"angstrom"),
("component/carbamate-anion/solvation_factor","solvation_factor",&[4],1.0,"dimensionless"),
("component/bicarbonate-anion/molar_mass","molar_mass",&[5],0.0610168,"kilogram / mole"),
("component/bicarbonate-anion/charge_number","charge_number",&[5],-1.0,"elementary-charge"),
("component/bicarbonate-anion/born_diameter","born_diameter",&[5],3.0,"angstrom"),
("component/bicarbonate-anion/debye_huckel_diameter","debye_huckel_diameter",&[5],2.5780480000000003,"angstrom"),
("component/bicarbonate-anion/dispersion_energy_over_k","dispersion_energy_over_k",&[5],70.0,"kelvin"),
("component/bicarbonate-anion/packing_diameter","packing_diameter",&[5],2.5780480000000003,"angstrom"),
("component/bicarbonate-anion/segment_count","segment_count",&[5],1.0,"dimensionless"),
("component/bicarbonate-anion/segment_diameter","sigma_constant",&[5],2.9296,"angstrom"),
("component/bicarbonate-anion/solvation_factor","solvation_factor",&[5],1.0,"dimensionless"),
("component/carbonate-anion/molar_mass","molar_mass",&[6],0.06001,"kilogram / mole"),
("component/carbonate-anion/charge_number","charge_number",&[6],-2.0,"elementary-charge"),
("component/carbonate-anion/born_diameter","born_diameter",&[6],3.0,"angstrom"),
("component/carbonate-anion/debye_huckel_diameter","debye_huckel_diameter",&[6],2.149136,"angstrom"),
("component/carbonate-anion/dispersion_energy_over_k","dispersion_energy_over_k",&[6],249.26,"kelvin"),
("component/carbonate-anion/packing_diameter","packing_diameter",&[6],2.149136,"angstrom"),
("component/carbonate-anion/segment_count","segment_count",&[6],1.0,"dimensionless"),
("component/carbonate-anion/segment_diameter","sigma_constant",&[6],2.4422,"angstrom"),
("component/carbonate-anion/solvation_factor","solvation_factor",&[6],1.0,"dimensionless"),
("component/hydronium-cation/molar_mass","molar_mass",&[7],0.01902,"kilogram / mole"),
("component/hydronium-cation/charge_number","charge_number",&[7],1.0,"elementary-charge"),
("component/hydronium-cation/born_diameter","born_diameter",&[7],1.218,"angstrom"),
("component/hydronium-cation/debye_huckel_diameter","debye_huckel_diameter",&[7],3.049552,"angstrom"),
("component/hydronium-cation/dispersion_energy_over_k","dispersion_energy_over_k",&[7],500.0,"kelvin"),
("component/hydronium-cation/packing_diameter","packing_diameter",&[7],3.049552,"angstrom"),
("component/hydronium-cation/segment_count","segment_count",&[7],1.0,"dimensionless"),
("component/hydronium-cation/segment_diameter","sigma_constant",&[7],3.4654,"angstrom"),
("component/hydronium-cation/solvation_factor","solvation_factor",&[7],1.0,"dimensionless"),
("component/hydroxide-anion/molar_mass","molar_mass",&[8],0.01701,"kilogram / mole"),
("component/hydroxide-anion/charge_number","charge_number",&[8],-1.0,"elementary-charge"),
("component/hydroxide-anion/born_diameter","born_diameter",&[8],3.08107689400404,"angstrom"),
("component/hydroxide-anion/debye_huckel_diameter","debye_huckel_diameter",&[8],1.775576,"angstrom"),
("component/hydroxide-anion/dispersion_energy_over_k","dispersion_energy_over_k",&[8],650.0,"kelvin"),
("component/hydroxide-anion/packing_diameter","packing_diameter",&[8],1.775576,"angstrom"),
("component/hydroxide-anion/segment_count","segment_count",&[8],1.0,"dimensionless"),
("component/hydroxide-anion/segment_diameter","sigma_constant",&[8],2.0177,"angstrom"),
("component/hydroxide-anion/solvation_factor","solvation_factor",&[8],1.0,"dimensionless"),
("component/water/segment_diameter/constant-plus-sum-of-exponentials/constant","sigma_constant",&[2],2.7176052,"angstrom"),
("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/amplitude","sigma_term_amplitude",&[0, 2],10.11,"angstrom"),
("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/exponent_coefficient","sigma_term_exponent",&[0, 2],-0.01775,"1 / kelvin"),
("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/amplitude","sigma_term_amplitude",&[1, 2],-1.417,"angstrom"),
("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/exponent_coefficient","sigma_term_exponent",&[1, 2],-0.01146,"1 / kelvin"),
("component/water/relative_permittivity/constant-plus-polynomial-in-temperature/constant","relative_permittivity",&[2],78.41043478578715,"dimensionless"),
("component/water/relative_permittivity/constant-plus-polynomial-in-temperature/reference_temperature","permittivity_reference_temperature",&[2],298.15,"kelvin"),
("component/water/relative_permittivity/constant-plus-polynomial-in-temperature/term-0/coefficient","permittivity_term_coefficient",&[0, 2, 1],-0.36133766233691506,"1 / kelvin"),
("component/water/relative_permittivity/constant-plus-polynomial-in-temperature/term-1/coefficient","permittivity_term_coefficient",&[1, 2, 2],0.00076555618295,"1 / kelvin ** 2"),
("pair/bicarbonate-anion/hydronium-cation/k_ij","k_ij",&[5, 7],0.0,"dimensionless"),
("pair/carbamate-anion/hydronium-cation/k_ij","k_ij",&[4, 7],0.0,"dimensionless"),
("pair/bicarbonate-anion/carbon-dioxide/k_ij","k_ij",&[5, 0],0.0,"dimensionless"),
("pair/carbamate-anion/carbon-dioxide/k_ij","k_ij",&[4, 0],0.0,"dimensionless"),
("pair/carbon-dioxide/carbonate-anion/k_ij","k_ij",&[0, 6],0.0,"dimensionless"),
("pair/carbon-dioxide/hydronium-cation/k_ij","k_ij",&[0, 7],0.0,"dimensionless"),
("pair/carbon-dioxide/hydroxide-anion/k_ij","k_ij",&[0, 8],0.0,"dimensionless"),
("pair/carbon-dioxide/monoethanolamine/k_ij","k_ij",&[0, 1],0.0,"dimensionless"),
("pair/carbon-dioxide/monoethanolamine/k_ij/reciprocal_temperature_slope","k_ij_reciprocal_temperature_slope",&[0, 1],0.0,"kelvin"),
("pair/carbon-dioxide/monoethanolamine/k_ij/reciprocal_temperature_slope/reference_temperature","k_ij_reference_temperature",&[0, 1],313.15,"kelvin"),
("pair/carbon-dioxide/protonated-monoethanolamine/k_ij","k_ij",&[0, 3],0.0,"dimensionless"),
("pair/carbon-dioxide/water/k_ij","k_ij",&[0, 2],-0.02424240226792941,"dimensionless"),
("pair/carbonate-anion/hydronium-cation/k_ij","k_ij",&[6, 7],0.0,"dimensionless"),
("pair/hydronium-cation/hydroxide-anion/k_ij","k_ij",&[7, 8],0.0,"dimensionless"),
("pair/bicarbonate-anion/monoethanolamine/k_ij","k_ij",&[5, 1],0.0,"dimensionless"),
("pair/carbamate-anion/monoethanolamine/k_ij","k_ij",&[4, 1],0.0,"dimensionless"),
("pair/carbonate-anion/monoethanolamine/k_ij","k_ij",&[6, 1],0.0,"dimensionless"),
("pair/hydronium-cation/monoethanolamine/k_ij","k_ij",&[7, 1],0.0,"dimensionless"),
("pair/hydroxide-anion/monoethanolamine/k_ij","k_ij",&[8, 1],0.0,"dimensionless"),
("pair/monoethanolamine/protonated-monoethanolamine/k_ij","k_ij",&[1, 3],0.0,"dimensionless"),
("pair/monoethanolamine/water/k_ij","k_ij",&[1, 2],-0.08031722618968729,"dimensionless"),
("pair/bicarbonate-anion/protonated-monoethanolamine/k_ij","k_ij",&[5, 3],0.0,"dimensionless"),
("pair/carbamate-anion/protonated-monoethanolamine/k_ij","k_ij",&[4, 3],-0.9674984297781464,"dimensionless"),
("pair/carbonate-anion/protonated-monoethanolamine/k_ij","k_ij",&[6, 3],0.0,"dimensionless"),
("pair/hydroxide-anion/protonated-monoethanolamine/k_ij","k_ij",&[8, 3],0.0,"dimensionless"),
("pair/bicarbonate-anion/water/k_ij","k_ij",&[5, 2],0.5,"dimensionless"),
("pair/carbamate-anion/water/k_ij","k_ij",&[4, 2],0.2230769983733113,"dimensionless"),
("pair/carbonate-anion/water/k_ij","k_ij",&[6, 2],-0.25,"dimensionless"),
("pair/hydronium-cation/water/k_ij","k_ij",&[7, 2],0.25,"dimensionless"),
("pair/hydroxide-anion/water/k_ij","k_ij",&[8, 2],-0.25,"dimensionless"),
("pair/protonated-monoethanolamine/water/k_ij","k_ij",&[3, 2],-0.3194004575874091,"dimensionless"),
("pair/protonated-monoethanolamine/water/k_ij/reciprocal_temperature_slope","k_ij_reciprocal_temperature_slope",&[3, 2],-1.0308441902699457,"kelvin"),
("pair/protonated-monoethanolamine/water/k_ij/reciprocal_temperature_slope/reference_temperature","k_ij_reference_temperature",&[3, 2],313.15,"kelvin"),
("model/electrolyte/c_shell","born_c_shell",&[],1.0,"dimensionless"),
("model/electrolyte/c_dielectric","born_c_dielectric",&[],1.0,"dimensionless"),
("model/relative_permittivity/ionic_region_relative_permittivity","ionic_region_relative_permittivity",&[],8.0,"dimensionless"),
("association/monoethanolamine/a/monoethanolamine/b/energy_over_k","association_energy_over_k",&[0, 1],2586.3,"kelvin"),
("association/monoethanolamine/a/monoethanolamine/b/volume","association_volume",&[0, 1],0.036287,"dimensionless"),
("association/water/a/water/b/energy_over_k","association_energy_over_k",&[2, 3],1725.6848,"kelvin"),
("association/water/a/water/b/volume","association_volume",&[2, 3],0.0461035,"dimensionless"),
("association/carbon-dioxide/a/water/b/energy_over_k","association_energy_over_k",&[4, 3],862.8424,"kelvin"),
("association/carbon-dioxide/a/water/b/volume","association_volume",&[4, 3],0.0461035,"dimensionless"),
("association/carbon-dioxide/b/water/a/energy_over_k","association_energy_over_k",&[5, 2],862.8424,"kelvin"),
("association/carbon-dioxide/b/water/a/volume","association_volume",&[5, 2],0.0461035,"dimensionless"),
("wolbach-sandler","association_combining_rule",&[0, 3, 0, 1, 2, 3],0.0,"dimensionless"),
("wolbach-sandler","association_combining_rule",&[1, 2, 0, 1, 2, 3],0.0,"dimensionless"),
("no_cross_association/carbon-dioxide/monoethanolamine","no_cross_association",&[0, 1],0.0,"dimensionless"),
];
    for &(identity, field, index, magnitude, unit) in entries {
        d.entries.push(ParameterEntry {
            identity: identity.into(),
            field: field.into(),
            index: index.to_vec(),
            magnitude,
            unit: unit.into(),
        });
    }
    let m = model(&build_parameters(&d).unwrap());
    let mut a = inputs(&m, vec![0.4, 1., 7.929776437398854, 0., 0., 0., 0., 0., 0.]);
    a.specification.temperature = Intensive::Fixed(313.15);
    a.specification.pressure = Intensive::Fixed(3491.5333681323896);
    a.source_reference = Some(NeutralReference {
        solvent_index: Some(2),
        solute_molality_ratios: vec![1., 1., 0., 5., 2., 1., 1., 1., 1.],
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    });
    for (species, id) in a.species.iter_mut().zip(d.component_ids) {
        species.id = id;
    }
    a.reactions.push(ReactionSpec {
        name: "R1".into(),
        stoichiometry: vec![0.0, 0.0, -2.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0],
        law: polynomial(&ReactionLogPolynomial {
            a: 3.7290977365566675,
            b: -13445.9,
            c: -22.4773,
            d: 0.0,
            reference_temperature: 313.15,
            standard_state_id: "aqueous-mole-fraction-infinite-dilution-water-v1".into(),
            temperature_max: 498.15,
            temperature_min: 273.15,
            ..Default::default()
        }),
        reference: Some(ReactionReference {
            reference_pressure_pa: None,
            source_basis: RawMoleFractionInfiniteDilution,
        }),
    });
    a.reactions.push(ReactionSpec {
        name: "R2".into(),
        stoichiometry: vec![-1.0, 0.0, -2.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0],
        law: polynomial(&ReactionLogPolynomial {
            a: 20.959245323180852,
            b: -11105.640030520277,
            c: -36.7816,
            d: 0.0,
            reference_temperature: 313.15,
            standard_state_id: "aqueous-molality-infinite-dilution-water-v1".into(),
            temperature_max: 393.15,
            temperature_min: 293.15,
            ..Default::default()
        }),
        reference: Some(ReactionReference {
            reference_pressure_pa: None,
            source_basis: CommonMolalityInfiniteDilution,
        }),
    });
    a.reactions.push(ReactionSpec {
        name: "R3".into(),
        stoichiometry: vec![0.0, 0.0, -1.0, 0.0, 0.0, -1.0, 1.0, 1.0, 0.0],
        law: polynomial(&ReactionLogPolynomial {
            a: 12.145792981306897,
            b: -12431.7,
            c: -35.4819,
            d: 0.0,
            reference_temperature: 313.15,
            standard_state_id: "aqueous-mole-fraction-infinite-dilution-water-v1".into(),
            temperature_max: 498.15,
            temperature_min: 273.15,
            ..Default::default()
        }),
        reference: Some(ReactionReference {
            reference_pressure_pa: None,
            source_basis: RawMoleFractionInfiniteDilution,
        }),
    });
    a.reactions.push(ReactionSpec {
        name: "R4".into(),
        stoichiometry: vec![0.0, 1.0, -1.0, 0.0, -1.0, 1.0, 0.0, 0.0, 0.0],
        law: polynomial(&ReactionLogPolynomial {
            a: 2.151,
            b: -1545.3,
            c: 0.0,
            d: 0.0,
            reference_temperature: 313.15,
            standard_state_id: "aqueous-molality-infinite-dilution-water-v1".into(),
            temperature_max: 393.15,
            temperature_min: 293.15,
            ..Default::default()
        }),
        reference: Some(ReactionReference {
            reference_pressure_pa: Some(100000.0),
            source_basis: CommonMolalityInfiniteDilution,
        }),
    });
    a.reactions.push(ReactionSpec {
        name: "R5".into(),
        stoichiometry: vec![0.0, 1.0, -1.0, -1.0, 0.0, 0.0, 0.0, 1.0, 0.0],
        law: polynomial(&ReactionLogPolynomial {
            a: 2.3424545466714632,
            b: -6994.424474742253,
            c: 0.0,
            d: -0.0009848156442735533,
            reference_temperature: 313.15,
            standard_state_id: "aqueous-molality-infinite-dilution-water-v1".into(),
            temperature_max: 393.15,
            temperature_min: 293.15,
            ..Default::default()
        }),
        reference: Some(ReactionReference {
            reference_pressure_pa: Some(100000.0),
            source_basis: CommonMolalityInfiniteDilution,
        }),
    });
    let mut l = phase(Liquid, Free, &(0..a.species.len()).collect::<Vec<_>>());
    l.name = "L".into();
    let rest = vec![phase(Vapor, Free, &[0, 1, 2])];
    (
        m,
        DeclaredProblem::new(DeclaredTopology::new(l, rest).unwrap(), a).unwrap(),
    )
}
// Native fixture mdea-endpoint-a-cap
fn mdea() -> (HelmholtzModel, DeclaredProblem) {
    let mut d = ParameterDocument {
        component_ids: vec![
            "carbon-dioxide",
            "water",
            "bicarbonate-anion",
            "carbonate-anion",
            "hydronium-cation",
            "hydroxide-anion",
            "methyldiethanolamine",
            "protonated-methyldiethanolamine",
        ]
        .into_iter()
        .map(String::from)
        .collect(),
        site_component: vec![6, 6, 7, 7, 1, 1, 0, 0],
        site_multiplicity: vec![2, 2, 2, 2, 1, 1, 1, 1],
        base_choice: "pc-saft".into(),
        association_choice: "general-site".into(),
        electrolyte_choice: "born".into(),
        ionic_dispersion_choice: "exclude-same-sign-ion-pairs".into(),
        permittivity_choice: "solvent-density-temperature".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    #[rustfmt::skip]
let entries:&[(&str,&str,&[usize],f64,&str)]=&[
("component/carbon-dioxide/molar_mass","molar_mass",&[0],0.04401,"kilogram / mole"),
("component/carbon-dioxide/charge_number","charge_number",&[0],0.0,"elementary-charge"),
("component/carbon-dioxide/dispersion_energy_over_k","dispersion_energy_over_k",&[0],169.21,"kelvin"),
("component/carbon-dioxide/segment_count","segment_count",&[0],2.0729,"dimensionless"),
("component/carbon-dioxide/segment_diameter","sigma_constant",&[0],2.7852,"angstrom"),
("component/carbon-dioxide/solvation_factor","solvation_factor",&[0],1.0,"dimensionless"),
("component/carbon-dioxide/dielectric_volume","dielectric_volume",&[0],1e-08,"liter / mole"),
("component/carbon-dioxide/dielectric_temperature","dielectric_temperature",&[0],1403.0,"kelvin"),
("component/water/molar_mass","molar_mass",&[1],0.01801528,"kilogram / mole"),
("component/water/charge_number","charge_number",&[1],0.0,"elementary-charge"),
("component/water/dispersion_energy_over_k","dispersion_energy_over_k",&[1],432.3788130932931,"kelvin"),
("component/water/segment_count","segment_count",&[1],1.252753837934407,"dimensionless"),
("component/water/solvation_factor","solvation_factor",&[1],1.5,"dimensionless"),
("component/water/dielectric_volume","dielectric_volume",&[1],0.3777,"liter / mole"),
("component/water/dielectric_temperature","dielectric_temperature",&[1],1403.0,"kelvin"),
("component/bicarbonate-anion/molar_mass","molar_mass",&[2],0.0610168,"kilogram / mole"),
("component/bicarbonate-anion/charge_number","charge_number",&[2],-1.0,"elementary-charge"),
("component/bicarbonate-anion/born_diameter","born_diameter",&[2],3.0,"angstrom"),
("component/bicarbonate-anion/debye_huckel_diameter","debye_huckel_diameter",&[2],2.9296,"angstrom"),
("component/bicarbonate-anion/dispersion_energy_over_k","dispersion_energy_over_k",&[2],70.0,"kelvin"),
("component/bicarbonate-anion/packing_diameter","packing_diameter",&[2],2.5780480000000003,"angstrom"),
("component/bicarbonate-anion/segment_count","segment_count",&[2],1.0,"dimensionless"),
("component/bicarbonate-anion/segment_diameter","sigma_constant",&[2],2.9296,"angstrom"),
("component/bicarbonate-anion/solvation_factor","solvation_factor",&[2],1.0,"dimensionless"),
("component/carbonate-anion/molar_mass","molar_mass",&[3],0.06001,"kilogram / mole"),
("component/carbonate-anion/charge_number","charge_number",&[3],-2.0,"elementary-charge"),
("component/carbonate-anion/born_diameter","born_diameter",&[3],3.0,"angstrom"),
("component/carbonate-anion/debye_huckel_diameter","debye_huckel_diameter",&[3],2.4422,"angstrom"),
("component/carbonate-anion/dispersion_energy_over_k","dispersion_energy_over_k",&[3],249.26,"kelvin"),
("component/carbonate-anion/packing_diameter","packing_diameter",&[3],2.149136,"angstrom"),
("component/carbonate-anion/segment_count","segment_count",&[3],1.0,"dimensionless"),
("component/carbonate-anion/segment_diameter","sigma_constant",&[3],2.4422,"angstrom"),
("component/carbonate-anion/solvation_factor","solvation_factor",&[3],1.0,"dimensionless"),
("component/hydronium-cation/molar_mass","molar_mass",&[4],0.01902,"kilogram / mole"),
("component/hydronium-cation/charge_number","charge_number",&[4],1.0,"elementary-charge"),
("component/hydronium-cation/born_diameter","born_diameter",&[4],1.218,"angstrom"),
("component/hydronium-cation/debye_huckel_diameter","debye_huckel_diameter",&[4],3.4654,"angstrom"),
("component/hydronium-cation/dispersion_energy_over_k","dispersion_energy_over_k",&[4],500.0,"kelvin"),
("component/hydronium-cation/packing_diameter","packing_diameter",&[4],3.049552,"angstrom"),
("component/hydronium-cation/segment_count","segment_count",&[4],1.0,"dimensionless"),
("component/hydronium-cation/segment_diameter","sigma_constant",&[4],3.4654,"angstrom"),
("component/hydronium-cation/solvation_factor","solvation_factor",&[4],1.0,"dimensionless"),
("component/hydroxide-anion/molar_mass","molar_mass",&[5],0.01701,"kilogram / mole"),
("component/hydroxide-anion/charge_number","charge_number",&[5],-1.0,"elementary-charge"),
("component/hydroxide-anion/born_diameter","born_diameter",&[5],3.08107689400404,"angstrom"),
("component/hydroxide-anion/debye_huckel_diameter","debye_huckel_diameter",&[5],2.0177,"angstrom"),
("component/hydroxide-anion/dispersion_energy_over_k","dispersion_energy_over_k",&[5],650.0,"kelvin"),
("component/hydroxide-anion/packing_diameter","packing_diameter",&[5],1.775576,"angstrom"),
("component/hydroxide-anion/segment_count","segment_count",&[5],1.0,"dimensionless"),
("component/hydroxide-anion/segment_diameter","sigma_constant",&[5],2.0177,"angstrom"),
("component/hydroxide-anion/solvation_factor","solvation_factor",&[5],1.0,"dimensionless"),
("component/methyldiethanolamine/molar_mass","molar_mass",&[6],0.1191622,"kilogram / mole"),
("component/methyldiethanolamine/charge_number","charge_number",&[6],0.0,"elementary-charge"),
("component/methyldiethanolamine/segment_count","segment_count",&[6],3.675,"dimensionless"),
("component/methyldiethanolamine/segment_diameter","sigma_constant",&[6],3.563,"angstrom"),
("component/methyldiethanolamine/dispersion_energy_over_k","dispersion_energy_over_k",&[6],228.711,"kelvin"),
("component/methyldiethanolamine/solvation_factor","solvation_factor",&[6],1.0,"dimensionless"),
("component/methyldiethanolamine/dielectric_volume","dielectric_volume",&[6],0.8630669728921845,"liter / mole"),
("component/methyldiethanolamine/dielectric_temperature","dielectric_temperature",&[6],1121.7734731422595,"kelvin"),
("component/protonated-methyldiethanolamine/molar_mass","molar_mass",&[7],0.12017014,"kilogram / mole"),
("component/protonated-methyldiethanolamine/charge_number","charge_number",&[7],1.0,"elementary-charge"),
("component/protonated-methyldiethanolamine/charged_molecule_ion","charged_molecule_ion",&[7],1.0,"dimensionless"),
("component/protonated-methyldiethanolamine/segment_count","segment_count",&[7],3.675,"dimensionless"),
("component/protonated-methyldiethanolamine/segment_diameter","sigma_constant",&[7],3.5959113120691675,"angstrom"),
("component/protonated-methyldiethanolamine/dispersion_energy_over_k","dispersion_energy_over_k",&[7],243.52151216647658,"kelvin"),
("component/protonated-methyldiethanolamine/solvation_factor","solvation_factor",&[7],1.0,"dimensionless"),
("component/protonated-methyldiethanolamine/debye_huckel_diameter","debye_huckel_diameter",&[7],3.5959113120691675,"angstrom"),
("component/protonated-methyldiethanolamine/born_diameter","born_diameter",&[7],3.5959113120691675,"angstrom"),
("component/water/segment_diameter/constant-plus-sum-of-exponentials/constant","sigma_constant",&[1],2.780432614942962,"angstrom"),
("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/amplitude","sigma_term_amplitude",&[0, 1],10.11,"angstrom"),
("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/exponent_coefficient","sigma_term_exponent",&[0, 1],-0.01775,"1 / kelvin"),
("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/amplitude","sigma_term_amplitude",&[1, 1],-1.417,"angstrom"),
("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/exponent_coefficient","sigma_term_exponent",&[1, 1],-0.01146,"1 / kelvin"),
("pair/bicarbonate-anion/hydronium-cation/k_ij","k_ij",&[2, 4],0.0,"dimensionless"),
("pair/bicarbonate-anion/carbon-dioxide/k_ij","k_ij",&[2, 0],0.0,"dimensionless"),
("pair/carbon-dioxide/carbonate-anion/k_ij","k_ij",&[0, 3],0.0,"dimensionless"),
("pair/carbon-dioxide/hydronium-cation/k_ij","k_ij",&[0, 4],0.0,"dimensionless"),
("pair/carbon-dioxide/hydroxide-anion/k_ij","k_ij",&[0, 5],0.0,"dimensionless"),
("pair/carbon-dioxide/water/k_ij","k_ij",&[0, 1],-0.046416901120577676,"dimensionless"),
("pair/carbon-dioxide/water/k_ij/reciprocal_temperature_slope","k_ij_reciprocal_temperature_slope",&[0, 1],-35.66505220645838,"kelvin"),
("pair/carbon-dioxide/water/k_ij/reciprocal_temperature_slope/reference_temperature","k_ij_reference_temperature",&[0, 1],313.15,"kelvin"),
("pair/carbonate-anion/hydronium-cation/k_ij","k_ij",&[3, 4],0.0,"dimensionless"),
("pair/hydronium-cation/hydroxide-anion/k_ij","k_ij",&[4, 5],0.0,"dimensionless"),
("pair/bicarbonate-anion/water/k_ij","k_ij_temperature_law",&[0, 2, 1],313.15,"kelvin"),
("pair/bicarbonate-anion/water/k_ij/a0","temperature_law_coefficient",&[0, 0],0.1706931974036258,"dimensionless"),
("pair/bicarbonate-anion/water/k_ij/a1","temperature_law_coefficient",&[0, 1],0.0039311876328716865,"1 / kelvin"),
("pair/carbonate-anion/water/k_ij","k_ij_temperature_law",&[1, 3, 1],313.15,"kelvin"),
("pair/carbonate-anion/water/k_ij/a0","temperature_law_coefficient",&[1, 0],-0.9705531093245405,"dimensionless"),
("pair/carbonate-anion/water/k_ij/a1","temperature_law_coefficient",&[1, 1],0.0019631260450306285,"1 / kelvin"),
("pair/hydronium-cation/water/k_ij","k_ij",&[4, 1],0.25,"dimensionless"),
("pair/hydroxide-anion/water/k_ij","k_ij",&[5, 1],-0.25,"dimensionless"),
("pair/carbon-dioxide/methyldiethanolamine/k_ij","k_ij",&[0, 6],0.0,"dimensionless"),
("pair/carbon-dioxide/protonated-methyldiethanolamine/k_ij","k_ij",&[0, 7],0.3784408781206014,"dimensionless"),
("pair/mdea-water/k_ij","k_ij_temperature_law",&[2, 1, 6],423.0,"kelvin"),
("pair/mdea-water/k_ij/a0","temperature_law_coefficient",&[2, 0],-0.06711345443725586,"dimensionless"),
("pair/mdea-water/k_ij/a1","temperature_law_coefficient",&[2, 1],0.0011694693134037676,"1 / kelvin"),
("pair/water/protonated-methyldiethanolamine/k_ij","k_ij",&[1, 7],-0.2518751165455549,"dimensionless"),
("pair/water/protonated-methyldiethanolamine/k_ij/reciprocal_temperature_slope","k_ij_reciprocal_temperature_slope",&[1, 7],-31.02545057904153,"kelvin"),
("pair/water/protonated-methyldiethanolamine/k_ij/reciprocal_temperature_slope/reference_temperature","k_ij_reference_temperature",&[1, 7],313.15,"kelvin"),
("pair/bicarbonate-anion/methyldiethanolamine/k_ij","k_ij",&[2, 6],0.0,"dimensionless"),
("pair/bicarbonate-anion/protonated-methyldiethanolamine/k_ij","k_ij",&[2, 7],-0.03126710546865702,"dimensionless"),
("pair/carbonate-anion/methyldiethanolamine/k_ij","k_ij",&[3, 6],0.0,"dimensionless"),
("pair/carbonate-anion/protonated-methyldiethanolamine/k_ij","k_ij",&[3, 7],0.0,"dimensionless"),
("pair/hydronium-cation/methyldiethanolamine/k_ij","k_ij",&[4, 6],0.0,"dimensionless"),
("pair/hydroxide-anion/methyldiethanolamine/k_ij","k_ij",&[5, 6],0.0,"dimensionless"),
("pair/hydroxide-anion/protonated-methyldiethanolamine/k_ij","k_ij",&[5, 7],0.0,"dimensionless"),
("pair/methyldiethanolamine/protonated-methyldiethanolamine/k_ij","k_ij",&[6, 7],0.0,"dimensionless"),
("model/electrolyte/c_shell","born_c_shell",&[],1.0,"dimensionless"),
("model/electrolyte/c_dielectric","born_c_dielectric",&[],1.0,"dimensionless"),
("model/relative_permittivity/ionic_region_relative_permittivity","ionic_region_relative_permittivity",&[],8.0,"dimensionless"),
("association/methyldiethanolamine/energy_over_k","association_energy_over_k",&[0, 1],2046.624,"kelvin"),
("association/methyldiethanolamine/volume","association_volume",&[0, 1],0.11800686,"dimensionless"),
("wolbach-sandler","association_combining_rule",&[4, 1, 4, 5, 0, 1],0.0,"dimensionless"),
("wolbach-sandler","association_combining_rule",&[0, 5, 4, 5, 0, 1],0.0,"dimensionless"),
("association/protonated-methyldiethanolamine/energy_over_k","association_energy_over_k",&[2, 3],0.0,"kelvin"),
("association/protonated-methyldiethanolamine/volume","association_volume",&[2, 3],0.11800686,"dimensionless"),
("wolbach-sandler","association_combining_rule",&[2, 5, 2, 3, 4, 5],0.0,"dimensionless"),
("wolbach-sandler","association_combining_rule",&[4, 3, 2, 3, 4, 5],0.0,"dimensionless"),
("wolbach-sandler","association_combining_rule",&[2, 1, 2, 3, 0, 1],0.0,"dimensionless"),
("wolbach-sandler","association_combining_rule",&[0, 3, 2, 3, 0, 1],0.0,"dimensionless"),
("association/water/a/water/b/energy_over_k","association_energy_over_k",&[4, 5],1756.6497964508999,"kelvin"),
("association/water/a/water/b/volume","association_volume",&[4, 5],0.0376197279502706,"dimensionless"),
("association/carbon-dioxide/a/water/b/energy_over_k","association_energy_over_k",&[6, 5],878.3248982254499,"kelvin"),
("association/carbon-dioxide/a/water/b/volume","association_volume",&[6, 5],0.0376197279502706,"dimensionless"),
("association/carbon-dioxide/b/water/a/energy_over_k","association_energy_over_k",&[7, 4],878.3248982254499,"kelvin"),
("association/carbon-dioxide/b/water/a/volume","association_volume",&[7, 4],0.0376197279502706,"dimensionless"),
("no_cross_association/methyldiethanolamine/carbon-dioxide","no_cross_association",&[6, 0],0.0,"dimensionless"),
("no_cross_association/protonated-methyldiethanolamine/carbon-dioxide","no_cross_association",&[7, 0],0.0,"dimensionless"),
];
    for &(identity, field, index, magnitude, unit) in entries {
        d.entries.push(ParameterEntry {
            identity: identity.into(),
            field: field.into(),
            index: index.to_vec(),
            magnitude,
            unit: unit.into(),
        });
    }
    let m = active(&build_parameters(&d).unwrap(), &[], Some(mdea_thermal()));
    let mut a = inputs(
        &m,
        vec![0.9112803667763014, 9.9217608607804, 0., 0., 0., 0., 1., 0.],
    );
    a.specification.temperature = Intensive::Fixed(333.15);
    a.specification.pressure = Intensive::Fixed(1121000.);
    a.source_reference = Some(NeutralReference {
        solvent_index: Some(1),
        solute_molality_ratios: vec![0.125, 0., 0.125, 0.03125, 0.125, 0.0625, 0.125, 0.125],
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    });
    for (species, id) in a.species.iter_mut().zip(d.component_ids) {
        species.id = id;
    }
    a.reactions.push(ReactionSpec {
        name: "R1".into(),
        stoichiometry: vec![0.0, -2.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0],
        law: polynomial(&ReactionLogPolynomial {
            a: 3.7290977365566675,
            b: -13445.9,
            c: -22.4773,
            d: 0.0,
            reference_temperature: 313.15,
            temperature_min: 288.71,
            temperature_max: 422.04,
            standard_state_id: "aqueous-mole-fraction-infinite-dilution-water-v1".into(),
            ..Default::default()
        }),
        reference: Some(ReactionReference {
            reference_pressure_pa: Some(100000.0),
            source_basis: RawMoleFractionInfiniteDilution,
        }),
    });
    a.reactions.push(ReactionSpec {
        name: "R2".into(),
        stoichiometry: vec![-1.0, -2.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0],
        law: polynomial(&ReactionLogPolynomial {
            a: 24.109329984336796,
            b: -12092.1,
            c: -36.7816,
            d: 0.0,
            reference_temperature: 313.15,
            temperature_min: 288.71,
            temperature_max: 422.04,
            standard_state_id: "aqueous-molality-infinite-dilution-water-v1".into(),
            ..Default::default()
        }),
        reference: Some(ReactionReference {
            reference_pressure_pa: Some(100000.0),
            source_basis: CommonMolalityInfiniteDilution,
        }),
    });
    a.reactions.push(ReactionSpec {
        name: "R3".into(),
        stoichiometry: vec![0.0, -1.0, -1.0, 1.0, 1.0, 0.0, 0.0, 0.0],
        law: polynomial(&ReactionLogPolynomial {
            a: 12.145792981306897,
            b: -12431.7,
            c: -35.4819,
            d: 0.0,
            reference_temperature: 313.15,
            temperature_min: 288.71,
            temperature_max: 422.04,
            standard_state_id: "aqueous-mole-fraction-infinite-dilution-water-v1".into(),
            ..Default::default()
        }),
        reference: Some(ReactionReference {
            reference_pressure_pa: Some(100000.0),
            source_basis: RawMoleFractionInfiniteDilution,
        }),
    });
    a.reactions.push(ReactionSpec {
        name: "MDEA-dissociation".into(),
        stoichiometry: vec![0.0, -1.0, 0.0, 0.0, 1.0, 0.0, 1.0, -1.0],
        law: polynomial(&ReactionLogPolynomial {
            a: -16.398914976729678,
            b: -819.7,
            c: 10.976,
            d: 0.0,
            reference_temperature: 313.15,
            temperature_min: 288.71,
            temperature_max: 422.04,
            standard_state_id: "aqueous-molality-infinite-dilution-water-v1".into(),
            ..Default::default()
        }),
        reference: Some(ReactionReference {
            reference_pressure_pa: Some(100000.0),
            source_basis: CommonMolalityInfiniteDilution,
        }),
    });
    let mut l = phase(Liquid, Free, &(0..a.species.len()).collect::<Vec<_>>());
    l.name = "L".into();
    let rest = vec![];
    (
        m,
        DeclaredProblem::new(DeclaredTopology::new(l, rest).unwrap(), a).unwrap(),
    )
}
fn requirement(p: DeclaredProblem) -> Observation {
    Observation {
        kind: K::Stability,
        problem: Some(p),
        ..Default::default()
    }
}
fn water_row() -> Observation {
    stability(&water(), 0.1).observations.remove(1)
}
fn flash(m: &HelmholtzModel) -> Observation {
    solved(K::PhaseDensity, &liquid(m, vec![0.5; 2], 300., 1e5), 0, &[])
}
fn supplied(m: &HelmholtzModel, r: &Observation, trials: &[PhaseSpec]) -> Prediction {
    let bank =
        eq::prepare_supplied_trials(&CompiledModel::Helmholtz(m.clone()), 293.15, trials).unwrap();
    predict_with(
        m,
        r,
        PredictOptions {
            supplied: Some(Arc::new(bank)),
            ..Default::default()
        },
        None,
        None,
    )
}
/// native.regression.held-species-observations
#[test]
fn check_held_species_observations() {
    let (m, p) = mea();
    let x = predict(&m, &solved(K::PhaseMoleFraction, &p, 0, &[1]));
    assert_eq!(x.status, PinnedSpecies, "{:.140}", x.message);
    assert!(x.value.is_none() && x.residual.is_none());
    let h = predict(&m, &solved(K::PartialPressure, &p, 0, &[2]));
    assert!(h.residual.is_some());
    value(h);
    let mut r = request();
    r.coordinates.coordinates.push(coordinate(
        F::Kij,
        &[2, 18],
        -0.02424240226792941,
        0.2,
        -1.,
        1.,
    ));
    r.observations.push(Observation {
        denominator_species: vec![1],
        ..solved(K::PhaseAmountRatio, &p, 0, &[2])
    });
    let mut e = ObservationEvaluator::new(m.parameters(), &r).unwrap();
    assert!(e.evaluate(&[0.], true).is_err());
    let f = e.failures.last().unwrap();
    assert_eq!(f.status, PinnedSpecies);
    assert!(f.central_value.is_none_or(|x| !x.is_finite()));
}
/// native.regression.equilibrium-optimizer-point
#[test]
fn check_equilibrium_optimizer_point() {
    let m = model(&ethane_pair());
    let row = solved(K::PhaseDensity, &vapor(&m, vec![0.5; 2], 300., 1e5), 0, &[]);
    let p = predict(&m, &row);
    let c = p.compiled.unwrap();
    let mut point = p.solved.unwrap().coordinates().to_vec();
    for zero in [0., -0.] {
        point[0] = zero;
        let s = c.coordinate_start(point.clone()).unwrap();
        let v = eq::try_solve_compiled(
            &mut PounceBackend,
            &c,
            Some(&s),
            &mut DriverLimits::default(),
        )
        .unwrap();
        assert!(v.success() && v.residual_norm() <= 1e-10);
    }
}
/// native.regression.equilibrium-refresh-model
#[test]
fn check_equilibrium_refresh_model() {
    let m = model(&water());
    let mut row = water_row();
    row.kind = K::PhaseDensity;
    let old = predict(&m, &row).compiled.unwrap();
    let next = edited(old.problem(), |a| a.policy.tolerances.row *= 2.);
    assert!(eq::refresh_problem(&old, &next).is_err());
    row.problem = Some(next.clone());
    let refreshed = predict_with(
        &m,
        &row,
        PredictOptions {
            prepared: Some(old.clone()),
            ..Default::default()
        },
        None,
        None,
    )
    .compiled
    .unwrap();
    let fresh = eq::compile_problem(&CompiledModel::Helmholtz(m), &next).unwrap();
    assert_ne!(
        old.problem().inputs().policy,
        fresh.problem().inputs().policy
    );
    assert_eq!(
        refreshed.problem().inputs().policy,
        fresh.problem().inputs().policy
    );
}
/// native.regression.supplied-trial-model
#[test]
fn check_supplied_trial_model() {
    let mut p = water();
    let m = model(&p);
    let row = water_row();
    let mut l = row.problem.as_ref().unwrap().topology().phases()[0].clone();
    l.packing_guess = Some(0.3);
    let bank = eq::prepare_supplied_trials(&CompiledModel::Helmholtz(m), 293.15, &[l]).unwrap();
    p.dispersion_energy_over_k[0] *= 1.02;
    let second = model(&p);
    let v = predict_with(
        &second,
        &row,
        PredictOptions {
            supplied: Some(Arc::new(bank)),
            ..Default::default()
        },
        None,
        None,
    );
    assert!(v.solved.unwrap().success());
    assert_eq!(v.status, InadmissibleTrial);
    assert!(v.message.contains("model"), "{}", v.message);
}
/// native.regression.equilibrium-result-model
#[test]
fn check_equilibrium_result_model() {
    let m = model(&water());
    let r = flash(&m);
    let mut v = predict(&m, &r);
    assert!(v.solved.as_ref().unwrap().state().is_some());
    project_prediction_with(&model(&water()), &r, &mut v, &Default::default());
    assert_eq!(v.status, CentralSolveUnavailable);
    assert!(v.value.is_none());
}
/// native.regression.equilibrium-estimate-admission
#[test]
fn check_equilibrium_estimate_admission() {
    let m = model(&water());
    let v = predict(&m, &flash(&m));
    let s = v.solved.unwrap();
    let q = s.qualified().unwrap();
    let mut estimate = eq::equilibrium_numerical_estimates(&q).unwrap();
    let expected = estimate.residual.clone();
    estimate.residual.clear();
    let fresh = eq::equilibrium_numerical_estimates(&q).unwrap();
    assert!(!fresh.residual.is_empty() && !fresh.wider_residual_available);
    assert_eq!(fresh.residual, expected);
    let mut limits = DriverLimits::default();
    limits.remaining.evaluations = 1;
    let bad = eq::try_solve_compiled(&mut PounceBackend, &v.compiled.unwrap(), None, &mut limits)
        .unwrap();
    assert!(bad.qualified().is_err());
}
/// native.regression.compiled-result-origin
#[test]
fn check_compiled_result_origin() {
    let first = model(&water());
    let second = model(&water());
    let r = flash(&first);
    let mut v = predict(&first, &r);
    let other = predict(&second, &r);
    let c = other.compiled.unwrap();
    assert!(v.solved.as_ref().unwrap().state().is_some());
    assert!(
        eq::try_solve_compiled(
            &mut PounceBackend,
            &c,
            Some(&v.solved.as_ref().unwrap().warm_start()),
            &mut Default::default()
        )
        .is_err()
    );
    v.compiled = Some(c);
    assert_eq!(
        differentiate_with(&first, &r, &v, &Default::default()).status,
        ActionUnavailable
    );
}
/// native.regression.stability-requirement
#[test]
fn check_stability_requirement() {
    let m = model(&water());
    let mut row = water_row();
    let initial = predict(&m, &row);
    let a = initial.stability.as_ref().expect(&initial.message);
    assert!(
        a.available
            && a.value.unwrap() < -a.uncertainty.unwrap()
            && !a.report.no_descent_in_trial_set
    );
    let result = initial.solved.as_ref().unwrap();
    assert!(result.residual_norm() <= 1e-10);
    let state = result.qualified().unwrap();
    let direct = eq::stability_measure(
        &mut PounceBackend,
        &state,
        &row.stability_options,
        &mut Default::default(),
    )
    .unwrap();
    assert_eq!(direct.report.trials.len(), a.report.trials.len());
    let keys = [
        "tpd_over_rt",
        "numerical_plane_value_error_over_rt",
        "plane_value_error_estimate_over_rt",
    ];
    for (u, v) in direct.report.trials.iter().zip(&a.report.trials) {
        assert_eq!(
            (&u.phase.support, u.phase.kind, &u.seed),
            (&v.phase.support, v.phase.kind, &v.seed)
        );
        for k in keys {
            assert_eq!(u.quantities[k].to_bits(), v.quantities[k].to_bits())
        }
    }
    let mut capped = row.clone();
    capped.stability_options.trial_budget = Some(1);
    let part = eq::stability_measure(
        &mut PounceBackend,
        &state,
        &capped.stability_options,
        &mut Default::default(),
    )
    .unwrap();
    assert!(!part.report.completed && part.report.trials.len() == 1);
    for k in keys {
        assert!(part.report.trials[0].quantities[k].is_finite())
    }
    let mut referenced = row.clone();
    referenced.pressure_reference = row.problem.clone();
    referenced.pressure_ratio = 2.;
    let center = predict(&m, &referenced);
    assert!(center.value.is_some());
    assert_eq!(
        center.solved.as_ref().unwrap().state().unwrap().pressure,
        2e5
    );
    let mut changed = referenced.clone();
    changed.pressure_ratio = 3.;
    let fresh = predict(&m, &changed);
    assert_ne!(fresh.value, center.value);
    assert!(fresh.value.is_some());
    assert_eq!(fresh.solved.unwrap().state().unwrap().pressure, 3e5);
    let mut wrong = referenced.clone();
    wrong.pressure_reference = Some(edited(row.problem.as_ref().unwrap(), |a| {
        a.specification.temperature = Intensive::Fixed(294.15)
    }));
    let mut density = row.clone();
    density.kind = K::PhaseDensity;
    for r in [&changed, &wrong, &density] {
        let mut p = center.clone();
        project_prediction_with(&m, r, &mut p, &Default::default());
        assert!(p.value.is_none() && p.status == CentralSolveUnavailable);
        assert_eq!(
            differentiate_with(&m, r, &center, &Default::default()).status,
            ActionUnavailable
        );
    }
    let mut p = center.clone();
    project_prediction_with(&m, &referenced, &mut p, &Default::default());
    assert_eq!(p.value, center.value);
    density.problem = Some(edited(row.problem.as_ref().unwrap(), |a| {
        a.specification.pressure = Intensive::Fixed(2e5)
    }));
    project_prediction_with(&m, &density, &mut p, &Default::default());
    assert_eq!(value(p), value(predict(&m, &density)));
    let mut refused = initial.clone();
    refused.solved = None;
    project_prediction_with(&m, &row, &mut refused, &Default::default());
    assert!(
        refused.status == CentralSolveUnavailable
            && refused.value.is_none()
            && refused.stability.is_none()
    );
    let l = row.problem.as_ref().unwrap().topology().phases()[0].clone();
    let mut trial = l.clone();
    trial.packing_guess = Some(
        m.packing_fraction_coefficient(293.15, &l.composition_guess)
            .unwrap()
            / state.state().phases[0].volume,
    );
    let both = supplied(&m, &row, &[trial.clone()]);
    assert_eq!(both.stability.unwrap().raw_minimum, a.raw_minimum);
    let b = both.supplied_stability.unwrap();
    assert!(
        both.supplied_available
            && b.trials.len() == 1
            && b.trials[0].evidence == "evaluated"
            && b.completed
            && !b.no_descent_in_trial_set
            && b.undecided().is_empty()
    );
    assert_eq!(b.descent(), Undecided);
    let eos = CompiledModel::Helmholtz(m.clone());
    let bank = eq::prepare_supplied_trials(&eos, 293.15, &[trial.clone()]).unwrap();
    let separate = eq::supplied_trial_measure(&state, &bank, &[]).unwrap().0;
    assert_eq!(b.trials[0].quantities, separate.trials[0].quantities);
    let mut uncertain = row.clone();
    uncertain.stability_options.standard_uncertainty_over_rt = vec![0.001; 2];
    let mut vapor = l.clone();
    vapor.kind = Vapor;
    let phases = [l.clone(), vapor];
    let rooted = supplied(&m, &uncertain, &phases);
    let b = rooted.supplied_stability.unwrap();
    let bank = eq::prepare_supplied_trials(&eos, 293.15, &phases).unwrap();
    let independent = eq::supplied_trial_measure(&state, &bank, &[0.001; 2])
        .unwrap()
        .0;
    assert!(rooted.supplied_available && b.supplied_minima().len() == 2);
    for (i, v) in b.trials.iter().enumerate() {
        let q = &v.quantities;
        assert_eq!(q, &independent.trials[i].quantities);
        assert!(q["standard_error_estimate_over_rt"] > 0.0019);
        assert_eq!(q["density_side"], [1., -1.][i]);
    }
    let mut w = phase(Liquid, Free, &[0]);
    w.composition_guess = vec![1., 0.];
    let mut alcohol = phase(Liquid, Free, &[1]);
    alcohol.composition_guess = vec![0., 1.];
    let mut inputs = row.problem.as_ref().unwrap().inputs().clone();
    inputs.feed.values = vec![1., 0.];
    let pure = requirement(
        DeclaredProblem::new(DeclaredTopology::new(w.clone(), vec![]).unwrap(), inputs).unwrap(),
    );
    let mixed = supplied(&m, &pure, &[alcohol, w.clone()]);
    let report = mixed.supplied_stability.unwrap();
    assert!(!mixed.supplied_available && report.completed && report.trials.len() == 2);
    assert_eq!(report.trials[0].evidence, "not_applicable");
    assert_eq!(report.trials[1].evidence, "evaluated");
    assert_eq!(
        report.trials[1].quantities,
        supplied(&m, &pure, &[w]).supplied_stability.unwrap().trials[0].quantities
    );
    capped.stability_options.trial_budget = Some(0);
    let incomplete = supplied(&m, &capped, &[trial]);
    assert!(
        incomplete.supplied_available
            && !incomplete.stability.unwrap().available
            && incomplete.value.is_none()
    );
    assert_eq!(
        incomplete.supplied_stability.unwrap().trials[0].quantities,
        separate.trials[0].quantities
    );
    let model = active(&water(), &[(PF::Kij, vec![1, 2])], None);
    let c = predict(&model, &row);
    assert_eq!(
        differentiate_with(&model, &row, &c, &Default::default()).status,
        Available
    );
    assert_eq!(
        differentiate_with(&model, &capped, &c, &Default::default()).status,
        ActionUnavailable
    );
    let mut l1 = l.clone();
    l1.composition_guess = vec![0.999, 0.001];
    let mut l2 = l;
    l2.name = "L2".into();
    l2.composition_guess = vec![0.3, 0.7];
    let mut tied = row.clone();
    tied.problem = Some(
        DeclaredProblem::new(
            DeclaredTopology::new(l1, vec![l2]).unwrap(),
            row.problem.as_ref().unwrap().inputs().clone(),
        )
        .unwrap(),
    );
    let tie = predict(&model, &tied);
    let t = tie.stability.as_ref().unwrap();
    assert!(
        t.available
            && !t.event.is_empty()
            && tie.value == Some(0.)
            && t.report.no_descent_in_trial_set
            && t.minima.len() >= 2
    );
    assert_eq!(t.report.descent(), NoWitness);
    let g = differentiate_with(&model, &tied, &tie, &Default::default());
    assert!(g.status == Available && g.value == [0.] && g.raw_minimum.is_empty());
    tied.pressure_reference = row.problem.clone();
    let primed = predict(&m, &tied);
    assert_eq!(primed.pressure_reference.unwrap().value, Some(1e5));
    tied.phase = 1;
    validate_declaration(&tied, &m).unwrap();
    assert!(validate(&tied, &m).is_err());
    row.stability_options.standard_uncertainty_over_rt = vec![1.; 2];
    let next = predict(&m, &row);
    assert!(
        next.stability
            .as_ref()
            .unwrap()
            .report
            .no_descent_in_trial_set
    );
    assert!(
        stability_transition(0, &[], &initial, &[], &next)
            .kind
            .contains("resolution")
    );
    assert_eq!(
        differentiate_with(&m, &row, &next, &Default::default()).status,
        Available
    );
}
#[test]
fn check_symmetric_stability_tie() {
    let mut p = ethane_pair();
    p.k_ij[1] = 0.6;
    p.k_ij[2] = 0.6;
    let m = active(&p, &[(PF::DispersionEnergyOverK, vec![0])], None);
    let mut r = requirement(liquid(&m, vec![0.5; 2], 350., 5e7));
    let trials = [phase(Liquid, Free, &[0]), phase(Liquid, Free, &[1])];
    r.stability_options.trials = Some(trials.to_vec());
    let ambiguous = predict(&m, &r);
    let group = ambiguous.stability.as_ref().expect(&ambiguous.message);
    assert!(
        ambiguous.value.is_none()
            && !group.available
            && group.report.descent() == ResolvedDescent
            && group.minima.len() == 2
    );
    assert_eq!(
        group.cause,
        "distinct stationary minima have overlapping value intervals"
    );
    let g = differentiate_with(&m, &r, &ambiguous, &Default::default());
    assert!(g.status != Available && g.value.is_empty());
    let gradients = trials.map(|trial| {
        r.stability_options.trials = Some(vec![trial]);
        let single = predict(&m, &r);
        let s = single.stability.as_ref().unwrap();
        assert!(single.value.unwrap() < 0. && s.report.descent() == ResolvedDescent);
        agree(
            single.value.unwrap(),
            group.raw_minimum.unwrap(),
            group.uncertainty.unwrap() + s.uncertainty.unwrap(),
            0.,
        );
        let g = differentiate_with(&m, &r, &single, &Default::default());
        assert!(g.status == Available && g.value.len() == 1);
        g.value[0]
    });
    assert!((gradients[0] - gradients[1]).abs() > 5e-6);
}
/// native.regression.mdea-stability-acceptance
#[test]
fn check_mdea_stability_acceptance() {
    use epcsaft_props::density::{DensityBranch, DensityRequest, density_root};
    let (m, cap) = mdea();
    let mut row = requirement(cap.clone());
    let ranked = predict(&m, &row);
    let a = ranked.stability.as_ref().expect(&ranked.message);
    assert!(
        a.available && ranked.value == Some(0.) && a.raw_minimum.is_some(),
        "{}",
        a.cause
    );
    let b = &a.report;
    assert!(
        b.completed && b.trials.len() == 14 && b.undecided().is_empty() && b.descent() == NoWitness
    );
    for t in &b.trials {
        let q = &t.quantities;
        if q.contains_key("tpd_over_rt") {
            assert!(
                q.contains_key("plane_value_error_estimate_over_rt")
                    && q.contains_key("numerical_plane_value_error_over_rt")
            );
        }
    }
    let comparison = edited(&cap, |a| {
        a.specification.temperature = Intensive::Fixed(293.15);
        a.specification.pressure = Intensive::Fixed(5e5);
        a.feed.values = vec![1.168, 26.458028962081073, 0., 0., 0., 0., 1., 0.];
    });
    row.problem = Some(comparison.clone());
    let witnessed = predict(&m, &row);
    let w = witnessed.stability.as_ref().unwrap();
    assert!(!w.available && w.report.descent() == ResolvedDescent);
    row.stability_options.trial_budget = Some(0);
    let undecided = predict(&m, &row);
    let u = undecided.stability.as_ref().unwrap();
    assert!(!u.available && u.report.descent() == Undecided);
    for pair in [[&witnessed, &undecided], [&undecided, &witnessed]] {
        let mut out = FitOutcome {
            candidate: FitCandidate::Usable,
            acceptance: FitAcceptance::Pass,
            ..Default::default()
        };
        for p in pair {
            reduce_stability_acceptance(&mut out, p)
        }
        assert_eq!(out.acceptance, FitAcceptance::Fail);
        assert_eq!(out.candidate, FitCandidate::Values);
    }
    let mut v = phase(Vapor, Free, &[0, 1, 6]);
    v.name = "V".into();
    v.composition_guess = vec![0.9, 0.1, 1e-5];
    row.stability_options.trial_budget = None;
    row.stability_options.trials = Some(vec![v]);
    row.scale = 2.;
    let y = value(predict(&m, &row));
    assert!(y < 0.);
    let mut r = request();
    r.thermochemistry = Some(mdea_thermal());
    r.observations = vec![row.clone()];
    r.weights = vec![1.];
    let mut eval = ObservationEvaluator::new(m.parameters(), &r).unwrap();
    let ev = eval.evaluate(&[], false).unwrap();
    agree(
        ev.stability_cost,
        0.5 * (y / 2.).powi(2),
        0.,
        4. * f64::EPSILON,
    );
    assert_eq!(ev.cost, ev.stability_cost);
    assert_eq!(ev.data_cost, 0.);
    row.problem = Some(edited(&comparison, |a| {
        a.specification.temperature = Intensive::Fixed(313.15);
        a.feed.values[0] = 1.041;
    }));
    row.scale = 1.;
    row.stability_options.trials = None;
    r.observations = vec![row];
    r.coordinates.coordinates.push(coordinate(
        F::DispersionEnergyOverK,
        &[7],
        243.52151216647658,
        10.,
        50.,
        950.,
    ));
    let e = columns(m.parameters(), &r, &[0.]);
    let a = e.centers[0].stability.as_ref().unwrap();
    assert!(a.coincident_supports && a.report.descent() == ResolvedDescent);
    for &j in &a.minima {
        let root = density_root(
            m.parameters(),
            &Default::default(),
            313.15,
            5e5,
            &a.report.trials[j].composition,
            DensityRequest {
                branch: DensityBranch::Vapor,
                ..Default::default()
            },
            &mut Default::default(),
        )
        .unwrap();
        assert!(
            root.stable_root_count == Some(1)
                && root.density_loop.negative_slope_density.is_none()
                && root.pressure_density_derivative > 0.
        );
    }
    agree(
        a.value.unwrap(),
        -0.4224570053173693,
        a.uncertainty.unwrap(),
        0.,
    );
    agree(
        e.optimizer_gradient[(0, 0)],
        -0.11273332916618692,
        a.uncertainty.unwrap(),
        0.,
    );
}
/// native.regression.nested-support-tangent-plane-action
#[test]
fn check_nested_support_tangent_plane_action() {
    let p = ethane_pair();
    let mut r = request();
    let mut c = coordinate(F::DispersionEnergyOverK, &[0], 191.42, 1., 150., 250.);
    c.targets
        .push(CoordinateTarget::new(F::DispersionEnergyOverK, vec![1]));
    r.coordinates.coordinates.push(c);
    let targets = [
        (PF::DispersionEnergyOverK, vec![0]),
        (PF::DispersionEnergyOverK, vec![1]),
    ];
    let m = active(&p, &targets, None);
    let l = liquid(&m, vec![1., 0.], 200., 2e5);
    let mut row = requirement(edited(&l, |a| {
        a.reactions.push(ReactionSpec {
            name: "A=B".into(),
            stoichiometry: vec![-1., 1.],
            law: ReactionLaw::EquilibriumConstant(1e-15),
            reference: None,
        })
    }));
    let trials = [phase(Vapor, Free, &[0, 1]), phase(Vapor, Free, &[0])];
    row.stability_options.trials = Some(trials.to_vec());
    r.observations.push(row.clone());
    let sample = |m: &HelmholtzModel, row: &Observation| {
        let v = predict(m, row);
        let measure = v.stability.as_ref().expect(&v.message);
        assert!(measure.available && v.value.is_some(), "{v:?}");
        for &i in &measure.minima {
            let t = &measure.report.trials[i];
            let q = &t.quantities;
            assert!(
                t.resolved_descent
                    && q["split_delta_g_over_rt"] + q["split_error_estimate_over_rt"] < 0.
            );
            assert_eq!(q["root_density_side"], -1.);
            assert!(q["normalization_residual"].abs() <= 1e-12 && t.composition[1] <= 1e-12);
            assert!(
                q["reconstructed_stationarity_residual"]
                    <= row.problem.as_ref().unwrap().inputs().policy.tolerances.row
            );
        }
        (v.value.unwrap(), measure.uncertainty.unwrap())
    };
    let gradient = |row: &Observation| {
        let g = differentiate(&m, row, &[]);
        assert_eq!(g.status, Available, "{g:?}");
        g.value.iter().sum::<f64>()
    };
    let (y, dy) = sample(&m, &row);
    let expected = gradient(&row);
    agree(expected, 0.0396268846633831, 5e-6, 0.);
    for trial in trials {
        let mut single = row.clone();
        single.stability_options.trials = Some(vec![trial]);
        let (v, u) = sample(&m, &single);
        agree(y, v, dy + u, 0.);
        agree(expected, gradient(&single), dy + u, 0.);
    }
    for h in [0.005, 0.0025, 0.00125] {
        let [a, b] = [h, -h].map(|u| {
            let mut shifted = p.clone();
            shifted.dispersion_energy_over_k.fill(191.42 + u);
            sample(&active(&shifted, &targets, None), &row).0
        });
        agree((a - b) / (2. * h), expected, 5e-6, 0.);
    }
    row.stability_options.trials.as_mut().unwrap().reverse();
    let (v, u) = sample(&m, &row);
    agree(y, v, dy + u, 0.);
    gradient(&row);
    let mut e = ObservationEvaluator::new(&p, &r).unwrap();
    e.evaluate(&[0.], false).unwrap();
    agree(
        e.evaluate(&[0.], true).unwrap().optimizer_gradient[(0, 0)],
        expected,
        dy,
        0.,
    );
    r.controls.maximum_iterations = 1;
    r.controls.maximum_elapsed_time_seconds = 15.;
    let result = fit(&p, &r, &[]).unwrap();
    assert!(result.initial_cost.is_finite() && result.jacobian_evaluations > 0);
    let mut c = rc("A=B", RC::A);
    c.origin = 1e-15f64.ln();
    c.scale = 1000.;
    c.lower = -40.;
    c.upper = -30.;
    r.coordinates.coordinates = vec![c];
    r.calibration_laws.insert(
        "A=B".into(),
        ReactionLogPolynomial {
            a: 1e-15f64.ln(),
            temperature_min: 150.,
            ..law()
        },
    );
    let mut e = ObservationEvaluator::new(&p, &r).unwrap();
    e.evaluate(&[0.], false).unwrap();
    assert!(e.evaluate(&[0.], true).is_err());
    let f = e.failures.last().unwrap();
    assert_eq!(f.status, ActionUnavailable);
    assert!(f.message.contains("reduced-value gap"));
}

#[test]
fn bubble_parent_density_sides() {
    let m = model(&neutral(2));
    let sample = |tol| {
        let p = edited(&bubble(&m, 215.), |a| {
            a.specification.temperature = Intensive::Free(Some(215.));
            a.specification.pressure = Intensive::Fixed(2.7e6);
            a.policy.tolerances.row = tol;
        });
        predict(&m, &requirement(p))
    };
    let loose = sample(1e-4);
    let tight = sample(1e-10);
    let vapor = &loose.solved.as_ref().unwrap().state().unwrap().phases[1];
    let defect = (vapor.composition.iter().sum::<f64>() - 1.).abs();
    assert!(defect > 1e-12);
    for key in ["density_side", "root_density_side"] {
        assert_eq!(
            loose.stability.as_ref().unwrap().report.present_phases[1][key],
            tight.stability.as_ref().unwrap().report.present_phases[1][key]
        );
    }
}
