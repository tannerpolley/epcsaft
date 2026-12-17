//! Shared native regression fixtures. Each integration crate uses a subset.
#![allow(dead_code, unused_imports)]
pub use epcsaft_core::{
    Parameters,
    numerical_policy::{SolverOption, SolverOptions},
};
pub use epcsaft_eq::declared::{
    AmountKind::{self, Free, Pinned},
    DeclaredInputs, DeclaredProblem, DeclaredTopology, EquilibriumPolicy, Feed, FeedKind,
    Intensive, ModelKind,
    PhaseKind::{self, Liquid, Vapor},
    PhaseSpec, ReactionLaw, ReactionSpec, Species, Specification, Tolerances,
};
pub use epcsaft_fit::{
    api::{FitControls, NativeFitRequest as Request, NativeFitResult as Output},
    coordinates::{
        Coordinate, CoordinateSet, CoordinateTarget, ParameterFamily as F, ReactionCoefficient,
        ReactionCoordinate, ReactionLogPolynomial,
    },
    fit::fit,
    observations::{Observation, ObservationKind as K, ResidualForm, predict},
};
pub use epcsaft_props::{
    HelmholtzModel,
    density::DensityBranch,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
#[track_caller]
pub fn agree(a: f64, b: f64, abs: f64, rel: f64) {
    assert!(
        a.is_finite() && b.is_finite() && (a - b).abs() <= abs.max(rel * a.abs().max(b.abs())),
        "{a:.16e} vs {b:.16e}, abs {abs} rel {rel}"
    )
}
pub fn controls() -> FitControls<SolverOptions> {
    FitControls {
        maximum_iterations: 100,
        maximum_elapsed_time_seconds: 600.,
        workers: 1,
        ..Default::default()
    }
}
pub fn coordinate(
    f: F,
    indices: &[usize],
    origin: f64,
    scale: f64,
    lower: f64,
    upper: f64,
) -> Coordinate {
    Coordinate {
        targets: vec![CoordinateTarget::new(f, indices.to_vec())],
        origin,
        scale,
        lower,
        upper,
        reaction: None,
    }
}
pub fn request(coordinates: Vec<Coordinate>, observations: Vec<Observation>) -> Request {
    Request {
        coordinates: CoordinateSet {
            coordinates,
            dense: None,
        },
        observations,
        controls: controls(),
        ..Default::default()
    }
}
pub fn law(t: &[f64], y: &[f64]) -> Request {
    assert_eq!(t.len(), y.len());
    let name = "reaction_a".to_string();
    let source = ReactionLogPolynomial {
        reference_temperature: 300.,
        temperature_min: 250.,
        temperature_max: 450.,
        standard_state_id: "source".into(),
        ..Default::default()
    };
    let rows = t
        .iter()
        .zip(y)
        .map(|(&temperature, &observed)| Observation {
            kind: K::LogEquilibriumConstant,
            temperature,
            reaction: name.clone(),
            observed,
            reactions: ["reaction_a", "reaction_b"]
                .into_iter()
                .enumerate()
                .map(|(i, s)| ReactionSpec {
                    name: s.into(),
                    stoichiometry: if i == 0 {
                        vec![-1., 1., 0.]
                    } else {
                        vec![0., -1., 1.]
                    },
                    law: ReactionLaw::EquilibriumConstant(1.),
                    reference: None,
                })
                .collect(),
            ..Default::default()
        })
        .collect();
    let mut r = request(
        vec![Coordinate {
            lower: -1.,
            upper: 1.,
            reaction: Some(ReactionCoordinate {
                name: name.clone(),
                ..Default::default()
            }),
            ..Default::default()
        }],
        rows,
    );
    r.calibration_laws.insert(name, source);
    for (key, v) in [
        (SolverOption::Function, 1e-16),
        (SolverOption::Gradient, 1e-14),
    ] {
        r.controls.solver_options.set(key, v).unwrap();
    }
    r
}
pub const NEUTRAL: [[f64; 4]; 3] = [
    [1., 3.7039, 150.03, 16.043],
    [1.6069, 3.5206, 191.42, 30.07],
    [2.002, 3.6184, 208.11, 44.097],
];
pub fn neutral(rows: &[[f64; 4]]) -> Parameters {
    build_parameters(&document(rows)).unwrap()
}
pub fn document(rows: &[[f64; 4]]) -> ParameterDocument {
    let n = rows.len();
    let mut d = ParameterDocument {
        component_ids: (0..n).map(|i| format!("s{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        ..Default::default()
    };
    for (i, &[m, s, e, mass]) in rows.iter().enumerate() {
        let mut add = |field: &str, magnitude: f64, unit: &str| {
            d.entries.push(ParameterEntry {
                field: field.into(),
                identity: format!("{field}/{i}"),
                index: vec![i],
                magnitude,
                unit: unit.into(),
            })
        };

        add("charge_number", 0., "elementary-charge");
        add("segment_count", m, "dimensionless");
        add("sigma_constant", s, "angstrom");
        add("dispersion_energy_over_k", e, "kelvin");
        add("molar_mass", mass, "gram / mole");
        for j in 0..i {
            d.entries.push(ParameterEntry {
                field: "k_ij".into(),
                index: vec![i, j],
                identity: format!("k{i},{j}"),
                magnitude: 0.,
                unit: "dimensionless".into(),
            });
        }
    }
    d
}
pub fn phase(kind: PhaseKind, amount: AmountKind, support: &[usize]) -> PhaseSpec {
    PhaseSpec {
        name: format!("{kind:?}"),
        kind,
        amount,
        support: support.to_vec(),
        composition_guess: vec![],
        packing_guess: None,
    }
}
pub fn vle(n: usize, amount: AmountKind) -> DeclaredTopology {
    let s = (0..n).collect::<Vec<_>>();
    DeclaredTopology::new(phase(Liquid, Free, &s), vec![phase(Vapor, amount, &s)]).unwrap()
}
pub fn inputs(m: &HelmholtzModel, values: Vec<f64>) -> DeclaredInputs {
    let f = &m.parameters().fixed;
    DeclaredInputs {
        model: ModelKind::Helmholtz,
        species: f
            .charge_number
            .iter()
            .enumerate()
            .map(|(i, &charge)| Species {
                id: format!("s{i}"),
                charge,
                molar_mass_kg_per_mol: f.molar_mass_kg_per_mol.get(i).copied().filter(|v| *v > 0.),
            })
            .collect(),
        specification: Specification {
            temperature: Intensive::Fixed(280.),
            pressure: Intensive::Fixed(5e6),
            targets: vec![],
        },
        feed: Feed {
            kind: FeedKind::Amounts,
            values,
            solvent: vec![],
            solvent_mass_kg: 1.,
        },
        prescribed_liquid_composition: None,
        reactions: vec![],
        standard_gibbs_j_per_mol: vec![],
        source_reference: None,
        solids: vec![],
        loading: None,
        policy: EquilibriumPolicy {
            tolerances: Tolerances {
                composition_sum: 1e-12,
                reaction_charge: f64::EPSILON.sqrt(),
                row: 1e-10,
            },
            packing_floor: f64::MIN_POSITIVE,
            packing_ceiling: 0.74,
            phase_disappearance_amount: 1e-8,
        },
        limits: Default::default(),
    }
}
pub fn model(p: &Parameters) -> HelmholtzModel {
    HelmholtzModel::new(p.clone(), vec![]).unwrap()
}
pub fn problem(
    p: &Parameters,
    t: f64,
    pressure: Intensive,
    x: &[f64],
    kind: Option<PhaseKind>,
) -> DeclaredProblem {
    let mut a = inputs(&model(p), x.to_vec());
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = pressure;
    let top = if let Some(k) = kind {
        let mut ph = phase(k, Free, &(0..x.len()).collect::<Vec<_>>());
        ph.composition_guess = x.to_vec();
        DeclaredTopology::new(ph, vec![]).unwrap()
    } else {
        vle(x.len(), Pinned(0.))
    };
    DeclaredProblem::new(top, a).unwrap()
}
pub fn saturation(p: &Parameters, t: f64, guess: f64) -> DeclaredProblem {
    problem(p, t, Intensive::Free(Some(guess)), &[1.], None)
}
pub fn solved(kind: K, problem: DeclaredProblem) -> Observation {
    Observation {
        kind,
        problem: Some(problem),
        form: ResidualForm::LogRatio,
        observed: 1.,
        ..Default::default()
    }
}
pub fn density(
    temperature: f64,
    pressure: f64,
    x: &[f64],
    branch: DensityBranch,
    mass_basis: bool,
) -> Observation {
    Observation {
        kind: K::Density,
        temperature,
        pressure,
        composition: x.to_vec(),
        branch,
        mass_basis,
        observed: 1.,
        form: ResidualForm::LogRatio,
        ..Default::default()
    }
}
fn entry(
    identity: &str,
    field: &str,
    index: &[usize],
    magnitude: f64,
    unit: &str,
) -> ParameterEntry {
    ParameterEntry {
        identity: identity.into(),
        field: field.into(),
        index: index.to_vec(),
        magnitude,
        unit: unit.into(),
    }
}
// Native packet from water_isobutanol.hpp
#[rustfmt::skip]
pub fn water_isobutanol()->Parameters{build_parameters(&ParameterDocument{
component_ids:vec!["water".into(), "isobutanol".into()],
site_component:vec![1, 1, 0, 0],
site_multiplicity:vec![1, 1, 1, 1],
base_choice:"pc-saft".into(),
association_choice:"general-site".into(),
electrolyte_choice:"born".into(),
ionic_dispersion_choice:"exclude-same-sign-ion-pairs".into(),
permittivity_choice:"ion-fraction-suppression".into(),
polar_choice:"none".into(),
entries:vec![
entry("component/water/molar_mass","molar_mass",&[0],18.01528,"gram / mole"),
entry("component/water/charge_number","charge_number",&[0],0.0,"elementary-charge"),
entry("component/water/dispersion_energy_over_k","dispersion_energy_over_k",&[0],353.95,"kelvin"),
entry("component/water/segment_count","segment_count",&[0],1.2047,"dimensionless"),
entry("component/water/solvation_factor","solvation_factor",&[0],1.5,"dimensionless"),
entry("component/isobutanol/molar_mass","molar_mass",&[1],74.1216,"gram / mole"),
entry("component/isobutanol/charge_number","charge_number",&[1],0.0,"elementary-charge"),
entry("component/isobutanol/dispersion_energy_over_k","dispersion_energy_over_k",&[1],257.13,"kelvin"),
entry("component/isobutanol/segment_count","segment_count",&[1],2.844,"dimensionless"),
entry("component/isobutanol/segment_diameter","sigma_constant",&[1],3.5561,"angstrom"),
entry("component/isobutanol/solvation_factor","solvation_factor",&[1],1.5,"dimensionless"),
entry("component/isobutanol/relative_permittivity/constant/constant","relative_permittivity",&[1],17.2,"dimensionless"),
entry("component/water/relative_permittivity/constant/constant","relative_permittivity",&[0],78.09,"dimensionless"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/constant","sigma_constant",&[0],2.7927,"angstrom"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/amplitude","sigma_term_amplitude",&[0, 0],10.11,"angstrom"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/exponent_coefficient","sigma_term_exponent",&[0, 0],-0.01775,"1 / kelvin"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/amplitude","sigma_term_amplitude",&[1, 0],-1.417,"angstrom"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/exponent_coefficient","sigma_term_exponent",&[1, 0],-0.01146,"1 / kelvin"),
entry("pair/isobutanol/water/k_ij","k_ij",&[1, 0],-0.0071,"dimensionless"),
entry("model/electrolyte/c_shell","born_c_shell",&[],1.0,"dimensionless"),
entry("model/electrolyte/c_dielectric","born_c_dielectric",&[],1.0,"dimensionless"),
entry("model/relative_permittivity/ion_fraction_suppression_coefficient","ion_suppression_coefficient",&[],7.01,"dimensionless"),
entry("model/relative_permittivity/ionic_region_relative_permittivity","ionic_region_relative_permittivity",&[],8.0,"dimensionless"),
entry("association/isobutanol/a/isobutanol/b/energy_over_k","association_energy_over_k",&[0, 1],2514.3,"kelvin"),
entry("association/isobutanol/a/isobutanol/b/volume","association_volume",&[0, 1],0.00391,"dimensionless"),
entry("wolbach-sandler","association_combining_rule",&[0, 3, 0, 1, 2, 3],0.0,"dimensionless"),
entry("wolbach-sandler","association_combining_rule",&[1, 2, 0, 1, 2, 3],0.0,"dimensionless"),
entry("association/water/a/water/b/energy_over_k","association_energy_over_k",&[2, 3],2425.7,"kelvin"),
entry("association/water/a/water/b/volume","association_volume",&[2, 3],0.04509,"dimensionless"),
],..Default::default()}).unwrap()}
// Native packet from fixtures/kim_pure_water.inc
#[rustfmt::skip]
pub fn kim()->Parameters{build_parameters(&ParameterDocument{
component_ids:vec!["carbon-dioxide".into(), "water".into(), "bicarbonate-anion".into(), "carbonate-anion".into(), "hydronium-cation".into(), "hydroxide-anion".into(), "methyldiethanolamine".into(), "protonated-methyldiethanolamine".into()],
site_ids:vec!["methyldiethanolamine/a".into(), "methyldiethanolamine/b".into(), "protonated-methyldiethanolamine/a".into(), "protonated-methyldiethanolamine/b".into(), "water/a".into(), "water/b".into(), "carbon-dioxide/a".into(), "carbon-dioxide/b".into()],
site_component:vec![6, 6, 7, 7, 1, 1, 0, 0],
site_multiplicity:vec![2, 2, 2, 2, 1, 1, 1, 1],
base_choice:"pc-saft".into(),
association_choice:"general-site".into(),
electrolyte_choice:"born".into(),
ionic_dispersion_choice:"exclude-same-sign-ion-pairs".into(),
permittivity_choice:"solvent-density-temperature".into(),
polar_choice:"none".into(),
entries:vec![
entry("component/carbon-dioxide/molar_mass","molar_mass",&[0],0.04401,"kilogram / mole"),
entry("component/carbon-dioxide/charge_number","charge_number",&[0],0.0,"elementary-charge"),
entry("component/carbon-dioxide/dispersion_energy_over_k","dispersion_energy_over_k",&[0],169.21,"kelvin"),
entry("component/carbon-dioxide/segment_count","segment_count",&[0],2.0729,"dimensionless"),
entry("component/carbon-dioxide/segment_diameter","sigma_constant",&[0],2.7852,"angstrom"),
entry("component/carbon-dioxide/solvation_factor","solvation_factor",&[0],1.0,"dimensionless"),
entry("component/carbon-dioxide/dielectric_volume","dielectric_volume",&[0],1e-08,"liter / mole"),
entry("component/carbon-dioxide/dielectric_temperature","dielectric_temperature",&[0],1403.0,"kelvin"),
entry("component/water/molar_mass","molar_mass",&[1],0.01801528,"kilogram / mole"),
entry("component/water/charge_number","charge_number",&[1],0.0,"elementary-charge"),
entry("component/water/dispersion_energy_over_k","dispersion_energy_over_k",&[1],432.3788130932931,"kelvin"),
entry("component/water/segment_count","segment_count",&[1],1.252753837934407,"dimensionless"),
entry("component/water/solvation_factor","solvation_factor",&[1],1.5,"dimensionless"),
entry("component/water/dielectric_volume","dielectric_volume",&[1],0.3777,"liter / mole"),
entry("component/water/dielectric_temperature","dielectric_temperature",&[1],1403.0,"kelvin"),
entry("component/bicarbonate-anion/molar_mass","molar_mass",&[2],0.0610168,"kilogram / mole"),
entry("component/bicarbonate-anion/charge_number","charge_number",&[2],-1.0,"elementary-charge"),
entry("component/bicarbonate-anion/born_diameter","born_diameter",&[2],3.0,"angstrom"),
entry("component/bicarbonate-anion/debye_huckel_diameter","debye_huckel_diameter",&[2],2.9296,"angstrom"),
entry("component/bicarbonate-anion/dispersion_energy_over_k","dispersion_energy_over_k",&[2],70.0,"kelvin"),
entry("component/bicarbonate-anion/packing_diameter","packing_diameter",&[2],2.5780480000000003,"angstrom"),
entry("component/bicarbonate-anion/segment_count","segment_count",&[2],1.0,"dimensionless"),
entry("component/bicarbonate-anion/segment_diameter","sigma_constant",&[2],2.9296,"angstrom"),
entry("component/bicarbonate-anion/solvation_factor","solvation_factor",&[2],1.0,"dimensionless"),
entry("component/carbonate-anion/molar_mass","molar_mass",&[3],0.06001,"kilogram / mole"),
entry("component/carbonate-anion/charge_number","charge_number",&[3],-2.0,"elementary-charge"),
entry("component/carbonate-anion/born_diameter","born_diameter",&[3],3.0,"angstrom"),
entry("component/carbonate-anion/debye_huckel_diameter","debye_huckel_diameter",&[3],2.4422,"angstrom"),
entry("component/carbonate-anion/dispersion_energy_over_k","dispersion_energy_over_k",&[3],249.26,"kelvin"),
entry("component/carbonate-anion/packing_diameter","packing_diameter",&[3],2.149136,"angstrom"),
entry("component/carbonate-anion/segment_count","segment_count",&[3],1.0,"dimensionless"),
entry("component/carbonate-anion/segment_diameter","sigma_constant",&[3],2.4422,"angstrom"),
entry("component/carbonate-anion/solvation_factor","solvation_factor",&[3],1.0,"dimensionless"),
entry("component/hydronium-cation/molar_mass","molar_mass",&[4],0.01902,"kilogram / mole"),
entry("component/hydronium-cation/charge_number","charge_number",&[4],1.0,"elementary-charge"),
entry("component/hydronium-cation/born_diameter","born_diameter",&[4],1.218,"angstrom"),
entry("component/hydronium-cation/debye_huckel_diameter","debye_huckel_diameter",&[4],3.4654,"angstrom"),
entry("component/hydronium-cation/dispersion_energy_over_k","dispersion_energy_over_k",&[4],500.0,"kelvin"),
entry("component/hydronium-cation/packing_diameter","packing_diameter",&[4],3.049552,"angstrom"),
entry("component/hydronium-cation/segment_count","segment_count",&[4],1.0,"dimensionless"),
entry("component/hydronium-cation/segment_diameter","sigma_constant",&[4],3.4654,"angstrom"),
entry("component/hydronium-cation/solvation_factor","solvation_factor",&[4],1.0,"dimensionless"),
entry("component/hydroxide-anion/molar_mass","molar_mass",&[5],0.01701,"kilogram / mole"),
entry("component/hydroxide-anion/charge_number","charge_number",&[5],-1.0,"elementary-charge"),
entry("component/hydroxide-anion/born_diameter","born_diameter",&[5],3.08107689400404,"angstrom"),
entry("component/hydroxide-anion/debye_huckel_diameter","debye_huckel_diameter",&[5],2.0177,"angstrom"),
entry("component/hydroxide-anion/dispersion_energy_over_k","dispersion_energy_over_k",&[5],650.0,"kelvin"),
entry("component/hydroxide-anion/packing_diameter","packing_diameter",&[5],1.775576,"angstrom"),
entry("component/hydroxide-anion/segment_count","segment_count",&[5],1.0,"dimensionless"),
entry("component/hydroxide-anion/segment_diameter","sigma_constant",&[5],2.0177,"angstrom"),
entry("component/hydroxide-anion/solvation_factor","solvation_factor",&[5],1.0,"dimensionless"),
entry("component/methyldiethanolamine/molar_mass","molar_mass",&[6],0.1191622,"kilogram / mole"),
entry("component/methyldiethanolamine/charge_number","charge_number",&[6],0.0,"elementary-charge"),
entry("component/methyldiethanolamine/segment_count","segment_count",&[6],3.675,"dimensionless"),
entry("component/methyldiethanolamine/segment_diameter","sigma_constant",&[6],3.563,"angstrom"),
entry("component/methyldiethanolamine/dispersion_energy_over_k","dispersion_energy_over_k",&[6],228.711,"kelvin"),
entry("component/methyldiethanolamine/solvation_factor","solvation_factor",&[6],1.0,"dimensionless"),
entry("component/methyldiethanolamine/dielectric_volume","dielectric_volume",&[6],0.8630669728921845,"liter / mole"),
entry("component/methyldiethanolamine/dielectric_temperature","dielectric_temperature",&[6],1121.7734731422595,"kelvin"),
entry("component/protonated-methyldiethanolamine/molar_mass","molar_mass",&[7],0.12017014,"kilogram / mole"),
entry("component/protonated-methyldiethanolamine/charge_number","charge_number",&[7],1.0,"elementary-charge"),
entry("component/protonated-methyldiethanolamine/charged_molecule_ion","charged_molecule_ion",&[7],1.0,"dimensionless"),
entry("component/protonated-methyldiethanolamine/segment_count","segment_count",&[7],3.675,"dimensionless"),
entry("component/protonated-methyldiethanolamine/segment_diameter","sigma_constant",&[7],3.6552722619123172,"angstrom"),
entry("component/protonated-methyldiethanolamine/dispersion_energy_over_k","dispersion_energy_over_k",&[7],635.4895968646832,"kelvin"),
entry("component/protonated-methyldiethanolamine/solvation_factor","solvation_factor",&[7],1.0,"dimensionless"),
entry("component/protonated-methyldiethanolamine/debye_huckel_diameter","debye_huckel_diameter",&[7],3.6552722619123172,"angstrom"),
entry("component/protonated-methyldiethanolamine/born_diameter","born_diameter",&[7],3.6552722619123172,"angstrom"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/constant","sigma_constant",&[1],2.780432614942962,"angstrom"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/amplitude","sigma_term_amplitude",&[0, 1],10.11,"angstrom"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/exponent_coefficient","sigma_term_exponent",&[0, 1],-0.01775,"1 / kelvin"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/amplitude","sigma_term_amplitude",&[1, 1],-1.417,"angstrom"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/exponent_coefficient","sigma_term_exponent",&[1, 1],-0.01146,"1 / kelvin"),
entry("pair/bicarbonate-anion/hydronium-cation/k_ij","k_ij",&[2, 4],0.0,"dimensionless"),
entry("pair/bicarbonate-anion/carbon-dioxide/k_ij","k_ij",&[2, 0],0.0,"dimensionless"),
entry("pair/carbon-dioxide/carbonate-anion/k_ij","k_ij",&[0, 3],0.0,"dimensionless"),
entry("pair/carbon-dioxide/hydronium-cation/k_ij","k_ij",&[0, 4],0.0,"dimensionless"),
entry("pair/carbon-dioxide/hydroxide-anion/k_ij","k_ij",&[0, 5],0.0,"dimensionless"),
entry("pair/carbon-dioxide/water/k_ij","k_ij",&[0, 1],-0.046416901120577676,"dimensionless"),
entry("pair/carbon-dioxide/water/k_ij/reciprocal_temperature_slope","k_ij_reciprocal_temperature_slope",&[0, 1],-35.66505220645838,"kelvin"),
entry("pair/carbon-dioxide/water/k_ij/reciprocal_temperature_slope/reference_temperature","k_ij_reference_temperature",&[0, 1],313.15,"kelvin"),
entry("pair/carbonate-anion/hydronium-cation/k_ij","k_ij",&[3, 4],0.0,"dimensionless"),
entry("pair/hydronium-cation/hydroxide-anion/k_ij","k_ij",&[4, 5],0.0,"dimensionless"),
entry("pair/bicarbonate-anion/water/k_ij","k_ij",&[2, 1],0.7650000233694618,"dimensionless"),
entry("pair/carbonate-anion/water/k_ij","k_ij",&[3, 1],-0.25,"dimensionless"),
entry("pair/hydronium-cation/water/k_ij","k_ij",&[4, 1],0.25,"dimensionless"),
entry("pair/hydroxide-anion/water/k_ij","k_ij",&[5, 1],-0.25,"dimensionless"),
entry("pair/carbon-dioxide/methyldiethanolamine/k_ij","k_ij",&[0, 6],0.0,"dimensionless"),
entry("pair/carbon-dioxide/protonated-methyldiethanolamine/k_ij","k_ij",&[0, 7],0.25261865658522437,"dimensionless"),
entry("pair/mdea-water/k_ij","k_ij_temperature_law",&[0, 1, 6],423.0,"kelvin"),
entry("pair/mdea-water/k_ij/a0","temperature_law_coefficient",&[0, 0],-0.06711345443725586,"dimensionless"),
entry("pair/mdea-water/k_ij/a1","temperature_law_coefficient",&[0, 1],0.0012092080101259242,"1 / kelvin"),
entry("pair/water/protonated-methyldiethanolamine/k_ij","k_ij",&[1, 7],-0.00956762026107625,"dimensionless"),
entry("pair/water/protonated-methyldiethanolamine/k_ij/reciprocal_temperature_slope","k_ij_reciprocal_temperature_slope",&[1, 7],-15.929380742416088,"kelvin"),
entry("pair/water/protonated-methyldiethanolamine/k_ij/reciprocal_temperature_slope/reference_temperature","k_ij_reference_temperature",&[1, 7],313.15,"kelvin"),
entry("pair/bicarbonate-anion/methyldiethanolamine/k_ij","k_ij",&[2, 6],0.0,"dimensionless"),
entry("pair/bicarbonate-anion/protonated-methyldiethanolamine/k_ij","k_ij",&[2, 7],1.0,"dimensionless"),
entry("pair/carbonate-anion/methyldiethanolamine/k_ij","k_ij",&[3, 6],0.0,"dimensionless"),
entry("pair/carbonate-anion/protonated-methyldiethanolamine/k_ij","k_ij",&[3, 7],0.0,"dimensionless"),
entry("pair/hydronium-cation/methyldiethanolamine/k_ij","k_ij",&[4, 6],0.0,"dimensionless"),
entry("pair/hydroxide-anion/methyldiethanolamine/k_ij","k_ij",&[5, 6],0.0,"dimensionless"),
entry("pair/hydroxide-anion/protonated-methyldiethanolamine/k_ij","k_ij",&[5, 7],0.0,"dimensionless"),
entry("pair/methyldiethanolamine/protonated-methyldiethanolamine/k_ij","k_ij",&[6, 7],0.0,"dimensionless"),
entry("model/electrolyte/c_shell","born_c_shell",&[],1.0,"dimensionless"),
entry("model/electrolyte/c_dielectric","born_c_dielectric",&[],1.0,"dimensionless"),
entry("model/relative_permittivity/ionic_region_relative_permittivity","ionic_region_relative_permittivity",&[],8.0,"dimensionless"),
entry("association/methyldiethanolamine/energy_over_k","association_energy_over_k",&[0, 1],2046.624,"kelvin"),
entry("association/methyldiethanolamine/volume","association_volume",&[0, 1],0.11800686,"dimensionless"),
entry("wolbach-sandler","association_combining_rule",&[4, 1, 4, 5, 0, 1],0.0,"dimensionless"),
entry("wolbach-sandler","association_combining_rule",&[0, 5, 4, 5, 0, 1],0.0,"dimensionless"),
entry("association/protonated-methyldiethanolamine/energy_over_k","association_energy_over_k",&[2, 3],0.0,"kelvin"),
entry("association/protonated-methyldiethanolamine/volume","association_volume",&[2, 3],0.11800686,"dimensionless"),
entry("wolbach-sandler","association_combining_rule",&[2, 5, 2, 3, 4, 5],0.0,"dimensionless"),
entry("wolbach-sandler","association_combining_rule",&[4, 3, 2, 3, 4, 5],0.0,"dimensionless"),
entry("wolbach-sandler","association_combining_rule",&[2, 1, 2, 3, 0, 1],0.0,"dimensionless"),
entry("wolbach-sandler","association_combining_rule",&[0, 3, 2, 3, 0, 1],0.0,"dimensionless"),
entry("association/water/a/water/b/energy_over_k","association_energy_over_k",&[4, 5],1756.6497964508999,"kelvin"),
entry("association/water/a/water/b/volume","association_volume",&[4, 5],0.0376197279502706,"dimensionless"),
entry("association/carbon-dioxide/a/water/b/energy_over_k","association_energy_over_k",&[6, 5],878.3248982254499,"kelvin"),
entry("association/carbon-dioxide/a/water/b/volume","association_volume",&[6, 5],0.0376197279502706,"dimensionless"),
entry("association/carbon-dioxide/b/water/a/energy_over_k","association_energy_over_k",&[7, 4],878.3248982254499,"kelvin"),
entry("association/carbon-dioxide/b/water/a/volume","association_volume",&[7, 4],0.0376197279502706,"dimensionless"),
entry("no_cross_association/methyldiethanolamine/carbon-dioxide","no_cross_association",&[6, 0],0.0,"dimensionless"),
entry("no_cross_association/protonated-methyldiethanolamine/carbon-dioxide","no_cross_association",&[7, 0],0.0,"dimensionless"),
],..Default::default()}).unwrap()}
// Native packet from fixtures/mea_capped_addition.inc
#[rustfmt::skip]
pub fn mea_document()->ParameterDocument{ParameterDocument{
component_ids:vec!["carbon-dioxide".into(),"monoethanolamine".into(),"water".into(),"protonated-monoethanolamine".into(),"carbamate-anion".into(),"bicarbonate-anion".into(),"carbonate-anion".into(),"hydronium-cation".into(),"hydroxide-anion".into()],
site_component:vec![1,1,2,2,0,0],
site_multiplicity:vec![1,1,1,1,1,1],
base_choice:"pc-saft".into(),
association_choice:"general-site".into(),
electrolyte_choice:"born".into(),
ionic_dispersion_choice:"exclude-same-sign-ion-pairs".into(),
permittivity_choice:"solvent-density-temperature".into(),
polar_choice:"none".into(),
entries:vec![
entry("component/carbon-dioxide/molar_mass","molar_mass",&[0],0.04401,"kilogram / mole"),
entry("component/carbon-dioxide/charge_number","charge_number",&[0],0.0,"elementary-charge"),
entry("component/carbon-dioxide/dispersion_energy_over_k","dispersion_energy_over_k",&[0],173.44025,"kelvin"),
entry("component/carbon-dioxide/segment_count","segment_count",&[0],2.0729,"dimensionless"),
entry("component/carbon-dioxide/segment_diameter","sigma_constant",&[0],2.7852,"angstrom"),
entry("component/carbon-dioxide/solvation_factor","solvation_factor",&[0],1.0,"dimensionless"),
entry("component/carbon-dioxide/dielectric_volume","dielectric_volume",&[0],1e-08,"liter / mole"),
entry("component/carbon-dioxide/dielectric_temperature","dielectric_temperature",&[0],1403.0,"kelvin"),
entry("component/monoethanolamine/molar_mass","molar_mass",&[1],0.06108,"kilogram / mole"),
entry("component/monoethanolamine/charge_number","charge_number",&[1],0.0,"elementary-charge"),
entry("component/monoethanolamine/dispersion_energy_over_k","dispersion_energy_over_k",&[1],277.174,"kelvin"),
entry("component/monoethanolamine/segment_count","segment_count",&[1],3.0353,"dimensionless"),
entry("component/monoethanolamine/segment_diameter","sigma_constant",&[1],3.0435,"angstrom"),
entry("component/monoethanolamine/solvation_factor","solvation_factor",&[1],1.0,"dimensionless"),
entry("component/monoethanolamine/dielectric_volume","dielectric_volume",&[1],0.24606106373842634,"liter / mole"),
entry("component/monoethanolamine/dielectric_temperature","dielectric_temperature",&[1],2439.6166061780514,"kelvin"),
entry("component/water/molar_mass","molar_mass",&[2],0.01801528,"kilogram / mole"),
entry("component/water/charge_number","charge_number",&[2],0.0,"elementary-charge"),
entry("component/water/dispersion_energy_over_k","dispersion_energy_over_k",&[2],415.47578,"kelvin"),
entry("component/water/segment_count","segment_count",&[2],1.3340338,"dimensionless"),
entry("component/water/solvation_factor","solvation_factor",&[2],1.5,"dimensionless"),
entry("component/water/dielectric_volume","dielectric_volume",&[2],0.3777,"liter / mole"),
entry("component/water/dielectric_temperature","dielectric_temperature",&[2],1403.0,"kelvin"),
entry("component/protonated-monoethanolamine/molar_mass","molar_mass",&[3],0.06209,"kilogram / mole"),
entry("component/protonated-monoethanolamine/charge_number","charge_number",&[3],1.0,"elementary-charge"),
entry("component/protonated-monoethanolamine/born_diameter","born_diameter",&[3],3.53322927146,"angstrom"),
entry("component/protonated-monoethanolamine/debye_huckel_diameter","debye_huckel_diameter",&[3],3.0668752979568,"angstrom"),
entry("component/protonated-monoethanolamine/dispersion_energy_over_k","dispersion_energy_over_k",&[3],232.687201645,"kelvin"),
entry("component/protonated-monoethanolamine/packing_diameter","packing_diameter",&[3],3.0668752979568,"angstrom"),
entry("component/protonated-monoethanolamine/segment_count","segment_count",&[3],1.0,"dimensionless"),
entry("component/protonated-monoethanolamine/segment_diameter","sigma_constant",&[3],3.48508556586,"angstrom"),
entry("component/protonated-monoethanolamine/solvation_factor","solvation_factor",&[3],1.0,"dimensionless"),
entry("component/carbamate-anion/molar_mass","molar_mass",&[4],0.10408,"kilogram / mole"),
entry("component/carbamate-anion/charge_number","charge_number",&[4],-1.0,"elementary-charge"),
entry("component/carbamate-anion/born_diameter","born_diameter",&[4],3.54107030822,"angstrom"),
entry("component/carbamate-anion/debye_huckel_diameter","debye_huckel_diameter",&[4],3.1111830263448,"angstrom"),
entry("component/carbamate-anion/dispersion_energy_over_k","dispersion_energy_over_k",&[4],453.265244384,"kelvin"),
entry("component/carbamate-anion/packing_diameter","packing_diameter",&[4],3.1111830263448,"angstrom"),
entry("component/carbamate-anion/segment_count","segment_count",&[4],1.0,"dimensionless"),
entry("component/carbamate-anion/segment_diameter","sigma_constant",&[4],3.53543525721,"angstrom"),
entry("component/carbamate-anion/solvation_factor","solvation_factor",&[4],1.0,"dimensionless"),
entry("component/bicarbonate-anion/molar_mass","molar_mass",&[5],0.0610168,"kilogram / mole"),
entry("component/bicarbonate-anion/charge_number","charge_number",&[5],-1.0,"elementary-charge"),
entry("component/bicarbonate-anion/born_diameter","born_diameter",&[5],3.0,"angstrom"),
entry("component/bicarbonate-anion/debye_huckel_diameter","debye_huckel_diameter",&[5],2.5780480000000003,"angstrom"),
entry("component/bicarbonate-anion/dispersion_energy_over_k","dispersion_energy_over_k",&[5],70.0,"kelvin"),
entry("component/bicarbonate-anion/packing_diameter","packing_diameter",&[5],2.5780480000000003,"angstrom"),
entry("component/bicarbonate-anion/segment_count","segment_count",&[5],1.0,"dimensionless"),
entry("component/bicarbonate-anion/segment_diameter","sigma_constant",&[5],2.9296,"angstrom"),
entry("component/bicarbonate-anion/solvation_factor","solvation_factor",&[5],1.0,"dimensionless"),
entry("component/carbonate-anion/molar_mass","molar_mass",&[6],0.06001,"kilogram / mole"),
entry("component/carbonate-anion/charge_number","charge_number",&[6],-2.0,"elementary-charge"),
entry("component/carbonate-anion/born_diameter","born_diameter",&[6],3.0,"angstrom"),
entry("component/carbonate-anion/debye_huckel_diameter","debye_huckel_diameter",&[6],2.149136,"angstrom"),
entry("component/carbonate-anion/dispersion_energy_over_k","dispersion_energy_over_k",&[6],249.26,"kelvin"),
entry("component/carbonate-anion/packing_diameter","packing_diameter",&[6],2.149136,"angstrom"),
entry("component/carbonate-anion/segment_count","segment_count",&[6],1.0,"dimensionless"),
entry("component/carbonate-anion/segment_diameter","sigma_constant",&[6],2.4422,"angstrom"),
entry("component/carbonate-anion/solvation_factor","solvation_factor",&[6],1.0,"dimensionless"),
entry("component/hydronium-cation/molar_mass","molar_mass",&[7],0.01902,"kilogram / mole"),
entry("component/hydronium-cation/charge_number","charge_number",&[7],1.0,"elementary-charge"),
entry("component/hydronium-cation/born_diameter","born_diameter",&[7],1.218,"angstrom"),
entry("component/hydronium-cation/debye_huckel_diameter","debye_huckel_diameter",&[7],3.049552,"angstrom"),
entry("component/hydronium-cation/dispersion_energy_over_k","dispersion_energy_over_k",&[7],500.0,"kelvin"),
entry("component/hydronium-cation/packing_diameter","packing_diameter",&[7],3.049552,"angstrom"),
entry("component/hydronium-cation/segment_count","segment_count",&[7],1.0,"dimensionless"),
entry("component/hydronium-cation/segment_diameter","sigma_constant",&[7],3.4654,"angstrom"),
entry("component/hydronium-cation/solvation_factor","solvation_factor",&[7],1.0,"dimensionless"),
entry("component/hydroxide-anion/molar_mass","molar_mass",&[8],0.01701,"kilogram / mole"),
entry("component/hydroxide-anion/charge_number","charge_number",&[8],-1.0,"elementary-charge"),
entry("component/hydroxide-anion/born_diameter","born_diameter",&[8],3.08107689400404,"angstrom"),
entry("component/hydroxide-anion/debye_huckel_diameter","debye_huckel_diameter",&[8],1.775576,"angstrom"),
entry("component/hydroxide-anion/dispersion_energy_over_k","dispersion_energy_over_k",&[8],650.0,"kelvin"),
entry("component/hydroxide-anion/packing_diameter","packing_diameter",&[8],1.775576,"angstrom"),
entry("component/hydroxide-anion/segment_count","segment_count",&[8],1.0,"dimensionless"),
entry("component/hydroxide-anion/segment_diameter","sigma_constant",&[8],2.0177,"angstrom"),
entry("component/hydroxide-anion/solvation_factor","solvation_factor",&[8],1.0,"dimensionless"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/constant","sigma_constant",&[2],2.7176052,"angstrom"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/amplitude","sigma_term_amplitude",&[0,2],10.11,"angstrom"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/exponent_coefficient","sigma_term_exponent",&[0,2],-0.01775,"1 / kelvin"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/amplitude","sigma_term_amplitude",&[1,2],-1.417,"angstrom"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/exponent_coefficient","sigma_term_exponent",&[1,2],-0.01146,"1 / kelvin"),
entry("pair/bicarbonate-anion/hydronium-cation/k_ij","k_ij",&[5,7],0.0,"dimensionless"),
entry("pair/carbamate-anion/hydronium-cation/k_ij","k_ij",&[4,7],0.0,"dimensionless"),
entry("pair/bicarbonate-anion/carbon-dioxide/k_ij","k_ij",&[5,0],0.0,"dimensionless"),
entry("pair/carbamate-anion/carbon-dioxide/k_ij","k_ij",&[4,0],0.0,"dimensionless"),
entry("pair/carbon-dioxide/carbonate-anion/k_ij","k_ij",&[0,6],0.0,"dimensionless"),
entry("pair/carbon-dioxide/hydronium-cation/k_ij","k_ij",&[0,7],0.0,"dimensionless"),
entry("pair/carbon-dioxide/hydroxide-anion/k_ij","k_ij",&[0,8],0.0,"dimensionless"),
entry("pair/carbon-dioxide/monoethanolamine/k_ij","k_ij",&[0,1],0.0,"dimensionless"),
entry("pair/carbon-dioxide/monoethanolamine/k_ij/reciprocal_temperature_slope","k_ij_reciprocal_temperature_slope",&[0,1],0.0,"kelvin"),
entry("pair/carbon-dioxide/monoethanolamine/k_ij/reciprocal_temperature_slope/reference_temperature","k_ij_reference_temperature",&[0,1],313.15,"kelvin"),
entry("pair/carbon-dioxide/protonated-monoethanolamine/k_ij","k_ij",&[0,3],0.0,"dimensionless"),
entry("pair/carbon-dioxide/water/k_ij","k_ij",&[0,2],-0.02424240226792941,"dimensionless"),
entry("pair/carbonate-anion/hydronium-cation/k_ij","k_ij",&[6,7],0.0,"dimensionless"),
entry("pair/hydronium-cation/hydroxide-anion/k_ij","k_ij",&[7,8],0.0,"dimensionless"),
entry("pair/bicarbonate-anion/monoethanolamine/k_ij","k_ij",&[5,1],0.0,"dimensionless"),
entry("pair/carbamate-anion/monoethanolamine/k_ij","k_ij",&[4,1],0.0,"dimensionless"),
entry("pair/carbonate-anion/monoethanolamine/k_ij","k_ij",&[6,1],0.0,"dimensionless"),
entry("pair/hydronium-cation/monoethanolamine/k_ij","k_ij",&[7,1],0.0,"dimensionless"),
entry("pair/hydroxide-anion/monoethanolamine/k_ij","k_ij",&[8,1],0.0,"dimensionless"),
entry("pair/monoethanolamine/protonated-monoethanolamine/k_ij","k_ij",&[1,3],0.0,"dimensionless"),
entry("pair/monoethanolamine/water/k_ij","k_ij",&[1,2],-0.08031722618968729,"dimensionless"),
entry("pair/bicarbonate-anion/protonated-monoethanolamine/k_ij","k_ij",&[5,3],0.0,"dimensionless"),
entry("pair/carbamate-anion/protonated-monoethanolamine/k_ij","k_ij",&[4,3],-0.7072858902151943,"dimensionless"),
entry("pair/carbonate-anion/protonated-monoethanolamine/k_ij","k_ij",&[6,3],0.0,"dimensionless"),
entry("pair/hydroxide-anion/protonated-monoethanolamine/k_ij","k_ij",&[8,3],0.0,"dimensionless"),
entry("pair/bicarbonate-anion/water/k_ij","k_ij",&[5,2],0.5,"dimensionless"),
entry("pair/carbamate-anion/water/k_ij","k_ij",&[4,2],0.13408074131722733,"dimensionless"),
entry("pair/carbonate-anion/water/k_ij","k_ij",&[6,2],-0.25,"dimensionless"),
entry("pair/hydronium-cation/water/k_ij","k_ij",&[7,2],0.25,"dimensionless"),
entry("pair/hydroxide-anion/water/k_ij","k_ij",&[8,2],-0.25,"dimensionless"),
entry("pair/protonated-monoethanolamine/water/k_ij","k_ij",&[3,2],-0.3795540800656849,"dimensionless"),
entry("pair/protonated-monoethanolamine/water/k_ij/reciprocal_temperature_slope","k_ij_reciprocal_temperature_slope",&[3,2],-112.56775058400221,"kelvin"),
entry("pair/protonated-monoethanolamine/water/k_ij/reciprocal_temperature_slope/reference_temperature","k_ij_reference_temperature",&[3,2],313.15,"kelvin"),
entry("model/electrolyte/c_shell","born_c_shell",&[],1.0,"dimensionless"),
entry("model/electrolyte/c_dielectric","born_c_dielectric",&[],1.0,"dimensionless"),
entry("model/relative_permittivity/ionic_region_relative_permittivity","ionic_region_relative_permittivity",&[],8.0,"dimensionless"),
entry("association/monoethanolamine/a/monoethanolamine/b/energy_over_k","association_energy_over_k",&[0,1],2586.3,"kelvin"),
entry("association/monoethanolamine/a/monoethanolamine/b/volume","association_volume",&[0,1],0.036287,"dimensionless"),
entry("association/water/a/water/b/energy_over_k","association_energy_over_k",&[2,3],1725.6848,"kelvin"),
entry("association/water/a/water/b/volume","association_volume",&[2,3],0.0461035,"dimensionless"),
entry("association/carbon-dioxide/a/water/b/energy_over_k","association_energy_over_k",&[4,3],862.8424,"kelvin"),
entry("association/carbon-dioxide/a/water/b/volume","association_volume",&[4,3],0.0461035,"dimensionless"),
entry("association/carbon-dioxide/b/water/a/energy_over_k","association_energy_over_k",&[5,2],862.8424,"kelvin"),
entry("association/carbon-dioxide/b/water/a/volume","association_volume",&[5,2],0.0461035,"dimensionless"),
entry("wolbach-sandler","association_combining_rule",&[0,3,0,1,2,3],0.0,"dimensionless"),
entry("wolbach-sandler","association_combining_rule",&[1,2,0,1,2,3],0.0,"dimensionless"),
entry("no_cross_association/carbon-dioxide/monoethanolamine","no_cross_association",&[0,1],0.0,"dimensionless"),
],..Default::default()}}
pub fn mea() -> Parameters {
    build_parameters(&mea_document()).unwrap()
}
pub use epcsaft_fit::{
    api::{NativeHydrationHold, ObservationStatus as Status},
    evaluator::{ObservationEvaluation, ObservationEvaluator, parameter_values},
    observations::{Prediction, differentiate_with, validate},
};
pub use epcsaft_props::{ActiveParameter, ParameterFamily as Family};
pub fn add(d: &mut ParameterDocument, field: &str, idx: &[usize], v: f64, unit: &str) {
    d.entries
        .push(entry(&format!("{field}{idx:?}"), field, idx, v, unit));
}
pub fn edge(d: &mut ParameterDocument, i: usize, j: usize, e: f64, v: f64) {
    add(d, "association_energy_over_k", &[i, j], e, "kelvin");
    add(d, "association_volume", &[i, j], v, "dimensionless");
}
pub fn associating() -> Parameters {
    build_parameters(&associating_document()).unwrap()
}
pub fn associating_document() -> ParameterDocument {
    let mut d = document(&[
        [4.5354, 2.6019, 204.0438, 61.08],
        [2.1945, 2.229, 141.66, 18.01528],
    ]);
    d.association_choice = "general-site".into();
    d.site_component = vec![0, 0, 1, 1];
    d.site_multiplicity = vec![2, 1, 2, 2];
    d.entries.last_mut().unwrap().magnitude = -0.052;
    for (i, j, e, v) in [
        (0, 1, 2383.4744, 0.118488),
        (0, 3, 2093.8222, 0.1540467874409226),
        (1, 2, 2093.8222, 0.1540467874409226),
        (2, 3, 1804.17, 0.2039),
    ] {
        edge(&mut d, i, j, e, v);
    }
    d
}
pub fn water_terms(d: &mut ParameterDocument) {
    for (i, (a, b)) in [(10.11, -0.01775), (-1.417, -0.01146)]
        .into_iter()
        .enumerate()
    {
        add(d, "sigma_term_amplitude", &[i, 0], a, "angstrom");
        add(d, "sigma_term_exponent", &[i, 0], b, "1 / kelvin");
    }
}
pub fn aqueous() -> Parameters {
    let mut d = document(&[
        [1.2047, 2.7927, 353.95, 18.0153],
        [1., 2.8232, 230., 22.98977],
        [1., 2.756, 170., 35.4527],
    ]);
    d.association_choice = "general-site".into();
    d.site_component = vec![0, 0];
    d.site_multiplicity = vec![1, 1];
    edge(&mut d, 0, 1, 2425.7, 0.04509);
    water_terms(&mut d);
    d.electrolyte_choice = "born".into();
    d.ionic_dispersion_choice = "exclude-same-sign-ion-pairs".into();
    d.permittivity_choice = "ion-fraction-suppression".into();
    for x in &mut d.entries {
        if x.field == "charge_number" {
            x.magnitude = [0., 1., -1.][x.index[0]];
        }
        if x.field == "k_ij" {
            x.magnitude = match x.index.as_slice() {
                [1, 0] => -0.3,
                [2, 1] => 0.8,
                _ => 0.,
            };
        }
    }
    for i in 0..3 {
        add(
            &mut d,
            "solvation_factor",
            &[i],
            [1.5, 1., 1.][i],
            "dimensionless",
        );
        if i > 0 {
            for name in ["packing_diameter", "debye_huckel_diameter"] {
                add(&mut d, name, &[i], [0., 2.484416, 2.42528][i], "angstrom");
            }
            add(
                &mut d,
                "born_diameter",
                &[i],
                [0., 3.445, 4.1][i],
                "angstrom",
            );
        }
    }
    add(
        &mut d,
        "relative_permittivity",
        &[0],
        78.09,
        "dimensionless",
    );
    for (k, v) in [
        ("ion_suppression_coefficient", 7.01),
        ("ionic_region_relative_permittivity", 8.),
        ("born_c_shell", 1.),
        ("born_c_dielectric", 1.),
    ] {
        add(&mut d, k, &[], v, "dimensionless");
    }
    build_parameters(&d).unwrap()
}
pub fn coupled(q: f64) -> Parameters {
    let mut p = aqueous();
    p.sigma_constant[1] = q;
    p.packing_diameter_angstrom[1] = 0.88 * q;
    p.screening_diameter_angstrom[1] = 0.88 * q;
    p.charging_diameter_angstrom[1] = 3.5;
    p
}
pub fn hold() -> NativeHydrationHold {
    let mut reference = Observation {
        kind: K::SolvationGibbsEnergy,
        temperature: 298.15,
        pressure: 1e5,
        composition: vec![1., 0., 0.],
        ion_indices: [1, 2],
        stoichiometry: [1, 1],
        species: vec![1],
        branch: DensityBranch::Liquid,
        ..Default::default()
    };
    reference.observed = value(&model(&coupled(3.2)), &reference);
    NativeHydrationHold {
        reference,
        lower: 1.,
        upper: 8.,
        energy_tolerance: 1e-6,
        diameter_tolerance: 1e-10,
        maximum_iterations: 50,
    }
}
pub fn active(family: Family, i: &[usize]) -> ActiveParameter {
    ActiveParameter {
        family,
        indices: i.to_vec(),
    }
}
pub fn bubble(p: &Parameters, t: f64) -> DeclaredProblem {
    problem(p, t, Intensive::Free(Some(1e5)), &[0.5, 0.5], None)
}
pub fn change(p: &DeclaredProblem, f: impl FnOnce(&mut DeclaredInputs)) -> DeclaredProblem {
    let mut a = p.inputs().clone();
    f(&mut a);
    DeclaredProblem::new(p.topology().clone(), a).unwrap()
}
pub fn free_t(p: &DeclaredProblem, t: f64, pressure: f64) -> DeclaredProblem {
    change(p, |a| {
        a.specification.temperature = Intensive::Free(Some(t));
        a.specification.pressure = Intensive::Fixed(pressure);
    })
}
pub fn solve(m: &HelmholtzModel, p: &DeclaredProblem) -> epcsaft_eq::declared::DeclaredResult {
    use epcsaft_eq::{
        declared::{CompiledModel, DriverLimits, compile_problem, try_solve_compiled},
        nlp::PounceBackend,
    };
    let c = compile_problem(&CompiledModel::Helmholtz(m.clone()), p).unwrap();
    try_solve_compiled(
        &mut PounceBackend,
        &c,
        None,
        &mut DriverLimits::new(&p.inputs().limits),
    )
    .unwrap()
}
#[track_caller]
pub fn value(m: &HelmholtzModel, r: &Observation) -> f64 {
    let a = predict(m, r);
    assert_eq!(a.status, Status::Available, "{:?} {a:?}", r.kind);
    a.value.unwrap()
}
#[track_caller]
pub fn evaluated(p: &Parameters, r: &Request, x: &[f64]) -> ObservationEvaluation {
    let mut e = ObservationEvaluator::new(p, r).unwrap();
    if let Err(err) = e.evaluate(x, true) {
        panic!("{err:?} {:?}", e.failures);
    }
    e.accepted.unwrap()
}
pub fn ladder(exact: f64, h: f64, scaled: bool, f: impl Fn(f64) -> f64) -> f64 {
    let coarse = (f(h) - f(-h)) / (2. * h);
    let fine = (f(h / 2.) - f(-h / 2.)) / h;
    let tol = 5e-6
        * if scaled {
            fine.abs()
        } else {
            fine.abs().max(1.)
        };
    agree(exact, fine, tol, 0.);
    agree(exact, coarse, 4. * tol, 0.);
    fine
}
pub fn fraction(p: &DeclaredProblem, q: usize, s: &[usize]) -> Observation {
    Observation {
        phase: q,
        species: s.to_vec(),
        ..solved(K::PhaseMoleFraction, p.clone())
    }
}
pub fn truth() -> (Parameters, Vec<Observation>) {
    let mut p = neutral(&NEUTRAL[..2]);
    p.dispersion_energy_over_k[0] = 152.;
    p.k_ij[1..3].fill(-0.02);
    let m = model(&p);
    let mut rows = [170., 180., 190.]
        .map(|t| solved(K::EquilibriumPressure, bubble(&p, t)))
        .to_vec();
    rows.push(Observation {
        form: ResidualForm::Difference,
        scale: 0.01,
        ..fraction(&bubble(&p, 180.), 1, &[0])
    });
    rows.push(density(
        180.,
        2. * value(&m, &rows[1]),
        &[0.5, 0.5],
        DensityBranch::Liquid,
        true,
    ));
    for row in &mut rows {
        row.observed = value(&m, row);
    }
    (p, rows)
}
pub fn kim_coordinates() -> Vec<Coordinate> {
    let mut size = coordinate(F::SigmaConstant, &[7], 3.6552722619123172, 0.1, 3., 4.5);
    for f in [F::DebyeHuckelDiameter, F::BornDiameter] {
        size.targets.push(CoordinateTarget::new(f, vec![7]));
    }
    vec![
        coordinate(
            F::TemperatureLawCoefficient,
            &[0],
            -0.06711345443725586,
            0.01,
            -0.5,
            -0.06711345443725586,
        ),
        coordinate(
            F::TemperatureLawCoefficient,
            &[1],
            0.0012092080101259242,
            0.001,
            -0.01,
            0.01,
        ),
        coordinate(F::Kij, &[7, 56], 0.25261865658522437, 0.01, -0.5, 0.5),
        coordinate(F::Kij, &[15, 57], -0.00956762026107625, 0.01, -0.5, 0.5),
        coordinate(
            F::KijReciprocalTemperatureSlope,
            &[15, 57],
            -15.929380742416088,
            10.,
            -1000.,
            1000.,
        ),
        coordinate(F::Kij, &[23, 58], 1., 0.01, -1., 1.),
        size,
        coordinate(
            F::DispersionEnergyOverK,
            &[7],
            635.4895968646832,
            10.,
            50.,
            950.,
        ),
    ]
}
pub fn shifted(m: &HelmholtzModel, i: usize, h: f64) -> HelmholtzModel {
    let mut a = m.active_parameter_values();
    a[i] += h;
    m.with_active_values(&a).unwrap()
}
pub fn pure_boundary(p: &Parameters, t: f64, guess: f64, s: usize) -> DeclaredProblem {
    let mut x = vec![0.; p.component_count()];
    x[s] = 1.;
    let mut a = inputs(&model(p), x);
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Free(Some(guess));
    DeclaredProblem::new(
        DeclaredTopology::new(
            phase(Liquid, Free, &[s]),
            vec![phase(Vapor, Pinned(0.), &[s])],
        )
        .unwrap(),
        a,
    )
    .unwrap()
}
// Native packet from mea-published-state-19.inc
#[rustfmt::skip]
pub fn published_mea()->Parameters{build_parameters(&ParameterDocument{
component_ids:vec!["carbon-dioxide".into(), "monoethanolamine".into(), "water".into(), "protonated-monoethanolamine".into(), "carbamate-anion".into(), "bicarbonate-anion".into(), "carbonate-anion".into(), "hydronium-cation".into(), "hydroxide-anion".into()],
site_component:vec![1, 1, 2, 2, 0, 0],
site_multiplicity:vec![1, 1, 1, 1, 1, 1],
base_choice:"pc-saft".into(),
association_choice:"general-site".into(),
electrolyte_choice:"born".into(),
ionic_dispersion_choice:"exclude-same-sign-ion-pairs".into(),
permittivity_choice:"solvent-only".into(),
polar_choice:"none".into(),
entries:vec![
entry("component/carbon-dioxide/molar_mass","molar_mass",&[0],0.04401,"kilogram / mole"),
entry("component/carbon-dioxide/charge_number","charge_number",&[0],0.0,"elementary-charge"),
entry("component/carbon-dioxide/dispersion_energy_over_k","dispersion_energy_over_k",&[0],173.44025,"kelvin"),
entry("component/carbon-dioxide/segment_count","segment_count",&[0],2.0729,"dimensionless"),
entry("component/carbon-dioxide/segment_diameter","sigma_constant",&[0],2.7852,"angstrom"),
entry("component/carbon-dioxide/solvation_factor","solvation_factor",&[0],1.0,"dimensionless"),
entry("component/monoethanolamine/molar_mass","molar_mass",&[1],0.06108,"kilogram / mole"),
entry("component/monoethanolamine/charge_number","charge_number",&[1],0.0,"elementary-charge"),
entry("component/monoethanolamine/dispersion_energy_over_k","dispersion_energy_over_k",&[1],277.174,"kelvin"),
entry("component/monoethanolamine/relative_permittivity","relative_permittivity",&[1],32.0,"dimensionless"),
entry("component/monoethanolamine/segment_count","segment_count",&[1],3.0353,"dimensionless"),
entry("component/monoethanolamine/segment_diameter","sigma_constant",&[1],3.0435,"angstrom"),
entry("component/monoethanolamine/solvation_factor","solvation_factor",&[1],1.0,"dimensionless"),
entry("component/water/molar_mass","molar_mass",&[2],0.01801528,"kilogram / mole"),
entry("component/water/charge_number","charge_number",&[2],0.0,"elementary-charge"),
entry("component/water/dispersion_energy_over_k","dispersion_energy_over_k",&[2],353.95,"kelvin"),
entry("component/water/segment_count","segment_count",&[2],1.2047,"dimensionless"),
entry("component/water/solvation_factor","solvation_factor",&[2],1.5,"dimensionless"),
entry("component/protonated-monoethanolamine/molar_mass","molar_mass",&[3],0.06209,"kilogram / mole"),
entry("component/protonated-monoethanolamine/charge_number","charge_number",&[3],1.0,"elementary-charge"),
entry("component/protonated-monoethanolamine/born_diameter","born_diameter",&[3],3.53322927146,"angstrom"),
entry("component/protonated-monoethanolamine/debye_huckel_diameter","debye_huckel_diameter",&[3],3.0668752979568,"angstrom"),
entry("component/protonated-monoethanolamine/dispersion_energy_over_k","dispersion_energy_over_k",&[3],232.687201645,"kelvin"),
entry("component/protonated-monoethanolamine/packing_diameter","packing_diameter",&[3],3.0668752979568,"angstrom"),
entry("component/protonated-monoethanolamine/segment_count","segment_count",&[3],1.0,"dimensionless"),
entry("component/protonated-monoethanolamine/segment_diameter","sigma_constant",&[3],3.48508556586,"angstrom"),
entry("component/protonated-monoethanolamine/solvation_factor","solvation_factor",&[3],1.0,"dimensionless"),
entry("component/carbamate-anion/molar_mass","molar_mass",&[4],0.10408,"kilogram / mole"),
entry("component/carbamate-anion/charge_number","charge_number",&[4],-1.0,"elementary-charge"),
entry("component/carbamate-anion/born_diameter","born_diameter",&[4],3.54107030822,"angstrom"),
entry("component/carbamate-anion/debye_huckel_diameter","debye_huckel_diameter",&[4],3.1111830263448,"angstrom"),
entry("component/carbamate-anion/dispersion_energy_over_k","dispersion_energy_over_k",&[4],453.265244384,"kelvin"),
entry("component/carbamate-anion/packing_diameter","packing_diameter",&[4],3.1111830263448,"angstrom"),
entry("component/carbamate-anion/segment_count","segment_count",&[4],1.0,"dimensionless"),
entry("component/carbamate-anion/segment_diameter","sigma_constant",&[4],3.53543525721,"angstrom"),
entry("component/carbamate-anion/solvation_factor","solvation_factor",&[4],1.0,"dimensionless"),
entry("component/bicarbonate-anion/molar_mass","molar_mass",&[5],0.0610168,"kilogram / mole"),
entry("component/bicarbonate-anion/charge_number","charge_number",&[5],-1.0,"elementary-charge"),
entry("component/bicarbonate-anion/born_diameter","born_diameter",&[5],3.0,"angstrom"),
entry("component/bicarbonate-anion/debye_huckel_diameter","debye_huckel_diameter",&[5],2.5780480000000003,"angstrom"),
entry("component/bicarbonate-anion/dispersion_energy_over_k","dispersion_energy_over_k",&[5],70.0,"kelvin"),
entry("component/bicarbonate-anion/packing_diameter","packing_diameter",&[5],2.5780480000000003,"angstrom"),
entry("component/bicarbonate-anion/segment_count","segment_count",&[5],1.0,"dimensionless"),
entry("component/bicarbonate-anion/segment_diameter","sigma_constant",&[5],2.9296,"angstrom"),
entry("component/bicarbonate-anion/solvation_factor","solvation_factor",&[5],1.0,"dimensionless"),
entry("component/carbonate-anion/molar_mass","molar_mass",&[6],0.06001,"kilogram / mole"),
entry("component/carbonate-anion/charge_number","charge_number",&[6],-2.0,"elementary-charge"),
entry("component/carbonate-anion/born_diameter","born_diameter",&[6],3.0,"angstrom"),
entry("component/carbonate-anion/debye_huckel_diameter","debye_huckel_diameter",&[6],2.149136,"angstrom"),
entry("component/carbonate-anion/dispersion_energy_over_k","dispersion_energy_over_k",&[6],249.26,"kelvin"),
entry("component/carbonate-anion/packing_diameter","packing_diameter",&[6],2.149136,"angstrom"),
entry("component/carbonate-anion/segment_count","segment_count",&[6],1.0,"dimensionless"),
entry("component/carbonate-anion/segment_diameter","sigma_constant",&[6],2.4422,"angstrom"),
entry("component/carbonate-anion/solvation_factor","solvation_factor",&[6],1.0,"dimensionless"),
entry("component/hydronium-cation/molar_mass","molar_mass",&[7],0.01902,"kilogram / mole"),
entry("component/hydronium-cation/charge_number","charge_number",&[7],1.0,"elementary-charge"),
entry("component/hydronium-cation/born_diameter","born_diameter",&[7],1.218,"angstrom"),
entry("component/hydronium-cation/debye_huckel_diameter","debye_huckel_diameter",&[7],3.049552,"angstrom"),
entry("component/hydronium-cation/dispersion_energy_over_k","dispersion_energy_over_k",&[7],500.0,"kelvin"),
entry("component/hydronium-cation/packing_diameter","packing_diameter",&[7],3.049552,"angstrom"),
entry("component/hydronium-cation/segment_count","segment_count",&[7],1.0,"dimensionless"),
entry("component/hydronium-cation/segment_diameter","sigma_constant",&[7],3.4654,"angstrom"),
entry("component/hydronium-cation/solvation_factor","solvation_factor",&[7],1.0,"dimensionless"),
entry("component/hydroxide-anion/molar_mass","molar_mass",&[8],0.01701,"kilogram / mole"),
entry("component/hydroxide-anion/charge_number","charge_number",&[8],-1.0,"elementary-charge"),
entry("component/hydroxide-anion/born_diameter","born_diameter",&[8],3.08107689400404,"angstrom"),
entry("component/hydroxide-anion/debye_huckel_diameter","debye_huckel_diameter",&[8],1.775576,"angstrom"),
entry("component/hydroxide-anion/dispersion_energy_over_k","dispersion_energy_over_k",&[8],650.0,"kelvin"),
entry("component/hydroxide-anion/packing_diameter","packing_diameter",&[8],1.775576,"angstrom"),
entry("component/hydroxide-anion/segment_count","segment_count",&[8],1.0,"dimensionless"),
entry("component/hydroxide-anion/segment_diameter","sigma_constant",&[8],2.0177,"angstrom"),
entry("component/hydroxide-anion/solvation_factor","solvation_factor",&[8],1.0,"dimensionless"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/constant","sigma_constant",&[2],2.7927,"angstrom"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/amplitude","sigma_term_amplitude",&[0, 2],10.11,"angstrom"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-0/exponent_coefficient","sigma_term_exponent",&[0, 2],-0.01775,"1 / kelvin"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/amplitude","sigma_term_amplitude",&[1, 2],-1.417,"angstrom"),
entry("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/exponent_coefficient","sigma_term_exponent",&[1, 2],-0.01146,"1 / kelvin"),
entry("component/water/relative_permittivity/constant-plus-polynomial-in-temperature/constant","relative_permittivity",&[2],78.41043478578715,"dimensionless"),
entry("component/water/relative_permittivity/constant-plus-polynomial-in-temperature/reference_temperature","permittivity_reference_temperature",&[2],298.15,"kelvin"),
entry("component/water/relative_permittivity/constant-plus-polynomial-in-temperature/term-0/coefficient","permittivity_term_coefficient",&[0, 2, 1],-0.36133766233691506,"1 / kelvin"),
entry("component/water/relative_permittivity/constant-plus-polynomial-in-temperature/term-1/coefficient","permittivity_term_coefficient",&[1, 2, 2],0.00076555618295,"1 / kelvin ** 2"),
entry("pair/bicarbonate-anion/hydronium-cation/k_ij","k_ij",&[5, 7],0.0,"dimensionless"),
entry("pair/carbamate-anion/hydronium-cation/k_ij","k_ij",&[4, 7],0.0,"dimensionless"),
entry("pair/bicarbonate-anion/carbon-dioxide/k_ij","k_ij",&[5, 0],0.0,"dimensionless"),
entry("pair/carbamate-anion/carbon-dioxide/k_ij","k_ij",&[4, 0],0.0,"dimensionless"),
entry("pair/carbon-dioxide/carbonate-anion/k_ij","k_ij",&[0, 6],0.0,"dimensionless"),
entry("pair/carbon-dioxide/hydronium-cation/k_ij","k_ij",&[0, 7],0.0,"dimensionless"),
entry("pair/carbon-dioxide/hydroxide-anion/k_ij","k_ij",&[0, 8],0.0,"dimensionless"),
entry("pair/carbon-dioxide/monoethanolamine/k_ij","k_ij",&[0, 1],0.0,"dimensionless"),
entry("pair/carbon-dioxide/monoethanolamine/k_ij/reciprocal_temperature_slope","k_ij_reciprocal_temperature_slope",&[0, 1],0.0,"kelvin"),
entry("pair/carbon-dioxide/monoethanolamine/k_ij/reciprocal_temperature_slope/reference_temperature","k_ij_reference_temperature",&[0, 1],313.15,"kelvin"),
entry("pair/carbon-dioxide/protonated-monoethanolamine/k_ij","k_ij",&[0, 3],0.0,"dimensionless"),
entry("pair/carbon-dioxide/water/k_ij","k_ij",&[0, 2],0.013262879176919628,"dimensionless"),
entry("pair/carbonate-anion/hydronium-cation/k_ij","k_ij",&[6, 7],0.0,"dimensionless"),
entry("pair/hydronium-cation/hydroxide-anion/k_ij","k_ij",&[7, 8],0.0,"dimensionless"),
entry("pair/bicarbonate-anion/monoethanolamine/k_ij","k_ij",&[5, 1],0.0,"dimensionless"),
entry("pair/carbamate-anion/monoethanolamine/k_ij","k_ij",&[4, 1],0.0,"dimensionless"),
entry("pair/carbonate-anion/monoethanolamine/k_ij","k_ij",&[6, 1],0.0,"dimensionless"),
entry("pair/hydronium-cation/monoethanolamine/k_ij","k_ij",&[7, 1],0.0,"dimensionless"),
entry("pair/hydroxide-anion/monoethanolamine/k_ij","k_ij",&[8, 1],0.0,"dimensionless"),
entry("pair/monoethanolamine/protonated-monoethanolamine/k_ij","k_ij",&[1, 3],0.0,"dimensionless"),
entry("pair/monoethanolamine/water/k_ij","k_ij",&[1, 2],-0.07352749874985018,"dimensionless"),
entry("pair/bicarbonate-anion/protonated-monoethanolamine/k_ij","k_ij",&[5, 3],0.0,"dimensionless"),
entry("pair/carbamate-anion/protonated-monoethanolamine/k_ij","k_ij",&[4, 3],-0.00201813457644,"dimensionless"),
entry("pair/carbonate-anion/protonated-monoethanolamine/k_ij","k_ij",&[6, 3],0.0,"dimensionless"),
entry("pair/hydroxide-anion/protonated-monoethanolamine/k_ij","k_ij",&[8, 3],0.0,"dimensionless"),
entry("pair/bicarbonate-anion/water/k_ij","k_ij",&[5, 2],0.0,"dimensionless"),
entry("pair/carbamate-anion/water/k_ij","k_ij",&[4, 2],0.0,"dimensionless"),
entry("pair/carbonate-anion/water/k_ij","k_ij",&[6, 2],-0.25,"dimensionless"),
entry("pair/hydronium-cation/water/k_ij","k_ij",&[7, 2],0.25,"dimensionless"),
entry("pair/hydroxide-anion/water/k_ij","k_ij",&[8, 2],-0.25,"dimensionless"),
entry("pair/protonated-monoethanolamine/water/k_ij","k_ij",&[3, 2],0.0,"dimensionless"),
entry("model/electrolyte/c_shell","born_c_shell",&[],1.0,"dimensionless"),
entry("model/electrolyte/c_dielectric","born_c_dielectric",&[],1.0,"dimensionless"),
entry("model/relative_permittivity/ionic_region_relative_permittivity","ionic_region_relative_permittivity",&[],8.0,"dimensionless"),
entry("association/monoethanolamine/a/monoethanolamine/b/energy_over_k","association_energy_over_k",&[0, 1],2586.3,"kelvin"),
entry("association/monoethanolamine/a/monoethanolamine/b/volume","association_volume",&[0, 1],0.03747,"dimensionless"),
entry("association/water/a/water/b/energy_over_k","association_energy_over_k",&[2, 3],2425.7,"kelvin"),
entry("association/water/a/water/b/volume","association_volume",&[2, 3],0.04509,"dimensionless"),
entry("association/carbon-dioxide/a/water/b/energy_over_k","association_energy_over_k",&[4, 3],1212.85,"kelvin"),
entry("association/carbon-dioxide/a/water/b/volume","association_volume",&[4, 3],0.04509,"dimensionless"),
entry("association/carbon-dioxide/b/water/a/energy_over_k","association_energy_over_k",&[5, 2],1212.85,"kelvin"),
entry("association/carbon-dioxide/b/water/a/volume","association_volume",&[5, 2],0.04509,"dimensionless"),
entry("arithmetic-energy-geometric-volume","association_combining_rule",&[0, 3, 0, 1, 2, 3],0.0,"dimensionless"),
entry("arithmetic-energy-geometric-volume","association_combining_rule",&[1, 2, 0, 1, 2, 3],0.0,"dimensionless"),
entry("no_cross_association/carbon-dioxide/monoethanolamine","no_cross_association",&[0, 1],0.0,"dimensionless"),
],..Default::default()}).unwrap()}
pub fn mea_reactions() -> Vec<ReactionSpec> {
    use epcsaft_eq::declared::{
        ReactionLogPolynomial as Law, ReactionReference, ReferenceSourceBasis,
    };
    vec![
        ReactionSpec {
            name: "R1".into(),
            stoichiometry: vec![0.0, 0.0, -2.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0],
            law: ReactionLaw::Correlation(Law {
                coefficients: [3.7290977365566675, -13445.9, -22.4773, 0.0, 0., 0.],
                reference_temperature: 313.15,
                temperature_min: 273.15,
                temperature_max: 498.15,
                standard_state_id: "aqueous-mole-fraction-infinite-dilution-water-v1".into(),
            }),
            reference: Some(ReactionReference {
                source_basis: ReferenceSourceBasis::RawMoleFractionInfiniteDilution,
                reference_pressure_pa: None,
            }),
        },
        ReactionSpec {
            name: "R2".into(),
            stoichiometry: vec![-1.0, 0.0, -2.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0],
            law: ReactionLaw::Correlation(Law {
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
                source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
                reference_pressure_pa: None,
            }),
        },
        ReactionSpec {
            name: "R3".into(),
            stoichiometry: vec![0.0, 0.0, -1.0, 0.0, 0.0, -1.0, 1.0, 1.0, 0.0],
            law: ReactionLaw::Correlation(Law {
                coefficients: [12.145792981306897, -12431.7, -35.4819, 0.0, 0., 0.],
                reference_temperature: 313.15,
                temperature_min: 273.15,
                temperature_max: 498.15,
                standard_state_id: "aqueous-mole-fraction-infinite-dilution-water-v1".into(),
            }),
            reference: Some(ReactionReference {
                source_basis: ReferenceSourceBasis::RawMoleFractionInfiniteDilution,
                reference_pressure_pa: None,
            }),
        },
        ReactionSpec {
            name: "R4".into(),
            stoichiometry: vec![0.0, 1.0, -1.0, 0.0, -1.0, 1.0, 0.0, 0.0, 0.0],
            law: ReactionLaw::Correlation(Law {
                coefficients: [2.151, -1545.3, 0.0, 0.0, 0., 0.],
                reference_temperature: 313.15,
                temperature_min: 293.15,
                temperature_max: 393.15,
                standard_state_id: "aqueous-molality-infinite-dilution-water-v1".into(),
            }),
            reference: Some(ReactionReference {
                source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
                reference_pressure_pa: Some(100000.0),
            }),
        },
        ReactionSpec {
            name: "R5".into(),
            stoichiometry: vec![0.0, 1.0, -1.0, -1.0, 0.0, 0.0, 0.0, 1.0, 0.0],
            law: ReactionLaw::Correlation(Law {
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
                source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
                reference_pressure_pa: Some(100000.0),
            }),
        },
    ]
}
