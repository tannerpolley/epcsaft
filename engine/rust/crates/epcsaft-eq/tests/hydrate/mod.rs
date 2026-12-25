//! Native onset witnesses. Molecular inputs from nasrifar-2010-mdea/1,
//! gross-2001-propane/4 and explicit zero binary interactions.
use epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K as R;
use epcsaft_eq::{
    compile::CompiledModel,
    declared::{DeclaredInputs, DeclaredTopology},
    problem::*,
};
use epcsaft_props::{
    CageGuestOccupancy, CageHydrateSpec, CageSpec, GuestOccupancy, HelmholtzModel,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};

pub const ROW: f64 = 1e-10;
pub const P0: f64 = 101325.;
const IDS: [&str; 2] = ["water", "methane"];

pub fn model(n: usize) -> CompiledModel {
    guest_model(n, "CO2", [2.0729, 2.7852, 169.21, 44.01])
}

pub fn guest_model(n: usize, third: &str, parameters: [f64; 4]) -> CompiledModel {
    let mut d = ParameterDocument {
        component_ids: ["water", "methane", third][..n]
            .iter()
            .map(|s| s.to_string())
            .collect(),
        site_ids: ["water/a", "water/b"].map(String::from).to_vec(),
        site_component: vec![0, 0],
        site_multiplicity: vec![1, 1],
        base_choice: "pc-saft".into(),
        association_choice: "general-site".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    let mut add = |field: &str, index: &[usize], magnitude, unit: &str| {
        d.entries.push(ParameterEntry {
            identity: format!("{field}/{index:?}"),
            field: field.into(),
            index: index.to_vec(),
            magnitude,
            unit: unit.into(),
        });
    };
    for (i, [m, s, e, w]) in [
        [1.0656, 3.0007, 366.51, 18.01528],
        [1., 3.7039, 150.03, 16.043],
        parameters,
    ]
    .into_iter()
    .take(n)
    .enumerate()
    {
        add("molar_mass", &[i], w, "gram / mole");
        add("charge_number", &[i], 0., "elementary-charge");
        add("segment_count", &[i], m, "dimensionless");
        add("sigma_constant", &[i], s, "angstrom");
        add("dispersion_energy_over_k", &[i], e, "kelvin");
    }
    for i in 1..n {
        for j in 0..i {
            add("k_ij", &[i, j], 0., "dimensionless");
        }
    }
    add("association_energy_over_k", &[0, 1], 2500.7, "kelvin");
    add("association_volume", &[0, 1], 0.034868, "dimensionless");
    CompiledModel::Helmholtz(HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap())
}

pub fn topology(n: usize) -> DeclaredTopology {
    let phase = |name: &str, kind| PhaseSpec {
        name: name.into(),
        kind,
        amount: AmountKind::Free,
        support: (0..n).collect(),
        composition_guess: vec![],
        packing_guess: None,
    };
    DeclaredTopology::new(
        phase("L", PhaseKind::Liquid),
        vec![phase("V", PhaseKind::Vapor)],
    )
    .unwrap()
}

pub fn thermal(mu: f64, h: f64, cp: f64, slope: f64) -> ReactionLaw {
    let t0 = 273.15;
    let v = h + cp * t0 + slope * t0 * t0 / 2.;
    ReactionLaw::Correlation(ReactionLogPolynomial {
        coefficients: [
            (mu - v) / (R * t0) + slope * t0 / (2. * R),
            v / R,
            (cp + slope * t0) / R,
            -slope / (2. * R),
            0.,
            0.,
        ],
        reference_temperature: t0,
        temperature_min: 260.,
        temperature_max: 300.,
        standard_state_id: "pure-liquid".into(),
    })
}

pub fn inputs(temperature: Intensive, pressure: Intensive) -> DeclaredInputs {
    // Antunes Table 2. P°, volume and occupancy interval are synthetic.
    let law = thermal(1263., -4622.6, 37.32, 0.179);
    let cages = [(1. / 23., 0.7228, 3187.), (3. / 23., 23.35, 2653.)]
        .into_iter()
        .map(|(multiplicity_per_water, a, b_k)| CageSpec {
            multiplicity_per_water,
            guests: vec![CageGuestOccupancy {
                species_index: 1,
                occupancy: GuestOccupancy::TwoParameter {
                    a_k_per_pa: a / (1000. * P0),
                    b_k,
                    temperature_min_k: 260.,
                    temperature_max_k: 300.,
                },
            }],
        })
        .collect();
    let solid = SolidSpec {
        cage: Some(CageHydrateSpec { cages }),
        amount: AmountKind::Saturated,
        molar_volume_m3_per_mol: 22.6695e-6,
        pressure_min_pa: None,
        pressure_max_pa: None,
        dissolution: ReactionSpec {
            name: "sI".into(),
            stoichiometry: vec![1., 0.],
            law,
            reference: Some(ReactionReference {
                reference_pressure_pa: Some(P0),
                source_basis: ReferenceSourceBasis::RawMoleFractionInfiniteDilution,
            }),
        },
    };
    DeclaredInputs {
        model: ModelKind::Helmholtz,
        species: IDS
            .into_iter()
            .zip([0.01801528, 0.016043])
            .map(|(id, m)| Species {
                id: id.into(),
                charge: 0,
                molar_mass_kg_per_mol: Some(m),
            })
            .collect(),
        specification: Specification {
            temperature,
            pressure,
            targets: vec![],
        },
        feed: Feed {
            kind: FeedKind::Amounts,
            values: vec![1., 0.5],
            solvent: vec![],
            solvent_mass_kg: 1.,
        },
        source_reference: Some(NeutralReference {
            solvent_index: Some(0),
            solute_molality_ratios: vec![0., 1.],
            standard_molality_mol_per_kg: 1.,
            species_reference: vec![
                SpeciesReference::PureLiquid,
                SpeciesReference::InfiniteDilution,
            ],
        }),
        prescribed_liquid_composition: None,
        reactions: vec![],
        standard_gibbs_j_per_mol: vec![],
        solids: vec![solid],
        loading: None,
        limits: Default::default(),
        policy: EquilibriumPolicy {
            tolerances: Tolerances {
                composition_sum: 1e-12,
                reaction_charge: f64::EPSILON.sqrt(),
                row: ROW,
            },
            packing_floor: f64::MIN_POSITIVE,
            packing_ceiling: 0.74,
            phase_disappearance_amount: 1e-8,
        },
    }
}
