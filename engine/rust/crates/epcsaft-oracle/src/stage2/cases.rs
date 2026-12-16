//! SI centers and explicit model documents, shared by both native evaluators.
use epcsaft_core::{numerical_policy::SOLVER_POLICIES, parameters::*};
use epcsaft_props::{
    HelmholtzModel, ParameterFamily, density::DensityBranch, surface::asl_record::*,
};
use std::sync::Arc;

#[derive(Clone)]
pub(super) struct Point {
    pub name: &'static str,
    pub t: f64,
    pub rho: f64,
    pub p: f64,
    pub x: Vec<f64>,
    pub branch: DensityBranch,
    pub record: PropertyAslRecord,
}
impl Point {
    pub fn new(name: &'static str) -> Self {
        use DensityBranch::*;
        let (t, rho, p, x, branch) = match name {
            "pure" => (305., 400., 1e5, vec![1.], Vapor),
            "liquid" | "vapor" => (
                150.,
                400.,
                1e6,
                vec![1.],
                if name == "liquid" { Liquid } else { Vapor },
            ),
            "supercritical" => (400., 400., 5e6, vec![1.], Vapor),
            "floor" => (
                87.48019017432647,
                400.,
                0.0007837213701088095,
                vec![1.],
                Liquid,
            ),
            "singular" => (150., 6000., 1e5, vec![1.], Liquid),
            "aqueous" => (280., 24000., 5e6, vec![0.96, 0.02, 0.02, 0.], Liquid),
            "join" => (310., 1024., 1e5, vec![0.75, 0.0625, 0.0625, 0.125], Liquid),
            "bond" => (310., 1000., 1e5, vec![1., 0., 0.], Liquid),
            "msa" | "paired" | "suppression" | "born" => {
                (310., 8000., 1e5, vec![0.95, 0.025, 0.025], Liquid)
            }
            "outside" => (550., 400., 1e5, vec![0.4, 0.6], Vapor),
            _ => (360., 400., 1e5, vec![0.4, 0.6], Vapor),
        };
        let z = match name {
            "aqueous" => vec![0, 1, -1, 0],
            "join" => vec![0, 1, 1, -1],
            "bond" | "msa" | "paired" | "suppression" | "born" => vec![0, 1, -1],
            _ => vec![0; x.len()],
        };
        let ionic = z.contains(&1);
        let mut d = AslDocument {
            component_ids: (0..x.len()).map(|i| format!("c{i}")).collect(),
            base_choice: if name == "ideal" {
                "ideal-gas"
            } else {
                "pc-saft"
            }
            .into(),
            association_choice: "none".into(),
            polar_choice: "none".into(),
            electrolyte_choice: match name {
                "msa" => "msa",
                "born" => "born",
                "paired" => "symmetric-bimsa",
                _ if ionic => "fully-dissociated-debye-huckel",
                _ => "none",
            }
            .into(),
            ionic_dispersion_choice: if ionic { "all-ion-pairs" } else { "" }.into(),
            permittivity_choice: match name {
                "local" => "local-field-density",
                "suppression" => "solvent-density-temperature",
                _ if ionic => "ion-specific-suppression",
                _ => "none",
            }
            .into(),
            ..Default::default()
        };
        let mut add = |field: &str, index: &[usize], magnitude: f64, unit: &str| {
            d.entries.push(AslEntry {
                identity: format!("{field}/{index:?}"),
                field: field.into(),
                index: index.to_vec(),
                magnitude,
                unit: unit.into(),
            })
        };
        let one = "dimensionless";
        for (i, &q) in z.iter().enumerate() {
            let a = i as f64;
            let (m, s, e) = match name {
                "liquid" | "vapor" | "supercritical" => (1., 3.7039, 150.03),
                "aqueous" => (1.5, 3.1, if i == 3 { 320. } else { 340. }),
                "bond" | "join" => (2., 3.2 + 0.1 * a, 180. + 20. * a),
                _ => (1.9597 - 0.7 * a, 3.5356 - 0.3 * a, 207.19 - 50. * a),
            };
            if q == 0 {
                add(
                    "molar_mass",
                    &[i],
                    if ionic { 18. } else { 18. + 10. * a },
                    "gram / mole",
                );
            }
            if name == "ideal" {
                continue;
            }
            add("charge_number", &[i], q as f64, "elementary-charge");
            add("segment_count", &[i], m, one);
            add("sigma_constant", &[i], s, "angstrom");
            add("dispersion_energy_over_k", &[i], e, "kelvin");
            if q != 0 {
                add("packing_diameter", &[i], 2.6, "angstrom");
                add("debye_huckel_diameter", &[i], 2.7, "angstrom");
                if name != "suppression" {
                    add("ion_suppression_coefficient", &[i], 1.7, one);
                }
                if matches!(name, "msa" | "paired") {
                    add("msa_diameter", &[i], 3., "angstrom");
                }
            } else if name == "suppression" {
                add("dielectric_volume", &[i], 0.036, "liter / mole");
                add("dielectric_temperature", &[i], 500., "kelvin");
            } else if ionic {
                add("relative_permittivity", &[i], 78., one);
            }
            for j in 0..i {
                add("k_ij", &[i, j], if ionic { 0. } else { 0.04 }, one);
            }
            if name == "born" {
                add("solvation_factor", &[i], 1., one);
                if i > 0 {
                    add("born_diameter", &[i], 3.1, "angstrom");
                }
            }
            if name == "polar" {
                d.polar_choice = "dipole-quadrupole".into();
                d.dipole_chain_policy = Some("cap-mixed-at-two".into());
                add("dipole_moment", &[i], 1.1, "debye");
                add("dipole_count", &[i], 1., one);
                add("quadrupole_moment", &[i], 2.2, "debye * angstrom");
                add("quadrupole_count", &[i], 1., one);
            }
            if name == "local" {
                add("local_field_orientation_law", &[i], 0., one);
                add(
                    "local_field_polarizability",
                    &[i],
                    1.636e-40,
                    "coulomb ** 2 * meter ** 2 / joule",
                );
                add("local_field_reducing_volume", &[i], 0.04, "liter / mole");
            }
        }
        if name == "local" {
            add("local_field_reduction", &[], 1., one);
            add("local_field_cross_even", &[1, 0], 0.1, one);
            add("local_field_cross_odd", &[1, 0], 0.3, one);
        }
        if name == "polar" {
            add("k_ij_qq", &[1, 0], 0.03, one);
            add("k_ij_mu_q", &[1, 0], 0.09, one);
        }
        if matches!(name, "association" | "paired" | "pathway") {
            d.association_choice = "general-site".into();
            d.site_multiplicity = vec![1, 1];
            if name == "paired" {
                d.site_component = vec![1, 2];
                add("contact_distance", &[1, 0], 2.8, "angstrom");
            } else {
                d.site_component = vec![0, 1];
                add("association_energy_over_k", &[0, 1], 700., "kelvin");
                add("association_volume", &[1, 0], 0.05, one);
            }
            if name == "pathway" {
                for i in 0..2 {
                    add("site_pathway", &[i], 1., one);
                }
                for i in 0..3 {
                    add("pathway_weight", &[i], 0.25, one);
                }
                add("pathway_loading", &[0, 1], 0., one);
            }
        }
        if name == "born" {
            add("born_c_dielectric", &[], 0.2, one);
            add("born_c_shell", &[], 0.3, one);
            add("ionic_region_relative_permittivity", &[], 2., one);
        }
        if name == "laws" {
            add("k_ij_reciprocal_temperature_slope", &[0, 1], 2., "kelvin");
            add("k_ij_reference_temperature", &[0, 1], 298., "kelvin");
        }
        let mut record = PropertyAslRecord {
            model: ModelRecord {
                document: d,
                solver_options: SOLVER_POLICIES.map(|v| v.value),
                ..Default::default()
            },
            ..Default::default()
        };
        if name == "active" {
            for (family, indices) in [
                (ParameterFamily::SegmentCount, vec![0]),
                (ParameterFamily::SigmaConstant, vec![1]),
                (ParameterFamily::DispersionEnergyOverK, vec![0]),
                (ParameterFamily::Kij, vec![1, 2]),
            ] {
                record.model.active_parameters.push(ActiveParameter {
                    family: ParameterFamily::ALL
                        .iter()
                        .position(|&f| f == family)
                        .unwrap(),
                    indices,
                });
            }
        }
        if matches!(name, "thermal" | "ideal" | "outside" | "floor" | "singular") {
            record.model.calorics = Some(Thermochemistry {
                standard_pressure: 1e5,
                formation_references: vec![None; x.len()],
                component_intervals: (0..x.len())
                    .map(|i| {
                        vec![IdealInterval {
                            lower: 200.,
                            upper: 500.,
                            lower_inclusive: true,
                            upper_inclusive: true,
                            source_pressure: 2e5,
                            form: "polynomial".into(),
                            coefficients: vec![35. + 6. * i as f64],
                            anchors: vec![300., 1000., 40.],
                        }]
                    })
                    .collect(),
            });
        }
        if name == "bad_unit" {
            record
                .model
                .document
                .entries
                .iter_mut()
                .find(|e| e.field == "sigma_constant")
                .unwrap()
                .unit = "nm".into();
        }
        if name == "signed_zero" {
            record
                .model
                .document
                .entries
                .iter_mut()
                .find(|e| e.field == "k_ij")
                .unwrap()
                .magnitude = -0.;
        }
        Self {
            name,
            t,
            rho,
            p,
            x,
            branch,
            record,
        }
    }
    pub fn model(&self) -> HelmholtzModel {
        let m = self
            .record
            .model
            .build_model()
            .unwrap_or_else(|e| panic!("{}: {e:?}", self.name));
        if !matches!(self.name, "join" | "bond") {
            return m;
        }
        let mut p = m.parameters().clone();
        let f = Arc::make_mut(&mut p.fixed);
        if self.name == "join" {
            f.cation_mixing.push(IonMixing {
                participants: [0, 1, 2, -1],
                kernel: IonMixingKernel::L,
                form: ElectrostaticMixing::None,
                reference_density_kg_per_m3: 1024. * (0.75 * f.molar_mass_kg_per_mol[0]),
                ..Default::default()
            });
            p.cation_pair_mixing = vec![0.4];
        } else {
            f.charge_graph = Some(Arc::new(ChargeGraph {
                energy: ChargeEnergy::ChargedHardChain,
                chains: vec![ChargeChain {
                    component: 0,
                    denominator: 2.,
                    centers: [1., -1.]
                        .map(|numerator| ChargeCenter {
                            row: 0,
                            numerator,
                            gaussian_width: None,
                        })
                        .to_vec(),
                    links: vec![ChargeLink {
                        length: 2.,
                        charged_bond: Some(SegmentBond {
                            first: 0,
                            second: 0,
                            count: 1.,
                        }),
                    }],
                }],
            }));
        }
        HelmholtzModel::new(p, vec![]).unwrap()
    }
}
