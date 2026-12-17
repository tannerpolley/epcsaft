//! SI declarations from equilibrium_support.hpp and properties_support.hpp.
//! The record fixtures share their declarations with the Rust evaluation.
use epcsaft_core::numerical_policy as policy;
use epcsaft_eq::{declared::DeclaredInputs, problem::*};
use epcsaft_props::surface::asl_record::{
    AslDocument, AslEntry, IdealInterval, ModelRecord, PropertyAslRecord, Thermochemistry,
    canonical_hexfloat,
};
use std::fmt::Write;

pub(super) struct Fixture {
    pub model: ModelRecord,
    pub inputs: DeclaredInputs,
    pub phases: Vec<PhaseSpec>,
}

pub(super) fn phase(name: &str, kind: PhaseKind, support: Vec<usize>) -> PhaseSpec {
    PhaseSpec {
        name: name.into(),
        kind,
        support,
        amount: AmountKind::Free,
        composition_guess: vec![],
        packing_guess: None,
    }
}

const METHANE: [f64; 4] = [1., 3.7039, 150.03, 0.016043];
const ETHANE: [f64; 4] = [1.6069, 3.5206, 191.42, 0.03007];

fn model(name: &str) -> ModelRecord {
    let salt = matches!(name, "brine" | "solid");
    let components: &[[f64; 4]] = match name {
        "reactive" => &[
            [2.4, 3.2, 200., 0.030],
            [1.08, 3., 400., 0.031],
            [2.8, 3.8, 280., 0.059],
        ],
        "brine" | "solid" => &[
            [1.2047, 2.7927, 353.95, 0.0180153],
            [1., 2.8232, 230., 0.02298977],
            [1., 2.756, 170., 0.0354527],
        ],
        "caloric" => &[
            [4.5354, 2.6019, 204.0438, 0.06108],
            [2.1945, 2.229, 141.66, 0.01801528],
        ],
        "zeno" => &[METHANE],
        "saturation" | "superancillary" | "pure_record" => &[ETHANE],
        _ => &[METHANE, ETHANE],
    };
    let mut d = AslDocument {
        component_ids: (0..components.len()).map(|i| format!("s{i}")).collect(),
        base_choice: "pc-saft".into(),
        polar_choice: "none".into(),
        association_choice: "none".into(),
        electrolyte_choice: if salt { "born" } else { "none" }.into(),
        ionic_dispersion_choice: if salt {
            "exclude-same-sign-ion-pairs"
        } else {
            ""
        }
        .into(),
        permittivity_choice: if salt {
            "ion-specific-suppression"
        } else {
            "none"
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
    for (i, &[m, s, e, mass]) in components.iter().enumerate() {
        add(
            "charge_number",
            &[i],
            if salt { [0., 1., -1.][i] } else { 0. },
            "elementary-charge",
        );
        add("molar_mass", &[i], mass, "kilogram / mole");
        add("segment_count", &[i], m, one);
        add("sigma_constant", &[i], s, "angstrom");
        add("dispersion_energy_over_k", &[i], e, "kelvin");
        for j in 0..i {
            let k = match name {
                "reactive" => [-0.045, 0.045, -0.025][i + j - 1],
                "caloric" => -0.052,
                "brine" | "solid" => [-0.3, 0., 0.8][i + j - 1],
                _ => 0.,
            };
            add("k_ij", &[i, j], k, one);
        }
    }
    if salt {
        for (j, (amp, exp)) in [(10.11, -0.01775), (-1.417, -0.01146)]
            .into_iter()
            .enumerate()
        {
            add("sigma_term_amplitude", &[j, 0], amp, "angstrom");
            add("sigma_term_exponent", &[j, 0], exp, "1 / kelvin");
        }
        for (i, (diameter, born)) in [(1, (2.484416, 3.445)), (2, (2.42528, 4.1))] {
            add("packing_diameter", &[i], diameter, "angstrom");
            add("debye_huckel_diameter", &[i], diameter, "angstrom");
            add("born_diameter", &[i], born, "angstrom");
            add("ion_suppression_coefficient", &[i], 7.01, one);
            add("solvation_factor", &[i], 1., one);
        }
        add("solvation_factor", &[0], 1.5, one);
        add("relative_permittivity", &[0], 78.09, one);
        add("ionic_region_relative_permittivity", &[], 8., one);
        add("born_c_dielectric", &[], 0., one);
        add("born_c_shell", &[], 0., one);
    }
    let edges: &[(usize, usize, f64, f64)] = match name {
        "reactive" => {
            add("no_cross_association", &[0, 1], 0., one);
            &[(0, 1, 2500., 0.05), (2, 3, 2500., 0.05)]
        }
        "caloric" => &[
            (0, 1, 2383.4744, 0.118488),
            (0, 3, 2093.8222, 0.1540467874409226),
            (1, 2, 2093.8222, 0.1540467874409226),
            (2, 3, 1804.17, 0.2039),
        ],
        "brine" | "solid" => &[(0, 1, 2425.7, 0.04509)],
        _ => &[],
    };
    if !edges.is_empty() {
        d.association_choice = "general-site".into();
        d.site_component = if salt { vec![0, 0] } else { vec![0, 0, 1, 1] };
        d.site_multiplicity = if name == "caloric" {
            vec![2, 1, 2, 2]
        } else {
            vec![1; d.site_component.len()]
        };
        for &(i, j, e, v) in edges {
            add("association_energy_over_k", &[i, j], e, "kelvin");
            add("association_volume", &[i, j], v, one);
        }
    }
    let calorics = (name == "caloric").then(|| Thermochemistry {
        standard_pressure: 1e5,
        formation_references: vec![None; 2],
        component_intervals: [(30., 1000., 50.), (40., 2000., 70.)]
            .into_iter()
            .map(|(cp, h, s)| {
                vec![IdealInterval {
                    lower: 250.,
                    upper: 350.,
                    lower_inclusive: true,
                    upper_inclusive: true,
                    source_pressure: 1e5,
                    form: "polynomial".into(),
                    coefficients: vec![cp, 0.],
                    anchors: vec![300., h, s],
                }]
            })
            .collect(),
    });
    ModelRecord {
        document: d,
        solver_options: policy::SOLVER_POLICIES.map(|v| v.value),
        calorics,
        ..Default::default()
    }
}

impl Fixture {
    pub fn new(name: &str, x: f64) -> Self {
        let model = model(name);
        let n = model.document.component_ids.len();
        let salt = matches!(name, "brine" | "solid");
        let mut a = DeclaredInputs {
            model: ModelKind::Helmholtz,
            species: (0..n)
                .map(|i| Species {
                    id: format!("s{i}"),
                    charge: if salt { [0, 1, -1][i] } else { 0 },
                    molar_mass_kg_per_mol: model
                        .document
                        .entries
                        .iter()
                        .find(|e| e.field == "molar_mass" && e.index == [i])
                        .map(|e| e.magnitude),
                })
                .collect(),
            specification: Specification {
                temperature: Intensive::Fixed(x),
                pressure: Intensive::Fixed(1e5),
                targets: vec![],
            },
            feed: Feed {
                kind: FeedKind::Amounts,
                values: vec![1. / n as f64; n],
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
                    composition_sum: policy::COMPOSITION_SUM_TOLERANCE.value,
                    reaction_charge: f64::EPSILON.sqrt(),
                    row: policy::EQUILIBRIUM_ROW_RESIDUAL.value,
                },
                packing_floor: policy::PACKING_FRACTION_FLOOR.value,
                packing_ceiling: policy::PACKING_FRACTION_CEILING.value,
                phase_disappearance_amount: policy::PHASE_DISAPPEARANCE_AMOUNT.value,
            },
            limits: Default::default(),
        };
        let mut phases = vec![phase("L", PhaseKind::Liquid, (0..n).collect())];
        match name {
            "bubble" | "boundary" | "loading" | "envelope" => {
                let mut v = phase("V", PhaseKind::Vapor, vec![0, 1]);
                v.amount = AmountKind::Pinned(0.);
                phases.push(v);
                a.specification.pressure = Intensive::Free(Some(1e5));
                if name == "loading" {
                    a.feed.values = vec![1., 0.37]
                }
                if name == "envelope" {
                    a.specification.temperature = Intensive::Free(Some(x));
                    a.specification.pressure = Intensive::Free(Some(1.6e6))
                }
            }
            "critical" | "spinodal" => {
                a.specification.pressure = Intensive::Free(Some(1e6));
                if name == "critical" {
                    a.specification.temperature = Intensive::Free(Some(x))
                }
                a.policy.tolerances.row = 1e-11;
            }
            "binary" => a.specification.pressure = Intensive::Fixed(1e6),
            "donors" => {
                a.specification.temperature = Intensive::Fixed(300.);
                a.feed.values = vec![x, 1. - x];
                phases = (0..2)
                    .map(|i| {
                        let mut p = phase(&format!("P{i}"), PhaseKind::Vapor, vec![i]);
                        p.composition_guess = vec![1.];
                        p
                    })
                    .collect();
            }
            "caloric" => a.feed.values = vec![0.25, 0.75],
            "reactive" => {
                phases = [
                    ("L1", vec![0.05, 0.90, 0.05]),
                    ("L2", vec![0.05, 0.05, 0.90]),
                ]
                .into_iter()
                .map(|(name, g)| {
                    let mut p = phase(name, PhaseKind::Liquid, vec![0, 1, 2]);
                    p.composition_guess = g;
                    p
                })
                .collect();
                a.feed.values = vec![0.05, 0.475, 0.475];
                a.standard_gibbs_j_per_mol = vec![0.; 3];
                a.reactions.push(ReactionSpec {
                    name: "A+B=C".into(),
                    stoichiometry: vec![-1., -1., 1.],
                    law: ReactionLaw::EquilibriumConstant(1.),
                    reference: None,
                });
            }
            "brine" => {
                a.specification.temperature = Intensive::Fixed(300.);
                a.feed.values = vec![0.98, 0.01, x]
            }
            "solid" => {
                // Manufactured constant ln K on the common molality basis.
                a.feed.values = vec![55.508435061791985, 10., 10.];
                a.source_reference = Some(NeutralReference {
                    solvent_index: Some(0),
                    solute_molality_ratios: vec![0., 1., 1.],
                    standard_molality_mol_per_kg: 1.,
                    species_reference: vec![],
                });
                a.solids.push(SolidSpec {
                    dissolution: ReactionSpec {
                        name: "salt".into(),
                        stoichiometry: vec![0., 1., 1.],
                        law: ReactionLaw::Correlation(ReactionLogPolynomial {
                            coefficients: [0.; 6],
                            reference_temperature: x,
                            temperature_min: 250.,
                            temperature_max: 350.,
                            standard_state_id: "molality-infinite-dilution".into(),
                        }),
                        reference: Some(ReactionReference {
                            reference_pressure_pa: Some(1e5),
                            source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
                        }),
                    },
                    amount: AmountKind::Free,
                    molar_volume_m3_per_mol: 2.71e-5,
                    pressure_min_pa: None,
                    pressure_max_pa: None,
                });
            }
            _ => {}
        }
        Self {
            model,
            inputs: a,
            phases,
        }
    }
    pub fn property(&self) -> String {
        PropertyAslRecord {
            model: self.model.clone(),
            ..Default::default()
        }
        .encode()
        .unwrap()
    }
    pub fn controls(&self) -> Vec<Vec<f64>> {
        if self.inputs.solids.is_empty() {
            vec![vec![1., 0., 0.], vec![0., 1., 0.], vec![0., 0., 1.]]
        } else {
            vec![vec![1., 0., 0.], vec![0., 1., 1.]]
        }
    }
    // v9/v10 insert the fixed-TP declaration between the property document and model tail.
    pub fn wire(&self) -> String {
        let a = &self.inputs;
        let solid = !a.solids.is_empty();
        let property = self.property();
        let (_, body) = property.split_once("13:component_ids,").unwrap();
        let (doc, tail) = body
            .strip_suffix("6:solids,1:0,")
            .unwrap()
            .split_once("14:solver_options,")
            .unwrap();
        let mut w = Wire::default();
        w.put(if solid {
            "epcsaft.asl.equilibrium.v10"
        } else {
            "epcsaft.asl.equilibrium.v9"
        });
        w.put("component_ids");
        w.0.push_str(doc);
        w.put("temperature");
        w.number(a.specification.temperature.seed().unwrap());
        w.put("pressure");
        w.number(a.specification.pressure.seed().unwrap());
        w.put("feed_kind");
        w.put("amounts");
        w.put("feed_amounts");
        w.numbers(&a.feed.values);
        w.put("phases");
        w.put(self.phases.len());
        for p in &self.phases {
            w.put(&p.name);
            w.put("liquid");
            w.put(p.support.len());
            for i in &p.support {
                w.put(i)
            }
            w.put(1);
            w.put("free");
            w.number(0.);
            w.numbers(&p.composition_guess);
            w.put(0);
        }
        w.put("reactions");
        w.put(a.reactions.len());
        for r in &a.reactions {
            w.put(&r.name);
            w.numbers(&r.stoichiometry);
            w.put("K");
            let ReactionLaw::EquilibriumConstant(k) = r.law else {
                unreachable!()
            };
            w.number(k);
            w.put(0)
        }
        w.put("standard_gibbs_j_per_mol");
        w.numbers(&a.standard_gibbs_j_per_mol);
        w.put("source_reference");
        w.put(solid as usize);
        if let Some(s) = &a.source_reference {
            w.put(1);
            w.put(s.solvent_index.unwrap());
            w.numbers(&s.solute_molality_ratios);
            w.number(s.standard_molality_mol_per_kg);
            w.put(0);
            w.put("solids");
            w.put(1);
            let solid = &a.solids[0];
            let r = &solid.dissolution;
            w.put(&r.name);
            w.numbers(&r.stoichiometry);
            w.put("correlation");
            let ReactionLaw::Correlation(l) = &r.law else {
                unreachable!()
            };
            let [a, b, c, d, e, f] = l.coefficients;
            for v in [
                a,
                b,
                c,
                d,
                l.reference_temperature,
                l.temperature_min,
                l.temperature_max,
                e,
                f,
            ] {
                w.number(v)
            }
            w.put(&l.standard_state_id);
            w.put(1);
            w.put(1);
            w.number(r.reference.unwrap().reference_pressure_pa.unwrap());
            w.put(0);
            w.number(solid.molar_volume_m3_per_mol);
            w.put(0);
        }
        w.put("topology_declared");
        w.put(1);
        w.put("solver_options");
        w.0.push_str(tail);
        w.put("continuation_options");
        w.number(0.05);
        w.number(0.001);
        w.put(200);
        w.put(5);
        w.put("feed_offset");
        w.numbers(&[0.; 3]);
        w.put("feed_matrix");
        w.put(3);
        let controls = self.controls();
        for i in 0..3 {
            w.numbers(&controls.iter().map(|d| d[i]).collect::<Vec<_>>())
        }
        w.put("anchor_controls");
        w.numbers(&a.feed.values[..controls.len()]);
        w.put("phase_identity");
        w.put(usize::from(!solid));
        w.number(if solid { 0. } else { 0.1 });
        w.0
    }
}

#[derive(Default)]
struct Wire(String);
impl Wire {
    fn put(&mut self, s: impl ToString) {
        let s = s.to_string();
        write!(self.0, "{}:{s},", s.len()).unwrap()
    }
    fn number(&mut self, x: f64) {
        self.put(canonical_hexfloat(x))
    }
    fn numbers(&mut self, x: &[f64]) {
        self.put(x.len());
        for &v in x {
            self.number(v)
        }
    }
}
