//! Protocol-v1 witnesses for the seven electrolyte header operations.
use epcsaft_core::{
    Base, Failure, Jet, Parameters, Scalar, Taylor, WiderFloat,
    implicit::Lanes,
    parameters::*,
    physical_constants::{ANGSTROM_M, NUMBER_DENSITY_PER_ANGSTROM3},
};
use epcsaft_eos::{
    born, charge_graph,
    dielectric::{self, DielectricUseMode},
    dispersion,
    electrolyte::*,
    geometry::Geometry,
    msa::{self, Ion},
};
use epcsaft_oracle::{
    compare::{Expected, Key, Mode, Row},
    protocol::{RequestCase, encode_f64},
    run_suite,
};
use std::{path::PathBuf, sync::Arc};

trait Export: Base {
    fn binary(self) -> f64;
}
impl Export for f64 {
    fn binary(self) -> f64 {
        self
    }
}
impl Export for WiderFloat {
    fn binary(self) -> f64 {
        self.checked_f64().unwrap()
    }
}

struct Fixture {
    op: &'static str,
    name: &'static str,
    basis: &'static str,
    branch: &'static str,
    coords: &'static [&'static str],
    center: Vec<f64>,
}
impl Fixture {
    fn new(op: &'static str, name: &'static str) -> Self {
        let regular = matches!(name, "regular.v1" | "regular_msa.v1");
        let interval = name == "interval.v1";
        let branch = if regular {
            "regular"
        } else if interval {
            "interval"
        } else {
            "state"
        };
        let (basis, coords, center): (&str, &[&str], _) = match op {
            "charge_response" => (
                "direct",
                &["k", "t", "d0", "d1", "x", "length", "inverse"],
                vec![
                    0.17,
                    0.7,
                    3.,
                    4.,
                    if name == "insertion.v1" { 0. } else { 0.2 },
                    7.,
                    0.19,
                ],
            ),
            "pair_strength" => (
                "direct",
                &["b", "a", "length", "inverse", "coupling", "g", "d0", "d1"],
                vec![
                    if name == "outside.v1" {
                        30f64.next_up()
                    } else {
                        7.
                    },
                    4.25,
                    7.14,
                    0.16,
                    0.003,
                    1.25,
                    4.75,
                    5.,
                ],
            ),
            "primitive_field" => (
                "direct",
                &["length", "n0", "d0", "n1", "d1"],
                vec![7.14, 0.0002, 4.2, 0.0004, 3.1],
            ),
            "mixing_energy" if matches!(name, "join.v1" | "smooth.v1") => (
                "tvn",
                &["T", "V", "n0", "n1", "n2", "n3"],
                vec![
                    298.15,
                    1. / if name == "join.v1" { 103. } else { 104. },
                    0.875,
                    0.025,
                    0.025,
                    0.075,
                ],
            ),
            "mixing_energy" => (
                "direct",
                &[
                    "T", "rho", "x0", "x1", "x2", "x3", "theta", "psi", "y", "u", "slope", "I",
                    "d1", "d2", "ratio", "zeta2", "eta",
                ],
                vec![
                    298.15,
                    18000.,
                    0.875,
                    0.025,
                    0.025,
                    0.075,
                    -0.2,
                    0.02,
                    if name == "liquid.v1" { 0.3 } else { 3. },
                    0.63,
                    0.39,
                    0.5,
                    2.5,
                    3.,
                    0.34,
                    0.06,
                    0.18,
                ],
            ),
            _ => (
                "trhox",
                &[
                    "T",
                    "rho",
                    "x0",
                    "x1",
                    "x2",
                    "x3",
                    "d",
                    "alpha",
                    "coefficient",
                ],
                vec![
                    if interval { 900. } else { 320. },
                    if interval { 50000. } else { 9000. },
                    if regular { 0.6 } else { 0.4 },
                    if regular { 0.4 } else { 0.3 },
                    if regular { 0. } else { 0.2 },
                    if regular { 0. } else { 0.1 },
                    3.2,
                    5.,
                    0.02,
                ],
            ),
        };
        Self {
            op,
            name,
            basis,
            branch,
            coords,
            center,
        }
    }
}

fn solution<S: Scalar>(name: &str, v: &[S]) -> Parameters<S> {
    use PermittivityForm::*;
    let c = S::from_f64;
    let form = match name {
        "eps.v2" => ComponentMixing,
        "eps.v3" => DensityTemperature,
        "eps.v4" => DipolarPerturbation,
        "eps.v5" => SolventMoleWeighting,
        "eps.v6" | "interval.v1" => DensityTemperatureIonSuppression,
        "eps.v7" => DensityTemperatureSusceptibilitySuppression,
        "eps.v8" => SolventVolumeWeighting,
        "eps.v9" => DensityTemperatureArithmetic,
        "eps.v10" => FullSpeciesMoleWeighting,
        "eps.v11" => SolventVolumeWeightingIonSuppression,
        "eps.v12" | "direct.v1" | "common.v1" => LocalFieldDensity,
        "eps.v13" | "shell.v1" | "local.v1" => LocalFieldDensityIonSuppression,
        _ => IonSuppression,
    };
    let mut f = FixedParameters {
        charge_number: vec![0, 0, 1, -2],
        molar_mass_kg_per_mol: vec![0.018, 0.046, 0.023, 0.071],
        relative_permittivity: vec![70., 55., 12., 18.],
        permittivity_term_component: vec![0, 1],
        permittivity_term_power: vec![1, 2],
        permittivity_reference_temperature_k: vec![300.; 4],
        permittivity_solvent: vec![1, 1, 0, 0],
        permittivity_solvent_normalized: true,
        solvent_molar_volume_m3_per_mol: vec![0.000018, 0.000058, 0., 0.],
        ion_solvent_suppression_coefficient: vec![1.5; 16],
        dipole_scaling_dipole_unit2: vec![1., 2., 0., 0.],
        polarizability_scaling_angstrom3: vec![1.1, 1.5, 0., 0.],
        correlation_integral_parameter: vec![0.2, 0.5, 0., 0.],
        permittivity_form: form.into(),
        local_field_order: vec![0, 1, 2, 3],
        local_field_reduction: if matches!(name, "shell.v1" | "common.v1" | "eps.v13") {
            LocalFieldReduction::CommonReducedDensity
        } else {
            LocalFieldReduction::PartialDensity
        },
        local_field_orientation_law: vec![
            OrientationLaw::WaterReference,
            OrientationLaw::LogReducedDensity,
            OrientationLaw::None,
            OrientationLaw::None,
        ],
        local_field_dipole: vec![6.138e-30, 4e-30, 0., 0.],
        local_field_polarizability: vec![1.636e-40, 2e-40, 0., 0.],
        local_field_reducing_volume: vec![0.000018, 0.000058, 0., 0.],
        local_field_b: vec![0., 0.4, 0., 0.],
        local_field_d: vec![0., -0.12, 0., 0.],
        local_field_e: vec![0., 0.2, 0., 0.],
        local_field_reference_temperature: vec![300.; 4],
        local_field_cross_even: vec![0.; 16],
        local_field_cross_odd: vec![0.; 16],
        local_field_suppression_volume: vec![0.0001; 16],
        electrolyte_form: if matches!(name, "primitive.v1" | "regular_msa.v1") {
            ElectrolyteForm::MsaCharging
        } else {
            ElectrolyteForm::ScreeningCharging
        }
        .into(),
        solvation_factor: vec![1.2, 0.8, 1.1, 1.3],
        charging_c_shell: 1.,
        charging_work_form: match name {
            "direct.v1" => ChargingWorkForm::DirectGasSafe,
            "shell.v1" => ChargingWorkForm::C1Shell,
            _ => ChargingWorkForm::Legacy,
        },
        charging_shell_loading_volume: vec![0.0002; 16],
        charging_shell_thickness: vec![0.5; 16],
        charging_shell_dielectric_fraction: 0.35,
        ..Default::default()
    };
    f.local_field_cross_even[1] = 0.04;
    f.local_field_cross_odd[1] = -0.03;
    f.charging_shell_thickness[9] = 1.5;
    Parameters {
        fixed: Arc::new(f),
        permittivity_term_coefficient: vec![v[8], c(-0.01)],
        ion_suppression_coefficient: vec![S::ZERO, S::ZERO, v[7], c(8.)],
        dielectric_volume_m3_per_mol: vec![c(0.00015), c(0.00025), S::ZERO, S::ZERO],
        dielectric_temperature_k: vec![c(450.), c(600.), S::ZERO, S::ZERO],
        screening_diameter_angstrom: vec![S::ZERO, S::ZERO, v[6], c(3.9)],
        msa_diameter_angstrom: vec![S::ZERO, S::ZERO, v[6], c(4.2)],
        contact_distance_angstrom: vec![S::ZERO, c(4.25), c(4.25), S::ZERO],
        charging_diameter_angstrom: vec![S::ZERO, S::ZERO, v[6], c(5.1)],
        ionic_region_relative_permittivity: c(15.),
        charging_c_dielectric: S::ONE,
        ..Default::default()
    }
}

fn join_parameters<S: Scalar>() -> Parameters<S> {
    let mut p = Parameters {
        cation_pair_mixing: vec![S::from_f64(-0.2)],
        cation_triple_mixing: vec![S::from_f64(0.02)],
        ..Default::default()
    };
    let fixed = Arc::make_mut(&mut p.fixed);
    fixed.molar_mass_kg_per_mol = vec![0.0180153, 0.00694, 0.024305, 0.035453];
    fixed.charge_number = vec![0, 1, 2, -1];
    fixed.cation_mixing = vec![IonMixing {
        participants: [0, 1, 2, -1],
        kernel: IonMixingKernel::L,
        form: ElectrostaticMixing::None,
        counter_ions: vec![3],
        reference_density_kg_per_m3: 1.6236289125000003,
        ..Default::default()
    }];
    p
}
fn mixing_order(f: &Fixture) -> usize {
    let p = join_parameters();
    let total = f.center[2..].iter().sum::<f64>();
    let x = f.center[2..].iter().map(|n| n / total).collect::<Vec<_>>();
    mixing_energy_order(f.center[0], total / f.center[1], &x, &p, 0.)
}

type Values<S> = Vec<(String, S, &'static str)>;
fn values<S: Lanes>(f: &Fixture, v: &[S], order: usize) -> Result<Values<S>, Failure> {
    let c = S::from_f64;
    let mut rows = vec![];
    let mut add =
        |key: &str, value: S, unit: &'static str| rows.push((key.to_owned(), value, unit));
    let name = f.name;
    match f.op {
        "charge_response" => {
            let chain = ChargeChain {
                component: 1,
                denominator: 3.,
                centers: vec![
                    ChargeCenter {
                        row: 0,
                        numerator: 2.,
                        gaussian_width: Some(0.2),
                    },
                    ChargeCenter {
                        row: 1,
                        numerator: -1.,
                        gaussian_width: Some(0.3),
                    },
                ],
                links: vec![ChargeLink {
                    length: 1.7,
                    charged_bond: Some(SegmentBond {
                        first: 0,
                        second: 1,
                        count: 1.,
                    }),
                }],
            };
            let mut p = Parameters::default();
            let fixed = Arc::make_mut(&mut p.fixed);
            fixed.charge_number = vec![0, 1];
            fixed.charge_graph = Some(Arc::new(ChargeGraph {
                energy: ChargeEnergy::ChargedHardChain,
                chains: vec![chain.clone()],
            }));
            charge_graph::charge_admissible(fixed, &[1. - f.center[4], f.center[4]], order, None)?;
            let (h, w) = charge_graph::link_response(v[1]);
            add("link_h", h, "1");
            add("link_v", w, "1");
            add("omega", charge_graph::chain_form_factor(&chain, v[0]), "1");
            let mut contacts = vec![];
            charge_graph::charged_contacts(&p, &[S::ONE - v[4], v[4]], &v[2..4], &mut contacts);
            add("distance.0", contacts[0].distance, "A");
            add("weight.0", contacts[0].weight, "1");
            add(
                "bond_energy",
                charge_graph::charged_bond_energy(&contacts, v[5], v[6], name == "chain_msa.v1"),
                "1",
            );
            if order == 0 {
                add("charge_status", S::ONE, "1");
            }
        }
        "primitive_field" => {
            let ions = [
                Ion {
                    n: v[1],
                    d: v[2],
                    z: c(2.),
                },
                Ion {
                    n: v[3],
                    d: v[4],
                    z: -S::ONE,
                },
            ];
            let mut work = msa::PrimitiveWork::default();
            let field = msa::primitive(v[0], &ions, &mut work)?;
            add("gamma", field.gamma, "per_A");
            add("coupling", field.coupling, "per_A2");
            add("density", field.density, "per_A3");
            add("field_residual", work.residual, "per_A");
            if order == 0 {
                add("field_slope", S::constant(work.root.unwrap().slope), "1");
            }
        }
        "pair_strength" => {
            add("volume", pair_volume(v[0], v[1])?, "A3");
            let mut p = Parameters {
                contact_distance_angstrom: vec![S::ZERO, v[1], v[1], S::ZERO],
                msa_diameter_angstrom: vec![v[6], if name == "paired.v1" { v[6] } else { v[7] }],
                ..Default::default()
            };
            let fixed = Arc::make_mut(&mut p.fixed);
            fixed.charge_number = vec![2, -2];
            fixed.site_component = vec![0, 1];
            fixed.electrolyte_form = match name {
                "paired.v1" => ElectrolyteForm::SymmetricBiMsa,
                "primitive.v1" => ElectrolyteForm::Msa,
                _ => ElectrolyteForm::Screening,
            }
            .into();
            let field = Screening {
                length: v[2],
                inverse: v[3],
                coupling: v[4],
                ..Default::default()
            };
            add("strength.1", pair_strength(&field, v[5], &[], &p, 1)?, "A3");
        }
        "mixing_energy" if f.basis == "tvn" => {
            let cap = mixing_order(f);
            if order > cap {
                return Err(Failure::Unavailable {
                    order,
                    cause: "EnergyOrderUnavailable".into(),
                });
            }
            if order == 0 {
                add("maximum_energy_order", c(cap as f64), "1");
            } else {
                let p = join_parameters();
                let total = v[2..].iter().fold(S::ZERO, |sum, &n| sum + n);
                let g = Geometry {
                    t: v[0],
                    rho: total / v[1],
                    x: v[2..].iter().map(|&n| n / total).collect(),
                    ..Default::default()
                };
                let inputs = MixingInputs {
                    g: &g,
                    p: &p,
                    length_m: S::ZERO,
                };
                add(
                    "cation_mixing",
                    dispersion::cation_mixing(
                        g.t,
                        &g.x,
                        &p,
                        &g,
                        |i, k, m| mixing_record(i, k, m, &inputs),
                        |i, s, m| unequal_increment(i, s, m, &inputs),
                    )?,
                    "1",
                );
            }
        }
        "mixing_energy" => {
            let mut p = Parameters {
                cation_pair_mixing: vec![v[6]],
                cation_triple_mixing: vec![v[7]],
                ..Default::default()
            };
            let fixed = Arc::make_mut(&mut p.fixed);
            fixed.molar_mass_kg_per_mol = vec![0.01801528, 0.00694, 0.024305, 0.035453];
            fixed.charge_number = vec![0, 1, 2, -1];
            fixed.cation_mixing = vec![IonMixing {
                participants: [0, 1, 2, -1],
                form: ElectrostaticMixing::Local,
                kernel: if name == "liquid.v1" {
                    IonMixingKernel::L
                } else {
                    IonMixingKernel::X
                },
                contact: if name == "contact.v1" {
                    IonMixingContact::Additive
                } else {
                    IonMixingContact::Unity
                },
                reference_density_kg_per_m3: 500.,
                reference_packing_fraction: 0.24,
                counter_ions: vec![3],
                ..Default::default()
            }];
            let g = Geometry {
                t: v[0],
                rho: v[1],
                x: v[2..6].to_vec(),
                d: vec![c(3.), v[12], v[13], c(3.)],
                ratio: v[14],
                zeta: [S::ZERO, S::ZERO, v[15], v[16]],
                eta: v[16],
                ..Default::default()
            };
            let inputs = MixingInputs {
                p: &p,
                g: &g,
                length_m: screening_length(g.t, c(78.09)) * c(ANGSTROM_M),
            };
            let energy = dispersion::cation_mixing(
                g.t,
                &g.x,
                &p,
                &g,
                |i, k, m| mixing_record(i, k, m, &inputs),
                |i, s, m| unequal_increment(i, s, m, &inputs),
            )?;
            add("cation_mixing", energy, "1");
            add(
                "integral",
                scaled_mixing_integral(v[8], name == "contact.v1"),
                "1",
            );
            let (pair, triple) = liquid_kernels(v[9]);
            add("liquid_pair", pair, "1");
            add("liquid_triple", triple, "1");
            add(
                "unequal_increment",
                unequal_increment(0, v[10], v[11], &inputs)?,
                "1",
            );
        }
        _ => {
            let p = solution(name, v);
            let g = Geometry {
                t: v[0],
                rho: v[1],
                r: v[1] * c(NUMBER_DENSITY_PER_ANGSTROM3),
                x: v[2..6].to_vec(),
                ..Default::default()
            };
            if f.op == "screening_energy" {
                let field = prepare_screening(
                    &g,
                    &p,
                    &f.center[2..6],
                    f.branch == "regular",
                    &mut Default::default(),
                )?;
                add("epsilon", field.epsilon, "1");
                add("susceptibility", field.susceptibility, "1");
                add("screening", field.screening, "1");
                add("length", field.length, "A");
                add("inverse", field.inverse, "per_A");
                add("coupling", field.coupling, "per_A2");
            } else {
                let mode = if f.branch == "interval" {
                    DielectricUseMode::Interval
                } else {
                    DielectricUseMode::State
                };
                let response =
                    dielectric::response(g.t, g.rho, &g.x, &p, mode, &mut Default::default())?;
                if f.op == "charging_energy" {
                    add("charging", born::charging_work(&g, &p, &response)?, "1");
                } else {
                    add("epsilon", response.epsilon, "1");
                    add("susceptibility", response.susceptibility, "1");
                    if name == "eps.v1" {
                        for (i, value) in dielectric::component_values(g.t, &p)
                            .into_iter()
                            .enumerate()
                        {
                            add(&format!("component_epsilon.{i}"), value, "1");
                        }
                    }
                }
            }
        }
    }
    Ok(rows)
}

// Dimensionless directions. For regular faces move the two absent ions at
// first order. The joint seed on labels 0 and 1 exercises nonlinear lifting.
fn seeds(f: &Fixture, mode: &str, order: usize) -> Vec<f64> {
    if order == 6 {
        return vec![];
    }
    let mixed = mode == "mixed";
    let mut seeds = Vec::new();
    for k in 1..=if mixed { (1usize << order) - 1 } else { order } {
        for (i, &center) in f.center.iter().enumerate() {
            let scale = match f.coords[i] {
                "x0" => -0.09375,
                "x1" => 0.03125,
                "x2" => 0.0390625,
                "x3" => 0.0234375,
                "x" => 0.0625,
                _ => center * (if i % 2 == 0 { 0.125 } else { -0.0625 }),
            };
            let seed = if f.basis == "tvn" {
                if i == 2 && k.is_power_of_two() {
                    center
                } else {
                    0.
                }
            } else if mixed && k.is_power_of_two() {
                let label = k.trailing_zeros() as usize;
                scale
                    * if (i + label).is_multiple_of(3) {
                        0.5
                    } else {
                        1.
                    }
            } else if !mixed && k == 1 {
                scale
            } else if k == if mixed { 3 } else { 2 } {
                scale * 0.03125
            } else {
                0.
            };
            seeds.push(seed);
        }
    }
    seeds
}
fn case<S: Lanes>(f: &Fixture, base: &str, mode: &str, order: usize) -> RequestCase
where
    S::Real: Export,
{
    let id = format!("{}.{}.{base}.{mode}.{order}", f.op, f.name);
    let fingerprint = f
        .center
        .iter()
        .fold(f.name.to_string(), |s, &v| s + "." + &encode_f64(v));
    let mut payload = vec![
        f.name.into(),
        fingerprint,
        f.basis.into(),
        f.branch.into(),
        base.into(),
        mode.into(),
        order.to_string(),
        f.coords.len().to_string(),
    ];
    payload.extend(f.coords.iter().map(|s| s.to_string()));
    let labels = (0..order).map(|j| j.to_string()).collect::<Vec<_>>();
    let indices = if order == 0 {
        "-".into()
    } else {
        labels.join(".")
    };
    payload.push(order.to_string());
    payload.extend(labels);
    let seeds = seeds(f, mode, order);
    payload.push(seeds.len().to_string());
    payload.extend(seeds.iter().copied().map(encode_f64));
    let mut v = f
        .center
        .iter()
        .copied()
        .map(S::from_f64)
        .collect::<Vec<_>>();
    for (k, row) in seeds.chunks_exact(v.len()).enumerate() {
        for (a, &b) in v.iter_mut().zip(row) {
            a.set(k + 1, S::Real::from_f64(b))
        }
    }
    let key = |name: String, unit: &str| Key {
        case: id.clone(),
        observable: name,
        unit: unit.into(),
        indices: indices.clone(),
        order: order as u8,
    };
    let result = if order == 6 {
        Err(Failure::Unavailable {
            order,
            cause: "order_limit".into(),
        })
    } else {
        values(f, &v, order)
    };
    let rows = match result {
        Ok(rows) => rows
            .into_iter()
            .map(|(name, value, unit)| {
                let mixed = mode == "mixed";
                let lane = if mixed { (1 << order) - 1 } else { order };
                let factor = if mixed {
                    1
                } else {
                    (1..=order).product::<usize>()
                };
                let number = (value.get(lane) * S::Real::from_f64(factor as f64)).binary();
                let exact = matches!(
                    name.as_str(),
                    "charge_status" | "maximum_energy_order" | "distance.0"
                ) || (order == 0
                    && matches!(name.as_str(), "component_epsilon.2" | "component_epsilon.3"));
                let mut row = Expected::new(
                    Row {
                        key: key(name, unit),
                        value: Some(number),
                        cause: "-".into(),
                    },
                    if exact {
                        Mode::ExactBits
                    } else {
                        Mode::Relative1e12
                    },
                );
                // The defining residual is identically zero. Scale in inverse
                // angstroms by the unscreened field at this composition.
                if row.candidate.key.observable == "field_residual" {
                    row.natural_scale = Some(
                        (std::f64::consts::PI * f.center[0] * (4. * f.center[1] + f.center[3]))
                            .sqrt(),
                    );
                }
                // Full-species weighting is cubic in these inputs (x*T² or
                // x*coefficient*T). Only labels 0 and 1 share a joint seed,
                // so its fifth mixed action vanishes. Scale cancellation in
                // the signed projection by the central mixture permittivity.
                if f.name == "eps.v10"
                    && mixed
                    && order == 5
                    && row.candidate.key.observable == "epsilon"
                {
                    row.natural_scale = Some(0.4 * 70.4 + 0.3 * 51. + 0.2 * 12. + 0.1 * 18.);
                }
                if base == "f64" && matches!(order, 4 | 5) && !exact {
                    let mut replay = row.candidate.key.clone();
                    replay.case = id.replace(".f64.", ".wide.");
                    row.replays.push(replay);
                }
                row
            })
            .collect::<Vec<_>>(),
        Err(e) => {
            let (observable, unit, cause) = match e {
                Failure::Domain(_) if f.name == "outside.v1" => ("volume", "A3", "pair_domain"),
                Failure::Unavailable { order: 6, .. } => ("charging", "1", "order_limit"),
                Failure::Unavailable { cause, .. } if cause == "EnergyOrderUnavailable" => {
                    ("cation_mixing", "1", "EnergyOrderUnavailable")
                }
                Failure::Unavailable { cause, .. } if cause == "IonicInsertion" => {
                    ("charge_status", "1", "IonicInsertion")
                }
                _ => panic!("{id}: {e}"),
            };
            vec![Expected::new(
                Row {
                    key: key(observable.into(), unit),
                    value: None,
                    cause: cause.into(),
                },
                Mode::ExactBits,
            )]
        }
    };
    payload.push(rows.len().to_string());
    payload.extend(rows.iter().map(|r| r.candidate.key.observable.clone()));
    RequestCase {
        id,
        op: f.op.into(),
        payload,
        rows,
    }
}

fn manifest<B: Export + Lanes<Real = B>>(base: &str, cases: &mut Vec<RequestCase>) {
    for (op, names) in [
        ("charge_response", &["chain.v1", "chain_msa.v1"][..]),
        (
            "dielectric_response",
            &[
                "eps.v1",
                "eps.v2",
                "eps.v3",
                "eps.v4",
                "eps.v5",
                "eps.v6",
                "eps.v7",
                "eps.v8",
                "eps.v9",
                "eps.v10",
                "eps.v11",
                "eps.v12",
                "eps.v13",
                "interval.v1",
                "common.v1",
            ],
        ),
        ("charging_energy", &["legacy.v1", "direct.v1", "shell.v1"]),
        (
            "screening_energy",
            &[
                "dilute.v1",
                "primitive.v1",
                "regular.v1",
                "regular_msa.v1",
                "local.v1",
            ],
        ),
        ("pair_strength", &["dilute.v1", "primitive.v1", "paired.v1"]),
        ("primitive_field", &["ions.v1"]),
        ("mixing_energy", &["liquid.v1", "contact.v1"]),
    ] {
        for &name in names {
            let f = Fixture::new(op, name);
            cases.push(case::<B>(&f, base, "value", 0));
            for order in 1..=5 {
                cases.push(case::<Taylor<B, 6>>(&f, base, "series", order));
                cases.push(case::<Jet<B, 32>>(&f, base, "mixed", order));
            }
        }
    }
    for (op, name) in [
        ("pair_strength", "outside.v1"),
        ("mixing_energy", "join.v1"),
        ("mixing_energy", "smooth.v1"),
    ] {
        cases.push(case::<B>(&Fixture::new(op, name), base, "value", 0));
    }
    for name in ["join.v1", "smooth.v1"] {
        for order in [4, 5] {
            cases.push(case::<Jet<B, 32>>(
                &Fixture::new("mixing_energy", name),
                base,
                "mixed",
                order,
            ));
        }
    }
    cases.push(case::<Jet<B, 4>>(
        &Fixture::new("charge_response", "insertion.v1"),
        base,
        "mixed",
        2,
    ));
    cases.push(case::<B>(
        &Fixture::new("charging_energy", "shell.v1"),
        base,
        "mixed",
        6,
    ));
}

#[test]
fn electrolyte_headers() {
    let mut cases = vec![];
    manifest::<f64>("f64", &mut cases);
    manifest::<WiderFloat>("wide", &mut cases);
    let path = PathBuf::from(std::env::var_os("EPCSAFT_RUST_ORACLE_BIN").unwrap());
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../../../build/test-results/rust-oracle/electrolyte");
    assert!(
        run_suite(&path, &dir, &cases).unwrap(),
        "see {}",
        dir.display()
    );
}
