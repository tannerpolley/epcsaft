//! Independent protocol-v1 manifest for the seven neutral header operations.
use epcsaft_core::{
    Base, Failure, Jet, Parameters, Scalar, Taylor, WiderFloat,
    implicit::Lanes,
    parameters::{IonMixing, TemperatureLaw},
};
use epcsaft_eos::{
    dispersion,
    geometry::{self, Geometry, Mode},
    hard_chain,
    ideal::{self, Anchor, Correlation, Form, Interval},
    multipole,
};
use epcsaft_oracle::{
    compare::{Expected, Key, Mode as Comparison, Row},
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
    axis: Option<usize>,
    reverse: bool,
}
impl Fixture {
    fn new(op: &'static str, name: &'static str) -> Self {
        let (basis, coords, center): (&str, &[&str], _) = match op {
            _ if name == "gradient.v1" => (
                "trhox",
                &["T", "rho", "x0", "x1"],
                vec![300., 12000., 0.4, 0.6],
            ),
            "neutral_mechanical" => ("tvn", &["V", "n0", "n1", "rho0"], vec![0.001, 0.4, 0.6, 1.]),
            "neutral_thermal" => ("direct", &["T"], vec![330.]),
            "neutral_mixing" => (
                "tvn",
                &["n0", "n1", "n2", "n3", "theta", "psi"],
                vec![
                    if name == "dry.v1" { 0. } else { 50. },
                    0.2,
                    0.4,
                    1.,
                    -0.2,
                    0.02,
                ],
            ),
            _ => (
                if name == "vacuum.v1" {
                    "vacuum"
                } else {
                    "trhox"
                },
                &[
                    "T",
                    "rho",
                    "x0",
                    "x1",
                    "m0",
                    "sigma0",
                    "e0",
                    "k",
                    "l",
                    "mu",
                    "q",
                    "dq",
                    "amplitude",
                    "law",
                    "weight",
                    "slope",
                ],
                vec![
                    330.,
                    match name {
                        "vacuum.v1" => 0.,
                        "packed.v1" => 1e6,
                        _ => 8000.,
                    },
                    if name == "face.v1" { 1. } else { 0.2 },
                    if name == "face.v1" { 0. } else { 0.8 },
                    1.25,
                    3.2,
                    220.,
                    0.03,
                    0.01,
                    1.5,
                    3.1,
                    0.08,
                    0.04,
                    0.12,
                    0.3,
                    4.,
                ],
            ),
        };
        Self {
            op,
            name,
            axis: None,
            reverse: false,
            basis,
            branch: if op == "neutral_thermal" {
                "interval"
            } else {
                "state"
            },
            coords,
            center,
        }
    }
    fn heat(&self) -> Correlation {
        let r = Anchor {
            t: 300.,
            h: 123.,
            s: 5.,
        };
        let form = match self.name.as_bytes()[7] {
            b'0' => Form::Polynomial(vec![30., 0.04, -0.0001, 0.000001], r),
            b'1' => Form::ScaledTemperatureEight([28., 3., -1., 0.7, 0.1, 2., 4., 1.], 1000.),
            b'2' => Form::DimensionlessSeven([3., 0.002, -1e-6, 3e-9, 2e-12, 11., 4.]),
            b'3' => Form::DimensionlessNine([30., 8., 3., 0.002, -1e-6, 3e-9, 2e-12, 11., 4.]),
            b'4' => Form::OscillatorSum(vec![8.3, 3., 2., 500., 1., 1200.], r),
            b'5' => Form::ScaledPolynomial([28., 75., 450., 0.2, -0.3, 0.1, 0.4], r),
            b'6' => Form::HyperbolicFive([25., 8., 320., 3., 160.], r),
            _ => unreachable!(),
        };
        Correlation {
            form,
            source_pressure: 1e5,
        }
    }
}
fn binary<S: Scalar>(v: &[S]) -> Parameters<S> {
    let c = S::from_f64;
    let mut p = Parameters {
        segment_count: vec![v[4], c(1.75)],
        sigma_constant: vec![v[5], c(3.9)],
        dispersion_energy_over_k: vec![v[6], c(270.)],
        k_ij: vec![S::ZERO, v[7], v[7], S::ZERO],
        l_ij: vec![S::ZERO, v[8], v[8], S::ZERO],
        k_ij_reciprocal_temperature_slope: vec![S::ZERO, v[15], v[15], S::ZERO],
        sigma_term_amplitude: vec![v[12]],
        temperature_law_coefficient: vec![v[13]],
        pathway_weight: vec![v[14], c(0.1), c(0.2)],
        dipole_moment_dipole_unit: vec![v[9], S::ZERO],
        quadrupole_moment_dipole_unit_angstrom: vec![S::ZERO, v[10]],
        k_ij_mu_q: vec![S::ZERO, v[11], v[11], S::ZERO],
        ..Default::default()
    };
    let f = Arc::make_mut(&mut p.fixed);
    f.charge_number = vec![0, 0];
    f.k_ij_reference_temperature_k = vec![0., 300., 300., 0.];
    f.sigma_term_component = vec![0];
    f.sigma_term_exponent = vec![-0.001];
    f.temperature_law_reference_k = vec![300.];
    f.temperature_law_term_law = vec![0];
    f.temperature_law_term_power = vec![0];
    f.temperature_law_slot = vec![[TemperatureLaw::KijComplement as i32, 1, 0]];
    f.pathway_loading = [1, 0];
    f.dipole_count = vec![1., 0.];
    f.quadrupole_count = vec![0., 1.];
    f.k_ij_mu_q_declared = vec![0, 1, 1, 0];
    p
}
type Values<S> = Vec<(String, S, &'static str)>;
fn values<S: Lanes>(f: &Fixture, v: &[S], central: bool) -> Result<Values<S>, Failure>
where
    S::Real: Export,
{
    let mut out = vec![];
    let mut add = |name: &str, value: S, unit| out.push((name.to_owned(), value, unit));
    match f.op {
        "neutral_mechanical" => {
            add(
                "mechanical",
                ideal::mechanical(&v[1..3], v[0], v[3], true)?,
                "mol",
            );
            if central {
                add("chart", S::ONE, "1")
            }
        }
        "neutral_thermal" => {
            let intervals = [Interval {
                lower: 200.,
                upper: 600.,
                lower_inclusive: true,
                upper_inclusive: true,
                correlation: f.heat(),
            }];
            ideal::validate_intervals(&intervals)?;
            let selected = ideal::interval(&intervals, v[0].center().binary()).unwrap();
            if central {
                let index = intervals
                    .iter()
                    .position(|i| std::ptr::eq(i, selected))
                    .unwrap();
                add("interval", S::from_f64(index as f64), "1")
            }
            let h = ideal::thermal(&selected.correlation, v[0], 2e5)?;
            add("cp", h.cp, "J_per_mol_K");
            add("h", h.h, "J_per_mol");
            add("s", h.s, "J_per_mol_K");
        }
        "neutral_mixing" => {
            let mut p = Parameters {
                cation_pair_mixing: vec![v[4]],
                cation_triple_mixing: vec![v[5]],
                ..Default::default()
            };
            let fixed = Arc::make_mut(&mut p.fixed);
            fixed.molar_mass_kg_per_mol = vec![0.018, 0.00694, 0.024305, 0.035453];
            fixed.charge_number = vec![0, 1, 2, -1];
            fixed.cation_mixing = vec![IonMixing::new(0, 1, 2, 3)];
            let total = v[0] + v[1] + v[2] + v[3];
            let x = v[..4].iter().map(|&n| n / total).collect::<Vec<_>>();
            let energy = dispersion::cation_mixing(
                S::from_f64(298.15),
                &x,
                &p,
                &Geometry::default(),
                |_, _, _| unreachable!(),
                |_, _, _| unreachable!(),
            )?;
            add("cation_mixing", energy, "1");
            add("extensive", total * energy, "mol");
            if central {
                add(
                    "dry",
                    S::from_f64(f64::from(p.fixed.cation_mixing[0].dry(&x))),
                    "1",
                )
            }
        }
        _ => {
            let p = if f.name == "gradient.v1" {
                let c = S::from_f64;
                let mut p = Parameters {
                    segment_count: vec![S::ONE, c(2.457)],
                    sigma_constant: vec![c(3.7039), c(3.6184)],
                    dispersion_energy_over_k: vec![c(150.03), c(267.11)],
                    k_ij: vec![S::ZERO; 4],
                    l_ij: vec![S::ZERO; 4],
                    ..Default::default()
                };
                Arc::make_mut(&mut p.fixed).charge_number = vec![0; 2];
                p
            } else {
                binary(v)
            };
            let t = v[0];
            let x = &v[2..4];
            let mut g = Geometry::default();
            geometry::prepare(
                t,
                v[1],
                x,
                &p,
                if f.basis == "vacuum" {
                    Mode::Vacuum
                } else {
                    Mode::Physical
                },
                &mut g,
            )?;
            match f.op {
                "neutral_geometry" => {
                    for i in 0..4 {
                        add(&format!("M.{i}"), g.m_moments[i], ["1", "A", "A2", "A3"][i]);
                        add(
                            &format!("zeta.{i}"),
                            g.zeta[i],
                            ["per_A3", "per_A2", "per_A", "1"][i],
                        );
                    }
                    add("law.0", g.laws[0], "1");
                    for i in 0..2 {
                        add(&format!("sigma.{i}"), g.sigma[i], "A");
                        add(&format!("d.{i}"), g.d[i], "A");
                        add(&format!("weight.{i}"), g.pathway_weights.unwrap()[i], "1");
                        for j in 0..2 {
                            add(
                                &format!("k.{i}.{j}"),
                                dispersion::correction(t, &p, &g, i, j)?,
                                "1",
                            );
                            add(
                                &format!("l.{i}.{j}"),
                                geometry::pair_correction(
                                    TemperatureLaw::Lij,
                                    i,
                                    j,
                                    t,
                                    &p,
                                    &g.laws,
                                )?,
                                "1",
                            );
                            if central {
                                add(
                                    &format!("excluded.{i}.{j}"),
                                    S::from_f64(f64::from(dispersion::excluded(&p, i, j))),
                                    "1",
                                )
                            }
                        }
                    }
                }
                "neutral_chain" => {
                    add("hard_chain", hard_chain::evaluate(x, &p, &g)?.chain, "1");
                    for i in 0..2 {
                        for j in 0..2 {
                            let h = if i == j {
                                g.d[i] / S::from_f64(2.)
                            } else {
                                g.d[i] * g.d[j] / (g.d[i] + g.d[j])
                            };
                            add(
                                &format!("contact_departure.{i}.{j}"),
                                hard_chain::contact_departure(h, g.zeta[2], g.eta),
                                "1",
                            );
                        }
                    }
                }
                "neutral_dispersion" => {
                    let (a, b) = dispersion::coefficients(g.mean_count);
                    for i in 0..7 {
                        add(&format!("a.{i}"), a[i], "1");
                        add(&format!("b.{i}"), b[i], "1")
                    }
                    let d = dispersion::evaluate(t, x, &p, &g)?;
                    add("first", d.first, "A3");
                    add("second", d.second, "A3");
                    add("dispersion", d.energy, "1");
                }
                "neutral_polar" => {
                    let terms = multipole::evaluate(t, x, &p, &g, &mut Default::default())?;
                    for (key, term) in [("dd", terms.dd), ("qq", terms.qq), ("dq", terms.dq)] {
                        add(&format!("{key}.a2"), term.a2, "1");
                        add(&format!("{key}.a3"), term.a3, "1");
                        add(&format!("{key}.value"), term.value, "1");
                    }
                    add("total", terms.total(), "1");
                }
                _ => unreachable!(),
            }
        }
    }
    Ok(out)
}

fn seeds(f: &Fixture, mode: &str, order: usize) -> Vec<f64> {
    if order == 6 {
        return vec![];
    }
    let mixed = mode == "mixed";
    let mut seeds = vec![];
    for k in 1..=if mixed { (1usize << order) - 1 } else { order } {
        for (i, &center) in f.center.iter().enumerate() {
            let scale = match f.coords[i] {
                "rho" => 1000.,
                "T" => 40.,
                "x1" => 0.125,
                "x0" => -0.125,
                _ => center * 0.125,
            };
            let first = if mixed { k.is_power_of_two() } else { k == 1 };
            let label = if f.reverse {
                order - 1 - k.trailing_zeros() as usize
            } else {
                k.trailing_zeros() as usize
            };
            let seed = if let Some(axis) = f.axis {
                if axis == i && first { scale } else { 0. }
            } else if f.name == "vacuum.v1" {
                if i == 1 && k <= 2 {
                    scale / k as f64
                } else {
                    0.
                }
            } else if f.name == "face.v1" {
                if i == 3 && first { 1. } else { 0. }
            } else if first {
                scale
                    * if mixed && (i + label).is_multiple_of(3) {
                        -1.
                    } else {
                        1.
                    }
            } else if (mixed && k == if f.reverse { 3 << (order - 2) } else { 3 })
                || (!mixed && k == 2)
            {
                scale * 0.0625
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
    let mut id = format!("{}.{}.{base}.{mode}.{order}", f.op, f.name);
    if let Some(i) = f.axis {
        id += &format!(".axis.{}", f.coords[i])
    }
    if f.reverse {
        id += ".reverse"
    }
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
        values(f, &v, order == 0)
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
                let exact = matches!(name.as_str(), "dry" | "chart" | "interval")
                    || name.starts_with("excluded.")
                    || order == 0
                        && (name == "sigma.1" || name == "law.0" || name.starts_with("l."));
                let mut row = Expected::new(
                    Row {
                        key: key(name, unit),
                        value: Some(number),
                        cause: "-".into(),
                    },
                    if exact {
                        Comparison::ExactBits
                    } else {
                        Comparison::Relative1e12
                    },
                );
                // In the mixed chart only labels 0 and 1 share a nonlinear
                // seed. A cubic in input coordinates therefore has no E5.
                // In the salt series all amounts and both coefficients scale
                // by one quadratic: x is constant, N a is degree four.
                // For fixed W the extensive energy is linear in each ion
                // amount separately. Its pure curvature vanishes even though
                // computing it through x and N requires cancellation.
                let salt_scale =
                    || 2. * f.center[4].abs() * f.center[1] * f.center[2] / (0.018 * f.center[0]);
                row.natural_scale =
                    match (f.name, mode, order, row.candidate.key.observable.as_str()) {
                        ("binary.v1", "mixed", 5, "zeta.0") => Some(
                            8000. * epcsaft_core::physical_constants::NUMBER_DENSITY_PER_ANGSTROM3,
                        ),
                        ("heat.v10", "mixed", 5, "cp") => {
                            Some(epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K)
                        }
                        ("salt.v1", "series", 3..=5, "cation_mixing") if f.axis.is_none() => {
                            Some(salt_scale() / f.center[..4].iter().sum::<f64>())
                        }
                        ("salt.v1", "series", 5, "extensive") if f.axis.is_none() => {
                            Some(salt_scale())
                        }
                        ("salt.v1", "series", 2..=3, "extensive")
                            if matches!(f.axis, Some(1..=3)) =>
                        {
                            Some(salt_scale())
                        }
                        _ => None,
                    };
                if base == "f64" && matches!(order, 4 | 5) {
                    let mut replay = row.candidate.key.clone();
                    replay.case = id.replace(".f64.", ".wide.");
                    row.replays.push(replay);
                }
                row
            })
            .collect::<Vec<_>>(),
        Err(e) => {
            let (name, cause) = match e {
                Failure::Domain(msg) if msg.contains("packing fraction") => {
                    ("hard_chain", "packing")
                }
                Failure::Domain(msg) if msg.contains("solvent mass") => {
                    ("cation_mixing", "solvent_mass")
                }
                Failure::Unavailable { order: 6, .. } => ("hard_chain", "order_limit"),
                _ => panic!("{id}: {e}"),
            };
            vec![Expected::new(
                Row {
                    key: key(name.into(), "1"),
                    value: None,
                    cause: cause.into(),
                },
                Comparison::ExactBits,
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
    let mut fixtures = vec![
        Fixture::new("neutral_mechanical", "amounts.v1"),
        Fixture::new("neutral_mixing", "salt.v1"),
    ];
    for name in [
        "heat.v10", "heat.v11", "heat.v12", "heat.v13", "heat.v14", "heat.v15", "heat.v16",
    ] {
        fixtures.push(Fixture::new("neutral_thermal", name))
    }
    for op in [
        "neutral_geometry",
        "neutral_chain",
        "neutral_dispersion",
        "neutral_polar",
    ] {
        fixtures.push(Fixture::new(op, "binary.v1"))
    }
    for mut f in fixtures {
        cases.push(case::<B>(&f, base, "value", 0));
        for order in 1..=5 {
            cases.push(case::<Jet<B, 32>>(&f, base, "mixed", order));
            cases.push(case::<Taylor<B, 6>>(&f, base, "series", order));
        }
        f.reverse = true;
        for order in 2..=3 {
            cases.push(case::<Jet<B, 8>>(&f, base, "mixed", order))
        }
        f.reverse = false;
        for axis in 0..f.coords.len() {
            f.axis = Some(axis);
            for order in 1..=3 {
                cases.push(case::<Taylor<B, 4>>(&f, base, "series", order))
            }
        }
    }
    for op in ["neutral_chain", "neutral_dispersion"] {
        let mut f = Fixture::new(op, "gradient.v1");
        cases.push(case::<B>(&f, base, "value", 0));
        for i in 0..2 {
            f.axis = Some(i);
            cases.push(case::<Jet<B, 2>>(&f, base, "mixed", 1));
        }
    }
    for op in ["neutral_chain", "neutral_dispersion", "neutral_polar"] {
        for order in 1..=5 {
            cases.push(case::<Taylor<B, 6>>(
                &Fixture::new(op, "vacuum.v1"),
                base,
                "series",
                order,
            ));
        }
    }
    cases.push(case::<Jet<B, 32>>(
        &Fixture::new("neutral_polar", "face.v1"),
        base,
        "mixed",
        1,
    ));
    cases.push(case::<B>(
        &Fixture::new("neutral_chain", "packed.v1"),
        base,
        "value",
        0,
    ));
    cases.push(case::<B>(
        &Fixture::new("neutral_mixing", "dry.v1"),
        base,
        "value",
        0,
    ));
    cases.push(case::<B>(
        &Fixture::new("neutral_chain", "binary.v1"),
        base,
        "mixed",
        6,
    ));
}
#[test]
fn neutral_headers() {
    let mut cases = vec![];
    manifest::<f64>("f64", &mut cases);
    manifest::<WiderFloat>("wide", &mut cases);
    let path = PathBuf::from(std::env::var_os("EPCSAFT_RUST_ORACLE_BIN").unwrap());
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../../../build/test-results/rust-oracle/neutral");
    assert!(
        run_suite(&path, &dir, &cases).unwrap(),
        "see {}",
        dir.display()
    );
}
