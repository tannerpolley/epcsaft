//! Protocol-v1 association witnesses. Compare the same raw derivative for
//! ordinary series and square-free labels, including nonlinear input lanes.
use epcsaft_core::{
    Failure, Jet, Parameters, Scalar, Taylor, WiderFloat, implicit::Lanes,
    numerical_policy::ASSOCIATION_RESIDUAL,
};
use epcsaft_eos::{
    association::{self, SiteBase, Work},
    association_plan::{self, Strategy},
    geometry::{self, Geometry, Mode},
};
use epcsaft_oracle::{
    compare::{Expected, Key, Mode as Comparison, Row},
    protocol::{RequestCase, encode_f64},
    run_suite,
};
use std::{path::PathBuf, sync::Arc};

fn packet<S: Scalar>(name: &str) -> Parameters<S> {
    let aqueous = name == "aqueous.v1";
    let c = S::from_f64;
    let mut p = Parameters::default();
    let f = Arc::make_mut(&mut p.fixed);
    if aqueous {
        p.segment_count = vec![c(1.2047), S::ONE, S::ONE];
        p.sigma_constant = vec![c(2.7927), c(2.8232), c(2.756)];
        p.dispersion_energy_over_k = vec![c(353.95), c(230.), c(170.)];
        f.sigma_term_component = vec![0, 0];
        f.sigma_term_exponent = vec![-0.01775, -0.01146];
        p.sigma_term_amplitude = vec![c(10.11), c(-1.417)];
        f.charge_number = vec![0, 1, -1];
        p.packing_diameter_angstrom = vec![S::ZERO, c(2.484416), c(2.42528)];
    } else {
        p.segment_count = vec![S::ONE, c(2.457)];
        p.sigma_constant = vec![c(3.7039), c(3.6184)];
        p.dispersion_energy_over_k = vec![c(150.03), c(267.11)];
        f.charge_number = vec![0, 0];
    }
    if name == "reactive.v1" {
        f.site_correction = vec![1, 1];
    }
    f.site_component = vec![0, 0];
    f.site_multiplicity = vec![1, 1];
    f.association_active = vec![0, 1, 1, 0];
    p.l_ij = vec![S::ZERO; f.charge_number.len().pow(2)];
    p.association_energy_over_k = vec![S::ZERO, c(2425.7), c(2425.7), S::ZERO];
    let volume = c(if aqueous { 0.04509 } else { 0.0451 });
    p.association_volume = vec![S::ZERO, volume, volume, S::ZERO];
    p
}
fn refinement() -> Vec<(String, f64)> {
    type W = WiderFloat;
    type T = Taylor<W, 2>;
    let p = packet::<T>("aqueous.v1");
    let mut work = Work::default();
    let plan = association_plan::classify(&p.fixed, &[]);
    let mut run = |t, rho, x: [f64; 3]| {
        let mut g = Geometry::default();
        let x = x.map(W::from_f64);
        let total = x[0] + x[1] + x[2];
        let rho = W::from_f64(rho);
        geometry::prepare(
            T::from_f64(t),
            T::seed(rho, -rho),
            &x.map(|v| T::constant(v / total)),
            &p,
            Mode::Physical,
            &mut g,
        )
        .unwrap();
        let result = association::evaluate(
            &g,
            &p,
            &plan,
            |_, _| Err(Failure::Shape("ion pair")),
            &mut work,
        )
        .unwrap();
        (
            result
                .sites
                .iter()
                .map(|v| *v.coefficients())
                .collect::<Vec<_>>(),
            result.diagnostics.refinement.unwrap(),
        )
    };
    let a = run(298.15, 54000., [0.95, 0.025, 0.025]);
    let b = run(330., 43000., [0.75, 0.125, 0.125]);
    let repeat = run(298.15, 54000., [0.95, 0.025, 0.025]);
    let mut rows = vec![("repeat".into(), (a == repeat) as u8 as f64)];
    for (prefix, (_, r)) in [("a", a), ("b", b)] {
        assert!(r.residual <= r.floor.unwrap());
        for (name, v) in [
            ("criterion", r.criterion.unwrap().value),
            ("floor", r.floor.unwrap()),
            ("residual", r.residual),
            ("stop", r.stop as u8 as f64),
        ] {
            rows.push((format!("{prefix}.{name}"), v));
        }
    }
    rows
}
fn case<S: Lanes>(op: &str, name: &str, base: &str, mode: &str, order: usize) -> RequestCase
where
    S::Real: SiteBase,
{
    let id = format!("{op}.{name}.{base}.{mode}.{order}");
    let aqueous = name == "aqueous.v1";
    let vacuum = name == "vacuum.v1";
    let center = if aqueous {
        vec![298.15, 54000., 0.95, 0.025, 0.025]
    } else {
        vec![300., if vacuum { 0. } else { 15000. }, 0.4, 0.6]
    };
    let mixed = mode == "mixed";
    let n = if order == 6 {
        0
    } else if mixed {
        (1 << order) - 1
    } else {
        order
    };
    let mut seeds = vec![];
    for lane in 1usize..=n {
        let degree = if mixed {
            lane.count_ones() as usize
        } else {
            lane
        };
        let seed = match degree {
            1 => {
                if vacuum {
                    [0., 1., 0., 0.]
                } else {
                    [2., 150., 0.01, -0.01]
                }
            }
            2 if lane == if mixed { 3 } else { 2 } && !vacuum => [0.5, 1., 0., 0.],
            _ => [0.; 4],
        };
        seeds.extend(seed);
    }
    let p = packet::<f64>(name);
    let mut fingerprint = name.to_string();
    for v in center
        .iter()
        .chain(&p.segment_count)
        .chain(&p.sigma_constant)
        .chain(&p.dispersion_energy_over_k)
        .copied()
        .chain(
            p.fixed
                .site_component
                .iter()
                .chain(&p.fixed.site_multiplicity)
                .chain(&p.fixed.association_active)
                .map(|&z| z as f64),
        )
        .chain(p.association_energy_over_k)
        .chain(p.association_volume)
        .chain(
            p.fixed
                .site_correction
                .iter()
                .chain(&p.fixed.charge_number)
                .map(|&z| z as f64),
        )
        .chain(p.l_ij)
        .chain(p.fixed.sigma_term_component.iter().map(|&z| z as f64))
        .chain(p.sigma_term_amplitude)
        .chain(p.fixed.sigma_term_exponent.iter().copied())
        .chain(p.packing_diameter_angstrom)
        .chain(
            aqueous
                .then_some([330., 43000., 0.75, 0.125, 0.125])
                .into_iter()
                .flatten(),
        )
        .chain([ASSOCIATION_RESIDUAL.value])
        .chain(seeds.iter().copied())
    {
        fingerprint.push('.');
        fingerprint += &encode_f64(v);
    }
    let mut payload = vec![
        name.into(),
        fingerprint,
        if vacuum { "vacuum" } else { "trhox" }.into(),
        "state".into(),
        base.into(),
        mode.into(),
        order.to_string(),
        center.len().to_string(),
    ];
    payload.extend(
        ["T", "rho", "x0", "x1", "x2"][..center.len()]
            .iter()
            .map(|s| s.to_string()),
    );
    let labels = (0..order).map(|i| i.to_string()).collect::<Vec<_>>();
    let indices = if order == 0 {
        "-".into()
    } else {
        labels.join(".")
    };
    payload.push(order.to_string());
    payload.extend(labels);
    payload.push(seeds.len().to_string());
    payload.extend(seeds.iter().copied().map(encode_f64));
    let values = if aqueous {
        refinement()
    } else if order == 6 {
        vec![("association".into(), 0.)]
    } else {
        let p = packet::<S>(name);
        let plan = association_plan::classify(&p.fixed, &[]);
        let mut v = center.iter().copied().map(S::from_f64).collect::<Vec<_>>();
        for (k, row) in seeds.chunks_exact(4).enumerate() {
            for (s, &z) in v.iter_mut().zip(row) {
                s.set(k + 1, S::Real::from_f64(z));
            }
        }
        let mut g = Geometry::default();
        geometry::prepare(
            v[0],
            v[1],
            &v[2..],
            &p,
            if vacuum { Mode::Vacuum } else { Mode::Physical },
            &mut g,
        )
        .unwrap();
        let result = association::evaluate(
            &g,
            &p,
            &plan,
            |_, _| Err(Failure::Shape("ion pair")),
            &mut Work::default(),
        )
        .unwrap();
        let read = |z: S| {
            (z.get(n)
                * S::Real::from_f64(if mixed {
                    1.
                } else {
                    (1..=order).product::<usize>() as f64
                }))
            .binary()
            .unwrap()
        };
        let mut out = vec![];
        match op {
            "association_plan" => {
                out.extend([
                    ("strategy".into(), plan.strategy as u8 as f64),
                    ("has_edges".into(), plan.has_edges as u8 as f64),
                    (
                        "one_partner_per_site".into(),
                        plan.one_partner_per_site as u8 as f64,
                    ),
                ]);
                for (i, s) in plan.sites.iter().enumerate() {
                    out.push((format!("sites.{i}"), *s as f64));
                }
            }
            "association_strength" => {
                for (i, &s) in result.delta.iter().enumerate() {
                    out.push((format!("delta.{}.{}", i / 2, i % 2), read(s)));
                }
            }
            "association_sites" => {
                for i in 0..2 {
                    for (name, value) in [
                        ("X", result.sites[i]),
                        ("q", result.products.q[i]),
                        ("F", result.products.residuals[i]),
                    ] {
                        out.push((format!("{name}.{i}"), read(value)));
                    }
                }
                if order == 0 && !vacuum {
                    let d = result.diagnostics;
                    out.extend([
                        ("stop".into(), d.record.stop as u8 as f64),
                        (
                            "accepted".into(),
                            d.accepted.map_or(Strategy::General, |a| a.strategy) as u8 as f64,
                        ),
                        ("maximum_residual".into(), d.record.residual),
                        ("first_failure".into(), d.first.is_some() as u8 as f64),
                        ("conditioning".into(), d.record.rank.is_some() as u8 as f64),
                    ]);
                }
            }
            "association_energy" => {
                out.push(("association".into(), read(result.energy)));
                if !mixed && order > 0 {
                    let mut known = result.sites.clone();
                    for site in &mut known {
                        site.set(order, S::Real::ZERO);
                    }
                    let mut rows = association::Products::default();
                    association::products(g.r, &g.x, &p.fixed, &known, &result.delta, &mut rows);
                    let scale = rows
                        .residuals
                        .iter()
                        .map(|v| v.get(order).binary().unwrap().abs())
                        .fold(1., f64::max);
                    let mut defect = association::Defect::default();
                    association::check_action(
                        order,
                        &result.products.residuals,
                        scale,
                        &mut defect,
                    )
                    .unwrap();
                    out.push(("action_residual".into(), defect.normalized));
                }
                let grad = association::site_gradient(
                    S::ONE,
                    g.r,
                    &g.x,
                    &p.fixed,
                    &result.sites,
                    &result.delta,
                    [S::ONE; 2],
                );
                for (i, &z) in grad.iter().enumerate() {
                    out.push((format!("gradient.{i}"), read(z)));
                    out.push((format!("X.{i}"), read(result.sites[i])));
                }
            }
            _ => unreachable!(),
        }
        out
    };
    let rows: Vec<_> = values
        .into_iter()
        .map(|(observable, v)| {
            let unit = if observable.starts_with("delta.") {
                "A3"
            } else if observable.starts_with("gradient.") {
                "mol"
            } else {
                "1"
            };
            let exact = op == "association_plan"
                || matches!(
                    observable.as_str(),
                    "accepted"
                        | "stop"
                        | "first_failure"
                        | "conditioning"
                        | "repeat"
                        | "delta.0.0"
                        | "delta.1.1"
                )
                || observable.ends_with(".stop");
            // At the stationary root F and its derivatives vanish identically. The
            // gradient is that same defect times a one-mole amount and site weights.
            let zero = observable.starts_with("F.")
                || (name != "reactive.v1" && observable.starts_with("gradient."))
                || observable == "action_residual"
                || observable == "maximum_residual"
                || observable.ends_with(".residual");
            let key = Key {
                case: id.clone(),
                observable,
                order: order as u8,
                indices: indices.clone(),
                unit: unit.into(),
            };
            let mut row = Expected::new(
                Row {
                    key,
                    value: (order != 6).then_some(v),
                    cause: if order == 6 { "order_limit" } else { "-" }.into(),
                },
                if exact {
                    Comparison::ExactBits
                } else {
                    Comparison::Relative1e12
                },
            );
            if zero {
                row.natural_scale = Some(1.);
            }
            if base == "f64" && matches!(order, 4 | 5) {
                let mut replay = row.candidate.key.clone();
                replay.case = id.replace(".f64.", ".wide.");
                row.replays.push(replay);
            }
            row
        })
        .collect();
    payload.push(rows.len().to_string());
    payload.extend(rows.iter().map(|r| r.candidate.key.observable.clone()));
    RequestCase {
        id,
        op: op.into(),
        payload,
        rows,
    }
}
fn manifest<B: SiteBase + Lanes<Real = B>>(base: &str, cases: &mut Vec<RequestCase>) {
    cases.push(case::<B>("association_plan", "binary.v1", base, "value", 0));
    for name in ["binary.v1", "vacuum.v1", "reactive.v1"] {
        for op in [
            "association_strength",
            "association_sites",
            "association_energy",
        ] {
            if name == "reactive.v1" && op != "association_energy" {
                continue;
            }
            cases.push(case::<B>(op, name, base, "value", 0));
            for order in 1..=5 {
                cases.push(case::<Taylor<B, 6>>(op, name, base, "series", order));
                cases.push(case::<Jet<B, 32>>(op, name, base, "mixed", order));
            }
        }
    }
    cases.push(case::<B>(
        "association_energy",
        "binary.v1",
        base,
        "mixed",
        6,
    ));
}
#[test]
fn association_headers() {
    let mut cases = vec![];
    manifest::<f64>("f64", &mut cases);
    manifest::<WiderFloat>("wide", &mut cases);
    cases.push(case::<WiderFloat>(
        "association_refinement",
        "aqueous.v1",
        "wide",
        "value",
        0,
    ));
    let path = PathBuf::from(std::env::var_os("EPCSAFT_RUST_ORACLE_BIN").unwrap());
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../../../build/test-results/rust-oracle/association");
    assert!(
        run_suite(&path, &dir, &cases).unwrap(),
        "see {}",
        dir.display()
    );
}
