//! Synthetic analytic and structural checks, not packet qualification.
use Distribution::*;
use epcsaft_core::{
    convergence::difference_check, physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_eos::{
    dispersion,
    geometry::{self, Geometry, Mode},
    hard_chain,
};
use epcsaft_props::{
    HelmholtzModel,
    surface::{polymer::*, *},
};

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-13 * b.abs(), "{a} vs {b}");
}
fn add(d: &mut ParameterDocument, field: &str, index: &[usize], magnitude: f64, unit: &str) {
    d.entries.push(ParameterEntry {
        field: field.into(),
        identity: format!("{field}/{index:?}"),
        index: index.to_vec(),
        magnitude,
        unit: unit.into(),
    });
}
const ONE: &str = "dimensionless";
fn parent(assoc: bool) -> ParameterDocument {
    let mut d = ParameterDocument {
        component_ids: vec!["P".into()],
        base_choice: "pc-saft".into(),
        association_choice: if assoc { "general-site" } else { "none" }.into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    add(&mut d, "charge_number", &[0], 0., "elementary-charge");
    add(&mut d, "molar_mass", &[0], 1., "kilogram / mole");
    if assoc {
        d.site_ids = vec!["P/A".into(), "P/B".into()];
        d.site_component = vec![0, 0];
        d.site_multiplicity = vec![1, 2];
        edge(&mut d, 0, 1);
    }
    d
}
fn edge(d: &mut ParameterDocument, i: usize, j: usize) {
    add(d, "association_energy_over_k", &[i, j], 2000., "kelvin");
    add(d, "association_volume", &[i, j], 0.02, ONE);
}
fn spec() -> PolymerSpec {
    let mut d = parent(true);
    add(&mut d, "sigma_constant", &[0], 3.8, "angstrom");
    add(&mut d, "dispersion_energy_over_k", &[0], 200., "kelvin");
    PolymerSpec {
        template: d,
        parent: "P".into(),
        mass_unit: "g/mol".into(),
        segments_per_mass: Some((0.1, "mol/g".into())),
        repeat_mass: Some(10.),
    }
}
#[test]
fn a10_number_moments_and_rounding() {
    let mut worst = 0_f64;
    for d in [
        1.1,
        2.,
        5.,
        1. + 1. / 100.,
        1. + 1. / 172.,
        1. + 1. / 1000.,
        11.,
        101.,
    ] {
        let mn = 1000.;
        for nodes in [1, 2, 5, 10] {
            let law = SchulzZimm {
                mn,
                dispersity: d,
                nodes,
            };
            let result = build_polymer(&spec(), &law).unwrap();
            let q = result.original;
            let m = q.moments;
            let target = if nodes == 1 { 1. } else { d };
            for (a, b) in [
                (m.sum_x, 1.),
                (m.mn, mn),
                (m.mw, mn * target),
                (m.mz, mn * (2. * target - 1.)),
            ] {
                worst = worst.max((a / b - 1.).abs());
                close(a, b);
            }
            let diag = q.spectrum.unwrap();
            assert!(
                diag.relative_residual < 1e-13
                    && diag.orthogonality < 1e-13
                    && diag.tail_sensitivity.is_finite()
            );
            let after = result.nodes;
            assert!((after.moments.mn - m.mn).abs() <= 5.);
            let rounded: Vec<_> = q
                .masses
                .iter()
                .map(|m| (m / 10. + 0.5).floor() * 10.)
                .collect();
            for (i, &mass) in after.masses.iter().enumerate() {
                let x: f64 =
                    q.x.iter()
                        .zip(&rounded)
                        .filter(|&(_, r)| *r == mass)
                        .map(|(x, _)| x)
                        .sum();
                close(after.x[i], x);
                close(after.w[i], x * mass / after.moments.mn);
            }
            let s = |p| {
                rounded
                    .iter()
                    .zip(&q.x)
                    .map(|(r, x)| x * r.powi(p))
                    .sum::<f64>()
            };
            close(after.moments.sum_x, 1.);
            close(after.moments.mn, s(1));
            close(after.moments.mw, s(2) / s(1));
            close(after.moments.mz, s(3) / s(2));
        }
    }
    let r = build_polymer(&spec(), &SchulzFlory { mn: 22., nodes: 2 }).unwrap();
    assert_eq!(r.nodes.masses, [10., 80.]);
    close(r.original.moments.mw, 44.);
    assert!((r.nodes.moments.mw / 10. - 5.04963).abs() < 5e-6);
    eprintln!("A10 worst={worst:e} sentinel={:?}", r.nodes.moments);
    let merged = build_polymer(
        &spec(),
        &SchulzZimm {
            mn: 20.,
            dispersity: 1.0001,
            nodes: 2,
        },
    )
    .unwrap();
    assert_eq!(merged.nodes.masses, [20.]);
    close(merged.nodes.x[0], 1.);
    assert_eq!(
        build_polymer(&spec(), &Single { mass: 25. })
            .unwrap()
            .nodes
            .masses,
        [30.]
    );
}
#[test]
fn a11_number_weight_and_wesslau() {
    let sigma = 0.5_f64;
    let law = |form| {
        quadrature(&LogNormal {
            median: 100.,
            form,
            sigma,
            nodes: 16,
        })
        .unwrap()
        .moments
    };
    let ratio = law(Measure::Number).mn / law(Measure::Weight).mn;
    close(ratio, (sigma * sigma).exp());
    let mut last = f64::INFINITY;
    for nodes in [2, 5, 16] {
        let q = quadrature(&Wesslau {
            median: 100.,
            beta: sigma * std::f64::consts::SQRT_2,
            nodes,
        })
        .unwrap();
        let error = [q.moments.mn, q.moments.mw, q.moments.mz]
            .into_iter()
            .zip([-0.5, 0.5, 1.5])
            .map(|(a, p)| (a / (100. * (p * sigma * sigma).exp()) - 1.).abs())
            .fold(0., f64::max);
        eprintln!("A11 ratio={ratio} N={nodes} max rel={error:e}");
        assert!(error < last);
        last = error;
    }
    assert!(last < 1e-13);
}
#[test]
fn tilted_node_arithmetic_only() {
    let q = quadrature(&SchulzFlory { mn: 1., nodes: 3 }).unwrap();
    let s = |p| {
        q.x.iter()
            .zip(&q.masses)
            .map(|(x, m)| x * (0.8 * m).exp() * m.powi(p))
            .sum::<f64>()
    };
    let (mn, mw) = (s(1) / s(0), s(2) / s(1));
    eprintln!("tilted-node arithmetic {mn} {mw}");
    assert!((mn - 3.33325).abs() < 5e-6 && (mw - 5.01316).abs() < 5e-6);
}
#[test]
fn expansion_preserves_explicit_pairs_and_site_graph() {
    for cross in [false, true] {
        let mut s = spec();
        let d = &mut s.template;
        d.component_ids.push("S".into());
        d.site_ids.push("S/C".into());
        d.site_component.push(1);
        d.site_multiplicity.push(1);
        edge(d, 2, 2);
        edge(d, 0, 0);
        if cross {
            edge(d, 1, 2)
        } else {
            add(d, "no_cross_association", &[0, 1], 0., ONE)
        }
        for (name, v, unit) in [
            ("molar_mass", 20., "gram / mole"),
            ("charge_number", 0., "elementary-charge"),
            ("segment_count", 2., ONE),
            ("sigma_constant", 3.5, "angstrom"),
            ("dispersion_energy_over_k", 210., "kelvin"),
        ] {
            add(d, name, &[1], v, unit);
        }
        for (name, v, unit) in [
            ("k_ij", 0.05, ONE),
            ("l_ij", 0.01, ONE),
            ("k_ij_reciprocal_temperature_slope", 4., "kelvin"),
            ("k_ij_reference_temperature", 300., "kelvin"),
        ] {
            add(d, name, &[1, 0], v, unit);
        }
        let out = expand_polymer(
            &s,
            &NumberDistribution::new(vec![30., 10.], vec![0.2, 0.8]).unwrap(),
        )
        .unwrap();
        let d = out.document;
        assert_eq!(d.component_ids, ["P__p0", "P__p1", "S"]);
        assert_eq!(d.site_multiplicity, [1, 3, 2, 6, 1]);
        let p = build_parameters(&d).unwrap();
        assert_eq!(p.segment_count, [1., 3., 2.]);
        close(p.fixed.molar_mass_kg_per_mol[1], 0.03);
        for i in 0..2 {
            let slot = 3 * i + 2;
            assert_eq!(
                (
                    p.k_ij[slot],
                    p.l_ij[slot],
                    p.k_ij_reciprocal_temperature_slope[slot],
                    p.fixed.k_ij_reference_temperature_k[slot]
                ),
                (0.05, 0.01, 4., 300.)
            );
            for j in 0..4 {
                assert_eq!(p.association_energy_over_k[5 * i + j], 2000.);
            }
            assert_eq!(
                p.association_volume[5 * (i + 2) + 4],
                if cross { 0.02 } else { 0. }
            );
        }
        for name in ["k_ij", "l_ij"] {
            assert!(
                d.entries
                    .iter()
                    .any(|e| e.field == name && e.index == [0, 1] && e.magnitude == 0.)
            );
        }
    }
}
#[test]
fn distribution_and_expansion_refusals() {
    for d in [
        GeometricSchulzFlory,
        Single { mass: 0. },
        Single { mass: f64::NAN },
        SchulzFlory { mn: 1., nodes: 0 },
        SchulzFlory {
            mn: f64::INFINITY,
            nodes: 2,
        },
        SchulzZimm {
            mn: 1.,
            dispersity: 1.,
            nodes: 3,
        },
        SchulzZimm {
            mn: 1.,
            dispersity: 0.9,
            nodes: 3,
        },
        Wesslau {
            median: 1.,
            beta: -1.,
            nodes: 3,
        },
        LogNormal {
            median: 1.,
            form: Measure::Weight,
            sigma: f64::NAN,
            nodes: 2,
        },
        LogNormal {
            median: 1.,
            form: Measure::Weight,
            sigma: 99.,
            nodes: 2,
        },
    ] {
        assert!(quadrature(&d).is_err(), "{d:?}");
    }
    for x in [0., -1., f64::NAN] {
        assert!(NumberDistribution::new(vec![1., 2.], vec![x, 1.]).is_err());
    }
    let bad = |s: &PolymerSpec| assert!(build_polymer(s, &Single { mass: 20. }).is_err());
    for rep in [None, Some(0.), Some(f64::NAN), Some(21.)] {
        bad(&PolymerSpec {
            repeat_mass: rep,
            ..spec()
        });
    }
    for scale in [
        None,
        Some((0., "mol/g".into())),
        Some((1., "kg/mol".into())),
        Some((f64::NAN, "mol/kg".into())),
    ] {
        bad(&PolymerSpec {
            segments_per_mass: scale,
            ..spec()
        });
    }
    let mut s = spec();
    s.template.site_multiplicity[0] = i32::MAX;
    bad(&s);
    for kind in ["dipole_moment", "quadrupole_moment"] {
        let mut s = spec();
        add(&mut s.template, kind, &[0], 1., "debye");
        assert!(
            format!("{:?}", build_polymer(&s, &Single { mass: 20. })).contains("polar polymer")
        );
    }
    let mut s = spec();
    add(&mut s.template, "k_ij_qq", &[0, 1], 1., ONE);
    assert!(
        format!("{:?}", build_polymer(&s, &Single { mass: 20. }))
            .contains("unsupported polymer pair")
    );
    let mut s = spec();
    s.template.component_ids.push("P__p0".into());
    assert!(format!("{:?}", build_polymer(&s, &Single { mass: 20. })).contains("collision"));
}
fn chain(m: f64, z: f64, bonds: [f64; 3], assoc: bool) -> CopolymerSpec {
    let rows = [("A", z, 3.3, 180.), ("B", 1. - z, 4.3, 230.)]
        .map(|(id, z, sigma_angstrom, epsilon_over_k)| SegmentFraction {
            id: id.into(),
            z,
            sigma_angstrom,
            epsilon_over_k,
        })
        .to_vec();
    let bonds = [("A", "A"), ("A", "B"), ("B", "B")]
        .into_iter()
        .zip(bonds)
        .filter(|(_, b)| *b != 0.)
        .map(|((a, b), fraction)| BondFraction {
            first: a.into(),
            second: b.into(),
            fraction,
        })
        .collect();
    CopolymerSpec {
        parent: parent(assoc),
        m,
        rows,
        bonds,
        associating_row: assoc.then(|| "A".into()),
    }
}
fn terms(d: &ParameterDocument, rho: f64) -> ([f64; 3], Geometry<f64>) {
    let p = build_parameters(d).unwrap();
    let mut g = Geometry::default();
    geometry::prepare(300., rho, &[1.], &p, Mode::Physical, &mut g).unwrap();
    let hc = hard_chain::evaluate(&[1.], &p, &g).unwrap();
    let disp = dispersion::evaluate(300., &[1.], &p, &g).unwrap();
    ([hc.sphere, hc.chain, disp.energy], g)
}
fn a3(a: f64, b: f64) {
    assert!(
        (a - b).abs() <= 1e-13 * b.abs() + 1e-12 / (300. * R),
        "{a} vs {b}"
    );
}
#[test]
fn a15_sequence_and_fractional_bonds() {
    let eval = |b| {
        terms(
            &build_copolymer(&chain(10., 0.5, b, false))
                .unwrap()
                .document,
            1500.,
        )
    };
    let ([hs, hc, disp], g) = eval([0., 1., 0.]);
    let log_g = |a: usize, b: usize| {
        let h = g.d[a] * g.d[b] / (g.d[a] + g.d[b]);
        let q = 1. / (1. - g.eta);
        let y = h * g.zeta[2] * q;
        (q * (1. + 3. * y + 2. * y * y)).ln()
    };
    for count in [4., 2.25] {
        let ([s, c, d], _) = eval([count / 9., (9. - 2. * count) / 9., count / 9.]);
        a3(s, hs);
        a3(d, disp);
        let delta = -count * (log_g(0, 0) + log_g(1, 1) - 2. * log_g(0, 1));
        eprintln!("A15 b_AA={count} hc={hc} delta={} expected={delta}", c - hc);
        assert!((c - hc - delta).abs() <= 1e-13 * hc.abs());
    }
}
#[test]
fn a15_identical_and_disappearing_rows() {
    for m in [10., 100., 1000., 1e4] {
        let mut same = chain(m, 0.5, [0.25, 0.5, 0.25], false);
        same.rows[1].sigma_angstrom = 3.3;
        same.rows[1].epsilon_over_k = 180.;
        let mut pure = parent(false);
        add(&mut pure, "segment_count", &[0], m, ONE);
        add(&mut pure, "sigma_constant", &[0], 3.3, "angstrom");
        add(&mut pure, "dispersion_energy_over_k", &[0], 180., "kelvin");
        let rho = 15000. / m;
        let expected = terms(&pure, rho).0;
        for s in [
            same,
            chain(m, 1., [1., 0., 0.], false),
            chain(
                m,
                1. - f64::EPSILON,
                [1. - f64::EPSILON, f64::EPSILON, 0.],
                false,
            ),
        ] {
            let out = build_copolymer(&s).unwrap();
            if s.rows[1].z == 0. {
                assert_eq!(out.row_ids, ["A"]);
            }
            for (a, b) in terms(&out.document, rho).0.into_iter().zip(expected) {
                a3(a, b);
            }
        }
    }
    let one = build_copolymer(&chain(1., 0., [0.; 3], false)).unwrap();
    assert_eq!(one.row_ids, ["B"]);
    assert!(
        build_parameters(&one.document)
            .unwrap()
            .fixed
            .groups
            .as_ref()
            .unwrap()
            .bonds
            .is_empty()
    );
}
#[test]
fn a5_grouped_association_and_fractional_bond_actions() {
    for b in [[0., 1., 0.], [0.25, 0.5, 0.25]] {
        let mut d = build_copolymer(&chain(10., 0.5, b, true)).unwrap().document;
        d.component_ids.push("hexane".into());
        add(&mut d, "charge_number", &[1], 0., "elementary-charge");
        add(&mut d, "molar_mass", &[1], 0.086177, "kilogram / mole");
        for (field, value, unit) in [
            ("group_m", 3.0576, ONE),
            ("group_sigma", 3.7983, "angstrom"),
            ("group_epsilon", 236.77, "kelvin"),
            ("group_occurrences", 1., ONE),
            ("group_dipole", 0., "debye"),
        ] {
            add(&mut d, field, &[2, 1], value, unit);
        }
        d.entries
            .iter_mut()
            .find(|e| e.field == "group_bond_count")
            .unwrap()
            .magnitude += 1.;
        add(&mut d, "group_bond", &[2, 2], 2.0576, ONE);
        for i in 0..2 {
            add(&mut d, "group_k", &[i, 2], 0.05, ONE);
            add(&mut d, "group_l", &[i, 2], 0., ONE);
        }
        let model = HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap();
        let t = 400.;
        let n = [1. / 11., 10. / 11.];
        let v = model.packing_fraction_coefficient(t, &n).unwrap() / 0.4;
        let u = [1., 0.01 * v, 0.1 * n[0], -0.1 * n[0]];
        let exact = model.residual_contraction(t, v, &n, &[&u, &u, &u]).unwrap();
        let second = |h: f64| {
            model
                .residual_contraction(
                    t + h * u[0],
                    v + h * u[1],
                    &[n[0] + h * u[2], n[1] + h * u[3]],
                    &[&u, &u],
                )
                .unwrap()
        };
        let h = 1e-5;
        let (p, m) = (second(h), second(-h));
        let check = difference_check(
            "grouped".into(),
            exact,
            p,
            m,
            f64::EPSILON * p.abs(),
            f64::EPSILON * m.abs(),
            h,
            1e-6,
            10.,
        )
        .unwrap();
        eprintln!("A5 {b:?} {check:?}");
        assert_eq!(check.status, "passed");
    }
}
#[test]
fn invalid_copolymer_declarations() {
    let base = || chain(10., 0.5, [0., 1., 0.], false);
    let refuse = |s: &CopolymerSpec| assert!(build_copolymer(s).is_err());
    for m in [f64::NAN, 0.5, 1.] {
        refuse(&CopolymerSpec { m, ..base() });
    }
    for b in [[0., 0.9, 0.], [-1., 2., 0.], [0., f64::NAN, 0.]] {
        refuse(&chain(10., 0.5, b, false));
    }
    refuse(&chain(10., 0., [0., 1., 0.], false));
    refuse(&chain(10., 0., [0., 0., 1.], true));
    let mut s = base();
    s.rows[0].z = 0.4;
    refuse(&s);
    let mut s = base();
    s.rows[1].id = "A".into();
    refuse(&s);
    let mut s = base();
    s.bonds[0].first = "B".into();
    s.bonds[0].second = "A".into();
    refuse(&s);
    let mut s = base();
    s.bonds[0].fraction = 0.5;
    s.bonds.push(s.bonds[0].clone());
    refuse(&s);
}
