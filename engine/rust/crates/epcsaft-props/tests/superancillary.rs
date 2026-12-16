use epcsaft_props::density::ancillary::{critical_temperature, superancillary_densities};

#[test]
fn clenshaw_and_chain_interpolation_match_cpp() {
    // density.cpp superancillary_series and phase quotients before SI conversion.
    // Exact nodes, fractional chains, cold limit and near-critical segments.
    for (m, temperature, critical, liquid, vapor) in [
        (
            1.0,
            0.14124567370659386,
            1.2757487255104645,
            1.0086755200992967,
            6.754237795828207e-21,
        ),
        (
            2.0,
            1.0303187437624446,
            1.8017162633314774,
            0.38674145002618865,
            0.0007490242287945885,
        ),
        (
            3.7,
            1.4010777361792566,
            2.3724177254049392,
            0.2018235286668794,
            0.00022001615895379602,
        ),
        (
            48.25,
            3.027563530562575,
            4.10218363816314,
            0.011868376795727779,
            1.5294205879630173e-8,
        ),
        (
            64.0,
            4.215838344459786,
            4.218021542745421,
            0.0019044024013808352,
            0.0013933799686402931,
        ),
    ] {
        let [l, v] = superancillary_densities(m, temperature).unwrap();
        for (actual, expected) in [
            (critical_temperature(m).unwrap(), critical),
            (l, liquid),
            (v, vapor),
        ] {
            assert!(
                (actual - expected).abs() <= 1e-12 * expected,
                "m={m}, {actual} vs {expected}"
            );
        }
    }
}

#[test]
fn start_domain_is_closed_and_excludes_critical_point() {
    for m in [
        1.0_f64.next_down(),
        64.0_f64.next_up(),
        f64::NAN,
        f64::INFINITY,
    ] {
        assert!(critical_temperature(m).is_none());
        assert!(superancillary_densities(m, 1.0).is_none());
    }
    let lower = 0.14124567370659386_f64;
    let upper = 1.2746142224586605_f64;
    for t in [lower, upper] {
        assert!(superancillary_densities(1.0, t).is_some());
    }
    for t in [lower.next_down(), upper.next_up(), f64::NAN, f64::INFINITY] {
        assert!(superancillary_densities(1.0, t).is_none());
    }
}

#[test]
fn saturation_branches_approach_each_other_as_temperature_rises() {
    let mut previous = 0.0;
    for m in 1..=64 {
        let m = f64::from(m);
        let critical = critical_temperature(m).unwrap();
        assert!(critical > previous);
        previous = critical;
        assert!(superancillary_densities(m, critical).is_none());
        let (mut liquid, mut vapor) = (f64::INFINITY, 0.0);
        for fraction in [0.6, 0.8, 0.95, 0.999] {
            let [l, v] = superancillary_densities(m, critical * fraction).unwrap();
            assert!(liquid > l && l > v && v > vapor, "m={m}, T/Tc={fraction}");
            (liquid, vapor) = (l, v);
        }
    }
}
