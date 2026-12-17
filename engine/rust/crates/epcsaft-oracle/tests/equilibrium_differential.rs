#![forbid(unsafe_code)]
use epcsaft_oracle::{
    compare::{Disposition, Row},
    equilibrium::{cases, compare_rows},
    protocol::RequestCase,
    sha256::digest,
};
use std::{collections::HashSet, fmt::Write, sync::OnceLock};

fn suite() -> &'static [RequestCase] {
    static CASES: OnceLock<Vec<RequestCase>> = OnceLock::new();
    CASES.get_or_init(cases)
}

#[test]
fn equilibrium_manifest() {
    let cases = suite();
    assert_eq!(cases.len(), 27);
    assert_eq!(
        cases.iter().map(|c| c.op.as_str()).collect::<HashSet<_>>(),
        HashSet::from([
            "eq.stoichiometry",
            "eq.compile",
            "eq.solve",
            "eq.stability",
            "eq.continuation",
            "eq.actions",
            "eq.asl_record"
        ])
    );
    let mut request = String::from("EPCSAFT_ORACLE_V1\tREQUEST\n");
    for c in cases {
        assert!(!c.rows.is_empty(), "{}", c.id);
        let mut keys = HashSet::new();
        for e in &c.rows {
            assert!(keys.insert(&e.candidate.key));
            assert_eq!(e.candidate.key.case, c.id);
            assert!(e.replays.is_empty());
        }
        writeln!(
            request,
            "CASE\t{}\t{}\t{}",
            c.id,
            c.op,
            c.payload.join("\t")
        )
        .unwrap();
    }
    writeln!(request, "END\t{}", cases.len()).unwrap();
    // Freeze inputs, including every v9/v10 atom, independently from solved values.
    assert_eq!(
        digest(request.into_bytes()),
        "3feae8e5be0f33bef057767ae17d754bfc107025c5cbdd0bc9144acd8e4bbc7d"
    );
    for (id, key, order, unit) in [
        ("eq.compile.bubble", "phase.1.amount", 0, "1"),
        ("eq.solve.reactive", "rho.1", 0, "mol_per_m3"),
        ("eq.continuation.saturation", "P_TT", 2, "Pa_per_K2"),
        ("eq.actions.caloric", "second.1.action", 2, "J_per_mol"),
        ("eq.asl_record.v9", "hessian.14", 2, "mol"),
        ("eq.asl_record.v10", "hessian.9", 2, "mol"),
        ("eq.asl_record.pure_record", "gradient.0", 1, "Pa_per_K"),
    ] {
        let c = cases.iter().find(|c| c.id == id).unwrap();
        assert!(
            c.rows.iter().any(|e| {
                let k = &e.candidate.key;
                k.observable == key && k.order == order && k.unit == unit
            }),
            "{id} {key}"
        );
    }
}

#[test]
fn rejects_value_sign_shape_order_and_refusal_mutations() {
    let c = suite()
        .iter()
        .find(|c| c.id == "eq.compile.bubble")
        .unwrap();
    let reference: Vec<_> = c.rows.iter().map(|r| r.candidate.clone()).collect();
    let failures = |rows: &[Row]| {
        compare_rows(std::slice::from_ref(c), rows)
            .into_iter()
            .filter(|v| {
                !matches!(
                    v.disposition,
                    Disposition::Pass | Disposition::MatchedRefusal
                )
            })
            .map(|v| v.candidate.key.observable)
            .collect::<Vec<_>>()
    };
    assert!(failures(&reference).is_empty());
    let feed = reference
        .iter()
        .position(|r| r.key.observable == "feed.0")
        .unwrap();
    for factor in [-1., 1. + 2e-12] {
        let mut bad = reference.clone();
        *bad[feed].value.as_mut().unwrap() *= factor;
        assert_eq!(failures(&bad), ["feed.0"]);
    }
    let mut bad = reference.clone();
    bad.remove(feed);
    assert_eq!(failures(&bad), ["feed.0"]);
    let mut extra = reference[feed].clone();
    extra.key.observable = "extra".into();
    let mut bad = reference.clone();
    bad.push(extra);
    assert_eq!(failures(&bad), ["extra"]);
    let mut bad = reference.clone();
    bad.swap(feed, feed + 1);
    assert_eq!(failures(&bad), ["feed.0"]);
    let mut bad = reference;
    bad.iter_mut().find(|r| r.cause == "pinned").unwrap().cause = "no_state".into();
    assert_eq!(failures(&bad), ["phase.1.amount"]);
}

#[test]
fn wider_replay_rejects_errors_beyond_the_cancellation_budget() {
    for (case, expected) in [
        (
            "eq.actions.caloric",
            &["first.2.action", "second.1.action"][..],
        ),
        ("eq.asl_record.v9", &["hessian.1"][..]),
        ("eq.asl_record.v10", &["hessian.1"][..]),
    ] {
        let c = suite().iter().find(|c| c.id == case).unwrap();
        let reference: Vec<_> = c.rows.iter().map(|r| r.candidate.clone()).collect();
        let mut witnessed = Vec::new();
        let mut planted = c.clone();
        let original = compare_rows(std::slice::from_ref(c), &reference);
        for (r, v) in planted.rows.iter_mut().zip(original) {
            if let Some(budget) = v.cancellation_budget {
                witnessed.push(r.candidate.key.observable.clone());
                assert!(
                    v.estimates.unwrap().1 <= budget,
                    "{case} {:?} {budget}",
                    v.estimates
                );
                let value = r.candidate.value.as_mut().unwrap();
                if case == "eq.asl_record.v10" {
                    *value *= 1. + 1e-10;
                } else {
                    *value += 3. * budget;
                }
            }
        }
        assert_eq!(witnessed, expected);
        if case == "eq.asl_record.v10" {
            let mut small = c.clone();
            let row = small
                .rows
                .iter_mut()
                .find(|r| r.candidate.key.observable == "hessian.1")
                .unwrap();
            *row.candidate.value.as_mut().unwrap() *= 1. + 2e-12;
            let result = compare_rows(&[small], &reference);
            let mixed = result
                .iter()
                .find(|r| r.candidate.key.observable == "hessian.1")
                .unwrap();
            assert_eq!(mixed.disposition, Disposition::Fail);
            assert_eq!(mixed.cause, "mixed_derivative_outside_limit");
            assert!(mixed.estimates.unwrap().1 < mixed.cancellation_budget.unwrap());
        }
        let failed: Vec<_> = compare_rows(&[planted], &reference)
            .into_iter()
            .filter(|v| v.disposition == Disposition::Fail)
            .map(|v| v.candidate.key.observable)
            .collect();
        assert_eq!(failed, witnessed);
    }
}

#[test]
fn rejects_corrupt_or_stale_digest_before_launch() {
    use epcsaft_oracle::protocol::Batch;
    let dir = std::env::temp_dir().join(format!("eq-digest-{}", std::process::id()));
    for field in 0..3 {
        let mut c = suite()[0].clone();
        let s = &mut c.payload[field];
        let replacement = if s.starts_with('0') { "1" } else { "0" };
        s.replace_range(..1, replacement);
        let err = Batch::default()
            .run(&dir.join("absent"), std::slice::from_ref(&c), &dir)
            .unwrap_err();
        assert_eq!(err, format!("invalid case {}", c.id));
    }
    std::fs::remove_dir_all(dir).unwrap();
}

#[cfg(feature = "live-oracle")]
#[test]
fn live_equilibrium() {
    use std::{fs, path::PathBuf};
    let bin = PathBuf::from(
        std::env::var_os("EPCSAFT_RUST_ORACLE_BIN").expect("live C++ binary required"),
    );
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../../../build/test-results/rust-oracle/stage3");
    let outcome = epcsaft_oracle::run_suite(&bin, &dir, suite());
    let summary: serde_json::Value =
        serde_json::from_slice(&fs::read(dir.join("summary.json")).unwrap()).unwrap();
    let response = fs::read_to_string(dir.join("response.tsv")).unwrap();
    let mut manifest = String::new();
    for line in response.lines().filter(|line| line.starts_with("ROW\t")) {
        writeln!(
            manifest,
            "{}",
            line.split('\t').take(6).collect::<Vec<_>>().join("\t")
        )
        .unwrap();
    }
    let rows = fs::read_to_string(dir.join("rows.tsv")).unwrap();
    eprintln!(
        "cases={} reference_rows={} compared_rows={} strict={} bounded_rounding={} refusal={} failed={} undecided={} report={}",
        suite().len(),
        manifest.lines().count(),
        rows.lines().count() - 1,
        summary["passed_strict"],
        summary["passed_rounding_noise"],
        summary["matched_refusals"],
        summary["failed"],
        summary["undecided"],
        dir.display()
    );
    let passed = outcome.unwrap();
    // Only ordered keys, derivative tuples and units. No golden numeric answers.
    assert_eq!(
        digest(manifest.into_bytes()),
        "ddb1a5f96257e2d626185f5fac9d63d107b6763ab63ff3dc8d8dbc4e768472c3"
    );
    assert!(passed, "equilibrium parity failed, see {}", dir.display());
    assert_eq!(summary["passed_strict"], 1715);
    assert_eq!(summary["passed_rounding_noise"], 90);
    assert_eq!(summary["matched_refusals"], 2);
}

#[test]
fn common_control_requires_a_physical_state_and_the_original_path() {
    let c = suite()
        .iter()
        .find(|c| c.id == "eq.continuation.envelope")
        .unwrap();
    let rows: Vec<_> = c.rows.iter().map(|r| r.candidate.clone()).collect();
    for name in [
        "point.19.T",
        "point.20.phase",
        "point.23.x.2",
        "point.25.rho.1",
        "point.35.P",
    ] {
        let mut reference = rows.clone();
        let row = reference
            .iter_mut()
            .find(|r| r.key.observable == name)
            .unwrap();
        *row.value.as_mut().unwrap() *= 1. + 1e-8;
        let result = compare_rows(std::slice::from_ref(c), &reference);
        assert!(
            result
                .iter()
                .any(|r| r.candidate.key.observable == name && r.disposition == Disposition::Fail),
            "{name}"
        );
    }
}
#[test]
fn stability_diagnostics_cannot_hide_changes_to_the_minimum_or_descent() {
    let c = suite()
        .iter()
        .find(|c| c.id == "eq.stability.binary")
        .unwrap();
    let mut baseline: Vec<_> = c.rows.iter().map(|r| r.candidate.clone()).collect();
    let donor = "trial.0.donor_capacity_mol";
    let row = baseline
        .iter_mut()
        .find(|r| r.key.observable == donor)
        .unwrap();
    assert_eq!(row.value, None);
    row.value = Some(1.);
    row.cause = "-".into();
    *baseline
        .iter_mut()
        .find(|r| r.key.observable == "uncertainty")
        .unwrap()
        .value
        .as_mut()
        .unwrap() += f64::EPSILON;
    let tied = compare_rows(std::slice::from_ref(c), &baseline);
    for (name, cause) in [
        (donor, "unresolved_parent_tie"),
        ("uncertainty", "tpd_uncertainty_rounding"),
    ] {
        let row = tied
            .iter()
            .find(|r| r.candidate.key.observable == name)
            .unwrap();
        assert_eq!(row.disposition, Disposition::PassRoundingNoise);
        assert_eq!(row.cause, cause);
    }
    for name in [
        "uncertainty",
        "minimum",
        "trial.3.resolved",
        donor,
        "trial.0.tpd_over_rt",
    ] {
        let mut reference = baseline.clone();
        let row = reference
            .iter_mut()
            .find(|r| r.key.observable == name)
            .unwrap();
        *row.value.as_mut().unwrap() += if name == "uncertainty" {
            4. * f64::EPSILON
        } else {
            1e-8
        };
        let result = compare_rows(std::slice::from_ref(c), &reference);
        assert!(
            result
                .iter()
                .any(|r| r.candidate.key.observable == name && r.disposition == Disposition::Fail),
            "{name}"
        );
    }
}
