#![forbid(unsafe_code)]
use epcsaft_oracle::{
    compare::Disposition,
    fit::{cases, compare_rows, run, validate_response},
    protocol::RequestCase,
    sha256::digest,
};
use std::{collections::HashSet, fmt::Write, path::Path, sync::OnceLock};
fn suite() -> &'static [RequestCase] {
    static CASES: OnceLock<Vec<RequestCase>> = OnceLock::new();
    CASES.get_or_init(cases)
}
#[test]
fn manifest() {
    let cases = suite();
    assert_eq!(cases.len(), 53);
    assert_eq!(
        cases.iter().map(|c| &c.op).collect::<HashSet<_>>().len(),
        26
    );
    let mut request = String::from("EPCSAFT_ORACLE_V1\tREQUEST\n");
    for c in cases {
        let mut keys = HashSet::new();
        assert!(!c.rows.is_empty());
        if c.op == "fit.countercurrent" {
            for prefix in ["cold.", "reused."] {
                for stage in 0..2 {
                    let key = format!("{prefix}stage.{stage}.");
                    for field in [
                        "T",
                        "P",
                        "amount.0",
                        "x.0",
                        "rho.0",
                        "residual.0",
                        "classified.0",
                    ] {
                        assert!(
                            c.rows.iter().any(|e| {
                                e.candidate.key.observable == format!("{key}{field}")
                                    && e.candidate.value.is_some()
                            }),
                            "missing stage state {key}{field}"
                        );
                    }
                }
            }
        }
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
    assert_eq!(
        digest(request.into_bytes()),
        "98c056bb419da19fec2b5dcae0c37df29d740f3f0239730333fd7b7e5dc652ee"
    );
}
#[test]
fn rejects_bad_protocol_and_stale_fingerprint() {
    for response in [
        "EPCSAFT_ORACLE_V1\tRESPONSE\tepcsaft-cpp\nEND\t0\t0\n",
        "ROW\tx\ty\t0\t-\t1\tavailable\t7ff0000000000000\t-\n",
        "ROW\tx\ty\t0\t-\t1\tunavailable\t-\t-\n",
    ] {
        assert!(validate_response(response).is_err())
    }
    let mut c = suite()[0].clone();
    let replacement = if c.payload[1].starts_with('0') {
        "1"
    } else {
        "0"
    };
    c.payload[1].replace_range(..1, replacement);
    let absent = Path::new("absent");
    assert_eq!(
        run(absent, absent, std::slice::from_ref(&c)).unwrap_err(),
        format!("invalid case {}", c.id)
    );
}
#[test]
fn rejects_planted_defect_and_changed_refusal() {
    let c = suite()
        .iter()
        .find(|c| c.op == "fit.residual" && c.payload[2] == "0000000000000000")
        .unwrap();
    let mut reference = c
        .rows
        .iter()
        .map(|e| e.candidate.clone())
        .collect::<Vec<_>>();
    let compare = |rows: &[_]| {
        compare_rows(std::slice::from_ref(c), rows)
            .into_iter()
            .filter(|v| v.disposition == Disposition::Fail)
            .map(|v| v.candidate.key.observable)
            .collect::<Vec<_>>()
    };
    assert!(compare(&reference).is_empty());
    *reference
        .iter_mut()
        .find(|r| r.key.observable == "difference.value")
        .unwrap()
        .value
        .as_mut()
        .unwrap() += 1e-9;
    assert_eq!(compare(&reference), ["difference.value"]);
    reference
        .iter_mut()
        .find(|r| r.key.observable == "log.value")
        .unwrap()
        .cause = "nonfinite".into();
    assert_eq!(compare(&reference), ["difference.value", "log.value"]);
}
#[cfg(feature = "live-oracle")]
#[test]
fn live_fit() {
    use std::path::PathBuf;
    let bin = PathBuf::from(std::env::var_os("EPCSAFT_RUST_ORACLE_BIN").unwrap());
    let profile = if cfg!(debug_assertions) {
        "debug"
    } else {
        "release"
    };
    let dir = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../../build/test-results/rust-oracle/stage4")
        .join(profile);
    let rows = run(&bin, &dir, suite()).unwrap();
    assert_eq!(rows.iter().filter(|r| r.reference.is_some()).count(), 6042);
    let response = std::fs::read_to_string(dir.join("response.tsv")).unwrap();
    assert!(validate_response(&response.replacen("CASE_END", "CASE_BAD", 1)).is_err());
    assert!(validate_response(&response.replacen("available\t", "invalid\t", 1)).is_err());
    // Set this to the other build's rows.tsv to compare every returned bit,
    // status, unavailable reason, order, and comparator decision.
    if let Some(peer) = std::env::var_os("EPCSAFT_FIT_PEER_ROWS") {
        let actual = digest(std::fs::read(dir.join("rows.tsv")).unwrap());
        assert_eq!(
            actual,
            digest(std::fs::read(peer).unwrap()),
            "profile disagreement"
        );
        eprintln!("identical debug and release rows {actual}");
    }
    for stage_a in [true, false] {
        let cases = suite()
            .iter()
            .filter(|c| {
                matches!(
                    c.op.as_str(),
                    "fit.chart"
                        | "fit.hold"
                        | "fit.predict"
                        | "fit.project"
                        | "fit.actions"
                        | "fit.inputs"
                        | "fit.residual"
                        | "fit.check_error"
                        | "fit.measurement"
                        | "fit.countercurrent"
                ) == stage_a
            })
            .collect::<Vec<_>>();
        let ops = cases.iter().map(|c| &c.op).collect::<HashSet<_>>();
        let ids = cases.iter().map(|c| &c.id).collect::<HashSet<_>>();
        let stage = rows
            .iter()
            .filter(|r| ids.contains(&r.candidate.key.case))
            .collect::<Vec<_>>();
        let reference = stage
            .iter()
            .filter(|r| r.reference.is_some())
            .collect::<Vec<_>>();
        let count = |d| reference.iter().filter(|r| r.disposition == d).count();
        let worst = reference
            .iter()
            .filter(|r| r.disposition == Disposition::Pass)
            .filter_map(|r| Some(r.difference? / r.scale?))
            .fold(0.0, f64::max);
        eprintln!(
            "stage={} ops={} cases={} reference_rows={} strict_passed={} matched_refusals={} failed={} undecided={} extra_candidate={} worst_scaled_error={worst:e}",
            if stage_a { "4A" } else { "4B" },
            ops.len(),
            cases.len(),
            reference.len(),
            count(Disposition::Pass),
            count(Disposition::MatchedRefusal),
            count(Disposition::Fail),
            count(Disposition::Undecided),
            stage.len() - reference.len()
        );
    }
    let count = |d| rows.iter().filter(|r| r.disposition == d).count();
    eprintln!(
        "strict={} refusal={} failed={} undecided={} report={}",
        count(Disposition::Pass),
        count(Disposition::MatchedRefusal),
        count(Disposition::Fail),
        count(Disposition::Undecided),
        dir.display()
    );
    assert!(
        rows.iter().all(|r| matches!(
            r.disposition,
            Disposition::Pass | Disposition::MatchedRefusal
        )),
        "fit parity failed, see {}",
        dir.display()
    );
}
