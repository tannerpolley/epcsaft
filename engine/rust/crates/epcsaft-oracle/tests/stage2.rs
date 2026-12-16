#![forbid(unsafe_code)]
use epcsaft_oracle::stage2;

#[test]
fn property_manifest() {
    let cases = stage2::cases();
    for (name, order, cause) in [
        ("join.join", 5, "EnergyOrderUnavailable"),
        ("bad_unit.admit_document", 0, "InvalidUnit"),
        ("binary.residual_energy_action", 6, "EnergyOrderUnavailable"),
        ("bond.refusal", 0, "IonicInsertion"),
        ("aqueous.refusal", 0, "IonicReferenceBackground"),
    ] {
        let id = format!("props.{name}.{order}");
        assert!(
            cases
                .iter()
                .any(|c| c.id == id && c.rows.iter().any(|r| r.candidate.cause == cause)),
            "{id}"
        );
    }
    for order in 1..=4 {
        let id = format!("props.join.join.{order}");
        assert!(
            cases.iter().any(|c| c.id == id
                && c.rows
                    .iter()
                    .any(|r| r.candidate.key.order == order && r.candidate.value.is_some())),
            "{id}"
        );
    }
    for (name, twin) in [("binary", "reverse"), ("reverse", "binary")] {
        let case = cases
            .iter()
            .find(|c| c.id == format!("props.{name}.pressure_derivatives.0"))
            .unwrap();
        let cv_pp = case
            .rows
            .iter()
            .find(|r| r.candidate.key.observable == "H.2.1.1.action")
            .unwrap();
        assert!(
            cv_pp
                .replays
                .iter()
                .any(|k| k.case == format!("props.{twin}.pressure_derivatives.0"))
        );
        assert!(
            cv_pp
                .replays
                .iter()
                .any(|k| k.case == format!("props.{name}.pressure_cv_wide.0"))
        );
        assert!(
            cases
                .iter()
                .filter(|c| c.id.starts_with(&format!("props.{name}.")))
                .flat_map(|c| &c.rows)
                .any(|r| r.candidate.key.order == 5 && r.replays.len() == 1)
        );
    }
    assert!(
        cases
            .iter()
            .flat_map(|c| &c.rows)
            .all(|r| r.replays.is_empty() || matches!(r.candidate.key.order, 4 | 5))
    );
}
#[cfg(feature = "live-oracle")]
#[test]
fn live_properties() {
    use std::path::PathBuf;
    let oracle = PathBuf::from(std::env::var_os("EPCSAFT_RUST_ORACLE_BIN").unwrap());
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../../../build/test-results/rust-oracle/stage2");
    assert!(
        epcsaft_oracle::run_suite(&oracle, &dir, &stage2::cases()).unwrap(),
        "see {}",
        dir.display()
    );
}

#[cfg(feature = "live-oracle")]
#[test]
fn reject_changed_fixture() {
    use std::{
        io::Write,
        process::{Command, Stdio},
    };
    let mut c = stage2::cases().remove(0);
    // A changed order is still valid hex and a well-formed input.
    c.payload[2].replace_range(0..2, "01");
    let mut child = Command::new(std::env::var_os("EPCSAFT_RUST_ORACLE_BIN").unwrap())
        .arg("--batch")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    writeln!(
        child.stdin.take().unwrap(),
        "EPCSAFT_ORACLE_V1\tREQUEST\nCASE\t{}\t{}\t{}\nEND\t1",
        c.id,
        c.op,
        c.payload.join("\t")
    )
    .unwrap();
    let got = child.wait_with_output().unwrap();
    assert_eq!(got.status.code(), Some(2));
    assert!(
        String::from_utf8(got.stderr)
            .unwrap()
            .contains("fixture digest mismatch")
    );
}

#[cfg(feature = "live-oracle")]
#[test]
fn reject_perturbed_cancellation_witness() {
    let mut cases = stage2::cases();
    let case = cases
        .iter_mut()
        .find(|c| c.op == "mixing_properties")
        .unwrap();
    let witness = case
        .rows
        .iter_mut()
        .find(|r| r.candidate.key.observable == "mix_H")
        .unwrap();
    *witness.candidate.value.as_mut().unwrap() += 1.;
    let oracle = std::path::PathBuf::from(std::env::var_os("EPCSAFT_RUST_ORACLE_BIN").unwrap());
    let dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../../../build/test-results/rust-oracle/perturbed-aqueous");
    assert!(!epcsaft_oracle::run_suite(&oracle, &dir, std::slice::from_ref(case)).unwrap());
    let rows = std::fs::read_to_string(dir.join("rows.tsv")).unwrap();
    assert!(
        rows.lines()
            .any(|line| line.contains("\tmix_H\t") && line.contains("\tFail\toutside_limit\t"))
    );
}
