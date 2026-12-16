#![cfg(feature = "live-oracle")]
#![forbid(unsafe_code)]

use serde_json::Value;
use std::{env, fs, path::PathBuf, process::Command};

fn run(name: &str, factor: f64, code: i32) {
    let oracle = PathBuf::from(
        env::var_os("EPCSAFT_RUST_ORACLE_BIN")
            .expect("set EPCSAFT_RUST_ORACLE_BIN to the absolute rust_oracle executable"),
    );
    assert!(
        oracle.is_absolute() && oracle.is_file(),
        "invalid EPCSAFT_RUST_ORACLE_BIN: {}",
        oracle.display()
    );
    let directory = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../../../build/test-results/rust-oracle")
        .join(name);
    fs::create_dir_all(&directory).unwrap();
    for file in ["rows.tsv", "summary.json"] {
        let path = directory.join(file);
        if path.exists() {
            fs::remove_file(path).unwrap();
        }
    }
    let path = if code == 2 {
        directory.join("nonexistent-oracle")
    } else {
        oracle
    };
    let mut command = Command::new(env!("CARGO_BIN_EXE_epcsaft-oracle"));
    command
        .arg("smoke")
        .arg("--oracle")
        .arg(&path)
        .arg("--report-dir")
        .arg(&directory);
    if factor != 1. {
        command
            .arg("--perturb-second-factor")
            .arg(factor.to_string());
    }
    let output = command.output().unwrap();
    assert_eq!(output.status.code(), Some(code), "{output:?}");
    let summary: Value =
        serde_json::from_slice(&fs::read(directory.join("summary.json")).unwrap()).unwrap();
    let table = fs::read_to_string(directory.join("rows.tsv")).unwrap();
    let mut lines = table.lines();
    let headers = lines.next().unwrap().split('\t').collect::<Vec<_>>();
    let rows = lines
        .map(|line| {
            headers
                .iter()
                .copied()
                .zip(line.split('\t'))
                .collect::<std::collections::HashMap<_, _>>()
        })
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 2);
    assert_eq!(
        summary["status"],
        ["pass", "fail", "infrastructure_error"][code as usize]
    );
    assert_eq!(summary["passed_rounding_noise"], 0);
    if code == 2 {
        assert_eq!(summary["undecided"], 2);
        assert!(rows.iter().all(|r| r["disposition"] == "Undecided"));
        return;
    }
    let ids = &summary["identities"];
    for key in [
        "git_revision",
        "rustc_version",
        "meson_build_type",
        "cpp_compiler",
    ] {
        assert!(
            ids[key].as_str().is_some_and(|s| !s.trim().is_empty()),
            "{key}: {ids}"
        );
    }
    assert!(ids["git_dirty"].is_boolean());
    assert_eq!(ids["oracle_path"], path.to_str().unwrap());
    let digest = ids["oracle_sha256"].as_str().unwrap();
    assert_eq!(digest.len(), 64);
    assert!(
        digest
            .bytes()
            .all(|c| c.is_ascii_hexdigit() && !c.is_ascii_uppercase())
    );
    assert_eq!(summary["oracle_revision"], "epcsaft-cpp");
    assert_eq!(summary["passed_strict"], 2 - code);
    assert_eq!(summary["failed"], code);
    assert_eq!(summary["undecided"], 0);
    for (i, id) in ["ideal_300k_1mol", "ideal_325k_2mol"].iter().enumerate() {
        let r = &rows[i];
        assert_eq!(
            (r["case_id"], r["observable"], r["unit"]),
            (*id, "pressure", "Pa")
        );
        let fail = i == 1 && code == 1;
        assert_eq!(r["disposition"], if fail { "Fail" } else { "Pass" });
        let number = |field: &str| r[field].parse::<f64>().unwrap();
        let (a, b) = (number("reference"), number("candidate"));
        assert_eq!(number("abs_diff"), (a - b).abs());
        assert_eq!(number("limit"), 1e-12 * a.abs().max(b.abs()));
        assert_eq!(number("abs_diff") > number("limit"), fail);
        if i == 1 && factor != 1. {
            assert!(number("abs_diff") > 0.);
        }
    }
}

#[test]
fn live_smoke() {
    run("smoke", 1., 0)
}
#[test]
fn inside_limit() {
    run("inside", 1. + 3e-13, 0)
}
#[test]
fn planted_error() {
    run("planted", 1. + 3e-12, 1)
}
#[test]
fn missing_binary_is_infrastructure_failure() {
    run("missing", 1., 2)
}

#[path = "differential/core_cases.rs"]
mod core_cases;

#[path = "differential/association.rs"]
mod association;

#[path = "differential/neutral.rs"]
mod neutral;

#[path = "differential/electrolyte.rs"]
mod electrolyte;

#[path = "differential/energy.rs"]
mod energy;
