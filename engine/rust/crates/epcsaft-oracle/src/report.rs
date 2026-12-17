use crate::compare::{Comparison, Disposition};
use serde_json::{Value, json};
use std::{
    fs,
    io::{self, Write},
    path::Path,
    process::Command,
};

fn decimal(value: Option<f64>) -> String {
    value.map_or_else(|| "-".into(), |v| format!("{v:.17e}"))
}

fn bits(value: Option<f64>) -> String {
    value.map_or_else(|| "-".into(), |v| format!("{:016x}", v.to_bits()))
}

fn command(program: &str, args: &[&str]) -> Option<String> {
    let output = Command::new(program)
        .args(args)
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .output()
        .ok()?;
    output
        .status
        .success()
        .then(|| String::from_utf8_lossy(&output.stdout).trim().to_owned())
}

pub fn identities(oracle: &Path) -> Value {
    let info = oracle.parent().unwrap_or(Path::new(".")).join("meson-info");
    let read = |file: &str| -> Value {
        fs::read(info.join(file))
            .ok()
            .and_then(|bytes| serde_json::from_slice(&bytes).ok())
            .unwrap_or_default()
    };
    let options = read("intro-buildoptions.json");
    let build_type = options
        .as_array()
        .and_then(|opts| opts.iter().find(|o| o["name"] == "buildtype"))
        .map(|o| &o["value"]);
    let compilers = read("intro-compilers.json");
    let cpp = &compilers["host"]["cpp"];
    json!({
        "git_revision":command("git",&["rev-parse","HEAD"]),
        "git_dirty":command("git",&["status","--porcelain"]).map(|s|!s.is_empty()),
        "oracle_path":oracle.to_string_lossy(),
        "oracle_sha256":fs::read(oracle).ok().map(crate::sha256::digest),
        "rustc_version":command("rustc",&["-V"]),
        "meson_build_type":build_type,
        "cpp_compiler":cpp["full_version"],
    })
}

pub fn write(
    directory: &Path,
    identities: &Value,
    revision: &str,
    inputs: &Value,
    factor: Option<f64>,
    rows: &[Comparison],
    error: Option<&str>,
) -> io::Result<()> {
    use Disposition::*;
    fs::create_dir_all(directory)?;
    let mut table = fs::File::create(directory.join("rows.tsv"))?;
    writeln!(
        table,
        "case_id\tobservable\torder\tindices\tunit\treference\treference_hex\tcandidate\tcandidate_hex\tscale\tlimit\tabs_diff\tdisposition\tcause\testimate_cpp\testimate_rust\treference_cause\tcandidate_cause\twider"
    )?;
    for row in rows {
        let key = &row.candidate.key;
        let a = row.reference.as_ref().and_then(|r| r.value);
        let b = row.candidate.value;
        let (cpp, rust) = row.estimates.unzip();
        writeln!(
            table,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:?}\t{}\t{}\t{}\t{}\t{}\t{}",
            key.case,
            key.observable,
            key.order,
            key.indices,
            key.unit,
            decimal(a),
            bits(a),
            decimal(b),
            bits(b),
            decimal(row.scale),
            decimal(row.limit),
            decimal(row.difference),
            row.disposition,
            row.cause,
            decimal(cpp),
            decimal(rust),
            row.reference
                .as_ref()
                .map_or("missing", |r| r.cause.as_str()),
            row.candidate.cause,
            decimal(row.wider)
        )?;
    }
    let count = |kind| rows.iter().filter(|r| r.disposition == kind).count();
    let status = if error.is_some() {
        "infrastructure_error"
    } else if count(Fail) + count(Undecided) > 0 {
        "fail"
    } else {
        "pass"
    };
    let summary = json!({
        "identities":identities, "oracle":identities["oracle_path"],"oracle_revision":revision,
        "crate":env!("CARGO_PKG_NAME"), "version":env!("CARGO_PKG_VERSION"),
        "debug_assertions":cfg!(debug_assertions),"arch":std::env::consts::ARCH,
        "inputs":inputs, "matched_refusals":count(MatchedRefusal),
        "perturb_second_factor":factor,"passed_strict":count(Pass),"passed_rounding_noise":count(PassRoundingNoise),
        "failed":count(Fail),"undecided":count(Undecided),"status":status,"error":error
    });
    fs::write(directory.join("summary.json"), summary.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        CASES,
        compare::{Mode, compare},
    };

    #[test]
    fn retain_both_sides_of_mismatch() {
        let dir = std::env::temp_dir().join(format!("oracle-report-{}", std::process::id()));
        let rows = [0, 1].map(|i| {
            compare(
                Some(CASES[i].candidate(1.)),
                CASES[i].candidate(1. + i as f64),
                Mode::Relative1e12,
                None,
                None,
            )
        });
        write(
            &dir,
            &json!({"oracle_path":"fixture"}),
            "test",
            &json!([]),
            Some(2.),
            &rows,
            None,
        )
        .unwrap();
        let table = fs::read_to_string(dir.join("rows.tsv")).unwrap();
        assert!(table.lines().nth(1).unwrap().contains("\tPass\t"));
        assert!(table.lines().nth(2).unwrap().contains("\tFail\t"));
        let summary: serde_json::Value =
            serde_json::from_slice(&fs::read(dir.join("summary.json")).unwrap()).unwrap();
        assert_eq!(summary["passed_strict"], 1);
        assert_eq!(summary["failed"], 1);
        fs::remove_dir_all(dir).unwrap();
    }
}
