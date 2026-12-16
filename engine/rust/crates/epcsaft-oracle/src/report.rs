use crate::{
    CASES, MOLAR_MASS,
    compare::{Comparison, Disposition},
};
use serde_json::json;
use std::{
    fs,
    io::{self, Write},
    path::Path,
};

fn decimal(value: Option<f64>) -> String {
    value.map_or_else(|| "-".into(), |v| format!("{v:.17e}"))
}

fn bits(value: Option<f64>) -> String {
    value.map_or_else(|| "-".into(), |v| format!("{:016x}", v.to_bits()))
}

pub fn write(
    directory: &Path,
    oracle: &Path,
    revision: &str,
    factor: f64,
    rows: &[Comparison],
    error: Option<&str>,
) -> io::Result<()> {
    use Disposition::*;
    fs::create_dir_all(directory)?;
    let mut table = fs::File::create(directory.join("rows.tsv"))?;
    writeln!(
        table,
        "case_id\tobservable\torder\tindices\tunit\treference\treference_hex\tcandidate\tcandidate_hex\tscale\tlimit\tabs_diff\tdisposition\tcause\testimate_cpp\testimate_rust\treference_cause"
    )?;
    for row in rows {
        let key = row.candidate.key;
        let a = row.reference.and_then(|r| r.value);
        let b = row.candidate.value;
        let (cpp, rust) = row.estimates.unzip();
        writeln!(
            table,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:?}\t{}\t{}\t{}\t{}",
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
            row.reference.map_or("missing", |r| r.cause)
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
        "oracle":oracle.to_string_lossy(),"oracle_revision":revision,
        "crate":env!("CARGO_PKG_NAME"), "version":env!("CARGO_PKG_VERSION"),
        "debug_assertions":cfg!(debug_assertions),"arch":std::env::consts::ARCH,
        "inputs":CASES.map(|c|json!({"case_id":c.id,"temperature_K":c.temperature,"density_mol_m3":c.density,"molar_mass_kg_mol":MOLAR_MASS})),
        "perturb_second_factor":factor,"passed_strict":count(Pass),"passed_rounding_noise":count(PassRoundingNoise),
        "failed":count(Fail),"undecided":count(Undecided),"status":status,"error":error
    });
    fs::write(directory.join("summary.json"), summary.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compare::compare;

    #[test]
    fn retain_both_sides_of_mismatch() {
        let dir = std::env::temp_dir().join(format!("oracle-report-{}", std::process::id()));
        let rows = [0, 1].map(|i| {
            compare(
                Some(CASES[i].candidate(1.)),
                CASES[i].candidate(1. + i as f64),
                None,
                None,
            )
        });
        write(&dir, Path::new("fixture"), "test", 2., &rows, None).unwrap();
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
