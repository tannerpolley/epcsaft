#![forbid(unsafe_code)]

mod compare;
mod protocol;
mod report;
mod sha256;

use compare::{Disposition, Key, Row, compare};
use std::{env, path::PathBuf, process::ExitCode};

struct Case {
    id: &'static str,
    temperature: f64,
    density: f64,
}

const CASES: [Case; 2] = [
    Case {
        id: "ideal_300k_1mol",
        temperature: 300.,
        density: 1.,
    },
    Case {
        id: "ideal_325k_2mol",
        temperature: 325.,
        density: 2.,
    },
];
const MOLAR_MASS: f64 = 0.03007;

impl Case {
    fn key(&self) -> Key {
        Key {
            case: self.id,
            observable: "pressure",
            order: 0,
            indices: "-",
            unit: "Pa",
        }
    }

    fn candidate(&self, factor: f64) -> Row {
        // Independent SI ideal-gas witness for the migration harness only.
        let pressure = self.density * self.temperature * (6.02214076e23 * 1.380649e-23);
        Row {
            key: self.key(),
            value: Some(pressure * factor),
            cause: "-",
        }
    }
}

fn smoke() -> Result<bool, String> {
    let mut args = env::args_os().skip(1);
    let usage = "usage: epcsaft-oracle smoke --oracle <absolute-path> [--report-dir <dir>] [--perturb-second-factor <number>]";
    if args.next().as_deref() != Some("smoke".as_ref()) {
        return Err(usage.into());
    }
    let mut oracle = None;
    let mut directory = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../../../build/test-results/rust-oracle");
    let mut factor = 1.;
    while let Some(flag) = args.next() {
        let value = args.next().ok_or(usage)?;
        match flag.to_str() {
            Some("--oracle") => oracle = Some(PathBuf::from(value)),
            Some("--report-dir") => directory = value.into(),
            Some("--perturb-second-factor") => {
                factor = value
                    .to_str()
                    .and_then(|s| s.parse::<f64>().ok())
                    .filter(|f| f.is_finite())
                    .ok_or(usage)?
            }
            _ => return Err(usage.into()),
        }
    }
    let oracle = oracle.ok_or(usage)?;
    let mut batch = protocol::Batch::default();
    let identities = report::identities(&oracle);
    let outcome = if identities["oracle_sha256"].is_null() {
        Err(format!("cannot read oracle binary {}", oracle.display()))
    } else {
        batch.run(&oracle)
    };
    let rows = CASES
        .iter()
        .enumerate()
        .map(|(i, case)| {
            compare(
                batch.rows[i],
                case.candidate(if i == 1 { factor } else { 1. }),
                None,
                None,
            )
        })
        .collect::<Vec<_>>();
    report::write(
        &directory,
        &identities,
        &batch.revision,
        factor,
        &rows,
        outcome.as_ref().err().map(String::as_str),
    )
    .map_err(|e| e.to_string())?;
    outcome?;
    Ok(rows.iter().all(|r| {
        matches!(
            r.disposition,
            Disposition::Pass | Disposition::PassRoundingNoise
        )
    }))
}

fn main() -> ExitCode {
    match smoke() {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::FAILURE,
        Err(error) => {
            eprintln!("{error}");
            ExitCode::from(2)
        }
    }
}
