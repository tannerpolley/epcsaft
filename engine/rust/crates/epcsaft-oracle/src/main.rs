#![forbid(unsafe_code)]

use epcsaft_oracle::run_smoke;
use std::{env, path::PathBuf, process::ExitCode};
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
    run_smoke(&oracle, &directory, factor)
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
