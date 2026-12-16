#![forbid(unsafe_code)]

use epcsaft_oracle::run_smoke;
use std::{env, path::PathBuf, process::ExitCode};
fn run() -> Result<bool, String> {
    let mut args = env::args_os().skip(1);
    let usage = "usage: epcsaft-oracle <smoke|stage2> --oracle <absolute-path> [--report-dir <dir>] [--perturb-second-factor <number>]";
    let stage2 = match args.next().as_deref().and_then(|s| s.to_str()) {
        Some("smoke") => false,
        Some("stage2") => true,
        _ => return Err(usage.into()),
    };
    let mut oracle = None;
    let mut directory = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../../../build/test-results/rust-oracle");
    if stage2 {
        directory.push("stage2");
    }
    let mut factor = 1.;
    while let Some(flag) = args.next() {
        let value = args.next().ok_or(usage)?;
        match flag.to_str() {
            Some("--oracle") => oracle = Some(PathBuf::from(value)),
            Some("--report-dir") => directory = value.into(),
            Some("--perturb-second-factor") if !stage2 => {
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
    if stage2 {
        epcsaft_oracle::run_suite(&oracle, &directory, &epcsaft_oracle::stage2::cases())
    } else {
        run_smoke(&oracle, &directory, factor)
    }
}

fn main() -> ExitCode {
    match run() {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::FAILURE,
        Err(error) => {
            eprintln!("{error}");
            ExitCode::from(2)
        }
    }
}
