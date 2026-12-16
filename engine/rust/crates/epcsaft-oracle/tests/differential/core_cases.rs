use epcsaft_oracle::{core_cases::cases, run_suite};
use std::{env, path::PathBuf};

#[test]
fn live_core() {
    let oracle =
        PathBuf::from(env::var_os("EPCSAFT_RUST_ORACLE_BIN").expect("set EPCSAFT_RUST_ORACLE_BIN"));
    let directory = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../../../build/test-results/rust-oracle/core_cases");
    assert!(
        run_suite(&oracle, &directory, &cases()).unwrap(),
        "see {}",
        directory.display()
    );
}
