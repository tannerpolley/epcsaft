//! Live Protocol v1 witnesses for declared observations and regression.
// Reuse native test declarations without shipping them in the fit library.
#[rustfmt::skip]
#[path = "../../../epcsaft-fit/tests/support_a/mod.rs"]
mod a;
#[rustfmt::skip]
#[path = "../../../epcsaft-fit/tests/support_b/mod.rs"]
mod b;
mod inference;
mod observations;
mod regression;
mod rows;
pub use crate::equilibrium::compare_rows;
use crate::{
    protocol::{RequestCase, encode_f64},
    stage2::{digest, rows::Rows},
};

const CASES: &[(&str, &str, f64)] = &[
    ("chart", "tied", 1.25),
    ("chart", "dense", 1.25),
    ("hold", "tied", 1.25),
    ("hold", "bracket", 1.25),
    ("chart", "tied", 0.),
    ("chart", "dense", 0.),
    ("residual", "activity", 0.75),
    ("residual", "activity", 0.7500000000000001),
    ("predict", "density", 200.),
    ("actions", "density", 200.),
    ("inputs", "density", 200.),
    ("predict", "salt", 298.15),
    ("actions", "salt", 298.15),
    ("project", "salt", 298.15),
    ("predict", "bubble", 180.),
    ("actions", "bubble", 180.),
    ("project", "bubble", 180.),
    ("predict", "virial", 300.),
    ("actions", "virial", 300.),
    ("project", "virial", 300.),
    ("predict", "mixing", 140.),
    ("actions", "mixing", 140.),
    ("project", "mixing", 140.),
    ("predict", "addition", 0.11),
    ("actions", "addition", 0.11),
    ("predict", "capped", 1.2),
    ("actions", "capped", 1.2),
    ("predict", "stability", 293.15),
    ("actions", "stability", 293.15),
    ("countercurrent", "lle", 293.15),
    ("residual", "activity", 0.8),
    ("residual", "activity", 0.),
    ("check_error", "activity", 0.8),
    ("measurement", "law", 0.),
    ("checks", "density", 200.),
    ("point", "law", 0.1),
    ("target", "law", 0.1),
    ("design", "law", 0.1),
    ("solve", "law", 0.),
    ("solve", "limit", 0.),
    ("solve", "overflow", 0.),
    ("solve", "expired", 0.),
    ("loss", "law", 0.),
    ("prior", "law", 0.),
    ("sequence", "law", 0.),
    ("covariance", "law", 0.),
    ("information", "law", 0.),
    ("minimax", "law", 0.),
    ("pareto", "law", 0.),
    ("screen", "law", 0.),
    ("global", "law", 0.),
    ("profile", "law", 0.),
    ("bootstrap", "law", 0.),
];

pub fn cases() -> Vec<RequestCase> {
    CASES
        .iter()
        .map(|&(operation, name, x)| {
            let op = format!("fit.{operation}");
            let id = format!("{op}.{name}.{}", encode_f64(x));
            let fixture = format!("{name}.v1");
            let fingerprint = digest(&op, &fixture, &x.to_be_bytes());
            let mut rows = Rows(&id, vec![]);
            match operation {
                "chart" | "hold" | "predict" | "actions" | "inputs" | "project"
                | "countercurrent" | "residual" | "check_error" | "checks" => {
                    observations::evaluate(&mut rows, operation, name, x)
                }
                _ => regression::evaluate(&mut rows, operation, name, x),
            }
            let rows = rows.1;
            RequestCase {
                id,
                op,
                payload: vec![fixture, fingerprint, encode_f64(x)],
                rows,
            }
        })
        .collect()
}
mod batch;
pub use batch::{run, validate_response};
