#![forbid(unsafe_code)]
pub mod compare;
pub mod core_cases;
pub mod equilibrium;
pub mod fit;
pub mod protocol;
pub mod report;
pub mod sha256;
pub mod stage2;
use compare::{Disposition, Expected, Key, Row};
use protocol::{Batch, RequestCase};
use std::path::Path;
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
            case: self.id.into(),
            observable: "pressure".into(),
            order: 0,
            indices: "-".into(),
            unit: "Pa".into(),
        }
    }

    fn candidate(&self, factor: f64) -> Row {
        // Independent SI ideal-gas witness for the migration harness only.
        let pressure = self.density * self.temperature * (6.02214076e23 * 1.380649e-23);
        Row {
            key: self.key(),
            value: Some(pressure * factor),
            cause: "-".into(),
        }
    }
}

fn smoke_cases(factor: f64) -> Vec<RequestCase> {
    CASES
        .iter()
        .enumerate()
        .map(|(i, c)| RequestCase {
            id: c.id.into(),
            op: "ideal_state_pressure".into(),
            payload: [c.temperature, c.density, MOLAR_MASS]
                .map(protocol::encode_f64)
                .to_vec(),
            rows: vec![Expected::new(
                c.candidate(if i == 1 { factor } else { 1. }),
                compare::Mode::Relative1e12,
            )],
        })
        .collect()
}
pub fn run_smoke(oracle: &Path, directory: &Path, factor: f64) -> Result<bool, String> {
    run(oracle, directory, &smoke_cases(factor), Some(factor))
}
/// Returns false for parity failures. Infrastructure errors retain partial results.
pub fn run_suite(oracle: &Path, directory: &Path, cases: &[RequestCase]) -> Result<bool, String> {
    run(oracle, directory, cases, None)
}
fn run(
    oracle: &Path,
    directory: &Path,
    cases: &[RequestCase],
    factor: Option<f64>,
) -> Result<bool, String> {
    let identities = report::identities(oracle);
    let mut batch = Batch::default();
    let outcome = batch.run(oracle, cases, directory);
    let expected = cases.iter().flat_map(|c| &c.rows).collect::<Vec<_>>();
    let indices = expected
        .iter()
        .enumerate()
        .map(|(i, e)| (&e.candidate.key, i))
        .collect::<std::collections::HashMap<_, _>>();
    let reference = |i: usize| batch.rows.get(i);
    let mut rows = if cases.iter().all(|c| c.op.starts_with("eq.")) {
        equilibrium::compare_inventory(cases, &batch.rows, outcome.is_ok())
    } else {
        expected
            .iter()
            .enumerate()
            .map(|(i, e)| {
                let estimates = if e.replays.is_empty() {
                    None
                } else {
                    e.replays.iter().try_fold((0_f64, 0_f64), |(a, b), k| {
                        let j = *indices.get(k)?;
                        let cpp = (reference(i)?.value? - reference(j)?.value?).abs();
                        let rust = (e.candidate.value? - expected[j].candidate.value?).abs();
                        (cpp.is_finite() && rust.is_finite()).then_some((a.max(cpp), b.max(rust)))
                    })
                };
                compare::compare_expected(reference(i).cloned(), e, estimates)
            })
            .collect::<Vec<_>>()
    };
    core_cases::compare_wide(cases, &mut rows);
    let inputs = if factor.is_some() {
        serde_json::json!(CASES.map(|c|serde_json::json!({"case_id":c.id,"temperature_K":c.temperature,"density_mol_m3":c.density,"molar_mass_kg_mol":MOLAR_MASS})))
    } else {
        serde_json::Value::Array(
            cases
                .iter()
                .map(|c| serde_json::json!({"case_id":c.id,"op":c.op,"payload":c.payload}))
                .collect(),
        )
    };
    report::write(
        directory,
        &identities,
        &batch.revision,
        &inputs,
        factor,
        &rows,
        outcome.as_ref().err().map(String::as_str),
    )
    .map_err(|e| e.to_string())?;
    outcome?;
    Ok(rows.iter().all(|r| {
        matches!(
            r.disposition,
            Disposition::Pass | Disposition::PassRoundingNoise | Disposition::MatchedRefusal
        )
    }))
}
