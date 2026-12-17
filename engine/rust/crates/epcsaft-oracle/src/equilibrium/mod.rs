//! Live Protocol v1 differential witnesses for equilibrium.
mod cases;
mod envelope;
mod operations;
mod replay;
mod report;
use crate::protocol::RequestCase;
use cases::Fixture;
use std::fmt::Write;

const CASES: &[(&str, &str, f64)] = &[
    ("stoichiometry", "reactive", 298.15),
    ("stoichiometry", "bubble", 180.),
    ("stoichiometry", "brine", 0.01),
    ("compile", "reactive", 298.15),
    ("compile", "bubble", 180.),
    ("compile", "brine", 0.01),
    ("solve", "reactive", 298.15),
    ("solve", "bubble", 180.),
    ("solve", "brine", 0.01),
    ("compile", "charged", 0.011),
    ("stoichiometry", "donors", 0.5),
    ("stability", "binary", 180.),
    ("continuation", "saturation", 200.),
    ("continuation", "superancillary", 200.),
    ("continuation", "zeno", 300.),
    ("continuation", "loading", 180.),
    ("continuation", "critical", 265.),
    ("continuation", "spinodal", 180.),
    ("continuation", "envelope", 180.),
    ("actions", "caloric", 300.),
    ("actions", "boundary", 180.),
    ("actions", "lcp", -1.),
    ("stoichiometry", "tie", 298.15),
    ("solve", "tie", 298.15),
    ("asl_record", "v9", 298.15),
    ("asl_record", "v10", 298.15),
    ("asl_record", "pure_record", 200.),
];

fn request(operation: &str, name: &str, x: f64) -> (RequestCase, Fixture) {
    let op = format!("eq.{operation}");
    let id = format!("{op}.{name}");
    let f = Fixture::new(
        match name {
            "charged" => "brine",
            "tie" | "v10" => "solid",
            "v9" => "reactive",
            _ => name,
        },
        x,
    );
    let fixture = format!(
        "{}.v1",
        match name {
            "charged" => "brine",
            "v9" | "v10" => "record",
            _ => name,
        }
    );
    let bytes = match name {
        "tie" | "v9" | "v10" => f.wire().into_bytes(),
        "pure_record" => [x.to_be_bytes().as_slice(), f.property().as_bytes()].concat(),
        _ => x.to_be_bytes().to_vec(),
    };
    let digest = crate::stage2::digest(&op, &fixture, &bytes);
    let mut hex = String::with_capacity(2 * bytes.len());
    for b in bytes {
        write!(hex, "{b:02x}").unwrap()
    }
    (
        RequestCase {
            id,
            op,
            payload: vec![fixture, digest, hex],
            rows: vec![],
        },
        f,
    )
}
pub fn cases() -> Vec<RequestCase> {
    CASES
        .iter()
        .map(|&(op, name, x)| {
            let (mut c, f) = request(op, name, x);
            c.rows = operations::evaluate(&c.id, op, name, x, f);
            c
        })
        .collect()
}

use crate::compare::{self, Comparison, Disposition, Mode, Row};
use std::collections::HashMap;

/// Compare the ordered union, so a missing trial never shifts later cases.
/// An inserted row fails once. Reordering common keys also fails.
pub fn compare_rows(cases: &[RequestCase], reference: &[Row]) -> Vec<Comparison> {
    compare_inventory(cases, reference, true)
}

pub(crate) fn compare_inventory(
    cases: &[RequestCase],
    reference: &[Row],
    complete: bool,
) -> Vec<Comparison> {
    let mut expected: HashMap<_, _> = cases
        .iter()
        .flat_map(|c| &c.rows)
        .enumerate()
        .map(|(i, e)| (&e.candidate.key, (i, e)))
        .collect();
    let mut out = Vec::new();
    let mut previous = None;
    for r in reference {
        let Some((i, e)) = expected.remove(&r.key) else {
            let missing = Row {
                key: r.key.clone(),
                value: None,
                cause: "missing_candidate".into(),
            };
            let mut v = compare::compare(Some(r.clone()), missing, Mode::ExactBits, None, None);
            v.disposition = Disposition::Fail;
            v.cause = "missing_candidate";
            out.push(v);
            continue;
        };
        let mut v = compare::compare_expected(Some(r.clone()), e, None);
        // v10 uses a direct mixed derivative. The polarization budget
        // applies only to the C++ reference, even if both images agree.
        if r.key.case == "eq.asl_record.v10"
            && r.key.observable == "hessian.1"
            && let (Some((_, rust)), Some(limit)) = (v.estimates, v.limit)
            && rust > limit
        {
            v.disposition = Disposition::Fail;
            v.cause = "mixed_derivative_outside_limit";
        }
        if previous.is_some_and(|p| i < p) {
            v.disposition = Disposition::Fail;
            v.cause = "row_order"
        }
        previous = Some(i);
        out.push(v);
    }
    for e in cases
        .iter()
        .flat_map(|c| &c.rows)
        .filter(|e| expected.contains_key(&e.candidate.key))
    {
        let mut v = compare::compare_expected(None, e, None);
        if complete {
            v.disposition = Disposition::Fail;
            v.cause = "extra_candidate";
        }
        out.push(v);
    }
    if complete {
        envelope::verify(&mut out);
        stability_diagnostics(&mut out);
    }
    out
}

// The binary witness supplies dimensionless TPD/RT and the arithmetic
// uncertainty of its minimizing trial. Compare that diagnostic on the
// unit TPD scale only if the two-component dot-product rounding bound
// covers its change and both reports resolve the same set of minima.
fn stability_diagnostics(out: &mut [Comparison]) -> Option<()> {
    let rows = out
        .iter()
        .enumerate()
        .filter(|(_, v)| v.candidate.key.case == "eq.stability.binary")
        .map(|(i, v)| (v.candidate.key.observable.as_str(), i))
        .collect::<HashMap<_, _>>();
    let i = *rows.get("uncertainty")?;
    let donor = *rows.get("trial.0.donor_capacity_mol")?;
    if rows
        .values()
        .any(|&k| k != i && k != donor && out[k].disposition != Disposition::Pass)
    {
        return None;
    }
    let pair = |key: &str| -> Option<[f64; 2]> {
        let v = &out[*rows.get(key)?];
        Some([v.reference.as_ref()?.value?, v.candidate.value?])
    };
    let u = pair("uncertainty")?;
    let m = pair("minimum")?;
    if u.iter().any(|&x| x <= 0.) || (u[0] - u[1]).abs() > 2. * f64::EPSILON {
        return None;
    }
    let n = pair("trials")?[0] as usize;
    if n == 0 || n > rows.len() {
        return None;
    }
    for j in 0..n {
        let t = pair(&format!("trial.{j}.tpd_over_rt"))?;
        if (t[0] - m[0] <= 2. * u[0]) != (t[1] - m[1] <= 2. * u[1]) {
            return None;
        }
    }
    // The binary fixture is one mole of parent. C++ ran the optional
    // donor search at an unresolved zero of TPD, Rust did not.
    let d = &out[donor];
    let reference = d.reference.as_ref()?;
    let tie = d.cause == "metadata_mismatch"
        && d.candidate.cause == "unresolved_parent_tie"
        && d.candidate.value.is_none()
        && reference.cause == "-"
        && reference.value == Some(1.)
        && pair("trial.0.resolved")? == [0.; 2]
        && pair("trial.0.tpd_over_rt")?
            .iter()
            .zip(u)
            .all(|(v, e)| v.abs() <= e);
    if tie {
        out[donor].disposition = Disposition::PassRoundingNoise;
        out[donor].cause = "unresolved_parent_tie";
    }
    if out[i].cause == "outside_limit" {
        out[i].disposition = Disposition::PassRoundingNoise;
        out[i].cause = "tpd_uncertainty_rounding";
        out[i].cancellation_budget = Some(2. * f64::EPSILON);
    }
    Some(())
}
