use crate::{
    compare::{Comparison, Disposition, Key, Row},
    protocol::{Batch, RequestCase},
    report,
    sha256::digest,
    stage2::valid_payload,
};
use std::{fmt::Write, fs, path::Path};

// Protocol v1 ordered keys, units and direction tuples, including all case
// and batch framing. No reference values or availability decisions are frozen.
const INVENTORY: &str = "5c3b57ca1323e64a3bbf402daab898641f763fceea165025b2132d32dc828829";

/// Preserve every reference row when the fixed-shape Stage 0 parser stops
/// at a divergent trial history. The complete framed reference inventory
/// must match independently before the ordered union can be compared.
pub fn validate_response(response: &str) -> Result<Vec<Row>, String> {
    if !response.ends_with('\n') || response.contains('\r') {
        return Err("invalid response framing".into());
    }
    let mut manifest = String::new();
    let mut rows = vec![];
    for line in response.lines() {
        if !line.starts_with("ROW\t") {
            writeln!(manifest, "{line}").unwrap();
            continue;
        }
        let fields = line.split('\t').collect::<Vec<_>>();
        let [
            "ROW",
            case,
            observable,
            order,
            indices,
            unit,
            status,
            bits,
            cause,
        ] = fields.as_slice()
        else {
            return Err("invalid fit row".into());
        };
        writeln!(manifest, "{}", fields[..6].join("\t")).unwrap();
        let key = Key {
            case: (*case).into(),
            observable: (*observable).into(),
            order: order.parse().map_err(|_| "invalid order")?,
            indices: (*indices).into(),
            unit: (*unit).into(),
        };
        let value = match (*status, *bits, *cause) {
            ("available", hex, "-")
                if hex.len() == 16
                    && hex
                        .bytes()
                        .all(|b| b.is_ascii_hexdigit() && !b.is_ascii_uppercase()) =>
            {
                let x = f64::from_bits(u64::from_str_radix(hex, 16).map_err(|_| "invalid bits")?);
                if !x.is_finite() {
                    return Err(format!("nonfinite value for {key:?}"));
                }
                Some(x)
            }
            ("unavailable", "-", s)
                if !s.is_empty()
                    && s != "-"
                    && s.bytes()
                        .all(|b| b.is_ascii_alphanumeric() || b"._:-".contains(&b)) =>
            {
                None
            }
            _ => return Err(format!("invalid status for {key:?}")),
        };
        rows.push(Row {
            key,
            value,
            cause: (*cause).into(),
        })
    }
    if digest(manifest.into_bytes()) != INVENTORY {
        return Err("unexpected fit reference inventory or framing".into());
    }
    Ok(rows)
}
pub fn run(bin: &Path, dir: &Path, cases: &[RequestCase]) -> Result<Vec<Comparison>, String> {
    for c in cases {
        if !valid_payload(c) {
            return Err(format!("invalid case {}", c.id));
        }
    }
    let mut batch = Batch::default();
    let outcome = batch.run(bin, cases, dir);
    let result = match outcome {
        Ok(()) => Ok(()),
        Err(e)
            if e.starts_with("unexpected row for ") || e.starts_with("invalid CASE_END for ") =>
        {
            Ok(())
        }
        Err(e) => Err(e),
    }
    .and_then(|()| {
        let response = fs::read_to_string(dir.join("response.tsv")).map_err(|e| e.to_string())?;
        batch.rows = validate_response(&response)?;
        Ok(())
    });
    let rows = if result.is_ok() {
        compare_rows(cases, &batch.rows)
    } else {
        crate::equilibrium::compare_inventory(cases, &batch.rows, false)
    };
    let inputs = serde_json::Value::Array(
        cases
            .iter()
            .map(|c| serde_json::json!({"case_id":c.id,"op":c.op,"payload":c.payload}))
            .collect(),
    );
    report::write(
        dir,
        &report::identities(bin),
        &batch.revision,
        &inputs,
        None,
        &rows,
        result.as_ref().err().map(String::as_str),
    )
    .map_err(|e| e.to_string())?;
    result.map(|()| rows)
}

// Protocol v1 transports strings in six-byte chunks. Compare the full
// successful diagnostic before interpreting any chunk. Preserve the raw
// messages in the report. Failed solves and refusal payloads stay exact.
pub fn compare_rows(cases: &[RequestCase], reference: &[Row]) -> Vec<Comparison> {
    let mut rows = crate::equilibrium::compare_rows(cases, reference);
    for i in 0..rows.len() {
        let key = &rows[i].candidate.key;
        let Some(label) = key.observable.strip_suffix("_len") else {
            continue;
        };
        if !matches!(label.rsplit('.').next(), Some("message" | "status")) {
            continue;
        }
        let prefix = format!("{label}.");
        let n = rows[i + 1..]
            .iter()
            .take_while(|v| {
                v.candidate.key.case == key.case && v.candidate.key.observable.starts_with(&prefix)
            })
            .count();
        let group = &mut rows[i..=i + n];
        if !group.iter().any(|v| v.disposition == Disposition::Fail)
            || group
                .iter()
                .any(|v| !matches!(v.cause, "-" | "bits_mismatch" | "missing_candidate"))
        {
            continue;
        }
        if let (Some(a), Some(b)) = (decode(group, true), decode(group, false))
            && equivalent_success(&a, &b)
        {
            for v in group {
                // Packed characters have no physical error scale.
                v.scale = None;
                v.limit = None;
                v.difference = None;
                v.disposition = Disposition::Pass;
                v.cause = "same_convergence_class";
            }
        }
    }
    rows
}

fn decode(group: &[Comparison], reference: bool) -> Option<String> {
    let mut fields = group.iter().map(|v| {
        if reference {
            v.reference.as_ref()
        } else {
            Some(&v.candidate)
        }
    });
    let len = fields.next()??.value?;
    if len.fract() != 0. || len <= 0. || len > 6. * group.len() as f64 {
        return None;
    }
    let mut bytes = vec![];
    for row in fields {
        let row = row?;
        if bytes.len() >= len as usize && row.cause == "missing_candidate" {
            continue;
        }
        let x = row.value?;
        if !(0.0..(1u64 << 48) as f64).contains(&x) || x.fract() != 0. {
            return None;
        }
        bytes.extend_from_slice(&(x as u64).to_be_bytes()[2..]);
    }
    let len = len as usize;
    if bytes.len() != len.next_multiple_of(6) || bytes[len..].iter().any(|&v| v != 0) {
        return None;
    }
    bytes.truncate(len);
    String::from_utf8(bytes).ok()
}

fn equivalent_success(a: &str, b: &str) -> bool {
    let successful = |s: &str| matches!(s, "SUCCESS" | "NEWTON_CONVERGED");
    if successful(a) && successful(b) {
        return true;
    }
    let parse = |s: &str| {
        let words = s.split(' ').collect::<Vec<_>>();
        let [
            status,
            "converged:",
            "residual",
            r,
            "against",
            "EQUILIBRIUM_ROW_RESIDUAL",
            tol,
            "after",
            it,
            "iterations,",
            "contraction",
            "absent,",
            "floor",
            floor,
            "amplification",
            "absent",
        ] = words.as_slice()
        else {
            return None;
        };
        if !successful(status.strip_suffix(':')?) {
            return None;
        }
        let r = r.parse::<f64>().ok()?;
        let tol = tol.parse::<f64>().ok()?;
        it.parse::<usize>().ok()?;
        let floor = match floor.strip_suffix(',')? {
            "absent" => None,
            s => Some(s.parse::<f64>().ok()?),
        };
        (tol.is_finite() && tol > 0. && (0.0..=tol).contains(&r)).then_some((r, tol, floor))
    };
    let (Some((r, t, f)), Some((s, u, g))) = (parse(a), parse(b)) else {
        return false;
    };
    t == u
        && (r - s).abs() <= 1e-12
        && match (f, g) {
            (None, None) => true,
            (Some(x), Some(y)) => {
                x.is_finite()
                    && y.is_finite()
                    && x >= 0.
                    && y >= 0.
                    && (x - y).abs() <= 1e-12 * x.max(y)
            }
            _ => false,
        }
}

#[test]
fn convergence_equivalence_preserves_decisions_and_residuals() {
    let msg = "NEWTON_CONVERGED: converged: residual 3e-15 against EQUILIBRIUM_ROW_RESIDUAL 1e-10 after 0 iterations, contraction absent, floor 2e-10, amplification absent";
    assert!(equivalent_success(
        msg,
        &msg.replace("NEWTON_CONVERGED", "SUCCESS")
            .replace("3e-15", "1e-15")
            .replace("0 iterations", "5 iterations")
    ));
    for (from, to) in [
        ("NEWTON_CONVERGED", "FAILURE"),
        ("1e-10", "1e-8"),
        ("3e-15", "5e-11"),
        ("3e-15", "NaN"),
        ("2e-10", "3e-10"),
        ("absent", "unknown"),
    ] {
        assert!(!equivalent_success(msg, &msg.replace(from, to)));
    }
}
