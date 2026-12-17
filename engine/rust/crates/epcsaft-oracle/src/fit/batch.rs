use super::compare_rows;
use crate::{
    compare::{Comparison, Key, Row},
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
