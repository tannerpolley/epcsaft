use crate::compare::{Expected, Key, Row};
use std::{
    collections::{HashMap, HashSet},
    fs,
    io::Write,
    path::Path,
    process::{Command, Stdio},
    thread,
};

#[derive(Clone, Debug)]
pub struct RequestCase {
    pub id: String,
    pub op: String,
    pub payload: Vec<String>,
    pub rows: Vec<Expected>,
}

pub fn encode_f64(value: f64) -> String {
    format!("{:016x}", value.to_bits())
}
fn token(s: &str) -> bool {
    !s.is_empty()
        && s.bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"._:-".contains(&b))
}
fn tuple(order: u8, s: &str) -> bool {
    if order == 0 {
        return s == "-";
    }
    let mut prev = None;
    let mut count = 0;
    for field in s.split('.') {
        let Ok(i) = field.parse::<usize>() else {
            return false;
        };
        if i.to_string() != field || prev.is_some_and(|p| p >= i) {
            return false;
        }
        prev = Some(i);
        count += 1;
    }
    count == order
}
fn energy_column_unit(unit: &str) -> bool {
    let Some(rest) = unit.strip_prefix("mol_per_") else {
        return false;
    };
    let mut axes = rest.split("_per_");
    let valid = |a| matches!(a, "K" | "m3" | "mol" | "A");
    valid(axes.next().unwrap()) && axes.next().is_none_or(valid) && axes.next().is_none()
}
fn validate(cases: &[RequestCase]) -> Result<(), String> {
    let mut ids = HashSet::new();
    let mut keys = HashMap::new();
    if cases.is_empty() {
        return Err("empty suite".into());
    }
    let equilibrium = cases[0].op.starts_with("eq.");
    for c in cases {
        if c.op.starts_with("eq.") != equilibrium
            || !token(&c.id)
            || !ids.insert(&c.id)
            || !token(&c.op)
            || c.payload.is_empty()
            || c.payload.iter().any(|s| !token(s))
            || c.rows.is_empty()
            || ((c.payload[0].starts_with("props.") || c.op.starts_with("eq."))
                && !crate::stage2::valid_payload(c))
        {
            return Err(format!("invalid case {}", c.id));
        }
        for e in &c.rows {
            let r = &e.candidate;
            let k = &r.key;
            if k.case != c.id
                || !token(&k.observable)
                || keys.insert(k, e).is_some()
                || (matches!(c.op.as_str(), "core_wide" | "core_wide_ref")
                    && e.mode != crate::compare::Mode::ExactBits)
                || k.order > 6
                || !tuple(k.order, &k.indices)
                || !(energy_column_unit(&k.unit)
                    || matches!(
                        k.unit.as_str(),
                        "Pa" | "1"
                            | "mol"
                            | "A"
                            | "A2"
                            | "A3"
                            | "per_A"
                            | "per_A2"
                            | "per_A3"
                            | "K"
                            | "J_per_mol"
                            | "J_per_mol_K"
                            | "J"
                            | "s"
                            | "decades"
                            | "J_per_mol_A"
                            | "kg_per_m3"
                            | "kg_per_m3_K"
                            | "kg_per_m3_Pa"
                            | "mol_per_m3_Pa"
                            | "m3_per_mol_K"
                            | "m6_per_mol2_K"
                            | "kg_per_mol"
                            | "mol_per_m3_K"
                            | "J_per_mol_K2"
                            | "mol_per_m3"
                            | "m3_per_mol"
                            | "m6_per_mol2"
                            | "m9_per_mol3"
                            | "per_Pa"
                            | "per_K"
                            | "per_K2"
                            | "per_K3"
                            | "K_per_Pa"
                            | "Pa_m3_per_mol"
                            | "mol_per_kg"
                            | "kg_per_mol_salt"
                            | "Pa_per_K"
                            | "Pa_per_K2"
                            | "Pa_m6_per_mol2"
                            | "Pa_m3_per_mol_K"
                            | "C"
                            | "F_per_m"
                            | "J_per_K"
                            | "per_mol"
                            | "C_per_mol"
                            | "m_per_s"
                            | "m_per_A"
                            | "C_m_per_D"
                            | "J_A3_per_D2"
                            | "Aneg3_per_mol_mneg3"
                    ))
                || match r.value {
                    Some(x) => !x.is_finite() || r.cause != "-" || k.order > 5,
                    None => !token(&r.cause) || r.cause == "-",
                }
                || e.natural_scale.is_some_and(|s| !s.is_finite() || s <= 0.)
            {
                return Err(format!("invalid manifest row {k:?}"));
            }
        }
    }
    for e in cases.iter().flat_map(|c| &c.rows) {
        let k = &e.candidate.key;
        for replay in &e.replays {
            if keys.get(replay).is_none_or(|r| {
                r.candidate.value.is_none() || (!r.replays.is_empty() && !r.replays.contains(k))
            }) || replay.case == k.case
                || replay.order != k.order
                || replay.unit != k.unit
                || replay.observable != k.observable
                || replay.indices != k.indices
                || !matches!(k.order, 4 | 5)
            {
                return Err(format!("invalid replay {replay:?}"));
            }
        }
    }
    Ok(())
}

#[derive(Default)]
pub struct Batch {
    pub revision: String,
    pub rows: Vec<Row>,
}
impl Batch {
    pub fn run(
        &mut self,
        path: &Path,
        cases: &[RequestCase],
        directory: &Path,
    ) -> Result<(), String> {
        *self = Self::default();
        fs::create_dir_all(directory).map_err(|e| e.to_string())?;
        let save = |name: &str, bytes: &[u8]| {
            fs::write(directory.join(name), bytes).map_err(|e| e.to_string())
        };
        let mut request = String::from("EPCSAFT_ORACLE_V1\tREQUEST\n");
        for c in cases {
            request.push_str(&format!(
                "CASE\t{}\t{}\t{}\n",
                c.id,
                c.op,
                c.payload.join("\t")
            ))
        }
        request.push_str(&format!("END\t{}\n", cases.len()));
        save("request.tsv", request.as_bytes())?;
        save("response.tsv", &[])?;
        save("stderr.log", &[])?;
        validate(cases)?;
        if !path.is_absolute() {
            return Err("oracle path must be absolute".into());
        }
        let mut child = Command::new(path)
            .arg("--batch")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .map_err(|e| format!("{}: {e}", path.display()))?;
        let mut input = child.stdin.take().unwrap();
        let writer = thread::spawn(move || input.write_all(request.as_bytes()));
        let output = child.wait_with_output().map_err(|e| e.to_string())?;
        let sent = writer.join().expect("stdin writer");
        save("response.tsv", &output.stdout)?;
        save("stderr.log", &output.stderr)?;
        let parsed = self.parse(&output.stdout, cases);
        if !output.status.success() {
            return Err(format!(
                "oracle {}: {}",
                output.status,
                String::from_utf8_lossy(&output.stderr)
            ));
        }
        sent.map_err(|e| e.to_string())?;
        parsed
    }
    fn parse(&mut self, bytes: &[u8], cases: &[RequestCase]) -> Result<(), String> {
        let mut lines = bytes.split_inclusive(|&b| b == b'\n');
        let mut next = || {
            let line = lines
                .next()
                .and_then(|s| s.strip_suffix(b"\n"))
                .ok_or("truncated response")?;
            std::str::from_utf8(line).map_err(|e| e.to_string())
        };
        if next()? != "EPCSAFT_ORACLE_V1\tRESPONSE\tepcsaft-cpp" {
            return Err("invalid response header".into());
        }
        self.revision = "epcsaft-cpp".into();
        for c in cases {
            let start = self.rows.len();
            let mut keys = HashSet::new();
            loop {
                let line = next()?;
                let count = self.rows.len() - start;
                if line.starts_with("CASE_END\t") {
                    if count == 0
                        || line != format!("CASE_END\t{}\t{count}", c.id)
                        || (!c.op.starts_with("eq.") && count != c.rows.len())
                    {
                        return Err(format!("invalid CASE_END for {}", c.id));
                    }
                    break;
                }
                let fields = line.split('\t').collect::<Vec<_>>();
                let ["ROW", id, name, order, indices, unit, status, bits, cause] =
                    fields.as_slice()
                else {
                    return Err(format!("invalid row for {}", c.id));
                };
                let n = order.parse::<u8>().map_err(|_| "invalid order")?;
                let k = Key {
                    case: (*id).into(),
                    observable: (*name).into(),
                    order: n,
                    indices: (*indices).into(),
                    unit: (*unit).into(),
                };
                // Equilibrium can change the number of states or trials. Preserve
                // both inventories and check their order in the keyed comparison.
                if *id != c.id
                    || !token(name)
                    || !token(unit)
                    || n > 6
                    || *order != n.to_string()
                    || !tuple(n, indices)
                    || !keys.insert(k.clone())
                    || (!c.op.starts_with("eq.")
                        && c.rows.get(count).is_none_or(|e| e.candidate.key != k))
                {
                    return Err(format!("unexpected row for {k:?}"));
                }
                let value = match (*status, *bits, *cause) {
                    ("available", hex, "-")
                        if hex.len() == 16
                            && hex
                                .bytes()
                                .all(|b| b.is_ascii_hexdigit() && !b.is_ascii_uppercase()) =>
                    {
                        let x = f64::from_bits(
                            u64::from_str_radix(hex, 16).map_err(|e| e.to_string())?,
                        );
                        if !x.is_finite() || k.order > 5 {
                            return Err(format!("invalid value for {k:?}"));
                        }
                        Some(x)
                    }
                    ("unavailable", "-", why) if why != "-" && token(why) => None,
                    _ => return Err(format!("invalid status for {k:?}")),
                };
                self.rows.push(Row {
                    key: k,
                    value,
                    cause: (*cause).into(),
                });
            }
        }
        if next()? != format!("END\t{}\t{}", cases.len(), self.rows.len()) || lines.next().is_some()
        {
            return Err("invalid END or trailing data".into());
        }
        Ok(())
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    const FIRST: &str =
        "ROW\tideal_300k_1mol\tpressure\t0\t-\tPa\tavailable\t3ff0000000000000\t-\n";
    fn valid() -> String {
        format!(
            "EPCSAFT_ORACLE_V1\tRESPONSE\tepcsaft-cpp\n{FIRST}CASE_END\tideal_300k_1mol\t1\n{}CASE_END\tideal_325k_2mol\t1\nEND\t2\t2\n",
            FIRST.replace("300k_1", "325k_2")
        )
    }

    #[test]
    fn complete_pressure_manifest() {
        let mut batch = Batch::default();
        batch
            .parse(valid().as_bytes(), &crate::smoke_cases(1.))
            .unwrap();
        assert_eq!(batch.revision, "epcsaft-cpp");
        assert_eq!(
            batch.rows.iter().map(|r| r.value).collect::<Vec<_>>(),
            [Some(1.), Some(1.)]
        );
    }

    #[test]
    fn unavailable_pressure_keeps_the_other_result() {
        let response = valid().replacen(
            "available\t3ff0000000000000\t-",
            "unavailable\t-\tpressure_unavailable",
            1,
        );
        let mut batch = Batch::default();
        assert!(
            batch
                .parse(response.as_bytes(), &crate::smoke_cases(1.))
                .is_ok()
        );
        assert_eq!(batch.rows[0].cause, "pressure_unavailable");
        assert_eq!(batch.rows[1].value, Some(1.));
    }

    #[test]
    fn ordered_multirow_manifest() {
        let mut cases = crate::smoke_cases(1.);
        let mut extra = cases[0].rows[0].clone();
        extra.candidate.key.order = 2;
        extra.candidate.key.indices = "0.2".into();
        cases[0].rows.push(extra.clone());
        validate(&cases).unwrap();
        let second = FIRST.replace("pressure\t0\t-", "pressure\t2\t0.2");
        let response = valid()
            .replace(FIRST, &format!("{FIRST}{second}"))
            .replace("1mol\t1\n", "1mol\t2\n")
            .replace("END\t2\t2", "END\t2\t3");
        let mut batch = Batch::default();
        batch.parse(response.as_bytes(), &cases).unwrap();
        assert_eq!(batch.rows.len(), 3);
        for bad in [
            response.replace(&second, FIRST),
            response.replace("0.2", "2.0"),
            response.replace("END\t2\t3", "END\t2\t2"),
        ] {
            assert!(Batch::default().parse(bad.as_bytes(), &cases).is_err());
        }
        cases[0].rows.push(extra);
        assert!(validate(&cases).is_err());
    }

    #[test]
    fn reject_corrupt_batches() {
        let good = valid();
        for bad in [
            String::new(),
            good.trim_end().into(),
            good.replace(FIRST, ""),
            good.replace(FIRST, &FIRST.repeat(2)),
            good.replace("325k_2", "300k_1"),
            good.replace("325k_2", "foreign"),
            good.replace("Pa", "bar"),
            good.replace("available", "unknown"),
            good.replace("pressure", "entropy"),
            good.replace("V1", "V2"),
            good.replace("CASE_END", "JUNK"),
            good.replace("1mol\t1\n", "1mol\t2\n"),
            good.replace("END\t2\t2", "END\t1\t2"),
            good.replace("END\t2\t2", "END\t2\t3"),
            format!("{good}{FIRST}"),
        ] {
            assert!(
                Batch::default()
                    .parse(bad.as_bytes(), &crate::smoke_cases(1.))
                    .is_err(),
                "{bad}"
            );
        }
        for hex in [
            "1",
            "3FF0000000000000",
            "+000000000000000",
            "7ff8000000000000",
            "7ff0000000000000",
            "fff0000000000000",
        ] {
            assert!(
                Batch::default()
                    .parse(
                        good.replace("3ff0000000000000", hex).as_bytes(),
                        &crate::smoke_cases(1.)
                    )
                    .is_err(),
                "{hex}"
            );
        }
    }
}
