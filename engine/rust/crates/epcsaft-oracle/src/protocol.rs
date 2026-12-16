use crate::{CASES, MOLAR_MASS, compare::Row};
use std::{
    io::{self, Read, Write},
    path::Path,
    process::{Command, Stdio},
    thread,
};

#[derive(Default)]
pub struct Batch {
    pub revision: String,
    pub rows: [Option<Row>; CASES.len()],
}

fn request(mut input: impl Write) -> io::Result<()> {
    writeln!(input, "EPCSAFT_ORACLE_V1\tREQUEST")?;
    for case in &CASES {
        writeln!(
            input,
            "CASE\t{}\tideal_state_pressure\t{:016x}\t{:016x}\t{:016x}",
            case.id,
            case.temperature.to_bits(),
            case.density.to_bits(),
            MOLAR_MASS.to_bits()
        )?;
    }
    writeln!(input, "END\t{}", CASES.len())
}

fn drain(mut pipe: impl Read) -> io::Result<Vec<u8>> {
    let mut bytes = Vec::new();
    pipe.read_to_end(&mut bytes)?;
    Ok(bytes)
}

impl Batch {
    pub fn run(&mut self, path: &Path) -> Result<(), String> {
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
        let stdout = child.stdout.take().unwrap();
        let stderr = child.stderr.take().unwrap();
        let output = thread::spawn(move || drain(stdout));
        let diagnostics = thread::spawn(move || drain(stderr));
        let sent = request(child.stdin.take().unwrap());
        let status = child.wait();
        let bytes = output.join().expect("stdout reader");
        let errors = diagnostics.join().expect("stderr reader");
        let parsed = self.parse(&bytes.map_err(|e| e.to_string())?);
        let errors = errors.map_err(|e| e.to_string())?;
        let status = status.map_err(|e| e.to_string())?;
        if !status.success() {
            return Err(format!(
                "oracle {status}: {}",
                String::from_utf8_lossy(&errors)
            ));
        }
        sent.map_err(|e| e.to_string())?;
        parsed
    }

    fn parse(&mut self, bytes: &[u8]) -> Result<(), String> {
        let mut lines = bytes.split_inclusive(|&b| b == b'\n');
        let mut next = || {
            let line = lines
                .next()
                .and_then(|s| s.strip_suffix(b"\n"))
                .ok_or("truncated response")?;
            std::str::from_utf8(line).map_err(|e| e.to_string())
        };
        let rev = next()?
            .strip_prefix("EPCSAFT_ORACLE_V1\tRESPONSE\t")
            .ok_or("invalid response header")?;
        if rev.is_empty()
            || !rev
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || b"._:-".contains(&b))
        {
            return Err("invalid revision".into());
        }
        self.revision = rev.into();
        // v1 emits one pressure in request order. Match the entire manifest,
        // including each terminator, before accepting the batch.
        let mut availability = Ok(());
        for (case, slot) in CASES.iter().zip(&mut self.rows) {
            let fields = next()?.split('\t').collect::<Vec<_>>();
            let key = case.key();
            let ["ROW", id, observable, "0", "-", unit, status, value, cause] = fields.as_slice()
            else {
                return Err(format!("malformed or missing row for {}", case.id));
            };
            if (*id, *observable, *unit) != (key.case, key.observable, key.unit) {
                return Err(format!("unexpected row for {}", case.id));
            }
            let row = match (*status, *value, *cause) {
                ("available", hex, "-")
                    if hex.len() == 16
                        && hex
                            .bytes()
                            .all(|b| b.is_ascii_hexdigit() && !b.is_ascii_uppercase()) =>
                {
                    let value =
                        f64::from_bits(u64::from_str_radix(hex, 16).map_err(|e| e.to_string())?);
                    if !value.is_finite() {
                        return Err(format!("nonfinite pressure for {id}"));
                    }
                    Row {
                        key,
                        value: Some(value),
                        cause: "-",
                    }
                }
                ("unavailable", "-", reason @ ("nonfinite_pressure" | "pressure_unavailable")) => {
                    let cause = if reason == "nonfinite_pressure" {
                        "nonfinite_pressure"
                    } else {
                        "pressure_unavailable"
                    };
                    availability = Err(format!("{id}: {cause}"));
                    Row {
                        key,
                        value: None,
                        cause,
                    }
                }
                _ => return Err(format!("invalid pressure payload for {id}")),
            };
            *slot = Some(row);
            if next()? != format!("CASE_END\t{id}\t1") {
                return Err(format!("invalid CASE_END for {id}"));
            }
        }
        if next()? != format!("END\t{0}\t{0}", CASES.len()) || lines.next().is_some() {
            return Err("invalid END or trailing data".into());
        }
        availability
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
        batch.parse(valid().as_bytes()).unwrap();
        assert_eq!(batch.revision, "epcsaft-cpp");
        assert_eq!(batch.rows.map(|r| r.unwrap().value), [Some(1.), Some(1.)]);
    }

    #[test]
    fn unavailable_pressure_keeps_the_other_result() {
        let response = valid().replacen(
            "available\t3ff0000000000000\t-",
            "unavailable\t-\tpressure_unavailable",
            1,
        );
        let mut batch = Batch::default();
        assert!(batch.parse(response.as_bytes()).is_err());
        assert_eq!(batch.rows[0].unwrap().cause, "pressure_unavailable");
        assert_eq!(batch.rows[1].unwrap().value, Some(1.));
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
            assert!(Batch::default().parse(bad.as_bytes()).is_err(), "{bad}");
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
                    .parse(good.replace("3ff0000000000000", hex).as_bytes())
                    .is_err(),
                "{hex}"
            );
        }
    }
}
