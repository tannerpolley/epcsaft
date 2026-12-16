//! Protocol v1 witnesses for the native scalar and derivative substrate.
use crate::compare::{Comparison, Disposition, Expected, Key, Mode, Row};
use crate::protocol::{RequestCase, encode_f64};
use epcsaft_core::{
    Base, Jet, Scalar, Taylor, WiderFloat as W, numerical_policy as policy, physical_constants::*,
};

fn case(id: String, op: &str, payload: Vec<String>) -> RequestCase {
    RequestCase {
        id,
        op: op.into(),
        payload,
        rows: vec![],
    }
}
fn emit(c: &mut RequestCase, name: &str, mask: usize, unit: &str, value: f64, mode: Mode) {
    let indices = if mask == 0 {
        "-".into()
    } else {
        (0..5)
            .filter(|i| mask & (1 << i) != 0)
            .map(|i| i.to_string())
            .collect::<Vec<_>>()
            .join(".")
    };
    let key = Key {
        case: c.id.clone(),
        observable: name.into(),
        order: mask.count_ones() as u8,
        indices,
        unit: unit.into(),
    };
    c.rows.push(Expected::new(
        Row {
            key,
            value: Some(value),
            cause: "-".into(),
        },
        mode,
    ));
}
fn exact(c: &mut RequestCase, name: &str, x: f64) {
    emit(c, name, 0, "1", x, Mode::ExactBits)
}
fn chunks(c: &mut RequestCase, key: &str, s: &str) {
    exact(c, &format!("{key}_len"), s.len() as f64);
    for (i, bytes) in s.as_bytes().chunks(6).enumerate() {
        let mut word = [0; 8];
        word[2..2 + bytes.len()].copy_from_slice(bytes);
        exact(c, &format!("{key}.{i}"), u64::from_be_bytes(word) as f64);
    }
}
fn catalog() -> RequestCase {
    use policy::*;
    let mut c = case("catalog".into(), "core_policy", vec!["catalog_v1".into()]);
    let index = |name: &str| ENTRIES.iter().position(|p| p.name == name).unwrap();
    for (i, p) in ENTRIES.iter().enumerate() {
        let k = format!("p.{i}.{}.", p.name);
        for (field, value) in [
            ("value", p.value),
            ("category", p.category as u8 as f64),
            ("factor", p.factor),
            ("upstream", p.upstream.map_or(0, |s| index(s) + 1) as f64),
        ] {
            exact(&mut c, &format!("{k}{field}"), value);
        }
        chunks(&mut c, &format!("{k}source"), p.source);
    }
    exact(
        &mut c,
        "dense_dimension",
        EQUILIBRIUM_DENSE_KKT_MAX_DIMENSION as f64,
    );
    for (i, p) in SOLVER_POLICIES.iter().enumerate() {
        exact(&mut c, &format!("solver.{i}.index"), index(p.name) as f64);
        chunks(&mut c, &format!("solver.{i}.unit"), SOLVER_UNITS[i]);
    }
    c
}
fn constants() -> RequestCase {
    let mut c = case("constants".into(), "core_constants", vec!["si_v1".into()]);
    for (name, value, unit) in [
        ("ELEMENTARY_CHARGE_C", ELEMENTARY_CHARGE_C, "C"),
        (
            "VACUUM_PERMITTIVITY_F_PER_M",
            VACUUM_PERMITTIVITY_F_PER_M,
            "F_per_m",
        ),
        (
            "BOLTZMANN_J_PER_K",
            PARTICLE_THERMAL_ENERGY_J_PER_K,
            "J_per_K",
        ),
        ("AVOGADRO_PER_MOL", PARTICLES_PER_MOL, "per_mol"),
        ("FARADAY_C_PER_MOL", MOLAR_CHARGE_C_PER_MOL, "C_per_mol"),
        (
            "GAS_CONSTANT_J_PER_MOL_K",
            GAS_CONSTANT_J_PER_MOL_K,
            "J_per_mol_K",
        ),
        ("SPEED_OF_LIGHT_M_PER_S", SPEED_OF_LIGHT_M_PER_S, "m_per_s"),
        ("PI", PI, "1"),
        ("ANGSTROM_M", ANGSTROM_M, "m_per_A"),
        ("DEBYE_C_M", DIPOLE_UNIT_C_M, "C_m_per_D"),
        (
            "DEBYE_SQUARED_J_ANGSTROM3",
            DIPOLE_UNIT_SQUARED_J_ANGSTROM3,
            "J_A3_per_D2",
        ),
        (
            "NUMBER_DENSITY_PER_ANGSTROM3",
            NUMBER_DENSITY_PER_ANGSTROM3,
            "Aneg3_per_mol_mneg3",
        ),
    ] {
        emit(&mut c, name, 0, unit, value, Mode::ExactBits);
    }
    c
}
fn function<S: Scalar>(name: &str, x: S) -> S {
    match name {
        "sqrt" => x.sqrt(),
        "exp" => x.exp(),
        "expm1" => x.expm1(),
        "log" => x.log(),
        "log1p" => x.log1p(),
        "reciprocal" => x.recip(),
        "pow" => x.pow(S::from_f64(1.5)),
        "sin" => x.sin(),
        "cos" => x.cos(),
        "sinh" => x.sinh(),
        "cosh" => x.cosh(),
        "polynomial" => x * x * x * x * x - S::from_f64(3.) * x * x + S::ONE,
        _ => unreachable!(),
    }
}
const FUNCTIONS: [&str; 12] = [
    "sqrt",
    "exp",
    "expm1",
    "log",
    "log1p",
    "reciprocal",
    "pow",
    "sin",
    "cos",
    "sinh",
    "cosh",
    "polynomial",
];
fn derivatives<B: Base, const N: usize, const K: usize>(
    cases: &mut Vec<RequestCase>,
    base: &str,
    project: fn(B) -> f64,
) {
    let d = K - 1;
    let tiny = 2f64.powi(-40);
    for (path, coeff) in [
        ("affine", [2., -1., 0., 0., 0., 0.]),
        ("curved", [2., 1., -1., 1., 0., 1.]),
        ("plus", [tiny, -1., 0., 0., 0., 0.]),
        ("minus", [-tiny, -1., 0., 0., 0., 0.]),
    ] {
        let factorial = [1., 1., 2., 6., 24., 120.];
        let t = Taylor::<B, K>::from_coefficients(core::array::from_fn(|i| B::from_f64(coeff[i])));
        let jet = Jet::<B, N>::from_lanes(core::array::from_fn(|mask| {
            let i = mask.count_ones() as usize;
            B::from_f64(coeff[i] * factorial[i])
        }));
        for name in FUNCTIONS {
            if (path == "curved" && matches!(name, "sin" | "cos" | "sinh" | "cosh"))
                || (matches!(path, "plus" | "minus") && !matches!(name, "log1p" | "expm1"))
            {
                continue;
            }
            let mut payload = vec![base.into(), name.into(), d.to_string()];
            payload.extend(coeff[..K].iter().copied().map(encode_f64));
            if name == "pow" {
                payload.push(encode_f64(1.5));
            }
            let series = function(name, t);
            let lanes = function(name, jet);
            for kind in ["taylor", "jet"] {
                let mut c = case(
                    format!("{base}.{kind}.{path}.{name}.{d}"),
                    "core_series",
                    payload.clone(),
                );
                for i in 0..K {
                    let mask = (1 << i) - 1;
                    let y = if kind == "jet" {
                        lanes.lanes()[mask]
                    } else {
                        series.derivative(i)
                    };
                    let mode = if matches!(name, "polynomial" | "reciprocal") {
                        Mode::ExactBits
                    } else {
                        Mode::Relative1e12
                    };
                    emit(&mut c, name, mask, "1", project(y), mode);
                }
                cases.push(c);
            }
        }
    }
    for (shape, powers) in [
        ("distinct", &[1; 5][..d]),
        ("repeat", &[5][..]),
        ("mixed", &[3, 2][..]),
    ] {
        let m = powers.len();
        for dense in [false, true] {
            let mut payload = vec![base.into(), d.to_string(), m.to_string()];
            payload.extend(powers.iter().map(ToString::to_string));
            let centers = [1., -2., 1., -2., 1.];
            payload.extend(centers[..m].iter().copied().map(encode_f64));
            let mut seeds = [[B::ZERO; 5]; 5];
            for j in 0..d {
                for (i, row) in seeds[..m].iter_mut().enumerate() {
                    let v = if dense {
                        ((i + 2 * j) % 3) as f64 - 1.
                    } else {
                        f64::from(j % m == i)
                    };
                    row[j] = B::from_f64(v);
                    payload.push(encode_f64(v));
                }
            }
            let mut product = Jet::<B, N>::ONE;
            for (i, &power) in powers.iter().enumerate() {
                let x = Jet::seed(B::from_f64(centers[i]), &seeds[i][..d]);
                for _ in 0..power {
                    product *= x;
                }
            }
            let mut c = case(
                format!("{base}.{shape}.{d}.dense{dense}"),
                "core_mixed",
                payload,
            );
            for (mask, &v) in product.lanes().iter().enumerate() {
                emit(&mut c, "monomial", mask, "1", project(v), Mode::ExactBits);
            }
            cases.push(c);
        }
    }
}
fn fields(x: W) -> [f64; 4] {
    let (sign, e, m) = x.parts();
    [
        f64::from(sign),
        e as f64,
        (m >> 32) as f64,
        (m as u32) as f64,
    ]
}
fn wide_cases(cases: &mut Vec<RequestCase>) {
    let one = W::ONE;
    let zero = W::ZERO;
    let two = one + one;
    let near = one + W::EPSILON;
    let max = W::from_parts(false, 16383, u64::MAX).unwrap();
    let half = one.scalbn(-1);
    let mut add = |name: &str, args: &[W], result: Result<W, epcsaft_core::Failure>| {
        let mut payload = vec![name.into()];
        payload.extend(args.iter().copied().flat_map(fields).map(encode_f64));
        let (value, cause) = match result {
            Err(epcsaft_core::Failure::Arithmetic(
                "product residual outside wider scalar range",
            )) => (zero, "residual_range"),
            Err(e) => panic!("{e:?}"),
            Ok(x) if x.is_nan() => (zero, "domain"),
            Ok(x) if x.is_infinite() => (
                zero,
                if x.is_sign_negative() {
                    "negative_infinity"
                } else {
                    "positive_infinity"
                },
            ),
            Ok(x) => (x, "-"),
        };
        for op in ["core_wide", "core_wide_ref"] {
            let mut c = case(format!("{op}.{name}.{}", cases.len()), op, payload.clone());
            for (suffix, v) in ["sign", "exp", "hi", "lo"].into_iter().zip(fields(value)) {
                exact(&mut c, &format!("{name}.{suffix}"), v);
                if cause != "-" {
                    let r = &mut c.rows.last_mut().unwrap().candidate;
                    r.value = None;
                    r.cause = cause.into();
                }
            }
            cases.push(c);
        }
    };
    add("add", &[one, W::EPSILON], Ok(one + W::EPSILON));
    add("sub", &[near, one], Ok(near - one));
    add("mul", &[near, near], Ok(near * near));
    add("div", &[one, one + two], Ok(one / (one + two)));
    add("sqrt", &[two], Ok(two.sqrt()));
    add(
        "mul",
        &[one.scalbn(600); 2],
        Ok(one.scalbn(600) * one.scalbn(600)),
    );
    for (x, y, z) in [
        (near, one - W::EPSILON, one),
        (max, two, max),
        (max, two, zero),
        (one.scalbn(-16382), W::EPSILON, zero),
    ] {
        add("residual", &[x, y, z], x.mul_sub_residual(y, z));
    }
    for name in [
        "exp", "expm1", "log", "log1p", "pow", "sin", "cos", "sinh", "cosh",
    ] {
        let args = [near, one + half];
        add(
            name,
            &args[..if name == "pow" { 2 } else { 1 }],
            Ok(function(name, near)),
        );
    }
    add("sqrt", &[-one], Ok((-one).sqrt()));
    add("div", &[one, zero], Ok(one / zero));
    add("div", &[-one, zero], Ok(-one / zero));
}

fn decode(rows: &[Comparison], reference: bool) -> Option<W> {
    let mut words = [0.; 4];
    for (v, row) in words.iter_mut().zip(rows) {
        *v = if reference {
            row.reference.as_ref()?
        } else {
            &row.candidate
        }
        .value?;
    }
    let [sign, e, hi, lo] = words;
    let x = W::from_parts(sign == 1., e as i32, ((hi as u64) << 32) | (lo as u64)).ok()?;
    (fields(x).map(f64::to_bits) == words.map(f64::to_bits)).then_some(x)
}

// Keep the four original words in the report. Only a complete, canonical
// elementary result may use a relative comparison, in units of the full value.
pub(crate) fn compare_wide(cases: &[RequestCase], rows: &mut [Comparison]) {
    let mut offset = 0;
    for c in cases {
        let group = &mut rows[offset..offset + c.rows.len()];
        offset += c.rows.len();
        if !matches!(c.op.as_str(), "core_wide" | "core_wide_ref") || group.len() != 4 {
            continue;
        }
        let elementary = matches!(
            c.payload.first().map_or("", String::as_str),
            "exp" | "expm1" | "log" | "log1p" | "pow" | "sin" | "cos" | "sinh" | "cosh"
        );
        if elementary
            && c.op == "core_wide_ref"
            && group.iter().all(|r| {
                r.reference.as_ref().is_some_and(|a| {
                    a.key == r.candidate.key
                        && r.candidate.value.is_some()
                        && a.value.is_none()
                        && a.cause == "reference_backend_absent"
                })
            })
        {
            for r in group {
                r.disposition = Disposition::MatchedRefusal;
                r.cause = "reference_backend_absent";
            }
            continue;
        }
        if group.iter().any(|r| r.cause == "metadata_mismatch") {
            continue;
        }
        let (Some(a), Some(b)) = (decode(group, true), decode(group, false)) else {
            continue;
        };
        if a.parts() == b.parts() {
            continue;
        }
        if !elementary {
            // The exact word comparison already identifies each differing field.
            continue;
        }
        let scale = if a.abs() > b.abs() { a.abs() } else { b.abs() };
        let diff = (a - b).abs();
        let limit = W::from_f64(1e-12) * scale;
        for r in group {
            r.scale = scale.checked_f64().ok();
            r.difference = diff.checked_f64().ok();
            r.limit = limit.checked_f64().ok();
            (r.disposition, r.cause) = if diff <= limit {
                (Disposition::Pass, "wide_relative")
            } else {
                (Disposition::Fail, "outside_limit")
            };
        }
    }
}
pub fn cases() -> Vec<RequestCase> {
    let mut cases = vec![catalog(), constants()];
    wide_cases(&mut cases);
    fn widths<B: Base>(cases: &mut Vec<RequestCase>, base: &str, project: fn(B) -> f64) {
        derivatives::<B, 2, 2>(cases, base, project);
        derivatives::<B, 4, 3>(cases, base, project);
        derivatives::<B, 8, 4>(cases, base, project);
        derivatives::<B, 16, 5>(cases, base, project);
        derivatives::<B, 32, 6>(cases, base, project);
    }
    widths(&mut cases, "f64", |x| x);
    widths(&mut cases, "wide", |x: W| x.checked_f64().unwrap());
    cases
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compare::compare;

    fn rejected(c: &RequestCase, mutate: impl FnOnce(&mut [Row])) {
        let mut reference = c
            .rows
            .iter()
            .map(|e| e.candidate.clone())
            .collect::<Vec<_>>();
        mutate(&mut reference);
        let mut rows = reference
            .into_iter()
            .zip(&c.rows)
            .map(|(a, b)| compare(Some(a), b.candidate.clone(), b.mode, None, None))
            .collect::<Vec<_>>();
        compare_wide(std::slice::from_ref(c), &mut rows);
        assert!(rows.iter().any(|r| r.disposition == Disposition::Fail));
    }

    #[test]
    fn policy_order_and_source_are_observable() {
        let c = catalog();
        rejected(&c, |rows| {
            let second = rows
                .iter()
                .position(|r| r.key.observable.starts_with("p.1."))
                .unwrap();
            rows.swap(0, second);
        });
        rejected(&c, |rows| {
            let source = rows
                .iter_mut()
                .find(|r| r.key.observable.ends_with(".source.0"))
                .unwrap();
            *source.value.as_mut().unwrap() += 1.;
        });
    }

    #[test]
    fn low_mantissa_bit_is_significant_for_arithmetic() {
        let mut cases = vec![];
        wide_cases(&mut cases);
        let add = cases
            .iter()
            .find(|c| c.op == "core_wide" && c.payload[0] == "add")
            .unwrap();
        rejected(add, |rows| {
            let lo = rows[3].value.as_mut().unwrap();
            *lo = ((*lo as u32) ^ 1) as f64;
        });
    }
    #[test]
    fn elementary_comparison_rejects_large_changes_and_noncanonical_words() {
        let mut cases = vec![];
        wide_cases(&mut cases);
        let exp = cases
            .iter()
            .find(|c| c.op == "core_wide" && c.payload[0] == "exp")
            .unwrap();
        rejected(exp, |rows| *rows[1].value.as_mut().unwrap() += 1.);
        rejected(exp, |rows| *rows[3].value.as_mut().unwrap() += 0.5);
    }

    #[test]
    fn mixed_labels_are_ordered() {
        let mut cases = vec![];
        derivatives::<f64, 4, 3>(&mut cases, "f64", |x| x);
        let mixed = cases.iter().find(|c| c.op == "core_mixed").unwrap();
        rejected(mixed, |rows| rows[3].key.indices = "1.0".into());
    }
}
