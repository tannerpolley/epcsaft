//! Test-only reader for the two versioned electrolyte packets. They use only
//! objects, arrays, unescaped strings and decimal numbers.
use epcsaft_props::surface::{ParameterDocument, ParameterEntry};
use std::{collections::BTreeMap, fs, io::ErrorKind, path::Path};

enum Json<'a> {
    Object(BTreeMap<&'a str, Self>),
    Array(Vec<Self>),
    Text(&'a str),
    Number(f64),
}

fn take(input: &mut &str, token: char) -> bool {
    *input = input.trim_start_matches([' ', '\n', '\t', '\r']);
    if let Some(rest) = input.strip_prefix(token) {
        *input = rest;
        true
    } else {
        false
    }
}

fn string<'a>(input: &mut &'a str) -> &'a str {
    assert!(take(input, '"'));
    let (s, rest) = input.split_once('"').unwrap();
    assert!(!s.contains('\\') && !s.bytes().any(|c| c < 32));
    *input = rest;
    s
}

fn parse<'a>(input: &mut &'a str) -> Json<'a> {
    if take(input, '{') {
        let mut fields = BTreeMap::new();
        if !take(input, '}') {
            loop {
                let key = string(input);
                assert!(take(input, ':'));
                assert!(fields.insert(key, parse(input)).is_none());
                if take(input, '}') {
                    break;
                }
                assert!(take(input, ','));
            }
        }
        Json::Object(fields)
    } else if take(input, '[') {
        let mut items = vec![];
        if !take(input, ']') {
            loop {
                items.push(parse(input));
                if take(input, ']') {
                    break;
                }
                assert!(take(input, ','));
            }
        }
        Json::Array(items)
    } else if input.starts_with('"') {
        Json::Text(string(input))
    } else {
        let n = input
            .find(|c: char| !matches!(c, '0'..='9' | '-' | '.'))
            .unwrap_or(input.len());
        let (token, rest) = input.split_at(n);
        let digits = token.trim_start_matches('-');
        assert!(digits.starts_with(|c: char| c.is_ascii_digit()) && !digits.ends_with('.'));
        assert!(!digits.starts_with('0') || digits == "0" || digits.starts_with("0."));
        let value: f64 = token.parse().unwrap();
        assert!(value.is_finite());
        *input = rest;
        Json::Number(value)
    }
}

impl Json<'_> {
    fn fields(&self) -> &BTreeMap<&str, Self> {
        let Self::Object(v) = self else {
            panic!("expected object")
        };
        v
    }
    fn at(&self, key: &str) -> &Self {
        &self.fields()[key]
    }
    fn text(&self, key: &str) -> &str {
        let Self::Text(v) = self.at(key) else {
            panic!("expected string for {key}")
        };
        v
    }
    fn number(&self, key: &str) -> f64 {
        let Self::Number(v) = self.at(key) else {
            panic!("expected number for {key}")
        };
        *v
    }
    fn list(&self, key: &str) -> &[Self] {
        let Self::Array(v) = self.at(key) else {
            panic!("expected array for {key}")
        };
        v
    }
    fn entry(&self, field: &str, index: &[usize]) -> ParameterEntry {
        let value = self.at("value");
        ParameterEntry {
            identity: self.text("identity").into(),
            field: field.into(),
            index: index.into(),
            magnitude: value.number("magnitude"),
            unit: value.text("unit").into(),
        }
    }
}

pub fn load<const N: usize>(
    packet: &str,
    version: u32,
    ids: [&str; N],
) -> Option<ParameterDocument> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .nth(4)
        .unwrap();
    let path = root
        .join("data/packets")
        .join(packet)
        .join("parameters/parameters.json");
    let raw = match fs::read_to_string(&path) {
        Ok(raw) => raw,
        Err(e) if e.kind() == ErrorKind::NotFound && !root.join(".git").try_exists().unwrap() => {
            eprintln!("Skipping electrolyte test in exported archive without {packet}");
            return None;
        }
        Err(e) => panic!("{}: {e}", path.display()),
    };
    let mut input = raw.as_str();
    let p = parse(&mut input);
    assert!(input.trim_matches([' ', '\n', '\t', '\r']).is_empty());
    assert_eq!(p.text("schema"), "epcsaft.parameters");
    assert_eq!(p.number("schema_version"), 1.);
    assert_eq!(p.number("document_version"), f64::from(version));
    assert_eq!(p.text("document_id"), packet.split_once('/').unwrap().0);
    let component = |id: &str| ids.iter().position(|&name| name == id);
    let family = |kind: &str| {
        p.list("model_families")
            .iter()
            .find(|f| f.text("kind") == kind)
            .unwrap()
    };
    let electrolyte = family("electrolyte");
    let mut d = ParameterDocument {
        component_ids: ids.map(String::from).to_vec(),
        base_choice: family("base").text("choice").into(),
        association_choice: family("association").text("choice").into(),
        electrolyte_choice: electrolyte.text("choice").into(),
        ionic_dispersion_choice: electrolyte.text("ionic_dispersion").into(),
        permittivity_choice: family("permittivity").text("choice").into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    let entries = &mut d.entries;
    for (i, id) in ids.iter().enumerate() {
        let c = p
            .list("components")
            .iter()
            .find(|c| c.text("component_id") == *id)
            .unwrap();
        let fixed = c.at("fixed");
        for field in ["molar_mass", "charge_number"] {
            if let Some(q) = fixed.fields().get(field) {
                let value = q.at("value");
                entries.push(ParameterEntry {
                    identity: format!("component/{id}/{field}"),
                    field: field.into(),
                    index: vec![i],
                    magnitude: value.number("magnitude"),
                    unit: value.text("unit").into(),
                });
            }
        }
        for q in c.list("coefficients") {
            let field = match q.text("family") {
                "segment_diameter" => "sigma_constant",
                other => other,
            };
            entries.push(q.entry(field, &[i]));
        }
    }
    for c in p.list("correlations") {
        let i = component(c.text("component_id")).unwrap();
        let field = match c.text("family") {
            "segment_diameter" => "sigma_constant",
            "relative_permittivity" => "relative_permittivity",
            other => panic!("unexpected correlation {other}"),
        };
        entries.push(c.at("constant").entry(field, &[i]));
        if c.text("form") == "constant-plus-sum-of-exponentials" {
            for (j, t) in c.list("terms").iter().enumerate() {
                entries.push(t.at("amplitude").entry("sigma_term_amplitude", &[j, i]));
                entries.push(
                    t.at("exponent_coefficient")
                        .entry("sigma_term_exponent", &[j, i]),
                );
            }
        } else {
            assert_eq!(c.text("form"), "constant");
        }
    }
    for pair in p.list("pairs") {
        if let (Some(a), Some(b)) = (
            component(pair.text("component_id_a")),
            component(pair.text("component_id_b")),
        ) {
            for q in pair.list("coefficients") {
                entries.push(q.entry(q.text("family"), &[a, b]));
            }
        }
    }
    if d.electrolyte_choice == "born" {
        for name in ["c_shell", "c_dielectric"] {
            entries.push(ParameterEntry {
                identity: format!("model/electrolyte/{name}"),
                field: format!("born_{name}"),
                index: vec![],
                magnitude: electrolyte.number(name),
                unit: "dimensionless".into(),
            });
        }
    }
    for q in p.list("model_coefficients") {
        let field = match q.text("family") {
            "ion_fraction_suppression_coefficient" => "ion_suppression_coefficient",
            other => other,
        };
        entries.push(q.entry(field, &[]));
    }
    let topology = p.at("topology");
    let site_id = |s: &Json| format!("{}/{}", s.text("component_id"), s.text("site_id"));
    for s in topology.list("sites") {
        d.site_ids.push(site_id(s));
        d.site_component.push(
            component(s.text("component_id"))
                .unwrap()
                .try_into()
                .unwrap(),
        );
        assert_eq!(s.number("multiplicity"), 1.);
        d.site_multiplicity.push(1);
    }
    for edge in topology.list("edges") {
        let mut index = ["endpoint_a", "endpoint_b"]
            .map(|key| {
                let id = site_id(edge.at(key));
                d.site_ids.iter().position(|s| *s == id).unwrap()
            })
            .to_vec();
        let source = edge.at("source");
        if source.text("kind") == "explicit" {
            entries.push(
                edge.at("energy_over_k")
                    .entry("association_energy_over_k", &index),
            );
            entries.push(edge.at("volume").entry("association_volume", &index));
        } else {
            assert_eq!(source.text("kind"), "combining-rule");
            assert_eq!(source.text("rule_id"), "wolbach-sandler");
            // Each pure component has adjacent donor and acceptor sites.
            for i in [index[0], index[1]] {
                index.extend([i & !1, i | 1]);
            }
            entries.push(ParameterEntry {
                identity: source.text("rule_id").into(),
                field: "association_combining_rule".into(),
                index,
                magnitude: 0.,
                unit: "dimensionless".into(),
            });
        }
    }
    Some(d)
}
