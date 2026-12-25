//! Solver-free ASL wire schema shared by the bindings and the callbacks.
//! Field order and limits follow native/bindings/equilibrium_record.hpp.

use super::COMPOSITION_SUM_TOLERANCE;

const ATOM_LIMIT: usize = 4096;
const BYTE_LIMIT: usize = 4 * 1024 * 1024;
const VECTOR_LIMIT: usize = 64;
const PARAMETER_LIMIT: usize = 4096;
const FAMILY_COUNT: usize = crate::ParameterFamily::ALL.len();
const EXTENDED: &str = "epcsaft.asl.property.v6";
const PROPERTY: &str = "epcsaft.asl.property.v5";
const IONIC: &str = "epcsaft.asl.ionic_reference.v1";
const INVALID_NUMBER: &str = "invalid record number";
const MALFORMED: &str = "malformed netstring";
type Result<T> = std::result::Result<T, &'static str>;

/// Canonical binary64 spelling. Panics on nonfinite input. The record writer
/// uses the fallible version so invalid declarations return an error.
pub fn canonical_hexfloat(value: f64) -> String {
    try_canonical_hexfloat(value).expect("nonfinite ASL record value")
}

pub fn try_canonical_hexfloat(value: f64) -> Result<String> {
    if !value.is_finite() {
        return Err("nonfinite ASL record value");
    }
    let bits = value.to_bits();
    let sign = if value.is_sign_negative() { "-" } else { "" };
    let biased = ((bits >> 52) & 0x7ff) as i32;
    let fraction = bits & ((1 << 52) - 1);
    if biased == 0 && fraction == 0 {
        return Ok(format!("{sign}0x0p+0"));
    }
    let whole = u8::from(biased != 0);
    let exponent = biased.max(1) - 1023;
    let digits = format!("{fraction:013x}");
    let dot = if fraction == 0 { "" } else { "." };
    Ok(format!(
        "{sign}0x{whole}{dot}{}p{exponent:+}",
        digits.trim_end_matches('0')
    ))
}

/// Read the hexadecimal significand as bits, including exact subnormals.
/// Keep a guard nibble and sticky bit for longer, noncanonical inputs.
pub fn parse_hexfloat(text: &str) -> Result<f64> {
    if text.len() > ATOM_LIMIT {
        return Err(INVALID_NUMBER);
    }
    let sign = u64::from(text.starts_with('-')) << 63;
    let magnitude = text.strip_prefix(['+', '-']).unwrap_or(text);
    let hex = magnitude
        .strip_prefix("0x")
        .or_else(|| magnitude.strip_prefix("0X"))
        .ok_or(INVALID_NUMBER)?;
    let (mantissa, exponent) = hex.split_once(['p', 'P']).unwrap_or((hex, "0"));
    let digits = exponent.strip_prefix(['+', '-']).unwrap_or(exponent);
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return Err(INVALID_NUMBER);
    }
    let (whole, fraction) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    if whole.is_empty() && fraction.is_empty() {
        return Err(INVALID_NUMBER);
    }
    let mut scale = -4 * fraction.len() as i64;
    let mut significand = 0u64;
    let mut sticky = false;
    for c in whole.chars().chain(fraction.chars()) {
        let digit = u64::from(c.to_digit(16).ok_or(INVALID_NUMBER)?);
        if significand >> 60 == 0 {
            significand = (significand << 4) | digit;
        } else {
            sticky |= digit != 0;
            scale += 4;
        }
    }
    if significand == 0 {
        return Ok(f64::from_bits(sign));
    }
    scale += i64::from(exponent.parse::<i32>().map_err(|_| INVALID_NUMBER)?);
    let top = 63 - i64::from(significand.leading_zeros());
    let exponent = scale + top;
    if !(-1074..=1023).contains(&exponent) {
        return Err(INVALID_NUMBER);
    }
    if exponent < -1022 {
        // strtod signals ERANGE for inexact underflow.
        let shift = scale + 1074;
        if sticky || shift + i64::from(significand.trailing_zeros()) < 0 {
            return Err(INVALID_NUMBER);
        }
        let bits = if shift >= 0 {
            significand << shift
        } else {
            significand >> -shift
        };
        return Ok(f64::from_bits(sign | bits));
    }
    let rounded = if top <= 52 {
        significand << (52 - top)
    } else {
        let shift = top - 52;
        let kept = significand >> shift;
        let guard = 1 << (shift - 1);
        let lost = significand & (2 * guard - 1);
        kept + u64::from(lost > guard || (lost == guard && (sticky || kept & 1 != 0)))
    };
    // The leading bit supplies one exponent unit, including a carry on rounding.
    let bits = (((exponent + 1022) as u64) << 52) + rounded;
    let value = f64::from_bits(sign | bits);
    value.is_finite().then_some(value).ok_or(INVALID_NUMBER)
}

fn record_number(text: &str) -> Result<f64> {
    let unsigned = text.strip_prefix(['+', '-']).unwrap_or(text);
    if unsigned.starts_with("0x") || unsigned.starts_with("0X") {
        return parse_hexfloat(text);
    }
    // Like the C++ reader, accept finite decimal inputs as well.
    let value = text.parse::<f64>().map_err(|_| INVALID_NUMBER)?;
    let mantissa = unsigned.split(['e', 'E']).next().unwrap_or_default();
    if !value.is_finite() || (value == 0.0 && mantissa.bytes().any(|b| matches!(b, b'1'..=b'9'))) {
        return Err(INVALID_NUMBER);
    }
    if value.is_subnormal() {
        // strtod accepts exact subnormals and rejects inexact underflow.
        // The parse already fixes the decade. Compare the significant digits
        // against the exact decimal expansion (binary64 quantum 2^-1074).
        let exact = format!("{:.1074}", value.abs());
        if mantissa.replace('.', "").trim_matches('0') != exact[2..].trim_matches('0') {
            return Err(INVALID_NUMBER);
        }
    }
    Ok(value)
}

fn put(output: &mut String, atom: &str) -> Result<()> {
    if atom.len() > ATOM_LIMIT || atom.contains('\0') {
        return Err("invalid ASL record atom");
    }
    let size = atom.len().to_string();
    if output.len() + size.len() + atom.len() + 2 > BYTE_LIMIT {
        return Err("ASL record exceeds 4 MiB");
    }
    output.push_str(&size);
    output.push(':');
    output.push_str(atom);
    output.push(',');
    Ok(())
}

fn take<'a>(input: &mut &'a str) -> Result<&'a str> {
    let (size, rest) = input.split_once(':').ok_or("missing netstring length")?;
    if size.len() > 4
        || (size.len() > 1 && size.starts_with('0'))
        || !size.bytes().all(|b| b.is_ascii_digit())
    {
        return Err(MALFORMED);
    }
    let n = size.parse::<usize>().map_err(|_| MALFORMED)?;
    if n > ATOM_LIMIT || rest.as_bytes().get(n) != Some(&b',') {
        return Err(MALFORMED);
    }
    let (atom, tail) = rest.split_at(n);
    if atom.contains('\0') {
        return Err(MALFORMED);
    }
    *input = &tail[1..];
    Ok(atom)
}

// Both directions traverse the same schema. Encoding consumes the snapshot,
// avoiding an unbounded clone before checking declared lengths.
enum Archive<'a> {
    Read(&'a str),
    Write(String),
}

impl Archive<'_> {
    fn tag(&mut self, name: &'static str) -> Result<()> {
        match self {
            Self::Write(out) => put(out, name),
            Self::Read(input) => {
                if take(input)? != name {
                    return Err("unexpected record field");
                }
                Ok(())
            }
        }
    }

    fn present(&mut self, name: &'static str, emit: bool) -> Result<bool> {
        match self {
            Self::Write(out) => {
                if emit {
                    put(out, name)?;
                }
                Ok(emit)
            }
            Self::Read(input) => {
                let mut tail = *input;
                if take(&mut tail)? != name {
                    return Ok(false);
                }
                *input = tail;
                Ok(true)
            }
        }
    }

    fn text(&mut self, value: &mut String) -> Result<()> {
        match self {
            Self::Write(out) => put(out, value),
            Self::Read(input) => {
                *value = take(input)?.into();
                Ok(())
            }
        }
    }

    fn number(&mut self, value: &mut f64) -> Result<()> {
        match self {
            Self::Write(out) => put(out, &try_canonical_hexfloat(*value)?),
            Self::Read(input) => {
                *value = record_number(take(input)?)?;
                Ok(())
            }
        }
    }

    fn whole(&mut self, value: &mut usize, maximum: usize) -> Result<()> {
        if let Self::Read(input) = self {
            let atom = take(input)?;
            if !atom.bytes().all(|b| b.is_ascii_digit()) {
                return Err("invalid record integer");
            }
            *value = atom.parse().map_err(|_| "invalid record integer")?;
        }
        if *value > maximum {
            return Err("invalid record integer");
        }
        if let Self::Write(out) = self {
            put(out, &value.to_string())?;
        }
        Ok(())
    }

    fn index(&mut self, value: &mut usize) -> Result<()> {
        self.whole(value, VECTOR_LIMIT)
    }

    fn flag(&mut self, value: &mut bool) -> Result<()> {
        let mut n = usize::from(*value);
        self.whole(&mut n, 1)?;
        *value = n != 0;
        Ok(())
    }

    fn optional<T: Default>(
        &mut self,
        value: &mut Option<T>,
        visit: impl FnOnce(&mut Self, &mut T) -> Result<()>,
    ) -> Result<()> {
        let mut present = value.is_some();
        self.flag(&mut present)?;
        if present {
            visit(self, value.get_or_insert_default())?;
        }
        Ok(())
    }

    fn list<T: Default>(
        &mut self,
        items: &mut Vec<T>,
        visit: impl FnMut(&mut Self, &mut T) -> Result<()>,
    ) -> Result<()> {
        self.bounded_list(items, VECTOR_LIMIT, visit)
    }

    fn bounded_list<T: Default>(
        &mut self,
        items: &mut Vec<T>,
        limit: usize,
        mut visit: impl FnMut(&mut Self, &mut T) -> Result<()>,
    ) -> Result<()> {
        let mut n = items.len();
        self.whole(&mut n, limit)?;
        items.resize_with(n, T::default);
        for item in items {
            visit(self, item)?;
        }
        Ok(())
    }

    fn pair(&mut self, values: &mut [usize; 2], maximum: usize) -> Result<()> {
        let mut n = values.len();
        self.index(&mut n)?;
        if n != values.len() {
            return Err("invalid ASL pair");
        }
        for v in values {
            self.whole(v, maximum)?;
        }
        Ok(())
    }
}

/// Only fields carried on the wire. Qualified site IDs are not serialized.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct AslDocument {
    pub component_ids: Vec<String>,
    pub site_component: Vec<usize>,
    pub site_multiplicity: Vec<usize>,
    pub base_choice: String,
    pub association_choice: String,
    pub electrolyte_choice: String,
    pub ionic_dispersion_choice: String,
    pub permittivity_choice: String,
    pub polar_choice: String,
    pub dipole_chain_policy: Option<String>,
    pub association_volume_scale: Option<String>,
    pub entries: Vec<AslEntry>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct AslEntry {
    pub identity: String,
    pub field: String,
    pub index: Vec<usize>,
    pub magnitude: f64,
    pub unit: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct ActiveParameter {
    pub family: usize,
    pub indices: Vec<usize>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct ModelRecord {
    pub document: AslDocument,
    /// Resolved association, density, row, function, gradient and parameter values.
    pub solver_options: [f64; 6],
    pub active_parameters: Vec<ActiveParameter>,
    pub calorics: Option<Thermochemistry>,
}

impl ModelRecord {
    /// Rebind every slot of each active coordinate on a caller-owned model copy.
    pub fn rebind(&self, families: &mut [Vec<f64>], theta: &[f64]) -> Result<()> {
        if theta.len() != self.active_parameters.len() {
            return Err("active parameter dimension mismatch");
        }
        for coordinate in &self.active_parameters {
            if coordinate.family >= FAMILY_COUNT
                || families
                    .get(coordinate.family)
                    .is_none_or(|slots| coordinate.indices.iter().any(|&i| i >= slots.len()))
            {
                return Err("invalid active parameter slot");
            }
        }
        for (coordinate, &value) in self.active_parameters.iter().zip(theta) {
            for &i in &coordinate.indices {
                families[coordinate.family][i] = value;
            }
        }
        Ok(())
    }

    /// Admit this decoded ASL model record into a validated `HelmholtzModel`.
    pub fn build_model(&self) -> std::result::Result<crate::HelmholtzModel, epcsaft_core::Failure> {
        use crate::{
            ActiveParameter as NativeActive, CaloricBasis, FormationReference as NativeFormation,
            ParameterFamily, ThermochemistryRecord,
            surface::document::{
                ParameterDocument, ParameterEntry as NativeEntry, build_parameters,
            },
        };
        use epcsaft_core::{
            Failure,
            numerical_policy::{SolverOption, SolverOptions},
        };
        use epcsaft_eos::ideal::{Anchor, Correlation, Form, Interval};

        let d = &self.document;
        let doc = ParameterDocument {
            component_ids: d.component_ids.clone(),
            site_ids: vec![],
            site_component: d
                .site_component
                .iter()
                .map(|&v| {
                    i32::try_from(v)
                        .map_err(|_| Failure::Declaration("site_component overflow".into(), None))
                })
                .collect::<std::result::Result<Vec<_>, _>>()?,
            site_multiplicity: d
                .site_multiplicity
                .iter()
                .map(|&v| {
                    i32::try_from(v).map_err(|_| {
                        Failure::Declaration("site_multiplicity overflow".into(), None)
                    })
                })
                .collect::<std::result::Result<Vec<_>, _>>()?,
            base_choice: d.base_choice.clone(),
            association_choice: d.association_choice.clone(),
            electrolyte_choice: d.electrolyte_choice.clone(),
            ionic_dispersion_choice: d.ionic_dispersion_choice.clone(),
            permittivity_choice: d.permittivity_choice.clone(),
            polar_choice: d.polar_choice.clone(),
            association_volume_scale: d.association_volume_scale.clone(),
            dipole_chain_policy: d.dipole_chain_policy.clone(),
            entries: d
                .entries
                .iter()
                .map(|e| NativeEntry {
                    identity: e.identity.clone(),
                    field: e.field.clone(),
                    index: e.index.clone(),
                    magnitude: e.magnitude,
                    unit: e.unit.clone(),
                })
                .collect(),
        };
        let parameters = build_parameters(&doc)?;

        let mut options = SolverOptions::default();
        const ORDER: [SolverOption; 6] = [
            SolverOption::Association,
            SolverOption::Density,
            SolverOption::Row,
            SolverOption::Function,
            SolverOption::Gradient,
            SolverOption::Parameter,
        ];
        for (opt, &val) in ORDER.into_iter().zip(&self.solver_options) {
            options.set(opt, val)?;
        }

        let active = self
            .active_parameters
            .iter()
            .map(|a| {
                let family = *ParameterFamily::ALL.get(a.family).ok_or_else(|| {
                    Failure::Declaration("invalid active parameter family".into(), None)
                })?;
                Ok(NativeActive {
                    family,
                    indices: a.indices.clone(),
                })
            })
            .collect::<std::result::Result<Vec<_>, Failure>>()?;

        let parse_basis = |v: usize| match v {
            0 => Ok(CaloricBasis::Declared),
            1 => Ok(CaloricBasis::Formation),
            2 => Ok(CaloricBasis::NonFormation),
            _ => Err(Failure::Declaration("invalid caloric basis".into(), None)),
        };
        let anchor = |anchors: &[f64]| -> std::result::Result<Anchor, Failure> {
            let [t, h, s] = anchors else {
                return Err(Failure::Declaration("invalid ASL interval".into(), None));
            };
            Ok(Anchor {
                t: *t,
                h: *h,
                s: *s,
            })
        };
        let thermal = match &self.calorics {
            None => None,
            Some(c) => {
                let mut component_intervals = Vec::with_capacity(c.component_intervals.len());
                for list in &c.component_intervals {
                    let mut out = Vec::with_capacity(list.len());
                    for item in list {
                        let form = match item.form.as_str() {
                            "polynomial" => {
                                Form::Polynomial(item.coefficients.clone(), anchor(&item.anchors)?)
                            }
                            "shomate" => {
                                let coeffs: [f64; 8] =
                                    item.coefficients.as_slice().try_into().map_err(|_| {
                                        Failure::Declaration(
                                            "invalid shomate coefficients".into(),
                                            None,
                                        )
                                    })?;
                                let [dh] = item.anchors.as_slice() else {
                                    return Err(Failure::Declaration(
                                        "invalid shomate anchor".into(),
                                        None,
                                    ));
                                };
                                Form::ScaledTemperatureEight(coeffs, *dh)
                            }
                            "nasa7" => {
                                let coeffs: [f64; 7] =
                                    item.coefficients.as_slice().try_into().map_err(|_| {
                                        Failure::Declaration(
                                            "invalid nasa7 coefficients".into(),
                                            None,
                                        )
                                    })?;
                                if !item.anchors.is_empty() {
                                    return Err(Failure::Declaration(
                                        "invalid ASL interval".into(),
                                        None,
                                    ));
                                }
                                Form::DimensionlessSeven(coeffs)
                            }
                            "nasa9" => {
                                let coeffs: [f64; 9] =
                                    item.coefficients.as_slice().try_into().map_err(|_| {
                                        Failure::Declaration(
                                            "invalid nasa9 coefficients".into(),
                                            None,
                                        )
                                    })?;
                                if !item.anchors.is_empty() {
                                    return Err(Failure::Declaration(
                                        "invalid ASL interval".into(),
                                        None,
                                    ));
                                }
                                Form::DimensionlessNine(coeffs)
                            }
                            "dippr107" => {
                                let coeffs: [f64; 5] =
                                    item.coefficients.as_slice().try_into().map_err(|_| {
                                        Failure::Declaration(
                                            "invalid dippr107 coefficients".into(),
                                            None,
                                        )
                                    })?;
                                Form::HyperbolicFive(coeffs, anchor(&item.anchors)?)
                            }
                            "planck-einstein" => Form::OscillatorSum(
                                item.coefficients.clone(),
                                anchor(&item.anchors)?,
                            ),
                            "wilhoit-rmg" => {
                                let coeffs: [f64; 7] =
                                    item.coefficients.as_slice().try_into().map_err(|_| {
                                        Failure::Declaration(
                                            "invalid wilhoit-rmg coefficients".into(),
                                            None,
                                        )
                                    })?;
                                Form::ScaledPolynomial(coeffs, anchor(&item.anchors)?)
                            }
                            other => {
                                return Err(Failure::Declaration(
                                    format!("unknown ASL thermochemistry form {other}"),
                                    None,
                                ));
                            }
                        };
                        out.push(Interval {
                            lower: item.lower,
                            upper: item.upper,
                            lower_inclusive: item.lower_inclusive,
                            upper_inclusive: item.upper_inclusive,
                            correlation: Correlation {
                                form,
                                source_pressure: item.source_pressure,
                            },
                        });
                    }
                    component_intervals.push(out);
                }
                let mut formation_references = Vec::with_capacity(c.formation_references.len());
                for item in &c.formation_references {
                    formation_references.push(match item {
                        None => None,
                        Some(f) => Some(NativeFormation {
                            enthalpy_basis: parse_basis(f.enthalpy_basis)?,
                            entropy_basis: parse_basis(f.entropy_basis)?,
                            reference_state: f.reference_state.clone(),
                            reference_temperature: f.reference_temperature,
                            enthalpy_offset: f.enthalpy_offset,
                            entropy_offset: f.entropy_offset,
                        }),
                    });
                }
                Some(ThermochemistryRecord {
                    standard_pressure: c.standard_pressure,
                    component_intervals,
                    formation_references,
                })
            }
        };

        crate::HelmholtzModel::with_options(parameters, active, thermal, options)
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Thermochemistry {
    pub standard_pressure: f64,
    pub component_intervals: Vec<Vec<IdealInterval>>,
    pub formation_references: Vec<Option<FormationReference>>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct IdealInterval {
    pub lower: f64,
    pub upper: f64,
    pub lower_inclusive: bool,
    pub upper_inclusive: bool,
    pub source_pressure: f64,
    pub form: String,
    pub coefficients: Vec<f64>,
    pub anchors: Vec<f64>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct FormationReference {
    pub enthalpy_basis: usize,
    pub entropy_basis: usize,
    pub reference_state: String,
    pub reference_temperature: f64,
    pub enthalpy_offset: Option<f64>,
    pub entropy_offset: Option<f64>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct NeutralReference {
    pub solvent_index: Option<usize>,
    pub solute_molality_ratios: Vec<f64>,
    pub standard_molality_mol_per_kg: f64,
    pub species_reference: Vec<usize>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct ReactionReference {
    pub reference_pressure_pa: Option<f64>,
    pub source_basis: usize,
}

/// A solid standard-state Gibbs row carries a ln K(T) law, never a phase amount.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SolidRow {
    pub name: String,
    pub stoichiometry: Vec<f64>,
    pub coefficients: [f64; 6],
    pub reference_temperature: f64,
    pub temperature_min: f64,
    pub temperature_max: f64,
    pub standard_state_id: String,
    pub reference: Option<ReactionReference>,
    pub pressure_min_pa: Option<f64>,
    pub pressure_max_pa: Option<f64>,
    pub molar_volume_m3_per_mol: f64,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct PropertyAslRecord {
    pub require_phase_identity: bool,
    pub model: ModelRecord,
    pub solvent: Option<String>,
    pub neutral_reference: Option<NeutralReference>,
    pub solids: Vec<SolidRow>,
    pub transport_rows: Vec<String>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct PhaseMarginAslRecord {
    pub model: ModelRecord,
    pub parent: usize,
    pub trial: usize,
    pub support: Vec<usize>,
    pub composition: Vec<f64>,
}

impl PhaseMarginAslRecord {
    pub fn decode(input: &str) -> Result<Self> {
        decode(input, Archive::phase_margin)
    }
    pub fn encode(self) -> Result<String> {
        encode(self, Archive::phase_margin)
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct IonicReferenceAslRecord {
    pub model: ModelRecord,
    pub solvent_fractions: Vec<f64>,
    pub ions: [usize; 2],
    pub stoichiometry: [usize; 2],
}

impl Archive<'_> {
    fn model(&mut self, model: &mut ModelRecord) -> Result<()> {
        let d = &mut model.document;
        self.tag("component_ids")?;
        self.list(&mut d.component_ids, Self::text)?;
        self.tag("site_component")?;
        self.list(&mut d.site_component, Self::index)?;
        self.tag("site_multiplicity")?;
        self.list(&mut d.site_multiplicity, Self::index)?;
        for (name, choice) in [
            ("base_choice", &mut d.base_choice),
            ("association_choice", &mut d.association_choice),
            ("electrolyte_choice", &mut d.electrolyte_choice),
            ("ionic_dispersion_choice", &mut d.ionic_dispersion_choice),
            ("permittivity_choice", &mut d.permittivity_choice),
            ("polar_choice", &mut d.polar_choice),
        ] {
            self.tag(name)?;
            self.text(choice)?;
        }
        for (name, choice) in [
            ("dipole_chain_policy", &mut d.dipole_chain_policy),
            ("association_volume_scale", &mut d.association_volume_scale),
        ] {
            if self.present(name, choice.is_some())? {
                self.text(choice.get_or_insert_default())?;
            }
        }
        self.tag("parameter_entries")?;
        self.bounded_list(&mut d.entries, PARAMETER_LIMIT, |a, e| {
            a.text(&mut e.identity)?;
            a.text(&mut e.field)?;
            a.list(&mut e.index, Self::index)?;
            a.number(&mut e.magnitude)?;
            a.text(&mut e.unit)
        })?;
        self.tag("solver_options")?;
        for v in &mut model.solver_options {
            self.number(v)?;
        }
        self.tag("active_parameters")?;
        self.list(&mut model.active_parameters, |a, active| {
            a.whole(&mut active.family, FAMILY_COUNT - 1)?;
            a.list(&mut active.indices, |a, i| a.whole(i, usize::MAX))
        })?;
        self.optional(&mut model.calorics, Self::thermochemistry)
    }

    fn thermochemistry(&mut self, t: &mut Thermochemistry) -> Result<()> {
        self.tag("standard_pressure")?;
        self.number(&mut t.standard_pressure)?;
        self.tag("component_intervals")?;
        self.list(&mut t.component_intervals, |a, intervals| {
            a.list(intervals, Self::interval)
        })?;
        if self.present("formation_references", !t.formation_references.is_empty())? {
            self.list(&mut t.formation_references, |a, reference| {
                a.optional(reference, |a, r| {
                    a.whole(&mut r.enthalpy_basis, 2)?;
                    a.whole(&mut r.entropy_basis, 2)?;
                    a.text(&mut r.reference_state)?;
                    a.number(&mut r.reference_temperature)?;
                    a.optional(&mut r.enthalpy_offset, Self::number)?;
                    a.optional(&mut r.entropy_offset, Self::number)
                })
            })?;
        }
        Ok(())
    }

    fn interval(&mut self, item: &mut IdealInterval) -> Result<()> {
        self.number(&mut item.lower)?;
        self.number(&mut item.upper)?;
        self.flag(&mut item.lower_inclusive)?;
        self.flag(&mut item.upper_inclusive)?;
        self.number(&mut item.source_pressure)?;
        self.text(&mut item.form)?;
        let (count, anchors) = match item.form.as_str() {
            "polynomial" | "planck-einstein" => (None, 3),
            "shomate" => (Some(8), 1),
            "nasa7" => (Some(7), 0),
            "nasa9" => (Some(9), 0),
            "dippr107" => (Some(5), 3),
            "wilhoit-rmg" => (Some(7), 3),
            _ => return Err("unknown ASL thermochemistry form"),
        };
        self.list(&mut item.coefficients, Self::number)?;
        self.list(&mut item.anchors, Self::number)?;
        if count.is_some_and(|n| n != item.coefficients.len()) || anchors != item.anchors.len() {
            return Err("invalid ASL interval");
        }
        Ok(())
    }

    fn solid(&mut self, s: &mut SolidRow) -> Result<()> {
        self.text(&mut s.name)?;
        self.list(&mut s.stoichiometry, Self::number)?;
        self.tag("correlation")?;
        for v in &mut s.coefficients[..4] {
            self.number(v)?;
        }
        self.number(&mut s.reference_temperature)?;
        self.number(&mut s.temperature_min)?;
        self.number(&mut s.temperature_max)?;
        for v in &mut s.coefficients[4..] {
            self.number(v)?;
        }
        self.text(&mut s.standard_state_id)?;
        self.optional(&mut s.reference, |a, r| {
            a.optional(&mut r.reference_pressure_pa, Self::number)?;
            a.whole(&mut r.source_basis, 1)
        })?;
        if self.present(
            "pressure_bounds",
            s.pressure_min_pa.is_some() || s.pressure_max_pa.is_some(),
        )? {
            self.optional(&mut s.pressure_min_pa, Self::number)?;
            self.optional(&mut s.pressure_max_pa, Self::number)?;
        }
        self.number(&mut s.molar_volume_m3_per_mol)
    }

    fn property(&mut self, r: &mut PropertyAslRecord) -> Result<()> {
        let extended = self.present(EXTENDED, r.extended())?;
        if !extended {
            self.tag(PROPERTY)?;
        }
        self.flag(&mut r.require_phase_identity)?;
        self.model(&mut r.model)?;
        if extended {
            self.tag("transport")?;
            self.list(&mut r.transport_rows, Self::text)?;
        }
        if extended != r.extended() {
            return Err("property schema version disagrees with declarations");
        }
        if self.present("solvent", r.solvent.is_some())? {
            self.text(r.solvent.get_or_insert_default())?;
        }
        self.tag("solids")?;
        let mut n = r.solids.len();
        self.index(&mut n)?;
        if n != 0 {
            self.tag("source_reference")?;
            self.optional(&mut r.neutral_reference, |a, d| {
                a.optional(&mut d.solvent_index, Self::index)?;
                a.list(&mut d.solute_molality_ratios, Self::number)?;
                a.number(&mut d.standard_molality_mol_per_kg)?;
                a.list(&mut d.species_reference, |a, i| a.whole(i, 2))
            })?;
            if r.neutral_reference.is_none() {
                return Err("ASL solid rows require a neutral reference");
            }
            r.solids.resize_with(n, SolidRow::default);
            for solid in &mut r.solids {
                self.solid(solid)?;
            }
        }
        Ok(())
    }

    fn phase_margin(&mut self, r: &mut PhaseMarginAslRecord) -> Result<()> {
        self.tag("epcsaft.asl.phase_margin.v1")?;
        self.model(&mut r.model)?;
        self.tag("parent")?;
        self.whole(&mut r.parent, 1)?;
        self.tag("trial")?;
        self.whole(&mut r.trial, 1)?;
        self.tag("support")?;
        self.list(&mut r.support, |a, i| a.whole(i, usize::MAX))?;
        self.tag("composition")?;
        self.list(&mut r.composition, Self::number)
    }

    fn ionic(&mut self, r: &mut IonicReferenceAslRecord) -> Result<()> {
        self.tag(IONIC)?;
        self.model(&mut r.model)?;
        self.tag("solvent_fractions")?;
        self.list(&mut r.solvent_fractions, Self::number)?;
        self.tag("ions")?;
        self.pair(&mut r.ions, VECTOR_LIMIT)?;
        self.tag("stoichiometry")?;
        self.pair(&mut r.stoichiometry, i32::MAX as usize)
    }
}

fn decode<'a, T: Default>(
    input: &'a str,
    visit: impl FnOnce(&mut Archive<'a>, &mut T) -> Result<()>,
) -> Result<T> {
    if input.len() > BYTE_LIMIT {
        return Err("equilibrium record exceeds 4 MiB");
    }
    let mut reader = Archive::Read(input);
    let mut record = T::default();
    visit(&mut reader, &mut record)?;
    if !matches!(reader, Archive::Read("")) {
        return Err("trailing equilibrium record data");
    }
    Ok(record)
}

fn encode<T>(
    mut record: T,
    visit: impl FnOnce(&mut Archive<'static>, &mut T) -> Result<()>,
) -> Result<String> {
    let mut writer = Archive::Write(String::new());
    visit(&mut writer, &mut record)?;
    let Archive::Write(out) = writer else {
        unreachable!()
    };
    Ok(out)
}

impl PropertyAslRecord {
    fn extended(&self) -> bool {
        !self.transport_rows.is_empty()
            || self.model.active_parameters.iter().any(|a| a.family >= 28)
    }
    pub fn decode(input: &str) -> Result<Self> {
        decode(input, Archive::property)
    }

    pub fn encode(self) -> Result<String> {
        encode(self, Archive::property)
    }

    /// The property solvent is independent of the solid source reference.
    pub fn solvent_index(&self, charges: &[i32]) -> Result<Option<usize>> {
        let Some(name) = &self.solvent else {
            return Ok(None);
        };
        let mut indices = self
            .model
            .document
            .component_ids
            .iter()
            .enumerate()
            .filter_map(|(i, id)| (id == name).then_some(i));
        let invalid = "ASL solvent must name exactly one component ID";
        let index = indices.next().ok_or(invalid)?;
        if name.is_empty() || indices.next().is_some() {
            return Err(invalid);
        }
        if charges.get(index) != Some(&0) {
            return Err("ASL solvent must be neutral");
        }
        Ok(Some(index))
    }
}

pub fn property_asl_record(record: PropertyAslRecord, charges: &[i32]) -> Result<String> {
    record.solvent_index(charges)?;
    record.encode()
}

impl IonicReferenceAslRecord {
    pub fn decode(input: &str) -> Result<Self> {
        decode(input, Archive::ionic)
    }

    pub fn encode(self) -> Result<String> {
        encode(self, Archive::ionic)
    }

    pub fn validate(&self, charges: &[i32], masses: &[f64]) -> Result<()> {
        let [a, b] = self.ions;
        let [m, n] = self.stoichiometry;
        if a == b
            || a >= charges.len()
            || b >= charges.len()
            || m == 0
            || n == 0
            || m > i32::MAX as usize
            || n > i32::MAX as usize
        {
            return Err("reference requires two distinct ions and positive stoichiometry");
        }
        if charges[a] == 0
            || charges[b] == 0
            || m as i64 * i64::from(charges[a]) + n as i64 * i64::from(charges[b]) != 0
        {
            return Err("reference formula must be charge neutral with two ions");
        }
        let x = &self.solvent_fractions;
        if x.len() != charges.len() || x.len() != masses.len() {
            return Err("reference requires one solvent fraction per component");
        }
        let (mut mass, mut sum, mut charge) = (0.0, 0.0, 0.0);
        let mut has_ion = false;
        for ((&amount, &z), &mw) in x.iter().zip(charges).zip(masses) {
            if !amount.is_finite()
                || amount < 0.0
                || !mw.is_finite()
                || (amount > 0.0 && z == 0 && mw <= 0.0)
            {
                return Err("invalid reference solvent fractions");
            }
            mass += amount * mw;
            sum += amount;
            charge += amount * f64::from(z);
            has_ion |= amount > 0.0 && z != 0;
        }
        let invalid = "invalid reference solvent composition or molar mass";
        if (sum - 1.0).abs() > COMPOSITION_SUM_TOLERANCE || charge.abs() > COMPOSITION_SUM_TOLERANCE
        {
            return Err(invalid);
        }
        if has_ion {
            return Err("IonicReferenceBackground: infinite dilution requires an ion-free solvent");
        }
        if mass <= 0.0 || !mass.is_finite() {
            return Err(invalid);
        }
        Ok(())
    }
}

pub fn ionic_reference_asl_record(
    record: IonicReferenceAslRecord,
    charges: &[i32],
    masses: &[f64],
) -> Result<String> {
    record.validate(charges, masses)?;
    record.encode()
}

pub fn caloric_asl_rows() -> [(&'static str, usize); 4] {
    [
        ("molar_entropy", 0),
        ("isobaric_heat_capacity", 1),
        ("isochoric_heat_capacity", 2),
        ("molar_gibbs", 3),
    ]
}

pub fn property_asl_rows(components: usize, solid_count: usize) -> [(&'static str, usize); 12] {
    let first_solid = 2 + components;
    let b = first_solid + solid_count;
    [
        ("density", 0),
        ("molar_enthalpy", 1),
        ("first_ln_fugacity_coefficient", 2),
        ("first_solid", first_solid),
        ("osmotic_pressure", b),
        ("osmotic_pressure_constant_volume", b + 1),
        ("ln_solvent_activity", b + 2),
        ("compressibility_factor", b + 3),
        ("speed_of_sound", b + 4),
        ("isothermal_compressibility", b + 5),
        ("isobaric_expansivity", b + 6),
        ("joule_thomson_coefficient", b + 7),
    ]
}

/// Transport selectors follow declaration order. The second tuple member
/// identifies the row inside the observable's component or pair expansion.
pub fn transport_rows(
    model: &crate::HelmholtzModel,
) -> Vec<(String, (crate::PropertyObservable, usize))> {
    use crate::PropertyObservable::*;
    use epcsaft_core::parameters::PropertyForm::*;
    let p = model.parameters();
    let mut rows = Vec::new();
    let records = &p.fixed.properties.rows;
    let has = |form, ids: &[usize]| {
        records
            .iter()
            .any(|r| r.form == form && r.components == ids)
    };
    for record in records {
        let i = record.components[0];
        let entry = match record.form {
            BinaryPure
                if p.component_count() == 2
                    && has(BinaryTracer, &[i, 1 - i])
                    && has(BinaryPair, &[0, 1]) =>
            {
                (format!("self_diffusion:{i}"), (SelfDiffusion, i))
            }
            BinaryPair
                if p.component_count() == 2
                    && has(BinaryTracer, &[0, 1])
                    && has(BinaryTracer, &[1, 0]) =>
            {
                (
                    "maxwell_stefan_diffusion:0:1".into(),
                    (MaxwellStefanDiffusion, 0),
                )
            }
            form => match crate::transport::observable(form) {
                Some(Viscosity) => ("viscosity".into(), (Viscosity, 0)),
                Some(ThermalConductivity) => {
                    ("thermal_conductivity".into(), (ThermalConductivity, 0))
                }
                Some(SelfDiffusion) if p.component_count() == 1 => {
                    ("self_diffusion".into(), (SelfDiffusion, 0))
                }
                _ => continue,
            },
        };
        if !rows.contains(&entry) {
            rows.push(entry);
        }
    }
    rows
}

#[test]
fn phase_margin_wire_order_and_phase_codes() {
    let property = include_str!("../../../../../tests/fixtures/asl/property.v5.txt");
    let model = property
        .strip_prefix("23:epcsaft.asl.property.v5,1:0,")
        .unwrap()
        .strip_suffix("6:solids,1:0,")
        .unwrap();
    let wire = format!(
        "27:epcsaft.asl.phase_margin.v1,{model}6:parent,1:1,5:trial,1:0,7:support,1:1,1:0,11:composition,1:1,6:0x1p+1,"
    );
    let record = PhaseMarginAslRecord::decode(&wire).unwrap();
    assert_eq!((record.parent, record.trial), (1, 0));
    assert_eq!(record.support, [0]);
    assert_eq!(record.composition, [2.]);
    assert_eq!(record.encode().unwrap(), wire);
    assert!(PhaseMarginAslRecord::decode(&wire.replace("5:trial,1:0,", "5:trial,1:2,")).is_err());
}
