//! The v9/v10/v11 equilibrium record. The properties crate owns the model document,
//! active slots, solver options, caloric forms and binary64 spelling.
use crate::{
    characteristic::ContinuationOptions,
    declared::{
        CompartmentSpec, DeclaredInputs, DeclaredProblem, DeclaredTopology, PressureOffset,
    },
    open::{HalfReaction, OpenCondition, RedoxStandard, RedoxTarget, Titrant},
    problem::*,
};
use epcsaft_core::numerical_policy as policy;
use epcsaft_props::{
    HelmholtzModel,
    surface::asl_record::{
        IdealInterval, ModelRecord, PropertyAslRecord, Thermochemistry, parse_hexfloat,
        try_canonical_hexfloat,
    },
};
use std::collections::HashSet;
type Wire<T> = std::result::Result<T, String>;
const VECTOR: usize = 64;
const ATOM: usize = 4096;
const BYTES: usize = 4 * 1024 * 1024;
const V9: &str = "epcsaft.asl.equilibrium.v9";
const V10: &str = "epcsaft.asl.equilibrium.v10";
const V11: &str = "epcsaft.asl.equilibrium.v11";

#[derive(Clone, Default, Debug, PartialEq)]
pub struct AslFeedMap {
    pub offset: Vec<f64>,
    pub anchor: Vec<f64>,
    pub matrix: Vec<Vec<f64>>,
    pub identity_component: usize,
    pub minimum_gap: f64,
    pub warm_start: bool,
    pub candidate_solids: bool,
}
#[derive(Clone, Debug)]
pub struct AslPhase {
    pub phase: PhaseSpec,
    pub support_declared: bool,
    pub fraction: f64,
}
#[derive(Clone, Debug)]
pub struct AslSolid {
    pub solid: SolidSpec,
    pub calorics: Vec<IdealInterval>,
}
#[derive(Clone, Default, Debug)]
pub struct EquilibriumAslRecord {
    pub model: ModelRecord,
    pub temperature: f64,
    pub pressure: f64,
    pub feed_amounts: Vec<f64>,
    pub phases: Vec<AslPhase>,
    pub reactions: Vec<ReactionSpec>,
    pub standard_gibbs_j_per_mol: Vec<f64>,
    pub source_reference: Option<NeutralReference>,
    pub solids: Vec<AslSolid>,
    pub topology_declared: bool,
    pub options: ContinuationOptions,
    pub map: AslFeedMap,
}
/// The common v9/v10 fields remain constructible by existing record producers.
/// The extension lists are mutually exclusive and use declaration order.
#[derive(Clone, Default, Debug)]
pub struct EquilibriumAslDeclaration {
    pub record: EquilibriumAslRecord,
    pub titrants: Vec<Titrant>,
    pub compartments: Vec<CompartmentSpec>,
}
impl std::ops::Deref for EquilibriumAslDeclaration {
    type Target = EquilibriumAslRecord;
    fn deref(&self) -> &Self::Target {
        &self.record
    }
}
impl std::ops::DerefMut for EquilibriumAslDeclaration {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.record
    }
}
impl AslFeedMap {
    pub fn amounts(&self, q: &[f64], direction: bool) -> Wire<Vec<f64>> {
        if self.matrix.len() != self.offset.len()
            || self.matrix.iter().any(|row| row.len() != q.len())
        {
            return Err(
                "invalid ASL affine feed/phase contract: control dimension mismatch".into(),
            );
        }
        Ok(self
            .matrix
            .iter()
            .zip(&self.offset)
            .map(|(row, &v)| {
                row.iter()
                    .zip(q)
                    .fold(if direction { 0. } else { v }, |sum, (m, q)| sum + m * q)
            })
            .collect())
    }
    pub fn validate(&self, r: &EquilibriumAslRecord, charges: &[i32]) -> Wire<()> {
        self.validate_cell(r, charges, false)
    }
    fn validate_cell(&self, r: &EquilibriumAslRecord, charges: &[i32], open: bool) -> Wire<()> {
        let n = r.model.document.component_ids.len();
        let check = |ok: bool, condition: &str| {
            if ok {
                Ok(())
            } else {
                Err(format!(
                    "invalid ASL affine feed/phase contract: {condition}"
                ))
            }
        };
        check(
            (1..=VECTOR).contains(&n) && (1..=VECTOR).contains(&self.anchor.len()),
            "1 to 64 components and 1 to 64 anchor controls",
        )?;
        check(
            self.offset.len() == n
                && self.matrix.len() == n
                && r.feed_amounts.len() == n
                && (charges.is_empty() || charges.len() == n),
            "feed offset, matrix and amounts have one row per component",
        )?;
        let pair = r.phases.len() == 2;
        check(
            if pair {
                self.identity_component < n && positive(self.minimum_gap)
            } else {
                r.phases.len() == 1
                    && (open || !r.solids.is_empty())
                    && self.identity_component == 0
                    && self.minimum_gap == 0.
            },
            "two phases with an identity component and a positive gap, or one liquid with titrants or solids and neither",
        )?;
        if self.candidate_solids {
            check(
                (1..=VECTOR).contains(&r.solids.len()),
                "1 to 64 candidate solids",
            )?;
            check(!self.warm_start, "candidate solids require a cold solve")?;
            check(
                !pair || r.phases[0].phase.kind != r.phases[1].phase.kind,
                "candidate pair requires liquid and vapor",
            )?;
            let mut names = HashSet::new();
            for solid in &r.solids {
                let name = &solid.solid.dissolution.name;
                check(
                    !name.is_empty() && names.insert(name),
                    "distinct nonempty candidate names",
                )?
            }
        }
        if self.warm_start {
            check(
                pair && r.phases.iter().all(|p| p.phase.kind == PhaseKind::Liquid)
                    && !r.reactions.is_empty()
                    && r.solids.is_empty(),
                "warm start requires reactive liquid-liquid equilibrium without solids",
            )?
        }
        check(
            r.solids.iter().all(|s| s.solid.amount == AmountKind::Free),
            "every solid amount free",
        )?;
        check(r.topology_declared, "declared topology")?;
        check(
            r.phases.iter().any(|p| p.phase.kind == PhaseKind::Liquid),
            "at least one liquid phase",
        )?;
        let z = |i: usize| charges.get(i).copied().unwrap_or_default();
        for phase in &r.phases {
            let p = &phase.phase;
            check(
                p.amount == AmountKind::Free && phase.support_declared && !p.support.is_empty(),
                "every phase amount free with a declared nonempty support",
            )?;
            check(
                p.support
                    .iter()
                    .all(|&i| i < n && (p.kind == PhaseKind::Liquid || z(i) == 0)),
                "support indices within the components and only zero-charge components in a vapor",
            )?;
        }
        check(
            self.anchor.iter().copied().all(nonnegative),
            "finite nonnegative anchor controls",
        )?;
        let mut sums = vec![(0., 0.); self.anchor.len() + 1];
        for (i, (row, v)) in self.matrix.iter().zip(&self.offset).enumerate() {
            check(
                nonnegative(*v) && row.len() == self.anchor.len(),
                "finite nonnegative feed offset and one matrix column per anchor control",
            )?;
            for (&x, (charge, norm)) in row.iter().chain([v]).zip(&mut sums) {
                check(x.is_finite(), "finite feed matrix")?;
                let term = z(i) as f64 * x;
                *charge += term;
                *norm += term.abs();
            }
        }
        let roundoff = f64::EPSILON * (n + self.anchor.len() + 1) as f64;
        check(
            sums.iter().all(|(sum, norm)| sum.abs() <= roundoff * norm),
            "electroneutral feed offset and matrix columns",
        )?;
        check(
            self.amounts(&self.anchor, false)?
                .iter()
                .zip(&r.feed_amounts)
                .all(|(&x, &y)| {
                    nonnegative(x) && y.is_finite() && (x - y).abs() <= roundoff * x.max(1.)
                }),
            "feed amounts equal to the map at the anchor controls",
        )
    }
}

impl EquilibriumAslRecord {
    pub fn declaration(&self, m: &HelmholtzModel) -> Result<DeclaredProblem> {
        self.cell(m, &[], &[])
    }
    fn cell(
        &self,
        m: &HelmholtzModel,
        titrants: &[Titrant],
        compartments: &[CompartmentSpec],
    ) -> Result<DeclaredProblem> {
        let f = &m.parameters().fixed;
        self.map
            .validate_cell(self, &f.charge_number, !titrants.is_empty())
            .map_err(DeclaredError::InvalidInput)?;
        let mut phases = self.phases.iter().map(|p| p.phase.clone());
        let topology = DeclaredTopology::new(phases.next().unwrap(), phases.collect())?;
        let species = self
            .model
            .document
            .component_ids
            .iter()
            .enumerate()
            .map(|(i, id)| Species {
                id: id.clone(),
                charge: f.charge_number.get(i).copied().unwrap_or_default(),
                molar_mass_kg_per_mol: f
                    .molar_mass_kg_per_mol
                    .get(i)
                    .copied()
                    .filter(|v| positive(*v)),
            })
            .collect();
        let inputs = DeclaredInputs {
            model: if f.ideal_gas {
                ModelKind::IdealGas
            } else {
                ModelKind::Helmholtz
            },
            species,
            specification: Specification {
                temperature: Intensive::Fixed(self.temperature),
                pressure: Intensive::Fixed(self.pressure),
                targets: vec![],
            },
            feed: Feed {
                kind: FeedKind::Amounts,
                values: self.feed_amounts.clone(),
                solvent: vec![],
                solvent_mass_kg: 1.,
            },
            prescribed_liquid_composition: None,
            reactions: self.reactions.clone(),
            standard_gibbs_j_per_mol: self.standard_gibbs_j_per_mol.clone(),
            source_reference: self.source_reference.clone(),
            solids: self.solids.iter().map(|s| s.solid.clone()).collect(),
            loading: None,
            limits: Default::default(),
            policy: EquilibriumPolicy {
                tolerances: Tolerances {
                    composition_sum: policy::COMPOSITION_SUM_TOLERANCE.value,
                    reaction_charge: f64::EPSILON.sqrt(),
                    row: m.solver_options().value(policy::SolverOption::Row),
                },
                packing_floor: policy::PACKING_FRACTION_FLOOR.value,
                packing_ceiling: policy::PACKING_FRACTION_CEILING.value,
                phase_disappearance_amount: policy::PHASE_DISAPPEARANCE_AMOUNT.value,
            },
        };
        match (titrants.is_empty(), compartments.is_empty()) {
            (true, true) => DeclaredProblem::new(topology, inputs),
            (false, true) => DeclaredProblem::with_titrants(topology, inputs, titrants.to_vec()),
            (true, false) => {
                DeclaredProblem::with_compartments(topology, inputs, compartments.to_vec())
            }
            _ => Err(DeclaredError::InvalidInput(
                "mixed open and membrane declarations".into(),
            )),
        }
    }
}

// The public properties codec exposes complete records. Join the two model
// spans inside a property record with no solvent or solid rows. Locate fields
// only at netstring boundaries, including when an ID contains a tag.
const PREFIX: &str = "23:epcsaft.asl.property.v5,1:0,";
const SUFFIX: &str = "6:solids,1:0,";
fn take<'a>(input: &mut &'a str) -> Wire<&'a str> {
    let bad = "malformed netstring";
    let (size, rest) = input.split_once(':').ok_or("missing netstring length")?;
    if size.len() > 4
        || size.len() > 1 && size.starts_with('0')
        || !size.bytes().all(|v| v.is_ascii_digit())
    {
        return Err(bad.into());
    }
    let n = size.parse::<usize>().map_err(|_| bad)?;
    if n > ATOM || rest.as_bytes().get(n) != Some(&b',') {
        return Err(bad.into());
    }
    let value = &rest[..n];
    if value.contains('\0') {
        return Err(bad.into());
    }
    *input = &rest[n + 1..];
    Ok(value)
}
fn split_field<'a>(
    text: &'a str,
    tag: &str,
    following: impl Fn(&str) -> bool,
) -> Wire<(&'a str, &'a str)> {
    let mut tail = text;
    // Component IDs are an unrestricted list of strings and can spell a
    // complete sequence of tags. Skip that list before locating the join.
    if let Some(mut ids) = text.strip_prefix("13:component_ids,") {
        let count = take(&mut ids)?
            .parse::<usize>()
            .map_err(|_| "invalid record integer")?;
        if count > VECTOR {
            return Err("invalid record integer".into());
        }
        tail = skip(ids, count).ok_or("malformed netstring")?;
    }
    while !tail.is_empty() {
        let start = tail;
        if take(&mut tail)? == tag && following(tail) {
            return Ok(text.split_at(text.len() - start.len()));
        }
    }
    Err(format!("missing record field {tag}"))
}
fn skip(mut input: &str, n: usize) -> Option<&str> {
    for _ in 0..n {
        take(&mut input).ok()?;
    }
    Some(input)
}
fn model_body(model: ModelRecord) -> Wire<String> {
    let wire = PropertyAslRecord {
        model,
        ..Default::default()
    }
    .encode()?;
    Ok(wire
        .strip_prefix(PREFIX)
        .and_then(|s| s.strip_suffix(SUFFIX))
        .ok_or("invalid ASL model envelope")?
        .into())
}
fn read_model(doc: &str, tail: &str) -> Wire<ModelRecord> {
    let r = PropertyAslRecord::decode(&[PREFIX, doc, tail, SUFFIX].concat())?;
    if r.solvent.is_some() || !r.solids.is_empty() {
        return Err("unexpected record field".into());
    }
    Ok(r.model)
}

enum Archive<'a> {
    Read(&'a str),
    Write(String),
}
impl Archive<'_> {
    fn raw(&mut self, s: &str) -> Wire<()> {
        if let Self::Write(out) = self {
            if out.len() + s.len() > BYTES {
                return Err("ASL record exceeds 4 MiB".into());
            }
            out.push_str(s)
        }
        Ok(())
    }
    fn atom(&mut self, s: &str) -> Wire<String> {
        match self {
            Self::Read(input) => Ok(take(input)?.into()),
            Self::Write(_) => {
                if s.len() > ATOM || s.contains('\0') {
                    return Err("invalid ASL record atom".into());
                }
                self.raw(&format!("{}:{s},", s.len()))?;
                Ok(s.into())
            }
        }
    }
    fn tag(&mut self, tag: &str) -> Wire<()> {
        if self.atom(tag)? != tag {
            return Err(format!("unexpected record field: {tag}"));
        }
        Ok(())
    }
    fn present(&mut self, tag: &str, emit: bool) -> Wire<bool> {
        if let Self::Read(input) = self {
            let mut probe = *input;
            if take(&mut probe)? != tag {
                return Ok(false);
            }
            *input = probe;
            Ok(true)
        } else {
            if emit {
                self.tag(tag)?
            }
            Ok(emit)
        }
    }
    fn number(&mut self, x: f64) -> Wire<f64> {
        if let Self::Read(input) = self {
            let s = take(input)?;
            let unsigned = s.trim_start_matches(['+', '-']);
            if unsigned.starts_with("0x") || unsigned.starts_with("0X") {
                return parse_hexfloat(s).map_err(str::to_owned);
            }
            let v = s.parse::<f64>().map_err(|_| "invalid record number")?;
            let mantissa = unsigned.split(['e', 'E']).next().unwrap_or_default();
            if !v.is_finite()
                || v == 0. && mantissa.bytes().any(|b| matches!(b, b'1'..=b'9'))
                || v.is_subnormal()
                    && mantissa.replace('.', "").trim_matches('0')
                        != format!("{:.1074}", v.abs())[2..].trim_matches('0')
            {
                return Err("invalid record number".into());
            }
            Ok(v)
        } else {
            self.atom(&try_canonical_hexfloat(x)?)?;
            Ok(x)
        }
    }
    fn whole(&mut self, x: usize, max: usize) -> Wire<usize> {
        let bad = "invalid record integer";
        let s = self.atom(&x.to_string())?;
        if !s.bytes().all(|b| b.is_ascii_digit()) {
            return Err(bad.into());
        }
        let n = s.parse::<usize>().map_err(|_| bad)?;
        if n > max {
            return Err(bad.into());
        }
        Ok(n)
    }
    fn flag(&mut self, x: bool) -> Wire<bool> {
        Ok(self.whole(x.into(), 1)? != 0)
    }
    fn list<T>(
        &mut self,
        items: Vec<T>,
        mut visit: impl FnMut(&mut Self, Option<T>) -> Wire<T>,
    ) -> Wire<Vec<T>> {
        if items.len() > VECTOR {
            return Err("ASL record vector exceeds 64".into());
        }
        let n = self.whole(items.len(), VECTOR)?;
        let mut items = items.into_iter();
        (0..n).map(|_| visit(self, items.next())).collect()
    }
    fn numbers(&mut self, v: Vec<f64>) -> Wire<Vec<f64>> {
        self.list(v, |a, x| a.number(x.unwrap_or_default()))
    }
    fn optional(&mut self, x: Option<f64>) -> Wire<Option<f64>> {
        self.flag(x.is_some())?
            .then(|| self.number(x.unwrap_or_default()))
            .transpose()
    }
    fn reference(&mut self, d: Option<NeutralReference>) -> Wire<Option<NeutralReference>> {
        self.tag("source_reference")?;
        if !self.flag(d.is_some())? {
            return Ok(None);
        }
        let mut d = d.unwrap_or(NeutralReference {
            solvent_index: None,
            solute_molality_ratios: vec![],
            standard_molality_mol_per_kg: 0.,
            species_reference: vec![],
        });
        d.solvent_index = self
            .flag(d.solvent_index.is_some())?
            .then(|| self.whole(d.solvent_index.unwrap_or_default(), VECTOR))
            .transpose()?;
        d.solute_molality_ratios = self.numbers(d.solute_molality_ratios)?;
        d.standard_molality_mol_per_kg = self.number(d.standard_molality_mol_per_kg)?;
        d.species_reference = self.list(d.species_reference, |a, v| {
            Ok([
                SpeciesReference::InfiniteDilution,
                SpeciesReference::PureLiquid,
                SpeciesReference::PureGas,
            ][a.whole(v.map_or(0, |v| v as usize), 2)?])
        })?;
        Ok(Some(d))
    }
    fn phase(&mut self, p: Option<AslPhase>) -> Wire<AslPhase> {
        let mut p = p.unwrap_or(AslPhase {
            phase: PhaseSpec {
                name: String::new(),
                kind: PhaseKind::Liquid,
                support: vec![],
                amount: AmountKind::Free,
                composition_guess: vec![],
                packing_guess: None,
            },
            support_declared: false,
            fraction: 0.,
        });
        let ph = &mut p.phase;
        ph.name = self.atom(&ph.name)?;
        ph.kind = match self
            .atom(if ph.kind == PhaseKind::Liquid {
                "liquid"
            } else {
                "vapor"
            })?
            .as_str()
        {
            "liquid" => PhaseKind::Liquid,
            "vapor" => PhaseKind::Vapor,
            _ => return Err("equilibrium callback requires liquid or vapor phases".into()),
        };
        ph.support = self.list(std::mem::take(&mut ph.support), |a, v| {
            a.whole(v.unwrap_or_default(), VECTOR)
        })?;
        p.support_declared = self.flag(p.support_declared)?;
        if ph.amount != AmountKind::Free || self.atom("free")? != "free" {
            return Err("equilibrium callback requires free phase amounts".into());
        }
        p.fraction = self.number(p.fraction)?;
        ph.composition_guess = self.numbers(std::mem::take(&mut ph.composition_guess))?;
        ph.packing_guess = self.optional(ph.packing_guess)?;
        Ok(p)
    }
    fn reaction(&mut self, r: Option<ReactionSpec>) -> Wire<ReactionSpec> {
        let mut r = r.unwrap_or(ReactionSpec {
            name: String::new(),
            stoichiometry: vec![],
            law: ReactionLaw::EquilibriumConstant(0.),
            reference: None,
        });
        r.name = self.atom(&r.name)?;
        r.stoichiometry = self.numbers(r.stoichiometry)?;
        r.law = self.law(r.law)?;
        r.reference = self.reaction_reference(r.reference)?;
        Ok(r)
    }
    fn law(&mut self, law: ReactionLaw) -> Wire<ReactionLaw> {
        let (tag, v) = match &law {
            ReactionLaw::Correlation(_) => ("correlation", 0.),
            ReactionLaw::EquilibriumConstant(x) => ("K", *x),
            ReactionLaw::AffinityJPerMol(x) => ("affinity", *x),
            _ => {
                return Err(
                    "ASL requires exactly one reaction target: K, affinity or correlation".into(),
                );
            }
        };
        let law = match self.atom(tag)?.as_str() {
            "correlation" => {
                let mut c = match law {
                    ReactionLaw::Correlation(v) => v,
                    _ => ReactionLogPolynomial {
                        coefficients: [0.; 6],
                        reference_temperature: 0.,
                        temperature_min: 0.,
                        temperature_max: 0.,
                        standard_state_id: String::new(),
                    },
                };
                for x in &mut c.coefficients[..4] {
                    *x = self.number(*x)?
                }
                c.reference_temperature = self.number(c.reference_temperature)?;
                c.temperature_min = self.number(c.temperature_min)?;
                c.temperature_max = self.number(c.temperature_max)?;
                for x in &mut c.coefficients[4..] {
                    *x = self.number(*x)?
                }
                c.standard_state_id = self.atom(&c.standard_state_id)?;
                ReactionLaw::Correlation(c)
            }
            "K" => ReactionLaw::EquilibriumConstant(self.number(v)?),
            "affinity" => ReactionLaw::AffinityJPerMol(self.number(v)?),
            _ => return Err("unsupported reaction target".into()),
        };
        Ok(law)
    }
    fn reaction_reference(
        &mut self,
        mut reference: Option<ReactionReference>,
    ) -> Wire<Option<ReactionReference>> {
        if self.flag(reference.is_some())? {
            let reference_pressure_pa =
                self.optional(reference.and_then(|v| v.reference_pressure_pa))?;
            let source_basis = [
                ReferenceSourceBasis::CommonMolalityInfiniteDilution,
                ReferenceSourceBasis::RawMoleFractionInfiniteDilution,
            ][self.whole(reference.map_or(0, |r| r.source_basis as usize), 1)?];
            reference = Some(ReactionReference {
                reference_pressure_pa,
                source_basis,
            })
        }
        Ok(reference)
    }
    fn titrant(&mut self, t: Option<Titrant>) -> Wire<Titrant> {
        use OpenCondition::*;
        let t = t.unwrap_or(Titrant {
            name: String::new(),
            direction: vec![],
            lower: 0.,
            upper: 0.,
            seed: 0.,
            phase: 0,
            condition: Fugacity {
                species: 0,
                target_pa: 0.,
            },
        });
        let name = self.atom(&t.name)?;
        let direction = self.numbers(t.direction)?;
        let lower = self.number(t.lower)?;
        let upper = self.number(t.upper)?;
        let seed = self.number(t.seed)?;
        let phase = self.whole(t.phase, VECTOR)?;
        let target = self.number(t.condition.target())?;
        let (tag, index) = match &t.condition {
            Fugacity { species, .. } => ("fugacity", *species),
            PartialPressure { species, .. } => ("partial_pressure", *species),
            WaterActivity { solvent, .. } => ("water_activity", *solvent),
            PH { solvent, .. } => ("pH", *solvent),
            Redox {
                standard, target, ..
            } => (
                match target {
                    RedoxTarget::Pe(_) => "pe",
                    RedoxTarget::EhV(_) => "Eh_V",
                },
                standard.solvent,
            ),
            LoadingRatio { .. } => ("loading_ratio", 0),
        };
        let tag = self.atom(tag)?;
        let condition = match tag.as_str() {
            "fugacity" => Fugacity {
                species: self.whole(index, VECTOR)?,
                target_pa: target,
            },
            "partial_pressure" => PartialPressure {
                species: self.whole(index, VECTOR)?,
                target_pa: target,
            },
            "water_activity" => WaterActivity {
                solvent: self.whole(index, VECTOR)?,
                target,
            },
            "pH" => PH {
                solvent: self.whole(index, VECTOR)?,
                hydrogen: self.whole(
                    if let PH { hydrogen, .. } = t.condition {
                        hydrogen
                    } else {
                        0
                    },
                    VECTOR,
                )?,
                target,
            },
            "loading_ratio" => {
                let (n, d) = match t.condition {
                    LoadingRatio {
                        numerator,
                        denominator,
                        ..
                    } => (numerator, denominator),
                    _ => Default::default(),
                };
                LoadingRatio {
                    numerator: self.numbers(n)?,
                    denominator: self.numbers(d)?,
                    target,
                }
            }
            "pe" | "Eh_V" => {
                // Only a shared standard can represent a valid half-reaction/readout pair.
                let (id, electrode, reference, nu, nu_e, law) = match t.condition {
                    Redox {
                        reaction, standard, ..
                    } => {
                        if standard != reaction.standard {
                            return Err("mismatched redox standard".into());
                        }
                        (
                            standard.standard_state_id,
                            standard.electrode_reference,
                            Some(standard.reference),
                            reaction.stoichiometry,
                            reaction.nu_e,
                            reaction.law,
                        )
                    }
                    _ => (
                        String::new(),
                        String::new(),
                        None,
                        vec![],
                        0.,
                        ReactionLaw::EquilibriumConstant(0.),
                    ),
                };
                let standard = RedoxStandard {
                    solvent: self.whole(index, VECTOR)?,
                    standard_state_id: self.atom(&id)?,
                    electrode_reference: self.atom(&electrode)?,
                    reference: self
                        .reaction_reference(reference)?
                        .ok_or("missing redox reference")?,
                };
                let reaction = Box::new(HalfReaction {
                    stoichiometry: self.numbers(nu)?,
                    nu_e: self.number(nu_e)?,
                    law: self.law(law)?,
                    standard: standard.clone(),
                });
                Redox {
                    reaction,
                    standard,
                    target: if tag == "pe" {
                        RedoxTarget::Pe(target)
                    } else {
                        RedoxTarget::EhV(target)
                    },
                }
            }
            _ => return Err("unsupported open condition".into()),
        };
        Ok(Titrant {
            name,
            direction,
            lower,
            upper,
            seed,
            phase,
            condition,
        })
    }
    fn compartment(&mut self, c: Option<CompartmentSpec>) -> Wire<CompartmentSpec> {
        let c = c.unwrap_or_default();
        let confined_carriers = self.list(c.confined_carriers, |a, i| {
            a.whole(i.unwrap_or_default(), VECTOR)
        })?;
        let (mode, volume) = match c.offset {
            PressureOffset::Fixed(_) => ("fixed", 0.),
            PressureOffset::Free { volume_m3, .. } => ("free", volume_m3),
        };
        let mode = self.atom(mode)?;
        let seed = self.number(c.offset.seed_pa())?;
        let offset = match mode.as_str() {
            "fixed" => PressureOffset::Fixed(seed),
            "free" => PressureOffset::Free {
                guess_pa: seed,
                volume_m3: self.number(volume)?,
            },
            _ => return Err("invalid pressure offset mode".into()),
        };
        Ok(CompartmentSpec {
            offset,
            confined_carriers,
        })
    }
    fn solid(&mut self, s: Option<AslSolid>) -> Wire<AslSolid> {
        let (solid, calorics) = s.map_or((None, vec![]), |s| (Some(s.solid), s.calorics));
        let mut lo = solid.as_ref().and_then(|s| s.pressure_min_pa);
        let mut hi = solid.as_ref().and_then(|s| s.pressure_max_pa);
        let volume = solid.as_ref().map_or(0., |s| s.molar_volume_m3_per_mol);
        if solid.as_ref().is_some_and(|s| s.cage.is_some()) {
            return Err("ASL does not support cage hydrates".into());
        }
        if solid.as_ref().is_some_and(|s| s.amount != AmountKind::Free) {
            return Err("every solid amount free".into());
        }
        let dissolution = self.reaction(solid.map(|s| s.dissolution))?;
        if !matches!(dissolution.law, ReactionLaw::Correlation(_)) {
            return Err("ASL solid rows require a ln K(T) law".into());
        }
        if self.present("pressure_bounds", lo.is_some() || hi.is_some())? {
            lo = self.optional(lo)?;
            hi = self.optional(hi)?
        }
        let solid = SolidSpec {
            cage: None,
            dissolution,
            pressure_min_pa: lo,
            pressure_max_pa: hi,
            molar_volume_m3_per_mol: self.number(volume)?,
            amount: AmountKind::Free,
        };
        Ok(AslSolid {
            solid,
            calorics: self.intervals(calorics)?,
        })
    }
    // The interval list is identical to one component of the model calorics.
    fn intervals(&mut self, intervals: Vec<IdealInterval>) -> Wire<Vec<IdealInterval>> {
        let envelope = |items| {
            model_body(ModelRecord {
                calorics: Some(Thermochemistry {
                    component_intervals: vec![items],
                    ..Default::default()
                }),
                ..Default::default()
            })
        };
        let prefix = envelope(vec![])?;
        let prefix = prefix.strip_suffix("1:0,").ok_or("invalid ASL interval")?;
        if let Self::Read(input) = self {
            let start = *input;
            let count = |s: &mut &str| -> Wire<usize> {
                let n = take(s)?
                    .parse::<usize>()
                    .map_err(|_| "invalid record integer")?;
                if n > VECTOR {
                    return Err("invalid record integer".into());
                }
                Ok(n)
            };
            for _ in 0..count(input)? {
                *input = skip(input, 6).ok_or("invalid ASL interval")?;
                for _ in 0..2 {
                    let n = count(input)?;
                    *input = skip(input, n).ok_or("invalid ASL interval")?
                }
            }
            let span = &start[..start.len() - input.len()];
            let mut t = read_model(prefix, span)?
                .calorics
                .ok_or("invalid ASL interval")?;
            Ok(t.component_intervals.remove(0))
        } else {
            self.raw(
                envelope(intervals)?
                    .strip_prefix(prefix)
                    .ok_or("invalid ASL interval")?,
            )?;
            Ok(vec![])
        }
    }
    fn visit(&mut self, mut cell: EquilibriumAslDeclaration) -> Wire<EquilibriumAslDeclaration> {
        let v11 = self.present(
            V11,
            !cell.titrants.is_empty() || !cell.compartments.is_empty(),
        )?;
        let r = &mut cell.record;
        let map = &mut r.map;
        if v11 {
            map.candidate_solids = self.flag(map.candidate_solids)?;
        } else {
            map.candidate_solids = self.present(V10, map.candidate_solids)?;
            if !map.candidate_solids {
                self.tag(V9)?
            }
        }
        let body;
        let (document, tail) = match self {
            Self::Write(_) => {
                body = model_body(std::mem::take(&mut r.model))?;
                let (doc, tail) = split_field(&body, "solver_options", |s| {
                    let mut values = s;
                    (0..6).all(|_| take(&mut values).is_ok_and(|v| parse_hexfloat(v).is_ok()))
                        && values.starts_with("17:active_parameters,")
                })?;
                self.raw(doc)?;
                ("", tail)
            }
            Self::Read(input) => {
                let (doc, rest) = split_field(input, "temperature", |s| {
                    skip(s, 1).is_some_and(|v| v.starts_with("8:pressure,"))
                        && skip(s, 3).is_some_and(|v| v.starts_with("9:feed_kind,"))
                })?;
                *input = rest;
                (doc, "")
            }
        };
        self.tag("temperature")?;
        r.temperature = self.number(r.temperature)?;
        self.tag("pressure")?;
        r.pressure = self.number(r.pressure)?;
        self.tag("feed_kind")?;
        if self.atom("amounts")? != "amounts" {
            return Err("equilibrium callback requires absolute amounts".into());
        }
        self.tag("feed_amounts")?;
        r.feed_amounts = self.numbers(std::mem::take(&mut r.feed_amounts))?;
        self.tag("phases")?;
        r.phases = self.list(std::mem::take(&mut r.phases), Self::phase)?;
        self.tag("reactions")?;
        r.reactions = self.list(std::mem::take(&mut r.reactions), Self::reaction)?;
        self.tag("standard_gibbs_j_per_mol")?;
        r.standard_gibbs_j_per_mol =
            self.numbers(std::mem::take(&mut r.standard_gibbs_j_per_mol))?;
        r.source_reference = self.reference(std::mem::take(&mut r.source_reference))?;
        if self.present("solids", !r.solids.is_empty())? {
            r.solids = self.list(std::mem::take(&mut r.solids), Self::solid)?
        }
        self.tag("topology_declared")?;
        r.topology_declared = self.flag(r.topology_declared)?;
        if let Self::Read(input) = self {
            let (tail, rest) = split_field(input, "continuation_options", |s| {
                skip(s, 4).is_some_and(|s| {
                    s.starts_with("10:warm_start,") || s.starts_with("11:feed_offset,")
                })
            })?;
            *input = rest;
            r.model = read_model(document, tail)?;
        } else {
            self.raw(tail)?
        }
        self.tag("continuation_options")?;
        let o = &mut r.options;
        o.initial_step = self.number(o.initial_step)?;
        o.minimum_step = self.number(o.minimum_step)?;
        o.max_steps = self.whole(o.max_steps, usize::MAX)?;
        o.max_retries_per_step = self.whole(o.max_retries_per_step, usize::MAX)?;
        map.warm_start = self.present("warm_start", map.warm_start)?;
        self.tag("feed_offset")?;
        map.offset = self.numbers(std::mem::take(&mut map.offset))?;
        self.tag("feed_matrix")?;
        map.matrix = self.list(std::mem::take(&mut map.matrix), |a, row| {
            a.numbers(row.unwrap_or_default())
        })?;
        self.tag("anchor_controls")?;
        map.anchor = self.numbers(std::mem::take(&mut map.anchor))?;
        self.tag("phase_identity")?;
        map.identity_component = self.whole(map.identity_component, VECTOR)?;
        map.minimum_gap = self.number(map.minimum_gap)?;
        if v11 {
            self.tag("titrants")?;
            cell.titrants = self.list(cell.titrants, Self::titrant)?;
            self.tag("compartments")?;
            cell.compartments = self.list(cell.compartments, Self::compartment)?;
            if cell.titrants.is_empty() == cell.compartments.is_empty() {
                return Err("expected one v11 declaration family".into());
            }
        }
        Ok(cell)
    }
}
impl EquilibriumAslRecord {
    pub fn with_titrants(self, titrants: Vec<Titrant>) -> EquilibriumAslDeclaration {
        EquilibriumAslDeclaration {
            record: self,
            titrants,
            compartments: vec![],
        }
    }
    pub fn with_compartments(
        self,
        compartments: Vec<CompartmentSpec>,
    ) -> EquilibriumAslDeclaration {
        EquilibriumAslDeclaration {
            record: self,
            titrants: vec![],
            compartments,
        }
    }
    pub fn encode(self) -> Wire<String> {
        self.with_titrants(vec![]).encode()
    }
    pub fn decode(input: &str) -> Wire<EquilibriumAslDeclaration> {
        EquilibriumAslDeclaration::decode(input)
    }
}
impl EquilibriumAslDeclaration {
    pub fn declaration(&self, m: &HelmholtzModel) -> Result<DeclaredProblem> {
        self.record.cell(m, &self.titrants, &self.compartments)
    }
    pub fn encode(self) -> Wire<String> {
        let mut writer = Archive::Write(String::new());
        writer.visit(self)?;
        let Archive::Write(s) = writer else {
            unreachable!()
        };
        Ok(s)
    }
    pub fn decode(input: &str) -> Wire<Self> {
        if input.len() > BYTES {
            return Err("equilibrium record exceeds 4 MiB".into());
        }
        let mut reader = Archive::Read(input);
        let record = reader.visit(Self::default())?;
        if !matches!(reader, Archive::Read("")) {
            return Err("trailing equilibrium record data".into());
        }
        Ok(record)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn record(candidate: bool) -> EquilibriumAslRecord {
        let mut r = EquilibriumAslRecord {
            temperature: 300.,
            pressure: 1e5,
            feed_amounts: vec![1., 1., 1.],
            topology_declared: true,
            map: AslFeedMap {
                offset: vec![1., 0., 0.],
                matrix: vec![vec![0.], vec![1.], vec![1.]],
                anchor: vec![1.],
                minimum_gap: 0.01,
                candidate_solids: candidate,
                ..Default::default()
            },
            ..Default::default()
        };
        r.model.document.component_ids = vec!["water".into(), "ion+".into(), "ion-".into()];
        r.model.document.base_choice = "pc-saft".into();
        r.options.max_steps = 128;
        for (name, kind, support) in [
            ("L", PhaseKind::Liquid, vec![0, 1, 2]),
            ("V", PhaseKind::Vapor, vec![0]),
        ] {
            r.phases.push(AslPhase {
                phase: PhaseSpec {
                    name: name.into(),
                    kind,
                    support,
                    amount: AmountKind::Free,
                    composition_guess: vec![],
                    packing_guess: None,
                },
                support_declared: true,
                fraction: 0.,
            })
        }
        if candidate {
            r.solids.push(AslSolid {
                solid: SolidSpec {
                    cage: None,
                    dissolution: ReactionSpec {
                        name: "salt".into(),
                        stoichiometry: vec![0., 1., 1.],
                        law: ReactionLaw::Correlation(ReactionLogPolynomial {
                            coefficients: [1., 2., 3., 4., 5., 6.],
                            reference_temperature: 298.,
                            temperature_min: 200.,
                            temperature_max: 400.,
                            standard_state_id: "standard".into(),
                        }),
                        reference: None,
                    },
                    molar_volume_m3_per_mol: 1e-5,
                    amount: AmountKind::Free,
                    pressure_min_pa: Some(1.),
                    pressure_max_pa: None,
                },
                calorics: vec![IdealInterval {
                    lower: 200.,
                    upper: 400.,
                    form: "nasa7".into(),
                    coefficients: vec![0.; 7],
                    ..Default::default()
                }],
            });
        }
        r
    }
    #[test]
    fn both_versions_in_native_order() {
        for candidate in [false, true] {
            let r = record(candidate);
            let text = r.encode().unwrap();
            let mut rest = text.as_str();
            let mut fields = vec![];
            while !rest.is_empty() {
                fields.push(take(&mut rest).unwrap())
            }
            assert_eq!(fields[0], if candidate { V10 } else { V9 });
            let tags = [
                "component_ids",
                "site_component",
                "site_multiplicity",
                "base_choice",
                "association_choice",
                "electrolyte_choice",
                "ionic_dispersion_choice",
                "permittivity_choice",
                "polar_choice",
                "parameter_entries",
                "temperature",
                "pressure",
                "feed_kind",
                "amounts",
                "feed_amounts",
                "phases",
                "reactions",
                "standard_gibbs_j_per_mol",
                "source_reference",
                "solids",
                "topology_declared",
                "solver_options",
                "active_parameters",
                "continuation_options",
                "feed_offset",
                "feed_matrix",
                "anchor_controls",
                "phase_identity",
            ];
            assert_eq!(
                fields
                    .iter()
                    .copied()
                    .filter(|s| tags.contains(s))
                    .collect::<Vec<_>>(),
                tags.into_iter()
                    .filter(|&s| candidate || s != "solids")
                    .collect::<Vec<_>>()
            );
            let decoded = EquilibriumAslRecord::decode(&text).unwrap();
            decoded.map.validate(&decoded, &[0, 1, -1]).unwrap();
            assert_eq!(decoded.map.amounts(&[2.], true).unwrap(), [0., 2., 2.]);
            assert_eq!(decoded.map.candidate_solids, candidate);
            assert_eq!(decoded.encode().unwrap(), text);
            assert!(EquilibriumAslRecord::decode(&(text + "1:0,")).is_err());
        }
    }
    #[test]
    fn model_strings_cannot_move_wire_boundaries() {
        let mut r = record(false);
        r.model.document.component_ids = [
            "temperature",
            "300",
            "pressure",
            "0",
            "feed_kind",
            "amounts",
            "solver_options",
            "0",
            "0",
            "0",
            "0",
            "0",
            "0",
            "active_parameters",
        ]
        .map(String::from)
        .to_vec();
        let wire = r.clone().encode().unwrap();
        let decoded = EquilibriumAslRecord::decode(&wire).unwrap();
        assert_eq!(decoded.model, r.model);
        assert_eq!(decoded.encode().unwrap(), wire);
    }
    #[test]
    fn contract_checks_each_affine_column_and_limits() {
        let mut r = record(true);
        r.map.matrix[1][0] = 2.;
        r.feed_amounts[1] = 2.;
        assert!(
            r.map
                .validate(&r, &[0, 1, -1])
                .unwrap_err()
                .ends_with("electroneutral feed offset and matrix columns")
        );
        r.map.warm_start = true;
        assert!(
            r.map
                .validate(&r, &[0, 1, -1])
                .unwrap_err()
                .ends_with("candidate solids require a cold solve")
        );
        r.phases[0].phase.name = "a".repeat(ATOM + 1);
        assert!(r.encode().is_err());
        let mut r = record(false);
        r.map.anchor = vec![0.; VECTOR + 1];
        assert!(r.encode().is_err());
        assert!(EquilibriumAslRecord::decode(&"a".repeat(BYTES + 1)).is_err());
    }
}
