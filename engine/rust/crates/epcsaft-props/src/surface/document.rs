//! Ordered explicit declarations. Index order here is independent of native slot order.
use super::DomainBounds;
use crate::{
    ActiveParameter, HelmholtzModel, ThermochemistryRecord,
    parameters::{
        ParameterFamily as F, admit_structure, excluded, invalid, positive, require,
        validate_bimsa, verify_slots,
    },
};
use epcsaft_core::{
    Failure, Parameters, numerical_policy::SolverOptions, parameters::*,
    physical_constants::GAS_CONSTANT_J_PER_MOL_K,
};
use epcsaft_eos::ideal;
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

type Result<T> = std::result::Result<T, Failure>;
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ParameterEntry {
    pub identity: String,
    pub field: String,
    pub index: Vec<usize>,
    pub magnitude: f64,
    pub unit: String,
}
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ParameterDocument {
    pub component_ids: Vec<String>,
    pub site_ids: Vec<String>,
    pub site_component: Vec<i32>,
    pub site_multiplicity: Vec<i32>,
    pub base_choice: String,
    pub association_choice: String,
    pub electrolyte_choice: String,
    pub ionic_dispersion_choice: String,
    pub permittivity_choice: String,
    pub polar_choice: String,
    pub association_volume_scale: Option<String>,
    pub dipole_chain_policy: Option<String>,
    pub entries: Vec<ParameterEntry>,
}
impl ParameterDocument {
    pub fn model(
        &self,
        active: Vec<ActiveParameter>,
        thermal: Option<ThermochemistryRecord>,
        options: SolverOptions,
        domains: Option<DomainBounds>,
    ) -> Result<HelmholtzModel> {
        HelmholtzModel::with_records(
            build_parameters(self)?,
            active,
            thermal,
            options,
            domains.map(|d| Arc::new(d) as _),
        )
    }
}
impl HelmholtzModel {
    pub fn domains(&self) -> Option<&DomainBounds> {
        self.domain_record()?.downcast_ref()
    }
}

pub fn prepare_thermochemistry(
    mut record: ThermochemistryRecord,
    source_gas_constant: f64,
) -> Result<ThermochemistryRecord> {
    require(positive(source_gas_constant), "invalid source gas constant")?;
    let scale = source_gas_constant / GAS_CONSTANT_J_PER_MOL_K;
    require(
        !record.component_intervals.is_empty(),
        "empty thermochemistry record",
    )?;
    for intervals in &mut record.component_intervals {
        ideal::validate_intervals(intervals)?;
        for interval in intervals {
            let ideal::Form::DimensionlessNine(a) = &mut interval.correlation.form else {
                return Err(invalid("thermochemistry packet interval is not NASA9"));
            };
            for c in a {
                *c *= scale;
            }
        }
    }
    Ok(record)
}
const ONE: &str = "dimensionless";
const K: &str = "kelvin";
const LENGTH: &str = "angstrom";
const MIX_UNIT: &str = "kilogram ** 0.5 / mole ** 0.5";
impl ParameterEntry {
    fn id(&self) -> &str {
        if self.identity.is_empty() {
            &self.field
        } else {
            &self.identity
        }
    }

    fn factor(&self, unit: &str) -> Result<f64> {
        match (unit, self.unit.as_str()) {
            ("molar mass", "gram / mole") | ("liter / mole", "liter / mole") => Ok(1e-3),
            ("molar mass", "kilogram / mole" | "kg / mol") => Ok(1.),
            (a, b) if a == b && a != "molar mass" && !a.is_empty() => Ok(1.),
            _ => Err(invalid(format!(
                "unit {} for {}: expected {unit}",
                self.unit,
                self.id()
            ))),
        }
    }
    fn value(&self, unit: &str) -> Result<f64> {
        Ok(self.magnitude * self.factor(unit)?)
    }
}
fn kelvin(power: i32) -> String {
    if power == 0 {
        return ONE.into();
    }
    let mut unit = if power < 0 { "1 / kelvin" } else { K }.to_string();
    if power.abs() != 1 {
        unit += &format!(" ** {}", power.abs())
    }
    unit
}

type Index = Vec<usize>;
type Rows<'a> = BTreeMap<&'a str, BTreeMap<Index, &'a ParameterEntry>>;
fn fixed_rows<'a>(d: &'a ParameterDocument, prefix: &str) -> Result<Rows<'a>> {
    let mut rows = Rows::new();
    for e in &d.entries {
        if let Some(field) = e.field.strip_prefix(prefix)
            && rows
                .entry(field)
                .or_default()
                .insert(e.index.clone(), e)
                .is_some()
        {
            return Err(invalid(format!(
                "duplicate {} entry {}",
                if prefix == "group_" {
                    "group"
                } else {
                    "charge graph"
                },
                e.id()
            )));
        }
    }
    Ok(rows)
}
fn take(rows: &mut Rows, name: &str, ix: &[usize], unit: &str) -> Result<f64> {
    rows.get_mut(name)
        .and_then(|r| r.remove(ix))
        .ok_or_else(|| invalid(format!("missing {name}")))?
        .value(unit)
}
fn groups(d: &ParameterDocument) -> Result<Option<Arc<SegmentGroups>>> {
    let mut rows = fixed_rows(d, "group_")?;
    if rows.is_empty() {
        return Ok(None);
    }
    let mut g = SegmentGroups::default();
    for (ix, e) in rows.remove("m").unwrap_or_default() {
        require(
            ix.len() == 2 && ix[0] == g.rows.len(),
            "invalid group row index",
        )?;
        let occurrences = take(&mut rows, "occurrences", &ix, ONE)?;
        require(
            occurrences > 0. && occurrences <= i32::MAX as f64 && occurrences.fract() == 0.,
            "invalid group occurrences",
        )?;
        g.rows.push(SegmentRow {
            component: ix[1],
            m: e.value(ONE)?,
            sigma: take(&mut rows, "sigma", &ix, LENGTH)?,
            epsilon: take(&mut rows, "epsilon", &ix, K)?,
            dipole: take(&mut rows, "dipole", &ix, "debye")?,
            occurrences: occurrences as usize,
        });
    }
    for (ix, e) in rows.remove("bond").unwrap_or_default() {
        require(ix.len() == 2, "invalid group bond index")?;
        g.bonds.push(SegmentBond {
            first: ix[0],
            second: ix[1],
            count: e.value(ONE)?,
        });
    }
    require(
        take(&mut rows, "bond_count", &[], ONE)? == g.bonds.len() as f64,
        "incomplete group bonds",
    )?;
    for (ix, e) in rows.remove("k").unwrap_or_default() {
        require(ix.len() == 2, "invalid group pair index")?;
        g.pairs.insert(
            (ix[0], ix[1]),
            SegmentPair {
                k: e.value(ONE)?,
                l: take(&mut rows, "l", &ix, ONE)?,
            },
        );
    }
    if rows.contains_key("phi") {
        for i in 0..d.component_ids.len() {
            g.phi.push(take(&mut rows, "phi", &[i], ONE)?)
        }
    }
    g.site_rows = vec![g.rows.len(); d.site_component.len()];
    for (ix, e) in rows.remove("site").unwrap_or_default() {
        require(
            ix.len() == 2
                && ix[0] < g.site_rows.len()
                && ix[1] < g.rows.len()
                && g.site_rows[ix[0]] == g.rows.len()
                && e.value(ONE)? == 1.,
            "invalid group site index",
        )?;
        g.site_rows[ix[0]] = ix[1];
    }
    require(
        rows.values().all(BTreeMap::is_empty),
        "unconsumed group field",
    )?;
    Ok(Some(Arc::new(g)))
}
fn graph(d: &ParameterDocument) -> Result<Option<Arc<ChargeGraph>>> {
    let mut rows = fixed_rows(d, "charge_graph_")?;
    if rows.is_empty() {
        return Ok(None);
    }
    let energy = match take(&mut rows, "energy", &[], ONE)? {
        0. => ChargeEnergy::FormFactorOnly,
        1. => ChargeEnergy::ChargedHardChain,
        _ => {
            return Err(invalid(
                "unsupported charge graph energy or finite-k overlap",
            ));
        }
    };
    require(
        take(&mut rows, "polarization", &[], ONE)? == 0.
            && take(&mut rows, "self_energy", &[], ONE)? == 0.,
        "unsupported graph polarization or self-energy",
    )?;
    let mut g = ChargeGraph {
        energy,
        chains: vec![],
    };
    for (ix, e) in rows.remove("denominator").unwrap_or_default() {
        require(
            ix.len() == 2 && ix[0] == g.chains.len(),
            "invalid charge graph chain",
        )?;
        g.chains.push(ChargeChain {
            component: ix[1],
            denominator: e.value(ONE)?,
            ..Default::default()
        });
    }
    for (ix, e) in rows.remove("numerator").unwrap_or_default() {
        require(
            ix.len() == 3 && ix[0] < g.chains.len(),
            "invalid charge center index",
        )?;
        let chain = &mut g.chains[ix[0]];
        require(ix[1] == chain.centers.len(), "charge center order")?;
        let width = rows
            .get_mut("width")
            .and_then(|r| r.remove(&ix))
            .map(|e| e.value(LENGTH))
            .transpose()?;
        chain.centers.push(ChargeCenter {
            row: ix[2],
            numerator: e.value(ONE)?,
            gaussian_width: width,
        });
        if ix[1] != 0 {
            chain.links.push(ChargeLink {
                length: take(&mut rows, "length", &[ix[0], ix[1] - 1, ix[1]], LENGTH)?,
                charged_bond: None,
            })
        }
    }
    for (ix, e) in rows.remove("bond").unwrap_or_default() {
        require(
            ix.len() == 4 && ix[0] < g.chains.len() && ix[1] < g.chains[ix[0]].links.len(),
            "invalid charged bond index",
        )?;
        let bond = &mut g.chains[ix[0]].links[ix[1]].charged_bond;
        require(bond.is_none(), "duplicate physical charged bond")?;
        *bond = Some(SegmentBond {
            first: ix[2],
            second: ix[3],
            count: e.value(ONE)?,
        });
    }
    require(
        rows.values().all(BTreeMap::is_empty),
        "unconsumed charge graph field",
    )?;
    Ok(Some(Arc::new(g)))
}

fn choices(d: &ParameterDocument) -> Result<FixedParameters> {
    use ElectrolyteForm as E;
    use PermittivityForm as V;
    use PolarFamily as P;
    let mut f = FixedParameters {
        groups: groups(d)?,
        charge_graph: graph(d)?,
        ..Default::default()
    };
    f.ideal_gas = match d.base_choice.as_str() {
        "ideal-gas" => true,
        "pc-saft" => false,
        _ => return Err(invalid("unknown base choice")),
    };
    let n = d.component_ids.len();
    let s = d.site_component.len();
    require(
        d.site_multiplicity.len() == s
            && (d.site_ids.is_empty() || d.site_ids.len() == s)
            && d.site_component.iter().all(|&i| (i as usize) < n)
            && d.site_multiplicity.iter().all(|&m| m > 0),
        "invalid site structural lists",
    )?;
    require(
        d.association_choice == "general-site" || d.association_choice == "none" && s == 0,
        "invalid association choice or topology",
    )?;
    if let Some(scale) = &d.association_volume_scale {
        f.association_volume_scale = match scale.as_str() {
            "diameter-cubed" => AssociationVolumeScale::DiameterCubed,
            "sigma-cubed" => AssociationVolumeScale::SigmaCubed,
            _ => return Err(invalid(format!("unknown association_volume_scale {scale}"))),
        };
        require(
            !f.ideal_gas && d.association_choice == "general-site",
            "association_volume_scale requires general-site association",
        )?;
    }
    f.electrolyte_form = match d.electrolyte_choice.as_str() {
        "none" => Declared::default(),
        "fully-dissociated-debye-huckel" => E::Screening.into(),
        "born" => E::ScreeningCharging.into(),
        "msa" => E::Msa.into(),
        "msa-born" => E::MsaCharging.into(),
        "symmetric-bimsa" => E::SymmetricBiMsa.into(),
        _ => return Err(invalid("unknown electrolyte choice")),
    };
    f.ionic_dispersion = match d.ionic_dispersion_choice.as_str() {
        "" => Declared::default(),
        "all-ion-pairs" => IonicDispersion::AllIonPairs.into(),
        "exclude-same-sign-ion-pairs" => IonicDispersion::ExcludeSameSign.into(),
        _ => return Err(invalid("unknown ionic_dispersion choice")),
    };
    require(
        f.electrolyte_form.declared() == f.ionic_dispersion.declared(),
        "missing or unconsumed model/electrolyte/ionic_dispersion",
    )?;
    f.permittivity_form = match d.permittivity_choice.as_str() {
        "none" => Declared::default(),
        "solvent-only" | "ion-fraction-suppression" | "ion-specific-suppression" => {
            V::IonSuppression.into()
        }
        "solvent-mole-weighting" => V::SolventMoleWeighting.into(),
        "solvent-volume-weighting" => V::SolventVolumeWeighting.into(),
        "solvent-volume-weighting-ion-specific-suppression" => {
            V::SolventVolumeWeightingIonSuppression.into()
        }
        "full-species-mole-weighting" => V::FullSpeciesMoleWeighting.into(),
        "component-permittivity-mixing" => V::ComponentMixing.into(),
        "solvent-density-temperature" => V::DensityTemperature.into(),
        "solvent-density-temperature-arithmetic" => V::DensityTemperatureArithmetic.into(),
        "solvent-density-temperature-ion-specific-suppression" => {
            V::DensityTemperatureIonSuppression.into()
        }
        "solvent-density-temperature-ion-specific-susceptibility-suppression" => {
            V::DensityTemperatureSusceptibilitySuppression.into()
        }
        "local-field-density" => V::LocalFieldDensity.into(),
        "local-field-density-ion-suppression" => V::LocalFieldDensityIonSuppression.into(),
        "dipolar-perturbation" => V::DipolarPerturbation.into(),
        _ => return Err(invalid("unknown permittivity choice")),
    };
    f.polar_family = match d.polar_choice.as_str() {
        "" => Declared::default(),
        "none" => P::None.into(),
        "dipole-dipole" => P::DipoleDipole.into(),
        "quadrupole-quadrupole" => P::QuadrupoleQuadrupole.into(),
        "dipole-quadrupole" => P::DipoleQuadrupole.into(),
        _ => return Err(invalid("unknown polar choice")),
    };
    let combined = f.polar_family.is(P::DipoleQuadrupole);
    let dipole = combined || f.polar_family.is(P::DipoleDipole);
    if let Some(policy) = &d.dipole_chain_policy {
        require(dipole, "unconsumed dipole_chain_policy")?;
        f.dipole_chain_policy = match policy.as_str() {
            "require-at-most-two" => DipoleChainPolicy::RequireAtMostTwo,
            "cap-mixed-at-two" => DipoleChainPolicy::CapMixedAtTwo,
            _ => return Err(invalid("unknown dipole_chain_policy")),
        };
    } else {
        require(!combined, "dipole-quadrupole requires dipole_chain_policy")?
    }
    require(
        !combined || !f.electrolyte_form.declared(),
        "dipole-quadrupole requires neutral residual model",
    )?;
    require(
        !f.ideal_gas
            || d.association_choice == "none"
                && !f.electrolyte_form.declared()
                && !f.permittivity_form.declared()
                && !dipole
                && !f.polar_family.is(P::QuadrupoleQuadrupole),
        "ideal-gas has unconsumed residual families or sites",
    )?;
    f.site_component = d.site_component.clone();
    f.site_multiplicity = d.site_multiplicity.clone();
    f.site_ids = d.site_ids.clone();
    f.association_active = vec![0; s * s];
    f.charge_number = vec![0; n];
    if !f.ideal_gas {
        f.molecular_ion = vec![0; n]
    }
    let volume = volume_weighted_permittivity(f.permittivity_form);
    f.permittivity_solvent_normalized = volume;
    if volume || f.permittivity_form.is(V::SolventMoleWeighting) {
        f.permittivity_solvent = vec![0; n]
    }
    Ok(f)
}
#[derive(Clone, Copy, PartialEq, Eq)]
enum Shape {
    Component,
    Pair,
    Edge,
    Global,
    Site,
    Weight,
    Loading,
    Cation,
    Sigma,
    Reciprocal,
    Term,
    Slope,
    Combining,
    Mixing,
    Triple,
    Polynomial,
}
use Shape::*;
#[derive(Clone, Copy)]
enum Target {
    Family(F),
    Values(fn(&mut FixedParameters) -> &mut Vec<f64>),
    Integers(fn(&mut FixedParameters) -> &mut Vec<i32>),
    Scalar(fn(&mut FixedParameters) -> &mut f64),
    Marker,
}
use Target::*;
#[derive(Clone, Copy)]
enum Range {
    Any,
    Nonnegative,
    Positive,
    Flag,
    One,
}
use Range::*;
#[derive(Clone, Copy)]
struct Usage(u8, u8, Range);
const NEUTRAL: u8 = 1;
const SIMPLE: u8 = 2;
const MOLECULAR: u8 = 4;
const CHARGED: u8 = SIMPLE | MOLECULAR;
const ALL: u8 = NEUTRAL | CHARGED;
const VOLUME_CORRECTION: i32 = TemperatureLaw::AssociationVolume as i32 + 1;
const ENERGY_CORRECTION: i32 = VOLUME_CORRECTION + 1;
const MIX_SLOPE: i32 = ENERGY_CORRECTION + 1;
use TemperatureLaw as Law;
struct Field {
    name: &'static str,
    shape: Shape,
    unit: &'static str,
    target: Target,
    usage: Usage,
    law: i32,
}
fn schema(d: &ParameterDocument, f: &FixedParameters) -> Vec<Field> {
    use PermittivityForm as V;
    let form = f.permittivity_form;
    let born = has_charging(f.electrolyte_form);
    let local = local_field_permittivity(form);
    let density = density_temperature_permittivity(form);
    let dipolar = form.is(V::DipolarPerturbation);
    let volume = volume_weighted_permittivity(form);
    let mixed_suppression = form.is(V::SolventVolumeWeightingIonSuppression);
    let mole = form.is(V::SolventMoleWeighting);
    let combined = f.polar_family.is(PolarFamily::DipoleQuadrupole);
    let dipole = combined || f.polar_family.is(PolarFamily::DipoleDipole);
    let quad = combined || f.polar_family.is(PolarFamily::QuadrupoleQuadrupole);
    let optional = Usage(0, ALL, Any);
    let required = Usage(ALL, ALL, Any);
    let forbidden = Usage(0, 0, Any);
    let neutral_mass = Usage(NEUTRAL, ALL, Any);
    let ion = Usage(CHARGED, ALL, Any);
    let packing = Usage(SIMPLE, NEUTRAL | SIMPLE, Any);
    let solvent = Usage(NEUTRAL, NEUTRAL, Any);
    let polar = Usage(ALL, ALL, Nonnegative);
    let member = Usage(0, ALL, One);
    let boolean = Usage(0, ALL, Flag);
    let normalization = Usage(ALL, ALL, Flag);
    let positive = Usage(ALL, ALL, Positive);
    let suppression = match d.permittivity_choice.as_str() {
        "ion-fraction-suppression" => optional,
        "ion-specific-suppression" => ion,
        _ if density_temperature_ion_suppression(form) => Usage(CHARGED, CHARGED, Any),
        _ => forbidden,
    };
    let dielectric = if density || dipolar || local {
        forbidden
    } else {
        optional
    };
    let perturbation = if dipolar { required } else { forbidden };
    let born_input = if born && !local { required } else { forbidden };
    let optical = if local { optional } else { forbidden };
    let orientation = if local {
        Usage(0, NEUTRAL, Any)
    } else {
        forbidden
    };
    let shell = if local && born {
        Usage(0, ALL, Nonnegative)
    } else {
        forbidden
    };
    let msa_diameter = if msa_screening(f.electrolyte_form)
        && d.entries.iter().any(|e| e.field == "msa_diameter")
    {
        Usage(CHARGED, CHARGED, Positive)
    } else {
        forbidden
    };
    let molecular_geometry = if f.groups.is_some() {
        forbidden
    } else {
        required
    };
    let molecular_pair = if f.groups.is_some() {
        forbidden
    } else {
        optional
    };
    let field = |name, shape, unit, target, usage, law| Field {
        name,
        shape,
        unit,
        target,
        usage,
        law,
    };
    vec![
        field(
            "charge_number",
            Component,
            if f.ideal_gas {
                ONE
            } else {
                "elementary-charge"
            },
            Integers(|f| &mut f.charge_number),
            if f.ideal_gas { optional } else { required },
            -1,
        ),
        field(
            "molar_mass",
            Component,
            "molar mass",
            Values(|f| &mut f.molar_mass_kg_per_mol),
            if f.ideal_gas { optional } else { neutral_mass },
            -1,
        ),
        field(
            "charged_molecule_ion",
            Component,
            ONE,
            Integers(|f| &mut f.molecular_ion),
            Usage(0, CHARGED, One),
            -1,
        ),
        field(
            "segment_count",
            Component,
            ONE,
            Family(F::SegmentCount),
            molecular_geometry,
            -1,
        ),
        field(
            "sigma_constant",
            Component,
            LENGTH,
            Family(F::SigmaConstant),
            molecular_geometry,
            -1,
        ),
        field(
            "dispersion_energy_over_k",
            Component,
            K,
            Family(F::DispersionEnergyOverK),
            molecular_geometry,
            -1,
        ),
        field(
            "packing_diameter",
            Component,
            LENGTH,
            Family(F::PackingDiameter),
            packing,
            -1,
        ),
        field(
            "debye_huckel_diameter",
            Component,
            LENGTH,
            Family(F::DebyeHuckelDiameter),
            if msa_screening(f.electrolyte_form) {
                optional
            } else {
                ion
            },
            -1,
        ),
        field(
            "born_diameter",
            Component,
            LENGTH,
            Family(F::BornDiameter),
            if local && born {
                Usage(CHARGED, CHARGED, Positive)
            } else {
                if born { ion } else { forbidden }
            },
            -1,
        ),
        field(
            "msa_diameter",
            Component,
            LENGTH,
            Family(F::MsaDiameter),
            msa_diameter,
            -1,
        ),
        field(
            "solvation_factor",
            Component,
            ONE,
            Values(|f| &mut f.solvation_factor),
            born_input,
            -1,
        ),
        field(
            "born_solvent",
            Component,
            ONE,
            Integers(|f| &mut f.charging_solvation_membership),
            if born && !local { boolean } else { forbidden },
            -1,
        ),
        field(
            "ion_suppression_coefficient",
            Component,
            ONE,
            Family(F::IonSuppressionCoefficient),
            suppression,
            -1,
        ),
        field(
            "ion_solvent_suppression_coefficient",
            Pair,
            ONE,
            if mixed_suppression {
                Values(|f| &mut f.ion_solvent_suppression_coefficient)
            } else {
                Marker
            },
            if mixed_suppression {
                optional
            } else {
                forbidden
            },
            -1,
        ),
        field(
            "relative_permittivity",
            Component,
            ONE,
            Values(|f| &mut f.relative_permittivity),
            dielectric,
            -1,
        ),
        field(
            "permittivity_reference_temperature",
            Component,
            K,
            Values(|f| &mut f.permittivity_reference_temperature_k),
            dielectric,
            -1,
        ),
        field(
            "solvent_molar_volume",
            Component,
            "liter / mole",
            if volume {
                Values(|f| &mut f.solvent_molar_volume_m3_per_mol)
            } else {
                Marker
            },
            if volume { optional } else { forbidden },
            -1,
        ),
        field(
            "permittivity_solvent",
            Component,
            ONE,
            Integers(|f| &mut f.permittivity_solvent),
            if mole { member } else { forbidden },
            -1,
        ),
        field(
            "permittivity_normalization",
            Global,
            ONE,
            Marker,
            if mole { normalization } else { forbidden },
            -1,
        ),
        field(
            "solvent_volume_reference_temperature",
            Global,
            K,
            Marker,
            if volume { positive } else { forbidden },
            -1,
        ),
        field(
            "solvent_volume_reference_pressure",
            Global,
            "pascal",
            Marker,
            if volume { positive } else { forbidden },
            -1,
        ),
        field(
            "dielectric_volume",
            Component,
            "liter / mole",
            Family(F::DielectricVolume),
            if density { solvent } else { forbidden },
            -1,
        ),
        field(
            "dielectric_temperature",
            Component,
            K,
            Family(F::DielectricTemperature),
            if density { solvent } else { forbidden },
            -1,
        ),
        field(
            "dipole_scaling",
            Component,
            "debye ** 2",
            Values(|f| &mut f.dipole_scaling_dipole_unit2),
            perturbation,
            -1,
        ),
        field(
            "polarizability_scaling",
            Component,
            "angstrom ** 3",
            Values(|f| &mut f.polarizability_scaling_angstrom3),
            perturbation,
            -1,
        ),
        field(
            "correlation_integral_parameter",
            Component,
            ONE,
            Values(|f| &mut f.correlation_integral_parameter),
            perturbation,
            -1,
        ),
        field(
            "dipole_count",
            Component,
            ONE,
            if dipole {
                Values(|f| &mut f.dipole_count)
            } else {
                Marker
            },
            if dipole && f.groups.is_none() {
                polar
            } else {
                forbidden
            },
            -1,
        ),
        field(
            "dipole_moment",
            Component,
            "debye",
            if dipole {
                Family(F::DipoleMoment)
            } else {
                Marker
            },
            if dipole && f.groups.is_none() {
                polar
            } else {
                forbidden
            },
            -1,
        ),
        field(
            "quadrupole_count",
            Component,
            ONE,
            if quad {
                Values(|f| &mut f.quadrupole_count)
            } else {
                Marker
            },
            if quad { polar } else { forbidden },
            -1,
        ),
        field(
            "quadrupole_moment",
            Component,
            "debye * angstrom",
            if quad {
                Family(F::QuadrupoleMoment)
            } else {
                Marker
            },
            if quad { polar } else { forbidden },
            -1,
        ),
        field(
            "local_field_reduction",
            Global,
            ONE,
            Marker,
            if local { required } else { forbidden },
            -1,
        ),
        field(
            "local_field_orientation_law",
            Component,
            ONE,
            Marker,
            if local { required } else { forbidden },
            -1,
        ),
        field(
            "local_field_dipole",
            Component,
            "coulomb * meter",
            Values(|f| &mut f.local_field_dipole),
            orientation,
            -1,
        ),
        field(
            "local_field_polarizability",
            Component,
            "coulomb ** 2 * meter ** 2 / joule",
            Values(|f| &mut f.local_field_polarizability),
            if local {
                Usage(ALL, ALL, Nonnegative)
            } else {
                forbidden
            },
            -1,
        ),
        field(
            "local_field_reducing_volume",
            Component,
            "liter / mole",
            Values(|f| &mut f.local_field_reducing_volume),
            orientation,
            -1,
        ),
        field(
            "local_field_b",
            Component,
            ONE,
            Values(|f| &mut f.local_field_b),
            orientation,
            -1,
        ),
        field(
            "local_field_d",
            Component,
            ONE,
            Values(|f| &mut f.local_field_d),
            orientation,
            -1,
        ),
        field(
            "local_field_e",
            Component,
            ONE,
            Values(|f| &mut f.local_field_e),
            orientation,
            -1,
        ),
        field(
            "local_field_reference_temperature",
            Component,
            K,
            Values(|f| &mut f.local_field_reference_temperature),
            orientation,
            -1,
        ),
        field(
            "local_field_cross_even",
            Pair,
            ONE,
            Values(|f| &mut f.local_field_cross_even),
            optical,
            -1,
        ),
        field(
            "local_field_cross_odd",
            Pair,
            ONE,
            Values(|f| &mut f.local_field_cross_odd),
            optical,
            -1,
        ),
        field(
            "local_field_suppression_volume",
            Pair,
            "liter / mole",
            Values(|f| &mut f.local_field_suppression_volume),
            if local_field_ion_suppression(form) {
                Usage(0, ALL, Nonnegative)
            } else {
                forbidden
            },
            -1,
        ),
        field(
            "born_work_form",
            Global,
            ONE,
            Marker,
            if local && born { required } else { forbidden },
            -1,
        ),
        field(
            "born_shell_loading_volume",
            Pair,
            "liter / mole",
            Values(|f| &mut f.charging_shell_loading_volume),
            shell,
            -1,
        ),
        field(
            "born_shell_thickness",
            Pair,
            ONE,
            Values(|f| &mut f.charging_shell_thickness),
            shell,
            -1,
        ),
        field(
            "born_shell_dielectric_fraction",
            Global,
            ONE,
            Scalar(|f| &mut f.charging_shell_dielectric_fraction),
            shell,
            -1,
        ),
        field(
            "born_c_shell",
            Global,
            ONE,
            Scalar(|f| &mut f.charging_c_shell),
            born_input,
            -1,
        ),
        field(
            "born_c_dielectric",
            Global,
            ONE,
            Family(F::BornCDielectric),
            born_input,
            -1,
        ),
        field(
            "ionic_region_relative_permittivity",
            Global,
            ONE,
            Family(F::IonicRegionRelativePermittivity),
            born_input,
            -1,
        ),
        field(
            "k_ij",
            Pair,
            ONE,
            Family(F::Kij),
            molecular_pair,
            Law::Kij as i32,
        ),
        field(
            "k_ij_qq",
            Pair,
            ONE,
            Family(F::KijQQ),
            if quad { optional } else { forbidden },
            -1,
        ),
        field(
            "k_ij_mu_q",
            Pair,
            ONE,
            Family(F::KijMuQ),
            if combined { optional } else { forbidden },
            -1,
        ),
        field(
            "l_ij",
            Pair,
            ONE,
            Family(F::Lij),
            molecular_pair,
            Law::Lij as i32,
        ),
        field(
            "k_ij_complement",
            Pair,
            "",
            Marker,
            optional,
            Law::KijComplement as i32,
        ),
        field(
            "k_ij_reciprocal_temperature_slope",
            Pair,
            K,
            Family(F::KijReciprocalTemperatureSlope),
            molecular_pair,
            -1,
        ),
        field(
            "k_ij_reference_temperature",
            Pair,
            K,
            Values(|f| &mut f.k_ij_reference_temperature_k),
            molecular_pair,
            -1,
        ),
        field("no_cross_association", Pair, ONE, Marker, optional, -1),
        field(
            "association_energy_over_k",
            Edge,
            K,
            Family(F::AssociationEnergyOverK),
            optional,
            Law::AssociationEnergyOverK as i32,
        ),
        field(
            "contact_distance",
            Edge,
            LENGTH,
            Family(F::ContactDistance),
            Usage(0, ALL, Positive),
            -1,
        ),
        field(
            "association_volume",
            Edge,
            ONE,
            Family(F::AssociationVolume),
            optional,
            Law::AssociationVolume as i32,
        ),
        field(
            "association_volume_correction",
            Edge,
            ONE,
            Family(F::TemperatureLawCoefficient),
            optional,
            VOLUME_CORRECTION,
        ),
        field(
            "association_energy_correction",
            Edge,
            ONE,
            Family(F::TemperatureLawCoefficient),
            optional,
            ENERGY_CORRECTION,
        ),
        field(
            "association_combining_rule",
            Combining,
            "",
            Marker,
            optional,
            -1,
        ),
        field("association_site_role", Site, ONE, Marker, optional, -1),
        field(
            "site_pathway",
            Site,
            ONE,
            Integers(|f| &mut f.site_pathway),
            optional,
            -1,
        ),
        field(
            "site_correction",
            Site,
            ONE,
            Integers(|f| &mut f.site_correction),
            optional,
            -1,
        ),
        field("pathway_loading", Loading, ONE, Marker, optional, -1),
        field(
            "pathway_weight",
            Weight,
            ONE,
            Family(F::PathwayWeight),
            optional,
            -1,
        ),
        field("ion_mixing_kernel", Mixing, ONE, Marker, optional, -1),
        field("ion_mixing_contact", Mixing, ONE, Marker, optional, -1),
        field(
            "ion_mixing_electrostatic",
            Mixing,
            ONE,
            Marker,
            optional,
            -1,
        ),
        field(
            "ion_mixing_reference_density",
            Mixing,
            "kilogram / meter ** 3",
            Marker,
            optional,
            -1,
        ),
        field(
            "ion_mixing_reference_packing",
            Mixing,
            ONE,
            Marker,
            optional,
            -1,
        ),
        field(
            "ion_mixing_additional_solvent",
            Mixing,
            ONE,
            Marker,
            optional,
            -1,
        ),
        field(
            "ion_pair_mixing",
            Mixing,
            "kilogram / mole",
            Family(F::CationPairMixing),
            optional,
            -1,
        ),
        field(
            "ion_triple_mixing",
            Triple,
            "kilogram ** 2 / mole ** 2",
            Family(F::CationTripleMixing),
            optional,
            -1,
        ),
        field("ion_mixing", Cation, ONE, Marker, optional, -1),
        field("ion_mixing_solvent", Cation, ONE, Marker, optional, -1),
        field(
            "mixing_a_phi",
            Cation,
            MIX_UNIT,
            Family(F::TemperatureLawCoefficient),
            optional,
            MIX_SLOPE,
        ),
        field(
            "cation_pair_mixing",
            Cation,
            "kilogram / mole",
            Family(F::CationPairMixing),
            optional,
            -1,
        ),
        field(
            "cation_triple_mixing",
            Cation,
            "kilogram ** 2 / mole ** 2",
            Family(F::CationTripleMixing),
            optional,
            -1,
        ),
        field(
            "sigma_term_amplitude",
            Sigma,
            LENGTH,
            Family(F::SigmaTermAmplitude),
            optional,
            -1,
        ),
        field(
            "sigma_term_exponent",
            Sigma,
            "1 / kelvin",
            Values(|f| &mut f.sigma_term_exponent),
            optional,
            -1,
        ),
        field(
            "permittivity_term_coefficient",
            Polynomial,
            "",
            Family(F::PermittivityTermCoefficient),
            dielectric,
            -1,
        ),
        field(
            "permittivity_reciprocal_temperature_coefficient",
            Reciprocal,
            K,
            Family(F::PermittivityTermCoefficient),
            dielectric,
            -1,
        ),
        field(
            "temperature_law_coefficient",
            Term,
            "",
            Family(F::TemperatureLawCoefficient),
            optional,
            -1,
        ),
        field(
            "temperature_law_reciprocal_slope",
            Slope,
            K,
            Family(F::TemperatureLawCoefficient),
            optional,
            -1,
        ),
    ]
}

impl Shape {
    fn size(self, n: usize, s: usize) -> usize {
        match self {
            Component => n,
            Pair => n * n,
            Edge => s * s,
            Global => 1,
            Site => s,
            Weight => 3,
            _ => 0,
        }
    }
    fn bounds(self, n: usize, s: usize, count: usize) -> Vec<usize> {
        match self {
            Component => vec![n],
            Pair | Loading => vec![n; 2],
            Edge => vec![s; 2],
            Global => vec![],
            Site => vec![s],
            Weight => vec![3],
            Cation | Triple => vec![n; 4],
            Sigma | Reciprocal => vec![count, n],
            Term => vec![count, 4],
            Slope => vec![count],
            Combining => vec![s; 6],
            Mixing => vec![n; 3],
            Polynomial => vec![count, n, i32::MAX as usize + 1],
        }
    }
}
#[derive(Default)]
struct MixingSlots<'a> {
    legacy: bool,
    pair: usize,
    first: usize,
    counters: BTreeMap<&'a str, usize>,
}
type Owners = BTreeMap<(i32, usize), i32>;
type Laws = BTreeMap<usize, (i32, f64)>;
#[derive(Default)]
struct Declarations<'a> {
    laws: Laws,
    owners: Owners,
    cations: BTreeMap<(&'a str, &'a str), MixingSlots<'a>>,
    intercepts: BTreeMap<usize, usize>,
    identities: BTreeSet<&'a str>,
    mixing_ids: BTreeSet<&'a str>,
}
struct Visit<'a> {
    entry: &'a ParameterEntry,
    field: &'a Field,
    ix: Index,
    slot: usize,
    reverse: usize,
    swapped: bool,
    law: bool,
    shared: bool,
}
impl<'a> Visit<'a> {
    fn new(
        entry: &'a ParameterEntry,
        field: &'a Field,
        d: &ParameterDocument,
        f: &FixedParameters,
    ) -> Result<Self> {
        let n = d.component_ids.len();
        let s = d.site_component.len();
        let law = entry.field != field.name;
        let declaration = law || field.law >= VOLUME_CORRECTION;
        let shared = field.name == "ion_suppression_coefficient" && entry.index.is_empty();
        if field.usage.1 == 0 || shared && density_temperature_ion_suppression(f.permittivity_form)
        {
            return Err(invalid(format!("unconsumed {}", entry.id())));
        }
        let shape = if shared { Global } else { field.shape };
        let bounds = shape.bounds(n, s, d.entries.len());
        let mut ix = entry.index.clone();
        if ix.len() != bounds.len() + usize::from(declaration) {
            return Err(invalid(format!("invalid index for {}", entry.id())));
        }
        if declaration {
            require(ix.remove(0) <= i32::MAX as usize, "law number out of range")?
        }
        if ix.iter().zip(bounds).any(|(&i, b)| i >= b) {
            let cause = if shape == Term {
                "invalid temperature law term"
            } else {
                "invalid index for"
            };
            return Err(invalid(format!("{cause} {}", entry.id())));
        }
        if matches!(shape, Pair | Loading) && ix[0] == ix[1] {
            return Err(invalid(format!(
                "invalid component pair for {}",
                entry.id()
            )));
        }
        if matches!(shape, Cation | Mixing | Triple) && ix[1] > ix[2] {
            ix.swap(1, 2)
        }
        let width = match shape {
            Pair => n,
            Edge => s,
            _ => 0,
        };
        let swapped = width > 0 && ix[0] > ix[1];
        if swapped {
            ix.swap(0, 1)
        }
        let first = ix.first().copied().unwrap_or(0);
        let (slot, reverse) = if width > 0 {
            (first * width + ix[1], ix[1] * width + first)
        } else {
            (first, first)
        };
        Ok(Self {
            entry,
            field,
            ix,
            slot,
            reverse,
            swapped,
            law,
            shared,
        })
    }
    fn key<'b>(&self, names: &'b [String]) -> (&'b str, &'b str) {
        let (a, b) = (&names[self.ix[1]], &names[self.ix[2]]);
        (a.min(b), a.max(b))
    }
    fn declare(
        &self,
        names: &'a [String],
        decl: &mut Declarations<'a>,
        f: &mut FixedParameters,
    ) -> Result<()> {
        let shape = self.field.shape;
        let e = self.entry;
        if matches!(shape, Cation | Mixing | Triple) {
            let legacy = shape == Cation;
            let slots = decl
                .cations
                .entry(self.key(names))
                .or_insert_with(|| MixingSlots {
                    legacy,
                    ..Default::default()
                });
            require(slots.legacy == legacy, "conflicting cation mixing topology")?;
            if shape == Triple {
                slots.counters.insert(&names[self.ix[3]], self.ix[3]);
            }
        }
        let target = self.field.law;
        if !self.law && target < VOLUME_CORRECTION {
            return Ok(());
        }
        let reference = if self.law {
            let t = e.value(K)?;
            if !positive(t) {
                return Err(invalid(format!(
                    "invalid reference temperature for {}",
                    e.id()
                )));
            }
            t
        } else {
            0.
        };
        let info = (target, reference);
        if decl
            .laws
            .insert(e.index[0], info)
            .is_some_and(|old| old != info)
        {
            return Err(invalid(format!("conflicting temperature law {}", e.id())));
        }
        if shape != Cation {
            let number = e.index[0] as i32;
            decl.owners.insert((target, self.slot), number);
            if target < VOLUME_CORRECTION {
                f.temperature_law_slot
                    .push([target, self.slot as i32, number]);
            }
        }
        Ok(())
    }
    fn mixing(
        &mut self,
        names: &[String],
        decl: &mut Declarations<'a>,
        f: &mut FixedParameters,
    ) -> Result<bool> {
        let e = self.entry;
        let ix = &self.ix;
        let slots = &decl.cations[&self.key(names)];
        let record = &mut f.cation_mixing[slots.pair];
        let ion = self.field.shape != Cation;
        self.slot = if matches!(self.field.target, Family(F::CationTripleMixing)) {
            if ion {
                slots.counters[names[ix[3]].as_str()]
            } else {
                slots.first
            }
        } else {
            slots.pair
        };
        self.reverse = self.slot;
        let dest = &mut record.participants;
        if !ion {
            require(
                dest[3] < 0 || dest[3] == ix[3] as i32,
                "conflicting cation mixing topology",
            )?;
            dest[3] = ix[3] as i32;
        }
        if self.field.law == MIX_SLOPE {
            require(record.slope_law < 0, "duplicate mixing A_phi")?;
            record.reference_solvent = ix[0] as i32;
            record.slope_law = e.index[0] as i32;
            return Ok(false);
        }
        if matches!(
            self.field.name,
            "ion_mixing_solvent" | "ion_mixing_additional_solvent"
        ) {
            require(e.value(ONE)? == 1., "invalid mixing solvent")?;
            record.additional_solvents.push(ix[0] as i32);
            return Ok(true);
        }
        let topology = [
            ix[0] as i32,
            ix[1] as i32,
            ix[2] as i32,
            if ion { -1 } else { ix[3] as i32 },
        ];
        require(
            dest[0] < 0 || *dest == topology,
            "conflicting cation mixing topology",
        )?;
        *dest = topology;
        if matches!(self.field.target, Marker) {
            let v = e.value(self.field.unit)?;
            match self.field.name {
                "ion_mixing_reference_density" => record.reference_density_kg_per_m3 = v,
                "ion_mixing_reference_packing" => record.reference_packing_fraction = v,
                "ion_mixing_kernel" => {
                    record.kernel = match v {
                        1. => IonMixingKernel::L,
                        2. => IonMixingKernel::X,
                        _ => return Err(invalid("invalid ion mixing kernel")),
                    }
                }
                name => {
                    require(v == 0. || v == 1., "invalid mixing flag")?;
                    if name == "ion_mixing_contact" {
                        record.contact = if v == 1. {
                            IonMixingContact::Additive
                        } else {
                            IonMixingContact::Unity
                        }
                    } else {
                        record.form = if v == 0. {
                            ElectrostaticMixing::None
                        } else if ion {
                            ElectrostaticMixing::Local
                        } else {
                            ElectrostaticMixing::Unsymmetrical
                        }
                    }
                }
            }
            return Ok(true);
        }
        require(
            !e.identity.is_empty() && decl.mixing_ids.insert(&e.identity),
            "conflicting cation mixing identity",
        )?;
        Ok(false)
    }
    fn coefficient(
        &mut self,
        decl: &mut Declarations<'a>,
        f: &mut FixedParameters,
        p: &Parameters,
    ) -> Result<String> {
        let e = self.entry;
        let number = e.index[0];
        let &(target, reference) = decl
            .laws
            .get(&number)
            .ok_or_else(|| invalid(format!("temperature law term without its law: {}", e.id())))?;
        let constant = self.field.law >= VOLUME_CORRECTION;
        if (reference == 0.) != constant {
            return Err(invalid(format!("invalid temperature law term {}", e.id())));
        }
        let power = if constant {
            0
        } else if self.field.shape == Slope {
            -1
        } else {
            self.ix[1] as i32
        };
        let unit = if target == MIX_SLOPE {
            require(power >= 0, "A_phi must be a polynomial")?;
            match power {
                0 => MIX_UNIT.into(),
                1 => format!("{MIX_UNIT} / kelvin"),
                _ => format!("{MIX_UNIT} / kelvin ** {power}"),
            }
        } else {
            kelvin(i32::from(target == Law::AssociationEnergyOverK as i32) - power)
        };
        if constant && let Some(&slot) = decl.intercepts.get(&number) {
            require(
                e.identity == f.temperature_law_coefficient_identity[slot]
                    && e.value(&unit)? == p.temperature_law_coefficient[slot],
                "conflicting constant temperature law",
            )?;
            self.slot = slot;
        } else {
            self.slot = p.temperature_law_coefficient.len();
            if !decl.identities.insert(&e.identity) {
                return Err(invalid(format!(
                    "repeated temperature law coefficient {}",
                    e.id()
                )));
            }
            if power == 0 {
                decl.intercepts.insert(number, self.slot);
            }
            f.temperature_law_term_law.push(number as i32);
            f.temperature_law_term_power.push(power);
            f.temperature_law_coefficient_identity
                .push(e.identity.clone());
        }
        self.reverse = self.slot;
        Ok(unit)
    }
    fn term(&self, f: &mut FixedParameters) -> Result<String> {
        let sigma = self.field.shape == Sigma;
        let slot = self.slot;
        let components = if sigma {
            &mut f.sigma_term_component
        } else {
            &mut f.permittivity_term_component
        };
        components.resize(components.len().max(slot + 1), -1);
        let c = self.ix[1] as i32;
        require(
            components[slot] == -1 || sigma && components[slot] == c,
            "conflicting term index",
        )?;
        components[slot] = c;
        if sigma {
            if matches!(self.field.target, Family(F::SigmaTermAmplitude)) {
                f.sigma_term_amplitude_identity
                    .resize(components.len(), String::new());
                f.sigma_term_amplitude_identity[slot] = self.entry.identity.clone();
            }
            return Ok(self.field.unit.into());
        }
        let power = if self.field.shape == Polynomial {
            self.ix[2] as i32
        } else {
            -1
        };
        f.permittivity_term_coefficient_identity
            .resize(components.len(), String::new());
        f.permittivity_term_coefficient_identity[slot] = self.entry.identity.clone();
        f.permittivity_term_power.resize(components.len(), 0);
        f.permittivity_term_power[slot] = power;
        Ok(kelvin(-power))
    }
    fn store(&self, f: &mut FixedParameters, p: &mut Parameters, v: f64) -> Result<()> {
        let field = self.field;
        let n = f.charge_number.len();
        let size = if matches!(field.target, Family(F::TemperatureLawCoefficient)) {
            self.slot + 1
        } else {
            field
                .shape
                .size(n, f.site_component.len())
                .max(self.reverse + 1)
        };
        let (a, b) = (self.slot, self.reverse);
        let valid = v.is_finite()
            && match field.usage.2 {
                Any => true,
                Nonnegative => v >= 0.,
                Positive => v > 0.,
                Flag => v == 0. || v == 1.,
                One => v == 1.,
            };
        if field.name == "charged_molecule_ion" && v != 1. {
            return Err(invalid(format!(
                "charged_molecule_ion is not 1: {}",
                self.entry.id()
            )));
        }
        if !valid {
            return Err(invalid(format!("invalid {}", self.entry.id())));
        }
        match field.target {
            Family(family) => {
                if matches!(family, F::KijQQ | F::KijMuQ) {
                    let mask = if family == F::KijQQ {
                        &mut f.k_ij_qq_declared
                    } else {
                        &mut f.k_ij_mu_q_declared
                    };
                    mask.resize(n * n, 0);
                    mask[a] = 1;
                    mask[b] = 1;
                }
                let values = family.slots(p, size);
                values[a] = v;
                values[b] = v;
            }
            Scalar(get) => *get(f) = v,
            Integers(get) => {
                require(
                    v.trunc() == v
                        && v >= i32::MIN as f64
                        && v <= i32::MAX as f64
                        && (!f.ideal_gas || v == 0.)
                        && (field.shape != Site
                            || v == 1.
                            || field.name == "site_pathway" && v as i32 == 2),
                    "invalid integer declaration",
                )?;
                let values = get(f);
                values.resize(size, 0);
                values[a] = v as i32;
            }
            Values(get) => {
                let values = get(f);
                values.resize(values.len().max(size), 0.);
                if field.name == "local_field_cross_odd" {
                    values[a] = if v == 0. {
                        0.
                    } else if self.swapped {
                        -v
                    } else {
                        v
                    };
                    values[b] = if v == 0. { 0. } else { -values[a] };
                } else {
                    values[a] = v;
                    values[b] = v
                }
            }
            Marker => match field.name {
                "association_site_role" => {
                    require(matches!(v, -1. | 0. | 1.), "invalid association site role")?
                }
                "permittivity_normalization" => f.permittivity_solvent_normalized = v == 1.,
                "pathway_loading" => {
                    require(
                        v == 0. && f.pathway_loading[0] < 0,
                        "invalid pathway loading",
                    )?;
                    f.pathway_loading = [self.ix[0] as i32, self.ix[1] as i32];
                }
                _ if field.shape == Pair && v != 0. => {
                    return Err(invalid(format!("nonzero declaration {}", self.entry.id())));
                }
                _ => {}
            },
        }
        Ok(())
    }
}

fn get<'a>(rows: &Rows<'a>, name: &str, ix: &[usize]) -> Option<&'a ParameterEntry> {
    rows.get(name)?.get(ix).copied()
}
fn coverage(rows: &Rows, name: &str, ix: &[usize], needed: bool) -> Result<()> {
    if get(rows, name, ix).is_some() != needed {
        return Err(invalid(format!(
            "{} {name}/{ix:?}",
            if needed { "missing" } else { "unconsumed" }
        )));
    }
    Ok(())
}
fn resolve_association(
    f: &mut FixedParameters,
    p: &Parameters,
    owners: &mut Owners,
    rows: &Rows,
    rules: &[&ParameterEntry],
    names: &[String],
) -> Result<()> {
    let s = f.site_component.len();
    let n = f.charge_number.len();
    let role = |a| get(rows, "association_site_role", &[a]).map(|e| e.magnitude);
    let compatible = |a, b| {
        role(a) != Some(0.)
            && role(b) != Some(0.)
            && (role(a).is_none() || role(b).is_none() || role(a) != role(b))
    };
    let component = |a: usize| f.site_component[a] as usize;
    for rule in rules {
        use AssociationRuleKind::*;
        let kind = match rule.identity.as_str() {
            "arithmetic-energy-geometric-volume" => ArithmeticGeometric,
            "wolbach-sandler" => SizeCorrected,
            "geometric-mean-strength" => GeometricMeanStrength,
            "induced-association" => Induced,
            _ => return Err(invalid(format!("unknown association rule {}", rule.id()))),
        };
        require(
            kind != SizeCorrected
                || f.association_volume_scale != AssociationVolumeScale::DiameterCubed,
            "association_volume_scale diameter-cubed is incompatible with wolbach-sandler",
        )?;
        let ix = &rule.index;
        let (i, j) = (ix[0], ix[1]);
        let (out, rev) = (i * s + j, j * s + i);
        let pair = |a: usize, b: usize| a.min(b) * s + a.max(b);
        let (a, b) = (pair(ix[2], ix[3]), pair(ix[4], ix[5]));
        if component(i) == component(j) || !compatible(i, j) {
            return Err(invalid(format!(
                "combining rule needs unlike donor-acceptor endpoints: {}",
                rule.id()
            )));
        }
        for k in [a, b] {
            let (u, v) = (k / s, k % s);
            if u == v
                || component(u) != component(v)
                || f.association_active[k] == 0
                || !compatible(u, v)
            {
                return Err(invalid(format!(
                    "combining rule needs an active donor-acceptor self edge: {}",
                    rule.id()
                )));
            }
        }
        let contains = |k: usize, u| k / s == u || k % s == u;
        if kind == Induced {
            require(
                contains(a, i) != contains(a, j),
                "induced association needs the partner self edge",
            )?;
            let site = if contains(a, i) { j } else { i };
            require(
                (0..s).all(|k| {
                    component(k) != component(site) || f.association_active[site * s + k] == 0
                }),
                "induced association site already has a self edge",
            )?;
        } else if !(contains(a, i) && contains(b, j) || contains(a, j) && contains(b, i)) {
            return Err(invalid(format!(
                "combining rule self edges must contain the output sites: {}",
                rule.id()
            )));
        }
        if f.association_active[out] != 0 {
            return Err(invalid(format!("duplicate {}", rule.id())));
        }
        let volume = owners
            .remove(&(VOLUME_CORRECTION, out.min(rev)))
            .unwrap_or(-1);
        let energy = owners
            .remove(&(ENERGY_CORRECTION, out.min(rev)))
            .unwrap_or(-1);
        if kind == GeometricMeanStrength {
            require(
                energy < 0 && volume < 0,
                "corrections are incompatible with geometric-mean-strength",
            )?;
            for k in [a, b] {
                require(
                    (owners.contains_key(&(Law::AssociationEnergyOverK as i32, k))
                        || positive(p.association_energy_over_k[k]))
                        && (owners.contains_key(&(Law::AssociationVolume as i32, k))
                            || positive(p.association_volume[k])),
                    "geometric-mean-strength requires strictly positive self energy and volume",
                )?;
            }
        }
        let edge = match kind {
            ArithmeticGeometric => 1,
            GeometricMeanStrength => ASSOCIATION_GEOMETRIC_MEAN_EDGE,
            _ => 2,
        };
        f.association_active[out] = edge;
        f.association_active[rev] = edge;
        f.association_thermal_rule.push(AssociationThermalRule {
            kind,
            edge: out as i32,
            mirror: rev as i32,
            first_self: a as i32,
            second_self: if kind == Induced { -1 } else { b as i32 },
            volume_correction: volume,
            energy_correction: energy,
            volume_source: if kind == Induced { b as i32 } else { -1 },
        });
    }
    require(
        !owners.keys().any(|&(t, _)| t >= VOLUME_CORRECTION),
        "unconsumed association correction",
    )?;
    if !p.pathway_weight.is_empty()
        || !f.site_pathway.is_empty()
        || owners.keys().any(|&(t, _)| t == Law::KijComplement as i32)
    {
        require(
            !f.site_pathway.is_empty()
                && rows.get("pathway_weight").is_some_and(|r| r.len() == 3)
                && f.pathway_loading[0] >= 0,
            "incomplete pathway declaration",
        )?;
    }
    let mut cross = BTreeMap::new();
    for (k, &kind) in f.association_active.iter().enumerate() {
        let (a, b) = (k / s, k % s);
        require(
            kind == 0 || f.site_pathway.is_empty() || f.site_pathway[a] == f.site_pathway[b],
            "association crosses pathway blocks",
        )?;
        let (i, j) = (component(a), component(b));
        if association_uses_size_mixing(kind)
            && f.association_volume_scale == AssociationVolumeScale::DiameterCubed
        {
            let law = owners.get(&(Law::Lij as i32, i.min(j) * n + i.max(j)));
            require(
                p.l_ij[i * n + j] == 0.
                    && law.is_none_or(|l| {
                        f.temperature_law_term_law
                            .iter()
                            .zip(&p.temperature_law_coefficient)
                            .all(|(t, &v)| t != l || v == 0.)
                    }),
                "association_volume_scale diameter-cubed requires identically zero l_ij on active site pairs",
            )?;
        }
        if i < j {
            *cross.entry([i, j]).or_insert(false) |= kind != 0;
        }
    }
    for (pair, active) in cross {
        if get(rows, "no_cross_association", &pair).is_some() == active {
            let cause = if active {
                "no_cross_association contradicts a cross edge"
            } else {
                "missing cross association or no_cross_association"
            };
            return Err(invalid(format!(
                "{cause}: {}/{}",
                names[pair[0]], names[pair[1]]
            )));
        }
    }
    Ok(())
}

fn resolve_local(f: &mut FixedParameters, rows: &Rows, names: &[String]) -> Result<()> {
    let marker = |name: &str, ix: &[usize]| {
        get(rows, name, ix)
            .map(|e| e.magnitude)
            .ok_or_else(|| invalid(format!("missing {name}")))
    };
    require(
        f.charge_number.iter().any(|&z| z != 0) == f.electrolyte_form.declared(),
        "local field electrolyte",
    )?;
    f.local_field_reduction = match marker("local_field_reduction", &[])? {
        0. => LocalFieldReduction::PartialDensity,
        1. => LocalFieldReduction::CommonReducedDensity,
        _ => return Err(invalid("invalid local field reduction")),
    };
    let common = f.local_field_reduction == LocalFieldReduction::CommonReducedDensity;
    if has_charging(f.electrolyte_form) {
        f.charging_work_form = match marker("born_work_form", &[])? {
            1. => ChargingWorkForm::DirectGasSafe,
            2. => ChargingWorkForm::C1Shell,
            _ => return Err(invalid("invalid charging work form")),
        };
    }
    let shell = f.charging_work_form == ChargingWorkForm::C1Shell;
    coverage(rows, "born_shell_dielectric_fraction", &[], shell)?;
    require(
        f.charging_shell_dielectric_fraction <= 1.,
        "invalid shell dielectric fraction",
    )?;
    f.local_field_order = (0..names.len()).collect();
    f.local_field_order.sort_by_key(|&i| &names[i]);
    for (i, &z) in f.charge_number.iter().enumerate() {
        let law = match marker("local_field_orientation_law", &[i])? {
            0. => OrientationLaw::None,
            1. => OrientationLaw::WaterReference,
            2. => OrientationLaw::LogReducedDensity,
            _ => return Err(invalid("invalid orientation law")),
        };
        f.local_field_orientation_law.push(law);
        let orient = law != OrientationLaw::None;
        let generic = law == OrientationLaw::LogReducedDensity;
        coverage(rows, "local_field_dipole", &[i], orient)?;
        require(
            !orient || z == 0 && positive(f.local_field_dipole[i]),
            "invalid orientation dipole",
        )?;
        let reducing = generic || common && z == 0;
        coverage(rows, "local_field_reducing_volume", &[i], reducing)?;
        require(
            !reducing || positive(f.local_field_reducing_volume[i]),
            "invalid reducing volume",
        )?;
        for name in [
            "local_field_b",
            "local_field_d",
            "local_field_e",
            "local_field_reference_temperature",
        ] {
            coverage(rows, name, &[i], generic)?
        }
        require(
            !generic || positive(f.local_field_reference_temperature[i]),
            "invalid local field reference temperature",
        )?;
    }
    for i in 0..names.len() {
        for j in i + 1..names.len() {
            let ion = f.charge_number[i] != 0;
            let salt = ion != (f.charge_number[j] != 0);
            let orient =
                f.local_field_orientation_law[if ion { j } else { i }] != OrientationLaw::None;
            let cross = get(rows, "local_field_cross_even", &[i, j]).is_some();
            require(
                !cross || common && !ion && !salt,
                "invalid local field cross pair",
            )?;
            coverage(rows, "local_field_cross_odd", &[i, j], cross)?;
            coverage(
                rows,
                "local_field_suppression_volume",
                &[i, j],
                salt && orient && local_field_ion_suppression(f.permittivity_form),
            )?;
            for name in ["born_shell_loading_volume", "born_shell_thickness"] {
                coverage(rows, name, &[i, j], shell && salt)?
            }
        }
    }
    Ok(())
}

fn resolve(
    d: &ParameterDocument,
    fields: &[Field],
    rows: &Rows,
    decl: &Declarations,
    f: &mut FixedParameters,
    p: &mut Parameters,
) -> Result<()> {
    for name in ["sigma_term_amplitude", "sigma_term_exponent"] {
        require(
            rows.get(name).map_or(0, BTreeMap::len) == f.sigma_term_component.len(),
            "incomplete sigma term",
        )?
    }
    require(
        !f.permittivity_term_component.contains(&-1),
        "incomplete permittivity term",
    )?;
    for (&number, &(_, reference)) in &decl.laws {
        require(
            number == f.temperature_law_reference_k.len() && decl.intercepts.contains_key(&number),
            "nonconsecutive law or missing intercept",
        )?;
        f.temperature_law_reference_k.push(reference);
    }
    let form = f.permittivity_form;
    let mixed = form.is(PermittivityForm::SolventVolumeWeightingIonSuppression);
    let bulk = d.permittivity_choice == "ion-fraction-suppression";
    if local_field_permittivity(form) {
        resolve_local(f, rows, &d.component_ids)?
    }
    for field in fields
        .iter()
        .filter(|f| f.shape == Global && f.usage.0 != 0)
    {
        coverage(rows, field.name, &[], true)?
    }
    let n = d.component_ids.len();
    for i in 0..n {
        let ion = f.charge_number[i] != 0;
        let role = if !ion {
            NEUTRAL
        } else if f.molecular_ion[i] != 0 {
            MOLECULAR
        } else {
            SIMPLE
        };
        for field in fields.iter().filter(|f| f.shape == Component) {
            let present = get(rows, field.name, &[i]).is_some();
            if if present {
                field.usage.1 & role == 0
            } else {
                field.usage.0 & role != 0
            } {
                return Err(invalid(format!(
                    "{} component/{}/{}",
                    if present { "unconsumed" } else { "missing" },
                    d.component_ids[i],
                    if field.name == "sigma_constant" {
                        "segment_diameter"
                    } else {
                        field.name
                    }
                )));
            }
        }
        if bulk {
            let e = get(rows, "ion_suppression_coefficient", &[])
                .ok_or(invalid("missing shared suppression coefficient"))?;
            p.ion_suppression_coefficient[i] = if ion { e.magnitude } else { 0. };
        }
        if ion && !f.charging_solvation_membership.is_empty() {
            require(
                f.solvation_factor[i] == 1.,
                "ion solvation factor must equal one",
            )?;
            f.charging_solvation_membership[i] = 1;
        }
        let constant = get(rows, "relative_permittivity", &[i]).is_some();
        let law = constant || f.permittivity_term_component.contains(&(i as i32));
        if volume_weighted_permittivity(form) {
            f.permittivity_solvent[i] = i32::from(get(rows, "solvent_molar_volume", &[i]).is_some())
        }
        if solvent_weighted_permittivity(form) {
            require(
                law == (f.permittivity_solvent[i] != 0),
                "missing or unconsumed solvent dielectric law",
            )?
        }
        if form.is(PermittivityForm::FullSpeciesMoleWeighting) {
            require(
                if ion { constant } else { law },
                "missing relative permittivity",
            )?
        }
    }
    for i in 0..n {
        for j in i + 1..n {
            let slot = i * n + j;
            let pair_path = |name: &str| {
                let (a, b) = (&d.component_ids[i], &d.component_ids[j]);
                format!("pair/{}/{}/{name}", a.min(b), a.max(b))
            };
            if mixed {
                let ion = f.charge_number[i] != 0;
                let name = "ion_solvent_suppression_coefficient";
                let needed = ion != (f.charge_number[j] != 0)
                    && f.permittivity_solvent[if ion { j } else { i }] != 0;
                if get(rows, name, &[i, j]).is_some() != needed {
                    let cause = if needed { "missing" } else { "unconsumed" };
                    return Err(invalid(format!("{cause} {}", pair_path(name))));
                }
            }
            if excluded(f, i, j) {
                for name in [
                    "k_ij",
                    "k_ij_reference_temperature",
                    "k_ij_reciprocal_temperature_slope",
                ] {
                    if let Some(entry) = get(rows, name, &[i, j]) {
                        return Err(invalid(format!(
                            "unconsumed {} under exclude-same-sign-ion-pairs",
                            entry.id()
                        )));
                    }
                }
            } else if f.groups.is_none() && get(rows, "k_ij", &[i, j]).is_none() {
                return Err(invalid(format!("missing {}", pair_path("k_ij"))));
            }
            let t = f.k_ij_reference_temperature_k[slot];
            require(
                t == 0. || !decl.owners.contains_key(&(Law::Kij as i32, slot)),
                "unconsumed k_ij slope of a temperature law pair",
            )?;
            if p.k_ij_reciprocal_temperature_slope[slot] != 0. && t == 0. {
                return Err(invalid(format!(
                    "missing pair reference temperature/{}/{}",
                    d.component_ids[i], d.component_ids[j]
                )));
            }
        }
    }
    if !f.charging_solvation_membership.contains(&0) {
        f.charging_solvation_membership.clear()
    }
    Ok(())
}

fn read(
    d: &ParameterDocument,
    mut transfer: impl FnMut(usize, F, usize, f64, f64),
) -> Result<Parameters> {
    let mut f = choices(d)?;
    let mut p = Parameters::default();
    let (n, s) = (d.component_ids.len(), d.site_component.len());
    let local = local_field_permittivity(f.permittivity_form);
    let bulk = d.permittivity_choice == "ion-fraction-suppression";
    let fields = schema(d, &f);
    let mut lookup = BTreeMap::new();
    for field in &fields {
        let name = field.name;
        if f.ideal_gas && !matches!(name, "charge_number" | "molar_mass") {
            continue;
        }
        lookup.insert(name.to_owned(), field);
        if field.law >= 0 {
            lookup.insert(format!("{name}_temperature_law"), field);
        }
        if !local && (name.starts_with("local_field_") || name.starts_with("born_shell_")) {
            continue;
        }
        if f.groups.is_some()
            && matches!(
                name,
                "segment_count"
                    | "sigma_constant"
                    | "dispersion_energy_over_k"
                    | "dipole_moment"
                    | "dipole_count"
            )
        {
            continue;
        }
        let size = field.shape.size(n, s);
        match field.target {
            Values(get) => get(&mut f).resize(size, 0.),
            Family(F::KijQQ | F::KijMuQ | F::PathwayWeight | F::ContactDistance) => {}
            Family(F::MsaDiameter) if field.usage.1 == 0 => {}
            Family(family) if field.law < VOLUME_CORRECTION => {
                family.slots(&mut p, size);
            }
            _ => {}
        }
    }
    // Resolve law ownership and lexical mixing order before assigning slots.
    let mut decl = Declarations::default();
    let mut visits = vec![];
    for (number, e) in d.entries.iter().enumerate() {
        if super::properties::is_property(e)
            || e.field.starts_with("group_")
            || e.field.starts_with("charge_graph_")
        {
            continue;
        }
        let field = lookup.get(&e.field).ok_or_else(|| {
            if f.ideal_gas {
                invalid(format!("ideal-gas unconsumed {}", e.id()))
            } else {
                invalid(format!(
                    "unknown parameter field {} for {}",
                    e.field,
                    e.id()
                ))
            }
        })?;
        let visit = Visit::new(e, field, d, &f)?;
        visit.declare(&d.component_ids, &mut decl, &mut f)?;
        visits.push((number, visit));
    }
    let mut triples = 0;
    for slots in decl.cations.values_mut() {
        slots.pair = f.cation_mixing.len();
        slots.first = triples;
        let mut record = IonMixing::new(-1, -1, -1, -1);
        triples += usize::from(slots.legacy);
        for index in slots.counters.values_mut() {
            record.counter_ions.push(*index as i32);
            *index = triples;
            triples += 1;
        }
        f.cation_mixing.push(record);
    }
    p.cation_pair_mixing = vec![f64::NAN; decl.cations.len()];
    p.cation_triple_mixing = vec![f64::NAN; triples];
    let mut rows = Rows::new();
    let mut rules = vec![];
    let mut shared = None;
    // Populate slots in document order, even when a law follows its terms.
    for (number, mut visit) in visits {
        let field = visit.field;
        let e = visit.entry;
        if rows
            .entry(field.name)
            .or_default()
            .insert(visit.ix.clone(), e)
            .is_some()
        {
            return Err(invalid(format!("duplicate {}", e.id())));
        }
        if field.shape == Edge && field.law < VOLUME_CORRECTION {
            let kind = if matches!(field.target, Family(F::ContactDistance)) {
                ASSOCIATION_ION_PAIR_EDGE
            } else {
                1
            };
            let edge = f.association_active[visit.slot];
            require(
                edge == 0 || edge == kind,
                "conflicting ion pair and ordinary association",
            )?;
            f.association_active[visit.slot] = kind;
            f.association_active[visit.reverse] = kind;
        }
        if matches!(field.shape, Cation | Triple | Mixing)
            && visit.mixing(&d.component_ids, &mut decl, &mut f)?
        {
            continue;
        }
        if visit.law {
            continue;
        }
        if visit.shared {
            require(
                bulk && e.value(ONE)?.is_finite(),
                "unconsumed shared ion suppression",
            )?;
            shared = Some(number);
            continue;
        }
        if bulk && matches!(field.target, Family(F::IonSuppressionCoefficient)) {
            return Err(invalid("unconsumed individual ion suppression"));
        }
        if field.shape == Combining {
            rules.push(e);
            continue;
        }
        let unit = if matches!(field.target, Family(F::TemperatureLawCoefficient)) {
            visit.coefficient(&mut decl, &mut f, &p)?
        } else if matches!(field.shape, Sigma | Polynomial | Reciprocal) {
            visit.term(&mut f)?
        } else {
            field.unit.into()
        };
        let scale = e.factor(&unit)?;
        let value = e.magnitude * scale;
        visit.store(&mut f, &mut p, value)?;
        if let Family(family) = field.target {
            transfer(number, family, visit.slot, scale, value)
        }
    }
    for slots in decl.cations.values().filter(|slots| !slots.legacy) {
        let r = &f.cation_mixing[slots.pair];
        let ix = r.participants[..3]
            .iter()
            .map(|&i| i as usize)
            .collect::<Vec<_>>();
        for name in [
            "ion_mixing_kernel",
            "ion_mixing_contact",
            "ion_mixing_electrostatic",
            "ion_mixing_reference_density",
            "ion_pair_mixing",
        ] {
            coverage(&rows, name, &ix, true)?
        }
        coverage(
            &rows,
            "ion_mixing_reference_packing",
            &ix,
            r.contact == IonMixingContact::Additive,
        )?;
    }
    if !f.ideal_gas {
        resolve(d, &fields, &rows, &decl, &mut f, &mut p)?;
        if let Some(number) = shared {
            for (i, &z) in f.charge_number.iter().enumerate() {
                if z != 0 {
                    transfer(
                        number,
                        F::IonSuppressionCoefficient,
                        i,
                        1.,
                        p.ion_suppression_coefficient[i],
                    )
                }
            }
        }
        resolve_association(
            &mut f,
            &p,
            &mut decl.owners,
            &rows,
            &rules,
            &d.component_ids,
        )?;
    }
    p.fixed = Arc::new(f);
    validate_bimsa(&p)?;
    if !p.fixed.ideal_gas && p.fixed.charge_number.iter().all(|&z| z == 0) {
        let f = Arc::make_mut(&mut p.fixed);
        f.electrolyte_form = Declared::default();
        f.ionic_dispersion = Declared::default();
        if !local {
            f.permittivity_form = Declared::default()
        }
        f.permittivity_solvent.clear();
        f.ion_solvent_suppression_coefficient.clear();
        f.permittivity_solvent_normalized = false;
    }
    admit_structure(&mut p)?;
    super::properties::bind(d, &mut p, &mut transfer)?;
    Ok(p)
}
pub fn build_parameters(d: &ParameterDocument) -> Result<Parameters> {
    read(d, |_, _, _, _, _| {})
}
// A refit updates the portable hash while retaining the first fit's provenance.
fn property_sources_match(a: &Parameters, b: &Parameters) -> bool {
    fn source(
        row: &epcsaft_core::parameters::PropertyRow,
    ) -> epcsaft_core::parameters::PropertyRow {
        let mut row = row.clone();
        if row.origin_eos_fingerprint.is_empty() {
            row.origin_eos_fingerprint.clone_from(&row.fingerprint);
        }
        row.fingerprint.clear();
        row
    }
    a.fixed
        .properties
        .rows
        .iter()
        .map(source)
        .eq(b.fixed.properties.rows.iter().map(source))
}

pub fn fitted_document(
    start: &ParameterDocument,
    fitted: &Parameters,
) -> Result<ParameterDocument> {
    let mut output = start.clone();
    let original = read(start, |number, family, slot, scale, decoded| {
        if let Some(&value) = family.values(fitted).get(slot)
            && value.to_bits() != decoded.to_bits()
        {
            output.entries[number].magnitude = value / scale;
        }
    })?;
    require(
        property_sources_match(&original, fitted),
        "fitted property source differs from document",
    )?;
    crate::parameters::properties::validate(fitted)?;
    super::properties::refresh(&mut output);
    let decoded = build_parameters(&output)?;
    for field in schema(&output, &decoded.fixed) {
        if let Family(family) = field.target {
            verify_slots(field.name, family.values(&decoded), family.values(fitted))?;
        }
    }
    for family in F::ALL.into_iter().skip(F::Viscosity as usize) {
        verify_slots("property", family.values(&decoded), family.values(fitted))?;
    }
    let mut fixed = (*decoded.fixed).clone();
    fixed.properties.native_binding = fitted.fixed.properties.native_binding;
    require(
        property_sources_match(&decoded, fitted),
        "fitted property source differs from document",
    )?;
    fixed
        .properties
        .rows
        .clone_from(&fitted.fixed.properties.rows);
    require(
        fixed == *fitted.fixed,
        "fitted fixed declarations differ from document",
    )?;
    Ok(output)
}
