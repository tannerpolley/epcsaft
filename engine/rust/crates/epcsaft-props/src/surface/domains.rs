//! Packet validity limits are advisory. They do not change EOS admissibility.

use super::COMPOSITION_SUM_TOLERANCE;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DomainQuantity {
    SoluteMolality,
    IonicStrength,
    IonMoleFraction,
    Temperature,
    Pressure,
}

impl DomainQuantity {
    pub fn name(self) -> &'static str {
        match self {
            Self::SoluteMolality => "solute_molality",
            Self::IonicStrength => "ionic_strength",
            Self::IonMoleFraction => "ion_mole_fraction",
            Self::Temperature => "temperature",
            Self::Pressure => "pressure",
        }
    }

    pub fn unit(self) -> &'static str {
        match self {
            Self::SoluteMolality | Self::IonicStrength => "mole / kilogram",
            Self::IonMoleFraction => "dimensionless",
            Self::Temperature => "kelvin",
            Self::Pressure => "pascal",
        }
    }

    fn needs_solvent(self) -> bool {
        matches!(self, Self::SoluteMolality | Self::IonicStrength)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DomainLimit {
    Minimum,
    Maximum,
}

#[derive(Clone, Debug, PartialEq)]
pub struct DomainBound {
    pub packet: String,
    pub domain_id: String,
    pub solute: String,
    pub unit: String,
    pub quantity: DomainQuantity,
    pub limit: DomainLimit,
    pub solvent: usize,
    pub solutes: Vec<usize>,
    pub bound: f64,
}

/// Borrowed model data. Charge numbers include zeros for neutral components.
#[derive(Clone, Copy, Debug)]
pub struct DomainParameters<'a> {
    pub charge_number: &'a [i32],
    pub molar_mass_kg_per_mol: &'a [f64],
    pub local_field_permittivity: bool,
    pub has_iapws_r897_orientation: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct DomainBounds {
    values: Vec<DomainBound>,
    components: usize,
    pub pressure: bool,
}

impl DomainBounds {
    pub fn values(&self) -> &[DomainBound] {
        &self.values
    }
}

fn append_iapws_bounds(bounds: &mut Vec<DomainBound>) {
    for (limit, bound) in [(DomainLimit::Minimum, 238.0), (DomainLimit::Maximum, 873.0)] {
        bounds.push(DomainBound {
            packet: "IAPWS".into(),
            domain_id: "R8-97 extrapolation".into(),
            unit: "kelvin".into(),
            solute: String::new(),
            quantity: DomainQuantity::Temperature,
            limit,
            solvent: 0,
            solutes: Vec::new(),
            bound,
        });
    }
}

const INVALID_BOUND: &str = "invalid parameter domain bound or unit";

fn shifted_pressure(value: f64, places: u8) -> Result<f64, &'static str> {
    // C++ to_chars(fixed) chooses the nearest decimal with the shortest
    // round-tripping fractional width, breaking ties to even. Rust Display
    // finds that width but may round ties up or shorten integer digits.
    let shortest = value.to_string();
    let width = shortest.split_once('.').map_or(0, |(_, tail)| tail.len());
    let nearest = format!("{value:.width$}");
    // At a power of two the closest decimal can lie outside the shorter
    // half of the rounding interval. Keep the round-tripping spelling then.
    let fixed = if nearest.parse::<f64>() == Ok(value) {
        nearest
    } else {
        shortest
    };
    format!("{fixed}e{places}")
        .parse()
        .map_err(|_| INVALID_BOUND)
}

pub fn admit_domains(
    parameters: DomainParameters<'_>,
    mut values: Vec<DomainBound>,
) -> Result<DomainBounds, &'static str> {
    if parameters.local_field_permittivity && parameters.has_iapws_r897_orientation {
        append_iapws_bounds(&mut values);
    }
    let components = parameters.charge_number.len();
    let mut pressure = false;
    for b in &mut values {
        if b.quantity == DomainQuantity::Pressure {
            pressure = true;
            let places = match b.unit.as_str() {
                "bar" => Some(5),
                "megapascal" => Some(6),
                _ => None,
            };
            if let Some(places) = places {
                b.bound = shifted_pressure(b.bound, places)?;
                b.unit = "pascal".into();
            }
        }
        if !b.bound.is_finite()
            || b.bound < 0.0
            || b.unit != b.quantity.unit()
            || (b.quantity.needs_solvent() && (b.solvent >= components || b.solutes.is_empty()))
            || b.solutes.iter().any(|&i| i >= components)
        {
            return Err(INVALID_BOUND);
        }
    }
    for lo in values.iter().filter(|b| b.limit == DomainLimit::Minimum) {
        if values.iter().any(|hi| {
            hi.limit == DomainLimit::Maximum
                && lo.bound > hi.bound
                && lo.packet == hi.packet
                && lo.domain_id == hi.domain_id
                && lo.quantity == hi.quantity
                && lo.solutes == hi.solutes
        }) {
            return Err("parameter domain minimum exceeds maximum");
        }
    }
    Ok(DomainBounds {
        values,
        pressure,
        components,
    })
}

#[derive(Clone, Copy, Debug, Default)]
pub struct DomainPoint<'a> {
    /// Phase-major mole fractions, or one phase for a validated public input.
    pub composition: &'a [f64],
    pub temperature: Option<f64>,
    pub pressure: Option<f64>,
    pub row: usize,
    pub phase: usize,
    pub validate_composition: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct OutsideDomain {
    pub packet: String,
    pub domain_id: String,
    pub quantity: &'static str,
    pub sense: &'static str,
    pub unit: String,
    pub solute: String,
    pub value: f64,
    pub bound: f64,
    pub row: usize,
    pub phase: usize,
}

/// Append every strict violation in declaration order. Absent T/P coordinates
/// and molality axes without a present solvent and solute have no observation.
pub fn outside_domains(
    result: &mut Vec<OutsideDomain>,
    parameters: DomainParameters<'_>,
    bounds: Option<&DomainBounds>,
    point: DomainPoint<'_>,
) -> Result<(), &'static str> {
    let n = parameters.charge_number.len();
    let x = point.composition;
    if point.validate_composition
        && (x.len() != n
            || x.iter().any(|&v| !v.is_finite() || v < 0.0)
            || (x.iter().sum::<f64>() - 1.0).abs() > COMPOSITION_SUM_TOLERANCE)
    {
        return Err("outside_domains requires phase mole fractions summing to one");
    }
    let Some(bounds) = bounds else { return Ok(()) };
    if bounds.components != n {
        return Err("domain component count mismatch");
    }
    for b in &bounds.values {
        let value = match b.quantity {
            DomainQuantity::Temperature => point.temperature,
            DomainQuantity::Pressure => point.pressure,
            quantity => {
                let phase = point
                    .phase
                    .checked_mul(n)
                    .and_then(|start| x.get(start..))
                    .and_then(|tail| tail.get(..n))
                    .ok_or("missing domain phase composition")?;
                if quantity.needs_solvent()
                    && (phase[b.solvent] <= 0.0 || !b.solutes.iter().any(|&i| phase[i] > 0.0))
                {
                    continue;
                }
                let fraction = quantity == DomainQuantity::IonMoleFraction;
                let sum = if quantity == DomainQuantity::SoluteMolality {
                    phase[b.solutes[0]]
                } else {
                    let mut sum = 0.0;
                    for (&amount, &charge) in phase.iter().zip(parameters.charge_number) {
                        if charge != 0 {
                            let z = f64::from(charge);
                            sum += amount * if fraction { 1.0 } else { 0.5 * z * z };
                        }
                    }
                    sum
                };
                Some(if fraction {
                    sum
                } else {
                    let mass = parameters
                        .molar_mass_kg_per_mol
                        .get(b.solvent)
                        .ok_or("missing domain solvent molar mass")?;
                    sum / (phase[b.solvent] * mass)
                })
            }
        };
        let Some(value) = value else { continue };
        let sense = match b.limit {
            DomainLimit::Minimum if value < b.bound => "below",
            DomainLimit::Maximum if value > b.bound => "above",
            _ => continue,
        };
        result.push(OutsideDomain {
            packet: b.packet.clone(),
            domain_id: b.domain_id.clone(),
            quantity: b.quantity.name(),
            sense,
            unit: b.unit.clone(),
            solute: b.solute.clone(),
            value,
            bound: b.bound,
            row: point.row,
            phase: point.phase,
        });
    }
    Ok(())
}
