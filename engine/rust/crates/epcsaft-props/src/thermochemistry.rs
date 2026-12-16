//! Ideal mixture and reaction standard states. SI molar quantities.
use crate::{
    ThermochemistryRecord, ThermochemistryStatus as Status,
    parameters::{positive, require},
};
use epcsaft_core::{
    Failure, Scalar, Taylor, numerical_policy::COMPOSITION_SUM_TOLERANCE,
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_eos::ideal;

#[derive(Debug, Clone)]
pub struct IdealPropertiesEvaluation {
    /// H, U, S, Cp and Cv in molar units.
    pub value: Option<[f64; 5]>,
    pub status: Status,
}

pub fn evaluate_ideal_properties(
    record: &ThermochemistryRecord,
    t: f64,
    rho: f64,
    x: &[f64],
) -> Result<IdealPropertiesEvaluation, Failure> {
    require(
        positive(t)
            && positive(rho)
            && record.component_intervals.len() == x.len()
            && x.iter().all(|&v| v >= 0. && v.is_finite())
            && (x.iter().sum::<f64>() - 1.).abs() <= COMPOSITION_SUM_TOLERANCE.value,
        "invalid ideal state",
    )?;
    let missing = |status| {
        Ok(IdealPropertiesEvaluation {
            status,
            value: None,
        })
    };
    let mut status = Status::Available;
    let mut h = 0.;
    let mut s = 0.;
    let mut cp = 0.;
    for (&xi, intervals) in x.iter().zip(&record.component_intervals) {
        if xi == 0. {
            continue;
        }
        if intervals.is_empty() {
            return missing(Status::MissingRecord);
        }
        let Some(i) = ideal::interval(intervals, t) else {
            status = Status::OutsideInterval;
            continue;
        };
        match ideal::thermal(&i.correlation, t, record.standard_pressure) {
            Ok(a) => {
                h += xi * a.h;
                cp += xi * a.cp;
                s += xi * (a.s - R * (xi * rho * R * t / record.standard_pressure).ln());
            }
            Err(Failure::Domain(_) | Failure::Arithmetic(_)) => h = f64::NAN,
            Err(e) => return Err(e),
        }
    }
    if status != Status::Available {
        return missing(status);
    }
    let values = [h, h - R * t, s, cp, cp - R];
    if !values.iter().all(|v| v.is_finite()) {
        return missing(Status::Nonfinite);
    }
    Ok(IdealPropertiesEvaluation {
        value: Some(values),
        status,
    })
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct ReactionLogPolynomial {
    pub a: f64,
    pub b: f64,
    pub c: f64,
    pub d: f64,
    pub e: f64,
    pub f: f64,
    pub reference_temperature: f64,
    pub temperature_min: f64,
    pub temperature_max: f64,
    pub standard_state_id: String,
}
#[derive(Clone, Debug)]
pub struct ReactionProperties {
    pub ln_k: f64,
    pub derivative: f64,
    pub second_derivative: f64,
    pub third_derivative: f64,
    pub enthalpy: f64,
    pub k: Option<f64>,
    pub standard_state_id: String,
}
fn exponential(x: f64) -> Option<f64> {
    let v = x.exp();
    positive(v).then_some(v)
}
/// Raw temperature derivatives of ln K, through order three.
pub fn reaction_log_value<S: Scalar>(
    law: &ReactionLogPolynomial,
    t: S,
    order: usize,
) -> Result<S, Failure> {
    let c = S::from_f64;
    let t2 = t * t;
    let value = match order {
        0 => {
            c(law.a)
                + c(law.b) / t
                + c(law.c) * (t / c(law.reference_temperature)).log()
                + c(law.d) * t
        }
        1 => c(-law.b) / t2 + c(law.c) / t + c(law.d),
        2 => c(2. * law.b) / (t2 * t) - c(law.c) / t2,
        3 => c(-6. * law.b) / (t2 * t2) + c(2. * law.c) / (t2 * t),
        _ => return Err(Failure::Shape("source thermal derivative order")),
    };
    if law.e == 0. && law.f == 0. {
        return Ok(value);
    }
    Ok(match order {
        0 => value + c(law.e) / t2 + c(law.f) * t * t,
        1 => value - c(2. * law.e) / (t2 * t) + c(2. * law.f) * t,
        2 => value + c(6. * law.e) / (t2 * t2) + c(2. * law.f),
        _ if law.e == 0. => value,
        _ => value - c(24. * law.e) / (t2 * t2 * t),
    })
}
pub fn evaluate_reaction_properties(
    law: &ReactionLogPolynomial,
    t: f64,
) -> Result<ReactionProperties, Failure> {
    require(
        [
            law.a,
            law.b,
            law.c,
            law.d,
            law.e,
            law.f,
            law.temperature_max,
        ]
        .into_iter()
        .all(f64::is_finite)
            && positive(law.reference_temperature)
            && positive(law.temperature_min)
            && law.temperature_max >= law.temperature_min
            && !law.standard_state_id.is_empty(),
        "invalid reaction correlation",
    )?;
    require(
        (law.temperature_min..=law.temperature_max).contains(&t),
        "temperature outside reaction correlation",
    )?;
    let ln_k = reaction_log_value(law, t, 0)?;
    let derivative = reaction_log_value(law, t, 1)?;
    let second_derivative = reaction_log_value(law, t, 2)?;
    let third_derivative = reaction_log_value(law, t, 3)?;
    let enthalpy = R * t * t * derivative;
    if ![
        ln_k,
        derivative,
        second_derivative,
        third_derivative,
        enthalpy,
    ]
    .into_iter()
    .all(f64::is_finite)
    {
        return Err(Failure::Domain("nonfinite reaction properties".into()));
    }
    Ok(ReactionProperties {
        ln_k,
        derivative,
        second_derivative,
        third_derivative,
        enthalpy,
        k: exponential(ln_k),
        standard_state_id: law.standard_state_id.clone(),
    })
}
#[derive(Debug, Clone)]
pub struct ReactionThermochemistry {
    pub gibbs: f64,
    pub enthalpy: f64,
    pub heat_capacity: f64,
    pub pressure_gibbs: f64,
    pub ln_k_pressure: f64,
    pub ln_k_density: f64,
    pub k_pressure: Option<f64>,
    pub k_density: Option<f64>,
    pub gibbs_derivatives: [f64; 4],
    pub status: Status,
    pub cause: String,
}
/// EqID: standard_pressure_density_conversion. Standard density is 1 mol/m³.
pub fn reaction_thermochemistry_density(
    record: &ThermochemistryRecord,
    nu: &[f64],
    temperature: f64,
) -> Result<ReactionThermochemistry, Failure> {
    require(
        positive(temperature)
            && positive(record.standard_pressure)
            && record.component_intervals.len() == nu.len()
            && nu.iter().all(|v| v.is_finite()),
        "invalid reaction thermochemistry request",
    )?;
    let t = Taylor::<f64, 4>::seed(temperature, 1.);
    let mut gp = Taylor::ZERO;
    let (mut hp, mut cp, mut delta) = (0., 0., 0.);
    for (i, (&v, intervals)) in nu.iter().zip(&record.component_intervals).enumerate() {
        if !intervals.is_empty() {
            ideal::validate_intervals(intervals)?
        }
        if v == 0. {
            continue;
        }
        let unavailable = |status| {
            Ok(ReactionThermochemistry {
                gibbs: f64::NAN,
                enthalpy: f64::NAN,
                heat_capacity: f64::NAN,
                pressure_gibbs: f64::NAN,
                ln_k_pressure: f64::NAN,
                ln_k_density: f64::NAN,
                k_pressure: None,
                k_density: None,
                gibbs_derivatives: [f64::NAN; 4],
                status,
                cause: format!("{status:?}: component {i} at T={temperature} K"),
            })
        };
        let Some(interval) = ideal::interval(intervals, temperature) else {
            return unavailable(if intervals.is_empty() {
                Status::MissingRecord
            } else {
                Status::OutsideInterval
            });
        };
        let a = match ideal::thermal(&interval.correlation, t, record.standard_pressure) {
            Ok(a) => a,
            Err(Failure::Domain(_) | Failure::Arithmetic(_)) => {
                return unavailable(Status::Nonfinite);
            }
            Err(e) => return Err(e),
        };
        gp += Taylor::from_f64(v) * (a.h - t * a.s);
        hp += v * a.h.derivative(0);
        cp += v * a.cp.derivative(0);
        delta += v;
    }
    let rt = Taylor::from_f64(R) * t;
    let g =
        gp + Taylor::from_f64(delta) * rt * (rt / Taylor::from_f64(record.standard_pressure)).log();
    let gibbs_derivatives = std::array::from_fn(|k| g.derivative(k));
    let gibbs = gibbs_derivatives[0];
    let pressure_gibbs = gp.derivative(0);
    let ln_k_pressure = -pressure_gibbs / (R * temperature);
    let ln_k_density = -gibbs / (R * temperature);
    let enthalpy = hp - delta * (R * temperature);
    let heat_capacity = cp - delta * R;
    let ok = gibbs_derivatives
        .into_iter()
        .chain([ln_k_pressure, ln_k_density, enthalpy, heat_capacity])
        .all(f64::is_finite);
    Ok(ReactionThermochemistry {
        gibbs,
        pressure_gibbs,
        ln_k_pressure,
        ln_k_density,
        enthalpy,
        heat_capacity,
        gibbs_derivatives,
        k_pressure: exponential(ln_k_pressure).filter(|_| ok),
        k_density: exponential(ln_k_density).filter(|_| ok),
        status: if ok {
            Status::Available
        } else {
            Status::Nonfinite
        },
        cause: if ok {
            String::new()
        } else {
            format!("Nonfinite reaction thermochemistry at T={temperature} K")
        },
    })
}
