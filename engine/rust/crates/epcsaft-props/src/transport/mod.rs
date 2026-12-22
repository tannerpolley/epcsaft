//! Entropy scaling for a resolved neutral phase (ALG-TRANSPORT).
pub(crate) mod binary;
mod collision;
mod critical;
pub(crate) mod ionic;
mod minima;
mod projection;
mod self_diffusion;
mod thermal;
mod viscosity;
use crate::actions::{PropertyActionStatus, PropertyObservable as O};
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Issue {
    MissingTransport,
    UnsupportedTransport,
    InvalidTransportReference,
    CriticalSingular,
    CriticalUnresolved,
    MinimumUnresolved,
    MissingMolarMass,
    Nonfinite,
}
impl Issue {
    pub(crate) fn describe(self) -> (PropertyActionStatus, &'static str) {
        use PropertyActionStatus as S;
        match self {
            Self::MissingTransport => (
                S::CentralPropertyUnavailable,
                "missing transport coefficients",
            ),
            Self::UnsupportedTransport => (
                S::CentralPropertyUnavailable,
                "unsupported transport support or form",
            ),
            Self::InvalidTransportReference => {
                (S::CentralPropertyUnavailable, "invalid transport reference")
            }
            Self::CriticalSingular => (
                S::PressureSingular,
                "rank deficient pure critical equations",
            ),
            Self::CriticalUnresolved => (
                S::CentralPropertyUnavailable,
                "pure critical residual unresolved",
            ),
            Self::MinimumUnresolved => (
                S::CentralPropertyUnavailable,
                "stationary collision minimum unresolved",
            ),
            Self::MissingMolarMass => (S::MissingMolarMass, "missing molar mass"),
            Self::Nonfinite => (S::Nonfinite, "nonfinite transport property"),
        }
    }
}
use Form::*;
use epcsaft_core::{
    Jet, Parameters, Scalar,
    parameters::{PropertyForm as Form, PropertyRow},
    physical_constants::*,
};
use epcsaft_eos::geometry;

struct Molecule<S> {
    x: S,
    y: S,
    m: S,
    d: S,
    mass: S,
    energy: S,
}
type J = Jet<f64, 16>;

pub(crate) fn observable(form: Form) -> Option<O> {
    match form {
        MolecularCubic | SegmentCubic => Some(O::Viscosity),
        InternalSwitch => Some(O::ThermalConductivity),
        SelfCubic | SelfFiveTerm => Some(O::SelfDiffusion),
        _ => None,
    }
}
pub(crate) fn row<S>(p: &Parameters<S>, o: O, i: usize) -> Option<&PropertyRow> {
    p.fixed
        .properties
        .rows
        .iter()
        .find(|r| observable(r.form) == Some(o) && r.components == [i])
}

pub(crate) fn evaluate(
    p: &Parameters<J>,
    t: J,
    rho: J,
    x: &[J],
    entropy: J,
    o: O,
    component: Option<usize>,
) -> Result<J, Issue> {
    use Issue::*;
    let c = J::from_f64;
    let view = geometry::segment_view(p);
    if view.grouped() || p.fixed.ideal_gas {
        return Err(UnsupportedTransport);
    }
    let support = x
        .iter()
        .enumerate()
        .filter(|(_, a)| a.lanes().iter().any(|&v| v != 0.))
        .map(|(i, _)| i)
        .collect::<Vec<_>>();
    if support.iter().any(|&i| p.fixed.charge_number[i] != 0) {
        return Err(UnsupportedTransport);
    }
    if o == O::SelfDiffusion && (support.len() != 1 || component != support.first().copied()) {
        return Err(UnsupportedTransport);
    }
    let mut g = geometry::Geometry::default();
    geometry::prepare(t, rho, x, p, geometry::Mode::Physical, &mut g)
        .map_err(|_| InvalidTransportReference)?;
    let mean = g.mean_count;
    let s = entropy / (c(GAS_CONSTANT_J_PER_MOL_K) * mean);
    let mut refs = Vec::new();
    let mut log = J::ZERO;
    for &i in &support {
        let r = row(p, o, i).ok_or(MissingTransport)?;
        let mass = p.fixed.molar_mass_kg_per_mol[i];
        if mass <= 0. {
            return Err(MissingMolarMass);
        }
        let m = view.count(i);
        let mol = Molecule {
            x: x[i],
            y: x[i] * m / mean,
            m,
            d: g.sigma[i],
            mass: c(mass),
            energy: view.energy(i),
        };
        if mol.energy.center() <= 0. || m.center() <= 0. {
            return Err(InvalidTransportReference);
        }
        let (reference, term) = match r.form {
            SegmentCubic if support.len() != 1 => return Err(UnsupportedTransport),
            SegmentCubic | MolecularCubic => {
                mol.viscosity(t, s, &p.viscosity[r.offset..], r.form == SegmentCubic)
            }
            InternalSwitch => mol.thermal(t, s, &p.thermal_conductivity[r.offset..]),
            SelfCubic | SelfFiveTerm => mol.diffusion(
                t,
                rho,
                s,
                &p.self_diffusion[r.offset..],
                r.form == SelfFiveTerm,
            ),
            _ => return Err(UnsupportedTransport),
        };
        if !reference.center().is_finite() || reference.center() <= 0. {
            return Err(InvalidTransportReference);
        }
        refs.push((mol, reference));
        log += term;
    }
    let mut mixed = J::ZERO;
    for (a, ri) in &refs {
        let mut denominator = J::ZERO;
        for (b, rj) in &refs {
            let phi = (J::ONE + (*ri / *rj).sqrt() * (b.mass / a.mass).sqrt().sqrt()).powi(2)
                / (c(8.) * (J::ONE + a.mass / b.mass)).sqrt();
            denominator += b.x * phi;
        }
        mixed += a.x * *ri / denominator;
    }
    let value = mixed * log.exp();
    if value.center() <= 0. || !value.center().is_finite() {
        return Err(Nonfinite);
    }
    Ok(value)
}
