//! Physical directional derivatives on density and pressure charts.
mod dense;
mod energy;
mod pressure;
mod transport;
use crate::{
    ActiveParameter, HelmholtzModel,
    density::{DensityBranch, DensityRoot},
    parameters::{positive, require},
};
pub use dense::*;
pub use energy::{
    ResidualEnergyAction, ResidualEnergyGradient, classify as classify_action_failure,
    site_conditioning,
};
use epcsaft_core::convergence::{Convergence, NumericalRank, Stop};
use epcsaft_core::{
    Failure, Jet, Scalar, numerical_policy as policy,
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_eos::ideal;

use std::{
    cell::{Cell, OnceCell, RefCell},
    sync::Arc,
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum PropertyObservable {
    IdealEnthalpy,
    IdealInternalEnergy,
    IdealEntropy,
    IdealIsobaricHeatCapacity,
    IdealIsochoricHeatCapacity,
    ResidualEnthalpy,
    ResidualInternalEnergy,
    ResidualEntropy,
    ResidualIsobaricHeatCapacity,
    ResidualIsochoricHeatCapacity,
    TotalEnthalpy,
    TotalInternalEnergy,
    TotalEntropy,
    TotalIsobaricHeatCapacity,
    TotalIsochoricHeatCapacity,
    MolarVolumeTemperatureDerivative,
    MolarVolumePressureDerivative,
    LogFugacityCoefficient,
    Pressure,
    CompressibilityFactor,
    IsothermalCompressibility,
    IsobaricExpansivity,
    SpeedOfSound,
    JouleThomsonCoefficient,
    TotalGibbs,
    Viscosity,
    ThermalConductivity,
    SelfDiffusion,
    MaxwellStefanDiffusion,
    IndependentIonConductivity,
    BulkRelativePermittivity,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum PropertyActionStatus {
    Available,
    MissingThermochemistry,
    OutsideInterval,
    ThermalBoundary,
    SupportChange,
    IonicInsertion,
    AssociationSingular,
    AssociationIllConditioned,
    AssociationResidual,
    DensityUnavailable,
    PressureSingular,
    CentralPropertyUnavailable,
    Nonfinite,
    MissingMolarMass,
    EnergyOrderUnavailable,
    UnlikeEnergyRoot,
}
/// Transport-specific refusal detail alongside the common equilibrium status.
pub use crate::transport::{Issue as TransportIssue, binary::DiffusionReference};
use PropertyActionStatus::*;
use PropertyObservable::*;
#[derive(Clone, Debug)]
pub struct ParameterActionDirection {
    pub coordinate: ActiveParameter,
    pub value: f64,
}
#[derive(Clone, Debug, Default)]
pub struct DensityActionDirection {
    pub temperature: f64,
    pub molar_density: f64,
    pub composition: Vec<f64>,
    pub parameter: Vec<ParameterActionDirection>,
}
#[derive(Clone, Debug, Default)]
pub struct PressureActionDirection {
    pub temperature: f64,
    pub pressure: f64,
    pub composition: Vec<f64>,
    pub parameter: Vec<ParameterActionDirection>,
}
#[derive(Clone, Debug)]
pub struct PropertyActionResult {
    pub observable: PropertyObservable,
    pub component: Option<usize>,
    pub pair: Option<(usize, usize)>,
    pub diffusion_references: Vec<DiffusionReference>,
    pub unit: &'static str,
    pub form: Option<&'static str>,
    pub diagnostic: Option<&'static str>,
    pub transport_refusal: Option<TransportIssue>,
    pub value: Option<f64>,
    pub action: Option<f64>,
    pub status: PropertyActionStatus,
    pub energy_order: usize,
}
#[derive(Clone, Debug)]
pub struct PropertyActionBatch {
    pub results: Vec<PropertyActionResult>,
    pub maximum_energy_order: usize,
    pub density_status: PropertyActionStatus,
    pub density_message: String,
    pub molar_density: Option<f64>,
    pub density_action: Vec<f64>,
    pub density_mixed_action: Option<f64>,
    pub root: Option<DensityRoot>,
    pub density_convergence: Option<Convergence>,
    pub first_numerical_failure: Option<Convergence>,
    pub site_conditioning: Option<Arc<NumericalRank>>,
    pub association_residual: Option<f64>,
    pub pressure_coefficient_residual: f64,
}

impl PropertyObservable {
    fn kind(self) -> usize {
        match self {
            LogFugacityCoefficient
            | Pressure
            | CompressibilityFactor
            | Viscosity
            | ThermalConductivity
            | SelfDiffusion
            | MaxwellStefanDiffusion
            | IndependentIonConductivity
            | BulkRelativePermittivity => 0,
            TotalGibbs => 2,
            o if (o as usize) < 15 => o as usize % 5,
            _ => 3,
        }
    }
    fn rows(self, n: usize) -> impl Iterator<Item = Row> {
        let layout = match self {
            LogFugacityCoefficient | SelfDiffusion => RowLayout::Component,
            MaxwellStefanDiffusion => RowLayout::UnorderedPair,
            _ => RowLayout::Scalar,
        };
        layout.rows(n)
    }
}

/// Row identity is independent of how a property is evaluated.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RowLayout {
    Scalar,
    Component,
    UnorderedPair,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Row {
    pub component: Option<usize>,
    pub pair: Option<(usize, usize)>,
}
impl RowLayout {
    pub fn rows(self, n: usize) -> impl Iterator<Item = Row> {
        let count = if self == Self::Scalar { 1 } else { n };
        (0..count).flat_map(move |i| {
            let partners = if self == Self::UnorderedPair {
                i + 1..n
            } else {
                0..1
            };
            partners.map(move |j| Row {
                component: (self == Self::Component).then_some(i),
                pair: (self == Self::UnorderedPair).then_some((i, j)),
            })
        })
    }
}
type J = Jet<f64, 16>;
type Value = Result<J, PropertyActionStatus>;
// The energy kernel accepts at most five labels. The explicit length keeps
// a short key distinct from a longer key ending in temperature labels.
#[derive(Clone, Copy, Default, PartialEq)]
struct PartialKey {
    axes: [usize; 5],
    len: usize,
}

#[derive(Default)]
struct Partials {
    inline: [Option<(PartialKey, Value)>; 8],
    overflow: Vec<(PartialKey, Value)>,
}
impl Partials {
    fn clear(&mut self) {
        self.inline.fill(None);
        self.overflow.clear();
    }
    fn get(&self, key: PartialKey) -> Option<Value> {
        self.inline
            .iter()
            .flatten()
            .chain(&self.overflow)
            .find(|(k, _)| *k == key)
            .map(|&(_, v)| v)
    }
    fn insert(&mut self, key: PartialKey, value: Value) {
        if let Some(slot) = self.inline.iter_mut().find(|v| v.is_none()) {
            *slot = Some((key, value));
        } else {
            self.overflow.push((key, value));
        }
    }
}
/// Point data declared for this model and state, in component order (m²/s).
#[derive(Clone, Copy, Debug)]
pub struct IonDiffusivities<'a> {
    pub source_id: &'a str,
    pub values: &'a [Option<f64>],
}

struct Path<'a> {
    liquid: bool,
    ions: Option<IonDiffusivities<'a>>,
    model: &'a HelmholtzModel,
    t: J,
    rho: J,
    x: Vec<J>,
    theta: Vec<J>,
    target: Option<J>,
    replay: Option<f64>,
    k: usize,
    regular: bool,
    cache: RefCell<Partials>,
    workspace: Option<&'a RefCell<&'a mut crate::Workspace>>,
    center: OnceCell<epcsaft_eos::association::AcceptedCenter>,
    amounts: Vec<f64>,
    site_conditioning: OnceCell<Arc<NumericalRank>>,
    association_residual: Cell<Option<f64>>,
    binary: crate::transport::binary::Prepared,
    references: RefCell<Vec<DiffusionReference>>,
    row_issue: Cell<Option<(Option<TransportIssue>, &'static str)>>,
}
impl<'a> Path<'a> {
    fn new(
        model: &'a HelmholtzModel,
        t: f64,
        rho: f64,
        x: &[f64],
        d: &[PressureActionDirection],
        pressure: Option<f64>,
    ) -> Self {
        let seed = |v: f64, f: &dyn Fn(&PressureActionDirection) -> f64| {
            let mut c = [0.; 16];
            c[0] = v;
            for (i, a) in d.iter().enumerate() {
                c[1 << i] = f(a)
            }
            J::from_lanes(c)
        };
        let z = &model.parameters().fixed.charge_number;
        let regular = !z.iter().zip(x).any(|(&z, &a)| z != 0 && a > 0.);
        Self {
            model,
            t: seed(t, &|d| d.temperature),
            rho: seed(rho, &|d| if pressure.is_some() { 0. } else { d.pressure }),
            x: x.iter()
                .enumerate()
                .map(|(i, &v)| seed(v, &|d| d.composition[i]))
                .collect(),
            theta: model
                .active_parameter_values()
                .iter()
                .enumerate()
                .map(|(i, &a)| {
                    seed(a, &|d| {
                        d.parameter
                            .iter()
                            .filter(|a| a.coordinate == model.active_parameters()[i])
                            .map(|q| q.value)
                            .sum()
                    })
                })
                .collect(),
            replay: None,
            target: pressure.map(|p| seed(p, &|d| d.pressure)),
            k: d.len(),
            regular,
            liquid: false,
            ions: None,
            cache: Default::default(),
            workspace: None,
            center: Default::default(),
            amounts: x.to_vec(),
            site_conditioning: Default::default(),
            association_residual: Default::default(),
            binary: Default::default(),
            references: Default::default(),
            row_issue: Default::default(),
        }
    }
    fn f(&self, axes: &[usize]) -> Value {
        if self.k + axes.len() > 5 {
            return Err(EnergyOrderUnavailable);
        }
        let mut key = PartialKey {
            len: axes.len(),
            ..Default::default()
        };
        key.axes[..axes.len()].copy_from_slice(axes);
        if let Some(a) = self.cache.borrow().get(key) {
            return a;
        }
        let value = self.partial(axes);
        self.cache.borrow_mut().insert(key, value);
        value
    }
    fn ionic_motion(&self) -> usize {
        let z = &self.model.parameters().fixed.charge_number;
        (0..self.k)
            .filter(|j| {
                self.x
                    .iter()
                    .zip(z)
                    .any(|(a, &z)| z != 0 && a.lanes()[1 << j] != 0.)
            })
            .count()
    }
    // The ion chemical potential contains sqrt(I) times an amplitude
    // proportional to sqrt(rho / (T epsilon)^3). A mixed derivative survives
    // precisely when the other (pressure-closed) label leaves it stationary.
    fn stationary_screening_amplitude(&self) -> Result<bool, PropertyActionStatus> {
        let charge = &self.model.parameters().fixed.charge_number;
        let Some(mask) = [1, 2].into_iter().find(|&m| {
            self.x
                .iter()
                .zip(charge)
                .all(|(a, &z)| z == 0 || a.lanes()[m] == 0.)
        }) else {
            return Ok(false);
        };
        let pair = |a: J| [a.center(), a.lanes()[mask]];
        let fractions = self.x.iter().map(|&a| pair(a).to_vec()).collect::<Vec<_>>();
        let theta = self
            .theta
            .iter()
            .map(|a| a.lanes()[mask])
            .collect::<Vec<_>>();
        let eps = self
            .model
            .bulk_relative_permittivity_series(&pair(self.t), &pair(self.rho), &fractions, &theta)
            .map_err(energy::classify)?;
        let screening_stationarity = self.rho.lanes()[mask] / self.rho.center()
            - 3. * (self.t.lanes()[mask] / self.t.center() + eps[1] / eps[0]);
        Ok(screening_stationarity == 0.)
    }
    fn support(&self, component: Option<usize>) -> Result<(), PropertyActionStatus> {
        let p = &self.model.parameters().fixed;
        if self.regular && p.electrolyte_form.declared() {
            let ions = self.ionic_motion();
            let ion_row = component.is_some_and(|i| p.charge_number[i] != 0);
            if ions > 0 || ion_row {
                use epcsaft_core::parameters::{
                    PermittivityForm, density_temperature_permittivity, local_field_permittivity,
                    solvent_weighted_permittivity,
                };
                let form = p.permittivity_form;
                let has_solvent = self.x.iter().enumerate().any(|(i, a)| {
                    a.center() > 0.
                        && if solvent_weighted_permittivity(form) {
                            p.permittivity_solvent[i] != 0
                        } else {
                            p.charge_number[i] == 0
                                && (local_field_permittivity(form)
                                    || density_temperature_permittivity(form)
                                    || form.is(PermittivityForm::DipolarPerturbation)
                                    || p.relative_permittivity[i] > 0.
                                    || p.permittivity_term_component.contains(&(i as i32)))
                        }
                });
                if !has_solvent {
                    return Err(IonicInsertion);
                }
            }
            if ions > 1
                || (ion_row
                    && ions == 1
                    && (self.k != 2 || !self.stationary_screening_amplitude()?))
                || (ions > 0
                    && self.k >= 2
                    && p.cation_mixing
                        .iter()
                        .any(|a| a.unsymmetrical(&p.charge_number)))
            {
                return Err(IonicInsertion);
            }
        }
        Ok(())
    }
    fn ideal(&self, kind: usize, gibbs: bool) -> Value {
        let thermo = self.model.thermochemistry().ok_or(MissingThermochemistry)?;
        let t = self.t;
        let r = J::from_f64(R);
        let mut out = J::ZERO;
        for (a, intervals) in self.x.iter().zip(&thermo.component_intervals) {
            if a.lanes().iter().all(|&v| v == 0.) {
                continue;
            }
            if intervals.is_empty() {
                return Err(MissingThermochemistry);
            }
            let i = ideal::interval(intervals, t.center()).ok_or(OutsideInterval)?;
            if (t.center() == i.lower || t.center() == i.upper)
                && t.lanes()[1..].iter().any(|&v| v != 0.)
            {
                return Err(ThermalBoundary);
            }
            let q = ideal::thermal(&i.correlation, t, thermo.standard_pressure)
                .map_err(energy::classify)?;
            let term = match kind {
                0 | 1 => q.h,
                2 => {
                    let mix = if a.center() > 0. {
                        *a
                    } else {
                        let tangent: Vec<_> =
                            (0..self.k).filter(|j| a.lanes()[1 << j] == 0.).collect();
                        if tangent.is_empty()
                            || (gibbs && tangent.len() == 1 && t.lanes()[1 << tangent[0]] != 0.)
                        {
                            return Err(SupportChange);
                        }
                        J::ONE
                    };
                    q.s - r * (mix * self.rho * r * t / J::from_f64(thermo.standard_pressure)).log()
                }
                _ => q.cp,
            };
            out += *a * term;
        }
        Ok(match kind {
            1 => out - r * t,
            4 => out - r,
            _ => out,
        })
    }
    fn response(&self) -> Result<(J, J), PropertyActionStatus> {
        let r = J::from_f64(R);
        let pv = -r * self.t * (self.rho * self.rho + self.f(&[1, 1])?);
        if pv.center() >= 0. || !pv.center().is_finite() {
            return Err(PressureSingular);
        }
        let pt = r * ((self.rho - self.f(&[1])?) - self.t * self.f(&[0, 1])?);
        Ok((J::ONE / pv, pt))
    }
    fn residual(&self, kind: usize) -> Value {
        let r = J::from_f64(R);
        let t = self.t;
        let ft = self.f(&[0])?;
        Ok(match kind {
            0 | 1 => {
                let u = -r * (t * t * ft);
                if kind == 0 {
                    u - r * (t * (J::ONE / self.rho) * self.f(&[1])?)
                } else {
                    u
                }
            }
            2 => -r * (self.f(&[])? + t * ft),
            _ => {
                let cv = -r * (J::from_f64(2.) * (t * ft) + t * t * self.f(&[0, 0])?);
                if kind == 4 {
                    cv
                } else {
                    let (vp, pt) = self.response()?;
                    cv - t * (pt * pt * vp) - r
                }
            }
        })
    }
    fn eos_pressure(&self) -> Value {
        self.support(None)?;
        Ok(J::from_f64(R) * self.t * (self.rho - self.f(&[1])?))
    }
    fn value(&self, o: PropertyObservable, i: Option<usize>) -> Value {
        let kind = o.kind();
        if (o as usize) < 5 {
            return self.ideal(kind, false);
        }

        if o == BulkRelativePermittivity {
            use epcsaft_eos::dielectric::{self, DielectricError, DielectricUseMode};
            let p = crate::parameters::lift(
                self.model.parameters(),
                self.model.active_parameters(),
                &self.theta,
            );
            return dielectric::response(
                self.t,
                self.rho,
                &self.x,
                &p,
                DielectricUseMode::State,
                &mut Default::default(),
            )
            .map(|r| r.epsilon)
            .map_err(|e| {
                let message = match e {
                    DielectricError::Declaration(_) => "no permittivity form selected",
                    DielectricError::BulkPermittivityDomain(_)
                    | DielectricError::FluidDomain(_) => "outside the permittivity model domain",
                };
                self.row_issue.set(Some((None, message)));
                energy::classify(e.into())
            });
        }
        self.support(i)?;
        let t = self.t;
        let rho = self.rho;
        match o {
            Pressure | CompressibilityFactor => {
                let mut value = if o == Pressure {
                    self.target.map_or_else(|| self.eos_pressure(), Ok)?
                } else {
                    J::ONE - (J::ONE / rho) * self.f(&[1])?
                };
                if let Some(p) = self.replay {
                    let mut lanes = *value.lanes();
                    lanes[0] = if o == Pressure {
                        p
                    } else {
                        p / (rho.center() * R * t.center())
                    };
                    value = J::from_lanes(lanes);
                }
                Ok(value)
            }
            LogFugacityCoefficient => {
                let log_z = if let Some(p) = self.target {
                    // Keep the direct Z value. Differentiate its logarithm by
                    // factor so independent P and T labels have no cancelling
                    // cross terms that can swamp the mixed density response.
                    let z = p.center() / (R * t.center() * rho.center());
                    if z <= 0. {
                        return Err(CentralPropertyUnavailable);
                    }
                    let mut lanes = *(p.log() - t.log() - rho.log()).lanes();
                    lanes[0] = z.ln();
                    J::from_lanes(lanes)
                } else {
                    let z = self.value(CompressibilityFactor, None)?;
                    if z.center() <= 0. {
                        return Err(CentralPropertyUnavailable);
                    }
                    z.log()
                };
                Ok(self.f(&[2 + i.unwrap()])? - log_z)
            }
            TotalGibbs => {
                Ok(self.value(TotalEnthalpy, None)?
                    - t * (self.residual(2)? + self.ideal(2, true)?))
            }
            o if (o as usize) < 15 => {
                let a = self.residual(kind)?;
                if (o as usize) < 10 {
                    Ok(a)
                } else {
                    Ok(a + self.ideal(kind, false)?)
                }
            }
            MolarVolumeTemperatureDerivative
            | MolarVolumePressureDerivative
            | IsothermalCompressibility
            | IsobaricExpansivity
            | SpeedOfSound
            | JouleThomsonCoefficient => {
                let (vp, pt) = self.response()?;
                let vt = -pt * vp;
                match o {
                    MolarVolumeTemperatureDerivative => Ok(vt),
                    MolarVolumePressureDerivative => Ok(vp),
                    IsothermalCompressibility => Ok(-rho * vp),
                    IsobaricExpansivity => Ok(rho * vt),
                    SpeedOfSound | JouleThomsonCoefficient => {
                        let cp = self.value(TotalIsobaricHeatCapacity, None)?;
                        if cp.center() <= 0. {
                            return Err(CentralPropertyUnavailable);
                        }
                        if o == JouleThomsonCoefficient {
                            return Ok((t * vt - J::ONE / rho) / cp);
                        }
                        let mut mass = J::ZERO;
                        for (i, a) in self.x.iter().enumerate() {
                            let m = self
                                .model
                                .parameters()
                                .fixed
                                .molar_mass_kg_per_mol
                                .get(i)
                                .copied()
                                .unwrap_or_default();
                            if m <= 0. && a.lanes().iter().any(|&v| v != 0.) {
                                return Err(MissingMolarMass);
                            }
                            mass += *a * J::from_f64(m)
                        }
                        let cv = self.value(TotalIsochoricHeatCapacity, None)?;
                        if cv.center() <= 0. {
                            return Err(CentralPropertyUnavailable);
                        }
                        Ok((-cp / (cv * vp * rho * rho * mass)).sqrt())
                    }
                    _ => unreachable!("response observables"),
                }
            }
            _ => unreachable!("caloric observables"),
        }
    }
    fn batch(
        &self,
        obs: &[PropertyObservable],
        density_status: PropertyActionStatus,
        components: Option<&[usize]>,
    ) -> PropertyActionBatch {
        let mut results = vec![];
        let mut center = Path::new(
            self.model,
            self.t.center(),
            self.rho.center(),
            &self.amounts,
            &[],
            self.target.map(|a| a.center()),
        );
        center.replay = self.replay;
        center.liquid = self.liquid;
        center.ions = self.ions;
        center.workspace = self.workspace;
        for &o in obs {
            for Row { component: i, pair } in o.rows(self.x.len()) {
                if let (Some(indices), Some(j)) = (components, i)
                    && !indices.contains(&j)
                {
                    continue;
                }
                let controlled = self.target.is_some() && o == Pressure;
                let form = self.form(o, i);
                let order = if form == Some("binary_entropy") {
                    4 + usize::from(self.k >= 2)
                } else if controlled
                    || (matches!(o, IndependentIonConductivity | BulkRelativePermittivity)
                        && self.target.is_none())
                {
                    0
                } else {
                    self.k + 1 + usize::from(o.kind() >= 3)
                };
                let read = |path: &Path<'_>| {
                    if matches!(
                        o,
                        Viscosity
                            | ThermalConductivity
                            | SelfDiffusion
                            | MaxwellStefanDiffusion
                            | IndependentIonConductivity
                    ) {
                        path.transport(o, i, pair)
                    } else {
                        path.value(o, i)
                    }
                };
                let v = if controlled {
                    Ok(self.target.unwrap())
                } else if density_status != Available
                    && !matches!(
                        o,
                        IdealEnthalpy
                            | IdealInternalEnergy
                            | IdealIsobaricHeatCapacity
                            | IdealIsochoricHeatCapacity
                    )
                {
                    Err(density_status)
                } else {
                    read(self)
                };
                let mut status = v.err().unwrap_or(Available);
                let value = v
                    .or_else(|_| read(&center))
                    .ok()
                    .map(|a| a.center())
                    .filter(|v| v.is_finite());
                let action = v
                    .ok()
                    .filter(|_| self.k > 0)
                    .map(|a| a.lanes()[(1 << self.k) - 1])
                    .filter(|a| a.is_finite());
                if status == Available && (value.is_none() || (self.k > 0 && action.is_none())) {
                    status = Nonfinite
                }
                let (transport_refusal, diagnostic) = self
                    .row_issue
                    .take()
                    .map_or((None, None), |(issue, message)| (issue, Some(message)));
                results.push(PropertyActionResult {
                    observable: o,
                    component: i,
                    pair,
                    unit: dense::unit(o),
                    form,
                    diffusion_references: if v.is_ok() {
                        self.references.take()
                    } else {
                        center.references.take()
                    },
                    transport_refusal,
                    diagnostic: if o == IndependentIonConductivity && action.is_some() {
                        Some("conditional_fixed_diffusivities")
                    } else {
                        diagnostic
                    },
                    value,
                    action,
                    status,
                    energy_order: order,
                })
            }
        }
        PropertyActionBatch {
            maximum_energy_order: results.iter().map(|r| r.energy_order).max().unwrap_or(0),
            results,
            density_status,
            density_message: String::new(),
            molar_density: Some(self.rho.center()),
            density_action: vec![],
            density_mixed_action: None,
            root: None,
            density_convergence: None,
            first_numerical_failure: None,
            site_conditioning: self
                .site_conditioning
                .get()
                .or_else(|| center.site_conditioning.get())
                .cloned(),
            association_residual: self
                .association_residual
                .get()
                .or(center.association_residual.get()),
            pressure_coefficient_residual: 0.,
        }
    }
}

impl HelmholtzModel {
    pub(crate) fn validate_actions(
        &self,
        t: f64,
        input: f64,
        x: &[f64],
        obs: &[PropertyObservable],
        d: &[PressureActionDirection],
        formal: bool,
    ) -> Result<(), Failure> {
        self.validate_electroneutrality(x)?;
        require(
            positive(t)
                && positive(input)
                && obs.iter().enumerate().all(|(i, o)| !obs[..i].contains(o)),
            "state or duplicate observable",
        )?;
        for (index, a) in d.iter().enumerate() {
            require(
                a.temperature.is_finite()
                    && a.pressure.is_finite()
                    && a.composition.len() == x.len()
                    && a.composition.iter().all(|v| v.is_finite()),
                "direction",
            )?;
            for item in &a.parameter {
                require(item.value.is_finite(), "direction parameter")?;
                if !self.active_parameters().contains(&item.coordinate) {
                    item.coordinate
                        .validate_coordinate(self.parameters(), false)?;
                    return Err(crate::parameters::invalid("unbound action parameter"));
                }
            }
            let balanced = |charge: bool| {
                let (sum, scale) = a
                    .composition
                    .iter()
                    .zip(&self.parameters().fixed.charge_number)
                    .fold((0., 0.), |(s, l), (&v, &z)| {
                        let term = if charge { v * f64::from(z) } else { v };
                        (s + term, l + term.abs())
                    });
                sum.abs() <= policy::COMPOSITION_SUM_TOLERANCE.value * scale.max(1.)
            };
            if !balanced(false) {
                return Err(Failure::Declaration(
                    format!("direction[{index}]: composition balance"),
                    None,
                ));
            }
            if !formal && !balanced(true) {
                return Err(Failure::Declaration(
                    format!("direction[{index}]: charge balance"),
                    None,
                ));
            }
        }
        Ok(())
    }
    /// Validate the complete request before resolving its single pressure
    /// center. Independent first columns share both the root and any refusal.
    #[allow(clippy::too_many_arguments)]
    pub fn pressure_action_batches(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        branch: DensityBranch,
        obs: &[PropertyObservable],
        dirs: &[PressureActionDirection],
        anchor: Option<f64>,
        first_workers: Option<usize>,
    ) -> Result<Vec<PropertyActionBatch>, Failure> {
        self.pressure_action_batches_with_ions(
            t,
            p,
            x,
            branch,
            obs,
            dirs,
            anchor,
            first_workers,
            None,
        )
    }
    #[allow(clippy::too_many_arguments)]
    pub fn pressure_action_batches_with_ions(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        branch: DensityBranch,
        obs: &[PropertyObservable],
        dirs: &[PressureActionDirection],
        anchor: Option<f64>,
        first_workers: Option<usize>,
        ions: Option<IonDiffusivities<'_>>,
    ) -> Result<Vec<PropertyActionBatch>, Failure> {
        if first_workers.is_some() {
            require(!dirs.is_empty(), "empty first directions")?;
        } else {
            require(dirs.len() <= 3, "pressure action order")?;
        }
        self.validate_actions(t, p, x, obs, dirs, false)?;
        let root = self.pressure_center(t, p, x, branch, anchor);
        let column = |d: &[PressureActionDirection]| {
            let mut batch = match &root {
                Ok(r) => self.selected_at_root(t, p, x, obs, d, r, None, ions),
                Err(_) => self.resolved(t, p, x, obs, d, &root),
            };
            if let Ok(r) = &root
                && r.convergence.stop != epcsaft_core::convergence::Stop::Converged
            {
                batch.density_message = epcsaft_core::convergence::describe(&r.convergence);
                // A retained endpoint is evidence of the failed pressure closure.
                // It cannot establish a side or a count of admitted roots.
                if let Some(endpoint) = &mut batch.root {
                    endpoint.stable_root_count = None;
                    endpoint.branch = DensityBranch::Unspecified;
                    endpoint.density_loop = Default::default();
                }
            }
            batch
        };
        let Some(workers) = first_workers else {
            return Ok(vec![column(dirs)]);
        };
        let run = |chunk: &[PressureActionDirection]| {
            chunk
                .iter()
                .map(|d| column(std::slice::from_ref(d)))
                .collect::<Vec<_>>()
        };
        let count = workers.max(1).min(dirs.len());
        if count == 1 || root.is_err() {
            return Ok(run(dirs));
        }
        std::thread::scope(|scope| {
            let handles = dirs
                .chunks(dirs.len().div_ceil(count))
                .map(|chunk| scope.spawn(move || run(chunk)))
                .collect::<Vec<_>>();
            let mut output = Vec::with_capacity(dirs.len());
            for h in handles {
                output.extend(
                    h.join()
                        .map_err(|_| Failure::Arithmetic("pressure action worker panicked"))?,
                );
            }
            Ok(output)
        })
    }

    pub fn density_actions(
        &self,
        t: f64,
        rho: f64,
        x: &[f64],
        obs: &[PropertyObservable],
        d: &[DensityActionDirection],
    ) -> Result<PropertyActionBatch, Failure> {
        self.density_actions_with_ions(t, rho, x, obs, d, DensityBranch::Unspecified, None)
    }
    #[allow(clippy::too_many_arguments)]
    pub fn density_actions_with_ions(
        &self,
        t: f64,
        rho: f64,
        x: &[f64],
        obs: &[PropertyObservable],
        d: &[DensityActionDirection],
        branch: DensityBranch,
        ions: Option<IonDiffusivities<'_>>,
    ) -> Result<PropertyActionBatch, Failure> {
        require(d.len() <= 3, "density action order")?;
        let dirs = d
            .iter()
            .map(|a| PressureActionDirection {
                temperature: a.temperature,
                pressure: a.molar_density,
                composition: a.composition.clone(),
                parameter: a.parameter.clone(),
            })
            .collect::<Vec<_>>();
        self.validate_actions(t, rho, x, obs, &dirs, false)?;
        self.validate_point(t, 1. / rho, x)?;
        if !self.parameters().fixed.ideal_gas {
            require(
                rho < self.molar_density_upper_bound(t, x)?,
                "density outside the fluid domain",
            )?;
        }
        let mut path = Path::new(self, t, rho, x, &dirs, None);
        path.liquid = branch == DensityBranch::Liquid;
        path.ions = ions;
        if !self.parameters().fixed.ideal_gas
            && obs
                .iter()
                .any(|o| matches!(o, Pressure | CompressibilityFactor | LogFugacityCoefficient))
        {
            use crate::density::{
                isothermal_pressure_series, pressure_publication_replay, wider_pressure,
            };
            path.replay = crate::with_workspace(self, |ws| {
                let q = isothermal_pressure_series(self.parameters(), t, rho, x, &mut ws.density)?;
                if pressure_publication_replay(
                    &q,
                    R * t,
                    self.solver_options().value(policy::SolverOption::Density),
                ) {
                    Ok(Some(
                        wider_pressure(self.parameters(), t, rho, x, &mut ws.density)?.pressure,
                    ))
                } else {
                    Ok(None)
                }
            })
            .ok()
            .flatten();
        }
        Ok(path.batch(obs, Available, None))
    }
}
