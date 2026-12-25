//! Projection of the solved path. Phase volumes and outlet enthalpies are
//! extensive. Property reads use the normalized, electroneutral density chart.
use super::{
    actions::{Center, SolvedStateObservable},
    admission::{Admitted, QualifiedState},
    norm,
};
use crate::{
    layout::Coordinate,
    problem::{SolvedStateActionStatus as Status, SolvedStateObservableKind as Kind},
    rows::{self, PhasePoint, RowSeries},
};
use epcsaft_core::{Scalar, Taylor, physical_constants::GAS_CONSTANT_J_PER_MOL_K as R};
use epcsaft_props::actions::{
    DensityActionDirection, ParameterActionDirection, PropertyActionStatus as P,
    PropertyObservable as O,
};
type Poly = Taylor<f64, 4>;
fn status(s: P) -> Status {
    match s {
        P::Available => Status::Available,
        P::MissingThermochemistry => Status::MissingThermochemistry,
        P::OutsideInterval => Status::OutsideInterval,
        P::ThermalBoundary => Status::ThermalBoundary,
        P::SupportChange => Status::SupportChange,
        P::IonicInsertion => Status::IonicInsertion,
        P::AssociationSingular => Status::AssociationSingular,
        P::AssociationIllConditioned => Status::AssociationIllConditioned,
        P::AssociationResidual => Status::AssociationResidual,
        P::DensityUnavailable => Status::DensityUnavailable,
        P::PressureSingular => Status::PressureSingular,
        P::CentralPropertyUnavailable | P::MissingMolarMass => Status::CentralPropertyUnavailable,
        P::Nonfinite => Status::Nonfinite,
        P::EnergyOrderUnavailable | P::UnlikeEnergyRoot => Status::EnergyOrderUnavailable,
    }
}
pub(super) struct Projection<'a, 's> {
    pub detail: std::cell::Cell<Option<&'static str>>,
    pub qualified: &'a QualifiedState<'s>,
    pub at: &'a PhasePoint,
    pub center: Option<&'a Center<'s>>,
    pub rows: &'a RowSeries,
    pub control: &'a [f64],
    pub state: &'a [Vec<f64>],
    pub order: usize,
}
impl QualifiedState<'_> {
    pub(super) fn needs_fifth_order(&self, o: SolvedStateObservable, ds: &[Vec<f64>]) -> bool {
        let c = self.system;
        ds.len() == 3
            && self.has_caloric_reference()
            && matches!(
                o.property,
                Some(
                    O::TotalIsobaricHeatCapacity
                        | O::IdealIsobaricHeatCapacity
                        | O::TotalIsochoricHeatCapacity
                        | O::IdealIsochoricHeatCapacity
                )
            )
            && ds.iter().all(|d| {
                c.inputs().specification.temperature.is_free()
                    || d[0] != 0.
                    || (c.inputs().specification.pressure.is_free() || d[1] != 0.)
                        && c.inputs().reactions.iter().any(|r| {
                            r.reference
                                .is_some_and(|a| a.reference_pressure_pa.is_none())
                        })
                    || norm(&d[2 + c.inputs().species.len()..rows::control_width(c)]) > 0.
            })
    }
}
impl<'a, 's> Projection<'a, 's> {
    pub(super) fn from_center(
        center: &'a Center<'s>,
        rows: &'a RowSeries,
        control: &'a [f64],
        state: &'a [Vec<f64>],
        order: usize,
    ) -> Self {
        Self {
            detail: Default::default(),
            qualified: &center.state,
            at: &center.at,
            center: Some(center),
            rows,
            control,
            state,
            order,
        }
    }
    fn poly(&self, f: impl Fn(usize) -> f64) -> Poly {
        Poly::from_coefficients(std::array::from_fn(
            |k| if k <= self.order { f(k) } else { 0. },
        ))
    }
    fn amount(&self, p: usize) -> Poly {
        self.poly(|k| {
            let a = &self.rows.phase[k][p];
            a[a.len() - 2]
        })
    }
    fn pressure(&self, p: usize) -> Poly {
        self.poly(|k| {
            self.rows.pressure[k] + self.rows.pressure_offsets.get(k).map_or(0., |v| v[p])
        })
    }
    fn volume(&self, p: usize) -> Poly {
        self.poly(|k| self.rows.phase[k][p][1])
    }
    fn composition(&self, p: usize) -> Vec<Poly> {
        let mut x: Vec<_> = (0..self.qualified.system.inputs().species.len())
            .map(|i| self.poly(|k| self.rows.phase[k][p][2 + i]))
            .collect();
        let total = x.iter().fold(Poly::ZERO, |s, &a| s + a);
        for a in &mut x {
            *a /= total;
        }
        x
    }
    fn density(&self, p: usize) -> Poly {
        let total = if self
            .qualified
            .system
            .model()
            .helmholtz()
            .is_some_and(|m| m.parameters().fixed.ideal_gas)
        {
            let n = self.qualified.system.inputs().species.len();
            self.poly(|k| self.rows.phase[k][p][2..2 + n].iter().sum())
        } else {
            Poly::ONE
        };
        total / self.volume(p)
    }
    fn mu(&self, p: usize, i: usize) -> Admitted<Poly> {
        let c = self.qualified.system;
        let m = c.model().helmholtz().ok_or(Status::DensityUnavailable)?;
        let f = &self.at.phases[p];
        let w = rows::control_width(c);
        let mut unit = vec![0.; w];
        unit[2 + i] = 1.;
        let contraction = |indices: &[usize]| -> Admitted<f64> {
            let mut ds = vec![unit.clone()];
            ds.extend(indices.iter().map(|&k| self.rows.phase[k][p][..w].to_vec()));
            let a = m
                .residual_energy_action(self.at.temperature, f.volume, &f.composition, &ds)
                .map_err(|_| Status::CentralPropertyUnavailable)?;
            a.action.ok_or(status(a.status))
        };
        let mut a = [0.; 4];
        a[0] = f.derivative.gradient[2 + i];
        for (k, v) in a.iter_mut().enumerate().take(self.order + 1).skip(1) {
            *v = contraction(&[k])?
                + match k {
                    2 => contraction(&[1, 1])? / 2.,
                    3 => contraction(&[1, 2])? + contraction(&[1, 1, 1])? / 6.,
                    _ => 0.,
                };
        }
        Ok(Poly::from_coefficients(a))
    }
    fn ideal_calorics<const N: usize>(&self, p: usize, o: O) -> Admitted<[Poly; 6]> {
        let y = (0..self.state[0].len())
            .map(|i| Taylor::<f64, N>::from_coefficients(std::array::from_fn(|j| self.state[j][i])))
            .collect::<Vec<_>>();
        let d = self
            .control
            .iter()
            .map(|&v| Taylor::seed(0., v))
            .collect::<Vec<_>>();
        let th = rows::targets::ideal_calorics(
            self.qualified.system,
            &y,
            &d,
            p,
            &self.at.present,
            &self.qualified.solid_calorics,
            o,
        )
        .map_err(super::admission::row_status)?;
        Ok(th.map(|v| self.poly(|j| v.coefficients()[j])))
    }
    fn property(&self, p: usize, o: O, i: usize) -> Admitted<Poly> {
        let c = self.qualified.system;
        let model = c.model().helmholtz().ok_or(Status::DensityUnavailable)?;
        let residual = match o {
            O::IdealEnthalpy | O::TotalEnthalpy => Some(O::ResidualEnthalpy),
            O::IdealEntropy | O::TotalEntropy => Some(O::ResidualEntropy),
            O::IdealInternalEnergy | O::TotalInternalEnergy => Some(O::ResidualInternalEnergy),
            O::IdealIsobaricHeatCapacity | O::TotalIsobaricHeatCapacity => {
                Some(O::ResidualIsobaricHeatCapacity)
            }
            O::IdealIsochoricHeatCapacity | O::TotalIsochoricHeatCapacity => {
                Some(O::ResidualIsochoricHeatCapacity)
            }
            _ => None,
        };
        if let Some(eos) = residual
            && self.qualified.has_caloric_reference()
        {
            let [h, s, cp, gp, gtp, gpp] = self.caloric_reference(p, o)?;
            let t = self.poly(|j| self.rows.temperature[j]);
            let ideal = match eos {
                O::ResidualEnthalpy => h,
                O::ResidualEntropy => s,
                O::ResidualInternalEnergy => h - Poly::constant(R) * t - self.pressure(p) * gp,
                O::ResidualIsobaricHeatCapacity => cp,
                _ => {
                    let vt = self.property(p, O::MolarVolumeTemperatureDerivative, i)?;
                    let vp = self.property(p, O::MolarVolumePressureDerivative, i)?;
                    if (vp + gpp).center() == 0. || vp.center() == 0. {
                        return Err(Status::PressureSingular);
                    }
                    cp - Poly::constant(R)
                        + t * ((vt + gtp) * (vt + gtp) / (vp + gpp) - vt * vt / vp)
                }
            };
            return if matches!(
                o,
                O::IdealEnthalpy
                    | O::IdealEntropy
                    | O::IdealInternalEnergy
                    | O::IdealIsobaricHeatCapacity
                    | O::IdealIsochoricHeatCapacity
            ) {
                Ok(ideal)
            } else {
                Ok(ideal + self.property(p, eos, i)?)
            };
        }
        let x = self.composition(p);
        let rho = self.density(p);
        let x0 = x.iter().map(|a| a.center()).collect::<Vec<_>>();
        let direction = |k: usize| {
            let mut composition: Vec<_> = x.iter().map(|a| a.coefficients()[k]).collect();
            let z = &model.parameters().fixed.charge_number;
            let (mut count, mut z1, mut zz, mut total, mut charge) = (0., 0., 0., 0., 0.);
            for (j, &a) in composition.iter().enumerate() {
                let q = f64::from(z[j]);
                total += a;
                charge += a * q;
                if x0[j] > 0. {
                    count += 1.;
                    z1 += q;
                    zz += q * q;
                }
            }
            let det = count * zz - z1 * z1;
            let (a, b) = if det == 0. {
                (total / count, 0.)
            } else {
                (
                    (total * zz - charge * z1) / det,
                    (count * charge - z1 * total) / det,
                )
            };
            for (j, v) in composition.iter_mut().enumerate() {
                if x0[j] > 0. {
                    *v -= a + b * f64::from(z[j]);
                }
            }
            DensityActionDirection {
                temperature: self.rows.temperature[k],
                molar_density: rho.coefficients()[k],
                composition,
                parameter: model
                    .active_parameters()
                    .iter()
                    .enumerate()
                    .map(|(j, coordinate)| ParameterActionDirection {
                        coordinate: coordinate.clone(),
                        value: self.rows.phase[k][p][2 + x.len() + j],
                    })
                    .collect(),
            }
        };
        let read = |indices: &[usize]| -> Admitted<f64> {
            let ds = indices.iter().copied().map(direction).collect::<Vec<_>>();
            let batch = model
                .density_actions(self.rows.temperature[0], rho.center(), &x0, &[o], &ds)
                .map_err(|_| Status::CentralPropertyUnavailable)?;
            let item = &batch.results[if o == O::LogFugacityCoefficient { i } else { 0 }];
            if item.status != P::Available {
                return Err(status(item.status));
            }
            if indices.is_empty() {
                item.value
            } else {
                item.action
            }
            .ok_or(Status::Nonfinite)
        };
        let mut a = [0.; 4];
        a[0] = read(&[])?;
        for (k, v) in a.iter_mut().enumerate().take(self.order + 1).skip(1) {
            *v = read(&[k])?
                + match k {
                    2 => read(&[1, 1])? / 2.,
                    3 => read(&[1, 2])? + read(&[1, 1, 1])? / 6.,
                    _ => 0.,
                };
        }
        Ok(Poly::from_coefficients(a))
    }
    fn solid(&self, s: usize, k: Kind) -> Admitted<Poly> {
        let n = self.poly(|j| self.rows.solid_amount[j][s]);
        let spec = &self.qualified.system.inputs().solids[s];
        let v = Poly::constant(spec.molar_volume_m3_per_mol);
        if k == Kind::SolidEnthalpy && spec.cage.is_some() {
            return Err(Status::ReferenceUnavailable);
        }
        if k == Kind::SystemVolume {
            return Ok(n * v);
        }
        if norm(n.coefficients()) == 0. {
            return Ok(Poly::ZERO);
        }
        let intervals = &self.qualified.system.solid_calorics()[s];
        if !intervals.is_empty() {
            let t = self.rows.temperature[0];
            let interval =
                epcsaft_props::ideal::interval(intervals, t).ok_or(Status::OutsideInterval)?;
            if (t == interval.lower || t == interval.upper)
                && norm(&self.rows.temperature[1..]) > 0.
            {
                return Err(Status::ThermalBoundary);
            }
        }
        let data = self.qualified.solid_calorics[s]
            .ok_or(Status::MissingThermochemistry)?
            .at_system_pressure(spec, self.rows.pressure[0])
            .map_err(|_| Status::ReferenceUnavailable)?;
        let dt = self.poly(|j| if j == 0 { 0. } else { self.rows.temperature[j] });
        let [a, b, d] = if k == Kind::SystemEntropy {
            data.entropy
        } else {
            data.enthalpy
        };
        let mut q = Poly::constant(a) + dt * (Poly::constant(b) + dt * Poly::constant(d / 2.));
        if k != Kind::SystemEntropy {
            q -= v * Poly::constant(self.rows.pressure[0]);
            if k != Kind::SystemInternalEnergy {
                q += v * self.poly(|j| self.rows.pressure[j]);
            }
        }
        Ok(n * q)
    }
    fn fluid(&self, p: usize, k: Kind) -> Admitted<Poly> {
        let n = self.amount(p);
        if k == Kind::SystemVolume {
            return Ok(n * self.volume(p));
        }
        if norm(n.coefficients()) == 0. {
            return Ok(Poly::ZERO);
        }
        let o = match k {
            Kind::SystemEntropy => O::TotalEntropy,
            Kind::SystemInternalEnergy => O::TotalInternalEnergy,
            _ => O::TotalEnthalpy,
        };
        Ok(n * self.property(p, o, 0)?)
    }
    fn caloric_reference(&self, p: usize, o: O) -> Admitted<[Poly; 6]> {
        let c = self.qualified.system;
        Ok(match self.order {
            0 => rows::targets::ideal_calorics(
                c,
                &self.state[0],
                &[],
                p,
                &self.at.present,
                &self.qualified.solid_calorics,
                o,
            )
            .map_err(|e| {
                if !c.solids().is_empty()
                    && matches!(&e, crate::problem::DeclaredError::InvalidInput(msg) if msg == "inconsistent reaction caloric reference")
                {
                    self.detail.set(Some("supplied records inconsistent with solid caloric reference: residual exceeds the consistency criterion"));
                }
                if matches!(&e, crate::problem::DeclaredError::InvalidInput(msg) if msg == "undetermined neutral caloric reference") {
                    self.detail.set(Some("undetermined neutral calorics: record-less freedom exceeds full charge gauge"));
                }
                super::admission::row_status(e)
            })?
            .map(Poly::constant),
            1 => self.ideal_calorics::<2>(p, o)?,
            2 => self.ideal_calorics::<3>(p, o)?,
            _ => self.ideal_calorics::<4>(p, o)?,
        })
    }
    fn gibbs_volume(&self, p: usize) -> Admitted<Poly> {
        let v = self.volume(p);
        if !self.qualified.has_caloric_reference() {
            return Ok(v);
        }
        // Internal energy uses the same pressure derivative of the Gibbs reference.
        let [_, _, _, gp, _, _] = self.caloric_reference(p, O::IdealInternalEnergy)?;
        Ok(v + gp)
    }
    // For a conserved trace, separate -R n_i log(n_i) before polarization.
    // Its mixed derivative vanishes if only one direction moves the trace.
    // The phase-molar quantity also contains the variable denominator N.
    fn trace_entropy(&self, p: usize, o: O, ds: &[Vec<f64>], extensive: bool) -> Admitted<Poly> {
        let c = self.qualified.system;
        let traces: Vec<_> = c
            .conserved_traces()
            .iter()
            .filter(|&&(i, j)| p == j && ds.iter().any(|d| d[2 + i] != 0.))
            .collect();
        if traces.is_empty() {
            return self.property(p, o, 0);
        }
        for &&(i, _) in &traces {
            if ds.iter().all(|d| d[2 + i] != 0.) {
                return Err(Status::SupportChange);
            }
            if !extensive {
                let other = &ds[usize::from(ds[0][2 + i] != 0.)];
                let dn = if let Some(j) = c.layout().phases()[p].amount {
                    self.center
                        .ok_or(Status::CentralPropertyUnavailable)?
                        .first_amount(other, j)?
                } else {
                    other[2..2 + c.n_feed().len()].iter().sum()
                };
                if dn != 0. {
                    return Err(Status::SupportChange);
                }
            }
        }
        let record = c
            .model()
            .helmholtz()
            .and_then(|m| m.thermochemistry())
            .ok_or(Status::MissingThermochemistry)?;
        let t = self.poly(|k| self.rows.temperature[k]);
        let ratio = self.density(p) * t * Poly::constant(R / record.standard_pressure);
        let mut s = if o == O::TotalEntropy {
            self.property(p, O::ResidualEntropy, 0)?
        } else {
            Poly::ZERO
        };
        for (i, x) in self.composition(p).into_iter().enumerate() {
            if norm(x.coefficients()) == 0. {
                continue;
            }
            let interval =
                epcsaft_props::ideal::interval(&record.component_intervals[i], t.center())
                    .ok_or(Status::MissingThermochemistry)?;
            if norm(&t.coefficients()[1..]) > 0.
                && (t.center() == interval.lower || t.center() == interval.upper)
            {
                return Err(Status::ThermalBoundary);
            }
            let th =
                epcsaft_props::ideal::thermal(&interval.correlation, t, record.standard_pressure)
                    .map_err(|_| Status::ReferenceUnavailable)?;
            let mix = if x.center() > 0. {
                x
            } else {
                self.amount(p).recip()
            };
            s += x * (th.s - Poly::constant(R) * (ratio * mix).log());
        }
        Ok(s)
    }
    pub fn action(&self, o: SolvedStateObservable, ds: &[Vec<f64>]) -> Admitted<Poly> {
        use Kind::*;
        let c = self.qualified.system;
        if self.order == 2 && !c.conserved_traces().is_empty() {
            if o.kind == SystemEntropy {
                let mut s = Poly::ZERO;
                for p in 0..c.phases().len() {
                    s += self.amount(p) * self.trace_entropy(p, O::TotalEntropy, ds, true)?;
                }
                for i in 0..c.solids().len() {
                    s += self.solid(i, SystemEntropy)?;
                }
                return Ok(s);
            }
            if let Some(k @ (O::IdealEntropy | O::TotalEntropy)) = o.property {
                return self.trace_entropy(o.phase, k, ds, false);
            }
        }
        let start = rows::control_width(c) + 4 * c.inputs().reactions.len();
        if matches!(
            o.kind,
            SystemEnthalpy
                | SystemEntropy
                | SystemInternalEnergy
                | PhaseEnthalpy
                | SolidEnthalpy
                | EquilibriumIsobaricHeatCapacity
        ) && ds
            .iter()
            .any(|d| norm(&d[start..start + c.solids().len()]) > 0.)
        {
            return Err(Status::ReferenceUnavailable);
        }
        if o.kind == SolidSaturationIndex
            && let Some(cage) = &c.inputs().solids[o.phase].cage
            && c.conserved_traces().iter().any(|&(i, _)| {
                ds.iter().any(|d| d[2 + i] != 0.)
                    && cage.cages.iter().flat_map(|m| &m.guests).any(|g| {
                        g.species_index == i
                            && matches!(
                                g.occupancy,
                                epcsaft_props::GuestOccupancy::TwoParameter { .. }
                            )
                    })
            })
        {
            return Err(Status::SupportChange);
        }
        if o.kind == SpeciesStandardMinusPlane
            && c.conserved_traces()
                .iter()
                .any(|&(i, _)| i == o.component && ds.iter().any(|d| d[2 + i] != 0.))
        {
            return Err(Status::SupportChange);
        }
        self.get(o)
    }
    pub fn get(&self, o: SolvedStateObservable) -> Admitted<Poly> {
        use Kind::*;
        let p = o.phase;
        let i = o.component;
        let c = self.qualified.system;
        let y = match o.kind {
            Temperature => self.poly(|k| self.rows.temperature[k]),
            Pressure => self.poly(|k| self.rows.pressure[k]),
            TitrantAmount => {
                let col = c
                    .layout()
                    .column(Coordinate::Titrant(p))
                    .ok_or(Status::CentralPropertyUnavailable)?;
                self.poly(|k| self.state[k][col])
            }
            ConditionValue => self.poly(|k| self.rows.condition_values[k][p]),
            PressureOffset => self.poly(|k| self.rows.pressure_offsets[k][p]),
            ConfinedCharge => {
                let feed = (0..c.n_feed().len())
                    .map(|s| self.poly(|k| self.rows.feed[k][s]))
                    .collect::<Vec<_>>();
                c.topology().compartments[p]
                    .confined_charge(&c.inputs().species, &feed)
                    .map_err(super::admission::row_status)?
            }
            PotentialDifference => {
                let gauges = c
                    .gauges
                    .as_ref()
                    .ok_or(Status::CentralPropertyUnavailable)?;
                let phi = c
                    .layout()
                    .phases()
                    .iter()
                    .map(|b| {
                        b.charge_dual
                            .map_or(Poly::ZERO, |j| self.poly(|k| self.state[k][j]))
                    })
                    .collect::<Vec<_>>();
                let x = (0..c.phases().len())
                    .map(|j| self.composition(j))
                    .collect::<Vec<_>>();
                gauges
                    .voltage(self.poly(|k| self.rows.temperature[k]), &phi, &x, i, p)
                    .map_err(super::admission::row_status)?
                    .ok_or(Status::CentralPropertyUnavailable)?
            }
            Loading => {
                let j = c
                    .layout()
                    .column(Coordinate::Loading)
                    .ok_or(Status::CentralPropertyUnavailable)?;
                self.poly(|k| self.state[k][j])
            }
            SpeciesStandardMinusPlane => self.poly(|k| self.rows.plane[k][i]),
            PhaseAmount => self.amount(p),
            PhaseComponentAmount => self.amount(p) * self.composition(p)[i],
            PhaseMoleFraction => self.composition(p)[i],
            PhaseVolume => self.amount(p) * self.volume(p),
            PhaseMolarDensity => self.density(p),
            PhasePackingFraction => self.poly(|k| *self.rows.phase[k][p].last().unwrap()),
            PhasePressure if !c.compartment_slots.is_empty() => self.pressure(p),
            PhasePressure => self.property(p, O::Pressure, 0)?,
            PhaseResidualChemicalPotentialOverRt => self.mu(p, i)?,
            PhaseLogActivity => {
                let x = self.composition(p)[i];
                if x.center() <= 0. {
                    return Err(Status::SupportChange);
                }
                (x * self.density(p)).log() + self.mu(p, i)?
            }
            PhaseGibbsMolarVolume => self.gibbs_volume(p)?,
            SystemEnthalpy | SystemEntropy | SystemInternalEnergy | SystemVolume => {
                let mut total = Poly::ZERO;
                for s in 0..c.solids().len() {
                    total += self.solid(s, o.kind)?;
                }
                for j in 0..c.phases().len() {
                    total += self.fluid(j, o.kind)?;
                }
                total
            }
            PhaseEnthalpy => self.fluid(p, o.kind)?,
            SolidEnthalpy => self.solid(p, o.kind)?,
            SolidAmount => self.poly(|k| self.rows.solid_amount[k][p]),
            SolidSaturationIndex => {
                self.poly(|k| self.rows.solid_affinity[k][p] / std::f64::consts::LN_10)
            }
            PhaseFraction => {
                self.amount(p) / (0..c.phases().len()).fold(Poly::ZERO, |s, j| s + self.amount(j))
            }
            PhaseProperty => self.property(p, o.property.unwrap(), i)?,
            PhaseCompressibilityFactor => self.property(p, O::CompressibilityFactor, 0)?,
            PhaseIsothermalCompressibility => self.property(p, O::IsothermalCompressibility, 0)?,
            PhaseIsobaricExpansivity => self.property(p, O::IsobaricExpansivity, 0)?,
            PhaseSpeedOfSound => self.property(p, O::SpeedOfSound, 0)?,
            PhaseJouleThomsonCoefficient => self.property(p, O::JouleThomsonCoefficient, 0)?,
            PhaseLogFugacityCoefficient => self.property(p, O::LogFugacityCoefficient, i)?,
            AssociationSiteFraction => {
                if self.order > 1 {
                    return Err(Status::EnergyOrderUnavailable);
                }
                let s = o.site.unwrap();
                let a = &self.at.phases[p].derivative;
                let w = a.gradient.len();
                let value = *a
                    .site_fractions
                    .get(s)
                    .ok_or(Status::CentralPropertyUnavailable)?;
                let slope = if self.order == 0 {
                    0.
                } else {
                    super::dot(
                        a.site_sensitivity
                            .get(s * w..(s + 1) * w)
                            .ok_or(Status::AssociationSingular)?,
                        &self.rows.phase[1][p][..w],
                    )
                    .map_err(super::admission::solve_status)?
                };
                Poly::seed(value, slope)
            }
            PhaseBulkRelativePermittivity => {
                if self.order > 1 {
                    return Err(Status::EnergyOrderUnavailable);
                }
                let model = c
                    .model()
                    .helmholtz()
                    .ok_or(Status::CentralPropertyUnavailable)?;
                let x: Vec<_> = self
                    .composition(p)
                    .iter()
                    .map(|x| x.coefficients()[..=self.order].to_vec())
                    .collect();
                let d = if self.order == 0 {
                    &[][..]
                } else {
                    &self.rows.phase[1][p][2 + x.len()..rows::control_width(c)]
                };
                // The EOS state takes independent amounts and volume. Its
                // dielectric response uses normalized fractions and sum(n)/V
                // even when the composition row has a small closure residual.
                let total = self.poly(|k| self.rows.phase[k][p][2..2 + x.len()].iter().sum());
                let a = model
                    .bulk_relative_permittivity_series(
                        &self.rows.temperature[..=self.order],
                        &(total / self.volume(p)).coefficients()[..=self.order],
                        &x,
                        d,
                    )
                    .map_err(|_| Status::CentralPropertyUnavailable)?;
                self.poly(|k| a[k])
            }
            EquilibriumIsobaricHeatCapacity => return Err(Status::EnergyOrderUnavailable),
        };
        y.is_finite().then_some(y).ok_or(Status::Nonfinite)
    }
}
