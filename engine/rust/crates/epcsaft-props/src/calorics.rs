//! SI molar calorics, fixed-composition responses and partial molar quantities.
use crate::{
    CaloricBasis, CaloricQuantity, HelmholtzDerivatives, HelmholtzModel, PartialHeatCapacities,
    PropertyActionStatus as Status, PropertyObservable as Obs, State, Workspace,
    parameters::{invalid, lift},
    thermochemistry::evaluate_ideal_properties,
};
use epcsaft_core::{Failure, Jet, Scalar, physical_constants::GAS_CONSTANT_J_PER_MOL_K as R};
use epcsaft_eos::{State as Point, energy, ideal};

impl State {
    pub fn caloric(&self, quantity: Obs) -> Option<f64> {
        self.calorics.get(quantity as usize).copied().flatten()
    }
    pub fn mass_density(&self) -> Option<f64> {
        self.molar_mass
            .map(|m| m * self.molar_density)
            .filter(|y| y.is_finite())
    }
    pub fn mass_specific(&self, molar: Option<f64>) -> Option<f64> {
        molar
            .zip(self.molar_mass)
            .map(|(v, m)| v / m)
            .filter(|y| y.is_finite())
    }
    pub fn mass_residual_helmholtz(&self) -> Option<f64> {
        self.mass_specific(Some(R * self.temperature * self.residual_helmholtz))
    }
    pub fn free_energy(&self, energy: Option<f64>, entropy: Option<f64>) -> Option<f64> {
        energy
            .zip(entropy)
            .map(|(e, s)| e - self.temperature * s)
            .filter(|v| v.is_finite())
    }
    pub fn caloric_on_basis(
        &self,
        quantity: CaloricQuantity,
        basis: CaloricBasis,
        mass: bool,
    ) -> Result<f64, Failure> {
        use CaloricQuantity::*;
        if let Some((i, cause)) = self.thermal_refusal {
            let name = match quantity {
                Enthalpy => "enthalpy",
                Entropy => "entropy",
                Gibbs => "Gibbs energy",
            };
            return Err(invalid(format!(
                "species {i} {name} on {basis:?} basis: {cause}"
            )));
        }
        let read = |term| {
            let enthalpy = term == Enthalpy;
            let value = self
                .caloric(if enthalpy {
                    Obs::TotalEnthalpy
                } else {
                    Obs::TotalEntropy
                })
                .ok_or_else(|| invalid(format!("total caloric unavailable on {basis:?} basis")))?;
            if basis == CaloricBasis::Declared {
                return Ok(value);
            }
            let mut shift = 0.;
            for (i, &x) in self.composition.iter().enumerate() {
                if x == 0. {
                    continue;
                }
                let error = |cause: &str| {
                    let name = if enthalpy { "enthalpy" } else { "entropy" };
                    invalid(format!("species {i} {name} on {basis:?} basis: {cause}"))
                };
                let a = self
                    .formation_references
                    .get(i)
                    .and_then(Option::as_ref)
                    .ok_or_else(|| error("missing formation reference declaration"))?;
                let (curve, offset) = if enthalpy {
                    (a.enthalpy_basis, a.enthalpy_offset)
                } else {
                    (a.entropy_basis, a.entropy_offset)
                };
                if curve == basis {
                    continue;
                }
                if curve == CaloricBasis::Declared {
                    return Err(error("untagged thermal curve"));
                }
                let delta = offset.ok_or_else(|| error("missing formation offset"))?;
                shift += x * if basis == CaloricBasis::Formation {
                    delta
                } else {
                    -delta
                };
            }
            Ok(value + shift)
        };
        let v = match quantity {
            Enthalpy | Entropy => read(quantity)?,
            Gibbs => read(Enthalpy)? - self.temperature * read(Entropy)?,
        };
        let value = if mass {
            v / self
                .molar_mass
                .ok_or_else(|| invalid("missing mixture molar mass"))?
        } else {
            v
        };
        if value.is_finite() {
            Ok(value)
        } else {
            Err(Failure::Arithmetic("nonfinite projected caloric"))
        }
    }
}

// The same response algebra acts on values and on a pressure-preserving
// composition label. f is the reduced residual Helmholtz energy at one mole.
fn capacities<S: Scalar>(t: S, rho: S, ft: S, fv: S, ftt: S, ftv: S, fvv: S) -> (S, S, S, S) {
    let r = S::from_f64(R);
    let pt = r * ((rho - fv) - t * ftv);
    let pv = -r * t * (rho * rho + fvv);
    let cv = -r * (S::from_f64(2.) * (t * ft) + (t * t) * ftt);
    let cp = cv - t * ((pt * pt) * (S::ONE / pv)) - r;
    (pt, pv, cp, cv)
}
impl HelmholtzModel {
    pub(crate) fn fill_calorics(
        &self,
        ws: &mut Workspace,
        out: &mut State,
        d: &HelmholtzDerivatives,
        derived: bool,
        partial: PartialHeatCapacities,
    ) -> Result<(), Failure> {
        let t = out.temperature;
        let rho = out.molar_density;
        let v = out.molar_volume();
        let slope = out.pressure_density_derivative;
        let stable = slope > 0.;
        let h = |i: usize, j: usize| d.hessian[i * d.gradient.len() + j];
        let ft = d.gradient[0];
        let fv = d.gradient[1];
        let (pt, pv, cp, cv) = capacities(t, rho, ft, fv, h(0, 0), h(0, 1), h(1, 1));
        let u = -R * ((t * t) * ft);
        let residual = [u - R * ((t * v) * fv), u, -R * (d.value + t * ft), cp, cv];
        let ideal = if let Some(record) = self.thermochemistry() {
            let thermal = evaluate_ideal_properties(record, t, rho, &out.composition)?;
            out.thermochemistry_status = thermal.status;
            if thermal.value.is_none() {
                out.thermal_refusal =
                    record
                        .component_intervals
                        .iter()
                        .enumerate()
                        .find_map(|(i, intervals)| {
                            (out.composition[i] != 0. && ideal::interval(intervals, t).is_none())
                                .then_some((
                                    i,
                                    if intervals.is_empty() {
                                        "missing thermal record"
                                    } else {
                                        "temperature outside thermal interval"
                                    },
                                ))
                        });
            }
            out.formation_references
                .clone_from(&record.formation_references);
            thermal.value
        } else {
            None
        };
        for (k, name) in [
            "enthalpy",
            "internal_energy",
            "entropy",
            "isobaric_heat_capacity",
            "isochoric_heat_capacity",
        ]
        .iter()
        .enumerate()
        {
            let value = residual[k];
            if k == 3 && !stable {
                out.unavailable_properties
                    .push((format!("residual_{name}"), Status::PressureSingular))
            } else if k != 3 && !value.is_finite() {
                return Err(Failure::Arithmetic("nonfinite mandatory residual caloric"));
            } else {
                out.calorics[k + 5] =
                    out.optional(format!("residual_{name}"), value, Status::Available)
            }
            if let Some(a) = ideal {
                out.calorics[k] = Some(a[k]);
                if let Some(y) = out.calorics[k + 5] {
                    out.calorics[k + 10] =
                        out.optional(format!("total_{name}"), a[k] + y, Status::Available)
                }
            }
        }
        let entropy = out.caloric(Obs::TotalEntropy);
        out.total_helmholtz = out.free_energy(out.caloric(Obs::TotalInternalEnergy), entropy);
        out.total_gibbs = out.free_energy(out.caloric(Obs::TotalEnthalpy), entropy);
        let include = partial == PartialHeatCapacities::Include;
        if !derived && !include {
            return Ok(());
        }
        let vt = -pt / pv;
        let names = [
            "partial_molar_isobaric_heat_capacity",
            "partial_molar_isochoric_heat_capacity",
        ];
        if stable {
            out.molar_volume_temperature_derivative =
                out.optional("molar_volume_temperature_derivative", vt, Status::Available);
            out.molar_volume_pressure_derivative = out.optional(
                "molar_volume_pressure_derivative",
                1. / pv,
                Status::Available,
            );
            out.isothermal_compressibility = out.optional(
                "isothermal_compressibility",
                1. / (rho * slope),
                Status::Available,
            );
            out.isobaric_expansivity = out.optional(
                "isobaric_expansivity",
                pt / (rho * slope),
                Status::Available,
            );
        } else {
            for name in [
                "isothermal_compressibility",
                "isobaric_expansivity",
                "partial_molar_volume",
                "partial_molar_enthalpy",
                "partial_molar_entropy",
                "partial_molar_internal_energy",
            ]
            .into_iter()
            .chain(names.into_iter().filter(|_| include))
            {
                out.unavailable_properties
                    .push((name.into(), Status::PressureSingular))
            }
        }
        let total_cp = out.caloric(Obs::TotalIsobaricHeatCapacity);
        let total_cv = out.caloric(Obs::TotalIsochoricHeatCapacity);
        if let Some(cp) = total_cp.filter(|&c| c > 0.) {
            out.joule_thomson_coefficient = out.optional(
                "joule_thomson_coefficient",
                (t * vt - v) / cp,
                Status::Available,
            );
            if let (Some(cv), Some(kt)) =
                (total_cv.filter(|&c| c > 0.), out.isothermal_compressibility)
            {
                out.heat_capacity_ratio =
                    out.optional("heat_capacity_ratio", cp / cv, Status::Available);
                out.isentropic_compressibility = out.optional(
                    "isentropic_compressibility",
                    kt * cv / cp,
                    Status::Available,
                );
                if let (Some(m), Some(gamma)) = (out.molar_mass, out.heat_capacity_ratio) {
                    out.speed_of_sound = out.optional(
                        "speed_of_sound",
                        (gamma * slope / m).sqrt(),
                        Status::Available,
                    );
                }
            }
        }
        let n = out.composition.len();
        let mut volumes = vec![None; n];
        let mut enthalpies = vec![None; n];
        let mut entropies = vec![None; n];
        let mut energies = vec![None; n];
        let mut cps = include.then(|| vec![None; n]);
        let mut cvs = include.then(|| vec![None; n]);
        for i in 0..if stable { n } else { 0 } {
            let refuse = |out: &mut State, status| {
                for name in ["partial_molar_internal_energy"]
                    .into_iter()
                    .chain(names.into_iter().filter(|_| include))
                {
                    out.unavailable_properties
                        .push((format!("{name}[{i}]"), status))
                }
            };
            let Some(mu) = out.residual_chemical_potential_over_rt[i] else {
                refuse(out, out.component_property_status[i]);
                continue;
            };
            let fnv = h(i + 2, 1);
            volumes[i] = out.optional(
                format!("partial_molar_volume[{i}]"),
                -R * t * (1. / v - fnv) / pv,
                Status::Available,
            );
            let Some(record) = self.thermochemistry() else {
                refuse(out, Status::MissingThermochemistry);
                continue;
            };
            let intervals = &record.component_intervals[i];
            let Some(interval) = ideal::interval(intervals, t) else {
                let cause = if intervals.is_empty() {
                    Status::MissingThermochemistry
                } else {
                    Status::OutsideInterval
                };
                refuse(out, cause);
                for name in ["partial_molar_enthalpy", "partial_molar_entropy"] {
                    out.unavailable_properties
                        .push((format!("{name}[{i}]"), cause))
                }
                continue;
            };
            let Some(vi) = volumes[i] else {
                refuse(out, Status::Nonfinite);
                continue;
            };
            let p0 = record.standard_pressure;
            let a = match ideal::thermal(&interval.correlation, t, p0) {
                Ok(value) => value,
                Err(Failure::Domain(_) | Failure::Arithmetic(_)) => {
                    refuse(out, Status::Nonfinite);
                    continue;
                }
                Err(e) => return Err(e),
            };
            let ln_phi_t = h(i + 2, 0) + fnv * vt + 1. / t - vt / v;
            let hi = a.h - R * t * t * ln_phi_t;
            if ideal.is_some() {
                enthalpies[i] = out.optional(
                    format!("partial_molar_enthalpy[{i}]"),
                    hi,
                    Status::Available,
                );
                let xi = out.composition[i];
                if xi > 0. {
                    entropies[i] = out.optional(
                        format!("partial_molar_entropy[{i}]"),
                        a.s - R * ((xi * rho * R * t / p0).ln() + mu + t * ln_phi_t),
                        Status::Available,
                    )
                }
            }
            energies[i] = out.optional(
                format!("partial_molar_internal_energy[{i}]"),
                hi - out.pressure * vi,
                Status::Available,
            );
            let (Some(cps), Some(cvs)) = (&mut cps, &mut cvs) else {
                continue;
            };
            if n == 1 {
                cps[i] = total_cp;
                cvs[i] = total_cv;
                continue;
            }
            match self.capacity_action(ws, out, i, vi) {
                Ok((dp, dv)) => {
                    cps[i] = out.optional(
                        format!("{}[{i}]", names[0]),
                        a.cp + cp + dp,
                        Status::Available,
                    );
                    cvs[i] = out.optional(
                        format!("{}[{i}]", names[1]),
                        a.cp - R + cv + dv,
                        Status::Available,
                    );
                }
                Err(e) => {
                    let status = match e {
                        Failure::Unavailable { cause, .. } if cause == "IonicInsertion" => {
                            Status::IonicInsertion
                        }
                        Failure::Unavailable { cause, .. } if cause == "SupportChange" => {
                            Status::SupportChange
                        }
                        Failure::Unavailable { .. } => Status::EnergyOrderUnavailable,
                        Failure::Convergence(_) => Status::AssociationResidual,
                        Failure::Arithmetic(_) => Status::Nonfinite,
                        _ => return Err(e),
                    };
                    for name in names {
                        out.unavailable_properties
                            .push((format!("{name}[{i}]"), status))
                    }
                }
            }
        }
        out.partial_molar_volume = Some(volumes);
        out.partial_molar_enthalpy = Some(enthalpies);
        out.partial_molar_entropy = Some(entropies);
        out.partial_molar_internal_energy = Some(energies);
        out.partial_molar_isobaric_heat_capacity = cps;
        out.partial_molar_isochoric_heat_capacity = cvs;
        Ok(())
    }

    fn capacity_action(
        &self,
        ws: &mut Workspace,
        s: &State,
        i: usize,
        vi: f64,
    ) -> Result<(f64, f64), Failure> {
        let rho = s.molar_density;
        let dr = rho * (1. - rho * vi);
        let dv = -dr / (rho * rho);
        let x = s
            .composition
            .iter()
            .enumerate()
            .map(|(j, &xi)| Jet::<f64, 8>::seed(xi, &[0., 0., f64::from(i == j) - xi]))
            .collect::<Vec<_>>();
        let p = lift(self.parameters(), &[], &[]);
        let mut sweep = |a: bool, b: bool| {
            let t = Jet::seed(s.temperature, &[f64::from(a), f64::from(b), 0.]);
            let v = Jet::seed(s.molar_volume(), &[f64::from(!a), f64::from(!b), dv]);
            ws.counters.forward += 1;
            ws.counters.directional_paths += 1;
            ws.counters.maximum_energy_order = ws.counters.maximum_energy_order.max(3);
            ws.third.association.request_sweep(&p.fixed, false);
            energy(&Point::new(t, v, x.clone()), &p, &mut ws.third).map(|terms| terms.residual)
        };
        let tt = sweep(true, true)?;
        let tv = sweep(true, false)?;
        let vv = sweep(false, false)?;
        let project = |f: Jet<f64, 8>, mask: usize| {
            Jet::<f64, 2>::from_lanes([f.lanes()[mask], f.lanes()[mask | 4]])
        };
        let (_, _, cp, cv) = capacities(
            Jet::from_f64(s.temperature),
            Jet::seed(rho, &[dr]),
            project(tt, 1),
            project(vv, 1),
            project(tt, 3),
            project(tv, 3),
            project(vv, 3),
        );
        Ok((cp.mixed(), cv.mixed()))
    }
}
