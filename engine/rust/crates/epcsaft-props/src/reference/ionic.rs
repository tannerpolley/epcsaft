//! Fully dissociated amounts define all concentration and charge scales.
//! Pair edges enter only through the EOS association energy.
use super::*;
use epcsaft_eos::ideal;
use std::{f64::consts::LN_10, sync::OnceLock};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Formula {
    pub ions: [usize; 2],
    pub stoichiometry: [i32; 2],
}
impl Formula {
    fn count(self) -> f64 {
        self.stoichiometry.iter().map(|&a| f64::from(a)).sum()
    }
    fn mean(self, a: [f64; 2]) -> f64 {
        (f64::from(self.stoichiometry[0]) * a[0] + f64::from(self.stoichiometry[1]) * a[1])
            / self.count()
    }
    pub fn validate(self, m: &HelmholtzModel) -> Result<(), Failure> {
        let z = &m.parameters().fixed.charge_number;
        let [a, b] = self.ions;
        let [u, v] = self.stoichiometry;
        require(
            a < z.len() && b < z.len() && a != b && u > 0 && v > 0,
            "reference requires two distinct ions and positive stoichiometry",
        )?;
        require(
            z[a] != 0
                && z[b] != 0
                && i64::from(u) * i64::from(z[a]) + i64::from(v) * i64::from(z[b]) == 0,
            "reference formula must be charge neutral with two ions",
        )
    }
}
#[derive(Clone, Debug)]
pub struct InfiniteDilutionReference {
    pure_actions: Vec<PureActions>,
    pub solvent_state: ReferenceState,
    pub formula: Option<Formula>,
    pub log_fugacity: Option<[f64; 2]>,
    pub parameter_derivative: Vec<[Option<f64>; 2]>,
}
#[derive(Clone, Debug, Default)]
struct PureActions {
    ions: OnceLock<[Option<f64>; 2]>,
    solvent: OnceLock<Option<f64>>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ActivityRequest {
    Full,
    MeanIonic,
    Osmotic,
}

#[derive(Clone, Debug)]
pub struct SolventActivity {
    ratio: f64,
    pub state: Arc<crate::State>,
    pub solvent_activity: f64,
    pub log_activity: f64,
    pub osmotic_coefficient: Option<f64>,
    pub mole_fraction_osmotic_coefficient: Option<f64>,
    pub solvent_activity_parameter_derivative: Vec<Option<f64>>,
    pub osmotic_parameter_derivative: Vec<Option<f64>>,
}
impl SolventActivity {
    fn push_column(&mut self, delta: Option<f64>) {
        self.solvent_activity_parameter_derivative
            .push(delta.map(|v| self.solvent_activity * v));
        self.osmotic_parameter_derivative
            .push(self.osmotic_coefficient.and(delta).map(|v| -v / self.ratio));
    }
}
#[derive(Clone, Debug)]
pub struct ElectrolyteActivity {
    reference: Weak<crate::State>,
    formula: Formula,
    pub state: ReferenceState,
    pub single_ion: [f64; 2],
    pub mean_ionic_mole_fraction_scale: f64,
    pub mean_ionic_log_molality_scale: f64,
    pub mean_ionic_molality_scale: f64,
    pub mean_ionic_molarity_scale: f64,
    pub solute_molalities: Vec<f64>,
    pub solute_molarities: Vec<f64>,
    pub ionic_strength_mol_per_kg: f64,
    pub ionic_strength_mol_per_m3: f64,
    pub solvent: Option<SolventActivity>,
    pub mean_ionic_parameter_derivative: Vec<Option<f64>>,
}
#[derive(Clone, Copy, Debug, Default)]
pub struct ElectrolyteInputDirection {
    pub temperature: f64,
    pub pressure: f64,
    pub molality: f64,
}
#[derive(Clone, Debug)]
pub struct ElectrolyteInputAction {
    pub mean_ionic: f64,
    pub osmotic: Option<f64>,
    pub reference_column: [f64; 2],
}
#[derive(Clone, Debug)]
pub struct AqueousPH {
    pub hydrogen_activity: f64,
    pub ph: Option<f64>,
}
#[derive(Clone, Debug)]
pub struct HenryConstant {
    pub component_index: usize,
    pub status: Status,
    pub raw_log_reference: Option<f64>,
    pub henry_constant_px: Option<f64>,
    pub log_gamma_infinity: Option<f64>,
    pub gamma_infinity: Option<f64>,
    pub log_uncertainty: Option<f64>,
    pub parameter_columns: Vec<HenryParameter>,
}
#[derive(Clone, Debug)]
pub struct HenryParameter {
    pub log_henry: Option<f64>,
    pub henry_constant_px: Option<f64>,
    pub log_gamma_infinity: Option<f64>,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SechenovStatus {
    Available,
    Unresolved,
    Nonfinite,
    EndpointUnavailable,
}
#[derive(Clone, Debug)]
pub struct SechenovSecant {
    pub component_index: usize,
    pub salt_free_log_henry_pm: Option<f64>,
    pub brine_log_henry_pm: Option<f64>,
    pub candidate: Option<f64>,
    pub uncertainty: Option<f64>,
    pub status: SechenovStatus,
}

fn phi(s: &ReferenceState, i: usize) -> Result<f64, Failure> {
    s.log_phi[i].ok_or_else(|| Failure::Unavailable {
        order: 1,
        cause: "reference insertion fugacity unavailable".into(),
    })
}
fn single(x: &[f64]) -> Option<usize> {
    let mut a = x.iter().enumerate().filter(|(_, v)| **v > 0.);
    let i = a.next()?.0;
    a.next().is_none().then_some(i)
}
impl HelmholtzModel {
    fn mass(&self, x: &[f64], formula: Option<Formula>) -> Result<f64, Failure> {
        self.validate_electroneutrality(x)
            .map_err(|_| invalid("invalid reference solvent composition or molar mass"))?;
        let f = &self.parameters().fixed;
        require(
            f.molar_mass_kg_per_mol.len() == x.len(),
            "solvent molar masses",
        )?;
        if let Some(q) = formula {
            q.validate(self)?
        }
        if x.iter()
            .zip(&f.charge_number)
            .any(|(&v, &z)| v > 0. && z != 0)
        {
            return Err(invalid(
                "IonicReferenceBackground: infinite dilution requires an ion-free solvent",
            ));
        }
        require(
            x.iter()
                .zip(&f.molar_mass_kg_per_mol)
                .all(|(&v, &m)| v == 0. || positive(m)),
            "positive solvent mass",
        )?;
        Ok(x.iter()
            .zip(&f.molar_mass_kg_per_mol)
            .map(|(v, m)| v * m)
            .sum())
    }
    pub fn formula_composition(
        &self,
        x: &[f64],
        formula: Formula,
        m: f64,
    ) -> Result<Vec<f64>, Failure> {
        let mass = self.mass(x, Some(formula))?;
        require(positive(m), "positive molality")?;
        let mut result = x.to_vec();
        for (i, a) in formula.ions.into_iter().zip(formula.stoichiometry) {
            result[i] = f64::from(a) * mass * m
        }
        for v in &mut result {
            *v /= 1. + mass * m * formula.count()
        }
        self.validate_electroneutrality(&result)?;
        Ok(result)
    }
    fn phi_actions(&self, s: &ReferenceState, d: Direction, indices: &[usize]) -> Vec<Option<f64>> {
        let mut values = vec![None; s.composition.len()];
        for row in self
            .selected_at_root(
                s.temperature,
                s.pressure,
                &s.composition,
                &[LogFugacityCoefficient],
                &[d],
                &s.root,
                Some(indices),
                None,
            )
            .results
        {
            values[row.component.unwrap()] = row.action;
        }
        values
    }

    fn pure_solvent_action(
        &self,
        reference: &InfiniteDilutionReference,
        j: usize,
        s: usize,
    ) -> Option<f64> {
        *reference.pure_actions[j].solvent.get_or_init(|| {
            self.phi_actions(&reference.solvent_state, self.parameter_axis(j), &[s])[s]
        })
    }

    pub fn solvent_reference(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
    ) -> Result<InfiniteDilutionReference, Failure> {
        if single(x).is_none() || self.mass(x, None).is_err() {
            return Err(Failure::Unavailable {
                order: 0,
                cause:
                    "PureSolventUnavailable: require one neutral solvent with positive molar mass"
                        .into(),
            });
        }
        let solvent_state = self
            .close_at(t, p, x, Branch::Liquid, None, false)?
            .into_state()?;
        Ok(InfiniteDilutionReference {
            solvent_state,
            pure_actions: vec![PureActions::default(); self.active_parameters().len()],
            formula: None,
            log_fugacity: None,
            parameter_derivative: vec![],
        })
    }
    pub fn infinite_dilution_reference(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        formula: Formula,
    ) -> Result<InfiniteDilutionReference, Failure> {
        let mut reference = self.ionic_reference(t, p, x, formula, false)?;
        let [a, b] = formula.ions;
        let solvent = single(x);
        let mut indices = formula.ions.to_vec();
        indices.extend(solvent);
        for (j, cache) in reference.pure_actions.iter().enumerate() {
            let v = self.phi_actions(&reference.solvent_state, self.parameter_axis(j), &indices);
            let ions = [v[a], v[b]];
            cache.ions.set(ions).unwrap();
            if let Some(s) = solvent {
                cache.solvent.set(v[s]).unwrap();
            }
            reference.parameter_derivative.push(ions);
        }
        Ok(reference)
    }

    /// Value-only reference for regression. Each requested axis is lifted lazily.
    pub fn infinite_dilution_center(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        formula: Formula,
    ) -> Result<InfiniteDilutionReference, Failure> {
        self.ionic_reference(t, p, x, formula, true)
    }
    fn ionic_reference(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        formula: Formula,
        fixed_state: bool,
    ) -> Result<InfiniteDilutionReference, Failure> {
        self.mass(x, Some(formula))?;
        let fixed = &self.parameters().fixed;
        if epcsaft_core::parameters::solvent_weighted_permittivity(fixed.permittivity_form)
            && fixed.permittivity_solvent_normalized
            && !x
                .iter()
                .zip(&fixed.permittivity_solvent)
                .any(|(&amount, &solvent)| amount > 0. && solvent != 0)
        {
            return Err(Failure::Domain(
                "permittivity has no solvent denominator".into(),
            ));
        }
        let state = self
            .close_at(t, p, x, Branch::Liquid, None, fixed_state)?
            .into_state()?;
        let [a, b] = formula.ions;
        let log_fugacity = Some([phi(&state, a)?, phi(&state, b)?]);
        Ok(InfiniteDilutionReference {
            solvent_state: state,
            formula: Some(formula),
            log_fugacity,
            parameter_derivative: vec![],
            pure_actions: vec![PureActions::default(); self.active_parameters().len()],
        })
    }
    pub fn solvent_activity(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        reference: &InfiniteDilutionReference,
    ) -> Result<SolventActivity, Failure> {
        let pure = &reference.solvent_state;
        let refuse = |cause: &str| Failure::Unavailable {
            order: 0,
            cause: cause.into(),
        };
        if !pure.matches(self, t, p, &pure.composition) || pure.composition.len() != x.len() {
            return Err(refuse("SolventReferenceMismatch"));
        }
        let s = single(&pure.composition)
            .ok_or_else(|| refuse("PureSolventUnavailable: missing pure reference"))?;
        self.validate_electroneutrality(x)?;
        if x[s] == 0. {
            return Err(refuse("PureSolventUnavailable: zero solvent fraction"));
        }
        if x == pure.composition {
            let width = self.active_parameters().len();
            return Ok(SolventActivity {
                ratio: 0.,
                state: pure.closed.clone(),
                solvent_activity: 1.,
                log_activity: 0.,
                osmotic_coefficient: None,
                mole_fraction_osmotic_coefficient: None,
                solvent_activity_parameter_derivative: vec![Some(0.); width],
                osmotic_parameter_derivative: vec![None; width],
            });
        }
        let finite = self.close_at(t, p, x, Branch::Liquid, None, false)?;
        if finite.status == MixingStatus::BranchUnavailable {
            return Err(refuse(&format!(
                "VaporSideState: mixture: {}",
                finite.cause
            )));
        }
        let state = finite.into_state()?;
        let mut out = self.solvent_at(&state, pure, None)?;
        for j in 0..self.active_parameters().len() {
            let v = self.phi_actions(&state, self.parameter_axis(j), &[s]);
            let delta = v[s]
                .zip(self.pure_solvent_action(reference, j, s))
                .map(|(u, v)| u - v);
            out.push_column(delta);
        }
        Ok(out)
    }
    fn solvent_at(
        &self,
        state: &ReferenceState,
        pure: &ReferenceState,
        ratio: Option<f64>,
    ) -> Result<SolventActivity, Failure> {
        let (t, p, x) = (state.temperature, state.pressure, &state.composition);
        let s = single(&pure.composition).ok_or_else(|| invalid("one pure solvent required"))?;
        require(
            pure.matches(self, t, p, &pure.composition) && x[s] > 0.,
            "solvent reference mismatch",
        )?;
        let solute = x
            .iter()
            .enumerate()
            .filter(|(i, _)| *i != s)
            .map(|(_, v)| v)
            .sum::<f64>();
        let d = ratio.unwrap_or(solute / x[s]);
        let delta = (state.density() - pure.density()) / pure.density();
        let mut chemical = (-p / (R * t * state.density())).mul_add(
            delta,
            state.closed.residual_helmholtz - pure.closed.residual_helmholtz,
        );
        let mu0 = pure.raw(s).ok_or_else(|| invalid("solvent insertion"))? - pure.density().ln();
        for (i, &v) in x.iter().enumerate().filter(|(i, v)| *i != s && **v > 0.) {
            chemical = (-v).mul_add(
                state.raw(i).ok_or_else(|| invalid("solute insertion"))?
                    - state.density().ln()
                    - mu0,
                chemical,
            )
        }
        let log_activity = chemical / x[s] + delta.ln_1p() - d.ln_1p();
        let activity = log_activity.exp();
        if !log_activity.is_finite() || !activity.is_finite() {
            return Err(Failure::Arithmetic("nonfinite solvent activity"));
        }
        let admitted = d
            >= self.parameters().fixed.molar_mass_kg_per_mol[s]
                * policy::OSMOTIC_MOLALITY_FLOOR.value;
        Ok(SolventActivity {
            ratio: d,
            state: state.closed.clone(),
            solvent_activity: activity,
            log_activity,
            osmotic_coefficient: admitted.then(|| -log_activity / d),
            mole_fraction_osmotic_coefficient: admitted
                .then(|| -log_activity / (solute / x[s]).ln_1p()),
            solvent_activity_parameter_derivative: vec![],
            osmotic_parameter_derivative: vec![],
        })
    }
    pub fn electrolyte_activity(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        m: f64,
        reference: &InfiniteDilutionReference,
    ) -> Result<ElectrolyteActivity, Failure> {
        self.electrolyte_at(t, p, x, m, reference, None, ActivityRequest::Full)
    }
    pub fn electrolyte_activity_with_molalities(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        m: f64,
        reference: &InfiniteDilutionReference,
        molalities: &[f64],
    ) -> Result<ElectrolyteActivity, Failure> {
        self.electrolyte_at(
            t,
            p,
            x,
            m,
            reference,
            Some(molalities),
            ActivityRequest::Full,
        )
    }

    /// A regression observation can request its value before selecting axes.
    pub fn electrolyte_center(
        &self,
        reference: &InfiniteDilutionReference,
        m: f64,
        molalities: Option<&[f64]>,
        request: ActivityRequest,
    ) -> Result<ElectrolyteActivity, Failure> {
        let pure = &reference.solvent_state;
        self.electrolyte_at(
            pure.temperature,
            pure.pressure,
            &pure.composition,
            m,
            reference,
            molalities,
            request,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn electrolyte_at(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        m: f64,
        reference: &InfiniteDilutionReference,
        molalities: Option<&[f64]>,
        request: ActivityRequest,
    ) -> Result<ElectrolyteActivity, Failure> {
        let q = reference
            .formula
            .ok_or_else(|| invalid("ionic reference required"))?;
        let (ratio, admit_osmotic, y) = if let Some(molalities) = molalities {
            let mass = self.mass(x, Some(q))?;
            let s = single(x)
                .filter(|&i| x[i] == 1.)
                .ok_or_else(|| invalid("full solute molalities require one pure solvent"))?;
            require(
                positive(m)
                    && molalities.len() == x.len()
                    && molalities[s] == 0.
                    && molalities.iter().all(|&a| a.is_finite() && a >= 0.)
                    && q.ions.iter().all(|&i| molalities[i] > 0.),
                "solute molalities",
            )?;
            let ratio = mass * molalities.iter().sum::<f64>();
            let total = 1. + ratio;
            let j = usize::from(self.parameters().fixed.charge_number[q.ions[0]] < 0);
            require(
                (mass * (molalities[q.ions[j]] - m * f64::from(q.stoichiometry[j])) / total).abs()
                    <= policy::COMPOSITION_SUM_TOLERANCE.value,
                "solute molalities must match the selected formula cation molality",
            )?;
            let composition = x
                .iter()
                .zip(molalities)
                .map(|(v, a)| (v + a * mass) / total)
                .collect();
            (ratio, true, composition)
        } else {
            (
                self.mass(x, Some(q))? * m * q.count(),
                m >= policy::OSMOTIC_MOLALITY_FLOOR.value,
                self.formula_composition(x, q, m)?,
            )
        };
        let pure = &reference.solvent_state;
        require(
            pure.matches(self, t, p, x),
            "electrolyte reference model, temperature, pressure or solvent mismatch",
        )?;
        let [a, b] = q.ions;
        let base = reference
            .log_fugacity
            .ok_or_else(|| invalid("missing ion insertion values"))?;
        let state = self
            .close_at(
                t,
                p,
                &y,
                Branch::Liquid,
                None,
                request != ActivityRequest::Full,
            )?
            .into_state()?;
        let logs = [phi(&state, a)? - base[0], phi(&state, b)? - base[1]];
        let log_x = q.mean(logs);
        let mass = x
            .iter()
            .zip(&y)
            .zip(&self.parameters().fixed.molar_mass_kg_per_mol)
            .filter(|((v, _), _)| **v > 0.)
            .map(|((_, f), m)| f * m)
            .sum::<f64>();
        let mut molalities = vec![0.; x.len()];
        let mut molarities = molalities.clone();
        let mut im = 0.;
        let mut ic = 0.;
        for (i, &v) in y.iter().enumerate().filter(|(i, _)| x[*i] == 0.) {
            let z = f64::from(self.parameters().fixed.charge_number[i]);
            molalities[i] = v / mass;
            molarities[i] = v * state.density();
            im += 0.5 * z * z * molalities[i];
            ic += 0.5 * z * z * molarities[i]
        }

        let log_m = log_x - ratio.ln_1p();
        let solvent =
            if request != ActivityRequest::MeanIonic && single(x).is_some() && admit_osmotic {
                Some(self.solvent_at(&state, pure, Some(ratio))?)
            } else {
                None
            };
        let mut result = ElectrolyteActivity {
            reference: Arc::downgrade(&pure.closed),
            formula: q,
            single_ion: logs.map(f64::exp),
            mean_ionic_mole_fraction_scale: log_x.exp(),
            mean_ionic_log_molality_scale: log_m,
            mean_ionic_molality_scale: log_m.exp(),
            mean_ionic_molarity_scale: log_x.exp() * (pure.density() / state.density()),
            solute_molalities: molalities,
            solute_molarities: molarities,
            ionic_strength_mol_per_kg: im,
            ionic_strength_mol_per_m3: ic,
            solvent,
            mean_ionic_parameter_derivative: vec![],
            state,
        };
        if request == ActivityRequest::Full {
            for j in 0..self.active_parameters().len() {
                let (mean, solvent) = self.activity_column(reference, &result, j, request);
                result.mean_ionic_parameter_derivative.push(mean);
                if let Some(s) = &mut result.solvent {
                    s.push_column(solvent);
                }
            }
        }
        Ok(result)
    }

    fn activity_column(
        &self,
        reference: &InfiniteDilutionReference,
        activity: &ElectrolyteActivity,
        j: usize,
        request: ActivityRequest,
    ) -> (Option<f64>, Option<f64>) {
        let pure = &reference.solvent_state;
        let q = reference.formula.unwrap();
        let [a, b] = q.ions;
        let solvent = activity
            .solvent
            .as_ref()
            .and_then(|_| single(&pure.composition))
            .filter(|_| request != ActivityRequest::MeanIonic);
        let indices = [a, b, solvent.unwrap_or_default()];
        let selected = match (request, solvent) {
            (ActivityRequest::Osmotic, None) => return (None, None),
            (ActivityRequest::Osmotic, Some(_)) => &indices[2..],
            (_, Some(_)) => &indices[..],
            (_, None) => &indices[..2],
        };
        let v = self.phi_actions(&activity.state, self.parameter_axis(j), selected);
        let mean = || {
            if request == ActivityRequest::Osmotic {
                return None;
            }
            let base = reference.pure_actions[j].ions.get_or_init(|| {
                let base = self.phi_actions(pure, self.parameter_axis(j), &q.ions);
                [base[a], base[b]]
            });
            finite(
                activity.mean_ionic_molality_scale * q.mean([v[a]? - base[0]?, v[b]? - base[1]?]),
            )
        };
        (
            mean(),
            solvent.and_then(|s| Some(v[s]? - self.pure_solvent_action(reference, j, s)?)),
        )
    }

    pub fn electrolyte_parameter_action(
        &self,
        reference: &InfiniteDilutionReference,
        activity: &ElectrolyteActivity,
        j: usize,
        request: ActivityRequest,
    ) -> Option<f64> {
        let pure = &reference.solvent_state;
        if j >= self.active_parameters().len()
            || reference.formula != Some(activity.formula)
            || !pure.owner.ptr_eq(&self.identity())
            || !activity.reference.ptr_eq(&Arc::downgrade(&pure.closed))
            || request == ActivityRequest::Full
        {
            return None;
        }
        let (mean, delta) = self.activity_column(reference, activity, j, request);
        match request {
            ActivityRequest::MeanIonic => mean,
            ActivityRequest::Osmotic => {
                let s = activity.solvent.as_ref()?;
                s.osmotic_coefficient?;
                Some(-delta? / s.ratio)
            }
            ActivityRequest::Full => None,
        }
    }
    pub fn electrolyte_input_action(
        &self,
        reference: &InfiniteDilutionReference,
        activity: &ElectrolyteActivity,
        m: f64,
        d: ElectrolyteInputDirection,
    ) -> Result<ElectrolyteInputAction, Failure> {
        let pure = &reference.solvent_state;
        let x = &pure.composition;
        let s = single(x).ok_or_else(|| invalid("pure solvent required"))?;
        let q = reference
            .formula
            .ok_or_else(|| invalid("ionic reference required"))?;
        let y = self.formula_composition(x, q, m)?;
        let (t, p) = (pure.temperature, pure.pressure);
        require(
            pure.owner.ptr_eq(&self.identity())
                && activity.state.matches(self, t, p, &y)
                && [d.temperature, d.pressure, d.molality]
                    .iter()
                    .all(|a| a.is_finite()),
            "electrolyte action mismatch",
        )?;
        let mass = self.mass(x, Some(q))?;
        let ratio = q.count() * mass * m;
        let ds = q.count() * mass * d.molality;
        let dx = mass * d.molality / (1. + ratio).powi(2);
        let dilute = axis(x.len(), d.temperature, d.pressure);
        let mut finite = dilute.clone();
        finite.composition[s] = -q.count() * dx;
        for (i, a) in q.ions.into_iter().zip(q.stoichiometry) {
            finite.composition[i] = f64::from(a) * dx
        }
        let mut indices = q.ions.to_vec();
        if activity.solvent.is_some() {
            indices.push(s);
        }
        let f = self.phi_actions(&activity.state, finite.clone(), &indices);
        let r = self.phi_actions(pure, dilute, &indices);
        let read =
            |v: Option<f64>| v.ok_or_else(|| invalid("unavailable electrolyte input action"));
        let grad = |i: usize| Ok::<_, Failure>(read(f[i])? - read(r[i])?);
        let [a, b] = q.ions;
        let mean_ionic =
            activity.mean_ionic_molality_scale * (q.mean([grad(a)?, grad(b)?]) - ds / (1. + ratio));
        let osmotic = if let Some(v) = activity
            .solvent
            .as_ref()
            .and_then(|v| v.osmotic_coefficient)
        {
            Some(-(finite.composition[s] / y[s] + grad(s)? + v * ds) / ratio)
        } else {
            None
        };
        Ok(ElectrolyteInputAction {
            mean_ionic,
            osmotic,
            reference_column: [read(r[a])?, read(r[b])?],
        })
    }
    #[allow(clippy::too_many_arguments)]
    pub fn aqueous_ph(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        reference: &InfiniteDilutionReference,
        hydrogen: usize,
        water: usize,
        standard: f64,
        gauge: &str,
    ) -> Result<AqueousPH, Failure> {
        self.validate_electroneutrality(x)?;
        let z = &self.parameters().fixed.charge_number;
        require(
            gauge == "eos" && positive(standard),
            "pH requires the eos single-ion gauge and positive finite standard molality",
        )?;
        require(
            z.get(hydrogen) == Some(&1) && z.get(water) == Some(&0),
            "declare a monovalent hydrogen cation and neutral aqueous solvent",
        )?;
        if !reference
            .solvent_state
            .matches(self, t, p, &unit(x.len(), water))
            || !reference
                .formula
                .is_some_and(|q| q.ions.contains(&hydrogen))
        {
            return Err(Failure::Unavailable {
                order: 0,
                cause: "missing aqueous hydrogen-ion reference".into(),
            });
        }
        if x[water] == 0. {
            return Err(Failure::Unavailable {
                order: 0,
                cause: "aqueous solvent absent".into(),
            });
        }
        if x[hydrogen] == 0. {
            return Ok(AqueousPH {
                hydrogen_activity: 0.,
                ph: None,
            });
        }
        let state = self
            .close_reference(t, p, x, Branch::Liquid)?
            .into_state()?;
        let mut refs = vec![None; x.len()];
        refs[hydrogen] = reference.solvent_state.raw(hydrogen);
        let a = self.species_activities(
            &state,
            &refs,
            &NeutralReferenceDeclaration {
                solvent_index: water,
                solute_molality_ratios: vec![],
                standard_molality_mol_per_kg: standard,
                species_reference: vec![],
            },
            ReferenceSourceBasis::CommonMolalityInfiniteDilution,
        )?;
        Ok(AqueousPH {
            hydrogen_activity: a.activities[hydrogen]
                .ok_or(Failure::Arithmetic("hydrogen activity"))?,
            ph: a.log_activities[hydrogen].map(|v| -v / LN_10),
        })
    }
    pub fn henry_constants(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        indices: &[usize],
    ) -> Result<Vec<HenryConstant>, Failure> {
        self.insert_probes(t, p, x, indices, true)
    }
    pub fn insert_probes(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        indices: &[usize],
        full: bool,
    ) -> Result<Vec<HenryConstant>, Failure> {
        self.validate_electroneutrality(x)?;
        let mut probes = indices.to_vec();
        probes.sort_unstable();
        require(
            !probes.is_empty()
                && probes.iter().all(|&i| x.get(i) == Some(&0.))
                && probes.windows(2).all(|a| a[0] != a[1]),
            "distinct absent Henry probes required",
        )?;
        let background = self.close_reference(t, p, x, Branch::Liquid)?;
        let mut rows = vec![];
        for i in probes {
            let mut row = HenryConstant {
                component_index: i,
                status: Status::DensityUnavailable,
                raw_log_reference: None,
                henry_constant_px: None,
                log_gamma_infinity: None,
                gamma_infinity: None,
                log_uncertainty: None,
                parameter_columns: vec![],
            };
            if self.parameters().fixed.charge_number[i] != 0 {
                row.status = Status::IonicInsertion
            } else if let Some(s) = background.admitted() {
                row.raw_log_reference = s.raw(i);
                row.henry_constant_px = row
                    .raw_log_reference
                    .and_then(|a| finite(R * t * a.exp()))
                    .filter(|&a| a > 0.);
                row.status = if row.henry_constant_px.is_some() {
                    Status::Available
                } else {
                    Status::Nonfinite
                };
                if let Some(raw) = row.raw_log_reference {
                    let dp = self.reference_column(
                        t,
                        p,
                        x,
                        &[axis(x.len(), 0., 1.)],
                        &s.root,
                        &unit(x.len(), i),
                    );
                    row.log_uncertainty = dp.ok().and_then(|v| {
                        finite(
                            v.abs() * s.pressure_error()
                                + policy::REFERENCE_LOG_FLOOR.value
                                    * (raw - (p / (R * t)).ln()).abs().max(1.),
                        )
                    });
                    if full {
                        let pure = self.pure_reference(t, p, i, Branch::Liquid)?;
                        row.log_gamma_infinity = pure
                            .admitted()
                            .and_then(|a| finite(raw - (p / (R * t)).ln() - a.log_phi[i]?));
                        row.gamma_infinity = row
                            .log_gamma_infinity
                            .and_then(|v| finite(v.exp()))
                            .filter(|&v| v > 0.);
                        for j in 0..self.active_parameters().len() {
                            let d = self.parameter_axis(j);
                            let dl = self.phi_actions(s, d.clone(), &[i])[i];
                            let log_gamma_infinity = pure
                                .admitted()
                                .and_then(|a| finite(dl? - self.phi_actions(a, d, &[i])[i]?));
                            row.parameter_columns.push(HenryParameter {
                                log_henry: dl,
                                henry_constant_px: row
                                    .henry_constant_px
                                    .and_then(|h| finite(h * dl?)),
                                log_gamma_infinity,
                            })
                        }
                    }
                }
            }
            rows.push(row)
        }
        Ok(rows)
    }
    pub fn sechenov(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        indices: &[usize],
        q: Formula,
        m: f64,
    ) -> Result<Vec<SechenovSecant>, Failure> {
        let mass = self.mass(x, Some(q))?;
        let brine = self.formula_composition(x, q, m)?;
        let zero = self.insert_probes(t, p, x, indices, false)?;
        let salt = self.insert_probes(t, p, &brine, indices, false)?;
        let scale = (R * t).ln() + mass.ln();
        let dilution = (mass * m * q.count()).ln_1p();
        Ok(zero
            .iter()
            .zip(salt)
            .map(|(a, b)| {
                let candidate = a
                    .raw_log_reference
                    .zip(b.raw_log_reference)
                    .and_then(|(u, v)| finite(((v - u) - dilution) / LN_10 / m));
                let uncertainty = a
                    .log_uncertainty
                    .zip(b.log_uncertainty)
                    .and_then(|(u, v)| finite((u + v) / LN_10 / m));
                let status = match (candidate, uncertainty) {
                    (Some(v), Some(e)) if v.abs() > e => SechenovStatus::Available,
                    (Some(_), Some(_)) => SechenovStatus::Unresolved,
                    _ if a.raw_log_reference.is_none() || b.raw_log_reference.is_none() => {
                        SechenovStatus::EndpointUnavailable
                    }
                    _ => SechenovStatus::Nonfinite,
                };
                SechenovSecant {
                    component_index: a.component_index,
                    salt_free_log_henry_pm: a.raw_log_reference.map(|v| v + scale),
                    brine_log_henry_pm: b.raw_log_reference.map(|v| v + (scale - dilution)),
                    candidate,
                    uncertainty,
                    status,
                }
            })
            .collect())
    }
}

#[derive(Clone, Copy, Debug)]
pub struct ApparentValue {
    pub value: Option<f64>,
    pub subtraction_error: Option<f64>,
    pub status: Status,
}
impl ApparentValue {
    fn missing(status: Status) -> Self {
        Self {
            value: None,
            subtraction_error: None,
            status,
        }
    }
    fn measured(v: f64, e: f64) -> Self {
        if !v.is_finite() || !e.is_finite() {
            return Self::missing(Status::Nonfinite);
        }
        Self {
            value: Some(v),
            subtraction_error: Some(e),
            status: if e > 0. && v.abs() <= e {
                Status::CentralPropertyUnavailable
            } else {
                Status::Available
            },
        }
    }
    fn combine(self, other: Self, f: impl FnOnce(f64, f64, f64, f64) -> Self) -> Self {
        match (self.value, other.value) {
            (Some(a), Some(b)) => f(
                a,
                b,
                self.subtraction_error.unwrap(),
                other.subtraction_error.unwrap(),
            ),
            (None, _) => self,
            _ => other,
        }
    }
    fn difference(self, other: Self) -> Self {
        self.combine(other, |a, b, u, v| Self::measured(a - b, u + v))
    }
}
#[derive(Clone, Debug)]
pub struct ApparentProperties {
    pub background: MixingReference,
    pub solution: MixingReference,
    pub diluted: Option<MixingReference>,
    pub volume: ApparentValue,
    pub enthalpy: ApparentValue,
    pub isobaric_heat_capacity: ApparentValue,
    pub enthalpy_limit: ApparentValue,
    pub relative_enthalpy: ApparentValue,
    pub dilution_enthalpy: Option<ApparentValue>,
}
impl HelmholtzModel {
    pub fn apparent_formula_properties(
        &self,
        t: f64,
        p: f64,
        background: &[f64],
        q: Formula,
        increment: f64,
        final_amount: Option<f64>,
    ) -> Result<ApparentProperties, Failure> {
        use ApparentValue as A;
        q.validate(self)?;
        let total = background.iter().sum::<f64>();
        let count = q.count();
        require(
            background.len() == self.parameters().component_count()
                && positive(total)
                && positive(increment)
                && final_amount.is_none_or(positive),
            "positive formula amounts required",
        )?;
        let close = |amount: f64| {
            let mut x = background.to_vec();
            for (i, v) in q.ions.into_iter().zip(q.stoichiometry) {
                x[i] += amount * f64::from(v)
            }
            for a in &mut x {
                *a /= total + amount * count
            }
            self.close_reference(t, p, &x, Branch::Liquid)
        };
        let solution = close(increment)?;
        let diluted = final_amount.map(close).transpose()?;
        let background = close(0.)?;
        let thermal = || -> Result<(f64, f64), Status> {
            let record = self
                .thermochemistry()
                .ok_or(Status::MissingThermochemistry)?;
            let mut h = 0.;
            let mut cp = 0.;
            for (i, v) in q.ions.into_iter().zip(q.stoichiometry) {
                let pieces = &record.component_intervals[i];
                if pieces.is_empty() {
                    return Err(Status::MissingThermochemistry);
                }
                let a = ideal::interval(pieces, t).ok_or(Status::OutsideInterval)?;
                let e = ideal::thermal(&a.correlation, t, record.standard_pressure)
                    .map_err(|_| Status::Nonfinite)?;
                h += f64::from(v) * e.h;
                cp += f64::from(v) * e.cp
            }
            Ok((h, cp))
        };
        let ideal = thermal();
        let endpoint = |r: &MixingReference| {
            let Some(s) = r.admitted() else {
                return [A::missing(Status::DensityUnavailable); 3];
            };
            let v = 1. / s.density();
            let dp = s.pressure_error();
            let rows = self
                .at_root(
                    t,
                    p,
                    &s.composition,
                    &[
                        ResidualEnthalpy,
                        ResidualIsobaricHeatCapacity,
                        ResidualIsochoricHeatCapacity,
                    ],
                    &[axis(s.composition.len(), 0., 1.)],
                    &s.root,
                )
                .results;
            let caloric = |i: usize| {
                let row = &rows[i];
                let center = [s.residual_enthalpy, s.residual_cp][i];
                let Some(a) = center else {
                    return A::missing(Status::CentralPropertyUnavailable);
                };
                let Some(slope) = row.action else {
                    return A::missing(row.status);
                };
                let scale = if i == 0 {
                    a.abs() + R * t
                } else {
                    let cv = rows[2].value.unwrap_or_default();
                    cv.abs() + (a - cv + R).abs() + R
                };
                A::measured(
                    a,
                    dp * slope.abs()
                        + (policy::DENSITY_STRUCTURE_ROUNDOFF.value * scale)
                            .max(row.value.map_or(0., |v| (v - a).abs())),
                )
            };
            [
                A::measured(
                    v,
                    dp * v * v / s.root.pressure_density_derivative + 2. * f64::EPSILON * v,
                ),
                caloric(0),
                caloric(1),
            ]
        };
        let a = endpoint(&background);
        let b = endpoint(&solution);
        let quotient = |a: A, b: A, amount: f64| {
            a.combine(b, |a, b, u, v| {
                let ratio = total / amount;
                let added = count * b;
                let delta = b - a;
                let value = ratio.mul_add(delta, added);
                A::measured(
                    value,
                    ratio * (u + v)
                        + count * v
                        + f64::EPSILON * (added.abs() + 2. * (ratio * delta).abs() + value.abs()),
                )
            })
        };
        let absolute = |a: A, cp: bool| match (a.value, ideal) {
            (Some(v), Ok((h, c))) => {
                A::measured(v + if cp { c } else { h }, a.subtraction_error.unwrap())
            }
            (_, Err(status)) => A::missing(status),
            _ => a,
        };
        let limit = if let Some(s) = background.admitted() {
            let x = &s.composition;
            if q.ions.iter().all(|&i| x[i] > 0.) {
                let mut d = axis(x.len(), 0., 0.);
                d.composition = x.iter().map(|v| -count * v).collect();
                for (i, v) in q.ions.into_iter().zip(q.stoichiometry) {
                    d.composition[i] += f64::from(v)
                }
                let row = &self
                    .at_root(t, p, x, &[ResidualEnthalpy], &[d], &s.root)
                    .results[0];
                row.value
                    .zip(row.action)
                    .map_or(A::missing(row.status), |(h, a)| {
                        A::measured(h * count + a, 0.)
                    })
            } else if x
                .iter()
                .zip(&self.parameters().fixed.charge_number)
                .any(|(&x, &z)| x > 0. && z != 0)
            {
                A::missing(Status::SupportChange)
            } else {
                let f = self.phi_actions(s, axis(x.len(), 1., 0.), &q.ions);
                let [i, j] = q.ions;
                f[i].zip(f[j])
                    .map_or(A::missing(Status::IonicInsertion), |(u, v)| {
                        A::measured(-R * t * t * count * q.mean([u, v]), 0.)
                    })
            }
        } else {
            A::missing(Status::DensityUnavailable)
        };
        let h = quotient(a[1], b[1], increment);
        let dilution_enthalpy = diluted
            .as_ref()
            .zip(final_amount)
            .map(|(s, v)| quotient(a[1], endpoint(s)[1], v).difference(h));
        Ok(ApparentProperties {
            volume: quotient(a[0], b[0], increment),
            enthalpy: absolute(h, false),
            isobaric_heat_capacity: absolute(quotient(a[2], b[2], increment), true),
            enthalpy_limit: absolute(limit, false),
            relative_enthalpy: h.difference(limit),
            dilution_enthalpy,
            background,
            solution,
            diluted,
        })
    }
}
