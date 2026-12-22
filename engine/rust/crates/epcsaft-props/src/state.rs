//! One-mole density and pressure charts. SI units throughout.
use crate::{
    DerivativeOrder, HelmholtzDerivatives, HelmholtzModel, NeutralProperty, PartialHeatCapacities,
    PropertyActionStatus as Status, StateStatus, ThermochemistryStatus, Workspace,
    density::*,
    energy::Columns,
    parameters::{lift, positive, require},
    with_workspace,
    workspace::with_workspace_result,
};
use epcsaft_core::{
    Failure, Jet, Scalar, Taylor,
    convergence::{Convergence, NumericalRank, Stop},
    identity::bitwise_equal,
    numerical_policy::{SolverOption, SolverOptions},
    parameters::msa_screening,
    physical_constants::{GAS_CONSTANT_J_PER_MOL_K as R, NUMBER_DENSITY_PER_ANGSTROM3},
    trace::{retain_failure, retain_first, retain_rank},
};
use epcsaft_eos::{State as Point, charge_graph, dielectric, energy, geometry};
use std::{sync::Weak, thread};

type Components = Vec<Option<f64>>;
#[derive(Clone, Debug, Default)]
pub struct State {
    identity: Weak<()>,
    transport_model: Option<HelmholtzModel>,
    pub(crate) thermal_refusal: Option<(usize, &'static str)>,
    pub(crate) formation_references: Vec<Option<crate::FormationReference>>,
    pub temperature: f64,
    pub requested_pressure: Option<f64>,
    pub composition: Vec<f64>,
    pub solver_options: SolverOptions,
    pub hard_chain: f64,
    pub dispersion: f64,
    pub association: f64,
    pub debye_huckel: f64,
    pub msa: f64,
    pub born: f64,
    pub dipolar: f64,
    pub cation_mixing: f64,
    pub bulk_relative_permittivity: f64,
    pub residual_helmholtz: f64,
    pub compressibility_factor: f64,
    pub pressure: f64,
    pub residual_chemical_potential_over_rt: Components,
    pub log_fugacity_coefficient: Option<Components>,
    pub fugacity: Option<Components>,
    pub fugacity_coefficient: Option<Components>,
    pub total_helmholtz: Option<f64>,
    pub total_gibbs: Option<f64>,
    pub residual_gibbs: Option<f64>,
    pub molar_mass: Option<f64>,
    pub component_property_status: Vec<Status>,
    pub calorics: [Option<f64>; 15],
    pub thermochemistry_status: ThermochemistryStatus,
    pub molar_density: f64,
    pub pressure_density_derivative: f64,
    pub log_fugacity_parameter_derivative: Components,
    pub density_parameter_derivative: Components,
    pub permittivity_parameter_derivative: Components,
    pub unavailable_properties: Vec<(String, Status)>,
    pub site_fractions: Vec<f64>,
    pub pathway_weight: Option<f64>,
    pub density_convergence: Option<Convergence>,
    pub density_pressure_closure: Option<DensityPressureClosure>,
    pub density_branch: DensityBranch,
    pub requested_density_branch: DensityBranch,
    pub stable_root_count: Option<usize>,
    pub density_loop: DensityLoopWitnesses,
    pub molar_volume_temperature_derivative: Option<f64>,
    pub molar_volume_pressure_derivative: Option<f64>,
    pub isothermal_compressibility: Option<f64>,
    pub isobaric_expansivity: Option<f64>,
    pub heat_capacity_ratio: Option<f64>,
    pub isentropic_compressibility: Option<f64>,
    pub speed_of_sound: Option<f64>,
    pub joule_thomson_coefficient: Option<f64>,
    pub partial_molar_volume: Option<Components>,
    pub partial_molar_enthalpy: Option<Components>,
    pub partial_molar_entropy: Option<Components>,
    pub partial_molar_internal_energy: Option<Components>,
    pub partial_molar_isobaric_heat_capacity: Option<Components>,
    pub partial_molar_isochoric_heat_capacity: Option<Components>,
    pub first_numerical_failure: Option<Convergence>,
    pub rank_records: Vec<NumericalRank>,
}
impl State {
    /// Evaluate at this state's admitted density. No pressure solve or flash.
    pub fn transport(&self, observable: crate::PropertyObservable) -> Result<Option<f64>, Failure> {
        use crate::PropertyObservable::*;
        let Some(model) = &self.transport_model else {
            return Ok(None);
        };
        if !self.at(model, self.temperature, &self.composition)
            || !matches!(observable, Viscosity | ThermalConductivity | SelfDiffusion)
            || observable == SelfDiffusion && self.composition.len() != 1
        {
            return Ok(None);
        }
        Ok(model
            .density_actions(
                self.temperature,
                self.molar_density,
                &self.composition,
                &[observable],
                &[],
            )?
            .results[0]
            .value)
    }

    /// Select self diffusion by component ID or reciprocal diffusion by two IDs.
    pub fn diffusion(
        &self,
        component: &str,
        partner: Option<&str>,
    ) -> Result<Option<f64>, Failure> {
        use crate::PropertyObservable::*;
        let Some(model) = &self.transport_model else {
            return Ok(None);
        };
        if !self.at(model, self.temperature, &self.composition) {
            return Ok(None);
        }
        let ids = &model.parameters().fixed.properties.component_ids;
        let index = |key: &str| {
            ids.iter()
                .position(|id| id == key)
                .ok_or(Failure::Shape("unknown diffusion component"))
        };
        let i = index(component)?;
        let pair = partner
            .map(index)
            .transpose()?
            .map(|j| (i.min(j), i.max(j)));
        if pair == Some((i, i)) {
            return Err(Failure::Shape(
                "diffusion pair requires distinct components",
            ));
        }
        let observable = if pair.is_some() {
            MaxwellStefanDiffusion
        } else {
            SelfDiffusion
        };
        Ok(model
            .density_actions(
                self.temperature,
                self.molar_density,
                &self.composition,
                &[observable],
                &[],
            )?
            .results
            .iter()
            .find(|r| {
                if pair.is_some() {
                    r.pair == pair
                } else {
                    r.component == Some(i)
                }
            })
            .and_then(|r| r.value))
    }

    pub(crate) fn publish_density(&mut self, r: DensityRoot) {
        self.density_convergence = Some(r.convergence);
        self.density_pressure_closure = Some(r.pressure_closure);
        self.density_branch = r.branch;
        self.requested_density_branch = r.requested_branch;
        self.stable_root_count = r.stable_root_count;
        self.density_loop = r.density_loop;
        retain_first(
            &mut self.first_numerical_failure,
            r.first_numerical_failure,
            true,
        );
        for rank in &r.rank_records {
            retain_rank(&mut self.rank_records, rank, &[], None)
        }
    }

    pub fn at(&self, model: &HelmholtzModel, t: f64, x: &[f64]) -> bool {
        self.identity.ptr_eq(&model.identity())
            && self.temperature.to_bits() == t.to_bits()
            && bitwise_equal(&self.composition, x)
    }
    pub fn closed_at(&self, model: &HelmholtzModel, t: f64, p: f64, x: &[f64]) -> bool {
        self.at(model, t, x) && self.requested_pressure.map(f64::to_bits) == Some(p.to_bits())
    }
    pub fn molar_volume(&self) -> f64 {
        1. / self.molar_density
    }
    pub fn density_side(&self) -> DensitySide {
        self.density_loop
            .density_side(self.density_branch, self.molar_density)
    }
    pub fn returned_density_branch(&self) -> DensityBranch {
        reported_density_branch(self.density_side())
    }
    pub fn density_branch_mismatch(&self) -> bool {
        let returned = self.returned_density_branch();
        self.requested_density_branch != DensityBranch::Unspecified
            && returned != DensityBranch::Unspecified
            && self.requested_density_branch != returned
    }
    pub(crate) fn optional(
        &mut self,
        key: impl Into<String>,
        value: f64,
        status: Status,
    ) -> Option<f64> {
        if status == Status::Available && value.is_finite() {
            Some(value)
        } else {
            self.unavailable_properties.push((
                key.into(),
                if status == Status::Available {
                    Status::Nonfinite
                } else {
                    status
                },
            ));
            None
        }
    }
}
#[derive(Clone, Debug, Default)]
pub struct LogFugacityTerms {
    pub hard_chain: Components,
    pub dispersion: Components,
    pub association: Components,
    pub debye_huckel: Components,
    pub msa: Components,
    pub born: Components,
    pub dipolar: Components,
    pub cation_mixing: Components,
    pub log_compressibility_factor: f64,
}
#[derive(Clone, Debug, Default)]
pub struct NeutralPropertyDerivatives {
    pub value: f64,
    pub gradient: Vec<f64>,
    pub hessian: Vec<f64>,
}
#[derive(Clone, Debug)]
pub struct ChargeFormFactor {
    pub omega: Vec<f64>,
    pub q: f64,
    pub omega_derivatives: Vec<Vec<f64>>,
    pub q_derivatives: Vec<f64>,
}
#[derive(Clone, Debug, Default)]
pub struct StateBatch {
    pub components: usize,
    pub sites: usize,
    pub parameter_columns: usize,
    pub rows: Vec<Option<State>>,
    pub status: Vec<StateStatus>,
    pub cause: Vec<String>,
    pub failure_record: Vec<Option<Convergence>>,
    pub failure_first: Vec<Option<Convergence>>,
}

impl HelmholtzModel {
    fn state_order(
        &self,
        fixed: bool,
        derived: bool,
        capacities: PartialHeatCapacities,
    ) -> StateOrder {
        if (fixed || self.active_parameters().is_empty())
            && !derived
            && capacities != PartialHeatCapacities::Include
        {
            StateOrder::Thermal
        } else if fixed {
            StateOrder::Fixed
        } else {
            StateOrder::Active
        }
    }
    pub fn state(
        &self,
        t: f64,
        rho: f64,
        x: &[f64],
        derived: bool,
        capacities: PartialHeatCapacities,
    ) -> Result<State, Failure> {
        with_workspace(self, |ws| {
            self.state_with_workspace(ws, t, rho, x, derived, capacities)
        })
    }
    pub(crate) fn state_with_workspace(
        &self,
        ws: &mut Workspace,
        t: f64,
        rho: f64,
        x: &[f64],
        derived: bool,
        capacities: PartialHeatCapacities,
    ) -> Result<State, Failure> {
        self.validate_composition(x)?;
        require(positive(rho), "molar density")?;
        let order = self.state_order(false, derived, capacities);
        let d = self.state_derivatives(ws, t, rho, x, order)?;
        self.assemble_state(ws, t, rho, x, derived, capacities, order, None, d)
    }
    #[allow(clippy::too_many_arguments)]
    pub fn state_at_pressure(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        branch: DensityBranch,
        anchor_density: Option<f64>,
        derived: bool,
        fixed: bool,
        capacities: PartialHeatCapacities,
    ) -> Result<State, DensityError> {
        with_workspace_result(self, |ws| {
            self.state_at_pressure_with_workspace(
                ws,
                t,
                p,
                x,
                branch,
                anchor_density,
                derived,
                fixed,
                capacities,
            )
        })
    }
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn state_at_pressure_with_workspace(
        &self,
        ws: &mut Workspace,
        t: f64,
        p: f64,
        x: &[f64],
        branch: DensityBranch,
        anchor_density: Option<f64>,
        derived: bool,
        fixed: bool,
        capacities: PartialHeatCapacities,
    ) -> Result<State, DensityError> {
        let (mut out, r) = self.closed_state(
            ws,
            t,
            p,
            x,
            branch,
            anchor_density,
            derived,
            fixed,
            capacities,
        )?;

        out.publish_density(r);
        Ok(out)
    }
    pub(crate) fn pressure_request(branch: DensityBranch, anchor: Option<f64>) -> DensityRequest {
        DensityRequest {
            branch,
            start: anchor.map_or(DensityStart::Automatic, DensityStart::Anchor),
            replay_pressure: false,
            ..Default::default()
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn closed_state(
        &self,
        ws: &mut Workspace,
        t: f64,
        p: f64,
        x: &[f64],
        branch: DensityBranch,
        anchor_density: Option<f64>,
        derived: bool,
        fixed: bool,
        capacities: PartialHeatCapacities,
    ) -> Result<(State, DensityRoot), DensityError> {
        self.validate_composition(x)?;
        let order = self.state_order(fixed, derived, capacities);
        let mut request = Self::pressure_request(branch, anchor_density);
        let mut root = self.density_root_with_workspace(t, p, x, request, ws)?;
        let rt = R * t;
        let tol = self.solver_options().value(SolverOption::Density);
        loop {
            let rho = root.molar_density;
            let d = self.state_derivatives(ws, t, rho, x, order)?;
            let sample = self.pressure_sample(t, rho, &d.energy);
            let replay =
                !self.parameters().fixed.ideal_gas && pressure_publication_replay(&sample, rt, tol);
            let closure = pressure_closure(&sample, rt, p, tol);
            if !self.parameters().fixed.ideal_gas
                && !root.pressure_replayed
                && !request.replay_pressure
                && (replay || !closure.requested_tolerance_met)
            {
                request.replay_pressure = true;
                let evaluations = root.convergence.evaluations;
                root = self.density_root_with_workspace(t, p, x, request, ws)?;
                root.convergence.evaluations += evaluations;
                continue;
            }
            if !root.pressure_replayed || !replay {
                let c = &mut root.convergence;
                c.residual = closure.signed_residual_pa.abs() / (rho * rt);
                c.floor = Some(sample.site_uncertainty / (rho * rt));
                c.amplification = Some(rho * rt / sample.slope);
                c.stop = classify_pressure(
                    &sample,
                    &closure,
                    self.solver_options().criterion(SolverOption::Density),
                    rt,
                    c.stop == Stop::BudgetExhausted,
                );
                if closure.requested_tolerance_met {
                    c.cause.clear()
                } else {
                    if c.cause.is_empty() {
                        c.cause = "published pressure does not meet the requested criteria".into()
                    }
                    retain_first(&mut root.first_numerical_failure, Some(c.clone()), false);
                }
                root.pressure_closure = closure;
            }
            let state =
                self.assemble_state(ws, t, rho, x, derived, capacities, order, Some(&root), d)?;
            root.pressure_density_derivative = state.pressure_density_derivative;
            root.pressure_residual = root.pressure_closure.signed_residual_pa;
            return Ok((state, root));
        }
    }
    fn pressure_sample(&self, t: f64, rho: f64, d: &HelmholtzDerivatives) -> PressurePoint {
        let rt = R * t;
        let fv = d.gradient[1];
        let site_uncertainty = rt * d.gradient_floor;
        PressurePoint {
            density: rho,
            pressure: rt * ((1. / (1. / rho)) - fv),
            slope: rt * (1. + d.volume_second_derivative / rho / rho),
            uncertainty: if self.parameters().fixed.ideal_gas {
                0.
            } else {
                pressure_roundoff(rt, rho, fv) + site_uncertainty
            },
            site_uncertainty,
            ..Default::default()
        }
    }
    pub fn state_pressure(&self, t: f64, rho: f64, x: &[f64]) -> Option<f64> {
        with_workspace(self, |ws| {
            self.validate_composition(x)?;
            require(positive(rho), "molar density")?;
            let order = if x.contains(&0.) {
                DerivativeOrder::IsothermalPhaseGradient
            } else {
                DerivativeOrder::FixedParameterGradient
            };
            let d = self.evaluate_point(ws, t, 1. / rho, x, order)?;
            let p = R * t * (rho - d.gradient[1]);
            let u = pressure_roundoff(R * t, rho, d.gradient[1]) + R * t * d.gradient_floor;
            if !self.parameters().fixed.ideal_gas && pressure_cancellation(p, u) {
                Ok(wider_pressure(self.parameters(), t, rho, x, &mut ws.density)?.pressure)
            } else {
                Ok(p)
            }
        })
        .ok()
        .filter(|v| v.is_finite())
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum StateOrder {
    Active,
    Fixed,
    // Fugacities require amount gradients. Only the T,V block enters
    // pressure closure and the bulk calorics when no partials are requested.
    Thermal,
}

pub(crate) fn insertion_status(cause: &str) -> Status {
    if cause == "IonicInsertion" {
        Status::IonicInsertion
    } else {
        Status::SupportChange
    }
}

impl State {
    fn set_terms<S: Scalar<Real = f64>>(&mut self, terms: &epcsaft_eos::Terms<S>, msa: bool) {
        self.hard_chain = terms.hard_chain.center();
        self.dispersion = terms.dispersion.center();
        self.association = terms.association.center();
        self.debye_huckel = if msa { 0. } else { terms.screening.center() };
        self.msa = if msa { terms.screening.center() } else { 0. };
        self.born = terms.charging.center();
        self.dipolar = terms.dipolar.center();
        self.cation_mixing = terms.cation_mixing.center();
        self.bulk_relative_permittivity = terms.response.epsilon.center();
    }
}

// An absent species can refuse an insertion without invalidating T, V or
// occupied-species columns. Keep the chart restricted in that case.
struct StateDerivatives {
    energy: HelmholtzDerivatives,
    status: Vec<Status>,
}
impl HelmholtzModel {
    fn state_derivatives(
        &self,
        ws: &mut Workspace,
        t: f64,
        rho: f64,
        x: &[f64],
        mode: StateOrder,
    ) -> Result<StateDerivatives, Failure> {
        let v = 1. / rho;
        let mut status = vec![Status::Available; x.len()];
        if mode == StateOrder::Thermal {
            let energy = self.evaluate_columns(ws, t, v, x, Columns::Thermal(&mut status))?;
            return Ok(StateDerivatives { energy, status });
        }
        let fixed = mode == StateOrder::Fixed;
        let order = if fixed {
            DerivativeOrder::FixedParameterStateHessian
        } else {
            DerivativeOrder::StateHessian
        };
        // A dry solvent cannot have ordinary ionic insertion derivatives.
        // Restrict the chart up front instead of evaluating the solvent and
        // then repeating it once for each refused ion.
        let charge = &self.parameters().fixed.charge_number;
        let dry = x.contains(&0.)
            && charge.iter().any(|&z| z != 0)
            && !epcsaft_eos::helmholtz::has_ions(charge, x);
        if !dry {
            match self.evaluate_point(ws, t, v, x, order) {
                Ok(energy) => return Ok(StateDerivatives { energy, status }),
                Err(Failure::Unavailable { .. }) if x.contains(&0.) => {}
                Err(e) => return Err(e),
            }
        }
        let mut d = self.evaluate_columns(ws, t, v, x, Columns::OccupiedState)?;
        let width = d.gradient.len();
        let physical = 2 + x.len();
        let theta = self.active_parameter_values();
        let end = if fixed { physical } else { width };
        for i in 2..end {
            if i < physical && x[i - 2] > 0. {
                continue;
            }
            if dry && i < physical && charge[i - 2] != 0 {
                status[i - 2] = Status::IonicInsertion;
                continue;
            }
            for j in 0..physical {
                if j >= 2 && (i < physical || status[j - 2] != Status::Available) {
                    continue;
                }
                let seed = |k, v| Jet::<f64, 4>::seed(v, &[f64::from(i == k), f64::from(j == k)]);
                let point = Point::new(
                    seed(0, t),
                    seed(1, v),
                    x.iter().enumerate().map(|(k, &a)| seed(k + 2, a)).collect(),
                );
                let params = theta
                    .iter()
                    .enumerate()
                    .map(|(k, &a)| seed(physical + k, a))
                    .collect::<Vec<_>>();
                let p = lift(self.parameters(), self.active_parameters(), &params);
                ws.counters.forward += 1;
                ws.second.association.request_sweep(&p.fixed, false);
                match energy(&point, &p, &mut ws.second) {
                    Ok(f) => {
                        d.gradient[i] = f.residual.lanes()[1];
                        d.hessian[i * width + j] = f.residual.mixed();
                        d.hessian[j * width + i] = f.residual.mixed();
                    }
                    Err(Failure::Unavailable { cause, .. }) if i < physical => {
                        status[i - 2] = insertion_status(&cause);
                        break;
                    }
                    Err(e) => return Err(e),
                }
            }
        }
        Ok(StateDerivatives { energy: d, status })
    }

    #[allow(clippy::too_many_arguments)]
    fn assemble_state(
        &self,
        ws: &mut Workspace,
        t: f64,
        rho: f64,
        x: &[f64],
        derived: bool,
        capacities: PartialHeatCapacities,
        mode: StateOrder,
        root: Option<&DensityRoot>,
        derivatives: StateDerivatives,
    ) -> Result<State, Failure> {
        let StateDerivatives {
            energy: mut d,
            status,
        } = derivatives;
        let rt = R * t;
        let v = 1. / rho;
        let params = self.parameters();
        let f = &params.fixed;
        let sample = self.pressure_sample(t, rho, &d);
        let mut p = sample.pressure;
        let mut slope = sample.slope;
        let mut z = 1. - v * d.gradient[1];
        if !f.ideal_gas
            && pressure_publication_replay(
                &sample,
                rt,
                self.solver_options().value(SolverOption::Density),
            )
        {
            if let Some(r) = root {
                if r.pressure_replayed {
                    p = r.pressure_closure.achieved_pressure_pa;
                    slope = r.pressure_density_derivative;
                    z = p / (rho * rt)
                }
            } else {
                match wider_pressure(params, t, rho, x, &mut ws.density) {
                    Ok(endpoint) => {
                        p = endpoint.pressure;
                        slope = endpoint.slope;
                        z = p / (rho * rt);
                        retain_first(
                            &mut d.first_numerical_failure,
                            endpoint.first_numerical_failure,
                            false,
                        )
                    }
                    Err(e) => retain_failure(
                        &mut d.first_numerical_failure,
                        &e,
                        "wider direct-density pressure",
                    ),
                }
            }
        }
        let msa = msa_screening(f.electrolyte_form);
        let mut out = State {
            identity: self.identity(),
            transport_model: (!self.parameters().fixed.properties.rows.is_empty())
                .then(|| self.clone()),
            temperature: t,
            composition: x.to_vec(),
            solver_options: self.solver_options().clone(),
            residual_helmholtz: d.value,
            compressibility_factor: z,
            pressure: p,
            pressure_density_derivative: slope,
            molar_density: rho,
            component_property_status: status,
            site_fractions: std::mem::take(&mut d.site_fractions),
            first_numerical_failure: d.first_numerical_failure.take(),
            rank_records: d.rank_records.iter().map(|r| (**r).clone()).collect(),
            ..Default::default()
        };
        let missing = Failure::Arithmetic("missing center contributions");
        if mode == StateOrder::Thermal {
            let terms = ws
                .density
                .state_chart
                .as_ref()
                .and_then(|c| c.thermal_terms())
                .ok_or(missing)?;
            out.set_terms(terms, msa);
        } else {
            out.set_terms(ws.center.last.as_deref().ok_or(missing)?, msa);
        }
        if ![
            p,
            z,
            slope,
            d.value,
            out.hard_chain,
            out.dispersion,
            out.association,
            out.debye_huckel,
            out.msa,
            out.born,
            out.dipolar,
            out.cation_mixing,
        ]
        .into_iter()
        .chain(out.site_fractions.iter().copied())
        .all(f64::is_finite)
            || f.permittivity_form.declared() && !out.bulk_relative_permittivity.is_finite()
        {
            return Err(Failure::Arithmetic("nonfinite mandatory state property"));
        }
        if !params.pathway_weight.is_empty() {
            out.pathway_weight = Some(geometry::pathway_weights(t, x, params)?[0])
        }
        out.requested_pressure = root.map(|r| r.pressure_closure.target_pressure_pa);
        let mut mass = 0.;
        for (i, &xi) in x.iter().enumerate().filter(|&(_, v)| *v > 0.) {
            let m = f.molar_mass_kg_per_mol[i];
            if !positive(m) {
                mass = 0.;
                break;
            }
            mass += xi * m;
        }
        out.molar_mass = positive(mass).then_some(mass);
        out.fugacities(&d)?;
        if mode == StateOrder::Active {
            self.parameter_columns(&mut out, &d)?
        }
        self.fill_calorics(ws, &mut out, &d, derived, capacities)?;
        Ok(out)
    }

    fn parameter_columns(&self, out: &mut State, d: &HelmholtzDerivatives) -> Result<(), Failure> {
        let rho = out.molar_density;
        let n = out.composition.len();
        let count = self.active_parameters().len();
        let width = d.gradient.len();
        let h = |i, j| d.hessian[i * width + j];
        let status = if out.log_fugacity_coefficient.is_none() {
            Status::CentralPropertyUnavailable
        } else if out.pressure_density_derivative <= 0. {
            Status::PressureSingular
        } else {
            Status::Available
        };
        out.log_fugacity_parameter_derivative
            .resize(n * count, None);
        for a in 0..count {
            let col = 2 + n + a;
            let va = -h(1, col) / (rho * rho + h(1, 1));
            let density = out.optional(
                format!("density_parameter_derivative[{a}]"),
                -rho * rho * va,
                status,
            );
            out.density_parameter_derivative.push(density);
            for i in 0..n {
                let k = i * count + a;
                let cause = if out.component_property_status[i] == Status::Available {
                    status
                } else {
                    out.component_property_status[i]
                };
                out.log_fugacity_parameter_derivative[k] = out.optional(
                    format!("log_fugacity_parameter_derivative[{k}]"),
                    h(2 + i, col) + (h(2 + i, 1) - rho) * va,
                    cause,
                );
            }
            if self.parameters().fixed.permittivity_form.declared() {
                let mut direction = vec![0.; count];
                direction[a] = 1.;
                let x = out
                    .composition
                    .iter()
                    .map(|&xi| vec![xi, 0.])
                    .collect::<Vec<_>>();
                let eps = if let Some(dr) = density {
                    self.bulk_relative_permittivity_series(
                        &[out.temperature, 0.],
                        &[rho, dr],
                        &x,
                        &direction,
                    )?[1]
                } else {
                    f64::NAN
                };
                let value = out.optional(
                    format!("permittivity_parameter_derivative[{a}]"),
                    eps,
                    status,
                );
                out.permittivity_parameter_derivative.push(value);
            }
        }
        Ok(())
    }
}
impl State {
    fn fugacities(&mut self, d: &HelmholtzDerivatives) -> Result<(), Failure> {
        let rt = R * self.temperature;
        let p = self.requested_pressure.unwrap_or(self.pressure);
        let z = self
            .requested_pressure
            .map_or(self.compressibility_factor, |p| {
                p / (rt * self.molar_density)
            });
        let n = self.composition.len();
        for i in 0..n {
            let mu = d.gradient[2 + i];
            let available = self.component_property_status[i] == Status::Available;
            if available && !mu.is_finite() {
                return Err(Failure::Arithmetic("nonfinite residual chemical potential"));
            }
            self.residual_chemical_potential_over_rt
                .push(available.then_some(mu));
        }
        if !positive(z) {
            for field in [
                "log_fugacity_coefficient",
                "fugacity_coefficient",
                "fugacity",
                "residual_gibbs",
            ] {
                self.unavailable_properties
                    .push((field.into(), Status::CentralPropertyUnavailable))
            }
            return Ok(());
        }
        self.residual_gibbs = self.optional(
            "residual_gibbs",
            rt * (d.value + ((self.compressibility_factor - 1.) - z.ln())),
            Status::Available,
        );
        let mut log = vec![None; n];
        let mut phi = vec![None; n];
        let mut fugacity = vec![None; n];
        for i in 0..n {
            let x = self.composition[i];
            let Some(mu) = self.residual_chemical_potential_over_rt[i] else {
                continue;
            };
            if x == 0. {
                fugacity[i] = Some(0.)
            }
            let y = mu - z.ln();
            log[i] = self.optional(
                format!("log_fugacity_coefficient[{i}]"),
                y,
                Status::Available,
            );
            phi[i] = self.optional(
                format!("fugacity_coefficient[{i}]"),
                y.exp(),
                Status::Available,
            );
            if x > 0. {
                fugacity[i] = self.optional(
                    format!("fugacity[{i}]"),
                    (x.ln() + p.ln() + y).exp(),
                    Status::Available,
                )
            }
        }
        self.log_fugacity_coefficient = Some(log);
        self.fugacity_coefficient = Some(phi);
        self.fugacity = Some(fugacity);
        Ok(())
    }
}

impl StateStatus {
    pub fn from_error(error: &DensityError) -> Self {
        match error {
            DensityError::Structure(_) => Self::DensityStructureError,
            DensityError::DensityUnavailable(e) => match e {
                Failure::Declaration(_, _) => Self::DeclarationError,
                Failure::Convergence(_) => Self::ConvergenceError,
                Failure::Shape(_) => Self::ParameterError,
                Failure::Domain(_) => Self::DomainError,
                Failure::Arithmetic(_) | Failure::Unavailable { .. } => Self::EosError,
            },
        }
    }
    pub fn from_stop(stop: Stop) -> Self {
        match stop {
            Stop::Converged => Self::Available,
            Stop::ConvergedToFloor => Self::PressurePrecisionLimited,
            _ => Self::ConvergenceError,
        }
    }
}
impl StateBatch {
    fn push(&mut self, result: Result<State, DensityError>, site_ids: &[String]) {
        let (row, status, cause, record, first) = match result {
            Ok(row) => {
                let record = row
                    .density_convergence
                    .clone()
                    .filter(|r| r.stop != Stop::Converged);
                let status = record
                    .as_ref()
                    .map_or(StateStatus::Available, |r| StateStatus::from_stop(r.stop));
                let cause = record
                    .as_ref()
                    .map_or_else(String::new, |r| r.cause.clone());
                let first = row.first_numerical_failure.clone();
                (Some(row), status, cause, record, first)
            }
            Err(DensityError::DensityUnavailable(Failure::Declaration(message, None))) => {
                (None, StateStatus::ParameterError, message, None, None)
            }
            Err(DensityError::DensityUnavailable(Failure::Convergence(c)))
                if c.rank
                    .as_ref()
                    .is_some_and(|rank| rank.basis == "mass_action_site_fractions")
                    && matches!(c.stop, Stop::Singular | Stop::IllConditioned) =>
            {
                // A refused site linearization is an EOS failure, independent
                // of whether the caller requested a density or pressure state.
                let message = format!(
                    "association at sites {}: {}",
                    site_ids.join(", "),
                    epcsaft_core::convergence::describe(&c)
                );
                (
                    None,
                    StateStatus::EosError,
                    message,
                    Some((*c).clone()),
                    Some(*c),
                )
            }
            Err(e) => {
                let (record, first) = match &e {
                    DensityError::Structure(s) => (
                        s.first_numerical_failure.clone(),
                        s.first_numerical_failure.clone(),
                    ),
                    DensityError::DensityUnavailable(Failure::Declaration(_, c)) => {
                        (c.as_deref().cloned(), None)
                    }
                    DensityError::DensityUnavailable(Failure::Convergence(c)) => {
                        (Some((**c).clone()), Some((**c).clone()))
                    }
                    _ => (None, None),
                };
                (
                    None,
                    StateStatus::from_error(&e),
                    e.to_string(),
                    record,
                    first,
                )
            }
        };
        self.rows.push(row);
        self.status.push(status);
        self.cause.push(cause);
        self.failure_record.push(record);
        self.failure_first.push(first);
    }
}
impl HelmholtzModel {
    #[allow(clippy::too_many_arguments)]
    pub fn states(
        &self,
        temperature: &[f64],
        input: &[f64],
        composition: &[Vec<f64>],
        at_pressure: bool,
        branch: DensityBranch,
        derived: bool,
        workers: usize,
        capacities: PartialHeatCapacities,
    ) -> Result<StateBatch, Failure> {
        let count = temperature.len();
        let n = self.parameters().component_count();
        require(
            input.len() == 1 || input.len() == count,
            "state input array length",
        )?;
        require(
            composition.len() == 1 || composition.len() == count,
            "composition array length",
        )?;
        require(
            composition.iter().all(|row| row.len() == n),
            "composition row width",
        )?;
        let mut out = StateBatch {
            components: n,
            sites: self.parameters().site_count(),
            parameter_columns: n * self.active_parameters().len(),
            ..Default::default()
        };
        let fixed_isotherm = at_pressure
            && count > 1
            && out.sites > 0
            && temperature[1..]
                .iter()
                .all(|t| t.to_bits() == temperature[0].to_bits())
            && composition[1..]
                .iter()
                .all(|x| bitwise_equal(x, &composition[0]));
        let run = |range: std::ops::Range<usize>| {
            with_workspace(self, |ws| {
                let mut rows: Vec<Result<State, DensityError>> = Vec::with_capacity(range.len());
                ws.density
                    .reuse_isotherm_samples(fixed_isotherm.then(|| self.association_plan()));
                for k in range {
                    let x = &composition[if composition.len() == 1 { 0 } else { k }];
                    let t = temperature[k];
                    let value = input[if input.len() == 1 { 0 } else { k }];
                    let row = if let Err(error) = self.validate_electroneutrality(x) {
                        Err(error.into())
                    } else if !positive(t) || !positive(value) {
                        Err(Failure::Shape("invalid state coordinates").into())
                    } else if at_pressure {
                        if let Some(hit) = rows
                            .last()
                            .and_then(|r| r.as_ref().ok())
                            .filter(|s| s.closed_at(self, t, value, x))
                        {
                            Ok(hit.clone())
                        } else {
                            self.state_at_pressure_with_workspace(
                                ws, t, value, x, branch, None, derived, false, capacities,
                            )
                        }
                    } else {
                        self.state_with_workspace(ws, t, value, x, derived, capacities)
                            .map_err(Into::into)
                    };
                    rows.push(row);
                }
                ws.density.reuse_isotherm_samples(None);
                Ok(rows)
            })
        };
        let threads = workers.max(1).min(count);
        if threads <= 1 {
            for row in run(0..count)? {
                out.push(row, &self.parameters().fixed.site_ids)
            }
        } else {
            thread::scope(|scope| -> Result<(), Failure> {
                let mut handles = Vec::with_capacity(threads);
                for j in 0..threads {
                    let begin = count * j / threads;
                    let end = count * (j + 1) / threads;
                    let worker = &run;
                    handles.push(scope.spawn(move || worker(begin..end)));
                }
                for h in handles {
                    for row in h
                        .join()
                        .map_err(|_| Failure::Arithmetic("state worker panicked"))??
                    {
                        out.push(row, &self.parameters().fixed.site_ids)
                    }
                }
                Ok(())
            })?
        }
        Ok(out)
    }

    pub fn log_fugacity_terms(
        &self,
        t: f64,
        rho: f64,
        x: &[f64],
    ) -> Result<LogFugacityTerms, Failure> {
        self.validate_electroneutrality(x)?;
        require(positive(rho), "molar density")?;
        with_workspace(self, |ws| {
            self.validate_point(t, 1. / rho, x)?;
            let p = lift::<Jet<f64, 2>>(self.parameters(), &[], &[]);
            let mut out = LogFugacityTerms::default();
            let mut fields = [
                &mut out.hard_chain,
                &mut out.dispersion,
                &mut out.association,
                &mut out.debye_huckel,
                &mut out.msa,
                &mut out.born,
                &mut out.dipolar,
                &mut out.cation_mixing,
            ];
            let msa = msa_screening(p.fixed.electrolyte_form);
            let total = x.iter().sum::<f64>();
            for i in 0..=x.len() {
                let n = x
                    .iter()
                    .enumerate()
                    .map(|(j, &a)| Jet::seed(a, &[f64::from(i == j)]))
                    .collect();
                let point = Point::new(
                    Jet::from_f64(t),
                    Jet::seed(1. / rho, &[f64::from(i == x.len())]),
                    n,
                );
                ws.counters.forward += 1;
                ws.counters.maximum_energy_order = ws.counters.maximum_energy_order.max(1);
                ws.first.association.request_sweep(&p.fixed, false);
                let a = match energy(&point, &p, &mut ws.first) {
                    Ok(v) => v,
                    Err(Failure::Unavailable { .. }) if i < x.len() && x[i] == 0. => {
                        for col in &mut fields {
                            col.push(None)
                        }
                        continue;
                    }
                    Err(e) => return Err(e),
                };
                if i == x.len() {
                    let z = 1. - a.residual.mixed() / rho;
                    require(positive(z), "compressibility factor")?;
                    out.log_compressibility_factor = z.ln();
                    break;
                }
                let zero = Jet::ZERO;
                for (col, term) in fields.iter_mut().zip([
                    a.hard_chain,
                    a.dispersion,
                    a.association,
                    if msa { zero } else { a.screening },
                    if msa { a.screening } else { zero },
                    a.charging,
                    a.dipolar,
                    a.cation_mixing,
                ]) {
                    col.push(Some(total * term.mixed() + term.lanes()[0]))
                }
            }
            Ok(out)
        })
    }

    pub fn bulk_relative_permittivity_series(
        &self,
        t: &[f64],
        rho: &[f64],
        x: &[Vec<f64>],
        direction: &[f64],
    ) -> Result<Vec<f64>, Failure> {
        let k = t.len();
        require(
            matches!(k, 1 | 2)
                && rho.len() == k
                && x.len() == self.parameters().component_count()
                && x.iter().all(|r| r.len() == k)
                && (direction.is_empty() || direction.len() == self.active_parameters().len()),
            "permittivity series shape",
        )?;
        let seed = |a: &[f64]| Taylor::<f64, 2>::seed(a[0], a.get(1).copied().unwrap_or_default());
        let theta = self
            .active_parameter_values()
            .iter()
            .enumerate()
            .map(|(i, &v)| Taylor::seed(v, direction.get(i).copied().unwrap_or_default()))
            .collect::<Vec<_>>();
        let p = lift(self.parameters(), self.active_parameters(), &theta);
        let fractions = x.iter().map(|v| seed(v)).collect::<Vec<_>>();
        let value = dielectric::response(
            seed(t),
            seed(rho),
            &fractions,
            &p,
            dielectric::DielectricUseMode::State,
            &mut Default::default(),
        )?;
        Ok(value.epsilon.coefficients()[..k].to_vec())
    }

    pub fn charge_form_factor(
        &self,
        k: f64,
        rho: f64,
        x: &[f64],
        order: usize,
    ) -> Result<ChargeFormFactor, Failure> {
        self.validate_composition(x)?;
        require(
            k.is_finite() && rho.is_finite() && rho >= 0. && order <= 3,
            "charge form factor wave number, density or order",
        )?;
        let wave = Taylor::<f64, 4>::seed(k, 1.);
        let f = &self.parameters().fixed;
        let mut omega = f
            .charge_number
            .iter()
            .map(|&z| Taylor::from_f64(f64::from(z).powi(2)))
            .collect::<Vec<_>>();
        if let Some(graph) = &f.charge_graph {
            for chain in &graph.chains {
                omega[chain.component] = charge_graph::chain_form_factor(chain, wave)
            }
        }
        let q = Taylor::from_f64(rho * NUMBER_DENSITY_PER_ANGSTROM3)
            * omega
                .iter()
                .zip(x)
                .fold(Taylor::ZERO, |s, (&w, &xi)| s + Taylor::from_f64(xi) * w);
        let component = |j| omega.iter().map(|w| w.derivative(j)).collect();
        Ok(ChargeFormFactor {
            omega: component(0),
            q: q.derivative(0),
            omega_derivatives: (1..=order).map(component).collect(),
            q_derivatives: (1..=order).map(|j| q.derivative(j)).collect(),
        })
    }
    pub fn neutral_property(
        &self,
        t: f64,
        rho: f64,
        property: NeutralProperty,
        order: DerivativeOrder,
    ) -> Result<NeutralPropertyDerivatives, Failure> {
        use DerivativeOrder::*;
        let p = self.parameters();
        require(
            matches!(order, Value | Gradient | Hessian)
                && p.component_count() == 1
                && p.site_count() == 0
                && self.active_parameters().is_empty()
                && p.fixed.charge_number[0] == 0
                && !p.fixed.electrolyte_form.declared()
                && !p.fixed.permittivity_form.declared()
                && positive(rho),
            "neutral property chart or derivative order",
        )?;
        let v = 1. / rho;
        let pressure = property == NeutralProperty::Pressure;
        let energy_order = match (pressure, order) {
            (true, Value) => Gradient,
            (true, _) => StateHessian,
            _ => order,
        };
        let d = self.evaluate(t, v, &[1.], energy_order)?;
        let mut out = NeutralPropertyDerivatives {
            value: if pressure {
                R * t * (rho - d.gradient[1])
            } else {
                d.value
            },
            ..Default::default()
        };
        if order == Value {
            return Ok(out);
        }
        let fv = d.gradient[1];
        let h = &d.hessian;
        let vr = -v * v;
        let vrr = 2. * v * v * v;
        out.gradient = if pressure {
            vec![R * (rho - fv - t * h[1]), R * t * (1. + h[4] / rho / rho)]
        } else {
            vec![d.gradient[0], fv * vr]
        };
        if order == Hessian {
            out.hessian = if pressure {
                let dt = &[1., 0., 0.][..];
                let dv = &[0., 1., 0.][..];
                let third = |a, b| self.residual_contraction(t, v, &[1.], &[dv, a, b]);
                let tt = -R * (2. * h[1] + t * third(dt, dt)?);
                let tr = R * (1. - h[4] * vr) - R * t * third(dt, dv)? * vr;
                let rr = -R * t * (third(dv, dv)? * vr * vr + h[4] * vrr);
                vec![tt, tr, tr, rr]
            } else {
                vec![h[0], h[1] * vr, h[1] * vr, h[4] * vr * vr + fv * vrr]
            };
        }
        Ok(out)
    }
}
