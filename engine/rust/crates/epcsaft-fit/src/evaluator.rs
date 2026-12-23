//! Trial-local model, measurement chart and exact observation actions.
use crate::{
    api::{
        EvaluatedChart, NativeFitRequest, NativeHydrationHold, NativeStabilityTransition,
        NativeTrialFailure, ObservationStatus as Status,
    },
    coordinates::{CalibrationLaws, CoordinateSet, ParameterFamily as Family, ParameterValues},
    fit_measurement::{
        InputColumn, InputReconciliation, MeasuredInputKind, MeasurementChart,
        MeasurementKind as Kind, MeasurementObservationMeta as Meta, MeasurementUncertainty,
    },
    hydration::{self, HoldEvaluation, HydrationHold},
    linear::{Matrix, cholesky, triangular_solve},
    lm,
    loss::Loss,
    observations::{
        self as obs, Observation, ObservationInputDirection as Direction, ObservationKind as K,
        PredictOptions, Prediction, PredictionGradient, ReferenceCache, ResidualForm,
    },
    residual::residual_slope,
    workers::{Execution, FitError, FitResult as Result, run_observation_groups},
};
use epcsaft_core::{Parameters, numerical_policy::SolverOptions};
use epcsaft_eq::declared::{
    DeclaredProblem, DriverLimits, FeedKind, Intensive, ReactionLaw, ReactionSpec, Work,
};
use epcsaft_props::{
    ActiveParameter, HelmholtzModel, ParameterFamily as NativeFamily, ThermochemistryRecord,
};
use std::{collections::BTreeSet, time::Instant};

pub(crate) fn invalid(reason: &'static str) -> FitError {
    FitError::Invalid(reason)
}
pub(crate) fn detail(reason: impl std::fmt::Debug) -> FitError {
    FitError::Defect(format!("{reason:?}"))
}

// The coordinate chart stores only numeric slots. Fixed species, topology and
// law metadata always come from the supplied native parameter record.
macro_rules! families {
    ($($name:ident => $field:ident),* $(,)?) => {
        fn family(f: Family) -> NativeFamily {
            match f { $(Family::$name => NativeFamily::$name,)* }
        }
        pub fn parameter_values(p: &Parameters) -> ParameterValues {
            ParameterValues {
                values: [$( (Family::$name, NativeFamily::$name.values(p).to_vec()), )*].into(),
                temperature_law_term_law: p.fixed.temperature_law_term_law.iter().map(|&v|v as usize).collect(),
                temperature_law_term_power:p.fixed.temperature_law_term_power.clone(),
                temperature_law_reference_k:p.fixed.temperature_law_reference_k.clone(),
            }
        }
        pub(crate) fn overlay(seed:&Parameters, values:&ParameterValues) -> Result<Parameters> {
            let mut p=seed.clone();
            for (&key, slots) in &values.values {
                if slots.len()!=family(key).values(seed).len() {return Err(invalid("parameter slot width"));}
                let dst:&mut [f64]=match key { $(Family::$name => p.$field.as_mut_slice(),)* };
                dst.copy_from_slice(slots);
            }
            epcsaft_props::rebind_property_binding(&mut p);
            Ok(p)
        }
    }
}
trait ScalarSlot {
    fn as_mut_slice(&mut self) -> &mut [f64];
}
impl ScalarSlot for f64 {
    fn as_mut_slice(&mut self) -> &mut [f64] {
        std::slice::from_mut(self)
    }
}
families! {
    SegmentCount => segment_count,
    SigmaConstant => sigma_constant,
    DispersionEnergyOverK => dispersion_energy_over_k,
    Kij => k_ij,
    Lij => l_ij,
    AssociationEnergyOverK => association_energy_over_k,
    AssociationVolume => association_volume,
    BornDiameter => charging_diameter_angstrom,
    DebyeHuckelDiameter => screening_diameter_angstrom,
    PackingDiameter => packing_diameter_angstrom,
    IonSuppressionCoefficient => ion_suppression_coefficient,
    BornCDielectric => charging_c_dielectric,
    IonicRegionRelativePermittivity => ionic_region_relative_permittivity,
    KijReciprocalTemperatureSlope => k_ij_reciprocal_temperature_slope,
    DielectricVolume => dielectric_volume_m3_per_mol,
    DielectricTemperature => dielectric_temperature_k,
    CationPairMixing => cation_pair_mixing,
    CationTripleMixing => cation_triple_mixing,
    TemperatureLawCoefficient => temperature_law_coefficient,
    PathwayWeight => pathway_weight,
    MsaDiameter => msa_diameter_angstrom,
    DipoleMoment => dipole_moment_dipole_unit,
    QuadrupoleMoment => quadrupole_moment_dipole_unit_angstrom,
    SigmaTermAmplitude => sigma_term_amplitude,
    PermittivityTermCoefficient => permittivity_term_coefficient,
    ContactDistance => contact_distance_angstrom,
    KijQQ => k_ij_qq,
    KijMuQ => k_ij_mu_q,
}

fn validate_reaction_targets(r: &NativeFitRequest) -> Result<()> {
    use crate::coordinates::ReactionCoefficient;
    use epcsaft_eq::declared::{SpeciesReference, reaction_rank};
    let mut tied = std::collections::BTreeMap::new();
    for row in &r.observations {
        for problem in [&row.problem, &row.final_problem, &row.pressure_reference]
            .into_iter()
            .flatten()
        {
            let a = problem.inputs();
            for reaction in &a.reactions {
                let name = &reaction.name;
                let reject = |reason: &str| FitError::Defect(format!("{name}: {reason}"));
                let targets = r
                    .coordinates
                    .coordinates
                    .iter()
                    .filter_map(|c| c.reaction.as_ref())
                    .filter(|t| t.multiplier(name) != 0.);
                let fitted = targets.clone().next().is_some();
                if !(fitted || row.kind == K::LogEquilibriumConstant && row.reaction == *name) {
                    continue;
                }
                if matches!(reaction.law, ReactionLaw::AffinityJPerMol(_)) {
                    return Err(reject("affinity target"));
                }
                if !a.standard_gibbs_j_per_mol.is_empty() {
                    return Err(reject("supplied standard Gibbs"));
                }
                if reaction_rank(&a.species, &a.reactions, &a.policy).map_err(detail)?
                    != a.reactions.len()
                {
                    return Err(reject("dependent reaction"));
                }
                if matches!(reaction.law, ReactionLaw::SpeciesThermochemistry)
                    || r.thermochemistry.as_ref().is_some_and(|t| {
                        reaction.stoichiometry.iter().enumerate().all(|(i, v)| {
                            *v == 0. || t.component_intervals.get(i).is_some_and(|b| !b.is_empty())
                        })
                    })
                {
                    return Err(reject("K fixed by thermochemistry"));
                }
                if !fitted {
                    continue;
                }
                for t in targets {
                    match &reaction.law {
                        ReactionLaw::EquilibriumConstant(_)
                            if !matches!(
                                t.coefficient,
                                ReactionCoefficient::A | ReactionCoefficient::LogShift
                            ) =>
                        {
                            return Err(reject("scalar K admits only A"));
                        }
                        ReactionLaw::Correlation(c)
                            if t.coefficient == ReactionCoefficient::EnthalpyShift
                                && !(c.temperature_min..=c.temperature_max)
                                    .contains(&t.pivot_temperature) =>
                        {
                            return Err(reject(
                                "enthalpy shift pivot outside correlation interval",
                            ));
                        }
                        _ => {}
                    }
                }
                let mut declaration = reaction.clone();
                if let ReactionLaw::Correlation(c) = &mut declaration.law {
                    c.temperature_min = 0.;
                    c.temperature_max = 0.;
                }
                let mut reference = a.source_reference.clone();
                if let Some(v) = &mut reference
                    && v.species_reference.is_empty()
                {
                    v.species_reference = (0..a.species.len())
                        .map(|i| {
                            if Some(i) == v.solvent_index {
                                SpeciesReference::PureLiquid
                            } else {
                                SpeciesReference::InfiniteDilution
                            }
                        })
                        .collect();
                }
                if let Some((old, base)) =
                    tied.insert(name, (declaration.clone(), reference.clone()))
                {
                    if old != declaration {
                        return Err(reject("tied declarations or starts disagree"));
                    }
                    if let (Some(x), Some(y)) = (&base, &reference)
                        && x.species_reference != y.species_reference
                    {
                        return Err(reject("tied species references disagree"));
                    }
                    if base != reference {
                        return Err(reject("tied source bases disagree"));
                    }
                }
            }
        }
    }
    Ok(())
}

pub(crate) fn apply_laws(
    r: &mut Observation,
    laws: &CalibrationLaws,
    meta: Option<&Meta>,
) -> Result<()> {
    let update = |reaction: &mut ReactionSpec| {
        if let Some(law) = laws.get(&reaction.name) {
            let coefficients = [law.a, law.b, law.c, law.d, law.e, law.f];
            if let ReactionLaw::Correlation(local) = &mut reaction.law {
                // A tied fit changes coefficients, never the row's validity interval.
                local.coefficients = coefficients;
                return;
            }
            reaction.law = ReactionLaw::Correlation(epcsaft_eq::declared::ReactionLogPolynomial {
                coefficients,
                reference_temperature: law.reference_temperature,
                temperature_min: law.temperature_min,
                temperature_max: law.temperature_max,
                standard_state_id: law.standard_state_id.clone(),
            });
        }
    };
    r.reactions.iter_mut().for_each(update);
    if let Some(v) = meta {
        r.temperature = v.temperature.unwrap_or(r.temperature);
        r.pressure = v.pressure.unwrap_or(r.pressure);
        r.molality = v.molality.unwrap_or(r.molality);
        if r.problem.is_none() {
            r.composition.clone_from(&v.composition);
        }
    }
    for (problem, refresh) in [
        (&mut r.problem, true),
        (&mut r.final_problem, false),
        (&mut r.pressure_reference, false),
    ] {
        if let Some(p) = problem {
            let mut inputs = p.inputs().clone();
            inputs.reactions.iter_mut().for_each(update);
            for solid in &mut inputs.solids {
                update(&mut solid.dissolution);
            }
            if refresh && let Some(v) = meta {
                if let Some(t) = v.temperature {
                    inputs.specification.temperature = Intensive::Fixed(t);
                }
                if let Some(x) = v.pressure {
                    inputs.specification.pressure = Intensive::Fixed(x);
                }
                if !v.composition.is_empty()
                    && p.feed_composition().is_some_and(|x| {
                        x.iter()
                            .map(|z| z * p.total_mol())
                            .ne(v.composition.iter().copied())
                    })
                {
                    inputs.feed.kind = FeedKind::Amounts;
                    inputs.feed.values.clone_from(&v.composition);
                }
            }
            if &inputs != p.inputs() {
                *p = DeclaredProblem::new(p.topology().clone(), inputs).map_err(detail)?;
            }
        }
    }
    if let Some(counter) = &mut r.countercurrent {
        for p in &mut counter.stages {
            let mut inputs = p.inputs().clone();
            inputs.reactions.iter_mut().for_each(update);
            for solid in &mut inputs.solids {
                update(&mut solid.dissolution);
            }
            if &inputs != p.inputs() {
                *p = DeclaredProblem::new(p.topology().clone(), inputs).map_err(detail)?;
            }
        }
    }
    for (_, term) in &mut r.log_terms {
        apply_laws(term, laws, meta)?;
    }
    Ok(())
}

fn metadata(
    rows: &[Observation],
    weights: &[f64],
    p: &Parameters,
    laws: &CalibrationLaws,
) -> Vec<Meta> {
    rows.iter()
        .enumerate()
        .map(|(i, r)| {
            let kind = match r.kind {
                K::Stability => Kind::Stability,
                K::SolvationGibbsEnergy
                | K::TransferGibbsEnergy
                | K::BulkRelativePermittivity
                | K::FeedEnthalpy
                | K::SystemEnthalpy
                | K::CountercurrentConcentration => Kind::Unsupported,
                K::OsmoticCoefficient => Kind::OsmoticCoefficient,
                K::LogEquilibriumConstant => Kind::LogEquilibriumConstant,
                k if obs::is_addition(k) => Kind::Addition,
                k if obs::is_pressure_closed(k) => Kind::PressureClosed,
                k if obs::is_electrolyte(k) => Kind::Electrolyte,
                k if obs::is_direct(k) => Kind::FixedDirect,
                _ if r.problem.is_some()
                    && r.pressure_reference.is_none()
                    && r.countercurrent.is_none() =>
                {
                    Kind::Equilibrium
                }
                _ => Kind::Unsupported,
            };
            let fixed = |x| {
                if let Intensive::Fixed(v) = x {
                    Some(v)
                } else {
                    None
                }
            };
            let (temperature, pressure, composition) = if let Some(problem) = &r.problem {
                let s = &problem.inputs().specification;
                (
                    fixed(s.temperature),
                    fixed(s.pressure),
                    problem
                        .feed_composition()
                        .unwrap_or_default()
                        .iter()
                        .map(|x| x * problem.total_mol())
                        .collect(),
                )
            } else {
                (Some(r.temperature), Some(r.pressure), r.composition.clone())
            };
            let state_key = if kind == Kind::LogEquilibriumConstant {
                format!("{} {:?} {:?}", r.reaction, r.reactions, r.problem)
            } else if kind == Kind::PressureClosed {
                format!("{:?}", r.branch)
            } else {
                rows[..i]
                    .iter()
                    .position(|a| obs::same_state(a, r))
                    .unwrap_or(i)
                    .to_string()
            };
            let source_temperature_bounds = laws
                .get(&r.reaction)
                .map(|l| (l.temperature_min, l.temperature_max))
                .or_else(|| {
                    r.reactions.iter().find_map(|s| match &s.law {
                        ReactionLaw::Correlation(c) if s.name == r.reaction => {
                            Some((c.temperature_min, c.temperature_max))
                        }
                        _ => None,
                    })
                });
            Meta {
                kind,
                difference: r.form == ResidualForm::Difference,
                weight: weights[i],
                state_key,
                temperature,
                pressure,
                molality: Some(r.molality),
                composition,
                charges: p.fixed.charge_number.clone(),
                source_temperature_bounds,
            }
        })
        .collect()
}

#[derive(Clone, Debug)]
pub struct PreparedRows {
    pub groups: Vec<Vec<usize>>,
}
impl PreparedRows {
    pub fn new(rows: &[Observation], membership: &[usize], selected: &[bool]) -> Result<Self> {
        if rows.len() != membership.len() || rows.len() != selected.len() {
            return Err(invalid("row selection width"));
        }
        let mut groups: Vec<Vec<usize>> = vec![];
        for (i, row) in rows.iter().enumerate().filter(|(i, _)| selected[*i]) {
            if obs::is_batchable(row.kind)
                && let Some(g) = groups.iter_mut().find(|g| {
                    membership[i] == membership[g[0]] && obs::same_state(&rows[g[0]], row)
                })
            {
                g.push(i);
            } else {
                groups.push(vec![i]);
            }
        }
        Ok(Self { groups })
    }
}

#[derive(Clone, Debug)]
pub struct ObservationEvaluation {
    pub point: Vec<f64>,
    pub chart: EvaluatedChart,
    pub rows: Vec<Observation>,
    pub centers: Vec<Prediction>,
    pub predictions: Vec<f64>,
    pub residuals: Vec<f64>,
    pub statuses: Vec<Status>,
    pub gradient: Matrix,
    pub optimizer_gradient: Matrix,
    pub residual_optimizer_gradient: Matrix,
    pub weighted: Vec<f64>,
    pub jacobian: Matrix,
    pub objective_gradient: Vec<f64>,
    pub robust_weights: Vec<f64>,
    pub loss_curvature: Vec<f64>,
    pub cost: f64,
    pub data_cost: f64,
    pub stability_cost: f64,
    pub prior_cost: f64,
    pub reconciliation: Option<InputReconciliation>,
    pub columns: bool,
}
#[derive(Clone)]
struct Prior {
    rows: lm::GaussianPrior,
    mean: Vec<f64>,
}
#[derive(Clone)]
pub struct ObservationEvaluator {
    seed: Parameters,
    thermal: Option<ThermochemistryRecord>,
    options: SolverOptions,
    coordinates: CoordinateSet,
    laws: CalibrationLaws,
    holds: Vec<NativeHydrationHold>,
    rows: Vec<Observation>,
    meta: Vec<Meta>,
    uncertainty: Option<MeasurementUncertainty>,
    prepared: PreparedRows,
    pub(crate) separate_objectives: bool,
    weights: Vec<f64>,
    priors: Vec<Prior>,
    pub row_loss: Vec<lm::RowLoss>,
    pub bounds: (Vec<f64>, Vec<f64>),
    pub scales: Vec<f64>,
    pub failures: Vec<NativeTrialFailure>,
    pub(crate) trial_statuses: Vec<Status>,
    pub transitions: Vec<NativeStabilityTransition>,
    pub accepted: Option<ObservationEvaluation>,
    pub residual_evaluations: usize,
    pub jacobian_evaluations: usize,
    pub work: Work,
    pub first_defect: Option<epcsaft_eq::nlp::DriverDefect>,
    pub deadline: Option<Instant>,
    pub workers: usize,
}
impl ObservationEvaluator {
    pub fn new(seed: &Parameters, r: &NativeFitRequest) -> Result<Self> {
        validate_reaction_targets(r)?;
        let seed = overlay(seed, &r.parameters)?;
        let n = r.observations.len();
        let count = r.coordinates.coordinates.len();
        for size in [
            r.weights.len(),
            r.multiplicities.len(),
            r.required_predictions.len(),
        ] {
            if size != 0 && size != n {
                return Err(invalid("observation array width"));
            }
        }
        let mut weights = if r.weights.is_empty() {
            vec![1.; n]
        } else {
            r.weights.clone()
        };
        if weights.iter().any(|w| !w.is_finite() || *w < 0.) {
            return Err(invalid("weight"));
        }
        for (i, &m) in r.multiplicities.iter().enumerate() {
            if m == 0 {
                weights[i] = 0.;
            }
        }
        let meta = if r.uncertainty.is_some() {
            metadata(&r.observations, &weights, &seed, &r.calibration_laws)
        } else {
            vec![]
        };
        let uncertainty = r.uncertainty.clone().filter(|u| {
            !u.output_sigma.is_empty()
                || !u.groups.is_empty()
                || u.covariance.is_some()
                || u.correlation.is_some()
        });
        let mut bounds = r.coordinates.optimizer_bounds();
        let mut scales: Vec<_> = r.coordinates.coordinates.iter().map(|c| c.scale).collect();
        let mut membership = vec![n; n];
        if let Some(u) = &uncertainty {
            let chart = MeasurementChart::new(count, &meta, u, r.minimax.is_some()).map_err(
                |e| match e {
                    crate::fit_measurement::MeasurementChartError::Numerical(e) => {
                        FitError::Kernel(e)
                    }
                    _ => detail(e),
                },
            )?;
            chart.bounds(&mut bounds.0, &mut bounds.1).map_err(detail)?;
            membership.copy_from_slice(chart.membership());
            scales.extend(chart.columns().iter().map(|c| c.sigma));
        }
        for row in &r.observations {
            if row.form == ResidualForm::LogRatio && row.observed <= 0. {
                return Err(invalid("observation positive LogRatio observation"));
            }
        }
        let selected = weights
            .iter()
            .map(|&w| r.minimax.is_some() || w > 0.)
            .collect::<Vec<_>>();
        let prepared = PreparedRows::new(&r.observations, &membership, &selected)?;
        let width = scales.len();
        let mut used = BTreeSet::new();
        let mut priors = vec![];
        for block in &r.priors {
            let k = block.coordinates.len();
            if k == 0 || block.mean.len() != k || block.coordinates.iter().any(|&j| j >= count) {
                return Err(invalid("prior requires a declared base coordinate"));
            }
            if block.coordinates.iter().any(|&j| !used.insert(j)) {
                return Err(invalid("prior coordinate listed twice"));
            }
            let cov = Matrix::new(k, k, block.covariance.clone())?;
            let factor = cholesky(&cov)
                .map_err(|_| invalid("prior covariance must be positive definite"))?;
            for c in &block.contrasts {
                let v = factor
                    .transpose()
                    .apply(c)?
                    .iter()
                    .map(|x| x * x)
                    .sum::<f64>();
                if !v.is_finite() || v <= 0. {
                    return Err(invalid("prior contrast variance"));
                }
            }
            let a = Matrix::from_fn(k, width, |i, j| {
                if block.coordinates[i] == j {
                    scales[j]
                } else {
                    0.
                }
            });
            let mean: Vec<_> = block
                .coordinates
                .iter()
                .enumerate()
                .map(|(i, &j)| block.mean[i] - r.coordinates.coordinates[j].origin)
                .collect();
            priors.push(Prior {
                rows: lm::GaussianPrior::new(&a, &mean, &cov)?,
                mean: triangular_solve(&factor, &mean, false)?,
            });
        }
        let row_loss = (0..n + width - count)
            .map(|i| lm::RowLoss {
                loss: if i >= n || r.observations[i].kind == K::Stability {
                    Loss::None
                } else {
                    r.controls.loss.into()
                },
                multiplicity: r.multiplicities.get(i).copied().unwrap_or(1) as f64,
            })
            .collect();
        Ok(Self {
            seed,
            thermal: r.thermochemistry.clone(),
            options: r
                .controls
                .solver_options
                .resolved(&Default::default())
                .map_err(detail)?,
            coordinates: r.coordinates.clone(),
            laws: r.calibration_laws.clone(),
            holds: r.holds.clone(),
            rows: r.observations.clone(),
            meta,
            uncertainty,
            prepared,
            separate_objectives: false,
            weights,
            priors,
            row_loss,
            bounds,
            scales,
            failures: vec![],
            trial_statuses: vec![Status::NotEvaluated; r.observations.len()],
            transitions: vec![],
            accepted: None,
            residual_evaluations: 0,
            jacobian_evaluations: 0,
            work: Work::default(),
            first_defect: None,
            deadline: r.evaluation_deadline,
            // A standalone point has no optimizer controls. Keep its work on
            // the caller so thread-local trace capture sees all observations.
            workers: match (r.controls.workers, r.controls.maximum_iterations) {
                (0, 0) => 1,
                (workers, _) => workers
                    .try_into()
                    .map_err(|_| invalid("negative worker count"))?,
            },
        })
    }
    pub(crate) fn priors(&self) -> Vec<lm::GaussianPrior> {
        self.priors.iter().map(|p| p.rows.clone()).collect()
    }
    pub(crate) fn measurement(&self) -> Result<Option<MeasurementChart<'_>>> {
        self.uncertainty
            .as_ref()
            .map(|u| {
                MeasurementChart::new(self.coordinates.coordinates.len(), &self.meta, u, false)
                    .map_err(detail)
            })
            .transpose()
    }
    fn model(&self, p: Parameters, active: Vec<ActiveParameter>) -> Result<HelmholtzModel> {
        HelmholtzModel::with_options(p, active, self.thermal.clone(), self.options.clone())
            .map_err(detail)
    }
    pub(crate) fn chart(&self, x: &[f64]) -> Result<EvaluatedChart> {
        self.chart_for_trial(x, None)
    }
    fn chart_for_trial(
        &self,
        x: &[f64],
        failure: Option<&mut NativeTrialFailure>,
    ) -> Result<EvaluatedChart> {
        let set = &self.coordinates;
        // Prediction-only requests still evaluate the seed and declared laws.
        if set.coordinates.is_empty()
            && set.dense.is_none()
            && self.holds.is_empty()
            && x.is_empty()
        {
            return Ok(EvaluatedChart {
                parameters: self.seed.clone(),
                reaction_laws: self.laws.clone(),
                ..Default::default()
            });
        }
        let mut parameters = overlay(
            &self.seed,
            &set.apply_parameters(&parameter_values(&self.seed), x)?,
        )?;
        let mut active: Vec<_> = set
            .active_parameters()
            .into_iter()
            .map(|a| ActiveParameter {
                family: family(a.family),
                indices: a.indices,
            })
            .collect();
        let n = active.len();
        let born: Vec<_> = active
            .iter()
            .filter(|a| a.family == NativeFamily::BornDiameter)
            .flat_map(|a| a.indices.iter().copied())
            .collect();
        let mut holds = vec![];
        for h in &self.holds {
            let r = &h.reference;
            if r.kind != K::SolvationGibbsEnergy
                || r.form != ResidualForm::Difference
                || r.species.len() != 1
            {
                return Err(invalid("hydration reference"));
            }
            let ion = r.species[0];
            let initial = *parameters
                .charging_diameter_angstrom
                .get(ion)
                .ok_or(invalid("hydration ion"))?;
            holds.push(HydrationHold {
                ion,
                ion_indices: r.ion_indices,
                target: r.observed,
                initial,
                lower: h.lower,
                upper: h.upper,
                energy_tolerance: h.energy_tolerance,
                diameter_tolerance: h.diameter_tolerance,
                maximum_iterations: h.maximum_iterations,
            });
            active.push(ActiveParameter {
                family: NativeFamily::BornDiameter,
                indices: vec![ion],
            });
        }
        let physical = set.physical(x)?;
        let reaction_laws = set.apply_reaction_laws(&self.laws, x)?;
        let chart = hydration::evaluate_coordinates(
            &physical[..n],
            &physical[n..],
            &set.jacobian()?,
            &born,
            &holds,
            |i, d, _| {
                let mut p = parameters.clone();
                p.charging_diameter_angstrom[holds[i].ion] = d;
                epcsaft_props::rebind_property_binding(&mut p);
                let model = self
                    .model(p, active.clone())
                    .map_err(|e| format!("{e:?}"))?;
                let row = &self.holds[i].reference;
                let pred = obs::predict_with(
                    &model,
                    row,
                    PredictOptions {
                        deadline: self.deadline,
                        ..Default::default()
                    },
                    None,
                    None,
                );
                let g = obs::differentiate_with(&model, row, &pred, &reaction_laws);
                if g.status != Status::Available || g.value.len() != active.len() {
                    return Err(g.message);
                }
                Ok(HoldEvaluation {
                    value: pred.value.ok_or(pred.message)?,
                    derivative: g.value[n + i],
                    independent_derivative: g.value[..n].to_vec(),
                })
            },
        )
        .map_err(|error| {
            if let (Some(failure), hydration::HoldError::Refused { cause, ion, .. }) =
                (failure, &error)
            {
                use epcsaft_core::convergence::{Convergence, NumericalRank, Stop};
                use hydration::HoldFailure;
                let (message, stop, residual, iterations, rank) = match cause {
                    // Neither endpoint is a root iterate. Preserve the bounding
                    // errors in HoldFailure, without inventing an iterate residual.
                    HoldFailure::OutsideBracket { .. } => (
                        "hydration root outside bracket",
                        Stop::LeftDomain,
                        f64::NAN,
                        0,
                        None,
                    ),
                    HoldFailure::Singular {
                        energy_error,
                        cutoff,
                        iteration,
                        ..
                    } => (
                        "singular hydration derivative",
                        Stop::Singular,
                        energy_error.abs(),
                        *iteration,
                        Some((0, *cutoff)),
                    ),
                    HoldFailure::Exhausted(h) => (
                        "hydration hold exhausted",
                        Stop::BudgetExhausted,
                        h.energy_error.abs(),
                        h.iterations,
                        Some((1, h.rank_cutoff)),
                    ),
                    _ => return detail(error),
                };
                failure.message = format!("{message}: {error:?}");
                failure.convergence = Some(Convergence {
                    stop,
                    residual,
                    iterations,
                    evaluations: iterations + 2,
                    cause: format!("hydration ion {ion}: {message}"),
                    rank: rank.map(|(rank, threshold)| {
                        NumericalRank {
                            basis: "hydration energy derivative with respect to Born diameter"
                                .into(),
                            dimension: 1,
                            rank,
                            threshold,
                            ..Default::default()
                        }
                        .into()
                    }),
                    ..Default::default()
                });
                failure.first_numerical_failure = failure.convergence.clone();
            }
            detail(error)
        })?;
        for (h, s) in holds.iter().zip(&chart.holds) {
            parameters.charging_diameter_angstrom[h.ion] = s.diameter;
        }
        if !holds.is_empty() {
            epcsaft_props::rebind_property_binding(&mut parameters);
        }
        Ok(EvaluatedChart {
            parameters,
            active,
            physical: chart.physical,
            map: chart.map.values().to_vec(),
            holds: chart.holds,
            reaction_laws,
        })
    }
    pub fn evaluate(&mut self, x: &[f64], columns: bool) -> Result<&ObservationEvaluation> {
        self.evaluate_with(x, columns, &|| false)
    }
    pub fn evaluate_with(
        &mut self,
        x: &[f64],
        columns: bool,
        poll: &dyn Fn() -> bool,
    ) -> Result<&ObservationEvaluation> {
        if let Some(d) = &self.first_defect {
            return Err(detail(d));
        }
        if poll() {
            return Err(FitError::Interrupted);
        }
        if self
            .accepted
            .as_ref()
            .is_some_and(|v| v.point == x && (!columns || v.columns))
        {
            return Ok(self.accepted.as_ref().unwrap());
        }
        // Cache hits require no new work. Reject an expired trial before
        // reserving a trial number or charging an evaluation.
        let expired = self.deadline.is_some_and(|end| Instant::now() >= end);
        if !expired && columns {
            self.jacobian_evaluations += 1;
        } else if !expired {
            self.residual_evaluations += 1;
        }
        let trial = self.jacobian_evaluations + self.residual_evaluations;
        let mut failure = NativeTrialFailure {
            trial,
            observation: self.rows.len(),
            optimizer: x.to_vec(),
            jacobian: columns,
            status: Status::InadmissibleTrial,
            ..Default::default()
        };
        let mut work = Work::default();
        let mut defect = None;
        let evaluated = if expired {
            self.trial_statuses.fill(Status::NotEvaluated);
            failure.status = Status::NotEvaluated;
            failure.message = "fit evaluation time limit reached".into();
            Err(invalid("fit evaluation time limit reached"))
        } else {
            self.trial(x, columns, poll, &mut failure, &mut work, &mut defect)
        };
        if self.first_defect.is_none() {
            self.first_defect = defect;
        }
        self.work.attempts += work.attempts;
        self.work.iterations += work.iterations;
        self.work.evaluations += work.evaluations;
        self.work.hessian_calls += work.hessian_calls;
        let next = match evaluated {
            Ok(v) => v,
            Err(FitError::Interrupted) => return Err(FitError::Interrupted),
            Err(e) => {
                if failure.message.is_empty() {
                    failure.message = format!("{e:?}");
                }
                if failure.first_numerical_failure.is_none()
                    && matches!(failure.status, Status::Nonfinite | Status::NotEvaluated)
                {
                    failure.first_numerical_failure = Some(epcsaft_core::convergence::refusal(
                        format!("fit evaluation: {}", failure.message),
                        Default::default(),
                    ));
                }
                self.failures.push(failure);
                return Err(e);
            }
        };
        if let Some(prev) = &self.accepted {
            for (i, _) in self
                .rows
                .iter()
                .enumerate()
                .filter(|(_, r)| r.kind == K::Stability)
            {
                let t = crate::fit::stability_transition(
                    i,
                    &prev.point,
                    &prev.centers[i],
                    x,
                    &next.centers[i],
                );
                if !t.kind.is_empty() {
                    self.transitions.push(t);
                }
            }
        }
        Ok(self.accepted.insert(next))
    }
    fn trial(
        &mut self,
        x: &[f64],
        columns: bool,
        poll: &dyn Fn() -> bool,
        failure: &mut NativeTrialFailure,
        work: &mut Work,
        defect: &mut Option<epcsaft_eq::nlp::DriverDefect>,
    ) -> Result<ObservationEvaluation> {
        let n = self.rows.len();
        let count = self.coordinates.coordinates.len();
        let width = self.scales.len();
        if x.len() != width
            || x.iter()
                .enumerate()
                .any(|(j, v)| !v.is_finite() || !(self.bounds.0[j]..=self.bounds.1[j]).contains(v))
        {
            return Err(invalid("outside optimizer box"));
        }
        self.trial_statuses.fill(Status::NotEvaluated);
        let chart = self.chart_for_trial(&x[..count], Some(failure))?;
        let model = if let Some(model) = self
            .accepted
            .as_ref()
            .filter(|a| a.point == x)
            .and_then(|a| a.centers.iter().find_map(|p| p.model.as_ref()))
        {
            model.clone()
        } else {
            self.model(chart.parameters.clone(), chart.active.clone())?
        };
        let measure = self.measurement()?;
        let meta = measure
            .as_ref()
            .map(|m| m.apply(x))
            .transpose()
            .map_err(detail)?;
        let mut rows = self.rows.clone();
        for (i, row) in rows.iter_mut().enumerate() {
            apply_laws(row, &chart.reaction_laws, meta.as_ref().map(|v| &v[i]))?;
        }
        let raw = chart.physical.len();
        let map = Matrix::new(raw, count, chart.map.clone())?;
        let chain = |g: &[f64], out: &mut [f64]| {
            for j in 0..count {
                out[j] = (0..raw).map(|k| map[(k, j)] * g[k]).sum();
            }
        };
        let run = Execution {
            workers: self.workers,
            deadline: self.deadline,
            interrupt: poll,
        };
        let groups = &self.prepared.groups;
        let batch = run_observation_groups(
            groups.len(),
            run,
            failure.trial,
            columns,
            |_| ReferenceCache::new(&model),
            |cache, task| {
                let ids = &groups[task.index];
                let first = ids[0];
                let row = &rows[first];
                let members = ids.iter().map(|&i| &rows[i]).collect::<Vec<_>>();
                let mut limits = row
                    .problem
                    .as_ref()
                    .map(|p| DriverLimits::new(&p.inputs().limits))
                    .unwrap_or_default();
                if let Some(end) = self.deadline {
                    limits.deadline = Some(limits.deadline.map_or(end, |d| d.min(end)));
                }
                let previous = self.accepted.as_ref().map(|a| &a.centers[first]);
                let options = |previous| PredictOptions {
                    deadline: self.deadline,
                    calibration_laws: Some(&chart.reaction_laws),
                    admission: &members,
                    previous,
                    same_parameters: previous.is_some()
                        && self
                            .accepted
                            .as_ref()
                            .is_some_and(|a| a.chart.parameters == chart.parameters),
                    recover_bubble: true,
                    ..Default::default()
                };
                // Promote a value-only trial to columns at its exact solved state.
                let center = if let Some(at) = self.accepted.as_ref().filter(|a| a.point == x) {
                    at.centers[first].clone()
                } else {
                    let mut value = obs::predict_with(
                        &model,
                        row,
                        options(previous),
                        Some(cache),
                        Some(&mut limits),
                    );
                    // A continuation inherits the numerical history of its seed.
                    if let Some(seed) = previous.filter(|p| p.solved.is_some()) {
                        value.first_numerical_failure = seed
                            .first_numerical_failure
                            .clone()
                            .or(value.first_numerical_failure);
                    }
                    if value.status != Status::Available
                        && previous.is_some_and(|p| p.solved.is_some())
                        && !matches!(row.kind, K::SaturationCappedAdditionEnthalpy | K::Stability)
                        && !limits.exhausted()
                    {
                        let mut retry = obs::predict_with(
                            &model,
                            row,
                            options(None),
                            Some(cache),
                            Some(&mut limits),
                        );
                        retry.first_numerical_failure = value
                            .first_numerical_failure
                            .or(retry.first_numerical_failure);
                        value = retry;
                    }
                    value
                };
                let mut values = Vec::with_capacity(members.len());
                values.push(center);
                for member in &members[1..] {
                    let p = if obs::is_direct(member.kind) {
                        obs::predict_with(
                            &model,
                            member,
                            PredictOptions {
                                deadline: self.deadline,
                                calibration_laws: Some(&chart.reaction_laws),
                                admission: &members,
                                ..Default::default()
                            },
                            Some(cache),
                            Some(&mut limits),
                        )
                    } else {
                        let mut p = values[0].clone();
                        obs::project_prediction_with(&model, member, &mut p, &chart.reaction_laws);
                        p
                    };
                    values.push(p);
                }
                let mut inputs = vec![];
                let mut indices = vec![];
                if let Some(m) = &measure {
                    for (j, c) in m
                        .columns()
                        .iter()
                        .enumerate()
                        .filter(|(_, c)| c.group == m.membership()[first])
                    {
                        inputs.push(direction(c));
                        indices.push(count + j);
                    }
                }
                let center = &values[0];
                let actions = if columns && center.status == Status::Available {
                    obs::differentiate_group_with(
                        &model,
                        &members,
                        center,
                        Some(&self.coordinates),
                        &inputs,
                        Some(&chain),
                        Some(cache),
                        &chart.reaction_laws,
                    )
                } else {
                    vec![PredictionGradient::default(); ids.len()]
                };
                Ok((
                    values,
                    actions,
                    indices,
                    limits.budget_spent(),
                    limits.first_defect,
                ))
            },
        )?;
        let mut centers = vec![Prediction::default(); n];
        let mut unavailable = vec![];
        let mut gradient = Matrix::zeros(n, raw);
        let mut dy = Matrix::zeros(n, width);
        for (_, _, _, w, error) in &batch.values {
            if defect.is_none() {
                defect.clone_from(error);
            }
            work.attempts += w.attempts;
            work.iterations += w.iterations;
            work.evaluations += w.evaluations;
            work.hessian_calls += w.hessian_calls;
        }
        if let Some(error) = defect {
            return Err(detail(error));
        }
        if batch.values.len() != groups.len() {
            return Err(invalid("evaluation deadline"));
        }
        for (ids, (values, actions, indices, _, _)) in groups.iter().zip(batch.values) {
            if actions.len() != ids.len() {
                return Err(invalid("action count"));
            }
            for ((&i, mut p), g) in ids.iter().zip(values).zip(actions) {
                if p.status != Status::Available || columns && g.status != Status::Available {
                    let action = p.status == Status::Available;
                    let status = if action { g.status } else { p.status };
                    let message = if action { g.message } else { p.message.clone() };
                    let evidence = NativeTrialFailure {
                        observation: i,
                        central_value: p.value,
                        status,
                        message,
                        first_numerical_failure: centers[..i]
                            .iter()
                            .find_map(|c| c.first_numerical_failure.clone())
                            .or_else(|| p.first_numerical_failure.clone())
                            .or(g.first_numerical_failure),
                        convergence: g
                            .refusal_convergence
                            .or_else(|| p.refusal_convergence.clone()),
                        parameter_actions: g.parameter_actions,
                        virial_columns: g.virial_columns,
                        ..failure.clone()
                    };
                    // A Pareto anchor needs only its own group. Preserve evidence
                    // for unavailable cross-group rows without rejecting that anchor.
                    if self.separate_objectives {
                        p.status = status;
                        p.message.clone_from(&evidence.message);
                        unavailable.push(evidence);
                        p.residual = None;
                        centers[i] = p;
                        continue;
                    }
                    self.trial_statuses = centers.iter().map(|v| v.status).collect();
                    *failure = evidence;
                    return Err(invalid(failure.status.as_str()));
                }
                if columns {
                    if g.value.len() != raw + indices.len() {
                        return Err(invalid("physical action width"));
                    }
                    for k in 0..raw {
                        gradient[(i, k)] = g.value[k];
                    }
                    for j in 0..count {
                        dy[(i, j)] = (0..raw).map(|k| map[(k, j)] * g.value[k]).sum();
                    }
                    for (&j, &v) in indices.iter().zip(&g.value[raw..]) {
                        dy[(i, j)] = v;
                    }
                    if !g.raw_minimum.is_empty() {
                        if g.raw_minimum.len() < raw {
                            return Err(invalid("stability action width"));
                        }
                        p.stability_raw_gradient = vec![0.; width];
                        chain(&g.raw_minimum, &mut p.stability_raw_gradient);
                    }
                    p.first_numerical_failure =
                        p.first_numerical_failure.or(g.first_numerical_failure);
                }
                centers[i] = p;
            }
        }
        let predictions = centers
            .iter()
            .map(|p| p.value.unwrap_or(f64::NAN))
            .collect::<Vec<_>>();
        let residuals = centers
            .iter()
            .map(|p| p.residual.unwrap_or(f64::NAN))
            .collect::<Vec<_>>();
        let statuses = centers.iter().map(|p| p.status).collect();
        let mut dr = dy.clone();
        let m = self.row_loss.len();
        let mut weighted = vec![0.; m];
        let mut jac = Matrix::zeros(m, width);
        let mut reconciliation = None;
        if let Some(measure) = measure {
            let differences = rows
                .iter()
                .enumerate()
                .map(|(i, r)| predictions[i] - r.observed)
                .collect::<Vec<_>>();
            let rec = measure
                .reconcile(x, &differences, columns.then_some(&dy))
                .map_err(|e| {
                    if e == crate::fit_measurement::MeasurementChartError::NonFiniteWhitenedCost {
                        failure.status = Status::Nonfinite;
                        failure.message = "whitened cost not finite".into();
                        failure.first_numerical_failure =
                            Some(epcsaft_core::convergence::Convergence {
                                stop: epcsaft_core::convergence::Stop::Nonfinite,
                                residual: f64::NAN,
                                cause: failure.message.clone(),
                                ..Default::default()
                            });
                    }
                    detail(e)
                })?;
            weighted.clone_from(&rec.residuals);
            if let Some(j) = &rec.jacobian {
                jac = j.clone();
            }
            reconciliation = Some(rec);
        }
        self.failures.extend(unavailable);
        let mut nonfinite = |i: usize, message: &'static str| {
            failure.observation = i;
            failure.status = Status::Nonfinite;
            failure.message = message.into();
            failure.central_value = centers.get(i).and_then(|p| p.value);
            failure.first_numerical_failure = centers
                .iter()
                .take(i + 1)
                .find_map(|p| p.first_numerical_failure.clone())
                .or_else(|| {
                    Some(epcsaft_core::convergence::Convergence {
                        stop: epcsaft_core::convergence::Stop::Nonfinite,
                        cause: message.into(),
                        ..Default::default()
                    })
                });
            invalid(message)
        };
        for (i, r) in rows.iter().enumerate() {
            if self.weights[i] == 0.
                || self.separate_objectives && centers[i].status != Status::Available
            {
                continue;
            }
            let slope = residual_slope(r.form, r.kind == K::LogLinear, predictions[i], r.scale)
                .map_err(|status| {
                    if status == Status::Nonfinite {
                        nonfinite(i, "optimizer Jacobian not finite")
                    } else {
                        detail(status)
                    }
                })?;
            let weight = self.weights[i].sqrt();
            for j in 0..width {
                dr[(i, j)] *= slope;
            }
            if reconciliation.is_none() || r.kind == K::Stability {
                weighted[i] = weight * residuals[i];
                for j in 0..width {
                    jac[(i, j)] = dr[(i, j)] * weight;
                }
            }
        }
        if let Some(rec) = &mut reconciliation {
            // Input actions enter reconciliation per physical unit. Publish them
            // in the same standardized chart as the optimizer point.
            for i in 0..n {
                for j in count..width {
                    dy[(i, j)] *= self.scales[j];
                }
            }
            dr = jac.clone();
            rec.jacobian = columns.then(|| jac.clone());
        }
        let mut data_cost = 0.;
        let mut input_cost = 0.;
        let mut stability_cost = 0.;
        let mut prior_cost = 0.;
        let mut robust_weights = vec![0.; n];
        let mut loss_curvature = vec![];
        let mut score = vec![];
        for (i, (l, &v)) in self.row_loss.iter().zip(&weighted).enumerate() {
            // Check the unhalved objective as it is accumulated, retaining
            // the first overflowing row instead of a generic kernel failure.
            let squared = v * v;
            if !v.is_finite() {
                return Err(nonfinite(i, "weighted residual not finite"));
            }
            if !squared.is_finite() {
                return Err(nonfinite(i, "accumulated weighted cost not finite"));
            }
            if (0..width).any(|j| !jac[(i, j)].is_finite()) {
                return Err(nonfinite(i, "optimizer Jacobian not finite"));
            }
            let rho = l.loss.evaluate(squared)?;
            let cost = 0.5 * l.multiplicity * rho.value;
            if i >= n {
                input_cost += cost;
            } else if rows[i].kind == K::Stability {
                stability_cost += cost;
            } else {
                data_cost += cost;
            }
            if !((data_cost + stability_cost + input_cost) * 2.).is_finite() {
                return Err(nonfinite(i, "accumulated weighted cost not finite"));
            }
            if i < n && self.weights[i] > 0. {
                robust_weights[i] = rho.first;
            }
            loss_curvature.push(l.multiplicity * rho.curvature);
            score.push(l.multiplicity * rho.first * v);
        }
        let mut all = jac.values().to_vec();
        for prior in &self.priors {
            let a = prior.rows.jacobian();
            all.extend_from_slice(a.values());
            for (v, b) in a.apply(x)?.into_iter().zip(&prior.mean) {
                let value = v - b;
                prior_cost += 0.5 * value * value;
                weighted.push(value);
                score.push(value);
                loss_curvature.push(1.);
            }
        }
        let jacobian = Matrix::new(weighted.len(), width, all)?;
        let objective_gradient = if columns {
            jacobian.transpose().apply(&score)?
        } else {
            vec![]
        };
        let cost = data_cost + stability_cost + input_cost + prior_cost;
        crate::finite(&[cost])?;
        Ok(ObservationEvaluation {
            point: x.to_vec(),
            chart,
            rows,
            centers,
            predictions,
            residuals,
            statuses,
            gradient,
            optimizer_gradient: dy,
            residual_optimizer_gradient: dr,
            weighted,
            jacobian,
            objective_gradient,
            robust_weights,
            loss_curvature,
            cost,
            data_cost,
            stability_cost,
            prior_cost,
            reconciliation,
            columns,
        })
    }
}
fn direction(c: &InputColumn) -> Direction {
    Direction {
        temperature: f64::from(c.kind == MeasuredInputKind::Temperature),
        pressure: f64::from(c.kind == MeasuredInputKind::Pressure),
        molality: f64::from(c.kind == MeasuredInputKind::Molality),
        feed: c.feed_direction.clone(),
        ..Default::default()
    }
}
