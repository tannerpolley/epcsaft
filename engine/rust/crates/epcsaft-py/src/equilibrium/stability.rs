use super::*;
#[pyclass(module = "epcsaft._core")]
pub(crate) struct PreparedSuppliedTrials(pub(crate) st::PreparedSuppliedTrials, f64);
#[pymethods]
impl PreparedSuppliedTrials {
    fn __deepcopy__(&self, _memo: &Any<'_>) -> Self {
        Self(self.0.clone(), self.1)
    }
    #[getter]
    fn temperature(&self) -> f64 {
        self.1
    }
    fn __len__(&self) -> usize {
        self.0.len()
    }
    #[getter]
    fn work(&self) -> BTreeMap<&'static str, usize> {
        BTreeMap::from([("trial_invocations", self.0.len())])
    }
}
#[pyfunction]
fn prepare_supplied_trials(
    py: Python<'_>,
    model: &HelmholtzModel,
    temperature: f64,
    trials: Vec<Any<'_>>,
) -> PyResult<PreparedSuppliedTrials> {
    let trials = trials
        .iter()
        .map(|v| phase(v, model.inner.parameters().component_count()))
        .collect::<PyResult<Vec<_>>>()?;
    Ok(PreparedSuppliedTrials(
        run(py, "prepare_supplied_trials", || {
            st::prepare_supplied_trials(&model.inner, temperature, &trials)
        })?,
        temperature,
    ))
}
impl View for q::PhaseSpec {
    fn view(&self, py: Python<'_>) -> Output {
        let a = class(py, "AmountSpec")?;
        let amount = match self.amount {
            q::AmountKind::Saturated => unreachable!("validated fluid"),
            q::AmountKind::Free => a.call_method0("free")?,
            q::AmountKind::Pinned(x) => a.call_method1("pinned", (x,))?,
        };
        let phase = class(py, "PhaseSpec")?.call0()?;
        phase.setattr("name", &self.name)?;
        phase.setattr("kind", self.kind.view(py)?)?;
        phase.setattr("support", &self.support)?;
        phase.setattr("support_declared", true)?;
        phase.setattr("amount", amount)?;
        phase.setattr("composition_guess", &self.composition_guess)?;
        phase.setattr("packing_guess", self.packing_guess)?;
        Ok(phase.unbind())
    }
}
impl View for BTreeMap<String, f64> {
    fn view(&self, py: Python<'_>) -> Output {
        self.into_py_any(py)
    }
}
record!(
    StabilityPhaseComparison,
    q::StabilityPhaseComparison,
    [
        phase,
        added_species,
        missing_species,
        composition_max_distance,
        volume_log_distance
    ]
);
#[derive(Clone)]
enum TrialView {
    Report(ReportOwner, usize),
    Global(Arc<st::GlobalStabilityReport>, usize),
    Detached(Arc<q::StabilityTrial>),
}
impl View for q::StabilityTrial {
    fn view(&self, py: Python<'_>) -> Output {
        StabilityTrial(TrialView::Detached(Arc::new(self.clone()))).into_py_any(py)
    }
}
impl std::ops::Deref for TrialView {
    type Target = q::StabilityTrial;
    fn deref(&self) -> &Self::Target {
        match self {
            Self::Report(report, index) => &report.trials[*index],
            Self::Global(g, index) => &g.additional_witnesses[*index],
            Self::Detached(trial) => trial,
        }
    }
}
record!(StabilityTrial,TrialView,[phase,present_phase_comparisons,diagnostic_cause,seed,message,raw_coordinates,raw_residuals,composition,split_coordinates,basis,row_transformation,quantities,split_checks,donor,resolved_descent]
    #[getter]
    fn evidence(&self) -> &str {
        evidence(&self.0)
    }
    #[getter]
    fn optimizer(&self, py: Python<'_>) -> Output {
        let optimizer = match &self.0 {
            TrialView::Report(r, i) => r.optimizer(*i),
            TrialView::Global(g, i) => g.additional_witness_optimizer(*i),
            TrialView::Detached(_) => None,
        };
        if let Some(result) = optimizer {
            return result.view(py);
        }
        let t = &self.0;
        let q = &t.quantities;
        let success = q.get("optimizer_success") == Some(&1.);
        let count = |tangent: &str| q.get(tangent).copied().unwrap_or_default() as usize;
        let iterations = count("tangent_plane_iterations");
        let evaluations = count("tangent_plane_evaluations");
        let hessian_calls = count("tangent_plane_hessian_calls");
        let convergence = cv::Convergence {
            criterion: Some(policy::EQUILIBRIUM_ROW_RESIDUAL),
            residual: q.get("reconstructed_stationarity_residual").copied().unwrap_or(f64::INFINITY),
            iterations, evaluations,
            stop: if success { cv::Stop::Converged } else { cv::Stop::Stalled },
            cause: t.message.clone(),
            ..Default::default()
        };
        output!(py, StabilityOptimizer, success=success, convergence=convergence.view(py)?, iterations=iterations, evaluations=evaluations, hessian_calls=hessian_calls, message=&t.message)
    }
);
fn evidence(t: &q::StabilityTrial) -> &str {
    match t.disposition {
        q::TrialDisposition::ReturnedToParent => "returned_to_parent",
        q::TrialDisposition::Distinct => &t.evidence,
    }
}
fn report_work(report: &st::StabilityReport) -> BTreeMap<&'static str, usize> {
    let mut work = BTreeMap::from([("trial_invocations", report.trial_invocations)]);
    if report.parent_declarations != 0 {
        work.extend([
            ("parent_declarations", report.parent_declarations),
            ("driver_invocations", report.parent_declarations),
            ("iterations", report.parent_work.iterations),
            ("evaluations", report.parent_work.evaluations),
            ("hessian_calls", report.parent_work.hessian_calls),
        ]);
    }
    for (index, t) in report.trials.iter().enumerate() {
        for (field, key) in [
            ("tangent_plane_iterations", "trial_tangent_plane_iterations"),
            (
                "tangent_plane_evaluations",
                "trial_tangent_plane_evaluations",
            ),
            (
                "tangent_plane_hessian_calls",
                "trial_tangent_plane_hessian_evaluations",
            ),
        ] {
            if let Some(n) = t.quantities.get(field) {
                *work.entry(key).or_default() += *n as usize;
            }
        }
        if let Some(r) = report.optimizer(index) {
            *work.entry("iterations").or_default() += r.work_consumed.iterations;
            *work.entry("evaluations").or_default() += r.work_consumed.evaluations;
            *work.entry("hessian_calls").or_default() += r.work_consumed.hessian_calls;
            *work.entry("trial_driver_invocations").or_default() += 1;
            *work.entry("driver_invocations").or_default() += 1;
        }
        if t.quantities.contains_key("tangent_plane_iterations") {
            *work.entry("trial_tangent_plane_invocations").or_default() += 1;
        }
    }
    work
}
#[pyclass(module = "epcsaft._core")]
pub(crate) struct StabilityReport(ReportOwner);
#[derive(Clone)]
enum ReportOwner {
    Global(Arc<st::GlobalStabilityReport>),
    Report(Arc<st::StabilityReport>),
    Measure(Arc<st::StabilityMeasure>),
}
impl std::ops::Deref for ReportOwner {
    type Target = st::StabilityReport;
    fn deref(&self) -> &Self::Target {
        match self {
            Self::Report(r) => r,
            Self::Measure(m) => &m.report,
            Self::Global(g) => &g.full,
        }
    }
}
impl From<st::StabilityReport> for StabilityReport {
    fn from(r: st::StabilityReport) -> Self {
        Self(ReportOwner::Report(Arc::new(r)))
    }
}
pub(crate) fn report_view(py: Python<'_>, v: Arc<st::StabilityReport>) -> Output {
    StabilityReport(ReportOwner::Report(v)).into_py_any(py)
}

impl StabilityReport {
    fn trial(&self, index: usize) -> StabilityTrial {
        StabilityTrial(TrialView::Report(self.0.clone(), index))
    }
}
#[pymethods]
impl StabilityReport {
    #[getter]
    fn completed(&self) -> bool {
        self.0.completed
    }
    #[getter]
    fn no_descent_in_trial_set(&self) -> bool {
        self.0.no_descent_in_trial_set
    }
    #[getter]
    fn message(&self) -> &str {
        &self.0.message
    }
    #[getter]
    fn trials(&self, py: Python<'_>) -> Output {
        (0..self.0.trials.len())
            .map(|i| self.trial(i))
            .collect::<Vec<_>>()
            .into_py_any(py)
    }
    #[getter]
    fn standard_over_rt(&self) -> Vec<f64> {
        self.0.standard_over_rt.clone()
    }
    #[getter]
    fn plane_over_rt(&self) -> Vec<f64> {
        self.0.plane_over_rt.clone()
    }
    #[getter]
    fn present_phases(&self, py: Python<'_>) -> Output {
        self.0.present_phases.view(py)
    }
    #[getter]
    fn candidate_coordinates(&self) -> Vec<f64> {
        self.0.candidate_coordinates.clone()
    }
    #[getter]
    fn parent_coordinates(&self) -> Vec<f64> {
        self.0.parent_coordinates.clone()
    }
    #[getter]
    fn projection_failure(&self) -> Option<String> {
        self.0.projection_failure.clone()
    }
    #[getter]
    fn plane_uncertainty_over_rt(&self) -> Vec<f64> {
        self.0.plane_uncertainty_over_rt.clone()
    }
    #[getter]
    fn prevented_precipitation(&self) -> Vec<usize> {
        self.0.prevented_precipitation.clone()
    }
    #[getter]
    fn solid_tests(&self, py: Python<'_>) -> PyResult<Vec<Object>> {
        let Some(solids) = &self.0.solid_candidate else {
            return Ok(vec![]);
        };
        solids
            .rows
            .iter()
            .enumerate()
            .map(|(i, row)| {
                let tied = solids
                    .ties
                    .iter()
                    .find(|t| t.solid == i)
                    .map_or(&[][..], |t| &t.tied_with);
                output!(
                    py,
                    SolidTest,
                    ordinal = i,
                    status = format!("{:?}", solids.status[i]),
                    amount_mol = row.amount_mol,
                    saturation_index = self.0.saturation_indices[i],
                    margin = solids.margins[i],
                    tied_with = tied
                )
            })
            .collect()
    }
    #[getter]
    fn descent(&self) -> &'static str {
        match self.0.descent() {
            q::StabilityDescent::ResolvedDescent => "resolved_descent",
            q::StabilityDescent::NoWitness => "no_witness",
            q::StabilityDescent::Undecided => "undecided",
        }
    }
    #[getter]
    fn witnesses(&self, py: Python<'_>) -> PyResult<Vec<Object>> {
        self.0
            .trials
            .iter()
            .enumerate()
            .filter(|(_, t)| t.resolved_descent)
            .map(|(i, _)| self.trial(i).into_py_any(py))
            .collect()
    }
    #[getter]
    fn supplied_minima(&self, py: Python<'_>) -> PyResult<Vec<Object>> {
        self.0
            .supplied_minima()
            .into_iter()
            .map(|t| {
                let i = self
                    .0
                    .trials
                    .iter()
                    .position(|trial| std::ptr::eq(t, trial))
                    .expect("minimum from this report");
                self.trial(i).into_py_any(py)
            })
            .collect()
    }
    #[getter]
    fn undecided(&self) -> Vec<usize> {
        self.0.undecided()
    }
    #[getter]
    fn work(&self) -> BTreeMap<&'static str, usize> {
        report_work(&self.0)
    }
    #[getter]
    fn unresolved_reasons(&self) -> BTreeMap<String, usize> {
        self.0.unresolved_reasons()
    }
    #[pyo3(signature=(multiplicities=Vec::new()))]
    fn evidence_counts(&self, multiplicities: Vec<usize>) -> PyResult<BTreeMap<String, usize>> {
        if !multiplicities.is_empty() && multiplicities.len() != self.0.trials.len() {
            return Err(ParameterError::new_err("trial multiplicity count"));
        }
        let mut counts = BTreeMap::new();
        for (i, t) in self.0.trials.iter().enumerate() {
            *counts.entry(evidence(t).to_owned()).or_default() +=
                multiplicities.get(i).copied().unwrap_or(1)
        }
        Ok(counts)
    }
}
pub(crate) fn read(o: Option<&Any<'_>>, n: usize) -> PyResult<st::StabilityOptions> {
    let Some(o) = o else {
        return Ok(Default::default());
    };
    let trials = get!(o, trials, Option<Vec<Any>>)
        .map(|ts| ts.iter().map(|t| phase(t, n)).collect::<PyResult<_>>())
        .transpose()?;
    let mode = if get!(o, evaluate_supplied_trials, bool) {
        st::StabilitySearchMode::Supplied
    } else {
        st::StabilitySearchMode::Full
    };
    Ok(st::StabilityOptions {
        mode,
        trials,
        trial_budget: get!(o, trial_budget),
        declaration_budget: get!(o, declaration_budget),
        standard_uncertainty_over_rt: get!(o, standard_uncertainty_over_rt),
        grid: None,
    })
}
#[pyfunction(signature=(compiled,central,options=None))]
fn stability_test(
    py: Python<'_>,
    compiled: &CompiledSystem,
    central: &EquilibriumResult,
    options: Option<&Any<'_>>,
) -> PyResult<StabilityReport> {
    solve::check(compiled, central)?;
    let c = &compiled.0;
    let o = read(options, c.inputs().species.len())?;
    let prepared = options
        .map(|v| -> PyResult<_> {
            Ok(v.getattr("prepared_trials")?
                .extract::<Option<PyRef<PreparedSuppliedTrials>>>()?)
        })
        .transpose()?
        .flatten()
        .map(|v| v.0.clone());
    run(py, "stability_test", || {
        if let Some(bank) = prepared {
            st::supplied_trial_measure(c, &central.0, &bank, &o.standard_uncertainty_over_rt)
                .map(|v| v.0)
        } else {
            st::stability_test(
                &mut PounceBackend,
                c,
                &central.0,
                &o,
                &mut DriverLimits::default(),
            )
        }
    })
    .map(StabilityReport::from)
}
/// Run Full followed by a finite budget of pole-deflated restarts.
#[pyfunction(signature=(compiled, central, options=None, *, restarts, iterations, evaluations))]
fn stability_test_global(
    py: Python<'_>,
    compiled: &CompiledSystem,
    central: &EquilibriumResult,
    options: Option<&Any<'_>>,
    restarts: usize,
    iterations: usize,
    evaluations: usize,
) -> Output {
    solve::check(compiled, central)?;
    if let Some(o) = options
        && (!o.getattr("prepared_trials")?.is_none()
            || o.getattr("mode")?.getattr("name")?.extract::<String>()? != "Full")
    {
        return Err(ParameterError::new_err(
            "global search requires Full starts",
        ));
    }
    let c = &compiled.0;
    let limits = st::GlobalStabilityOptions {
        full: read(options, c.inputs().species.len())?,
        restarts,
        iterations,
        evaluations,
    };
    let r = run(py, "stability_test_global", || {
        st::stability_test_global(
            &mut PounceBackend,
            c,
            &central.0,
            &limits,
            &mut DriverLimits::default(),
        )
    })?;
    let r = Arc::new(r);
    let additional_witnesses = (0..r.additional_witnesses.len())
        .map(|i| StabilityTrial(TrialView::Global(r.clone(), i)))
        .collect::<Vec<_>>();
    output!(
        py,
        GlobalStabilityReport,
        full = StabilityReport(ReportOwner::Global(r.clone())),
        additional_witnesses = additional_witnesses.into_py_any(py)?,
        restarts = r.restarts,
        iterations = r.iterations,
        evaluations = r.evaluations,
        unresolved = r.unresolved,
        exhausted = r.exhausted
    )
}

#[pyfunction(signature=(model, temperature, pressure, composition, density, *, boxes, candidates=Vec::new()))]
#[allow(clippy::too_many_arguments)]
fn stability_test_certified(
    py: Python<'_>,
    model: &HelmholtzModel,
    temperature: f64,
    pressure: f64,
    composition: Vec<f64>,
    density: f64,
    boxes: usize,
    candidates: Vec<Vec<f64>>,
) -> Output {
    use st::CertifiedOutcome::*;
    let parent = st::CertifiedParent::exact(temperature, pressure, &composition, density);
    let outcome = run(py, "stability_test_certified", || {
        Ok(st::stability_test_certified(
            &model.inner,
            &parent,
            &st::CertifiedOptions {
                boxes,
                candidates: &candidates,
            },
        ))
    })?;
    match outcome {
        CertifiedStable {
            lower_bound,
            delta,
            boxes,
        } => output!(
            py,
            CertifiedOutcome,
            verdict = "certified_stable",
            lower_bound = lower_bound,
            delta = delta,
            boxes = boxes
        ),
        CertifiedUnstable { rho, distance } => output!(
            py,
            CertifiedOutcome,
            verdict = "certified_unstable",
            rho = rho,
            distance = output!(
                py,
                StabilityInterval,
                lower = distance.lower(),
                upper = distance.upper()
            )?
        ),
        NumericalWitness {
            rho,
            distance,
            enclosure,
            remaining_boxes,
            lower_bound,
        } => output!(
            py,
            CertifiedOutcome,
            verdict = "numerical_witness",
            rho = rho,
            distance = distance,
            enclosure = output!(
                py,
                StabilityInterval,
                lower = enclosure.lower(),
                upper = enclosure.upper()
            )?,
            remaining_boxes = remaining_boxes,
            lower_bound = lower_bound
        ),
        Undecided {
            remaining_boxes,
            lower_bound,
        } => output!(
            py,
            CertifiedOutcome,
            verdict = "undecided",
            remaining_boxes = remaining_boxes,
            lower_bound = lower_bound
        ),
        InvalidInput => output!(py, CertifiedOutcome, verdict = "invalid_input"),
        Unsupported(reason) => output!(
            py,
            CertifiedOutcome,
            verdict = "unsupported",
            reason = format!("{reason:?}")
        ),
    }
}

#[pyfunction(signature=(compiled,result,options=None))]
fn stability_measure(
    py: Python<'_>,
    compiled: &CompiledSystem,
    result: &EquilibriumResult,
    options: Option<&Any<'_>>,
) -> Output {
    solve::check(compiled, result)?;
    let c = &compiled.0;
    let o = read(options, c.inputs().species.len())?;
    let t = st::ObservationTrials {
        trials: o.trials,
        trial_budget: o.trial_budget,
        standard_uncertainty_over_rt: o.standard_uncertainty_over_rt,
    };
    let v = run(py, "stability_measure", || {
        st::stability_measure(
            &mut PounceBackend,
            c,
            &result.0,
            &t,
            &mut DriverLimits::default(),
        )
    })?;
    measure_view(py, Arc::new(v))
}
pub(crate) fn measure_view(py: Python<'_>, v: Arc<st::StabilityMeasure>) -> Output {
    output!(
        py,
        StabilityMeasure,
        report = StabilityReport(ReportOwner::Measure(v.clone())),
        raw_minimum = v.raw_minimum,
        value = v.value,
        uncertainty = v.uncertainty,
        minimizing_trial = v.minimizing_trial,
        minima = &v.minima,
        cause = &v.cause,
        event = &v.event,
        available = v.available
    )
}
#[pyfunction]
fn cooling_onset(
    py: Python<'_>,
    compiled: &CompiledSystem,
) -> PyResult<(Object, Vec<StabilityReport>)> {
    let (r, reports) = run(py, "cooling_onset", || {
        st::cooling_onset(&mut PounceBackend, &compiled.0)
    })?;
    Ok((
        solve::wrap(py, r, None)?,
        reports.into_iter().map(StabilityReport::from).collect(),
    ))
}
#[pyfunction(signature=(compiled,parent,phases,denominator,ceiling=2048,refine=false,trial_budget=None))]
fn stability_grid(
    py: Python<'_>,
    compiled: &CompiledSystem,
    parent: &EquilibriumResult,
    phases: Vec<Any<'_>>,
    denominator: u64,
    ceiling: u64,
    refine: bool,
    trial_budget: Option<usize>,
) -> Output {
    solve::check(compiled, parent)?;
    let c = &compiled.0;
    let trials = phases
        .iter()
        .map(|v| phase(v, c.inputs().species.len()))
        .collect::<PyResult<Vec<_>>>()?;
    let o = st::StabilityOptions {
        trials: Some(trials),
        grid: Some(st::GridOptions {
            denominator,
            ceiling,
            refine,
        }),
        trial_budget,
        ..Default::default()
    };
    let start = std::time::Instant::now();
    let mut r = run(py, "stability_grid", || {
        st::stability_test(
            &mut PounceBackend,
            c,
            &parent.0,
            &o,
            &mut DriverLimits::default(),
        )
    })?;
    let coverage = r
        .grid_rows
        .iter()
        .zip(phases)
        .map(|(row, p)| {
            output!(
                py,
                StabilityGridCoverage,
                phase = p,
                nodes = &row.indices,
                planned = row.indices.len(),
                visited = row.indices.iter().filter(|&&i| i < r.trials.len()).count(),
                admitted = row.coverage.as_ref().map(|v| v.admitted),
                worst_gap = row.coverage.as_ref().map(|v| v.gap),
                uninformative = row.coverage.is_none()
            )
        })
        .collect::<PyResult<Vec<_>>>()?;
    let mut refined = st::StabilityReport::default();
    if let Some(i) = r
        .refinements
        .iter()
        .map(|v| v.1)
        .min()
        .filter(|&i| i <= r.trials.len())
    {
        refined = r.split_refinements(i);
    }
    output!(
        py,
        StabilityGridResult,
        raw_attempts = r.trials.len(),
        ceiling = ceiling,
        coverage = coverage,
        raw = StabilityReport::from(r),
        refined = StabilityReport::from(refined),
        elapsed_seconds = start.elapsed().as_secs_f64()
    )
}
fn declaration(
    py: Python<'_>,
    problem: &Any<'_>,
    result: &driver::EquilibriumResult,
    solved: bool,
) -> Output {
    let decl = class(py, "_snapshot")?.call1((problem,))?;
    // Inner solves usually have fixed T,P and no targets. Preserve the
    // original target basis on the corrected cell, including molar requests.
    let c = &result.compiled;
    let spec = &c.problem().map_or(c.inputs(), |p| p.inputs()).specification;
    for (key, value) in [
        ("temperature", spec.temperature),
        ("pressure", spec.pressure),
    ] {
        let v = decl.getattr(key)?;
        v.setattr("free", value.is_free())?;
        v.setattr("value", value.seed())?;
    }
    for (kind, extensive, molar) in target_fields() {
        decl.setattr(extensive, py.None())?;
        decl.setattr(molar, py.None())?;
        for (_, target) in spec.targets.iter().filter(|(k, _)| *k == kind) {
            match target {
                q::TargetValue::Molar(x) => decl.setattr(molar, *x)?,
                q::TargetValue::Extensive(x) => decl.setattr(extensive, *x)?,
            }
        }
    }
    let mut phases = c.phases().to_vec();
    if matches!(spec.pair(), Some(q::FlashPair::Px | q::FlashPair::Tx)) {
        for p in &mut phases {
            if matches!(p.name.as_str(), "L1" | "V1") {
                p.name.truncate(1);
            }
        }
    }
    if solved
        && result.success
        && let Some(at) = &result.state
    {
        for (p, f) in phases.iter_mut().zip(&at.phases) {
            p.composition_guess = p.support.iter().map(|&i| f.composition[i]).collect();
            p.packing_guess = Some(f.eta);
        }
    }
    decl.setattr("phases", phases.view(py)?)?;
    decl.setattr("discovery", py.None())?;
    decl.setattr("topology_declared", true)?;
    if result.compiled.inputs().reactions.is_empty() && !problem.getattr("reactions")?.is_empty()? {
        decl.setattr("reactions", PyList::empty(py))?;
        decl.setattr("neutral_reference", py.None())?;
        decl.setattr(
            "standard_gibbs_j_per_mol",
            result.compiled.standard_gibbs().to_vec(),
        )?;
    }
    Ok(decl.unbind())
}
pub fn discover(py: Python<'_>, m: &Model, p: &Any<'_>, o: &Any<'_>) -> Output {
    let model = m
        .kind
        .helmholtz()
        .ok_or_else(|| ParameterError::new_err("discovery requires Helmholtz model"))?;
    extensions(p)?;
    if let Some(trials) = get!(o, trials, Option<Vec<Any>>) {
        for trial in trials {
            if compartment(&trial)? != Default::default() {
                return Err(ParameterError::new_err(
                    "discovery trials cannot declare compartments",
                ));
            }
        }
    }
    let a = inputs(m, p)?;
    let records = solid_calorics(p)?;
    let quality = get!(o, phase_fraction, Option<f64>);
    let checked = get!(o, require_decided, bool);
    let mut opt = read(Some(o), m.species.len())?;
    if !o.getattr("prepared_trials")?.is_none() || opt.mode == st::StabilitySearchMode::Supplied {
        return Err(ParameterError::new_err("invalid discovery trial schedule"));
    }
    opt.mode = match o
        .getattr("mode")?
        .getattr("name")?
        .extract::<String>()?
        .as_str()
    {
        "Full" => st::StabilitySearchMode::Full,
        "Fast" if checked => st::StabilitySearchMode::FastTested,
        "Fast" => st::StabilitySearchMode::Fast,
        "FastTested" => st::StabilitySearchMode::FastTested,
        _ => return Err(ParameterError::new_err("invalid discovery mode")),
    };
    if checked && opt.mode == st::StabilitySearchMode::FastTested {
        if a.specification.pair() != Some(q::FlashPair::Tp)
            || quality.is_some()
            || !a.reactions.is_empty()
            || !a.solids.is_empty()
            || opt.trials.is_some()
        {
            return Err(ParameterError::new_err(
                "fast flash requires nonreacting TP fluids and default trials",
            ));
        }
        o.setattr("mode", member(py, "DiscoveryMode", "FastTested")?)?;
    }
    let v = run(py, "discover_phases", || {
        let work = &mut DriverLimits::default();
        if let Some(beta) = quality {
            st::discover_quality(&mut PounceBackend, model, &a, beta, &opt, work)
        } else {
            st::discover_with_solid_calorics(&mut PounceBackend, model, &a, &records, &opt, work)
        }
    })?;
    let completed = v.completed();
    let mut candidate = v
        .candidate
        .or_else(|| v.declarations.last().cloned())
        .ok_or_else(|| EosError::new_err(v.message.clone()))?;
    let decided_at_candidate = |r: &st::StabilityReport| {
        r.completed
            && r.descent() == q::StabilityDescent::NoWitness
            && r.undecided().is_empty()
            && r.projection_failure.is_none()
            && r.parent_coordinates == candidate.coordinates()
    };
    // After liquid disappearance the Full endpoint check is partitioned
    // between the vanished support and the remaining families. Both must
    // close on the same surviving vapor before it can be published.
    let full_round = v.final_round.or_else(|| {
        let &(_, first) = v.vanished_rounds.last()?;
        (completed
            && opt.mode == st::StabilitySearchMode::Full
            && first < v.rounds.len()
            && v.rounds[first..].iter().all(decided_at_candidate))
        .then(|| v.rounds.len() - 1)
    });
    let decided = full_round
        .and_then(|i| v.rounds.get(i))
        .is_some_and(decided_at_candidate);
    let accepted = candidate.success && completed && (!checked || decided);
    // The TP controller exits early on descent or exhaustion. Preserve the
    // attempted FastTested endpoint even when it could not admit the state.
    let final_round = full_round.or_else(|| {
        let i = v.rounds.len().checked_sub(1)?;
        (opt.mode == st::StabilitySearchMode::FastTested
            && (i > 0 || candidate.compiled.phases().len() > 1)
            && v.rounds[i].parent_coordinates == candidate.coordinates())
        .then_some(i)
    });
    let decl = declaration(py, p, &candidate, true)?;
    let candidate_view = solve::wrap(
        py,
        candidate.clone(),
        candidate.success.then(|| decl.clone_ref(py)),
    )?;
    let declarations = v
        .declarations
        .iter()
        .map(|r| solve::wrap(py, r.clone(), Some(declaration(py, p, r, false)?)))
        .collect::<PyResult<Vec<_>>>()?;
    let mut work = BTreeMap::from([
        ("declaration_invocations", v.declaration_invocations),
        ("driver_invocations", v.declaration_invocations),
    ]);
    for r in &v.declarations {
        *work.entry("iterations").or_default() += r.work_consumed.iterations;
        *work.entry("evaluations").or_default() += r.work_consumed.evaluations;
        *work.entry("hessian_calls").or_default() += r.work_consumed.hessian_calls;
    }
    for report in &v.rounds {
        for (key, count) in report_work(report) {
            *work.entry(key).or_default() += count;
        }
    }
    work.insert("trial_invocations", v.trial_invocations);
    use st::DiscoveryTermination::*;
    let termination = match v.termination {
        _ if completed && !accepted => "undecided",
        AdmittedSplit if candidate.compiled.phases().len() > 2 => "admitted_multiphase",
        AdmittedSplit => "admitted_two_phase",
        NoAdmittedSplit => "no_admitted_split",
        Constrained => "constrained",
        Incomplete if v.descent_after_split => "descent_after_split",
        Incomplete => "incomplete",
    };
    let rounds = v
        .rounds
        .into_iter()
        .map(|r| StabilityReport::from(r).into_py_any(py))
        .collect::<PyResult<Vec<_>>>()?;
    for (failed, round) in v.vanished_rounds {
        declarations[failed]
            .bind(py)
            .setattr("_vanished_phase_stability", &rounds[round])?;
    }
    let mut previous = None::<&driver::EquilibriumResult>;
    let mut changes = vec![];
    for (i, r) in v.declarations.iter().enumerate().filter(|(_, r)| r.success) {
        if previous.is_some_and(|last| {
            last.active_solids != r.active_solids
                || last
                    .compiled
                    .phases()
                    .iter()
                    .map(|p| (p.kind, &p.support, p.amount))
                    .ne(r
                        .compiled
                        .phases()
                        .iter()
                        .map(|p| (p.kind, &p.support, p.amount)))
        }) {
            changes.push(i);
        }
        previous = Some(r);
    }
    let message = if completed && !accepted {
        "Full endpoint search did not establish decided no-witness evidence".to_owned()
    } else {
        v.message
    };
    let record = output!(
        py,
        DiscoveryRecord,
        completed = completed,
        message = &message,
        failures = v.failures,
        outer_points = v.outer_points,
        final_round = final_round,
        face_changes = changes,
        mode = o.getattr("mode")?,
        termination = termination,
        unsearched = v.unsearched,
        declaration = accepted.then_some(&decl),
        candidate = candidate_view,
        rounds = rounds,
        declarations = declarations,
        declaration_roles = v.declaration_roles,
        declaration_attempt_coordinates = v.declaration_attempt_coordinates,
        work = work
    )?;
    if !accepted {
        candidate.state = None;
        candidate.active_solids.clear();
        candidate.solid_candidate = None;
        candidate.optimizer_outcome = None;
        candidate.success = false;
        candidate.converged = false;
        candidate.converged_to_floor = false;
        candidate.requested_tolerance_met = false;
        candidate.failure = Some(q::DeclaredError::RefusedOperation {
            operation: q::RefusedOperation::SearchCandidateAdmission,
            detail: message,
        });
    }
    EquilibriumResult(candidate, accepted.then_some(decl), Some(record), None).into_py_any(py)
}
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    classes!(
        m,
        PreparedSuppliedTrials,
        StabilityPhaseComparison,
        StabilityTrial,
        StabilityReport
    );
    functions!(
        m,
        prepare_supplied_trials,
        stability_test,
        stability_test_global,
        stability_test_certified,
        stability_measure,
        stability_grid,
        cooling_onset
    );
    Ok(())
}
