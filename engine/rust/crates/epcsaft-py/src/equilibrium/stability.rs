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
        BTreeMap::from([("trials", self.0.len())])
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
record!(StabilityTrial,q::StabilityTrial,[phase,present_phase_comparisons,diagnostic_cause,seed,evidence,message,raw_coordinates,raw_residuals,composition,split_coordinates,basis,row_transformation,quantities,split_checks,donor,resolved_descent]
 #[getter]fn optimizer(&self)->Option<String>{self.0.optimizer.as_ref().map(|o|format!("{:?}",o.status))}
);
#[pyclass(module = "epcsaft._core")]
pub(crate) struct StabilityReport(ReportOwner);
enum ReportOwner {
    Report(Arc<st::StabilityReport>),
    Measure(Arc<st::StabilityMeasure>),
}
impl std::ops::Deref for ReportOwner {
    type Target = st::StabilityReport;
    fn deref(&self) -> &Self::Target {
        match self {
            Self::Report(r) => r,
            Self::Measure(m) => &m.report,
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
        self.0.trials.view(py)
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
    fn descent(&self) -> &'static str {
        match self.0.descent() {
            q::StabilityDescent::ResolvedDescent => "resolved_descent",
            q::StabilityDescent::NoWitness => "no_witness",
            q::StabilityDescent::Undecided => "undecided",
        }
    }
    #[getter]
    fn witnesses(&self, py: Python<'_>) -> PyResult<Vec<Object>> {
        self.0.witnesses().map(|t| t.view(py)).collect()
    }
    #[getter]
    fn supplied_minima(&self, py: Python<'_>) -> PyResult<Vec<Object>> {
        self.0
            .supplied_minima()
            .into_iter()
            .map(|t| t.view(py))
            .collect()
    }
    #[getter]
    fn undecided(&self) -> Vec<usize> {
        self.0.undecided()
    }
    #[getter]
    fn work(&self) -> BTreeMap<&'static str, usize> {
        BTreeMap::from([("trials", self.0.trial_invocations)])
    }
    #[getter]
    fn unresolved_reasons(&self) -> BTreeMap<String, usize> {
        let mut counts = BTreeMap::new();
        for i in self.undecided() {
            *counts
                .entry(self.0.trials[i].diagnostic_cause.clone())
                .or_default() += 1
        }
        counts
    }
    #[pyo3(signature=(multiplicities=Vec::new()))]
    fn evidence_counts(&self, multiplicities: Vec<usize>) -> PyResult<BTreeMap<String, usize>> {
        if !multiplicities.is_empty() && multiplicities.len() != self.0.trials.len() {
            return Err(ParameterError::new_err("trial multiplicity count"));
        }
        let mut counts = BTreeMap::new();
        for (i, t) in self.0.trials.iter().enumerate() {
            *counts.entry(t.evidence.clone()).or_default() +=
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
        refined.trials = r.trials.split_off(i);
        refined.completed = r.completed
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
pub fn discover(py: Python<'_>, m: &Model, p: &Any<'_>, o: &Any<'_>) -> Output {
    let model = m
        .kind
        .helmholtz()
        .ok_or_else(|| ParameterError::new_err("discovery requires Helmholtz model"))?;
    let a = inputs(m, p)?;
    let opt = read(Some(o), m.species.len())?;
    let v = run(py, "discover_phases", || {
        st::discover_phases(
            &mut PounceBackend,
            model,
            &a,
            &opt,
            &mut DriverLimits::default(),
        )
    })?;
    let completed = v.completed();
    let mut candidate = v
        .candidate
        .or_else(|| v.declarations.last().cloned())
        .ok_or_else(|| EosError::new_err(v.message.clone()))?;
    let declaration = py.import("copy")?.call_method1("copy", (p,))?;
    declaration.setattr("phases", candidate.compiled.phases().view(py)?)?;
    declaration.setattr("discovery", py.None())?;
    declaration.setattr("topology_declared", true)?;
    let record = output!(
        py,
        DiscoveryRecord,
        mode = o.getattr("mode")?,
        termination = format!("{:?}", v.termination),
        unsearched = v.failures,
        declaration = &declaration,
        candidate = candidate.view(py)?,
        rounds = v
            .rounds
            .into_iter()
            .map(StabilityReport::from)
            .collect::<Vec<_>>(),
        declarations = v.declarations.view(py)?,
        declaration_roles = v.declaration_roles,
        declaration_attempt_coordinates = v
            .declarations
            .iter()
            .map(|r| r.coordinates().to_vec())
            .collect::<Vec<_>>(),
        work = BTreeMap::from([
            ("trials", v.trial_invocations),
            ("declarations", v.declaration_invocations)
        ])
    )?;
    candidate.success &= completed;
    EquilibriumResult(candidate, Some(declaration.unbind()), Some(record), None).into_py_any(py)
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
        stability_measure,
        stability_grid,
        cooling_onset
    );
    Ok(())
}
