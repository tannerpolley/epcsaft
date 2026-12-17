use super::*;
use driver::TopologyEvent as Event;
use eq::math::{FullPivLU, LuControls, Matrix};
record!(Row,layout::Row,[kind,phase,index]
 #[getter]fn eqid(&self)->&'static str{self.0.kind.name()}
 fn __repr__(slf:&Bound<'_,Self>)->PyResult<String>{describe(slf.as_any(),"Row",&["kind","phase","index"])}
);
record!(
    PointEvaluation,
    rows::PointEvaluation,
    [values, objective, floor]
);
#[pyclass(module = "epcsaft._core")]
pub struct CompiledSystem(pub compile::CompiledSystem, Object, Object);
pub fn lu(m: &Matrix) -> LuControls {
    LuControls {
        pivot_tolerance: f64::EPSILON * m.rows().max(m.cols()) as f64,
        residual_tolerance: policy::COMPOSITION_SUM_TOLERANCE.value,
    }
}
pub fn matrix(c: &compile::CompiledSystem, a: &rows::PhasePoint) -> PyResult<Matrix> {
    Matrix::new(
        c.layout().rows().len(),
        a.point.len(),
        rows::jacobian_at(c, a, false).map_err(error)?,
    )
    .map_err(|e| EosError::new_err(format!("{e:?}")))
}
fn rank(c: &compile::CompiledSystem, point: &[f64]) -> PyResult<usize> {
    let a = rows::prepare_point(c, point, Default::default()).map_err(error)?;
    let j = matrix(c, &a)?;
    FullPivLU::factor(&j, lu(&j))
        .map(|f| f.rank())
        .map_err(|e| EosError::new_err(format!("{e:?}")))
}
#[pymethods]
impl CompiledSystem {
    fn _phase_names(&self) -> Vec<String> {
        self.0.phases().iter().map(|p| p.name.clone()).collect()
    }
    #[getter]
    fn rows(&self, py: Python<'_>) -> Output {
        self.0.layout().rows().view(py)
    }
    #[getter]
    fn flash_pair(&self) -> bool {
        self.0.phases().len() == 2 && self.pinned_count() == 0 && self.free_intensive_count() == 0
    }
    #[getter]
    fn pinned_count(&self) -> usize {
        self.0
            .phases()
            .iter()
            .filter(|p| matches!(p.amount, q::AmountKind::Pinned(_)))
            .count()
    }
    #[getter]
    fn free_intensive_count(&self) -> usize {
        let s = &self.0.inputs().specification;
        usize::from(s.temperature.is_free()) + usize::from(s.pressure.is_free())
    }
    #[getter]
    fn rank(&self) -> usize {
        self.0.rank()
    }
    #[getter]
    fn charge_row_count(&self) -> usize {
        self.0.charge_row().iter().flatten().count()
    }
    #[getter]
    fn primal_size(&self) -> usize {
        self.0.layout().primal_size()
    }
    #[getter]
    fn generic_nullity(&self) -> PyResult<usize> {
        Ok(self
            .0
            .layout()
            .unknown_count()
            .saturating_sub(self.jacobian_rank()?))
    }
    #[getter]
    fn feed_total(&self) -> f64 {
        self.0.feed_total()
    }
    #[getter]
    fn feed_composition(&self) -> Vec<f64> {
        self.0.feed_composition().to_vec()
    }
    #[getter]
    fn has_ions(&self) -> bool {
        self.0.inputs().species.iter().any(|s| s.charge != 0)
    }
    #[getter]
    fn has_reaction(&self) -> bool {
        !self.0.inputs().reactions.is_empty()
    }
    #[getter]
    fn conserves_total_moles(&self) -> bool {
        self.0.conserves_total_moles()
    }
    #[getter]
    fn jacobian_rank(&self) -> PyResult<usize> {
        rank(&self.0, &self.generic_point()?)
    }
    #[getter]
    fn removed_species(&self) -> Vec<usize> {
        self.0.removed_species().to_vec()
    }
    #[getter]
    fn rank_records(&self, py: Python<'_>) -> Output {
        let a = rows::prepare_point(&self.0, &self.generic_point()?, Default::default())
            .map_err(error)?;
        ranks(&a).view(py)
    }
    #[getter]
    fn last_rank(&self, py: Python<'_>) -> Output {
        let v = self.rank_records(py)?;
        if v.bind(py).is_empty()? {
            Ok(py.None())
        } else {
            Ok(v.bind(py).get_item(-1)?.unbind())
        }
    }
    fn solve(&self, py: Python<'_>) -> Output {
        self.solve_inner(py, "solve_compiled")
    }
    fn solve_saturation(&self, py: Python<'_>) -> Output {
        self.solve_inner(py, "solve_saturation")
    }
    fn at_temperature(&self, py: Python<'_>, temperature: f64) -> PyResult<Self> {
        let p = py.import("copy")?.call_method1("copy", (&self.1,))?;
        p.setattr(
            "temperature",
            class(py, "FreeValue")?.call_method1("fixed", (temperature,))?,
        )?;
        Ok(Self(
            self.0.at_temperature(temperature).map_err(error)?,
            p.unbind(),
            self.2.clone_ref(py),
        ))
    }
    fn generic_point(&self) -> PyResult<Vec<f64>> {
        self.0.generic_point().map_err(error)
    }
    fn coordinate_labels(&self) -> Vec<String> {
        self.0.coordinate_labels()
    }
    fn evaluate(&self, py: Python<'_>, point: Vec<f64>) -> Output {
        run(py, "evaluate", || rows::evaluate(&self.0, &point))?.view(py)
    }
    fn jacobian(&self, py: Python<'_>, point: Vec<f64>) -> PyResult<Vec<f64>> {
        run(py, "jacobian", || {
            rows::jacobian_at(
                &self.0,
                &rows::prepare_point(&self.0, &point, Default::default())?,
                false,
            )
        })
    }
    fn jacobian_difference(
        &self,
        py: Python<'_>,
        point: Vec<f64>,
        relative_step: f64,
        tau: f64,
        kappa: f64,
    ) -> Output {
        run(py, "jacobian_difference", || {
            self.0
                .jacobian_difference(&point, relative_step, tau, kappa)
        })?
        .view(py)
    }
    fn lever_jacobian(&self, py: Python<'_>, point: Vec<f64>) -> PyResult<Vec<f64>> {
        run(py, "equilibrium_lever_jacobian", || {
            rows::lever_jacobian(&self.0, &point)
        })
    }
    fn objective_gradient(&self, py: Python<'_>, point: Vec<f64>) -> PyResult<Vec<f64>> {
        run(py, "objective_gradient", || {
            rows::objective_gradient_at(
                &self.0,
                &rows::prepare_point(&self.0, &point, Default::default())?,
            )
        })
    }
    #[pyo3(signature=(point,constraint_multipliers=Vec::new()))]
    fn hessian(
        &self,
        py: Python<'_>,
        point: Vec<f64>,
        constraint_multipliers: Vec<f64>,
    ) -> PyResult<Vec<f64>> {
        run(py, "hessian", || {
            rows::hessian_at(
                &self.0,
                &rows::prepare_point(&self.0, &point, Default::default())?,
                &constraint_multipliers,
            )
        })
    }
    #[pyo3(signature=(coordinates,temperature,pressure,amounts,composition,densities,packing,prescribed_errors=Vec::new()))]
    fn numerical_estimates(
        &self,
        py: Python<'_>,
        coordinates: Vec<f64>,
        temperature: f64,
        pressure: f64,
        amounts: Vec<f64>,
        composition: Vec<f64>,
        densities: Vec<f64>,
        packing: Vec<f64>,
        prescribed_errors: Vec<f64>,
    ) -> Output {
        let c = &self.0;
        let n = c.phases().len();
        if coordinates.len() != c.layout().unknown_count()
            || amounts.len()
                != if c.inputs().prescribed_liquid_composition.is_some() {
                    0
                } else {
                    n
                }
            || composition.len() != n * c.inputs().species.len()
            || (!c.inputs().model.is_ideal_solution()
                && (densities.len() != n || packing.len() != n))
        {
            return Err(ParameterError::new_err(format!(
                "numerical estimate snapshot shape: coordinates {} of {}, amounts {}, composition {} of phases x components {} x {}, densities {}, packing {}",
                coordinates.len(),
                c.layout().unknown_count(),
                amounts.len(),
                composition.len(),
                n,
                c.inputs().species.len(),
                densities.len(),
                packing.len()
            )));
        }
        records::estimates(
            py,
            &sens::QualifiedState::new(c, &coordinates),
            temperature,
            pressure,
            &amounts,
            &composition,
            &densities,
            &packing,
            &prescribed_errors,
        )
    }
}
impl CompiledSystem {
    fn solve_inner(&self, py: Python<'_>, name: &'static str) -> Output {
        let r = run(py, name, || solve(&self.0, None, None))?;
        let result = wrap(py, r, Some(self.1.clone_ref(py)))?;
        report_phases(py, self.2.bind(py), result)
    }
}
pub fn solve(
    c: &compile::CompiledSystem,
    start: Option<&driver::EquilibriumResult>,
    limit: Option<usize>,
) -> Native<driver::EquilibriumResult> {
    // The ordered driver admits a critical or spinodal root by its null mode.
    // A regular density-branch test is insufficient at these endpoints.
    if c.layout().column(layout::Coordinate::Mode(0)).is_some() && limit.is_none() {
        let seed = driver::EquilibriumStart {
            previous: start.cloned(),
            ..Default::default()
        };
        let mut batch =
            driver::solve_equilibrium_starts(&mut PounceBackend, c, &[seed], &c.inputs().limits)?;
        return batch.results.pop().flatten().ok_or_else(|| {
            q::DeclaredError::InvalidInput(
                batch
                    .causes
                    .pop()
                    .unwrap_or_else(|| "mode initialization failed".to_owned()),
            )
        });
    }
    let mut limits = DriverLimits::new(&c.inputs().limits);
    if let Some(n) = limit {
        limits.remaining.evaluations = n
    }
    let seed = if let Some(r) = start {
        r.warm_start()
    } else if c.condition().is_some()
        || c.inputs().specification.pressure.is_free() && c.phases().len() == 2
    {
        eq::boundary::boundary_start(c)?
    } else {
        Default::default()
    };
    driver::try_solve_compiled(c, &seed, &mut PounceBackend, &mut limits)
}
#[pyfunction]
#[pyo3(signature=(model,problem,component_ids=Vec::new()))]
fn compile_problem(
    model: &Any<'_>,
    problem: &Any<'_>,
    component_ids: Vec<String>,
) -> PyResult<CompiledSystem> {
    let m = Model::read(model, component_ids)?;
    let declaration = class(model.py(), "_snapshot")?.call1((problem,))?;
    Ok(CompiledSystem(
        compiled(&m, &declaration)?,
        declaration.unbind(),
        model.clone().unbind(),
    ))
}
#[pyfunction]
#[pyo3(signature=(model,problem,start=None,component_ids=Vec::new(),work_limit=None,*,branch_end_work_limit=None,prepared=None))]
fn solve_equilibrium(
    py: Python<'_>,
    model: &Any<'_>,
    problem: &Any<'_>,
    start: Option<&EquilibriumResult>,
    component_ids: Vec<String>,
    work_limit: Option<usize>,
    branch_end_work_limit: Option<usize>,
    prepared: Option<&CompiledSystem>,
) -> Output {
    let m = Model::read(model, component_ids)?;
    let declaration = class(py, "_snapshot")?.call1((problem,))?;
    if let Some(o) = get!(declaration, discovery, Option<Any>) {
        let result = stability::discover(py, &m, &declaration, &o)?;
        return report_phases(py, model, result);
    }
    let c = compiled(&m, &declaration)?;
    let c = prepared.filter(|v| same(&v.0, &c)).map_or(&c, |v| &v.0);
    let seed = start.map(|v| &v.0);
    let (r, branch_end) = if let Some(n) = branch_end_work_limit {
        let seed =
            seed.ok_or_else(|| ParameterError::new_err("branch_end_work_limit requires a start"))?;
        run(py, "solve_equilibrium", || {
            let mut w = DriverLimits::default();
            w.remaining.evaluations = n;
            eq::boundary::solve_from_feed_increment(&mut PounceBackend, c, seed, &mut w)
                .map(|v| (v.result, v.branch_end))
        })?
    } else {
        (
            run(py, "solve_equilibrium", || solve(c, seed, work_limit))?,
            None,
        )
    };
    let answer =
        EquilibriumResult(r, Some(declaration.unbind()), None, branch_end).into_py_any(py)?;
    report_phases(py, model, answer)
}
fn report_phases(py: Python<'_>, model: &Any<'_>, answer: Object) -> Output {
    if let Ok(h) = model.extract::<PyRef<HelmholtzModel>>() {
        let r = answer.bind(py).extract::<PyRef<EquilibriumResult>>()?;
        if let Some(a) = &r.0.state {
            return domains::report(
                py,
                &h,
                answer.clone_ref(py),
                a.phases
                    .iter()
                    .map(|f| (0, f.composition.as_slice(), a.temperature, Some(a.pressure))),
            );
        }
    }
    Ok(answer)
}
fn same_model(a: &compile::CompiledSystem, b: &compile::CompiledSystem) -> bool {
    match (a.model().helmholtz(), b.model().helmholtz()) {
        (Some(x), Some(y)) => std::ptr::eq(x.parameters(), y.parameters()),
        (None, None) => true,
        _ => false,
    }
}
fn same(a: &compile::CompiledSystem, b: &compile::CompiledSystem) -> bool {
    same_model(a, b)
        && a.inputs() == b.inputs()
        && a.topology() == b.topology()
        && a.condition() == b.condition()
}
// Prepared solves retain seeds. A solved-state action only needs the physical declaration
// (C++ same_solved_problem), with species ordered by the shared Helmholtz model.
fn same_solved(a: &compile::CompiledSystem, b: &compile::CompiledSystem) -> bool {
    if !same_model(a, b) {
        return false;
    }
    let critical = matches!(
        (a.condition(), b.condition()),
        (
            Some(layout::Condition::Critical { .. }),
            Some(layout::Condition::Critical { .. })
        )
    );
    if (!critical && a.condition() != b.condition())
        || a.phases().len() != b.phases().len()
        || !a
            .phases()
            .iter()
            .zip(b.phases())
            .all(|(x, y)| x.kind == y.kind && x.support == y.support && x.amount == y.amount)
    {
        return false;
    }
    let left = a.problem().map_or(a.inputs(), |p| p.inputs());
    let right = b.problem().map_or(b.inputs(), |p| p.inputs());
    if left == right {
        return true;
    }
    let mut other = right.clone();
    if a.model().helmholtz().is_some() {
        // Continuation uses positional IDs while compile_problem receives Python names.
        for (x, y) in other.species.iter_mut().zip(&left.species) {
            x.id.clone_from(&y.id);
        }
    }
    let s = &mut other.specification;
    for (x, y) in [
        (&mut s.temperature, left.specification.temperature),
        (&mut s.pressure, left.specification.pressure),
    ] {
        if x.is_free() && y.is_free() {
            *x = y;
        }
    }
    left == &other
}
pub fn check(c: &CompiledSystem, r: &EquilibriumResult) -> PyResult<()> {
    if !same_solved(&c.0, &r.0.compiled) {
        return Err(ParameterError::new_err(
            "central result does not match the compiled system",
        ));
    }
    Ok(())
}
#[pyclass(module = "epcsaft._core", dict)]
pub struct EquilibriumResult(
    pub driver::EquilibriumResult,
    pub Option<Object>,
    pub Option<Object>,
    pub Option<eq::boundary::BubbleBranchEnd>,
);
pub fn wrap(py: Python<'_>, r: driver::EquilibriumResult, p: Option<Object>) -> Output {
    EquilibriumResult(r, p, None, None).into_py_any(py)
}
impl View for driver::EquilibriumResult {
    fn view(&self, py: Python<'_>) -> Output {
        wrap(py, self.clone(), None)
    }
}
pub fn density(f: &rows::PhaseEvaluation) -> f64 {
    f.composition.iter().sum::<f64>() / f.volume
}
fn ranks(a: &rows::PhasePoint) -> Vec<Arc<cv::NumericalRank>> {
    a.phases
        .iter()
        .flat_map(|f| f.derivative.rank_records.clone())
        .collect()
}
fn cause(e: &q::DeclaredError) -> String {
    match e {
        q::DeclaredError::InvalidInput(s)
        | q::DeclaredError::RefusedOperation { detail: s, .. } => s.clone(),
        q::DeclaredError::Budget(_) => "work budget exhausted".into(),
        q::DeclaredError::NumericalStop(v) => format!("{:?}", v.status),
        q::DeclaredError::DriverDefect(d) => format!("{d:?}"),
    }
}
impl EquilibriumResult {
    fn phases(&self) -> &[rows::PhaseEvaluation] {
        self.0
            .state
            .as_ref()
            .filter(|_| self.0.success)
            .map_or(&[], |v| &v.phases)
    }
    fn record(&self) -> cv::Convergence {
        let r = &self.0;
        let mut criterion = policy::EQUILIBRIUM_ROW_RESIDUAL;
        criterion.value = r.compiled.inputs().policy.tolerances.row;
        cv::Convergence {
            criterion: Some(criterion),
            residual: r.residual_norm,
            floor: (r.floor > 0.).then_some(r.floor),
            iterations: r.work_consumed.iterations,
            evaluations: r.work_consumed.evaluations,
            stop: if r.converged_to_floor {
                cv::Stop::ConvergedToFloor
            } else if r.converged {
                cv::Stop::Converged
            } else if matches!(r.failure, Some(q::DeclaredError::Budget(_))) {
                cv::Stop::BudgetExhausted
            } else {
                cv::Stop::Stalled
            },
            cause: self.message(),
            limit: r.attempts.last().map(|a| a.limit).unwrap_or_default(),
            ..Default::default()
        }
    }
    fn state(&self, i: usize) -> PyResult<props::State> {
        let f = self
            .phases()
            .get(i)
            .ok_or_else(|| PyIndexError::new_err("phase outside the declared phases"))?;
        let m = self
            .0
            .compiled
            .model()
            .helmholtz()
            .ok_or_else(|| ParameterError::new_err("Helmholtz model required"))?;
        m.state(
            self.temperature().unwrap(),
            density(f),
            &f.composition,
            false,
            props::PartialHeatCapacities::Omit,
        )
        .map_err(errors::native)
    }
}
#[pymethods]
impl EquilibriumResult {
    #[getter]
    fn critical(&self, py: Python<'_>) -> Output {
        if matches!(
            self.0.compiled.condition(),
            Some(layout::Condition::Critical { .. })
        ) {
            mode_record(py, &self.0)
        } else {
            Ok(py.None())
        }
    }
    #[getter]
    fn spinodal(&self, py: Python<'_>) -> Output {
        if matches!(
            self.0.compiled.condition(),
            Some(layout::Condition::Spinodal { .. })
        ) {
            mode_record(py, &self.0)
        } else {
            Ok(py.None())
        }
    }
    #[getter]
    fn phase_pressure_closures(&self, py: Python<'_>) -> Output {
        use props::density::{pressure_closure, wider_pressure};
        let Some(m) = self.0.compiled.model().helmholtz() else {
            return Vec::<f64>::new().view(py);
        };
        let Some(a) = &self.0.state else {
            return Vec::<f64>::new().view(py);
        };
        let rt = epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K * a.temperature;
        let mut ws = Default::default();
        let rows = py
            .detach(|| {
                a.phases
                    .iter()
                    .map(|f| {
                        let p = wider_pressure(
                            m.parameters(),
                            a.temperature,
                            density(f),
                            &f.composition,
                            &mut ws,
                        )?;
                        Ok(pressure_closure(
                            &p,
                            rt,
                            a.pressure,
                            m.solver_options().value(policy::SolverOption::Density),
                        ))
                    })
                    .collect::<Result<Vec<_>, epcsaft_core::Failure>>()
            })
            .map_err(errors::native)?;
        rows.view(py)
    }
    #[getter]
    fn electric_potential_difference_v(&self) -> Option<f64> {
        use epcsaft_core::physical_constants::{GAS_CONSTANT_J_PER_MOL_K, MOLAR_CHARGE_C_PER_MOL};
        let c = &self.0.compiled;
        let [a, b] = self.phases() else { return None };
        if c.phases().iter().any(|p| p.kind != q::PhaseKind::Liquid)
            || c.charge_row().iter().flatten().count() != 1
            || !c.inputs().species.iter().enumerate().any(|(i, s)| {
                s.charge != 0 && a.composition[i].is_normal() && b.composition[i].is_normal()
            })
        {
            return None;
        }
        let phi = *self.multipliers().get(c.rank())?;
        Some(
            GAS_CONSTANT_J_PER_MOL_K * self.temperature()? / MOLAR_CHARGE_C_PER_MOL
                * if c.charge_row()[0].is_some() {
                    phi
                } else {
                    -phi
                },
        )
    }
    #[getter]
    fn declaration(&self, py: Python<'_>) -> Output {
        class(py, "_snapshot")?.call1((&self.1,)).map(Bound::unbind)
    }
    #[getter]
    fn discovery(&self, py: Python<'_>) -> Option<Object> {
        self.2.as_ref().map(|v| v.clone_ref(py))
    }
    #[getter]
    fn domain_violations(slf: &Bound<'_, Self>) -> Output {
        domains::violations(slf.as_any())
    }
    #[getter]
    fn success(&self) -> bool {
        self.0.success
    }
    #[getter]
    fn message(&self) -> String {
        if self.0.success && self.0.converged {
            return "converged".into();
        }
        match self.0.failure.as_ref() {
            Some(q::DeclaredError::RefusedOperation { detail, .. })
                if self.0.unstable && detail.contains("local phase instability") =>
            {
                "local phase instability".into()
            }
            Some(q::DeclaredError::Budget(Some(_)))
                if self
                    .0
                    .attempts
                    .last()
                    .is_some_and(|a| a.limit == driver::WorkLimit::AttemptIterations) =>
            {
                "stalled".into()
            }
            Some(e) => cause(e),
            None => self.solver_status(),
        }
    }
    #[getter]
    fn solver_status(&self) -> String {
        use eq::nlp::Status::*;
        if self.3.is_some() {
            return "BRANCH_END".into();
        }
        if self.0.success
            && self
                .0
                .attempts
                .last()
                .is_some_and(|a| a.kind == driver::AttemptKind::LiquidSplit)
        {
            return "NEWTON_CONVERGED".into();
        }
        match self.0.optimizer_outcome.as_ref().map(|o| o.status) {
            Some(SolveSucceeded) => "SUCCESS",
            Some(SolvedToAcceptableLevel) => "STOP_AT_ACCEPTABLE_POINT",
            Some(InfeasibleProblemDetected) => "LOCAL_INFEASIBILITY",
            Some(SearchDirectionBecomesTooSmall) => "STOP_AT_TINY_STEP",
            Some(DivergingIterates) => "DIVERGING_ITERATES",
            Some(UserRequestedStop) => "USER_REQUESTED_STOP",
            Some(FeasiblePointFound) => "FEASIBLE_POINT_FOUND",
            Some(MaximumIterationsExceeded) => "MAXITER_EXCEEDED",
            Some(RestorationFailed) => "RESTORATION_FAILURE",
            Some(ErrorInStepComputation) => "ERROR_IN_STEP_COMPUTATION",
            Some(MaximumCpuTimeExceeded) => "CPUTIME_EXCEEDED",
            Some(MaximumWallTimeExceeded) => "WALLTIME_EXCEEDED",
            Some(NotEnoughDegreesOfFreedom) => "TOO_FEW_DEGREES_OF_FREEDOM",
            Some(InvalidNumberDetected) => "INVALID_NUMBER_DETECTED",
            None if self.0.converged => "NEWTON_CONVERGED",
            None if self.0.solver_settings.is_some() => "UNASSIGNED",
            None => "NOT_RUN",
        }
        .into()
    }
    #[getter]
    fn temperature(&self) -> Option<f64> {
        self.0
            .state
            .as_ref()
            .filter(|_| self.0.success)
            .map(|a| a.temperature)
    }
    #[getter]
    fn pressure(&self) -> Option<f64> {
        self.0
            .state
            .as_ref()
            .filter(|_| self.0.success)
            .map(|a| a.pressure)
    }
    #[getter]
    pub fn amounts(&self) -> Vec<f64> {
        if self
            .0
            .compiled
            .inputs()
            .prescribed_liquid_composition
            .is_some()
        {
            vec![]
        } else {
            self.phases().iter().map(|f| f.amount).collect()
        }
    }
    #[getter]
    fn fluid_amount_mol(&self) -> Option<f64> {
        let v = self.amounts();
        (!v.is_empty()).then(|| v.iter().sum())
    }
    #[getter]
    fn phase_fractions(&self) -> Vec<f64> {
        self.fluid_amount_mol()
            .map_or_else(Vec::new, |n| self.amounts().iter().map(|v| v / n).collect())
    }
    #[getter]
    fn feed_composition(&self) -> Vec<f64> {
        self.0.compiled.feed_composition().to_vec()
    }
    #[getter]
    pub fn mole_fractions(&self) -> Vec<f64> {
        self.phases()
            .iter()
            .flat_map(|f| f.composition.clone())
            .collect()
    }
    #[getter]
    pub fn molar_densities(&self) -> Vec<f64> {
        if self.0.compiled.inputs().model.is_ideal_solution() {
            vec![]
        } else {
            self.phases().iter().map(density).collect()
        }
    }
    #[getter]
    pub fn packing_fractions(&self) -> Vec<f64> {
        if self.0.compiled.inputs().model.is_ideal_solution() {
            vec![]
        } else {
            self.phases().iter().map(|f| f.eta).collect()
        }
    }
    #[getter]
    fn phase_pressures(&self) -> Vec<f64> {
        self.phases()
            .iter()
            .filter_map(|f| {
                self.0.compiled.model().helmholtz()?.state_pressure(
                    self.temperature()?,
                    density(f),
                    &f.composition,
                )
            })
            .collect()
    }
    #[getter]
    fn phase_count(&self) -> usize {
        self.0.compiled.phases().len()
    }
    #[getter]
    fn convergence(&self, py: Python<'_>) -> Output {
        self.record().view(py)
    }
    #[getter]
    fn first_numerical_failure(&self, py: Python<'_>) -> Output {
        let mut c = self.record();
        if let Some(e) = &self.0.first_failure {
            c.cause = cause(e);
            c.stop = cv::Stop::Stalled;
            c.view(py)
        } else {
            self.phases()
                .iter()
                .find_map(|f| f.derivative.first_numerical_failure.clone())
                .view(py)
        }
    }
    #[getter]
    fn terminal_numerical_failure(&self, py: Python<'_>) -> Output {
        self.0.failure.as_ref().map(|_| self.record()).view(py)
    }
    #[getter]
    fn last_full_evaluation(&self, py: Python<'_>) -> Output {
        self.0.state.as_ref().map(|_| self.record()).view(py)
    }
    #[getter]
    fn requested_tolerance_met(&self) -> Option<bool> {
        self.0
            .state
            .as_ref()
            .map(|_| self.0.requested_tolerance_met)
    }
    #[getter]
    fn rank_records(&self, py: Python<'_>) -> Output {
        self.0
            .state
            .as_ref()
            .map(ranks)
            .unwrap_or_default()
            .view(py)
    }
    #[getter]
    fn last_rank(&self, py: Python<'_>) -> Output {
        self.0.state.as_ref().and_then(|a| ranks(a).pop()).view(py)
    }
    #[getter]
    fn coordinates(&self) -> Vec<f64> {
        if self.0.success {
            self.0.coordinates().to_vec()
        } else {
            vec![]
        }
    }
    #[getter]
    fn rows(&self, py: Python<'_>) -> Output {
        self.0.compiled.layout().rows().view(py)
    }
    #[getter]
    fn unknown_count(&self) -> usize {
        self.0.compiled.layout().unknown_count()
    }
    #[getter]
    fn jacobian_rank(&self) -> PyResult<usize> {
        if self.0.state.is_none() {
            return Ok(0);
        }
        rank(&self.0.compiled, self.0.coordinates())
    }
    #[getter]
    fn generic_nullity(&self) -> PyResult<usize> {
        Ok(self.unknown_count().saturating_sub(rank(
            &self.0.compiled,
            &self.0.compiled.generic_point().map_err(error)?,
        )?))
    }
    #[getter]
    fn residuals(&self) -> Vec<f64> {
        self.0.raw_residuals.clone()
    }
    #[getter]
    fn classified_residuals(&self) -> Vec<f64> {
        self.0.classified_residuals.clone()
    }
    #[getter]
    fn objective(&self) -> f64 {
        self.0.objective
    }
    #[getter]
    fn reduced_hessian_minimum(&self) -> Option<f64> {
        self.0
            .reduced_hessian_minimum
            .or_else(|| (self.0.success && self.0.compiled.layout().feasibility()).then_some(0.))
    }
    #[getter]
    fn iterations(&self) -> usize {
        self.0.work_consumed.iterations
    }
    #[getter]
    fn evaluations(&self) -> usize {
        self.0.work_consumed.evaluations
    }
    #[getter]
    fn hessian_calls(&self) -> usize {
        self.0.work_consumed.hessian_calls
    }
    #[getter]
    fn multipliers(&self) -> Vec<f64> {
        if !self.0.success {
            return vec![];
        }
        self.0
            .coordinates()
            .get(self.0.compiled.layout().primal_size()..)
            .unwrap_or_default()
            .to_vec()
    }
    #[getter]
    fn constraint_multipliers(&self) -> Vec<f64> {
        if !self.0.success {
            return vec![];
        }
        let layout = self.0.compiled.layout();
        if layout.feasibility() {
            // The persisted warm-start dual is divided by feed. Report the solver's own rows.
            if let Some(out) = &self.0.optimizer_outcome {
                return out
                    .evidence
                    .endpoint
                    .as_ref()
                    .map_or_else(Vec::new, |end| end.dual.lambda.clone());
            }
            return if self.0.converged {
                vec![0.; layout.rows().len()]
            } else {
                Vec::new()
            };
        }
        // Gibbs constraint weights come from the polished physical point, including on Newton solves.
        let Some(at) = &self.0.state else {
            return Vec::new();
        };
        layout
            .constraint_rows()
            .map(|i| {
                let row = layout.rows()[i];
                match row.kind {
                    layout::RowKind::Moiety => {
                        -at.feed_total * at.point[layout.primal_size() + row.index]
                    }
                    layout::RowKind::Electro => {
                        -at.phases[row.phase].amount
                            * at.point[layout.phases()[row.phase].charge_dual.unwrap()]
                    }
                    _ => 0.,
                }
            })
            .collect()
    }
    #[getter]
    fn branch_end(&self, py: Python<'_>) -> Output {
        let Some(end) = &self.3 else {
            return Ok(py.None());
        };
        output!(
            py,
            BubbleBranchEnd,
            condition = member(py, "BranchEndCondition", &format!("{:?}", end.condition))?,
            feed_bracket_mol = (end.bracket[0], end.bracket[1]),
            limiting_feed_mol = &end.feed,
            limiting_pressure_pa = end.pressure
        )
    }
    #[getter]
    fn topology_event(&self, py: Python<'_>) -> Output {
        if self.3.is_some() {
            return member(py, "TopologyEvent", "BranchEnd");
        }
        member(
            py,
            "TopologyEvent",
            match self.0.topology_event {
                Event::PhaseDisappearance(_) => "PhaseDisappeared",
                Event::Coalescence(..) => "PhasesCoalesced",
                _ => "None_",
            },
        )
    }
    #[getter]
    fn topology_phase(&self) -> Option<usize> {
        match self.0.topology_event {
            Event::PhaseDisappearance(i) => Some(i),
            _ => None,
        }
    }
    #[getter]
    fn topology_pair(&self) -> Option<(usize, usize)> {
        match self.0.topology_event {
            Event::Coalescence(i, j) => Some((i, j)),
            _ => None,
        }
    }
    #[getter]
    pub fn solid_amounts(&self) -> Vec<f64> {
        let r = &self.0;
        if !r.success || r.state.is_none() {
            return vec![];
        }
        r.compiled
            .solids()
            .iter()
            .map(|s| {
                s.column
                    .and_then(|j| r.coordinates().get(j))
                    .copied()
                    .unwrap_or_default()
            })
            .collect()
    }
    #[getter]
    fn solid_affinity_decades(&self) -> PyResult<Vec<f64>> {
        let r = &self.0;
        let Some(a) = r.state.as_ref().filter(|_| r.success) else {
            return Ok(vec![]);
        };
        (0..r.compiled.solids().len())
            .map(|i| {
                rows::solid_affinity(&r.compiled, a, i)
                    .map(|v| v / std::f64::consts::LN_10)
                    .map_err(error)
            })
            .collect()
    }
    #[getter]
    fn solid_present(&self) -> Vec<bool> {
        self.0.active_solids.clone()
    }
    #[getter]
    fn solid_weak(&self) -> Vec<bool> {
        let q = self.0.action_state();
        (0..self.0.compiled.solids().len())
            .map(|i| q.weak_solids.contains(&i))
            .collect()
    }
    #[getter]
    fn solid_diagnostic_coordinates(&self) -> Vec<f64> {
        if self.0.solid_candidate.is_some() {
            self.coordinates()
        } else {
            vec![]
        }
    }
    #[getter]
    fn solid_classification_errors(&self) -> Vec<f64> {
        self.0
            .solid_candidate
            .as_ref()
            .map(|s| s.margins.clone())
            .unwrap_or_default()
    }
    #[getter]
    fn tied_with(&self) -> Vec<Vec<String>> {
        let solids = &self.0.compiled.inputs().solids;
        let mut v = vec![vec![]; solids.len()];
        for t in self.0.tie_groups() {
            v[t.solid] = t
                .tied_with
                .iter()
                .map(|&i| solids[i].dissolution.name.clone())
                .collect()
        }
        v
    }
    #[getter]
    fn attempt(&self, py: Python<'_>) -> Output {
        member(
            py,
            "Attempt",
            &self
                .0
                .attempts
                .last()
                .map_or_else(|| "Cold".into(), |a| format!("{:?}", a.kind)),
        )
    }
    #[getter]
    fn solver_options(&self, py: Python<'_>) -> Output {
        _row_options(py, Some(self.0.compiled.inputs().policy.tolerances.row))
    }
    #[getter]
    fn solver_settings(&self) -> BTreeMap<String, f64> {
        self.0
            .solver_settings
            .as_ref()
            .map(|s| BTreeMap::from([("bound_push".into(), s.bound_push)]))
            .unwrap_or_default()
    }
    #[getter]
    fn diagnostic_options_file(&self) -> &'static str {
        ""
    }
    #[getter]
    fn linear_solver(&self) -> &'static str {
        linear_solver()
    }
    #[getter]
    fn numerical_estimates(&self, py: Python<'_>) -> Output {
        records::result_estimates(py, self)
    }
    #[getter]
    fn neutral_reference_diagnostics(&self, py: Python<'_>) -> PyResult<Vec<Object>> {
        self.0
            .compiled
            .reference_diagnostics()
            .iter()
            .map(|r| {
                output!(
                    py,
                    NeutralReferenceReactionDiagnostic,
                    reaction_index = r.reaction_index,
                    reference_pressure_pa = r.reference.reference_pressure_pa,
                    terminal_contraction = r.partial(0, 0),
                    terminal_contraction_pressure_derivative = r.partial(0, 1),
                    terminal_contraction_pressure_second_derivative = r.partial(0, 2),
                    solver_options = self.solver_options(py)?
                )
            })
            .collect()
    }
    #[getter("held_species")]
    fn clamped_species(&self, py: Python<'_>) -> PyResult<Vec<Object>> {
        self.0
            .clamped_species
            .iter()
            .map(|v| {
                output!(
                    py,
                    HeldSpecies,
                    phase = v.phase,
                    species = v.species,
                    fraction = v.fraction,
                    chemical_row = v.affinity,
                    complementarity = v.violation
                )
            })
            .collect()
    }
    fn _belongs_to(&self, model: &HelmholtzModel) -> bool {
        self.0
            .compiled
            .model()
            .helmholtz()
            .is_some_and(|m| std::ptr::eq(m.parameters(), model.inner.parameters()))
    }
    fn phase_mole_fractions(&self, phase: isize) -> PyResult<Vec<f64>> {
        let n = self.phase_count() as isize;
        let i = if phase < 0 { phase + n } else { phase };
        if !(0..n).contains(&i) {
            return Err(PyIndexError::new_err("phase outside the declared phases"));
        }
        Ok(self
            .phases()
            .get(i as usize)
            .map_or_else(Vec::new, |f| f.composition.clone()))
    }
    fn identified_phase_states(&self, py: Python<'_>, compiled: &CompiledSystem) -> Output {
        check(compiled, self)?;
        let mut branches = vec![];
        if let Some(m) = self.0.compiled.model().helmholtz() {
            for (i, f) in self.phases().iter().enumerate() {
                let k = self.0.compiled.phases()[i].kind;
                let branch = match k {
                    q::PhaseKind::Liquid => props::density::DensityBranch::Liquid,
                    q::PhaseKind::Vapor => props::density::DensityBranch::Vapor,
                };
                let state = m
                    .state_at_pressure(
                        self.temperature().unwrap(),
                        self.pressure().unwrap(),
                        &f.composition,
                        branch,
                        Some(density(f)),
                        false,
                        false,
                        props::PartialHeatCapacities::Omit,
                    )
                    .map_err(errors::density)?;
                branches.push(state.returned_density_branch())
            }
        }
        branches.view(py)
    }
    #[pyo3(signature=(compiled,kind,*,molar=false))]
    fn system_property(
        &self,
        py: Python<'_>,
        compiled: &CompiledSystem,
        kind: Arg<q::SolvedStateObservableKind>,
        molar: bool,
    ) -> Output {
        check(compiled, self)?;
        actions::system(py, self, kind.0, molar, self.fluid_amount_mol())
    }
    #[pyo3(signature=(compiled,phase,quantity,basis,mass=false))]
    fn phase_caloric(
        &self,
        compiled: &CompiledSystem,
        phase: usize,
        quantity: Arg<props::CaloricQuantity>,
        basis: Arg<props::CaloricBasis>,
        mass: bool,
    ) -> PyResult<f64> {
        check(compiled, self)?;
        self.state(phase)?
            .caloric_on_basis(quantity.0, basis.0, mass)
            .map_err(errors::native)
    }
    #[pyo3(signature=(compiled,liquid,vapor,*,mass=false))]
    fn coexistence_enthalpy_gap(
        &self,
        py: Python<'_>,
        compiled: &CompiledSystem,
        liquid: usize,
        vapor: usize,
        mass: bool,
    ) -> Output {
        check(compiled, self)?;
        let h = |i| {
            self.state(i)?
                .caloric_on_basis(
                    props::CaloricQuantity::Enthalpy,
                    props::CaloricBasis::Declared,
                    mass,
                )
                .map_err(errors::native)
        };
        output!(
            py,
            CoexistenceEnthalpyGap,
            value = h(vapor)? - h(liquid)?,
            temperature = self.temperature(),
            pressure = self.pressure(),
            liquid_composition = self.phase_mole_fractions(liquid as isize)?,
            vapor_composition = self.phase_mole_fractions(vapor as isize)?,
            quantity = "enthalpy",
            unit = if mass { "J/kg" } else { "J/mol" }
        )
    }
    fn __repr__(slf: &Bound<'_, Self>) -> PyResult<String> {
        describe(
            slf.as_any(),
            "EquilibriumResult",
            &[
                "success",
                "temperature",
                "pressure",
                "amounts",
                "mole_fractions",
            ],
        )
    }
}
#[pyfunction]
fn linear_solver() -> &'static str {
    "pounce-rs"
}
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    classes!(m, Row, PointEvaluation, CompiledSystem, EquilibriumResult);
    functions!(m, compile_problem, solve_equilibrium, linear_solver);
    Ok(())
}
fn mode_record(py: Python<'_>, r: &driver::EquilibriumResult) -> Output {
    let Some(a) = &r.state else {
        return Ok(py.None());
    };
    let c = &r.compiled;
    let j = matrix(c, a)?;
    let search = if let Some(cond @ layout::Condition::Spinodal { .. }) = c.condition() {
        let m = c
            .model()
            .helmholtz()
            .ok_or_else(|| ParameterError::new_err("spinodal requires Helmholtz model"))?;
        let spec = eq::spinodal::SpinodalDeclaration::try_from(cond).map_err(errors::native)?;
        Some(
            py.detach(|| {
                eq::spinodal::scan_spinodal_brackets(
                    m,
                    c.seed_temperature(),
                    c.feed_composition(),
                    spec,
                    None,
                    eq::math::JacobiControls {
                        tolerance: f64::EPSILON,
                        max_sweeps: policy::EQUILIBRIUM_MAX_ITERATIONS.value as usize,
                    },
                )
            })
            .map_err(errors::native)?,
        )
    } else {
        None
    };
    match run(py, "admit_null_mode", || {
        driver::admit_null_mode(c, a, &j, &r.raw_residuals, search)
    })? {
        driver::NullMode::Critical(v) => {
            let d = v.diagnostics;
            output!(
                py,
                CriticalRecord,
                eigenvalues = d.eigenvalues,
                mode = d.mode,
                zero_band = d.zero_band,
                rank = d.rank,
                condition_estimate = d.condition_estimate,
                backward_error = d.backward_error,
                cubic = v.cubic
            )
        }
        driver::NullMode::Spinodal(v) => {
            let d = v.diagnostics;
            let s = v.search;
            let brackets = s
                .brackets
                .iter()
                .map(|b| {
                    output!(
                        py,
                        SpinodalBracket,
                        lower = b.lower,
                        upper = b.upper,
                        lower_eigenvalue = b.lower_eigenvalue,
                        upper_eigenvalue = b.upper_eigenvalue
                    )
                })
                .collect::<PyResult<Vec<_>>>()?;
            let search = output!(
                py,
                SpinodalSearch,
                brackets = brackets,
                finite_limits = s.finite_limits.view(py)?,
                unresolved_densities = s.unresolved_densities,
                lower = s.selected.as_ref().map(|b| b.lower),
                upper = s.selected.as_ref().map(|b| b.upper),
                seed = s.seed,
                geometric_cap = s.geometric_cap,
                evaluation_order = s.evaluation_order.view(py)?,
                evaluations = s.evaluations
            )?;
            output!(
                py,
                SpinodalRecord,
                eigenvalues = d.eigenvalues,
                mode = d.mode,
                zero_band = d.zero_band,
                rank = d.rank,
                condition_estimate = d.condition_estimate,
                backward_error = d.backward_error,
                search = search,
                normalized_null_residual = v.normalized_null_residual
            )
        }
    }
}
