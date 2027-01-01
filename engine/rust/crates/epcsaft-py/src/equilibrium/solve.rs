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
    let mut j = matrix(c, &a)?;
    for col in 0..j.cols() {
        let scale = (0..j.rows())
            .map(|row| j[(row, col)].abs())
            .fold(0., f64::max);
        if scale > 0. {
            for row in 0..j.rows() {
                j[(row, col)] /= scale;
            }
        }
    }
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
        self.0.inputs().specification.flash_pair()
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
        let mut records = ranks(&a);
        let laws = &self.0.inputs().reactions;
        if !laws.is_empty() {
            let nu = Matrix::from_fn(laws.len(), self.0.inputs().species.len(), |i, j| {
                laws[i].stoichiometry[j]
            });
            let singular = eq::math::Svd::factor(
                &nu,
                eq::math::JacobiControls {
                    tolerance: f64::EPSILON,
                    max_sweeps: policy::EQUILIBRIUM_MAX_ITERATIONS.value as usize,
                },
            )
            .map_err(|e| EosError::new_err(format!("{e:?}")))?
            .values;
            let threshold = lu(&nu).pivot_tolerance * singular.iter().copied().fold(1., f64::max);
            records.push(Arc::new(cv::NumericalRank {
                basis: "reaction_stoichiometry_absolute_svd".into(),
                dimension: nu.cols(),
                rank: singular.iter().filter(|&&v| v > threshold).count(),
                threshold,
                ..Default::default()
            }));
        }
        records.view(py)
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
        let p = copy_module(py)?.call_method1("copy", (&self.1,))?;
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
    // Inspect Taylor coefficients on the same physical chart as the Jacobian,
    // including the external controls absent from the solved coordinates.
    fn _row_series(
        &self,
        py: Python<'_>,
        path: Vec<Vec<f64>>,
        control: Vec<f64>,
    ) -> PyResult<Vec<Vec<f64>>> {
        let point = path
            .first()
            .ok_or_else(|| ParameterError::new_err("empty row series"))?;
        run(py, "row_series", || {
            let at = rows::prepare_point(&self.0, point, Default::default())?;
            let series = rows::evaluate_row_series(&self.0, &at, &path, &control)?;
            if let Some((_, e)) = series.unavailable {
                return Err(e);
            }
            Ok(series.rows)
        })
    }
    fn _constraint_hessian(
        &self,
        py: Python<'_>,
        point: Vec<f64>,
        multipliers: Vec<f64>,
    ) -> PyResult<Vec<f64>> {
        run(py, "constraint_hessian", || {
            let at = rows::prepare_point(&self.0, &point, Default::default())?;
            rows::constraint_hessian_at(&self.0, &at, &multipliers)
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
        let r = run(py, name, || solve_inner(&self.0, None, None, false))?;
        let result = wrap(py, r, Some(self.1.clone_ref(py)))?;
        report_phases(py, self.2.bind(py), result)
    }
}
pub fn solve(
    c: &compile::CompiledSystem,
    start: Option<&driver::EquilibriumResult>,
    limit: Option<usize>,
) -> Native<driver::EquilibriumResult> {
    solve_inner(c, start, limit, true)
}
fn previous_start(
    c: &compile::CompiledSystem,
    r: &driver::EquilibriumResult,
) -> Native<driver::StartPoint> {
    if let Some(start) = r.absent_hydrate_start(c) {
        return Ok(start);
    }
    let prescribed = c.inputs().prescribed_liquid_composition.as_ref();
    if prescribed.is_none()
        && r.compiled.inputs().prescribed_liquid_composition.is_none()
        && c.layout().columns() == r.compiled.layout().columns()
    {
        return Ok(r.warm_start());
    }
    let mut y = driver::cold_start(c)?;
    if let Some(a) = &r.state
        && a.phases.len() == c.phases().len()
    {
        for (i, (block, phase)) in c.layout().phases().iter().zip(&a.phases).enumerate() {
            let x = prescribed.filter(|_| i == 0).unwrap_or(&phase.composition);
            for (j, &k) in block.composition.clone().zip(&c.phases()[i].support) {
                if x.get(k).is_some_and(|v| *v > 0.) {
                    y[j] = x[k].ln();
                }
            }
            if let Some(j) = block.amount {
                y[j] = if r.compiled.inputs().prescribed_liquid_composition.is_some() {
                    c.feed_total()
                } else if phase.amount > 0. {
                    phase.amount
                } else {
                    y[j]
                };
            }
            if let Some(j) = block.volume
                && let Some(m) = c.model().helmholtz()
            {
                let t = if prescribed.is_some() {
                    c.seed_temperature()
                } else {
                    a.temperature
                };
                let coefficient = if m.parameters().fixed.ideal_gas {
                    1.
                } else {
                    let normalized;
                    let fractions = if let Some(specified) = prescribed.filter(|_| i == 0) {
                        specified
                    } else {
                        normalized = phase.normalized_composition()?;
                        &normalized
                    };
                    m.packing_fraction_coefficient(t, fractions)
                        .map_err(|e| q::DeclaredError::InvalidInput(format!("{e:?}")))?
                };
                y[j] = (coefficient * density(phase)).ln();
            }
        }
        for (j, &coord) in c.layout().columns().iter().enumerate() {
            if matches!(coord, layout::Coordinate::Mode(_))
                && let Some(k) = r.compiled.layout().column(coord)
            {
                y[j] = r.coordinates()[k];
            }
        }
        for (coord, value) in [
            (layout::Coordinate::Temperature, a.temperature),
            (layout::Coordinate::Pressure, a.pressure),
        ] {
            if let Some(j) = c.layout().column(coord) {
                y[j] = value;
            }
        }
    }
    Ok(driver::StartPoint::coordinates(y))
}
fn solve_inner(
    c: &compile::CompiledSystem,
    start: Option<&driver::EquilibriumResult>,
    limit: Option<usize>,
    select_endpoint: bool,
) -> Native<driver::EquilibriumResult> {
    let mut limits = DriverLimits::new(&c.inputs().limits);
    if let Some(n) = limit {
        limits.remaining.evaluations = n
    }
    let seed = if let Some(r) = start {
        previous_start(c, r)?
    } else if c.condition().is_some() && c.layout().column(layout::Coordinate::Mode(0)).is_none() {
        eq::boundary::boundary_start(c)?
    } else {
        Default::default()
    };
    driver::solve_policy(c,&seed,&mut PounceBackend,&mut limits,Some(&mut eq::source::source_recovery),select_endpoint && start.is_none(),select_endpoint).map_err(|error| {
        // A finite public row tolerance can underflow in the inner target or
        // overflow when the dual target is scaled to the declared feed.
        if let q::DeclaredError::DriverDefect(defect) = &error
            && matches!(defect.cause, eq::nlp::Cause::InvalidInput(_))
        {
            let row = c.inputs().policy.tolerances.row;
            let inner = if c.layout().feasibility() {
                row
            } else {
                row * policy::EQUILIBRIUM_INNER_TOLERANCE_FACTOR.value
            };
            let objective = 1. / c.feed_total();
            let dual = dual_tolerance(inner, objective);
            if inner <= 0. || !inner.is_finite() || dual <= 0. || !dual.is_finite() {
                return q::DeclaredError::InvalidInput(format!(
                    "EQUILIBRIUM_ROW_RESIDUAL={row:e} objective_factor={objective:e} produces invalid inner target={inner:e} or dual_inf_tol={dual:e}"
                ));
            }
        }
        error
    })
}

fn dual_tolerance(inner: f64, objective_factor: f64) -> f64 {
    inner * (1. / objective_factor).max(1.)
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
    if get!(declaration, azeotrope, bool)
        && get!(declaration.getattr("temperature")?, free, bool)
            == get!(declaration.getattr("pressure")?, free, bool)
    {
        return Err(ParameterError::new_err(
            "azeotrope cell requires one free intensive",
        ));
    }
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
    {
        let r = answer.bind(py).extract::<PyRef<EquilibriumResult>>()?;
        for (name, report) in [
            ("_vanished_phase_stability", &r.0.vanished_phase_stability),
            ("_recovery_stability", &r.0.recovery_stability),
        ] {
            if let Some(v) = report {
                answer.setattr(py, name, stability::report_view(py, v.clone())?)?;
            }
        }
        if let Some(search) = &r.0.critical_search {
            let record = output!(
                py,
                CriticalSearch,
                seeds = search.seeds.clone(),
                results = search.results.view(py)?,
                added_work = search.added_work.clone(),
                scheduled = search.scheduled,
                selected = search.selected,
                budget_exhausted = search.budget_exhausted
            )?;
            answer.setattr(py, "_critical_search", record)?;
        }
        if let Ok(h) = model.extract::<PyRef<HelmholtzModel>>() {
            report_states(py, &h, &answer, [(0, &r.0)])?;
        } else {
            answer.setattr(py, "_origin_model", model)?;
        }
    }
    Ok(answer)
}

// DomainPoint.phase indexes the full phase-major composition for one row.
pub(super) fn phase_domains(
    model: &HelmholtzModel,
    rows: &mut Vec<props::surface::OutsideDomain>,
    row: usize,
    phase: usize,
    x: &[f64],
    temperature: f64,
    pressure: f64,
) -> PyResult<()> {
    use epcsaft_core::parameters::{OrientationLaw, local_field_permittivity};
    use props::surface::{DomainParameters, DomainPoint, outside_domains};
    let f = &model.inner.parameters().fixed;
    outside_domains(
        rows,
        DomainParameters {
            charge_number: &f.charge_number,
            molar_mass_kg_per_mol: &f.molar_mass_kg_per_mol,
            local_field_permittivity: local_field_permittivity(f.permittivity_form),
            has_iapws_r897_orientation: f
                .local_field_orientation_law
                .contains(&OrientationLaw::WaterReference),
        },
        model.bounds.as_ref(),
        DomainPoint {
            composition: x,
            temperature: Some(temperature),
            pressure: Some(pressure),
            row,
            phase,
            ..Default::default()
        },
    )
    .map_err(ParameterError::new_err)
}
pub(super) fn warn_domains(py: Python<'_>, rows: &[props::surface::OutsideDomain]) -> Output {
    if rows.is_empty() {
        return Ok(py.None());
    }
    let list = rows.view(py)?;
    parameters_module(py)?.call_method1("_warn_domains", (&list,))?;
    Ok(list)
}
pub(super) fn report_states<'a>(
    py: Python<'_>,
    model: &HelmholtzModel,
    answer: &Object,
    states: impl IntoIterator<Item = (usize, &'a driver::EquilibriumResult)>,
) -> PyResult<()> {
    if model.bounds.is_none() {
        return Ok(());
    }
    let mut rows = vec![];
    for (row, r) in states {
        if let Some(a) = r.state.as_ref().filter(|_| r.success) {
            let x = a
                .phases
                .iter()
                .flat_map(|f| f.composition.iter().copied())
                .collect::<Vec<_>>();
            for phase in 0..a.phases.len() {
                phase_domains(
                    model,
                    &mut rows,
                    row,
                    phase,
                    &x,
                    a.temperature,
                    a.phases[phase].pressure,
                )?;
            }
        }
    }
    if !rows.is_empty() {
        answer.setattr(py, "_domain_violations", warn_domains(py, &rows)?)?;
    }
    Ok(())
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
pub(super) fn same_solved(a: &compile::CompiledSystem, b: &compile::CompiledSystem) -> bool {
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
        || a.topology().titrants() != b.topology().titrants()
        || a.topology().compartments() != b.topology().compartments()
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
    if a.free_cage_declaration() != b.free_cage_declaration() {
        return false;
    }
    if left == right {
        return true;
    }
    let mut other = right.clone();
    if let Some(i) = b.free_cage_declaration() {
        other.solids[i].amount = left.solids[i].amount;
    }
    if a.model().helmholtz().is_some() {
        // Continuation uses positional IDs while compile_problem receives Python names.
        for (x, y) in other.species.iter_mut().zip(&left.species) {
            x.id.clone_from(&y.id);
            x.molar_mass_kg_per_mol = y.molar_mass_kg_per_mol;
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
    if path_cell(&r.0.compiled) && !path_cell(&c.0) && same_model(&c.0, &r.0.compiled) {
        return Err(ParameterError::new_err(
            "retained path or locus state requires a physical solve before derivative or stability_test. \
             If state.declaration is available, use solve_equilibrium(model, state.declaration, start=state). \
             For a saturated path or locus without a declaration, solve a separate fixed physical problem with Saturated() instead of Pinned(0) before requesting supported actions.",
        ));
    }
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
    f.molar_density()
}
pub fn mole_fractions(f: &rows::PhaseEvaluation) -> PyResult<Vec<f64>> {
    f.normalized_composition().map_err(error)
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
    fn hydrate_refusal_kind(&self) -> Option<&'static str> {
        match &self.0.failure {
            Some(q::DeclaredError::RefusedOperation {
                operation: q::RefusedOperation::ExcessHydratePhase,
                ..
            }) => Some("ExcessPhase"),
            Some(q::DeclaredError::RefusedOperation {
                operation: q::RefusedOperation::HydrateClassification,
                ..
            }) => Some("Classification"),
            _ => None,
        }
    }
    fn retained_state(&self) -> Option<&rows::PhasePoint> {
        self.0
            .state
            .as_ref()
            .filter(|_| self.0.success || self.hydrate_refusal_kind().is_some())
    }
    fn phases(&self) -> &[rows::PhaseEvaluation] {
        self.retained_state().map_or(&[], |v| &v.phases)
    }
    fn record(&self) -> cv::Convergence {
        let r = &self.0;
        let mut criterion = policy::EQUILIBRIUM_ROW_RESIDUAL;
        criterion.value = r.compiled.inputs().policy.tolerances.row;
        let (stop, reason) = match r.topology_event {
            Event::PhaseDisappearance(_) => (cv::Stop::Infeasible, "phase_disappeared"),
            Event::Coalescence(..) => (cv::Stop::Infeasible, "phases_coalesced"),
            _ if r.generic_rank.is_some() => {
                if r.compiled.inputs().specification.flash_pair() {
                    (cv::Stop::Singular, "flash_pair_rank")
                } else {
                    (
                        cv::Stop::Infeasible,
                        "rank-deficient declared equations; nonlinear solve not run",
                    )
                }
            }
            _ if !r.success
                && r.reduced_hessian_equilibrated.is_some()
                && !r.reduced_hessian_ok =>
            {
                (
                    if r.unstable {
                        cv::Stop::Infeasible
                    } else {
                        cv::Stop::Singular
                    },
                    "reduced_hessian_not_positive_definite",
                )
            }
            _ if matches!(r.failure, Some(q::DeclaredError::Budget(_))) => {
                (cv::Stop::BudgetExhausted, "")
            }
            _ if r.converged_to_floor => (cv::Stop::ConvergedToFloor, ""),
            _ if !r.success && r.converged => (cv::Stop::Infeasible, ""),
            _ if r.converged => (cv::Stop::Converged, ""),
            _ => (cv::Stop::Stalled, ""),
        };
        cv::Convergence {
            criterion: Some(criterion),
            residual: r.residual_norm,
            floor: (r.floor > 0.).then_some(r.floor),
            iterations: r.work_consumed.iterations,
            evaluations: r.work_consumed.evaluations,
            stop,
            cause: if reason.is_empty() {
                self.message()
            } else {
                reason.into()
            },
            limit: r.attempts.last().map(|a| a.limit).unwrap_or_default(),
            ..Default::default()
        }
    }
    fn topology_message(&self) -> Option<String> {
        let c = &self.0.compiled;
        let phases = c.phases();
        let prefix = if c.inputs().prescribed_liquid_composition.is_some() {
            "unresolved separation: "
        } else {
            ""
        };
        if let Some(message) = self.0.phase_disappearance_message() {
            return Some(format!("{prefix}{message}"));
        }
        let Event::Coalescence(i, j) = self.0.topology_event else {
            return None;
        };
        let pair = format!(
            "declared phases {} and {} coalesced",
            phases[i].name, phases[j].name
        );
        let Some(a) = &self.0.state else {
            return Some(format!("{prefix}{pair}"));
        };
        let (x, y) = (&a.phases[i], &a.phases[j]);
        let (sx, sy) = (
            x.composition.iter().sum::<f64>(),
            y.composition.iter().sum::<f64>(),
        );
        let eta = |i: usize| a.point[c.layout().phases()[i].volume.unwrap()];
        let d = x
            .composition
            .iter()
            .zip(&y.composition)
            .map(|(x, y)| (x / sx - y / sy).abs())
            .fold((eta(i) - eta(j)).abs(), f64::max);
        let distance =
            format!(" (phase distance {d} at most PHASE_COINCIDENCE_DISTANCE); phases_coincide");
        let spec = &c.inputs().specification;
        let mut fixed = vec![];
        if let q::Intensive::Fixed(t) = spec.temperature {
            fixed.push(format!("T = {t} K"))
        }
        if let q::Intensive::Fixed(p) = spec.pressure {
            fixed.push(format!("P = {p} Pa"))
        }
        let pinned = |i: usize| phases[i].amount == q::AmountKind::Pinned(0.);
        if phases.len() == 2
            && phases[i].kind != phases[j].kind
            && pinned(i) != pinned(j)
            && fixed.len() == 1
        {
            let kind = if phases[if pinned(i) { i } else { j }].kind == q::PhaseKind::Vapor {
                "bubble"
            } else {
                "dew"
            };
            return Some(format!(
                "{prefix}no distinct {kind} point was found at {}: {pair}{distance}; a critical limit near these conditions is one possible, untested explanation",
                fixed[0]
            ));
        }
        let at = if fixed.is_empty() {
            String::new()
        } else {
            format!(" at {}", fixed.join(", "))
        };
        Some(format!(
            "{prefix}{pair}{at}{distance}; the declared split was rejected; Discover() searches other phase sets"
        ))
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
            &mole_fractions(f)?,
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
    fn titrant_names(&self) -> Vec<&str> {
        self.0
            .compiled
            .topology()
            .titrants()
            .iter()
            .map(|t| t.name.as_str())
            .collect()
    }
    #[getter]
    fn titrant_amounts_mol(&self) -> Vec<f64> {
        self.0.titrant_amounts().map(|(_, v)| v).collect()
    }
    #[getter]
    fn solved_feed_mol(&self) -> Option<Vec<f64>> {
        self.0.state.as_ref().map(|a| a.feed.clone())
    }
    #[getter]
    fn condition_values(&self) -> Vec<f64> {
        self.0.conditions.iter().map(|c| c.actual).collect()
    }
    #[getter]
    fn condition_residuals(&self) -> Vec<f64> {
        self.0.conditions.iter().map(|c| c.residual).collect()
    }
    fn condition(&self, py: Python<'_>, descriptor: &Any<'_>) -> Output {
        let c = open_condition(descriptor)?;
        let phase = get!(descriptor, phase, usize);
        let v = run(py, "condition", || self.0.condition(phase, &c))?;
        output!(
            py,
            ConditionEvaluation,
            actual = v.actual,
            raw = v.raw,
            residual = v.residual,
            raw_target_derivative = v.raw_target_derivative
        )
    }
    fn condition_response(
        &self,
        py: Python<'_>,
        open: &CompiledSystem,
        extents: Vec<f64>,
    ) -> Output {
        let r = run(py, "condition_response", || {
            self.0.condition_response(&open.0, &extents)
        })?;
        let matrix = (0..r.matrix.rows())
            .map(|i| r.matrix.row(i).to_vec())
            .collect::<Vec<_>>();
        output!(
            py,
            ClosedResponse,
            matrix = matrix,
            rank = r.rank,
            condition = r.condition,
            closed_condition = r.closed_condition
        )
    }
    #[getter]
    fn pressure_reference(&self) -> Option<usize> {
        self.0.pressure_reference()
    }
    #[getter]
    fn voltage_references(&self) -> Vec<usize> {
        self.0.voltage_references().to_vec()
    }
    #[getter]
    fn confined_charge(&self) -> PyResult<Vec<f64>> {
        if self.0.state.is_none() || self.0.compiled.topology().compartments().is_empty() {
            return Ok(Vec::new());
        }
        self.0.confined_charge().map_err(error)
    }
    fn _local_pressures(&self) -> Vec<f64> {
        self.phases().iter().map(|f| f.pressure).collect()
    }
    fn relative_pressure_pa(&self, phase: usize) -> PyResult<f64> {
        self.0.relative_pressure_pa(phase).map_err(error)
    }
    fn voltage(&self, reference: usize, phase: usize) -> PyResult<Option<f64>> {
        self.0.voltage(reference, phase).map_err(error)
    }
    #[getter]
    fn phase_pressure_closures(&self, py: Python<'_>) -> Output {
        if self.retained_state().is_none() {
            return Vec::<epcsaft_props::density::DensityPressureClosure>::new().view(py);
        }
        let rows = py
            .detach(|| self.0.phase_pressure_closures())
            .map_err(errors::native)?;
        rows.view(py)
    }
    #[getter]
    fn electric_potential_difference_v(&self) -> Option<f64> {
        use epcsaft_core::physical_constants::{GAS_CONSTANT_J_PER_MOL_K, MOLAR_CHARGE_C_PER_MOL};
        let c = &self.0.compiled;
        let [a, b] = self.phases() else { return None };
        if !c.topology().compartments().is_empty() {
            return self.0.voltage(0, 1).ok().flatten();
        }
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
        let declaration = class(py, "_snapshot")?.call1((&self.1,))?;
        if !declaration.is_none() && !self.0.compiled.removed_species().is_empty() {
            // A replay starts on the solved support, including exact inventory zeros.
            let phases = get!(declaration, phases, Vec<Any>);
            for (phase, spec) in phases.iter().zip(self.0.compiled.phases()) {
                phase.setattr("support", &spec.support)?;
                phase.setattr("support_declared", true)?;
                phase.setattr("composition_guess", &spec.composition_guess)?;
            }
            declaration.setattr("phases", phases)?;
        }
        Ok(declaration.unbind())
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
        let mut message = self.base_message();
        if self.0.success
            && self.0.compiled.n_feed().len() == 1
            && self.phase_count() == 2
            && let Ok(closures) = self.0.phase_pressure_closures()
        {
            for (i, closure) in closures
                .iter()
                .enumerate()
                .filter(|(_, c)| !c.requested_tolerance_met)
            {
                let why = if closure.witness.is_some() {
                    "limited by the packing chart"
                } else {
                    "unresolved"
                };
                message.push_str(&format!(
                    "; phase {} pressure closure {why}, residual {} Pa",
                    i + 1,
                    closure.signed_residual_pa
                ));
            }
        }
        for report in [&self.0.vanished_phase_stability, &self.0.recovery_stability]
            .into_iter()
            .flatten()
        {
            message.push_str("; ");
            message.push_str(&report.message);
        }
        message.push_str(&self.0.message_suffix);
        message
    }
    fn base_message(&self) -> String {
        if self.0.success && self.0.converged {
            return "converged".into();
        }
        if let Some(message) = self.topology_message() {
            return message;
        }
        if let Some(minimum) = self
            .0
            .reduced_hessian_equilibrated
            .filter(|_| !self.0.reduced_hessian_ok)
        {
            let verdict = if self.0.unstable {
                "is not positive definite"
            } else {
                "is indeterminate"
            };
            return format!("reduced_hessian_stability {verdict}: equilibrated minimum {minimum}");
        }
        match self.0.failure.as_ref() {
            Some(q::DeclaredError::InvalidInput(detail))
                if matches!(
                    detail.as_str(),
                    "density outside anchored branch" | "density side mismatch"
                ) && self.0.compiled.phases().len() == 1 =>
            {
                format!(
                    "{} branch not admitted: {detail}",
                    if self.0.compiled.phases()[0].kind == q::PhaseKind::Liquid {
                        "liquid"
                    } else {
                        "vapor"
                    }
                )
            }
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
        self.retained_state().map(|a| a.temperature)
    }
    #[getter]
    fn pressure(&self) -> Option<f64> {
        self.retained_state().map(|a| a.pressure)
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
    pub fn mole_fractions(&self) -> PyResult<Vec<f64>> {
        let mut fractions = vec![];
        for phase in self.phases() {
            fractions.extend(mole_fractions(phase)?);
        }
        Ok(fractions)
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
    fn phase_pressures(&self) -> PyResult<Vec<f64>> {
        let Some(m) = self.0.compiled.model().helmholtz() else {
            return Ok(vec![]);
        };
        if self.0.success
            && self.0.compiled.n_feed().len() == 1
            && self.phase_count() == 2
            && let Ok(closures) = self.0.phase_pressure_closures()
        {
            return Ok(closures.iter().map(|c| c.achieved_pressure_pa).collect());
        }
        self.phases()
            .iter()
            .enumerate()
            .map(|(i, f)| {
                let x = mole_fractions(f)?;
                self.temperature()
                    .and_then(|t| m.state_pressure(t, density(f), &x))
                    .ok_or_else(|| EosError::new_err(format!("pressure unavailable for phase {i}")))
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
        if let Some(first) = &self.0.first_numerical_failure {
            return first.view(py);
        }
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
    fn linear_solve_diagnostics(&self, py: Python<'_>) -> Output {
        let Some(d) = &self.0.linear_solve_diagnostics else {
            return Ok(py.None());
        };
        output!(
            py,
            LinearSolveDiagnostics,
            point_kind = "endpoint",
            system = "one_component_two_density_reduction",
            reason = d.reason,
            residual_norm = d.residual_norm,
            evaluation_floor = d.evaluation_floor,
            jacobian_inverse_norm = d.jacobian_inverse_norm,
            condition_estimate = d.condition_estimate,
            forward_error_estimate = d.forward_error_estimate(),
            precision_bits = d.precision_bits,
            refinement_iterations = d.refinement_iterations
        )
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
        let mut records = self.0.state.as_ref().map(ranks).unwrap_or_default();
        records.extend(self.0.rank_records.iter().cloned());
        records.view(py)
    }
    #[getter]
    fn last_rank(&self, py: Python<'_>) -> Output {
        self.0
            .rank_records
            .last()
            .cloned()
            .or_else(|| self.0.state.as_ref().and_then(|a| ranks(a).pop()))
            .view(py)
    }
    #[getter]
    fn coordinates(&self) -> Vec<f64> {
        if self.retained_state().is_some() {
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
            return Ok(self.0.generic_rank.unwrap_or(0));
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
        driver::constraint_weights(&self.0.compiled, at)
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
    fn hydrate_refusal(&self, py: Python<'_>) -> Output {
        match self.hydrate_refusal_kind() {
            Some(kind) => member(py, "HydrateRefusal", kind),
            None => Ok(py.None()),
        }
    }
    #[getter]
    fn vanished_hydrate(&self, py: Python<'_>) -> Output {
        match self.0.vanished_hydrate.as_deref() {
            Some(result) => result.view(py),
            None => Ok(py.None()),
        }
    }
    #[getter]
    pub fn solid_amounts(&self) -> Vec<f64> {
        let r = &self.0;
        if self.retained_state().is_none() {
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
    fn cage_occupancy(&self) -> PyResult<Vec<Option<crate::records::CageOccupancy>>> {
        let r = &self.0;
        let Some(at) = self.retained_state() else {
            return Ok(vec![]);
        };
        (0..r.compiled.solids().len())
            .map(|i| {
                Ok(rows::cage_occupancy(&r.compiled, at, i)
                    .map_err(error)?
                    .map(|v| crate::records::CageOccupancy {
                        empty_fraction: v.cages.iter().map(|m| m.empty_fraction).collect(),
                        theta: v.cages.into_iter().map(|m| m.guest_occupancies).collect(),
                        trapped_guest_moles_per_water: v.trapped_guest_moles_per_water,
                        hydration_number: v.hydration_number,
                        saturation_term: v.saturation_term,
                    }))
            })
            .collect()
    }
    #[getter]
    fn solid_affinity_decades(&self) -> PyResult<Vec<f64>> {
        let r = &self.0;
        let Some(a) = self.retained_state() else {
            return Ok(vec![]);
        };
        (0..r.compiled.solids().len())
            .map(|i| {
                if r.tie_groups().iter().any(|t| t.solid == i) {
                    return Ok(0.);
                }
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
    fn attempts(&self, py: Python<'_>) -> PyResult<Vec<Object>> {
        self.0
            .attempts
            .iter()
            .map(|a| {
                output!(
                    py,
                    DriverAttempt,
                    kind = format!("{:?}", a.kind),
                    origin = format!("{:?}", a.origin),
                    status = a.status.map(|s| format!("{s:?}")),
                    limit = format!("{:?}", a.limit),
                    topology_event = format!("{:?}", a.topology_event),
                    residual_norm = a.residual_norm,
                    failure = a.failure.as_ref().map(cause),
                    iterations = a.work.iterations,
                    evaluations = a.work.evaluations,
                    hessian_calls = a.work.hessian_calls
                )
            })
            .collect()
    }
    #[getter]
    fn attempt(&self, py: Python<'_>) -> Output {
        member(
            py,
            "Attempt",
            &self.0.attempts.last().map_or_else(
                || "Cold".into(),
                |a| {
                    if a.kind == driver::AttemptKind::LiquidSplit {
                        "Newton".into()
                    } else {
                        format!("{:?}", a.kind)
                    }
                },
            ),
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
            .map(|s| {
                let t = s.options.tol;
                BTreeMap::from([
                    ("bound_push".into(), s.bound_push),
                    ("tol".into(), t),
                    ("acceptable_tol".into(), t),
                    ("constr_viol_tol".into(), t),
                    (
                        "dual_inf_tol".into(),
                        dual_tolerance(t, s.options.objective_factor),
                    ),
                ])
            })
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
        let Some(rows) = self
            .0
            .state
            .as_ref()
            .map(|s| &s.standard.reference_diagnostics)
            .filter(|rows| !rows.is_empty())
        else {
            return Ok(Vec::new());
        };
        let constructor = class(py, "NeutralReferenceReactionDiagnostic")?;
        rows.iter()
            .map(|r| {
                output!(
                    py,
                    (constructor),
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
        if self.0.clamped_species.is_empty() {
            return Ok(Vec::new());
        }
        let constructor = class(py, "HeldSpecies")?;
        self.0
            .clamped_species
            .iter()
            .map(|v| {
                output!(
                    py,
                    (constructor),
                    phase = v.phase,
                    species = v.species,
                    fraction = v.fraction,
                    chemical_row = v.affinity,
                    complementarity = v.violation
                )
            })
            .collect()
    }
    pub(super) fn _belongs_to(&self, model: &HelmholtzModel) -> bool {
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
        self.phases()
            .get(i as usize)
            .map_or_else(|| Ok(vec![]), mole_fractions)
    }
    fn identified_phase_states(&self, py: Python<'_>, compiled: &CompiledSystem) -> Output {
        use props::density::{
            DensityBranch as Branch, DensityError, DensityRequest, reported_density_branch,
        };
        if !self.0.success {
            return Vec::<Branch>::new().view(py);
        }
        check(compiled, self)?;
        let mut branches = vec![Branch::Unspecified; self.phases().len()];
        if let Some(m) = self.0.compiled.model().helmholtz() {
            for (i, f) in self.phases().iter().enumerate() {
                let branch = match self.0.compiled.phases()[i].kind {
                    q::PhaseKind::Liquid => Branch::Liquid,
                    q::PhaseKind::Vapor => Branch::Vapor,
                };
                let root = match m.density_root(
                    self.temperature().unwrap(),
                    f.pressure,
                    &mole_fractions(f)?,
                    DensityRequest {
                        branch,
                        sibling: true,
                        ..Default::default()
                    },
                ) {
                    Ok(root) => root,
                    Err(DensityError::Structure(e)) if e.unresolved_pressure_extremum => continue,
                    Err(e) => return Err(errors::density(e)),
                };
                let anchored = std::iter::once(&root)
                    .chain(root.sibling.as_deref())
                    .find(|r| {
                        (r.molar_density / density(f)).ln().abs()
                            <= policy::DENSITY_ANCHOR_LOG_WINDOW.value
                    });
                if let Some(root) = anchored.filter(|r| {
                    r.convergence
                        .criterion
                        .is_some_and(|c| r.convergence.residual <= c.value)
                }) {
                    branches[i] = reported_density_branch(root.density_side());
                }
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
        let state = self.state(phase)?;
        act::phase_caloric(
            &compiled.0,
            &state,
            self.pressure().unwrap(),
            quantity.0,
            basis.0,
            mass,
        )
        .map_err(error)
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
        if matches!(self.0.topology_event, Event::Coalescence(..)) {
            return Err(ParameterError::new_err(
                "coalesced phases have no coexistence enthalpy gap",
            ));
        }
        let phases = compiled.0.phases();
        if phases.get(liquid).map(|p| p.kind) != Some(q::PhaseKind::Liquid)
            || phases.get(vapor).map(|p| p.kind) != Some(q::PhaseKind::Vapor)
        {
            return Err(ParameterError::new_err(
                "unpaired phases: select a liquid and a vapor",
            ));
        }
        if !self.0.success
            || !self.0.requested_tolerance_met
            || self.0.topology_event != Event::None
        {
            return Err(ParameterError::new_err(format!(
                "unqualified coexistence: {}",
                self.message()
            )));
        }
        let l = self.state(liquid)?;
        let v = self.state(vapor)?;
        if !(l.pressure_density_derivative > 0. && v.pressure_density_derivative > 0.) {
            return Err(ParameterError::new_err(
                "unqualified coexistence: nonpositive mechanical slope",
            ));
        }
        let equal = l
            .composition
            .iter()
            .zip(&v.composition)
            .all(|(a, b)| (a - b).abs() <= policy::COMPOSITION_SUM_TOLERANCE.value);
        let pure = l.composition == v.composition
            && l.composition.iter().filter(|&&x| x == 1.).count() == 1;
        let h = |state: &props::State| {
            if equal || matches!(compiled.0.condition(), Some(layout::Condition::Azeotrope)) {
                let value = state.caloric(props::PropertyObservable::ResidualEnthalpy);
                return if mass {
                    state.mass_specific(value)
                } else {
                    value
                }
                .ok_or_else(|| {
                    ParameterError::new_err("missing residual enthalpy or phase molar mass")
                });
            }
            act::phase_caloric(
                &compiled.0,
                state,
                self.pressure().unwrap(),
                props::CaloricQuantity::Enthalpy,
                props::CaloricBasis::Declared,
                mass,
            )
            .map_err(error)
        };
        let gap = h(&v)? - h(&l)?;
        if !gap.is_finite() {
            return Err(ParameterError::new_err(
                "nonfinite coexistence enthalpy gap",
            ));
        }
        output!(
            py,
            CoexistenceEnthalpyGap,
            value = gap,
            temperature = self.temperature(),
            pressure = self.pressure(),
            liquid_composition = self.phase_mole_fractions(liquid as isize)?,
            vapor_composition = self.phase_mole_fractions(vapor as isize)?,
            quantity = if pure {
                "enthalpy of vaporization"
            } else {
                "phase enthalpy difference"
            },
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
named!(
    driver::CageSelection,
    "CageSelection",
    Selected,
    Rejected,
    Undecided,
    SolveFailed
);

#[pyfunction]
fn cage_onsets(
    py: Python<'_>,
    model: &Any<'_>,
    problem: &Any<'_>,
    component_ids: Vec<String>,
) -> Output {
    let m = Model::read(model, component_ids)?;
    let (titrants, compartments) = extensions(problem)?;
    if !titrants.is_empty()
        || !compartments.is_empty()
        || bindings::condition(problem)?.is_some()
        || !problem.getattr("discovery")?.is_none()
        || solid_calorics(problem)?.iter().any(|c| !c.is_empty())
    {
        return Err(ParameterError::new_err(
            "cage onsets require declared fluid phases without extensions, loci or calorics",
        ));
    }
    let top = topology(&m, problem)?;
    let a = inputs(&m, problem)?;
    let results = run(py, "cage_onsets", || driver::cage_onsets(&m.kind, &top, a))?;
    let output = PyList::empty(py);
    for onset in results {
        let c = &onset.result.compiled;
        let name = c.inputs().solids[0].dissolution.name.clone();
        let d = declaration(py, c, onset.result.state.as_ref(), None)?;
        if onset.result.state.is_none() {
            // An unavailable structure has no onset. Preserve the requested
            // intensives even when its empty record needed an in-range standard.
            for key in ["temperature", "pressure"] {
                d.bind(py).setattr(key, problem.getattr(key)?)?;
            }
        }
        let r = report_phases(py, model, wrap(py, onset.result, Some(d))?)?;
        output.append((name, onset.selection.view(py)?, onset.competitors, r))?;
    }
    Ok(output.unbind().into_any())
}

#[pyfunction]
fn linear_solver() -> &'static str {
    "pounce-rs"
}
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    classes!(m, Row, PointEvaluation, CompiledSystem, EquilibriumResult);
    enumeration(m, "HydrateRefusal", "ExcessPhase Classification")?;
    enumeration(
        m,
        "CageSelection",
        "Selected Rejected Undecided SolveFailed",
    )?;
    functions!(
        m,
        compile_problem,
        solve_equilibrium,
        cage_onsets,
        linear_solver
    );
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
            let core = core_module(py)?;
            let bracket = core.getattr("SpinodalBracket")?;
            let brackets = s
                .brackets
                .iter()
                .map(|b| {
                    output!(
                        py,
                        (bracket),
                        lower = b.lower,
                        upper = b.upper,
                        lower_eigenvalue = b.lower_eigenvalue,
                        upper_eigenvalue = b.upper_eigenvalue
                    )
                })
                .collect::<PyResult<Vec<_>>>()?;
            let search = output!(
                py,
                (core.getattr("SpinodalSearch")?),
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
                (core.getattr("SpinodalRecord")?),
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

#[test]
fn prepared_solve_owns_snapshot_and_rechecks_mutations() {
    crate::equilibrium::binding_test(
        cr#"
class ExtendedPhase(PhaseSpec):
    pass
extended = ExtendedPhase()
extended.extra = [extended]
clone = _snapshot(extended)
assert clone is not extended and clone.extra[0] is clone
phase = PhaseSpec()
phase.support = phase.composition_guess = [0]
clone = _snapshot(phase)
assert clone.support is clone.composition_guess and clone.support is not phase.support

model = IdealMoleFraction(["a", "b"], [0, 0])
p = EquilibriumProblem()
p.temperature, p.pressure = FreeValue.fixed(300.), FreeValue.fixed(1e5)
p.feed.values = [1., 1.]
phase = PhaseSpec()
phase.name = "L"
p.phases = [phase]
prepared = compile_problem(model, p, [])
first = solve_equilibrium(model, p, prepared=prepared)
assert first.success and first.coordinates == prepared.solve().coordinates
p.temperature.value = 305.
p.feed.values[0] = 2.
second = solve_equilibrium(model, p, prepared=prepared)
assert second.success and second.temperature == 305.
assert second.coordinates == solve_equilibrium(model, p).coordinates
assert first.declaration.temperature.value == prepared.solve().temperature == 300.
assert first.declaration.feed.values == prepared.solve().declaration.feed.values == [1., 1.]
"#,
    );
}
