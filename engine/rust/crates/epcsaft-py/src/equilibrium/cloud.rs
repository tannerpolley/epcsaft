//! Discrete mass-lever sections. The native builder owns every correction.
use super::*;
use eq::cloud_shadow as cs;

impl View for cs::PolymerPhase {
    fn view(&self, py: Python<'_>) -> Output {
        output!(
            py,
            PolymerPhase,
            xi = self.xi,
            polymer_mass_fractions = &self.polymer_mass_fractions,
            mn = self.mn,
            mw = self.mw,
            dispersity = self.dispersity
        )
    }
}
impl View for cs::CloudPoint {
    fn view(&self, py: Python<'_>) -> Output {
        output!(
            py,
            CloudPoint,
            temperature = self.temperature,
            pressure = self.pressure,
            feed = self.feed.view(py)?,
            shadow = self.shadow.view(py)?
        )
    }
}
impl View for cs::LeanBound {
    fn view(&self, py: Python<'_>) -> Output {
        output!(
            py,
            LeanBound,
            phase = self.phase,
            species = self.species,
            ln_x = self.ln_x,
            bound = self.bound,
            required = self.required,
            residual = self.residual
        )
    }
}

fn arm(py: Python<'_>, a: cs::CloudArm, domains: &mut Domains<'_>) -> Output {
    // Only the curve owns aggregate work, including passage and junction solves.
    let mut work = driver::Work::default();
    for entry in &a.trace.path.arc.log {
        work.attempts += entry.work.attempts;
        work.iterations += entry.work.iterations;
        work.evaluations += entry.work.evaluations;
        work.hessian_calls += entry.work.hessian_calls;
    }
    let seed = output!(
        py,
        CloudSeed,
        xi = a.seed.xi,
        state = a.seed.state.view(py)?
    )?;
    output!(
        py,
        CloudArm,
        seed = seed,
        trace = paths::segment_view(py, a.trace, work, None, domains, true)?,
        points = a.points.view(py)?,
        thresholds = a.thresholds.view(py)?,
        lean = a.lean.view(py)?,
        incident = a.incident,
        duplicate_of = a.duplicate_of
    )
}

fn curve(py: Python<'_>, model: &HelmholtzModel, c: cs::CloudCurve) -> Output {
    let mut domains = Domains::new(model);
    let arms = c
        .arms
        .into_iter()
        .map(|a| arm(py, a, &mut domains))
        .collect::<PyResult<Vec<_>>>()?;
    // Points and thresholds refer to trace rows. Count only the additional correctors here.
    let mut state = |r: &driver::EquilibriumResult| {
        domains.state(r, None)?;
        wrap_state(py, r, None)
    };
    let critical = c
        .critical
        .iter()
        .map(|p| {
            output!(
                py,
                CriticalPassage,
                from_arm = p.from,
                critical = state(&p.critical)?,
                xi = p.xi,
                far = p.far.as_ref().map(&mut state).transpose()?,
                to = p.to
            )
        })
        .collect::<PyResult<Vec<_>>>()?;
    let junctions = c
        .junctions
        .iter()
        .map(state)
        .collect::<PyResult<Vec<_>>>()?;
    output!(
        py,
        CloudCurve,
        arms = arms,
        critical = critical,
        junctions = junctions,
        failures = c.failures.view(py)?,
        exhausted = c.exhausted.view(py)?,
        work = c.work.view(py)?,
        domain_violations = solve::warn_domains(py, &domains.rows)?
    )
}

#[pyfunction(signature=(model,solvent,polymer,t,p,seeds,options))]
fn cloud_shadow_curve(
    py: Python<'_>,
    model: &HelmholtzModel,
    solvent: Vec<f64>,
    polymer: Vec<f64>,
    t: Option<f64>,
    p: Option<f64>,
    seeds: Vec<Any<'_>>,
    options: &Any<'_>,
) -> Output {
    let fixed = diagrams::fixed(t, p, false)?;
    let lever = cs::MassLever::new(&model.inner, &solvent, &polymer).map_err(error)?;
    let a = options.getattr("arc")?;
    let defaults = class(py, "CloudOptions")?.call0()?.getattr("arc")?;
    let controls = class(py, "CloudOptions")?
        .getattr("_fixed_controls")?
        .extract::<Vec<String>>()?;
    for key in controls.iter().map(String::as_str) {
        if a.hasattr(key)?
            && (!defaults.hasattr(key)? || !a.getattr(key)?.eq(defaults.getattr(key)?)?)
        {
            return Err(ParameterError::new_err(format!(
                "cloud_shadow_curve does not support arc.{key}"
            )));
        }
    }
    let o = cs::CloudOptions {
        arc: arc_options(&a, layout::Coordinate::Lever(0))?,
        xi: get!(options, xi, Vec<f64>)
            .try_into()
            .map_err(|_| ParameterError::new_err("expected two xi bounds"))?,
        monitor: monitor(options, model.inner.parameters().component_count())?,
        max_branches: get!(options, max_branches),
    };
    let limits = work_limits(get!(options, work_limits, Option<Any>).as_ref())?;
    let seeds = seeds
        .iter()
        .map(|s| {
            Ok(cs::CloudSeed {
                xi: get!(s, xi),
                state: diagrams::seed(&s.getattr("state")?)?,
            })
        })
        .collect::<PyResult<Vec<_>>>()?;
    let (out, result) = run(py, "cloud_shadow_curve", || {
        let mut out = cs::CloudCurve::default();
        let result = cs::cloud_shadow_curve(
            &mut PounceBackend,
            &model.inner,
            &lever,
            fixed,
            &seeds,
            &o,
            &mut DriverLimits::new(&limits),
            &mut out,
        );
        Ok((out, result))
    })?;
    let value = curve(py, model, out)?;
    if let Err(e) = result {
        let exception = error(e);
        exception.value(py).setattr("curve", value)?;
        return Err(exception);
    }
    Ok(value)
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(cloud_shadow_curve, m)?)
}
