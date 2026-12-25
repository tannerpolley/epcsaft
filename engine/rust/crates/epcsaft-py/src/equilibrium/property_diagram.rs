//! Fixed-feed property curves and native equilibrium readback.
use super::*;
use eq::{FixedSection, property_diagram as pd};
use pd::{PropertyLine, PropertyQuantity};

named!(
    PropertyQuantity,
    "PropertyQuantity",
    MolarVolume,
    Enthalpy,
    Entropy
);
output_enum!(
    status,
    pd::LineStatus,
    "LineStatus",
    NotStarted,
    Complete,
    Partial,
    Refused
);

impl View for pd::PropertyPhase {
    fn view(&self, py: Python<'_>) -> Output {
        output!(
            py,
            PropertyPhase,
            kind = self.kind.view(py)?,
            fraction = self.fraction,
            state = self.state.view(py)?,
            composition = self.state.composition.clone()
        )
    }
}

#[pyclass(module = "epcsaft._core", frozen)]
struct PropertyPoint(pd::PropertyPoint);

#[pymethods]
impl PropertyPoint {
    #[getter]
    fn temperature(&self) -> f64 {
        self.0.temperature
    }
    #[getter]
    fn pressure(&self) -> f64 {
        self.0.pressure
    }
    #[getter]
    fn phases(&self, py: Python<'_>) -> Output {
        self.0.phases.view(py)
    }
    #[getter]
    fn feed_phase(&self) -> Option<usize> {
        self.0.feed_phase
    }
    fn phase(&self, py: Python<'_>, kind: Arg<q::PhaseKind>) -> Output {
        self.0.phase(kind.0).map_err(error)?.view(py)
    }
    fn molar_mass(&self) -> PyResult<f64> {
        self.0.molar_mass().map_err(error)
    }
    #[pyo3(signature=(quantity, *, basis=None, mass=false))]
    fn bulk(
        &self,
        quantity: Arg<PropertyQuantity>,
        basis: Option<Arg<props::CaloricBasis>>,
        mass: bool,
    ) -> PyResult<f64> {
        self.0
            .bulk(
                quantity.0,
                basis.map_or(props::CaloricBasis::Declared, |b| b.0),
                mass,
            )
            .map_err(error)
    }
    fn vapor_mole_fraction(&self) -> f64 {
        self.0.vapor_mole_fraction()
    }
    fn vapor_mass_fraction(&self) -> PyResult<f64> {
        self.0.vapor_mass_fraction().map_err(error)
    }
}

#[pyfunction]
fn property_point(result: &EquilibriumResult) -> PyResult<PropertyPoint> {
    let compiled = &result.0.compiled;
    if !compiled.solids().is_empty() {
        let names = compiled
            .inputs()
            .solids
            .iter()
            .map(|solid| solid.dissolution.name.as_str())
            .collect::<Vec<_>>()
            .join(", ");
        return Err(error(q::DeclaredError::RefusedOperation {
            operation: q::RefusedOperation::SolvedStateAction,
            detail: format!(
                "property_point requires a fluid-only result without solids (declared: {names})"
            ),
        }));
    }
    pd::PropertyPoint::from_result(&result.0)
        .map(PropertyPoint)
        .map_err(error)
}

fn section(t: Option<f64>, p: Option<f64>) -> PyResult<FixedSection> {
    match (t, p) {
        (Some(t), None) => Ok(FixedSection::Temperature(t)),
        (None, Some(p)) => Ok(FixedSection::Pressure(p)),
        _ => Err(ParameterError::new_err("fix exactly one of T or P")),
    }
}

fn line(o: &Any<'_>) -> PyResult<PropertyLine> {
    let py = o.py();
    Ok(if o.is_instance(&class(py, "Homogeneous")?)? {
        let pressure = get!(o, pressure, Option<Vec<f64>>);
        let density = get!(o, molar_density, Option<Vec<f64>>);
        let (input, at_pressure) = match (pressure, density) {
            (Some(p), None) => (p, true),
            (None, Some(d)) => (d, false),
            _ => return Err(ParameterError::new_err("supply pressure or molar_density")),
        };
        PropertyLine::Homogeneous {
            temperature: get!(o, temperature),
            input,
            at_pressure,
            branch: get!(o, branch, Arg<props::density::DensityBranch>).0,
        }
    } else if o.is_instance(&class(py, "Saturation")?)? {
        PropertyLine::Saturation(section(get!(o, T), get!(o, P))?)
    } else if o.is_instance(&class(py, "Lever")?)? {
        PropertyLine::Lever {
            quantity: get!(o, quantity, Arg<PropertyQuantity>).0,
            value: get!(o, value),
        }
    } else if o.is_instance(&class(py, "Quality")?)? {
        PropertyLine::Quality(get!(o, beta))
    } else {
        return Err(PyTypeError::new_err("unknown property isoline"));
    })
}

fn split(point: Native<pd::PropertyPoint>) -> (Option<PropertyPoint>, Option<String>) {
    match point {
        Ok(p) => (Some(PropertyPoint(p)), None),
        Err(e) => (None, Some(error(e).to_string())),
    }
}

fn curve(py: Python<'_>, c: pd::PropertyCurve, domains: &mut Domains<'_>, derived: bool) -> Output {
    let mark = domains.mark();
    // Traces are checked by segment_view and derived lines reuse the dome.
    if !derived && domains.model.bounds.is_some() && c.path.states.is_empty() {
        for entry in &c.points {
            let Ok(p) = entry else {
                domains.skip();
                continue;
            };
            let x: Vec<_> = p
                .phases
                .iter()
                .flat_map(|f| f.state.composition.iter().copied())
                .collect();
            domains.phases(&x, p.temperature, p.phases.iter().map(|f| f.state.pressure))?;
        }
    }
    let path = paths::segment_view(
        py,
        eq::SegmentResult {
            path: c.path,
            ..Default::default()
        },
        c.work,
        None,
        domains,
        true,
    )?;
    let (points, failures): (Vec<_>, Vec<_>) = c.points.into_iter().map(split).unzip();
    let (critical, critical_failure) = c.critical.map(split).unwrap_or_default();
    output!(
        py,
        PropertyCurve,
        points = points,
        point_failures = failures,
        path = path,
        domain_violations = if derived {
            py.None()
        } else {
            domains.since(py, mark)?
        },
        critical = critical,
        critical_failure = critical_failure,
        status = c.status.view(py)?,
        failure = c.failure.map(|e| error(e).to_string()),
        exhausted = c.exhausted.view(py)?,
        work = c.work.view(py)?
    )
}

#[pyfunction(signature=(model,feed,t,p,guess,isolines,options))]
fn property_diagram(
    py: Python<'_>,
    model: &HelmholtzModel,
    feed: Vec<f64>,
    t: Option<f64>,
    p: Option<f64>,
    guess: Option<f64>,
    isolines: Vec<Any<'_>>,
    options: &Any<'_>,
) -> Output {
    let start = section(t, p)?;
    let a = options.getattr("arc")?;
    for control in [
        "monitor",
        "event_policy",
        "temperature_bounds",
        "pressure_bounds",
    ] {
        if (feed.len() == 1 || !control.ends_with("_bounds")) && !a.getattr(control)?.is_none() {
            return Err(ParameterError::new_err(format!(
                "property_diagram does not support arc.{control} for this model"
            )));
        }
    }
    let mut arc = arc_options(
        &a,
        if t.is_some() {
            layout::Coordinate::Temperature
        } else {
            layout::Coordinate::Pressure
        },
    )?;
    if let Some((k, v)) = get!(options, target, Option<(String, f64)>) {
        arc.target = Some((axis(&k)?, v));
    }
    let limits = get!(options, work_limits, Option<Any>).or(get!(a, work_limits, Option<Any>));
    let limits = work_limits(limits.as_ref())?;
    let request = pd::PropertyRequest {
        discovery: stability::read(
            get!(options, discovery, Option<Any>).as_ref(),
            model.inner.parameters().component_count(),
        )?,
        feed,
        start,
        guess,
        arc,
        lines: isolines.iter().map(line).collect::<PyResult<_>>()?,
    };
    let (d, result) = run(py, "property_diagram", || {
        let mut out = pd::PropertyDiagram::default();
        let result = pd::property_diagram(
            &mut PounceBackend,
            &model.inner,
            &request,
            &mut DriverLimits::new(&limits),
            &mut out,
        );
        Ok((out, result))
    })?;
    let mut domains = Domains::new(model);
    let dome = curve(py, d.dome, &mut domains, false)?;
    let lines = d
        .lines
        .into_iter()
        .zip(&request.lines)
        .map(|(c, line)| {
            let derived = matches!(line, PropertyLine::Lever { .. })
                || (request.feed.len() == 1 && matches!(line, PropertyLine::Quality(_)));
            curve(py, c, &mut domains, derived)
        })
        .collect::<PyResult<Vec<_>>>()?;
    let violations = solve::warn_domains(py, &domains.rows)?;
    let diagram = output!(
        py,
        PropertyDiagram,
        dome = dome,
        lines = lines,
        work = d.work.view(py)?,
        domain_violations = violations
    )?;
    // Preflight and driver errors retain the native work ledger and any admitted prefix.
    if let Err(e) = result {
        let exception = error(e);
        exception.value(py).setattr("diagram", diagram)?;
        return Err(exception);
    }
    Ok(diagram)
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    enumeration(m, "PropertyQuantity", "MolarVolume Enthalpy Entropy")?;
    status(m)?;
    m.add_class::<PropertyPoint>()?;
    m.add_function(wrap_pyfunction!(property_point, m)?)?;
    m.add_function(wrap_pyfunction!(self::property_diagram, m)?)
}
