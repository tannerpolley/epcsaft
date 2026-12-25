//! Pure-solid boundary declarations and projections.
use super::*;
use crate::records::{ReactionLogPolynomial, SolidSpec};
use eq::pure_solid_loci as loci;

output_enum!(
    stability,
    loci::Stability,
    "LocusStability",
    Stable,
    Metastable,
    Undecided
);
output_enum!(
    closure,
    loci::ClosureStatus,
    "ClosureStatus",
    Met,
    PressurePrecisionLimited,
    Unresolved
);
record!(
    SolidTransition,
    loci::Transition,
    [delta_h, delta_s, delta_v, dp_dt]
);

impl View for loci::PhaseClosure {
    fn view(&self, py: Python<'_>) -> Output {
        output!(
            py,
            PhaseClosure,
            density = self.density,
            closure = self.closure.view(py)?,
            status = self.status().view(py)?
        )
    }
}
impl View for loci::LocusPoint {
    fn view(&self, py: Python<'_>) -> Output {
        output!(
            py,
            LocusPoint,
            transition = self.transition.view(py)?,
            stability = self.stability.view(py)?,
            closure = self.closure.view(py)?
        )
    }
}

#[pyfunction]
fn fusion_log_k_law(
    py: Python<'_>,
    t_m: f64,
    p_m: f64,
    delta_h_m: f64,
    delta_cp: f64,
    molar_volume: f64,
    temperature_range: [f64; 2],
) -> PyResult<ReactionLogPolynomial> {
    let data = loci::FusionData {
        t_m,
        p_m,
        delta_h_m,
        delta_cp,
        molar_volume,
        temperature_range,
    };
    run(py, "fusion_log_k_law", || loci::fusion_log_k_law(&data)).map(|law| polynomial(&law))
}

#[pyclass(module = "epcsaft._core", frozen)]
struct TriplePoint {
    point: loci::TriplePoint,
    work: driver::Work,
    #[pyo3(get)]
    domain_violations: Object,
}
#[pymethods]
impl TriplePoint {
    #[getter]
    fn central(&self, py: Python<'_>) -> Output {
        wrap_state(py, &self.point.central, None)
    }
    #[getter]
    fn temperature(&self) -> f64 {
        self.point.temperature
    }
    #[getter]
    fn pressure(&self) -> f64 {
        self.point.pressure
    }
    #[getter]
    fn melting(&self, py: Python<'_>) -> Output {
        self.point.melting.view(py)
    }
    #[getter]
    fn sublimation(&self, py: Python<'_>) -> Output {
        self.point.sublimation.view(py)
    }
    #[getter]
    fn closures(&self, py: Python<'_>) -> Output {
        self.point.closures.view(py)
    }
    #[getter]
    fn work(&self, py: Python<'_>) -> Output {
        self.work.view(py)
    }
}
fn intervals(s: &SolidSpec) -> Vec<props::ideal::Interval> {
    s.calorics
        .iter()
        .map(props::ideal::Interval::from)
        .collect()
}

#[pyfunction(signature=(model,spec,t_guess=None,*,options=None))]
fn triple_point(
    py: Python<'_>,
    model: &HelmholtzModel,
    spec: SolidSpec,
    t_guess: Option<f64>,
    options: Option<&Any<'_>>,
) -> Output {
    let calorics = intervals(&spec);
    let spec = solid(spec)?;
    let limits = work_limits(options)?;
    let (point, work) = run(py, "triple_point", || {
        let mut w = DriverLimits::new(&limits);
        let point = loci::triple_point(
            &mut PounceBackend,
            &model.inner,
            loci::LocusSolid {
                spec: &spec,
                calorics: &calorics,
            },
            t_guess,
            &mut w,
        )?;
        Ok((point, w.budget_spent()))
    })?;
    let mut domains = Domains::new(model);
    domains.state(&point.central, None)?;
    let value = TriplePoint {
        point,
        work,
        domain_violations: domains.since(py, (0, 0))?,
    };
    domains.finish(py, value.into_py_any(py)?)
}

fn line(
    py: Python<'_>,
    model: &HelmholtzModel,
    spec: SolidSpec,
    start: &Any<'_>,
    options: &Any<'_>,
    melt: bool,
) -> Output {
    let calorics = intervals(&spec);
    let spec = solid(spec)?;
    let seed = if let Ok(tp) = start.cast::<TriplePoint>() {
        loci::LocusStart::Triple(&tp.get().point)
    } else {
        let (t, p) = start.extract()?;
        loci::LocusStart::Guess { t, p }
    };
    let a = options.getattr("arc")?;
    let mut arc = arc_options(&a, layout::Coordinate::Pressure)?;
    arc.straddle = false;
    if let Some((k, v)) = get!(options, target, Option<(String, f64)>) {
        arc.target = Some((axis(&k)?, v));
    }
    let limits = work_limits(
        get!(options, work_limits, Option<Any>)
            .or(get!(a, work_limits, Option<Any>))
            .as_ref(),
    )?;
    let name = if melt {
        "melting_line"
    } else {
        "sublimation_line"
    };
    let (out, work) = run(py, name, || {
        let mut w = DriverLimits::new(&limits);
        let mut out = loci::PureSolidPath::default();
        let trace = if melt {
            loci::melting_line
        } else {
            loci::sublimation_line
        };
        trace(
            &mut PounceBackend,
            &model.inner,
            loci::LocusSolid {
                spec: &spec,
                calorics: &calorics,
            },
            seed,
            &arc,
            &mut w,
            &mut out,
        )?;
        Ok((out, w.budget_spent()))
    })?;
    let mut domains = Domains::new(model);
    let path = paths::segment_view(
        py,
        eq::SegmentResult {
            path: out.path,
            ..Default::default()
        },
        work,
        None,
        &mut domains,
        false,
    )?;
    let end = match out.end {
        loci::LocusEnd::Stop(stop) => stop.view(py)?,
        loci::LocusEnd::ReferenceUnavailable {
            bracket,
            status,
            cause,
        } => output!(
            py,
            ReferenceUnavailable,
            bracket = bracket,
            status = status.view(py)?,
            cause = cause.view(py)?
        )?,
    };
    let value = output!(
        py,
        PureSolidPath,
        path = path,
        points = out.points.view(py)?,
        end = end,
        domain_violations = domains.since(py, (0, 0))?
    )?;
    domains.finish(py, value)
}

#[pyfunction]
fn melting_line(
    py: Python<'_>,
    model: &HelmholtzModel,
    spec: SolidSpec,
    start: &Any<'_>,
    options: &Any<'_>,
) -> Output {
    line(py, model, spec, start, options, true)
}
#[pyfunction]
fn sublimation_line(
    py: Python<'_>,
    model: &HelmholtzModel,
    spec: SolidSpec,
    start: &Any<'_>,
    options: &Any<'_>,
) -> Output {
    line(py, model, spec, start, options, false)
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    stability(m)?;
    closure(m)?;
    m.add_class::<SolidTransition>()?;
    m.add_class::<TriplePoint>()?;
    functions!(
        m,
        fusion_log_k_law,
        triple_point,
        melting_line,
        sublimation_line
    );
    Ok(())
}
