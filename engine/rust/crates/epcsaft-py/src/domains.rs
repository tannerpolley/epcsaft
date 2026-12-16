//! Packet advisory bounds never change the native property calculation.
use super::*;
use epcsaft_core::parameters::{OrientationLaw, local_field_permittivity};
use errors::ParameterError;
use parameters::Parameters;
use props::surface as s;
named!(s::DomainLimit, "DomainLimit", Minimum, Maximum);
named!(
    s::DomainQuantity,
    "DomainQuantity",
    SoluteMolality,
    IonicStrength,
    IonMoleFraction,
    Temperature,
    Pressure
);

#[pyclass(module = "epcsaft._core", from_py_object)]
#[derive(Clone)]
struct DomainBound(s::DomainBound);
#[pymethods]
impl DomainBound {
    #[new]
    fn new(
        packet: String,
        domain_id: String,
        solute: String,
        unit: String,
        quantity: Arg<s::DomainQuantity>,
        limit: Arg<s::DomainLimit>,
        solvent: usize,
        solutes: Vec<usize>,
        bound: f64,
    ) -> Self {
        Self(s::DomainBound {
            packet,
            domain_id,
            solute,
            unit,
            quantity: quantity.0,
            limit: limit.0,
            solvent,
            solutes,
            bound,
        })
    }
}
#[pyclass(module = "epcsaft._core")]
pub struct DomainBounds(pub s::DomainBounds);
record!(OutsideDomain,s::OutsideDomain,[packet,domain_id,unit,solute,value,bound,row,phase]
    #[getter] fn variable(&self)->&'static str {self.0.quantity}
    #[getter] fn side(&self)->&'static str {self.0.sense}
);
fn inputs(p: &epcsaft_core::Parameters) -> s::DomainParameters<'_> {
    let f = &p.fixed;
    s::DomainParameters {
        charge_number: &f.charge_number,
        molar_mass_kg_per_mol: &f.molar_mass_kg_per_mol,
        local_field_permittivity: local_field_permittivity(f.permittivity_form),
        has_iapws_r897_orientation: f
            .local_field_orientation_law
            .contains(&OrientationLaw::WaterReference),
    }
}
#[pyfunction]
fn admit_domains(parameters: &Parameters, bounds: Vec<DomainBound>) -> PyResult<DomainBounds> {
    s::admit_domains(
        inputs(&parameters.0),
        bounds.into_iter().map(|v| v.0).collect(),
    )
    .map(DomainBounds)
    .map_err(ParameterError::new_err)
}
#[pyfunction(signature=(parameters,bounds,x,temperature=None,pressure=None))]
fn outside_domains(
    py: Python<'_>,
    parameters: &Parameters,
    bounds: Option<&DomainBounds>,
    x: Vec<f64>,
    temperature: Option<f64>,
    pressure: Option<f64>,
) -> Output {
    let mut rows = vec![];
    s::outside_domains(
        &mut rows,
        inputs(&parameters.0),
        bounds.map(|b| &b.0),
        s::DomainPoint {
            composition: &x,
            temperature,
            pressure,
            validate_composition: true,
            ..Default::default()
        },
    )
    .map_err(ParameterError::new_err)?;
    rows.view(py)
}
pub fn violations(obj: &Bound<'_, PyAny>) -> Output {
    Ok(obj
        .getattr("__dict__")?
        .call_method1("get", ("_domain_violations",))?
        .unbind())
}
pub fn report<'a>(
    py: Python<'_>,
    m: &model::HelmholtzModel,
    value: Object,
    points: impl IntoIterator<Item = (usize, &'a [f64], f64, Option<f64>)>,
) -> Output {
    if let Some(bounds) = &m.bounds {
        let mut rows = vec![];
        for (row, composition, t, pressure) in points {
            s::outside_domains(
                &mut rows,
                inputs(m.inner.parameters()),
                Some(bounds),
                s::DomainPoint {
                    composition,
                    temperature: Some(t),
                    pressure,
                    row,
                    ..Default::default()
                },
            )
            .map_err(ParameterError::new_err)?;
        }
        if !rows.is_empty() {
            let rows = rows.view(py)?;
            if let Ok(items) = value.bind(py).cast::<PyList>() {
                for item in items.iter() {
                    item.setattr("_domain_violations", &rows)?;
                }
            } else {
                value.setattr(py, "_domain_violations", &rows)?;
            }
            py.import("epcsaft.parameters")?
                .call_method1("_warn_domains", (rows,))?;
        }
    }
    Ok(value)
}
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    enumeration(
        m,
        "DomainQuantity",
        "SoluteMolality IonicStrength IonMoleFraction Temperature Pressure",
    )?;
    enumeration(m, "DomainLimit", "Minimum Maximum")?;
    classes!(m, DomainBound, DomainBounds, OutsideDomain);
    functions!(m, admit_domains, outside_domains);
    Ok(())
}
