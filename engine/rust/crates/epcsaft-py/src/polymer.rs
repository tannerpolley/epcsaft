//! Declarations and result views for native polymer materialization.
use super::*;
use parameters::ParameterDocument;
use props::surface::polymer::{self as native, Distribution::*, Measure};

fn distribution(kind: &str, fields: &Bound<'_, PyDict>) -> PyResult<native::Distribution> {
    let get = |key: &str| {
        fields
            .get_item(key)?
            .ok_or_else(|| errors::ParameterError::new_err(format!("missing {key}")))
    };
    let nodes = || get("nodes")?.extract::<usize>();
    let number = |key: &str| get(key)?.extract::<f64>();
    Ok(match kind {
        "Single" => Single {
            mass: number("mass")?,
        },
        "SchulzFlory" => SchulzFlory {
            mn: number("mn")?,
            nodes: nodes()?,
        },
        "GeometricSchulzFlory" => GeometricSchulzFlory,
        "SchulzZimm" => SchulzZimm {
            mn: number("mn")?,
            dispersity: number("dispersity")?,
            nodes: nodes()?,
        },
        "LogNormal" => LogNormal {
            median: number("median")?,
            form: match get("form")?.extract::<Option<String>>()?.as_deref() {
                Some("number") => Measure::Number,
                Some("weight") => Measure::Weight,
                _ => {
                    return Err(errors::ParameterError::new_err(
                        "log-normal median requires number or weight measure",
                    ));
                }
            },
            sigma: number("sigma")?,
            nodes: nodes()?,
        },
        "Wesslau" => Wesslau {
            median: number("median")?,
            beta: number("beta")?,
            nodes: nodes()?,
        },
        _ => {
            return Err(errors::ParameterError::new_err(
                "unknown polymer distribution",
            ));
        }
    })
}
type Diagnostics = (f64, f64, Option<f64>, f64, f64, f64);
type Support = (
    Vec<f64>,
    Vec<f64>,
    Vec<f64>,
    (f64, f64, f64, f64),
    Option<Diagnostics>,
);
fn support(q: native::NumberDistribution) -> Support {
    let m = q.moments;
    (
        q.masses,
        q.x,
        q.w,
        (m.sum_x, m.mn, m.mw, m.mz),
        q.spectrum.map(|s| {
            (
                s.relative_residual,
                s.orthogonality,
                s.min_gap,
                s.smallest_mass,
                s.mass_error,
                s.tail_sensitivity,
            )
        }),
    )
}
#[pyfunction]
fn polymer_quadrature(kind: &str, fields: &Bound<'_, PyDict>) -> PyResult<Support> {
    native::quadrature(&distribution(kind, fields)?)
        .map(support)
        .map_err(errors::native)
}
#[pyfunction]
#[pyo3(signature=(template,parent,mass_unit,segments_per_mass,repeat_mass,kind,fields))]
fn build_polymer(
    template: ParameterDocument,
    parent: String,
    mass_unit: String,
    segments_per_mass: Option<(f64, String)>,
    repeat_mass: Option<f64>,
    kind: &str,
    fields: &Bound<'_, PyDict>,
) -> PyResult<(ParameterDocument, Support, Support)> {
    let spec = native::PolymerSpec {
        template: template.into(),
        parent,
        mass_unit,
        segments_per_mass,
        repeat_mass,
    };
    let result =
        native::build_polymer(&spec, &distribution(kind, fields)?).map_err(errors::native)?;
    Ok((
        result.document.into(),
        support(result.original),
        support(result.nodes),
    ))
}
#[pyfunction]
#[pyo3(signature=(parent,m,rows,bonds,associating_row))]
fn build_copolymer(
    parent: ParameterDocument,
    m: f64,
    rows: Vec<(String, f64, f64, f64)>,
    bonds: Vec<(String, String, f64)>,
    associating_row: Option<String>,
) -> PyResult<(ParameterDocument, Vec<String>)> {
    let spec = native::CopolymerSpec {
        parent: parent.into(),
        m,
        associating_row,
        rows: rows
            .into_iter()
            .map(
                |(id, z, sigma_angstrom, epsilon_over_k)| native::SegmentFraction {
                    id,
                    z,
                    sigma_angstrom,
                    epsilon_over_k,
                },
            )
            .collect(),
        bonds: bonds
            .into_iter()
            .map(|(first, second, fraction)| native::BondFraction {
                first,
                second,
                fraction,
            })
            .collect(),
    };
    let result = native::build_copolymer(&spec).map_err(errors::native)?;
    Ok((result.document.into(), result.row_ids))
}
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    functions!(m, polymer_quadrature, build_polymer, build_copolymer);
    Ok(())
}
