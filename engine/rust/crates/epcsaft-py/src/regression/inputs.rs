use super::*;

pub fn list<T>(
    obj: &Any<'_>,
    key: &str,
    mut convert: impl FnMut(&Any<'_>) -> PyResult<T>,
) -> PyResult<Vec<T>> {
    if !obj.hasattr(key)? {
        return Ok(vec![]);
    }
    obj.getattr(key)?
        .try_iter()?
        .map(|x| convert(&x?))
        .collect()
}
fn optional<T>(
    obj: &Any<'_>,
    key: &str,
    convert: impl FnOnce(&Any<'_>) -> PyResult<T>,
) -> PyResult<Option<T>> {
    if !obj.hasattr(key)? {
        return Ok(None);
    }
    let item = obj.getattr(key)?;
    if item.is_none() {
        Ok(None)
    } else {
        convert(&item).map(Some)
    }
}
pub fn law(o: &Any<'_>) -> PyResult<c::ReactionLogPolynomial> {
    Ok(read!(
        o,
        c::ReactionLogPolynomial,
        [
            a,
            b,
            c,
            d,
            e,
            f,
            reference_temperature,
            temperature_min,
            temperature_max,
            standard_state_id
        ]
    ))
}
pub fn laws(o: Option<&Any<'_>>) -> PyResult<c::CalibrationLaws> {
    let Some(o) = o else {
        return Ok(Default::default());
    };
    o.call_method0("items")?
        .try_iter()?
        .map(|pair| {
            let (key, v) = pair?.extract::<(String, Any)>()?;
            Ok((key, law(&v)?))
        })
        .collect()
}
fn targets(o: &Any<'_>) -> PyResult<Vec<c::CoordinateTarget>> {
    o.try_iter()?
        .map(|x| {
            let x = x?;
            Ok(read!(
                x,
                c::CoordinateTarget,
                [indices, coefficient],
                family = get!(x, family, Arg<c::ParameterFamily>).0
            ))
        })
        .collect()
}
fn chart(o: &Any<'_>) -> PyResult<c::CoordinateSet> {
    let items = if o.hasattr("coordinates")? {
        o.getattr("coordinates")?
    } else {
        o.clone()
    };
    let coordinates = items
        .try_iter()?
        .map(|x| {
            let x = x?;
            Ok(read!(
                x,
                c::Coordinate,
                [origin, scale, lower, upper],
                targets = targets(&x.getattr("targets")?)?,
                reaction = optional(&x, "reaction", |r| Ok(read!(
                    r,
                    c::ReactionCoordinate,
                    [name, pivot_temperature, log_shifts],
                    coefficient = get!(r, coefficient, Arg<c::ReactionCoefficient>).0
                )))?
            ))
        })
        .collect::<PyResult<_>>()?;
    Ok(c::CoordinateSet {
        coordinates,
        dense: optional(o, "dense", |d| {
            Ok(read!(
                d,
                c::DenseAffineBlock,
                [offset, matrix],
                targets = targets(&d.getattr("targets")?)?
            ))
        })?,
    })
}
fn problem(m: &decl::Model, o: &Any<'_>) -> PyResult<eq::DeclaredProblem> {
    eq::DeclaredProblem::new(decl::topology(m, o)?, decl::inputs(m, o)?).map_err(equilibrium::error)
}
pub fn observation(m: &decl::Model, o: &Any<'_>) -> PyResult<obs::Observation> {
    let declaration = |key| -> PyResult<_> {
        let v = o.getattr(key)?;
        if v.is_none() || v.getattr("phases")?.is_empty()? {
            return Ok(None);
        }
        problem(m, &v).map(Some)
    };
    let options = stability::read(Some(&o.getattr("stability_options")?), m.species.len())?;
    let log_terms = get!(o, log_terms, Vec<(f64, Any)>)
        .iter()
        .map(|(factor, t)| Ok((*factor, observation(m, t)?)))
        .collect::<PyResult<_>>()?;
    let countercurrent = optional(o, "countercurrent", |x| {
        Ok(read!(
            x,
            obs::Countercurrent,
            [
                fixed_feeds,
                aqueous_transfer,
                organic_transfer,
                volume_m3,
                link_tolerance,
                max_sweeps
            ],
            stages = list(x, "stages", |v| problem(m, v))?
        ))
    })?;
    let kind = get!(o, kind, Arg<obs::ObservationKind>).0;
    // Direct ln K rows may be evaluated outside a correlation's interval.
    // Preserve that domain refusal for the trial, including design candidates.
    let declared = o.getattr("problem")?;
    let mut temperature = get!(o, temperature, f64);
    let mut law_only = false;
    if kind == obs::ObservationKind::LogEquilibriumConstant
        && !declared.getattr("phases")?.is_empty()?
    {
        let a = decl::inputs(m, &declared)?;
        let name = get!(o, reaction, String);
        if let eq::Intensive::Fixed(t) = a.specification.temperature
            && a.reactions.iter().any(|v| {
                v.name == name
                    && matches!(
                        &v.law, eq::ReactionLaw::Correlation(c)
                        if !(c.temperature_min..=c.temperature_max).contains(&t)
                    )
            })
        {
            temperature = t;
            law_only = true;
        }
    }
    let problem = if law_only {
        None
    } else {
        declaration("problem")?
    };
    let reactions = if problem.is_none() {
        list(&o.getattr("problem")?, "reactions", decl::reaction)?
    } else {
        vec![]
    };
    Ok(read!(
        o,
        obs::Observation,
        [
            pressure,
            composition,
            ion_indices,
            stoichiometry,
            molality,
            analytical_solute_molality,
            finite_solute_molalities,
            reference_composition,
            feed_amount,
            basis_amount,
            loading_cap,
            loading_bounds,
            loading_grid,
            reaction,
            phase,
            species,
            denominator_phase,
            denominator_species,
            mass_basis,
            observed,
            scale,
            pressure_ratio,
            site,
            solvent,
            negative_log10,
            electron_count
        ],
        kind = kind,
        temperature = temperature,
        form = get!(o, form, Arg<obs::ResidualForm>).0,
        branch = get!(o, branch, Arg<props::density::DensityBranch>).0,
        pure_branches = values(get!(
            o,
            pure_branches,
            Vec<Arg<props::density::DensityBranch>>
        )),
        problem = problem,
        reactions = reactions,
        final_problem = declaration("final_problem")?,
        pressure_reference = declaration("pressure_reference")?,
        log_terms = log_terms,
        countercurrent = countercurrent,
        stability_options = eq::ObservationTrials {
            trials: options.trials,
            trial_budget: options.trial_budget,
            standard_uncertainty_over_rt: options.standard_uncertainty_over_rt
        }
    ))
}

fn uncertainty(u: &Any<'_>) -> PyResult<meas::MeasurementUncertainty> {
    let square = |v: &Any<'_>| {
        let data = v.extract::<Vec<f64>>()?;
        let n = data.len().isqrt();
        Matrix::new(n, n, data).map_err(kernel)
    };
    Ok(read!(
        u,
        meas::MeasurementUncertainty,
        [output_sigma],
        covariance = optional(u, "covariance", square)?,
        correlation = optional(u, "correlation", square)?,
        groups = list(u, "groups", |g| Ok(read!(
            g,
            meas::MeasurementGroup,
            [rows, dependent_species, feed_total_mol],
            inputs = list(g, "inputs", |i| Ok(read!(
                i,
                meas::MeasuredInput,
                [species, sigma, lower, upper, unit],
                kind = get!(i, kind, Arg<meas::MeasuredInputKind>).0
            )))?
        )))?
    ))
}
#[pyfunction]
fn _fit_options(py: Python<'_>, options: &Any<'_>) -> Output {
    diagnostics::option_rows(
        py,
        &diagnostics::scoped_options(Some(options), 0b111111)?,
        &diagnostics::OPTIONS,
    )
}
fn controls(o: &Any<'_>) -> PyResult<api::FitControls<SolverOptions>> {
    let loss = o.getattr("loss")?;
    use api::LossKind::*;
    let kind = match get!(loss, kind, Any)
        .getattr("name")?
        .extract::<String>()?
        .as_str()
    {
        "None_" => None,
        "Huber" => Huber,
        "SoftLOne" => SoftLOne,
        "Cauchy" => Cauchy,
        "Arctan" => Arctan,
        _ => return Err(ParameterError::new_err("unknown loss")),
    };
    Ok(read!(
        o,
        api::FitControls,
        [maximum_iterations, maximum_elapsed_time_seconds, workers],
        solver_options = diagnostics::scoped_options(Some(&o.getattr("_options")?), 0b111111)?,
        loss = api::FitLoss {
            kind,
            scale: get!(loss, scale)
        }
    ))
}
pub fn seed(o: &Any<'_>) -> PyResult<Parameters> {
    Ok(o.extract::<PyRef<parameters::Parameters>>()?.0.clone())
}
pub fn model(p: &Parameters, r: &Request) -> PyResult<decl::Model> {
    let m = props::HelmholtzModel::with_options(
        p.clone(),
        vec![],
        r.thermochemistry.clone(),
        r.controls.solver_options.clone(),
    )
    .map_err(errors::native)?;
    decl::Model::native(&m, vec![])
}
/// Scalar K has only a constant source coefficient. Tied declarations keep
/// their individual domains in the native observation evaluator.
pub fn collect_laws<'a>(r: &mut Request, rows: impl IntoIterator<Item = &'a obs::Observation>) {
    for row in rows {
        collect_row_laws(r, row);
    }
}
fn collect_row_laws(r: &mut Request, row: &obs::Observation) {
    for (_, term) in &row.log_terms {
        collect_row_laws(r, term);
    }
    for reaction in [&row.problem, &row.final_problem, &row.pressure_reference]
        .into_iter()
        .flatten()
        .chain(row.countercurrent.iter().flat_map(|c| &c.stages))
        .flat_map(|p| {
            p.inputs()
                .reactions
                .iter()
                .chain(p.inputs().solids.iter().map(|s| &s.dissolution))
        })
        .chain(&row.reactions)
    {
        if !r
            .coordinates
            .coordinates
            .iter()
            .filter_map(|c| c.reaction.as_ref())
            .any(|t| t.multiplier(&reaction.name) != 0.)
        {
            continue;
        }
        let law = match &reaction.law {
            eq::ReactionLaw::Correlation(l) => {
                let [a, b, c, d, e, f] = l.coefficients;
                c::ReactionLogPolynomial {
                    a,
                    b,
                    c,
                    d,
                    e,
                    f,
                    reference_temperature: l.reference_temperature,
                    temperature_min: l.temperature_min,
                    temperature_max: l.temperature_max,
                    standard_state_id: l.standard_state_id.clone(),
                }
            }
            eq::ReactionLaw::EquilibriumConstant(k) => c::ReactionLogPolynomial {
                a: k.ln(),
                reference_temperature: 1.,
                temperature_min: f64::MIN_POSITIVE,
                temperature_max: f64::MAX,
                standard_state_id: epcsaft_eq::activities::EOS_STANDARD_STATE_ID.into(),
                ..Default::default()
            },
            _ => continue,
        };
        r.calibration_laws
            .entry(reaction.name.clone())
            .or_insert(law);
    }
}
pub fn request(o: &Any<'_>) -> PyResult<(Parameters, Request)> {
    let p = seed(&o.getattr(if o.hasattr("stored")? {
        "stored"
    } else {
        "parameters"
    })?)?;
    let mut r = Request {
        parameters: parameter_values(&p),
        thermochemistry: optional(o, "thermochemistry", |v| {
            Ok(v.extract::<PyRef<parameters::ThermochemistryRecord>>()?
                .native())
        })?,
        coordinates: optional(o, "coordinates", chart)?
            .or(optional(o, "set", chart)?)
            .unwrap_or_default(),
        weights: optional(o, "weights", |v| v.extract())?.unwrap_or_default(),
        checks: list(o, "checks", |g| {
            Ok(read!(
                g,
                api::CheckGroup,
                [name, rows, maximum, mean, baseline, report_only],
                metric = get!(g, metric, Arg<api::CheckMetric>).0
            ))
        })?,
        baseline: optional(o, "baseline", |v| Ok(parameter_values(&seed(v)?)))?,
        singular_vectors: optional(o, "singular_vectors", |v| v.extract())?.unwrap_or_default(),
        minimax: optional(o, "minimax", |x| {
            Ok(read!(
                x,
                api::MinimaxRequest,
                [
                    targets,
                    group_scales,
                    q,
                    tolerance,
                    activity_distance,
                    margin
                ]
            ))
        })?,
        uncertainty: optional(o, "uncertainty", uncertainty)?,
        groups: optional(o, "groups", |v| v.extract())?.unwrap_or_default(),
        priors: list(o, "priors", |x| {
            Ok(read!(
                x,
                api::GaussianPrior,
                [coordinates, mean, covariance, contrasts]
            ))
        })?,
        calibration_laws: optional(o, "calibration_laws", |v| laws(Some(v)))?.unwrap_or_default(),
        ..Default::default()
    };
    if let Some(c) = optional(
        o,
        if o.hasattr("fit_controls")? {
            "fit_controls"
        } else {
            "controls"
        },
        controls,
    )? {
        r.controls = c
    } else if let Some(opts) = optional(o, "solver_options", |v| diagnostics::options(Some(v)))? {
        r.controls.solver_options = opts
    }
    let m = model(&p, &r)?;
    r.observations = list(o, "observations", |v| observation(&m, v))?;
    r.holds = list(o, "holds", |h| {
        Ok(read!(
            h,
            api::NativeHydrationHold,
            [
                lower,
                upper,
                energy_tolerance,
                diameter_tolerance,
                maximum_iterations
            ],
            reference = observation(&m, &h.getattr("reference")?)?
        ))
    })?;
    let rows = std::mem::take(&mut r.observations);
    collect_laws(&mut r, &rows);
    r.observations = rows;
    Ok((p, r))
}

#[pyfunction]
fn _physical(py: Python<'_>, set: &Any<'_>, arg: Vec<f64>) -> PyResult<Vec<f64>> {
    let s = chart(set)?;
    py.detach(|| s.physical(&arg)).map_err(kernel)
}
#[pyfunction]
fn _tie(set: &Any<'_>) -> PyResult<Vec<usize>> {
    chart(set)?.tie().map_err(kernel)
}
#[pyfunction]
fn _active(py: Python<'_>, set: &Any<'_>) -> Output {
    let rows = PyList::empty(py);
    for v in chart(set)?.active_parameters() {
        rows.append(class(py, "ActiveParameter")?.call1((v.family.view(py)?, v.indices))?)?
    }
    Ok(rows.into_any().unbind())
}
#[pyfunction]
fn _start(
    py: Python<'_>,
    parameters: &Any<'_>,
    coordinates: &Any<'_>,
    observations: &Any<'_>,
    thermochemistry: &Any<'_>,
    calibration_laws: &Any<'_>,
) -> PyResult<Vec<f64>> {
    let args = class(py, "_Request")?.call0()?;
    args.setattr("parameters", parameters)?;
    args.setattr("coordinates", coordinates)?;
    args.setattr("observations", observations)?;
    args.setattr("thermochemistry", thermochemistry)?;
    args.setattr("calibration_laws", calibration_laws)?;
    let (p, r) = request(&args)?;
    run(py, "coordinate_start", |_| {
        driver::fit_start(&p, &r).map_err(|error| {
            use epcsaft_fit::Error;
            match error {
                FitError::Kernel(Error::Singular) => {
                    FitError::Invalid("dense matrix lacks full column rank")
                }
                FitError::Kernel(Error::Shape) => {
                    FitError::Invalid("coordinate dimensions or target indices")
                }
                FitError::Kernel(Error::NonFinite) => {
                    FitError::Invalid("nonfinite coordinate coefficient")
                }
                FitError::Kernel(Error::InvalidInput) if r.coordinates.dense.is_some() => {
                    let mut seen = std::collections::BTreeSet::new();
                    let duplicate = r
                        .coordinates
                        .active_parameters()
                        .into_iter()
                        .any(|v| v.indices.into_iter().any(|i| !seen.insert((v.family, i))));
                    FitError::Invalid(if duplicate {
                        "duplicate physical coordinate target"
                    } else {
                        "stored values not representable by dense affine block"
                    })
                }
                other => other,
            }
        })
    })
}
#[pyfunction]
fn reaction_log10_reciprocal(law: &Any<'_>) -> PyResult<Vec<f64>> {
    c::reaction_log10_reciprocal(&self::law(law)?)
        .map(|x| x.to_vec())
        .map_err(kernel)
}
#[pyfunction]
fn chebyshev_reciprocal_map(
    py: Python<'_>,
    parameters: &parameters::Parameters,
    targets: &Any<'_>,
    center: f64,
    half_width: f64,
    reference: f64,
    terms: Vec<usize>,
) -> Output {
    let p = parameter_values(&parameters.0);
    let targets = PyList::new(py, targets.try_iter()?.collect::<PyResult<Vec<_>>>()?)?;
    let x = self::targets(targets.as_any())?;
    let block = py
        .detach(|| c::chebyshev_reciprocal_map(&p, x, center, half_width, reference, &terms))
        .map_err(|e| {
            if p.temperature_law_reference_k.contains(&reference) {
                ParameterError::new_err(format!(
                    "invalid Chebyshev coefficient roles or terms: {e:?}"
                ))
            } else {
                ParameterError::new_err(format!("reference temperature mismatch: {e:?}"))
            }
        })?;
    Ok(class(py, "DenseAffineBlock")?
        .call1((targets, block.offset, block.matrix))?
        .unbind())
}
#[pyfunction]
fn formula_composition(
    py: Python<'_>,
    solvent_fractions: Vec<f64>,
    parameters: &parameters::Parameters,
    ion_indices: [usize; 2],
    stoichiometry: [i32; 2],
    molality: f64,
) -> PyResult<Vec<f64>> {
    let p = parameters.0.clone();
    py.detach(|| {
        props::HelmholtzModel::new(p, vec![])?.formula_composition(
            &solvent_fractions,
            props::reference::Formula {
                ions: ion_indices,
                stoichiometry,
            },
            molality,
        )
    })
    .map_err(errors::native)
}
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    functions!(
        m,
        _fit_options,
        _physical,
        _active,
        _tie,
        _start,
        formula_composition,
        reaction_log10_reciprocal,
        chebyshev_reciprocal_map
    );
    Ok(())
}
