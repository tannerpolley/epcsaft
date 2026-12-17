//! Declared parent and trial evidence. Only the equilibrium owner evaluates trials.
use super::*;
use epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K as R;
use epcsaft_eq::{
    declared::{
        self as eq, Intensive, PhaseKind, SolvedStateObservable as Observable,
        SolvedStateObservableKind as Kind,
    },
    nlp::PounceBackend,
};
use epcsaft_props::DerivativeOrder;

pub(super) fn validate(r: &Observation, m: &HelmholtzModel, laws: &CalibrationLaws) -> Outcome<()> {
    let p = problem(r)?;
    require(
        r.form == ResidualForm::Difference
            && r.observed == 0.
            && positive(r.pressure_ratio)
            && !p.inputs().specification.pressure.is_free()
            && p.topology()
                .phases()
                .iter()
                .all(|v| v.kind == PhaseKind::Liquid),
    )?;
    if r.pressure_reference.is_some() {
        validate_declaration_with(&pressure_reference_row(r), m, laws)?
    }
    Ok(())
}
pub(super) fn predict(
    m: &HelmholtzModel,
    r: &Observation,
    o: &PredictOptions<'_>,
    cache: &mut ReferenceCache<'_>,
    work: &mut DriverLimits,
) -> Prediction {
    let mut row = r.clone();
    let mut reference = None;
    if r.pressure_reference.is_some() {
        let item = pressure_reference_row(r);
        let p = cache
            .pressures
            .iter()
            .find(|p| p.matches(m, &item))
            .cloned()
            .unwrap_or_else(|| {
                let p = predict_with(
                    m,
                    &item,
                    PredictOptions {
                        recover_bubble: o.recover_bubble,
                        ..Default::default()
                    },
                    None,
                    Some(work),
                );
                if p.status == Status::Available {
                    cache.pressures.push(p.clone())
                }
                p
            });
        let Some(pressure) = p.value else {
            let mut out = refusal(r, Status::CentralSolveUnavailable);
            out.message = format!("pressure reference: {}", p.message);
            out.first_numerical_failure = p.first_numerical_failure.clone();
            out.refusal_convergence = p.refusal_convergence.clone();
            out.pressure_reference = Some(Arc::new(p));
            return out;
        };
        reference = Some(Arc::new(p));
        let request = r.problem.as_ref().unwrap();
        let mut a = request.inputs().clone();
        a.specification.pressure = Intensive::Fixed(r.pressure_ratio * pressure);
        let Ok(next) = DeclaredProblem::new(request.topology().clone(), a) else {
            return refusal(r, Status::InadmissibleTrial);
        };
        row.problem = Some(next);
    }
    let mut p = solved::solve(m, &row, o, work, &mut cache.systems);
    p.pressure_reference = reference;
    p.reference_pressure_ratio = r.pressure_ratio;
    if p.status != Status::Available {
        return p;
    }
    let state = p.solved.as_ref().unwrap().qualified().unwrap();
    if let Some(bank) = &o.supplied {
        match eq::supplied_trial_measure(
            &state,
            bank,
            &r.stability_options.standard_uncertainty_over_rt,
        ) {
            Ok((report, available)) => {
                p.supplied_available = available;
                p.supplied_stability = Some(Arc::new(report));
            }
            Err(e) => {
                p.fail(Status::InadmissibleTrial, format!("supplied trials: {e:?}"));
                return p;
            }
        }
    }
    match eq::stability_measure(&mut PounceBackend, &state, &r.stability_options, work) {
        Ok(v) => {
            if let Some(y) = v.value.filter(|_| v.available) {
                p.finish(r, Ok(y))
            } else {
                p.fail(Status::CentralSolveUnavailable, v.cause.clone())
            }
            p.stability = Some(Arc::new(v));
        }
        Err(e) => p.fail(Status::CentralSolveUnavailable, format!("stability: {e:?}")),
    }
    p
}
pub(super) fn gradient(
    m: &HelmholtzModel,
    r: &Observation,
    p: &Prediction,
    axes: &actions::Axes<'_>,
    optimizer: Option<OptimizerAction<'_>>,
) -> PredictionGradient {
    let mut g = actions::failed(p, Status::ActionUnavailable);
    let (Some(measure), Some(result), Some(c)) = (&p.stability, &p.solved, &p.compiled) else {
        return g;
    };
    if !measure.available || !eq::same_stability_options(&r.stability_options, &measure.options) {
        return g;
    }
    let mut dirs = axes.directions(c.problem());
    if (axes.width()..dirs.len()).any(|k| !axes.valid_input(k)) {
        return g;
    }
    let zero = measure.report.no_descent_in_trial_set;
    if zero {
        g.status = Status::Available;
        g.message.clear();
        g.value = vec![0.; dirs.len()];
        if !measure.event.is_empty() {
            return g;
        }
    }
    if let Some(ref pressure) = p.pressure_reference {
        let (Some(v), Some(a)) = (&pressure.solved, &pressure.compiled) else {
            return g;
        };
        let Ok(values) = solved::columns(
            v,
            &[Observable::new(Kind::Pressure)],
            &axes.directions(a.problem()),
        ) else {
            return g;
        };
        for (d, q) in dirs.iter_mut().zip(&values) {
            let Ok(dp) = solved::action(q) else {
                g.message = "pressure reference action unavailable".into();
                return g;
            };
            d.pressure_pa = r.pressure_ratio * dp;
        }
    }
    let n = m.parameters().component_count();
    let mut plane = vec![
        Observable::new(Kind::Temperature),
        Observable::new(Kind::Pressure),
    ];
    plane.extend((0..n).map(|j| solved::selector(Kind::SpeciesStandardMinusPlane, 0, j)));
    let Ok(values) = solved::columns(result, &plane, &dirs) else {
        return g;
    };
    let Ok(values) = values
        .iter()
        .map(solved::action)
        .collect::<Outcome<Vec<_>>>()
    else {
        return g;
    };
    let state = result.state().unwrap();
    let (t, pressure) = (state.temperature, state.pressure);
    let Some(best) = measure.minimizing_trial else {
        return g;
    };
    let minima = if measure.coincident_supports {
        measure.minima.as_slice()
    } else {
        std::slice::from_ref(&best)
    };
    let mut prior: Vec<(Vec<f64>, f64)> = vec![];
    for &j in minima {
        let trial = &measure.report.trials[j];
        let Some(&v) = trial.quantities.get("volume_m3_per_mol") else {
            return g;
        };
        let Ok(eos) = m.evaluate(t, v, &trial.composition, DerivativeOrder::Gradient) else {
            return g;
        };
        let current: Vec<_> = dirs
            .iter()
            .zip(values.chunks(plane.len()))
            .map(|(d, row)| {
                let de = eos.gradient[0] * row[0]
                    + eos.gradient[n + 2..]
                        .iter()
                        .zip(&d.active_parameters)
                        .map(|(a, b)| a * b)
                        .sum::<f64>();
                de + v / (R * t) * (row[1] - pressure / t * row[0])
                    + trial
                        .composition
                        .iter()
                        .zip(&row[2..])
                        .map(|(x, y)| x * y)
                        .sum::<f64>()
            })
            .collect();
        if !current.iter().all(|v| v.is_finite()) {
            return g;
        }
        let resolution = trial
            .quantities
            .get("numerical_plane_value_error_over_rt")
            .copied()
            .unwrap_or(0.);
        for (last, error) in &prior {
            let mut gap: Vec<_> = current.iter().zip(last).map(|(a, b)| a - b).collect();
            if let Some(map) = optimizer {
                let mut mapped = vec![0.; axes.optimizer_width + axes.inputs.len()];
                map(&gap, &mut mapped);
                mapped[axes.optimizer_width..].copy_from_slice(&gap[axes.width()..]);
                gap = mapped;
            }
            if gap
                .iter()
                .any(|v| !v.is_finite() || v.abs() > resolution + error)
            {
                g.message = "stationary tangent-plane actions disagree".into();
                return g;
            }
        }
        prior.push((current, resolution))
    }
    let Some(i) = minima.iter().position(|j| *j == best) else {
        return g;
    };
    g.raw_minimum = prior.swap_remove(i).0;
    if !zero {
        g.value.clone_from(&g.raw_minimum)
    }
    g.status = Status::Available;
    g.message.clear();
    g
}
