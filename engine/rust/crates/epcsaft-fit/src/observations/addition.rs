//! Heat of addition on the declared mole basis, with an optional loading boundary.
use super::*;
use epcsaft_core::numerical_policy::ADDITION_MATERIAL_BALANCE;
use epcsaft_eq::{
    declared::{
        self as eq, AffineLoading, AmountKind, FeedKind, Intensive, SaturationSearch,
        SolvedStateObservable as Observable, SolvedStateObservableKind as Kind,
    },
    nlp::PounceBackend,
};

fn inventory(p: &DeclaredProblem) -> Outcome<Vec<f64>> {
    let x = p.feed_composition().ok_or(Status::InadmissibleTrial)?;
    Ok(if p.inputs().feed.kind == FeedKind::Amounts {
        p.inputs().feed.values.clone()
    } else {
        x.iter().map(|v| v * p.total_mol()).collect()
    })
}
pub(super) fn validate(r: &Observation, m: &HelmholtzModel) -> Outcome<()> {
    let p = problem(r)?;
    let q = r.final_problem.as_ref().ok_or(Status::InadmissibleTrial)?;
    let (a, b) = (p.inputs(), q.inputs());
    let x = &r.composition;
    require(
        positive(r.temperature)
            && positive(r.pressure)
            && a.species == b.species
            && x.len() == m.parameters().component_count()
            && a.species.len() == x.len()
            && a.reactions == b.reactions
            && a.source_reference == b.source_reference,
    )?;
    m.validate_electroneutrality(x)
        .map_err(|_| Status::InadmissibleTrial)?;
    let (initial, end) = (inventory(p)?, inventory(q)?);
    let amount = if r.kind == SaturationCappedAdditionEnthalpy {
        require(
            r.form == ResidualForm::Difference
                && positive(r.basis_amount)
                && positive(r.loading_cap)
                && a.specification.temperature == Intensive::Fixed(r.temperature)
                && a.specification.pressure == Intensive::Fixed(r.pressure)
                && b.specification.temperature == a.specification.temperature
                && b.specification.pressure.is_free()
                && q.topology()
                    .phases()
                    .iter()
                    .filter(|v| v.amount != AmountKind::Free)
                    .count()
                    == 1
                && x.iter().filter(|v| **v == 1.).count() == 1
                && x.iter().all(|v| *v == 1. || *v == 0.)
                && r.loading_grid.len() >= 2
                && r.loading_grid.first() == Some(&r.loading_bounds[0])
                && r.loading_grid.last() == Some(&r.loading_bounds[1])
                && r.loading_grid.iter().copied().all(positive)
                && r.loading_grid.windows(2).all(|v| v[0] < v[1])
                && (r.loading_bounds[0]..=r.loading_bounds[1]).contains(&r.loading_cap),
        )?;
        let j = x.iter().position(|v| *v == 1.).unwrap();
        require(m.parameters().fixed.charge_number[j] == 0)?;
        end[j] - initial[j]
    } else {
        r.feed_amount
    };
    require(
        positive(amount)
            && initial.iter().zip(end).zip(x).all(|((&a, b), x)| {
                (b - a - amount * x).abs()
                    <= ADDITION_MATERIAL_BALANCE.value * 1_f64.max(a.abs()).max(b.abs())
            }),
    )
}
pub(super) fn matches(a: &Observation, b: &Observation) -> bool {
    a.kind == b.kind
        && a.problem == b.problem
        && a.final_problem == b.final_problem
        && a.branch == b.branch
        && same(&a.composition, &b.composition)
        && same(&a.loading_grid, &b.loading_grid)
        && same(&a.loading_bounds, &b.loading_bounds)
        && same(
            &[
                a.feed_amount,
                a.basis_amount,
                a.loading_cap,
                a.temperature,
                a.pressure,
            ],
            &[
                b.feed_amount,
                b.basis_amount,
                b.loading_cap,
                b.temperature,
                b.pressure,
            ],
        )
}
fn feed(r: &Observation) -> Observation {
    Observation {
        kind: FeedEnthalpy,
        temperature: r.temperature,
        pressure: r.pressure,
        branch: r.branch,
        composition: r.composition.clone(),
        ..Default::default()
    }
}
fn root(p: &Prediction) -> Option<&DeclaredResult> {
    let report = p.saturation.as_ref()?;
    Some(&report.candidates.get(report.accepted?)?.state)
}
fn final_state(p: &Prediction) -> Option<&DeclaredResult> {
    p.final_solved.as_deref().or_else(|| root(p))
}
fn cap(
    m: &HelmholtzModel,
    r: &Observation,
    p: &mut Prediction,
    work: &mut DriverLimits,
) -> Outcome<DeclaredProblem> {
    let initial = problem(r)?;
    let bubble = r.final_problem.as_ref().unwrap();
    let c = solved::compile(m, bubble)?;
    let affine = AffineLoading {
        initial: inventory(initial)?,
        direction: r.composition.iter().map(|x| x * r.basis_amount).collect(),
        lower: r.loading_bounds[0],
        upper: r.loading_bounds[1],
        seed: r.loading_bounds[0],
        pressure_pa: r.pressure,
    };
    let search = SaturationSearch {
        affine,
        grid: r.loading_grid.clone(),
        loading_cap: Some(r.loading_cap),
    };
    let report = eq::search_loading(&mut PounceBackend, &c, &search, work).map_err(|e| {
        p.message = format!("saturation: {e:?}");
        Status::CentralSolveUnavailable
    })?;
    p.first_numerical_failure
        .clone_from(&report.first_numerical_failure);
    p.saturation = Some(Arc::new(report));
    let report = p.saturation.as_ref().unwrap();
    if !report.complete || !report.unresolved.is_empty() {
        p.message = format!("saturation: {:?}", report.unresolved);
        return Err(Status::CentralSolveUnavailable);
    }
    p.saturation_loading = report.accepted.map(|j| report.candidates[j].loading);
    let sat = p.saturation_loading.unwrap_or(f64::INFINITY);
    let q = sat.min(r.loading_cap);
    p.endpoint_loading = Some(q);
    p.added_amount = Some(q * r.basis_amount);
    p.cap_branch = if sat < r.loading_cap {
        "saturation_cap"
    } else if sat == r.loading_cap {
        "switch"
    } else {
        "source_cap"
    }
    .into();
    let endpoint = |base: &DeclaredProblem, amount: f64, boundary: bool| {
        let mut inputs = base.inputs().clone();
        inputs.feed.kind = FeedKind::Amounts;
        inputs.feed.solvent.clear();
        inputs.feed.values = search
            .affine
            .initial
            .iter()
            .zip(&search.affine.direction)
            .map(|(x, d)| x + amount * d)
            .collect();
        if boundary {
            inputs.loading = Some(AffineLoading {
                seed: amount,
                ..search.affine.clone()
            });
        }
        DeclaredProblem::new(base.topology().clone(), inputs).map_err(|_| Status::InadmissibleTrial)
    };
    if sat.is_finite() {
        let boundary = endpoint(bubble, sat, true)?;
        let compiled = solved::compile(m, &boundary)?;
        p.loading_column = compiled
            .coordinate_labels()
            .iter()
            .position(|label| label == "loading");
        if sat <= r.loading_cap {
            p.final_compiled = Some(compiled);
            return Ok(boundary);
        }
    }
    endpoint(initial, q, false)
}
pub(super) fn predict(
    m: &HelmholtzModel,
    r: &Observation,
    o: &PredictOptions<'_>,
    cache: &mut ReferenceCache<'_>,
    work: &mut DriverLimits,
) -> Prediction {
    let capped = r.kind == SaturationCappedAdditionEnthalpy;
    // An explicit earlier endpoint is a restart of the same loading search.
    // Validate the declaration before spending any of the caller's budget.
    if o.earlier.is_some_and(|q| {
        q.status != Status::Available
            || q.component_ids != o.component_ids
            || capped
                && (q.saturation.is_none() || q.source.as_ref().is_none_or(|a| !matches(a, r)))
    }) {
        return refusal(r, Status::InadmissibleTrial);
    }
    let mut p = Prediction::default();
    let end = if capped {
        match cap(m, r, &mut p, work) {
            Ok(q) => q,
            Err(e) => {
                p.status = e;
                p.refused_operation = Some(RefusedOperation::LoadingSearch);
                if work.exhausted() {
                    use epcsaft_core::convergence::{Convergence, Stop};
                    p.refusal_convergence = Some(Convergence {
                        stop: Stop::BudgetExhausted,
                        residual: f64::NAN,
                        limit: work.work_limit(),
                        cause: p.message.clone(),
                        iterations: work.consumed.iterations,
                        evaluations: work.budget_spent().evaluations,
                        ..Default::default()
                    });
                    p.first_numerical_failure = p
                        .first_numerical_failure
                        .or_else(|| p.refusal_convergence.clone());
                }
                return p;
            }
        }
    } else {
        r.final_problem.clone().unwrap()
    };
    let initial = Observation {
        kind: SystemEnthalpy,
        problem: r.problem.clone(),
        ..Default::default()
    };
    let previous = o.earlier.or(o.previous).or(cache.previous.as_ref());
    let share = !capped && o.start.is_none();
    let seed = previous.and_then(|q| q.solved.clone());
    let cached = cache.initial_heat.iter().find(|(start, q)| {
        q.matches(m, &initial)
            && match (start, &seed) {
                (None, None) => true,
                (Some(a), Some(b)) => Arc::ptr_eq(a, b),
                _ => false,
            }
    });
    let first = if share {
        cached.map(|(_, q)| q.clone())
    } else {
        None
    }
    .unwrap_or_else(|| {
        predict_with(
            m,
            &initial,
            PredictOptions {
                start: o.start,
                prepared: o.prepared.clone(),
                previous,
                ..Default::default()
            },
            None,
            Some(work),
        )
    });
    if first.status != Status::Available {
        p.fail(first.status, format!("initial: {}", first.message));
        p.first_numerical_failure = p.first_numerical_failure.or(first.first_numerical_failure);
        p.refusal_convergence = first.refusal_convergence;
        return p;
    }
    if share && cached.is_none() {
        cache.initial_heat.push((seed, first.clone()));
    }
    p.requested_tolerance_met = first.requested_tolerance_met;
    p.solved = first.solved.clone();
    p.compiled = first.compiled.clone();
    p.convergence = first.convergence.clone();
    p.first_numerical_failure = p
        .first_numerical_failure
        .or_else(|| first.first_numerical_failure.clone());
    let h = if capped && p.cap_branch != "source_cap" {
        // The search owns its non-cloneable accepted result. Read and
        // differentiate that same endpoint without re-solving the bubble.

        let obs = [Observable::new(Kind::SystemEnthalpy)];
        solved::columns(root(&p).unwrap(), &obs, &[Default::default()])
            .and_then(|v| v[0].value.ok_or_else(|| solved::status(v[0].status)))
    } else {
        let item = Observation {
            kind: SystemEnthalpy,
            problem: Some(end),
            ..Default::default()
        };
        // The last fixed-TP endpoint may qualify through the physical
        // corrector with max_iter = 0. Keep the same shared work ledger.
        let prior_cap = work.attempt_iterations;
        if work.remaining.iterations == 0 {
            work.attempt_iterations = Some(0);
        }
        let last = predict_with(
            m,
            &item,
            PredictOptions {
                previous: Some(&first),
                ..Default::default()
            },
            None,
            Some(work),
        );
        work.attempt_iterations = prior_cap;
        p.final_solved = last.solved;
        p.final_compiled = last.compiled;
        if p.first_numerical_failure.is_none() {
            p.first_numerical_failure = last.first_numerical_failure;
        }
        if last.status != Status::Available {
            p.fail(last.status, format!("final: {}", last.message));
            p.refusal_convergence = last.refusal_convergence;
            return p;
        }
        last.value.ok_or(Status::CentralSolveUnavailable)
    };
    let h = match h {
        Ok(h) => h,
        Err(e) => {
            p.fail(e, "final enthalpy unavailable");
            return p;
        }
    };
    let item = feed(r);
    let heat = cache
        .heat
        .iter()
        .find(|v| v.matches(m, &item))
        .cloned()
        .unwrap_or_else(|| {
            let v = super::predict(m, &item);
            if v.status == Status::Available {
                cache.heat.push(v.clone())
            }
            v
        });
    if p.first_numerical_failure.is_none() {
        p.first_numerical_failure
            .clone_from(&heat.first_numerical_failure);
    }
    if heat.status != Status::Available {
        p.fail(heat.status, format!("feed: {}", heat.message));
        return p;
    }
    let difference = h - first.value.unwrap();
    p.enthalpy_difference = Some(difference);
    p.finish(
        r,
        Ok(difference / p.added_amount.unwrap_or(r.feed_amount) - heat.value.unwrap()),
    );
    p
}
pub(super) fn gradient(
    m: &HelmholtzModel,
    r: &Observation,
    p: &Prediction,
    axes: &actions::Axes<'_>,
    cache: &mut ReferenceCache<'_>,
) -> PredictionGradient {
    let unavailable = || actions::failed(p, Status::ActionUnavailable);
    if !axes.inputs.is_empty() {
        return unavailable();
    }
    let (Some(initial), Some(end), Some(delta)) =
        (p.solved.as_deref(), final_state(p), p.enthalpy_difference)
    else {
        return unavailable();
    };
    if let Some(q) = p.saturation_loading {
        let estimate = root(p)
            .and_then(|v| v.qualified().ok())
            .and_then(|v| eq::equilibrium_numerical_estimates(&v).ok());
        let Some(e) = estimate else {
            return unavailable();
        };
        let Some(j) = p.loading_column else {
            return unavailable();
        };
        if p.cap_branch == "switch"
            || e.coordinates
                .radius
                .get(j)
                .is_none_or(|v| !v.is_finite() || (q - r.loading_cap).abs() <= *v)
        {
            let mut g = unavailable();
            g.message = "saturation: switch or unresolved branch".into();
            return g;
        }
    }
    let dirs = axes.directions(r.problem.as_ref().unwrap());
    let mut obs = vec![Observable::new(Kind::SystemEnthalpy)];
    let Ok(a) = solved::columns(initial, &obs, &dirs) else {
        return unavailable();
    };
    let saturation = p.cap_branch == "saturation_cap";
    if saturation {
        obs.push(Observable::new(Kind::Loading))
    }
    let Ok(b) = solved::columns(end, &obs, &dirs) else {
        return unavailable();
    };
    let feed = actions::direct_group(m, &[&feed(r)], axes, cache).remove(0);
    if feed.status != Status::Available {
        return actions::failed(p, feed.status);
    }
    let amount = p.added_amount.unwrap_or(r.feed_amount);
    let mut g = actions::failed(p, Status::Available);
    for (k, (u, v)) in a.iter().zip(b.chunks(obs.len())).enumerate() {
        let derivative = || {
            let added = if saturation {
                r.basis_amount * solved::action(&v[1])?
            } else {
                0.
            };
            Ok(
                (solved::action(&v[0])? - solved::action(u)? - delta / amount * added) / amount
                    - feed.value[k],
            )
        };
        actions::append(&mut g, derivative())
    }
    g
}
