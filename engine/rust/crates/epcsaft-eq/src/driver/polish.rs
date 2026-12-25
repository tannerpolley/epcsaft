use super::*;
use solids::{DefiningRows, SolidDecision, SolidPoint, SolidRequest};

#[derive(Clone)]
pub(super) struct Point {
    pub at: PhasePoint,
    pub rows: rows::PointEvaluation,
    pub numerical: Vec<f64>,
    pub classified: Vec<f64>,
}
impl Point {
    pub fn new(c: &CompiledSystem, x: Vec<f64>, options: PrepareOptions) -> Result<Self> {
        let at = rows::prepare_point(c, &x, options)?;
        let rows = rows::evaluate_at(c, &at)?;
        let numerical = rows::numerical_rows(c, &at, &rows.values, 1);
        let classified = rows::classified_residuals(c, &at, &rows.values);
        Ok(Self {
            at,
            rows,
            numerical,
            classified,
        })
    }
    pub fn options(&self) -> PrepareOptions {
        PrepareOptions {
            solid_present: Some(self.at.present.clone()),
            clamped_rows: self
                .at
                .clamped
                .iter()
                .enumerate()
                .filter_map(|(i, j)| j.map(|_| i))
                .collect(),
            ..Default::default()
        }
    }
    pub fn numerical_jacobian(
        &self,
        c: &CompiledSystem,
        raw: &[f64],
    ) -> Result<(Matrix, Vec<f64>)> {
        let n = self.at.point.len();
        let mut values = rows::numerical_rows(c, &self.at, raw, n);
        let mut scale = vec![];
        if !c.topology().titrants.is_empty() || c.topology().rigid_count() > 0 {
            scale = c
                .layout()
                .columns()
                .iter()
                .map(|&col| c.chart_scale(col))
                .collect();
            for row in values.chunks_exact_mut(n) {
                for (v, s) in row.iter_mut().zip(&scale) {
                    *v *= s;
                }
            }
        }
        Ok((Matrix::new(n, n, values).map_err(refusal)?, scale))
    }
    pub fn scale(&self, c: &CompiledSystem) -> Vec<f64> {
        c.layout()
            .columns()
            .iter()
            .zip(&self.at.point)
            .map(|(col, &v)| match col {
                Coordinate::Amount(_) | Coordinate::Temperature | Coordinate::Pressure
                    if v > 0. =>
                {
                    v
                }
                Coordinate::Titrant(_) | Coordinate::PressureOffset(_) => c.chart_scale(*col),
                _ => 1.,
            })
            .collect()
    }
    pub fn linearization(
        &self,
        c: &CompiledSystem,
    ) -> Result<(Matrix, Vec<f64>, Result<Vec<f64>>)> {
        let n = self.at.point.len();
        let raw = rows::jacobian_at(c, &self.at, false)?;
        let scale = self.scale(c);
        let floors = (|| {
            let u = rows::row_uncertainty_at(c, &self.at)?;
            let mut floor = vec![0.; n];
            epcsaft_core::linear_error::canonical_row_floor(
                &raw, &scale, &u.terms, &u.inner, &mut floor,
            )
            .map_err(refusal)?;
            Ok(floor)
        })();
        let j = Matrix::new(n, n, raw).map_err(refusal)?;
        Ok((j, scale, floors))
    }
}
fn bounded(x: &mut [f64], bounds: &[(f64, f64)]) -> bool {
    let allowance = 4. * f64::EPSILON;
    for (v, &(lo, hi)) in x.iter_mut().zip(bounds) {
        if hi == 0. && *v > hi && *v <= allowance {
            *v = hi
        }
        if *v < lo || *v > hi {
            return false;
        }
    }
    x.iter().all(|v| v.is_finite())
}
pub(super) fn numerical_rank(j: &Matrix, lu: &FullPivLU, basis: &str) -> NumericalRank {
    let mut rank = NumericalRank {
        basis: basis.into(),
        rank: lu.rank(),
        dimension: j.cols(),
        threshold: lu_controls(j).pivot_tolerance,
        ..Default::default()
    };
    observe_conditioning(&mut rank, ConditioningObservation::default(), &[]);
    rank
}

fn endpoint_rank(j: &Matrix, lu: &FullPivLU, pass: usize, p: &Point, rank: &mut NumericalRank) {
    let n = j.cols();
    let mut row_sums = vec![0.; n];
    for k in 0..n {
        let mut unit = vec![0.; n];
        unit[k] = 1.;
        let Ok(column) = lu.solve(&unit) else { return };
        for (sum, v) in row_sums.iter_mut().zip(column) {
            *sum += v.abs();
        }
    }
    let matrix_norm = (0..n)
        .map(|i| j.row(i).iter().map(|v| v.abs()).sum::<f64>())
        .fold(0., f64::max);
    let condition = matrix_norm * norm(&row_sums);
    observe_conditioning(
        rank,
        ConditioningObservation {
            iteration: pass,
            matrix_norm,
            condition,
            available: condition.is_finite(),
            cause: if condition.is_finite() {
                "inner_floor_unavailable"
            } else {
                "nonfinite_inverse"
            }
            .into(),
            point_kind: "endpoint".into(),
            norm: "infinity".into(),
            method: "inverse action".into(),
            controls: vec![p.at.temperature, p.at.pressure],
            ..Default::default()
        },
        &p.at.point,
    );
}
fn polish(
    c: &CompiledSystem,
    p: &mut Point,
    bounds: Option<&[(f64, f64)]>,
    is_trial: bool,
    report_endpoint: bool,
    r: &mut EquilibriumResult,
    limits: &mut DriverLimits,
) -> Result<()> {
    let newton = bounds.is_some();
    let tol = c.inputs().policy.tolerances.row;
    let n = p.at.point.len();
    let mut damping: f64 = 1.;
    let mut contraction = 1.;
    let mut trial_recovery = false;
    use epcsaft_core::convergence::ResidualHistory;
    let (mut raw_history, mut classified_history) =
        (ResidualHistory::default(), ResidualHistory::default());
    let mut best: Option<Point> = None;
    if let Some(b) = bounds {
        let mut seed = p.at.point.clone();
        require(bounded(&mut seed, b), "Newton seed outside bounds")?;
    }
    for pass in 0..policy::EQUILIBRIUM_MAX_ITERATIONS.value as usize {
        let raw = norm(&p.numerical);
        let classified = norm(&p.classified);
        let ready = raw <= tol && classified <= tol;
        if trial_recovery && raw.is_finite() && classified.is_finite() {
            raw_history.push(raw).map_err(refusal)?;
            classified_history.push(classified).map_err(refusal)?;
            let misses = |h: &ResidualHistory, residual: f64| {
                h.contraction().is_some_and(|rate| {
                    residual * rate.powf(policy::EQUILIBRIUM_MAX_ITERATIONS.value - pass as f64)
                        > tol
                })
            };
            if misses(&raw_history, raw) && misses(&classified_history, classified) {
                break;
            }
        }
        let extension = !trial_recovery && pass >= policy::EQUILIBRIUM_POLISH_STEPS.value as usize;
        if !newton && extension && raw <= tol {
            break;
        }
        let last = newton && raw <= tol;
        let values = rows::jacobian_at(c, &p.at, false)?;
        let (j, scale) = p.numerical_jacobian(c, &values)?;
        let lu = FullPivLU::factor(&j, lu_controls(&j)).map_err(refusal)?;
        let rank = numerical_rank(&j, &lu, "numerical");
        r.rank_records.retain(|record| record.basis != "numerical");
        r.rank_records.push(Arc::new(rank));
        if lu.rank() != n
            && (newton || !c.log_charge_rows().is_empty() && c.topology().titrants.is_empty())
        {
            return Err(refusal(("defining rank", lu.rank(), n)));
        }
        let rhs = p.numerical.iter().map(|v| -v).collect::<Vec<_>>();
        let mut delta = match lu.solve(&rhs) {
            Ok(d) => d,
            Err(e) if last => return Err(refusal(e)),
            Err(_) => break,
        };
        for (v, s) in delta.iter_mut().zip(scale) {
            *v *= s;
        }
        let relative = delta
            .iter()
            .zip(p.scale(c))
            .map(|(v, s)| v.abs() / s)
            .fold(0., f64::max);
        if !newton
            && raw <= tol
            && norm(&p.classified) <= tol
            && c.topology().titrants.is_empty()
            && c.topology().rigid_count() == 0
            && relative <= policy::EQUILIBRIUM_POLISH_CORRECTION.value
        {
            if best.is_none() && !is_trial && report_endpoint {
                endpoint_rank(
                    &j,
                    &lu,
                    pass,
                    p,
                    Arc::make_mut(r.rank_records.last_mut().unwrap()),
                );
            }
            break;
        }
        let mut trial_limit = 1.;
        if is_trial {
            let largest = c
                .layout()
                .columns()
                .iter()
                .zip(&delta)
                .filter(|(co, _)| {
                    matches!(
                        co,
                        Coordinate::LogMoleFraction { .. } | Coordinate::LogPacking(_)
                    )
                })
                .map(|(_, d)| d.abs())
                .fold(0., f64::max);
            if largest > policy::EQUILIBRIUM_TRIAL_LOG_STEP.value {
                trial_limit = policy::EQUILIBRIUM_TRIAL_LOG_STEP.value / largest;
            }
            damping = damping.min(trial_limit);
        }
        if newton {
            if limits.remaining.iterations == 0
                || pass >= c.inputs().limits.attempt_iterations.unwrap_or(usize::MAX)
            {
                return Err(DeclaredError::Budget(None));
            }
            limits.charge(Work {
                iterations: 1,
                ..Default::default()
            })
        }
        let mut moved = false;
        let mut proposal = if last || is_trial && !trial_recovery {
            1.
        } else {
            damping
        };
        for _ in 0..if last {
            1
        } else if is_trial {
            3
        } else {
            4
        } {
            let alpha = proposal.min(trial_limit);
            let mut trial =
                p.at.point
                    .iter()
                    .zip(&delta)
                    .map(|(x, d)| x + alpha * d)
                    .collect::<Vec<_>>();
            let used = alpha;
            proposal *= 0.5;
            if let Some(b) = bounds
                && !bounded(&mut trial, b)
            {
                if last {
                    return Err(refusal("final Newton correction outside bounds"));
                }
                continue;
            }
            for (i, t) in c.topology().titrants.iter().enumerate() {
                let j = c.layout().column(Coordinate::Titrant(i)).unwrap();
                trial[j] = trial[j].clamp(t.lower, t.upper);
            }
            if !last && trial == p.at.point {
                continue;
            }
            limits.evaluate()?;
            let next =
                match Point::new(c, trial, p.options()) {
                    Ok(t) => t,
                    Err(
                        DeclaredError::InvalidInput(_) | DeclaredError::RefusedOperation { .. },
                    ) if !last => continue,
                    Err(e) => return Err(e),
                };
            if last {
                *p = next;
                return Ok(());
            }
            let metric = norm(&rows::numerical_rows_with_sizes(
                c,
                &next.at,
                &next.rows.values,
                1,
                &p.at,
            ));
            let target = if extension { raw * contraction } else { raw };
            if metric < target || (metric < raw && metric <= tol) {
                if norm(&next.classified) <= tol.max(norm(&best.as_ref().unwrap_or(p).classified)) {
                    best = None
                } else if best.is_none() {
                    best = Some(p.clone())
                }
                *p = next;
                if trial_recovery && used == trial_limit {
                    raw_history.clear();
                    classified_history.clear();
                }
                contraction = metric / raw;
                damping = (2. * used).min(1.);
                moved = true;
                break;
            }
        }
        if !moved && is_trial && !ready {
            if !trial_recovery {
                trial_recovery = true;
                damping = 1.;
            } else if p
                .at
                .point
                .iter()
                .zip(&delta)
                .any(|(&x, &d)| x + damping * d != x)
            {
                damping *= 0.125;
            } else {
                break;
            }
            continue;
        }
        if !moved {
            break;
        }
    }
    if let Some(candidate) = best {
        *p = candidate
    }
    if newton {
        return Err(refusal("Newton did not reach final correction"));
    }
    Ok(())
}
pub(super) fn correct(
    c: &CompiledSystem,
    p: &mut Point,
    kind: AttemptKind,
    trial: bool,
    bounds: &[(f64, f64)],
    r: &mut EquilibriumResult,
    limits: &mut DriverLimits,
) -> Result<()> {
    let optimum = (trial
        && r.optimizer_outcome
            .as_ref()
            .is_some_and(|o| o.status == Status::SolveSucceeded))
    .then(|| p.clone());
    if c.solids().is_empty()
        || c.path.is_some()
        || c.inputs().saturated()
        || c.inputs().free_cage().is_some()
    {
        polish(
            c,
            p,
            (kind == AttemptKind::Newton).then_some(bounds),
            trial,
            kind != AttemptKind::LiquidSplit,
            r,
            limits,
        )?;
    } else {
        classify_solids(c, p, r, limits)?;
    }
    // A barrier point can end just inside an attained extent bound.
    // Publish the exact bound only if the same defining rows still close.
    if !c.topology().titrants.is_empty() || (c.path.is_some() && !c.solids().is_empty()) {
        let mut y = p.at.point.clone();
        for (i, s) in c.solids().iter().enumerate() {
            if c.path.is_some()
                && !p.at.present[i]
                && let Some(j) = s.column
                && y[j].abs() <= c.inputs().policy.tolerances.row
            {
                y[j] = 0.;
            }
        }
        for (i, t) in c.topology().titrants.iter().enumerate() {
            let j = c.layout().column(Coordinate::Titrant(i)).unwrap();
            let tolerance = policy::EQUILIBRIUM_POLISH_CORRECTION.value * (t.upper - t.lower);
            for bound in [t.lower, t.upper] {
                if (y[j] - bound).abs() <= tolerance {
                    y[j] = bound;
                }
            }
        }
        if y != p.at.point {
            limits.evaluate()?;
            let snapped = Point::new(c, y, p.options())?;
            if norm(&snapped.classified) <= c.inputs().policy.tolerances.row {
                *p = snapped;
            }
        }
    }
    // A feasible negative trial remains a witness if polishing takes
    // it to a higher stationary point on a different branch.
    if let Some(original) = optimum
        && original.rows.objective < p.rows.objective.min(0.)
    {
        let old = &original.at.phases[0];
        let new = &p.at.phases[0];
        let distance = old
            .composition
            .iter()
            .zip(&new.composition)
            .map(|(x, y)| (x - y).abs())
            .fold((old.eta / new.eta).ln().abs(), f64::max);
        if distance > policy::PHASE_COINCIDENCE_DISTANCE.value {
            *p = original;
        }
    }
    if !c.layout().feasibility()
        && !c.reaction_relaxed_split()
        && kind != AttemptKind::Warm
        && r.optimizer_outcome
            .as_ref()
            .is_some_and(|o| o.status == Status::SolveSucceeded)
        && check_topology(c, &p.at.point)? == TopologyEvent::None
    {
        classify_clamps(c, p, bounds, r, limits)?;
    }
    Ok(())
}
fn classify_clamps(
    c: &CompiledSystem,
    p: &mut Point,
    bounds: &[(f64, f64)],
    r: &mut EquilibriumResult,
    limits: &mut DriverLimits,
) -> Result<()> {
    let tol = c.inputs().policy.tolerances.row;
    let push = r.solver_settings.as_ref().unwrap().bound_push;
    let mut x = p.at.point.clone();
    let mut options = p.options();
    for (i, row) in c.layout().rows().iter().enumerate() {
        if row.kind != RowKind::Chemical || p.classified[i] <= tol {
            continue;
        }
        let j = c
            .layout()
            .column(Coordinate::LogMoleFraction {
                phase: row.phase,
                species: row.index,
            })
            .ok_or_else(|| refusal("missing chemical column"))?;
        let bound = bounds[j].0;
        if r.raw_point[j] - bound <= push * bound.abs().max(1.) {
            if c.stability_trial {
                // Trial bounds inform support reduction. They do not
                // change the defining rows of the trial itself.
                r.trial_bound_species.push(row.index);
                continue;
            }
            x[j] = policy::EQUILIBRIUM_TRACE_FRACTION.value.ln();
            options.clamped_rows.push(i);
        }
    }
    if options.clamped_rows.is_empty() {
        return Ok(());
    }
    limits.evaluate()?;
    let mut trial = Point::new(c, x, options.clone())?;
    polish(c, &mut trial, None, false, true, r, limits)?;
    require(norm(&trial.rows.values) <= tol, "clamped defining rows")?;
    let affinity = |at: &PhasePoint, i: usize| {
        let row = c.layout().rows()[i];
        rows::chemical_row(
            c,
            at,
            row.phase,
            row.index,
            at.phases[row.phase].composition[row.index],
        )
    };
    let original = std::mem::take(&mut options.clamped_rows);
    for &i in &original {
        if affinity(&trial.at, i)? > 0. {
            options.clamped_rows.push(i)
        }
    }
    if options.clamped_rows.len() != original.len() {
        limits.evaluate()?;
        trial = Point::new(c, trial.at.point, options)?;
        polish(c, &mut trial, None, false, true, r, limits)?;
    }
    for i in original {
        let row = c.layout().rows()[i];
        let a = affinity(&trial.at, i)?;
        if trial.at.clamped[i].is_none() {
            require(a.abs() <= tol, "released species affinity")?;
            continue;
        }
        let f = &trial.at.phases[row.phase];
        let fraction = f.composition[row.index];
        let violation = f.amount * fraction * a / trial.at.feed_total;
        require(a > 0. && violation <= tol, "clamped complementarity")?;
        r.clamped_species.push(ClampedSpecies {
            phase: row.phase,
            species: row.index,
            fraction,
            affinity: a,
            violation,
        })
    }
    *p = trial;
    Ok(())
}
fn classify_solids(
    c: &CompiledSystem,
    p: &mut Point,
    r: &mut EquilibriumResult,
    limits: &mut DriverLimits,
) -> Result<()> {
    let mut system = solids::admit_solids(c, SolidRequest::PureEquilibrium).map_err(refusal)?;
    if !c.topology().titrants.is_empty() {
        system.feed_total = p.at.feed_total;
    }
    system.update(&p.at)?;
    let amounts = |x: &[f64]| {
        c.solids()
            .iter()
            .map(|s| s.column.map_or(0., |j| x[j]))
            .collect::<Vec<_>>()
    };
    // Solid columns are already physical in both optimizer charts.
    // Persisted warm multipliers would introduce a second feed scaling.
    let lower = if c.inputs().specification.temperature.is_free() {
        vec![]
    } else {
        r.optimizer_outcome
            .as_ref()
            .and_then(|o| o.evidence.endpoint.as_ref())
            .map(|e| amounts(&e.dual.z_l))
            .unwrap_or_default()
    };
    let controls = solid_controls(c);
    let errors = system
        .gibbs_over_rt()
        .iter()
        .map(|g| f64::EPSILON * g.abs())
        .collect::<Vec<_>>();
    let mut seed = amounts(&p.at.point);
    let caloric = c.inputs().specification.temperature.is_free();
    if caloric {
        for (n, s) in seed.iter_mut().zip(c.solids()) {
            if !s.present {
                *n = 0.;
            }
        }
    }
    let mut set = system
        .initialize(&seed, &lower, &errors, controls)
        .map_err(refusal)?;
    let mut baseline: Option<(usize, PhasePoint)> = None;
    let mut baseline_potential = None;
    loop {
        let mut x = p.at.point.clone();
        for (s, &value) in c.solids().iter().zip(set.seed_mol()) {
            if let Some(j) = s.column {
                x[j] = value
            }
        }
        let options = PrepareOptions {
            solid_present: Some(set.present().to_vec()),
            ..Default::default()
        };
        limits.evaluate()?;
        *p = Point::new(c, x, options)?;
        polish(c, p, None, false, true, r, limits)?;
        let (j, scale, floor) = p.linearization(c)?;
        let floor = floor?;
        let at = &p.at;
        let offset = c.layout().primal_size();
        let available = Matrix::from_fn(at.phases.len(), c.inputs().species.len(), |i, k| {
            at.phases[i].amount * at.phases[i].composition[k]
        });
        let defining = DefiningRows {
            jacobian: &j,
            physical_scale: &scale,
            residual: &p.rows.values,
            row_floor: &floor,
            policy: sensitivity_policy(&j),
        };
        let potential = caloric
            .then(|| rows::face_potential(c, at, &defining))
            .transpose()?;
        let fluid_change = if let Some((_, base)) = baseline.as_ref() {
            Some(
                if let (Some((x, dx)), Some((y, dy))) = (baseline_potential, potential) {
                    let scale = if c.inputs().specification.pair() == Some(FlashPair::Ph) {
                        1.
                    } else {
                        at.temperature
                    };
                    solids::GibbsChange {
                        change: (y - x) / scale,
                        error: (dx + dy) / scale,
                    }
                } else {
                    fluid_motion(c, base, at, limits)?
                },
            )
        } else {
            None
        };
        if !c.topology().titrants.is_empty() {
            set.set_feed_total(at.feed_total);
        }
        set.update(at)?;
        let errors = set
            .system()
            .gibbs_over_rt()
            .iter()
            .map(|g| f64::EPSILON * g.abs())
            .collect::<Vec<_>>();
        let decision = set.classify(SolidPoint {
            classified_residual_norm: norm(&p.classified),
            amounts_mol: &amounts(&at.point),
            lambda: &at.point[offset..offset + c.rank()],
            affinity_errors: &errors,
            defining,
            available_mol: Some(&available),
            fluid_change,
        });
        r.active_solids = at.present.clone();
        r.solid_candidate = set.candidate().cloned();
        if decision.map_err(refusal)? == SolidDecision::Classified {
            for s in c
                .solids()
                .iter()
                .enumerate()
                .filter_map(|(i, s)| s.column.filter(|_| !set.present()[i]))
            {
                p.at.point[s] = 0.
            }
            return Ok(());
        }
        match set.baseline_round() {
            Some(round) if baseline.as_ref().is_none_or(|(r, _)| *r != round) => {
                baseline = Some((round, p.at.clone()));
                baseline_potential = potential;
            }
            None => baseline = None,
            _ => {}
        }
    }
}
// Integrate the fluid change relative to the original supporting plane.
// SolidActiveSetState adds the crystal terms and tests the signed decrease.
fn fluid_motion(
    c: &CompiledSystem,
    a: &PhasePoint,
    b: &PhasePoint,
    limits: &mut DriverLimits,
) -> Result<solids::GibbsChange> {
    use epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K as R;
    let model = c
        .model()
        .helmholtz()
        .ok_or_else(|| refusal("solid fluid model"))?;
    let lambda = &a.point[c.layout().primal_size()..];
    let mut result = solids::GibbsChange {
        change: 0.,
        error: 0.,
    };
    for (left, right) in a.phases.iter().zip(&b.phases) {
        let v0 = left.amount * left.volume;
        let dv = right.amount * right.volume - v0;
        let n0 = left
            .composition
            .iter()
            .map(|x| x * left.amount)
            .collect::<Vec<_>>();
        let dn = right
            .composition
            .iter()
            .zip(&n0)
            .map(|(x, n)| x * right.amount - n)
            .collect::<Vec<_>>();
        let mut samples = [None; 129];
        let mut prev = f64::NAN;
        let mut last_floor = f64::NAN;
        let mut refined = false;
        for panels in [4, 8, 16, 32, 64, 128] {
            let mut sum = 0.;
            let mut floor = 0.;
            for i in 0..=panels {
                let node = &mut samples[i * (128 / panels)];
                if node.is_none() {
                    limits.evaluate()?;
                    let t = i as f64 / panels as f64;
                    let mut x = n0
                        .iter()
                        .zip(&dn)
                        .map(|(n, d)| n + t * d)
                        .collect::<Vec<_>>();
                    let total = x.iter().sum::<f64>();
                    for xi in &mut x {
                        *xi /= total
                    }
                    let v = (v0 + t * dv) / total;
                    let d = model
                        .evaluate(
                            a.temperature,
                            v,
                            &x,
                            epcsaft_props::DerivativeOrder::IsothermalPhaseHessian,
                        )
                        .map_err(refusal)?;
                    let mechanical = left.pressure / (R * a.temperature) + d.gradient[1] - 1. / v;
                    let mut value = dv * mechanical;
                    let mut size = dv.abs() * (mechanical.abs() + 1. / v + d.gradient[1].abs());
                    for (k, &xi) in x.iter().enumerate().filter(|(_, xi)| **xi > 0.) {
                        let plane = (0..c.rank())
                            .map(|j| lambda[j] * c.b()[(j, k)])
                            .sum::<f64>();
                        let mu = (xi / v).ln() + d.gradient[2 + k] + a.standard.derivative[0][k];
                        value += dn[k] * (mu - plane);
                        size += dn[k].abs() * (mu.abs() + plane.abs() + d.gradient[k + 2].abs())
                    }
                    let error = (8 * x.len() + 24) as f64 * f64::EPSILON * size
                        + d.gradient_floor * (dv.abs() + dn.iter().map(|v| v.abs()).sum::<f64>());
                    *node = Some((value, error));
                }
                let (y, e) = node.unwrap();
                let weight = if i == 0 || i == panels {
                    1.
                } else if i % 2 == 1 {
                    4.
                } else {
                    2.
                } / (3 * panels) as f64;
                sum += weight * y;
                floor += weight * e;
            }
            let quadrature = (sum - prev).abs() / 15.;
            let next = quadrature <= floor + last_floor;
            if panels >= 32 && refined && next {
                result.change += sum;
                result.error += floor + quadrature;
                break;
            }
            if panels == 128 {
                return Err(refusal((
                    "unresolved solid Gibbs integral",
                    sum,
                    quadrature,
                    floor,
                )));
            }
            refined = next;
            prev = sum;
            last_floor = floor;
        }
    }
    Ok(result)
}

/// The ordinary Newton correction is sufficient except at an ill-conditioned
/// mixture boundary. Iterative refinement keeps the residual and iterate in
/// wider arithmetic and uses the scaled binary64 Jacobian as the correction
/// solver. Re-admit the exported binary64 endpoint through the ordinary gates.
pub(super) fn refine_bubble(
    c: &CompiledSystem,
    start: &StartPoint,
    r: &mut EquilibriumResult,
    limits: &mut DriverLimits,
) -> Result<()> {
    use epcsaft_core::{Scalar, WiderFloat as W};
    if !r.success
        || !newton_eligible(c)
        || c.inputs().specification.temperature.is_free()
        || !c.inputs().specification.pressure.is_free()
        || c.n_feed().len() < 2
        || c.inputs().source_reference.is_some()
        || c.model().kind() != ModelKind::Helmholtz
        || matches!(start.origin, SolveOrigin::Nested | SolveOrigin::Discovery)
        || limits.expired()
    {
        return Ok(());
    }
    let mut p = Point::new(c, r.coordinates().to_vec(), Default::default())?;
    let (j, scale, floor) = p.linearization(c)?;
    let projection = rows::bubble_projection(c, &p.at)?;
    let estimate = sensitivity::linear_error(
        &j,
        &scale,
        &p.rows.values,
        &floor?,
        &projection,
        sensitivity_policy(&j),
    );
    match estimate {
        Ok(e) if norm(&e.radius) <= policy::MIXTURE_FORWARD_ERROR.value => return Ok(()),
        // A failed inverse-column residual test cannot bound the forward
        // error. The wider correction checks full rank before every solve.
        Ok(_) | Err(sensitivity::SensitivityError::Math(MathError::Residual)) => {}
        Err(e) => return Err(refusal(e)),
    }
    let mut y =
        p.at.point
            .iter()
            .copied()
            .map(W::from_f64)
            .collect::<Vec<_>>();
    let bounds = EquilibriumNlpView::new(c, &p.at.point, false)?.physical_bounds();
    for _ in 0..policy::EQUILIBRIUM_MAX_ITERATIONS.value as usize {
        limits.evaluate()?;
        let residual = rows::bubble_residual(c, &p.at, &y)?;
        let n = y.len();
        let jac = rows::jacobian_at(c, &p.at, false)?;
        let scale = p.scale(c);
        let scaled = Matrix::from_fn(n, n, |i, j| jac[i * n + j] * scale[j]);
        let lu = FullPivLU::factor(&scaled, lu_controls(&scaled)).map_err(refusal)?;
        require(lu.rank() == n, "singular mixture correction")?;
        let delta = lu
            .solve(&residual.iter().map(|v| -v).collect::<Vec<_>>())
            .map_err(refusal)?;
        if norm(&residual) <= c.inputs().policy.tolerances.row
            && norm(&delta) <= policy::EQUILIBRIUM_POLISH_CORRECTION.value
        {
            limits.evaluate()?;
            let radius = returned_bubble_radius(c, &p, &y, &jac)?;
            require(
                radius <= policy::MIXTURE_FORWARD_ERROR.value,
                "exported mixture forward error",
            )?;
            let mut refined = r.clone();
            endpoint::qualify(c, p, start, true, limits, &mut refined)?;
            require(
                refined.requested_tolerance_met
                    && norm(&refined.raw_residuals) <= c.inputs().policy.tolerances.row,
                "exported mixture residual",
            )?;
            *r = refined;
            return Ok(());
        }
        for ((v, d), s) in y.iter_mut().zip(delta).zip(&scale) {
            *v += W::from_f64(d) * W::from_f64(*s);
        }
        let mut x = y
            .iter()
            .map(|v| v.checked_f64().map_err(refusal))
            .collect::<Result<Vec<_>>>()?;
        require(
            bounded(&mut x, &bounds),
            "mixture correction outside bounds",
        )?;
        p = Point::new(c, x, Default::default())?;
    }
    Err(refusal("mixture correction did not converge"))
}

/// Replay the binary64 export in wider arithmetic. The projected radius
/// includes the displacement from the internal iterate and output rounding.
fn returned_bubble_radius(
    c: &CompiledSystem,
    p: &Point,
    internal: &[epcsaft_core::WiderFloat],
    jac: &[f64],
) -> Result<f64> {
    use epcsaft_core::{Scalar, WiderFloat as W};
    let wide = |v: &[f64]| v.iter().copied().map(W::from_f64).collect::<Vec<_>>();
    let exported = wide(&p.at.point);
    let residual = rows::bubble_residual(c, &p.at, &exported)?;
    let scale = p.scale(c);
    let n = scale.len();
    let u = rows::row_uncertainty_at(c, &p.at)?;
    // The wide gradients avoid binary64 evaluation error. Retain the
    // inner site-solve bound for associating mixtures.
    let mut floor = vec![W::ZERO; n];
    let inner = if p
        .at
        .phases
        .iter()
        .any(|f| !f.derivative.site_fractions.is_empty())
    {
        wide(&u.inner)
    } else {
        vec![W::ZERO; n]
    };
    epcsaft_core::linear_error::canonical_row_floor(
        &wide(jac),
        &wide(&scale),
        &wide(&u.terms),
        &inner,
        &mut floor,
    )
    .map_err(refusal)?;
    let floor = floor
        .into_iter()
        .map(|x| x.checked_f64().map_err(refusal))
        .collect::<Result<Vec<_>>>()?;
    let j = Matrix::new(n, n, jac.to_vec()).map_err(refusal)?;
    let projection = rows::bubble_projection(c, &p.at)?;
    let pressure_scale = sensitivity::relative_pressure_scale(c, &p.at);
    let e =
        sensitivity::projected_error(&j, &scale, &residual, &floor, &projection, &pressure_scale)
            .map_err(refusal)?;
    let mut radius = 0_f64;
    for (i, bound) in e.radius.iter().enumerate() {
        let displacement = exported
            .iter()
            .zip(internal)
            .zip(projection.row(i))
            .fold(W::ZERO, |sum, ((a, b), g)| {
                sum + (*a - *b).abs() * W::from_f64(g.abs())
            });
        radius = radius.max(bound + displacement.checked_f64().map_err(refusal)? + f64::EPSILON);
    }
    Ok(radius)
}

fn solid_controls(c: &CompiledSystem) -> SimplexControls {
    let tol = policy::COMPOSITION_SUM_TOLERANCE.value;
    SimplexControls {
        lu: lu_controls(c.b()),
        feasibility_tolerance: tol,
        optimality_tolerance: tol,
        ray_tolerance: tol,
        row_scale_cap: tol.recip(),
        max_iterations: policy::EQUILIBRIUM_MAX_ITERATIONS.value as usize,
    }
}

/// Replay a located, pinned boundary in the physical TP chart. Reclassification
/// is evidence only; a requested change of support invalidates this center.
pub(crate) fn classify_boundary<'a>(
    c: &'a CompiledSystem,
    y: &[f64],
) -> Result<solids::SolidActiveSetState<'a>> {
    let point = Point::new(c, y.to_vec(), Default::default())?;
    let system = solids::admit_solids(c, SolidRequest::PureEquilibrium).map_err(refusal)?;
    let amounts: Vec<_> = c
        .solids()
        .iter()
        .map(|s| s.column.map_or(0., |j| y[j]))
        .collect();
    let errors: Vec<_> = system
        .gibbs_over_rt()
        .iter()
        .map(|g| f64::EPSILON * g.abs())
        .collect();
    let mut active = system
        .initialize(&amounts, &[], &errors, solid_controls(c))
        .map_err(refusal)?;
    let (jac, scale, floor) = point.linearization(c)?;
    let first = c.layout().primal_size();
    let decision = active
        .classify(SolidPoint {
            classified_residual_norm: norm(&point.classified),
            amounts_mol: &amounts,
            lambda: &y[first..first + c.rank()],
            affinity_errors: &errors,
            defining: DefiningRows {
                jacobian: &jac,
                physical_scale: &scale,
                residual: &point.rows.values,
                row_floor: &floor?,
                policy: sensitivity_policy(&jac),
            },
            available_mol: None,
            fluid_change: None,
        })
        .map_err(refusal)?;
    if decision != SolidDecision::Classified || active.present() != point.at.present {
        return Err(refusal((
            "unresolved fixed-TP solid face",
            decision,
            active.present(),
            point.at.present,
            amounts,
        )));
    }
    Ok(active)
}
