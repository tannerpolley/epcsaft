//! Fixed-temperature pure coexistence, eliminating pressure and the material dual.
use super::*;
use epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K as R;
use epcsaft_core::{Base, Scalar, WiderFloat as Wide};
use epcsaft_props::{
    density::{
        PressurePoint, pressure_cancellation, pressure_closure, pressure_roundoff, wider_pressure,
    },
    energy::PureIsothermalValues,
};

pub(crate) fn eligible(c: &CompiledSystem) -> bool {
    newton_eligible(c)
        && c.model().kind() == ModelKind::Helmholtz
        && c.inputs().source_reference.is_none()
        && c.n_feed().len() == 1
        && c.inputs().specification.pressure.is_free()
        && c.phases().iter().all(|p| p.support == [0])
}
// Neighboring log-packing coordinates can round to the same density.
// Return the two adjacent chart coordinates across the first density change.
fn adjacent_density(
    mut from: f64,
    rho: f64,
    packing: f64,
    upwards: bool,
) -> Option<(f64, f64, f64)> {
    for _ in 0..policy::DENSITY_MAX_ITERATIONS.value as usize {
        let to = if upwards {
            from.next_up()
        } else {
            from.next_down()
        };
        let adjacent = (packing / to.exp()).recip();
        if adjacent != rho {
            return Some((from, to, adjacent));
        }
        from = to;
    }
    None
}

impl EquilibriumResult {
    pub fn phase_pressure_closures(
        &self,
    ) -> std::result::Result<
        Vec<epcsaft_props::density::DensityPressureClosure>,
        epcsaft_core::Failure,
    > {
        use epcsaft_props::density::pressure_witness;
        let c = &self.compiled;
        let (Some(m), Some(at)) = (c.model().helmholtz(), &self.state) else {
            return Ok(vec![]);
        };
        let t = at.temperature;
        let tol = m.solver_options().value(policy::SolverOption::Density);
        let mut ws = Default::default();
        at.phases
            .iter()
            .enumerate()
            .map(|(i, f)| {
                let target = f.pressure;
                let rho = f.molar_density();
                let x = f
                    .normalized_composition()
                    .map_err(|e| epcsaft_core::Failure::Domain(format!("{e:?}")))?;
                let point = wider_pressure(m.parameters(), t, rho, &x, &mut ws)?;
                let mut closure = pressure_closure(&point, R * t, target, tol);
                if eligible(c) && !closure.requested_tolerance_met && point.uncertainty.is_finite()
                {
                    let packing = rows::phase::packing(m, t, &[1.], &m.active_parameter_values());
                    let coordinate = at.point[c.layout().phases()[i].volume.unwrap()];
                    if let Some((from, to, adjacent)) =
                        adjacent_density(coordinate, rho, packing, closure.signed_residual_pa < 0.)
                        && let Ok(other) =
                            wider_pressure(m.parameters(), t, adjacent, &[1.], &mut ws)
                    {
                        let (lo, hi) = if adjacent < rho {
                            (&other, &point)
                        } else {
                            (&point, &other)
                        };
                        closure.witness = pressure_witness(
                            lo,
                            hi,
                            R * t,
                            target,
                            tol,
                            Some((from.min(to), from.max(to))),
                        );
                    }
                }
                Ok(closure)
            })
            .collect()
    }
}
/// Local infinity-norm estimates in the two log densities.
#[derive(Clone, Copy, Debug)]
pub struct LinearSolveDiagnostics {
    pub residual_norm: f64,
    pub evaluation_floor: f64,
    pub jacobian_inverse_norm: f64,
    pub condition_estimate: f64,
    pub export_displacement: f64,
    pub precision_bits: usize,
    pub refinement_iterations: usize,
    pub reason: &'static str,
}
impl LinearSolveDiagnostics {
    pub fn forward_error_estimate(&self) -> f64 {
        self.jacobian_inverse_norm * (self.residual_norm + self.evaluation_floor)
            + self.export_displacement
    }
}

struct Pair<T = f64> {
    u: [T; 2],
    residual: [T; 2],
    jacobian: [T; 4],
    floor: T,
    pressure: T,
    mu: T,
}
fn pair<T: Base>(
    u: [T; 2],
    rt: T,
    [vl, vv]: [T; 2],
    l: PureIsothermalValues<T>,
    v: PureIsothermalValues<T>,
) -> Pair<T> {
    let dp = (l.pressure - v.pressure) * vl / rt;
    let gl = vl * l.derivative.gradient[1];
    let gv = vv * v.derivative.gradient[1];
    let dm = (u[0] - u[1]) + (l.derivative.value - v.derivative.value) - (gl - gv);
    let kl = l.pressure_density_derivative / rt;
    let kv = v.pressure_density_derivative / rt;
    let scale = T::ONE
        + (u[0] - u[1]).abs()
        + l.derivative.value.abs()
        + v.derivative.value.abs()
        + gl.abs()
        + gv.abs();
    Pair {
        u,
        residual: [dp, dm],
        jacobian: [kl - dp, -vl / vv * kv, kl, -kv],
        floor: T::EPSILON * scale
            + vl * l.derivative.gradient_floor
            + vv * v.derivative.gradient_floor,
        pressure: v.pressure,
        mu: v.chemical_potential_over_rt,
    }
}

fn evaluate(c: &CompiledSystem, u: [f64; 2], w: &mut DriverLimits) -> Result<Pair> {
    w.evaluate()?;
    require(u[0] > u[1], "two-density ordering")?;
    let m = c.model().helmholtz().unwrap();
    let t = c.seed_temperature();
    let [vl, vv] = u.map(|v| (-v).exp());
    let l = m.pure_isothermal(t, vl, 1.).map_err(refusal)?;
    let v = m.pure_isothermal(t, vv, 1.).map_err(refusal)?;
    Ok(pair(u, R * t, [vl, vv], l, v))
}

fn replay(p: &polish::Point, i: usize, tol: f64) -> bool {
    let f = &p.at.phases[i];
    let rt = R * p.at.temperature;
    let rho = f.volume.recip();
    let fv = f.derivative.gradient[1];
    let pressure = rt * (rho - fv);
    let uncertainty = pressure_roundoff(rt, rho, fv) + rt * f.derivative.gradient_floor;
    let sample = PressurePoint {
        pressure,
        density: rho,
        uncertainty,
        ..Default::default()
    };
    pressure_cancellation(pressure, uncertainty)
        || !pressure_closure(&sample, rt, p.at.pressure, tol).requested_tolerance_met
}

// A binary64 endpoint can lose pressure to cancellation. Re-evaluate the
// reduced system in the core's wider arithmetic, then verify the exported rows.
fn refine(
    c: &CompiledSystem,
    p: &polish::Point,
    u: [f64; 2],
    liquid: usize,
    pressure_replay: bool,
    reference: bool,
    w: &mut DriverLimits,
) -> Result<(polish::Point, LinearSolveDiagnostics)> {
    let m = c.model().helmholtz().unwrap();
    let t = Wide::from_f64(c.seed_temperature());
    let evaluate = |u: [Wide; 2], w: &mut DriverLimits| -> Result<Pair<Wide>> {
        w.evaluate()?;
        let [vl, vv] = u.map(|x| (-x).exp());
        let l = m.pure_isothermal(t, vl, Wide::ONE).map_err(refusal)?;
        let v = m.pure_isothermal(t, vv, Wide::ONE).map_err(refusal)?;
        Ok(pair(u, Wide::from_f64(R) * t, [vl, vv], l, v))
    };
    let max = |[a, b]: [Wide; 2]| if a.abs() > b.abs() { a.abs() } else { b.abs() };
    let mut at = evaluate(u.map(Wide::from_f64), w)?;
    let mut refinement_iterations = 0;
    let mut reason = "";
    loop {
        let [a, b, d, e] = at.jacobian;
        let det = a * e - b * d;
        require(
            det.is_finite() && det != Wide::ZERO,
            "two-density Jacobian rank",
        )?;
        let [x, y] = at.residual;
        let delta = [(b * y - e * x) / det, (d * x - a * y) / det];
        let small = max(delta) <= Wide::from_f64(policy::EQUILIBRIUM_POLISH_CORRECTION.value);
        let next = |alpha: Wide| [at.u[0] + alpha * delta[0], at.u[1] + alpha * delta[1]];
        if max(at.residual) <= at.floor
            || next(Wide::ONE) == at.u
            || (!reference && !pressure_replay && small)
        {
            break;
        }
        if w.exhausted() {
            return Err(DeclaredError::Budget(None));
        }
        w.charge(Work {
            iterations: 1,
            ..Default::default()
        });
        let mut moved = None;
        for alpha in [1., 0.5, 0.25] {
            let v = next(Wide::from_f64(alpha));
            if v[0] <= v[1] || v == at.u {
                continue;
            }
            let candidate = evaluate(v, w)?;
            if candidate.pressure > Wide::ZERO && max(candidate.residual) < max(at.residual) {
                moved = Some(candidate);
                break;
            }
        }
        if let Some(candidate) = moved {
            refinement_iterations += 1;
            at = candidate
        } else {
            require(
                reference || (pressure_replay && small),
                "two-density correction did not contract at working precision",
            )?;
            reason = "no contracting wider correction";
            break;
        }
    }
    let packing =
        rows::phase::packing(m, c.seed_temperature(), &[1.], &m.active_parameter_values());
    let shift = Wide::from_f64(packing).log();
    let mut y = p.at.point.clone();
    for (i, u) in [liquid, 1 - liquid].into_iter().zip(at.u) {
        y[c.layout().phases()[i].volume.unwrap()] = (u + shift).checked_f64().map_err(refusal)?;
    }
    let target = at.pressure.checked_f64().map_err(refusal)?;
    y[c.layout().column(Coordinate::Pressure).unwrap()] = target;
    y[c.layout().primal_size()] = (at.mu + Wide::from_f64(p.at.standard.derivative[0][0]))
        .checked_f64()
        .map_err(refusal)?;
    w.evaluate()?;
    let mut endpoint = polish::Point::new(c, y.clone(), PrepareOptions::default())?;
    let tol = m.solver_options().value(policy::SolverOption::Density);
    if replay(&endpoint, liquid, tol) {
        let rho = endpoint.at.phases[liquid].volume.recip();
        let mut ws = Default::default();
        w.evaluate()?;
        let current = wider_pressure(m.parameters(), c.seed_temperature(), rho, &[1.], &mut ws)
            .map_err(refusal)?;
        let closure = pressure_closure(&current, R * c.seed_temperature(), target, tol);
        if !closure.requested_tolerance_met {
            let j = c.layout().phases()[liquid].volume.unwrap();
            if let Some((_, to, adjacent)) =
                adjacent_density(y[j], rho, packing, closure.signed_residual_pa < 0.)
            {
                y[j] = to;
                w.evaluate()?;
                let probe = wider_pressure(
                    m.parameters(),
                    c.seed_temperature(),
                    adjacent,
                    &[1.],
                    &mut ws,
                )
                .map_err(refusal)?;
                if probe.slope > 0.
                    && (probe.pressure - target).abs() < closure.signed_residual_pa.abs()
                {
                    w.evaluate()?;
                    let candidate = polish::Point::new(c, y, PrepareOptions::default())?;
                    if candidate.at.phases[liquid].volume < candidate.at.phases[1 - liquid].volume
                        && norm(&candidate.classified) <= c.inputs().policy.tolerances.row
                    {
                        endpoint = candidate
                    }
                }
            }
        }
    }
    require(
        norm(&endpoint.classified) <= c.inputs().policy.tolerances.row,
        "two-density exported rows miss the caller criterion",
    )?;
    // Check the densities actually exported by the packing chart. Reference
    // solves estimate at the internal point to avoid counting correlated
    // export residuals twice near coalescence.
    let exported =
        [liquid, 1 - liquid].map(|i| Wide::from_f64(endpoint.at.phases[i].volume.recip()).log());
    let displacement = max([exported[0] - at.u[0], exported[1] - at.u[1]]);
    if !reference {
        at = evaluate(exported, w)?;
    }
    let [a, b, d, e] = at.jacobian;
    let det = (a * e - b * d).abs();
    require(
        det.is_finite() && det != Wide::ZERO,
        "two-density Jacobian rank",
    )?;
    let inverse = ((e.abs() + b.abs()) / det)
        .checked_f64()
        .map_err(refusal)?
        .max(((d.abs() + a.abs()) / det).checked_f64().map_err(refusal)?);
    let condition = inverse
        * max([a.abs() + b.abs(), d.abs() + e.abs()])
            .checked_f64()
            .map_err(refusal)?;
    Ok((
        endpoint,
        LinearSolveDiagnostics {
            residual_norm: max(at.residual).checked_f64().map_err(refusal)?,
            evaluation_floor: at.floor.checked_f64().map_err(refusal)?,
            jacobian_inverse_norm: inverse,
            condition_estimate: condition,
            export_displacement: displacement.checked_f64().map_err(refusal)?,
            precision_bits: u64::BITS as usize,
            refinement_iterations,
            reason,
        },
    ))
}
fn improve(
    c: &CompiledSystem,
    pair: &mut Pair,
    u: [f64; 2],
    w: &mut DriverLimits,
    r: &mut EquilibriumResult,
) -> Result<bool> {
    match evaluate(c, u, w) {
        Ok(next) if positive(next.pressure) && norm(&next.residual) < norm(&pair.residual) => {
            *pair = next;
            Ok(true)
        }
        Ok(_) => Ok(false),
        Err(e @ (DeclaredError::DriverDefect(_) | DeclaredError::Budget(_))) => Err(e),
        Err(e) => {
            r.first_failure.get_or_insert(e);
            Ok(false)
        }
    }
}
pub(crate) fn run(
    c: &CompiledSystem,
    start: &StartPoint,
    reference: bool,
    w: &mut DriverLimits,
) -> Result<EquilibriumResult> {
    let before = w.consumed;
    let mut r = EquilibriumResult::empty(c);
    w.charge(Work {
        attempts: 1,
        ..Default::default()
    });
    let result = (|| {
        let m = c.model().helmholtz().unwrap();
        let shift =
            rows::phase::packing(m, c.seed_temperature(), &[1.], &m.active_parameter_values()).ln();
        let l = usize::from(c.phases()[0].kind == PhaseKind::Vapor);
        let blocks = c.layout().phases();
        let indices = [l, 1 - l].map(|i| blocks[i].volume.unwrap());
        let mut pair = evaluate(c, indices.map(|j| start.coordinates[j] - shift), w)?;
        let mut sub = pair.u;
        sub[1] += pair.residual[1];
        improve(c, &mut pair, sub, w, &mut r)?;
        let mut y = c.generic_point()?;
        for block in blocks {
            y[block.composition.start] = 0.;
            if let Some(i) = block.amount {
                y[i] = c.feed_total()
            }
        }
        loop {
            if w.exhausted()
                || w.consumed.iterations - before.iterations
                    >= policy::EQUILIBRIUM_MAX_ITERATIONS.value as usize
            {
                return Err(DeclaredError::Budget(None));
            }
            let jac = Matrix::new(2, 2, pair.jacobian.to_vec()).map_err(refusal)?;
            let lu = FullPivLU::factor(&jac, lu_controls(&jac)).map_err(refusal)?;
            require(lu.rank() == 2, "two-density Jacobian rank")?;
            let delta = lu.solve(&pair.residual.map(|v| -v)).map_err(refusal)?;
            let u = pair.u;
            let next = |a: f64| [u[0] + a * delta[0], u[1] + a * delta[1]];
            if positive(pair.pressure) {
                for (i, v) in indices.into_iter().zip(u) {
                    y[i] = shift + v
                }
                y[c.layout().column(Coordinate::Pressure).unwrap()] = pair.pressure;
                y[c.layout().primal_size()] =
                    pair.mu + c.standard_gibbs().first().copied().unwrap_or_default();
                let p = polish::Point::new(c, y.clone(), PrepareOptions::default())?;
                endpoint::retain(c, &p, &mut r);
                if r.requested_tolerance_met
                    && (norm(&delta) <= policy::EQUILIBRIUM_POLISH_CORRECTION.value
                        || norm(&pair.residual) <= pair.floor
                        || next(1.) == u)
                {
                    let x = lu.solve(&[1., 0.]).map_err(refusal)?;
                    let y = lu.solve(&[0., 1.]).map_err(refusal)?;
                    let inverse = (x[0].abs() + y[0].abs()).max(x[1].abs() + y[1].abs());
                    let mut diagnostics = LinearSolveDiagnostics {
                        residual_norm: norm(&pair.residual),
                        evaluation_floor: pair.floor,
                        jacobian_inverse_norm: inverse,
                        condition_estimate: inverse
                            * (0..2)
                                .map(|i| jac.row(i).iter().map(|v| v.abs()).sum::<f64>())
                                .fold(0., f64::max),
                        export_displacement: 0.,
                        precision_bits: f64::MANTISSA_DIGITS as usize,
                        refinement_iterations: 0,
                        reason: "",
                    };
                    let error = diagnostics.forward_error_estimate();
                    let pressure_replay = replay(
                        &p,
                        l,
                        m.solver_options().value(policy::SolverOption::Density),
                    );
                    let mut rank = polish::numerical_rank(&jac, &lu, "log_density");
                    let mut observation = ConditioningObservation {
                        operation: "two-density saturation".into(),
                        norm: "infinity".into(),
                        method: "inverse action".into(),
                        controls: vec![c.seed_temperature()],
                        error,
                        condition: diagnostics.condition_estimate,
                        criterion: policy::TWO_DENSITY_FORWARD_ERROR.name.into(),
                        criterion_value: policy::TWO_DENSITY_FORWARD_ERROR.value,
                        cause: String::new(),
                        ..Default::default()
                    };
                    let p = if reference
                        || error > policy::TWO_DENSITY_FORWARD_ERROR.value
                        || pressure_replay
                    {
                        observe_conditioning(&mut rank, observation.clone(), &u);
                        let (endpoint, wide) = refine(c, &p, u, l, pressure_replay, reference, w)?;
                        diagnostics = wide;
                        endpoint
                    } else {
                        p
                    };
                    observation.error = diagnostics.forward_error_estimate();
                    observation.condition = diagnostics.condition_estimate;
                    observation.precision_bits = diagnostics.precision_bits;
                    observation.export_displacement = diagnostics.export_displacement;
                    r.linear_solve_diagnostics = Some(diagnostics);
                    observation.point_kind = "endpoint".into();
                    observation.available = observation.error.is_finite();
                    observe_conditioning(&mut rank, observation, &u);
                    r.rank_records.push(Arc::new(rank));
                    r.raw_point = p.at.point.clone();
                    return endpoint::qualify(c, p, start, true, w, &mut r);
                }
            }
            w.charge(Work {
                iterations: 1,
                ..Default::default()
            });
            let mut moved = false;
            for alpha in [1., 0.5, 0.25, 0.125] {
                if improve(c, &mut pair, next(alpha), w, &mut r)? {
                    moved = true;
                    break;
                }
            }
            require(moved, "two-density rows did not contract")?
        }
    })();
    if let Err(e) = result {
        if matches!(e, DeclaredError::DriverDefect(_)) {
            return Err(e);
        }
        r.first_failure.get_or_insert(e.clone());
        r.failure = Some(e)
    }
    r.work_consumed = w.consumed.since(before);
    r.attempts.push(Attempt {
        kind: AttemptKind::Newton,
        origin: start.origin,
        work: r.work_consumed,
        limit: w.work_limit(),
        solver_settings: None,
        status: None,
        topology_event: r.topology_event,
        residual_norm: r.residual_norm,
        failure: r.failure.clone(),
    });
    Ok(r)
}
