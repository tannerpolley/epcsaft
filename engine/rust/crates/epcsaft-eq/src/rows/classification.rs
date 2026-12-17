//! Physical rows, dense derivatives, and numerical residual representations.
use super::*;
use epcsaft_core::WiderFloat;

#[derive(Debug, Clone)]
pub struct PointEvaluation {
    pub values: Vec<f64>,
    pub objective: f64,
    pub floor: f64,
}
pub fn evaluate_at(c: &CompiledSystem, at: &PhasePoint) -> Result<PointEvaluation> {
    let a = targets::row_kernel(c, at, &at.point, &[], false)?;
    let floor = at
        .phases
        .iter()
        .map(|f| f.derivative.gradient_floor)
        .fold(0., f64::max);
    Ok(PointEvaluation {
        values: a.rows,
        objective: if c.inputs().prescribed_liquid_composition.is_some() {
            f64::NAN
        } else {
            a.objective
        },
        floor,
    })
}
pub fn evaluate(c: &CompiledSystem, point: &[f64]) -> Result<PointEvaluation> {
    evaluate_at(c, &prepare_point(c, point, PrepareOptions::default())?)
}
pub fn chemical_row(
    c: &CompiledSystem,
    at: &PhasePoint,
    p: usize,
    i: usize,
    fraction: f64,
) -> Result<f64> {
    let f = at.phases.get(p).ok_or_else(|| invalid("phase index"))?;
    require(
        positive(fraction)
            && c.phases()[p].support.contains(&i)
            && !c.inputs().model.is_ideal_solution(),
        "chemical support or fraction",
    )?;
    let electric = c.layout().phases()[p]
        .charge_dual
        .and_then(|j| at.point.get(j))
        .copied()
        .unwrap_or(0.);
    Ok(
        (fraction / f.volume).ln() + f.derivative.gradient[2 + i] + at.standard.derivative[0][i]
            - reaction::species_plane(c, &at.point, i)
            - electric * c.inputs().species[i].charge as f64,
    )
}

pub fn jacobian_at(
    c: &CompiledSystem,
    at: &PhasePoint,
    constraints_only: bool,
) -> Result<Vec<f64>> {
    let n = at.point.len();
    let rows: Vec<_> = if constraints_only {
        c.layout().constraint_rows().collect()
    } else {
        (0..c.layout().rows().len()).collect()
    };
    let mut jac = vec![0.; n * rows.len()];
    for j in 0..n {
        let y = first(at, j);
        let a = targets::row_kernel(c, at, &y, &[], false)?;
        for (i, &r) in rows.iter().enumerate() {
            jac[i * n + j] = a.rows[r].mixed();
        }
    }
    Ok(jac)
}
fn first(at: &PhasePoint, j: usize) -> Vec<Jet<f64, 2>> {
    at.point
        .iter()
        .enumerate()
        .map(|(i, &v)| Jet::seed(v, &[f64::from(i == j)]))
        .collect()
}
pub fn objective_gradient_at(c: &CompiledSystem, at: &PhasePoint) -> Result<Vec<f64>> {
    if c.layout().feasibility() {
        return Ok(vec![0.; at.point.len()]);
    }
    (0..at.point.len())
        .map(|j| {
            Ok(kernel(c, at, &first(at, j), &[], false, false)?
                .objective
                .mixed())
        })
        .collect()
}
fn second(
    at: &PhasePoint,
    mut value: impl FnMut(&[Jet<f64, 4>]) -> Result<Jet<f64, 4>>,
) -> Result<Vec<f64>> {
    let n = at.point.len();
    let mut h = vec![0.; n * n];
    for i in 0..n {
        for j in 0..=i {
            let y = at
                .point
                .iter()
                .enumerate()
                .map(|(l, &v)| Jet::seed(v, &[f64::from(l == i), f64::from(l == j)]))
                .collect::<Vec<_>>();
            let v = value(&y)?.mixed();
            require(v.is_finite(), "nonfinite curvature")?;
            h[i * n + j] = v;
            h[j * n + i] = v;
        }
    }
    Ok(h)
}
pub fn objective_hessian_at(c: &CompiledSystem, at: &PhasePoint) -> Result<Vec<f64>> {
    if c.layout().feasibility() {
        return Ok(vec![0.; at.point.len().pow(2)]);
    }
    second(at, |y| Ok(kernel(c, at, y, &[], false, false)?.objective))
}
pub fn constraint_hessian_at(
    c: &CompiledSystem,
    at: &PhasePoint,
    lambda: &[f64],
) -> Result<Vec<f64>> {
    let rows = c.layout().constraint_rows().collect::<Vec<_>>();
    require(
        lambda.is_empty() || lambda.len() == rows.len(),
        "constraint multiplier count",
    )?;
    if lambda.iter().all(|&v| v == 0.) {
        return Ok(vec![0.; at.point.len().pow(2)]);
    }
    second(at, |y| {
        let a = targets::row_kernel(c, at, y, &[], c.layout().feasibility())?;
        Ok(rows
            .iter()
            .zip(lambda)
            .fold(Jet::ZERO, |s, (&i, &v)| s + Jet::from_f64(v) * a.rows[i]))
    })
}
pub fn hessian_at(c: &CompiledSystem, at: &PhasePoint, lambda: &[f64]) -> Result<Vec<f64>> {
    let mut h = objective_hessian_at(c, at)?;
    for (v, g) in h.iter_mut().zip(constraint_hessian_at(c, at, lambda)?) {
        *v += g;
    }
    Ok(h)
}

/// UV entropy Lagrangian with endpoint multipliers 1/T, P/T and frozen
/// species chemical potentials. Account for the phase normalization rows.
pub fn entropy_hessian_at(c: &CompiledSystem, at: &PhasePoint) -> Result<Vec<f64>> {
    let m = c
        .model()
        .helmholtz()
        .and_then(|m| m.thermochemistry())
        .ok_or_else(|| unavailable("missing entropy reference"))?;
    let mut mu = vec![0.; c.inputs().species.len()];
    let rt = R * at.temperature;
    for (p, f) in at.phases.iter().enumerate() {
        for &i in &c.phases()[p].support {
            let interval = ideal::interval(&m.component_intervals[i], at.temperature)
                .ok_or_else(|| unavailable("missing entropy interval"))?;
            let th = ideal::thermal(&interval.correlation, at.temperature, m.standard_pressure)
                .map_err(invalid)?;
            mu[i] = (f.composition[i] * rt / (f.volume * m.standard_pressure)).ln()
                + f.derivative.gradient[2 + i]
                + th.h / rt
                - th.s / R;
        }
    }
    let mut grad = vec![0.; at.point.len()];
    type J = Jet<f64, 4>;
    let mut h = second(at, |y| {
        let a = kernel(c, at, y, &[], true, true)?;
        let g = Geometry::new(c, y, &[])?;
        let material = g
            .phases
            .iter()
            .fold(J::ZERO, |s, f| s + f.amount * dot(&mu, &f.x));
        let v = -a.entropy / J::from_f64(R)
            + (a.internal + J::from_f64(at.pressure) * a.volume) / J::from_f64(rt)
            - material;
        if let Some(i) = y.iter().position(|a| a.lanes()[1] != 0.) {
            grad[i] = v.lanes()[1];
        }
        Ok(v)
    })?;
    let n = grad.len();
    for (p, b) in c.layout().phases().iter().enumerate() {
        let x = &at.phases[p].composition;
        let normal = -sum(&grad[b.composition.clone()]) / sum(x);
        for (j, &i) in b.composition.clone().zip(&c.phases()[p].support) {
            grad[j] += normal * x[i];
            h[j * n + j] += normal * x[i];
        }
    }
    for (j, &v) in grad.iter().enumerate().take(c.layout().primal_size()) {
        let scale = if c.layout().columns()[j] == Coordinate::Temperature {
            at.temperature
        } else {
            1.
        };
        require(
            v.abs() * scale / at.feed_total <= c.inputs().policy.tolerances.row,
            "entropy Lagrangian stationarity defect",
        )?;
    }
    Ok(h)
}

fn moiety_sizes(c: &CompiledSystem, at: &PhasePoint, i: usize) -> (f64, f64) {
    let b = c.b().row(i);
    let size = |x: &[f64]| b.iter().zip(x).map(|(&a, &v)| a.abs() * v).sum::<f64>();
    let mut terms = at
        .phases
        .iter()
        .map(|f| f.amount * size(&f.composition))
        .sum::<f64>();
    for s in c.solids() {
        if let Some(j) = s.column {
            terms += (s.balance[i] * at.point[j]).abs();
        }
    }
    (size(&at.feed), terms)
}
pub fn trace_moiety_relative(
    c: &CompiledSystem,
    at: &PhasePoint,
    values: &[f64],
    width: usize,
) -> Vec<f64> {
    let mut result = values.to_vec();
    if width == 0 || values.len() != c.layout().rows().len() * width {
        return result;
    }
    for (r, row) in c.layout().rows().iter().enumerate() {
        if row.kind != RowKind::Moiety {
            continue;
        }
        let (inventory, terms) = moiety_sizes(c, at, row.index);
        let size = inventory.max(terms) / at.feed_total;
        if size > 0. && size <= policy::EQUILIBRIUM_TRACE_MOIETY_FRACTION.value {
            for a in &mut result[r * width..(r + 1) * width] {
                *a /= size;
            }
        }
    }
    result
}
pub fn numerical_rows(
    c: &CompiledSystem,
    at: &PhasePoint,
    values: &[f64],
    width: usize,
) -> Vec<f64> {
    numerical_rows_with_sizes(c, at, values, width, at)
}
/// During polish a trial keeps the trace divisors of its base point.
pub fn numerical_rows_with_sizes(
    c: &CompiledSystem,
    at: &PhasePoint,
    values: &[f64],
    width: usize,
    sizes: &PhasePoint,
) -> Vec<f64> {
    let mut result = trace_moiety_relative(c, sizes, values, width);
    if (width != 1 && width != at.point.len()) || values.len() != c.layout().rows().len() * width {
        return result;
    }
    for &(r, p) in c.log_charge_rows() {
        let block = &c.layout().phases()[p];
        let charges = block
            .composition
            .clone()
            .zip(&c.phases()[p].support)
            .filter_map(|(j, &i)| {
                let z = c.inputs().species[i].charge as f64;
                (z != 0.).then(|| (j, z, at.point[j] + z.abs().ln()))
            })
            .collect::<Vec<_>>();
        let log_sum = |positive| {
            let terms = charges
                .iter()
                .filter(|(_, z, _)| (*z > 0.) == positive)
                .map(|a| a.2);
            let max = terms.clone().fold(f64::NEG_INFINITY, f64::max);
            max + terms.map(|v| (v - max).exp()).sum::<f64>().ln()
        };
        let logs = [log_sum(true), log_sum(false)];
        if width == 1 {
            result[r] = logs[0] - logs[1];
        } else {
            result[r * width..(r + 1) * width].fill(0.);
            for (j, z, v) in charges {
                result[r * width + j] = (v - logs[usize::from(z < 0.)]).exp().copysign(z);
            }
        }
    }
    result
}
pub fn classified_residuals(c: &CompiledSystem, at: &PhasePoint, values: &[f64]) -> Vec<f64> {
    let mut result = trace_moiety_relative(c, at, values, 1);
    if values.len() != c.layout().rows().len() {
        return result;
    }
    if !c.log_charge_rows().is_empty() {
        let numerical = numerical_rows(c, at, values, 1);
        for &(r, _) in c.log_charge_rows() {
            result[r] = result[r]
                .abs()
                .max(numerical[r].abs())
                .copysign(numerical[r]);
        }
    }
    if !c.layout().feasibility() {
        for (r, row) in c.layout().rows().iter().enumerate() {
            let f = &at.phases[row.phase];
            match row.kind {
                RowKind::Chemical if at.clamped[r].is_none() => {
                    result[r] *= f.amount * f.composition[row.index] / at.feed_total
                }
                RowKind::Pressure => result[r] *= f.amount / at.feed_total,
                _ => {}
            }
        }
    }
    result
}
/// Replay the returned logarithmic state before cancellation in the pure
/// coexistence rows. The reported coordinates remain the binary64 endpoint.
pub(crate) fn pure_residual(c: &CompiledSystem, at: &PhasePoint) -> Result<Option<Vec<f64>>> {
    use WiderFloat as W;
    if !crate::driver::two_density::eligible(c)
        || at.clamped.iter().any(Option::is_some)
        || c.inputs().prescribed_liquid_composition.is_some()
        || c.inputs().loading.is_some()
    {
        return Ok(None);
    }
    let m = c.model().helmholtz().unwrap();
    let k = W::from_f64;
    let t = k(at.temperature);
    let theta = m
        .active_parameter_values()
        .into_iter()
        .map(k)
        .collect::<Vec<_>>();
    let point = at.point.iter().copied().map(k).collect::<Vec<_>>();
    let mut phases = Vec::new();
    for block in c.layout().phases() {
        let x = point[block.composition.start].exp();
        let v = phase::packing(m, t, &[x], &theta) / point[block.volume.unwrap()].exp();
        let pure = m.pure_isothermal(t, v, x).map_err(invalid)?;
        phases.push((x, v, pure));
    }
    let mut residual = Vec::new();
    for row in c.layout().rows() {
        let (x, v, pure) = &phases[row.phase];
        let value = match row.kind {
            RowKind::Chemical => {
                pure.chemical_potential_over_rt + k(at.standard.derivative[0][0])
                    - reaction::species_plane(c, &point, 0)
            }
            RowKind::Pressure => {
                *v * (W::ONE / *v - pure.derivative.gradient[1] - k(at.pressure) / (k(R) * t))
            }
            RowKind::Normalization => *x - W::ONE,
            RowKind::Moiety => {
                let total = phases
                    .iter()
                    .zip(&at.phases)
                    .fold(W::ZERO, |s, ((x, _, _), f)| s + k(f.amount) * *x);
                k(c.b()[(row.index, 0)]) * (total - k(at.feed[0])) / k(at.feed_total)
            }
            _ => return Ok(None),
        };
        residual.push(value.checked_f64().map_err(invalid)?);
    }
    Ok(Some(residual))
}

#[derive(Clone, Debug)]
pub struct RowUncertainty {
    pub terms: Vec<f64>,
    pub inner: Vec<f64>,
}
pub fn row_uncertainty_at(c: &CompiledSystem, at: &PhasePoint) -> Result<RowUncertainty> {
    let mut terms = vec![1.; c.layout().rows().len()];
    let mut inner = vec![0.; terms.len()];
    let mut errors = vec![];
    for f in &at.phases {
        let d = &f.derivative;
        let mut error = vec![d.gradient_floor; d.gradient.len()];
        if let Some(m) = c.model().helmholtz().filter(|_| !at.thermal) {
            let k = WiderFloat::from_f64;
            let x = f.composition.iter().copied().map(k).collect::<Vec<_>>();
            // Only first derivatives enter the row error. Replaying the
            // full Hessian would require unrelated second-order site solves.
            let mut seed = vec![WiderFloat::ZERO; 2 + x.len() + m.active_parameters().len()];
            for (j, e) in error
                .iter_mut()
                .enumerate()
                .take(2 + f.composition.len())
                .skip(1)
            {
                if j >= 2 && f.composition[j - 2] == 0. && c.inputs().species[j - 2].charge != 0 {
                    continue;
                }
                let h = if j == 1 { f.volume } else { 1. };
                seed[j] = k(h);
                let wide = m
                    .residual_contraction(k(at.temperature), k(f.volume), &x, &[&seed])
                    .map_err(invalid)?
                    / k(h);
                seed[j] = WiderFloat::ZERO;
                let diff = (wide - k(d.gradient[j]))
                    .abs()
                    .checked_f64()
                    .map_err(invalid)?;
                *e = e.max(diff);
                if !d.site_fractions.is_empty() && (j == 1 || f.composition[j - 2] > 0.) {
                    let path = [at.temperature, f.volume]
                        .into_iter()
                        .chain(f.composition.iter().copied())
                        .collect::<Vec<_>>();
                    let mut axis = vec![0.; path.len()];
                    axis[j] = h;
                    *e = e.max(
                        m.residual_coefficient_errors(&[path, axis], &d.site_fractions)
                            .map_err(invalid)?[1]
                            / h,
                    );
                }
            }
        }
        errors.push(error);
    }
    for (r, row) in c.layout().rows().iter().enumerate() {
        if c.inputs().model.is_ideal_solution() {
            break;
        }
        let p = row.phase;
        let i = row.index;
        let f = &at.phases[p];
        match row.kind {
            RowKind::Chemical if at.clamped[r].is_none() => {
                terms[r] += ((f.composition[i] / f.volume).ln()
                    + f.derivative.gradient[2 + i]
                    + at.standard.derivative[0][i])
                    .abs();
                inner[r] = errors[p][2 + i];
            }
            RowKind::Pressure => inner[r] = f.volume * errors[p][1],
            RowKind::Moiety => {
                terms[r] =
                    (dot(c.b().row(i), &at.feed).abs() + moiety_sizes(c, at, i).1) / at.feed_total
            }
            RowKind::Enthalpy | RowKind::Entropy | RowKind::InternalEnergy => {
                for (f, e) in at.phases.iter().zip(&errors) {
                    inner[r] +=
                        f.amount / at.feed_total * (at.temperature * e[0] + f.volume * e[1]);
                }
            }
            _ => {}
        }
    }
    Ok(RowUncertainty { terms, inner })
}

pub fn classified_residual_norm(c: &CompiledSystem, point: &[f64]) -> Result<f64> {
    let at = prepare_point(c, point, Default::default())?;
    let rows = evaluate_at(c, &at)?;
    Ok(classified_residuals(c, &at, &rows.values)
        .into_iter()
        .map(f64::abs)
        .fold(0., f64::max))
}

/// Control Jacobian, including the free intensive columns in their physical
/// coordinates. An unavailable action leaves its column nonnumeric.
pub fn lever_jacobian(c: &CompiledSystem, point: &[f64]) -> Result<Vec<f64>> {
    require(
        c.inputs().prescribed_liquid_composition.is_none(),
        "no feed for prescribed liquid",
    )?;
    if !c.reference_diagnostics().is_empty() {
        return Err(unavailable("reference lever derivatives unavailable"));
    }
    let mut at = prepare_point(
        c,
        point,
        PrepareOptions {
            parameter_actions: true,
            ..Default::default()
        },
    )?;
    let n = c.layout().unknown_count();
    at.point.resize(n, 0.);
    let width = control_width(c);
    let mut jac = vec![f64::NAN; c.layout().rows().len() * width];
    let mut state = [at.point.clone(), vec![0.; n]];
    let mut control = vec![0.; width];
    for i in 0..width {
        control[i] = 1.;
        if let Some(&coordinate) = [Coordinate::Temperature, Coordinate::Pressure].get(i)
            && let Some(j) = c.layout().column(coordinate)
        {
            state[1][j] = 1.;
        }
        let series = evaluate_row_series(c, &at, &state, &control)?;
        if let Some(row) = series.rows.get(1) {
            for (r, &value) in row.iter().enumerate() {
                jac[r * width + i] = value;
            }
        }
        control[i] = 0.;
        state[1].fill(0.);
    }
    Ok(jac)
}

/// Temperature and log molar density in the pure critical chart.
pub(crate) fn critical_gradients(
    c: &CompiledSystem,
    at: &PhasePoint,
) -> Result<crate::math::Matrix> {
    let n = at.point.len();
    let mut g = crate::math::Matrix::from_fn(2, n, |_, _| 0.);
    for j in 0..n {
        let geo = Geometry::new(c, &first(at, j), &[])?;
        let f = &geo.phases[0];
        g[(0, j)] = geo.t.mixed();
        g[(1, j)] = (sum(&f.x) / f.v).log().mixed();
    }
    Ok(g)
}
