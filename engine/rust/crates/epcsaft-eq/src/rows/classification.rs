//! Physical rows, dense derivatives, and numerical residual representations.
use super::*;
use epcsaft_core::WiderFloat;

#[derive(Debug, Clone)]
pub struct PointEvaluation {
    pub values: Vec<f64>,
    pub conditions: Vec<crate::open::ConditionValue<f64>>,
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
        conditions: a.conditions,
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
    let mut y = Vec::with_capacity(n);
    let mut a = Kernel::new(false, false);
    for j in 0..n {
        seed_first(at, j, &mut y);
        targets::row_kernel_into(c, at, &y, &[], &mut a)?;
        for (i, &r) in rows.iter().enumerate() {
            jac[i * n + j] = a.rows[r].mixed();
        }
    }
    Ok(jac)
}
/// PH compares -S/R, PS compares H/R. Project each extensive value on
/// the defining face before comparing two independently corrected states.
pub(crate) fn face_potential(
    c: &CompiledSystem,
    at: &PhasePoint,
    d: &crate::solids::DefiningRows<'_>,
) -> Result<(f64, f64)> {
    let mut a = Kernel::new(false, true);
    let mut gradient = Vec::with_capacity(at.point.len());
    let mut value = 0.;
    for j in 0..at.point.len() {
        a.evaluate(c, at, &first(at, j), &[])?;
        let v = if c.inputs().specification.pair() == Some(FlashPair::Ph) {
            -a.entropy
        } else {
            a.enthalpy
        };
        value = v.center() / R;
        gradient.push(v.mixed() / R);
    }
    // A provisional face may still have a supersaturated absent solid.
    // Use its defining rows directly, before final KKT admission.
    let g = crate::math::Matrix::new(1, gradient.len(), gradient).map_err(invalid)?;
    let error = crate::sensitivity::linear_error(
        d.jacobian,
        d.physical_scale,
        d.residual,
        d.row_floor,
        &g,
        d.policy,
    )
    .map_err(invalid)?
    .radius[0];
    Ok((value, error + f64::EPSILON * value.abs()))
}

pub(crate) fn solid_temperature_slopes(c: &CompiledSystem, at: &PhasePoint) -> Result<Vec<f64>> {
    let Some(j) = c.layout().column(Coordinate::Temperature) else {
        return Ok(vec![0.; c.solids().len()]);
    };
    let y = first(at, j);
    let geo = Geometry::new(c, &y, &[])?;
    let mut a = Kernel::new(false, false);
    reaction::standards(c, at, &geo, &[], &mut a.standards)?;
    a.plane
        .extend((0..a.standards.len()).map(|i| reaction::species_plane(c, &y, i)));
    reaction::solids(c, at, &geo, &y, &[], &mut a)?;
    Ok(a.solid_gibbs.iter().map(|x| x.mixed()).collect())
}

fn first(at: &PhasePoint, j: usize) -> Vec<Jet<f64, 2>> {
    let mut y = Vec::with_capacity(at.point.len());
    seed_first(at, j, &mut y);
    y
}
fn seed_first(at: &PhasePoint, j: usize, y: &mut Vec<Jet<f64, 2>>) {
    y.clear();
    y.extend(
        at.point
            .iter()
            .enumerate()
            .map(|(i, &v)| Jet::seed(v, &[f64::from(i == j)])),
    );
}
// Fixed-T,P Gibbs cells use log x, N, log eta. The packing coefficient is
// linear in x, so dV/d(log x_i) is the component's contribution to V.
pub(crate) fn gibbs_blocks(c: &CompiledSystem) -> bool {
    let a = c.inputs();
    c.model()
        .helmholtz()
        .is_some_and(|m| !m.parameters().fixed.ideal_gas)
        && (a.species.iter().any(|s| s.charge != 0)
            || (c.phases().len() > 1 && a.reactions.is_empty()))
        && !c.layout().feasibility()
        && c.condition().is_none()
        && !a.specification.temperature.is_free()
        && !a.specification.pressure.is_free()
        && a.specification.targets.is_empty()
        && c.solids().is_empty()
        && a.loading.is_none()
        && a.prescribed_liquid_composition.is_none()
        && c.layout().constraint_rows().all(|r| {
            matches!(
                c.layout().rows()[r].kind,
                RowKind::Moiety | RowKind::Normalization | RowKind::Electro
            )
        })
}
fn gibbs_derivative(c: &CompiledSystem, at: &PhasePoint, second: bool) -> Result<Vec<f64>> {
    let n = at.point.len();
    let mut out = vec![0.; if second { n * n } else { n }];
    let m = c.model().helmholtz().unwrap();
    let theta = m.active_parameter_values();
    for ((f, b), spec) in at.phases.iter().zip(c.layout().phases()).zip(c.phases()) {
        let pressure = f.pressure / (R * at.temperature);
        let x = &f.composition;
        let d = &f.derivative;
        let w = d.gradient.len();
        let v = f.volume;
        let a = f.amount;
        let l = b.volume.unwrap();
        let sx = sum(x);
        let gv = d.gradient[1] - sx / v + pressure;
        let mut terms = vec![];
        let mut component = vec![0.; x.len()];
        for (j, &i) in b.composition.clone().zip(&spec.support) {
            component[i] = x[i];
            let dv = phase::packing(m, at.temperature, &component, &theta) / f.eta;
            component[i] = 0.;
            let mu = d.gradient[2 + i] + (x[i] / v).ln() + at.standard.derivative[0][i];
            terms.push((j, i, dv, mu));
        }
        if !second {
            if let Some(k) = b.amount {
                out[k] = d.value
                    + ideal::mechanical(x, v, 1., false).map_err(invalid)?
                    + pressure * v
                    + dot(&at.standard.derivative[0], x);
            }
            out[l] = -v * a * gv;
            for (j, i, dv, mu) in terms {
                out[j] = a * (mu * x[i] + gv * dv)
            }
            continue;
        }
        require(
            d.hessian.len() == w * w,
            "complete phase Hessian before differentiating",
        )?;
        let mut put = |i: usize, j: usize, value: f64| {
            out[i * n + j] = value;
            out[j * n + i] = value;
        };
        let hvv = a * (d.hessian[w + 1] + sx / (v * v));
        let hxv = |i: usize| a * (d.hessian[(2 + i) * w + 1] - 1. / v);
        put(l, l, v * v * hvv + a * gv * v);
        if let Some(k) = b.amount {
            put(l, k, -v * gv)
        }
        for &(j, i, dv, mu) in &terms {
            put(j, l, -v * (x[i] * hxv(i) + dv * hvv) - a * gv * dv);
            if let Some(k) = b.amount {
                put(j, k, mu * x[i] + gv * dv)
            }
            for &(k, h, du, _) in &terms {
                if k > j {
                    break;
                }
                let diagonal = if i == h {
                    a * x[i] + a * mu * x[i] + a * gv * dv
                } else {
                    0.
                };
                put(
                    j,
                    k,
                    a * (x[i] * (x[h] * d.hessian[(2 + i) * w + 2 + h]))
                        + x[i] * hxv(i) * du
                        + dv * hxv(h) * x[h]
                        + dv * hvv * du
                        + diagonal,
                );
            }
        }
    }
    require(
        out.iter().all(|x| x.is_finite()),
        "nonfinite Gibbs derivative",
    )?;
    Ok(out)
}
fn constraint_blocks(c: &CompiledSystem, at: &PhasePoint, lambda: &[f64]) -> Result<Vec<f64>> {
    let n = at.point.len();
    let mut h = vec![0.; n * n];
    for (r, &weight) in c.layout().constraint_rows().zip(lambda) {
        let row = &c.layout().rows()[r];
        for (p, (f, b)) in at.phases.iter().zip(c.layout().phases()).enumerate() {
            if row.kind != RowKind::Moiety && p != row.phase {
                continue;
            }
            for (j, &i) in b.composition.clone().zip(&c.phases()[p].support) {
                let coeff = match row.kind {
                    RowKind::Moiety => c.b()[(row.index, i)] / c.feed_total(),
                    RowKind::Electro => c.inputs().species[i].charge as f64,
                    _ => 1.,
                };
                let v = weight * coeff * f.composition[i];
                if row.kind == RowKind::Moiety {
                    h[j * n + j] += v * f.amount;
                    if let Some(k) = b.amount {
                        h[k * n + j] += v;
                        h[j * n + k] += v;
                    }
                } else {
                    h[j * n + j] += v;
                }
            }
        }
    }
    require(h.iter().all(|x| x.is_finite()), "nonfinite curvature")?;
    Ok(h)
}
pub fn objective_gradient_at(c: &CompiledSystem, at: &PhasePoint) -> Result<Vec<f64>> {
    if c.layout().feasibility() {
        return Ok(vec![0.; at.point.len()]);
    }
    if gibbs_blocks(c) {
        return gibbs_derivative(c, at, false);
    }
    let mut a = Kernel::new(false, false);
    let mut y = Vec::with_capacity(at.point.len());
    (0..at.point.len())
        .map(|j| {
            seed_first(at, j, &mut y);
            a.evaluate(c, at, &y, &[])?;
            Ok(a.objective.mixed())
        })
        .collect()
}
fn second(
    at: &PhasePoint,
    mut value: impl FnMut(&[Jet<f64, 4>]) -> Result<Jet<f64, 4>>,
) -> Result<Vec<f64>> {
    let n = at.point.len();
    let mut h = vec![0.; n * n];
    let mut y = Vec::with_capacity(n);
    for i in 0..n {
        for j in 0..=i {
            y.clear();
            y.extend(
                at.point
                    .iter()
                    .enumerate()
                    .map(|(l, &v)| Jet::seed(v, &[f64::from(l == i), f64::from(l == j)])),
            );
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
    thermodynamic_hessian_at(c, at)
}
pub(crate) fn thermodynamic_hessian_at(c: &CompiledSystem, at: &PhasePoint) -> Result<Vec<f64>> {
    if gibbs_blocks(c) {
        return gibbs_derivative(c, at, true);
    }
    let mut terms = Kernel::new(false, false);
    second(at, |y| {
        terms.evaluate(c, at, y, &[])?;
        if c.topology().rigid_count() > 0 {
            let mut value = terms.objective;
            for (f, center) in terms
                .geometry
                .as_ref()
                .unwrap()
                .phases
                .iter()
                .zip(&at.phases)
            {
                if f.rigid {
                    value += Jet::from_f64(center.pressure / (R * at.temperature)) * f.amount * f.v;
                }
            }
            return Ok(value);
        }
        // The TV objective is Helmholtz energy. Certification needs the
        // Lagrangian curvature, including P/(RT) times the volume Hessian
        // at the solved pressure (a fixed multiplier in this differentiation).
        if c.inputs()
            .specification
            .pair()
            .is_some_and(FlashPair::isochoric)
        {
            Ok(terms.objective + Jet::from_f64(at.pressure / (R * at.temperature)) * terms.volume)
        } else {
            Ok(terms.objective)
        }
    })
}
pub fn constraint_hessian_at(
    c: &CompiledSystem,
    at: &PhasePoint,
    lambda: &[f64],
) -> Result<Vec<f64>> {
    constraint_curvature(c, at, lambda, true)
}

pub(crate) fn constraint_curvature(
    c: &CompiledSystem,
    at: &PhasePoint,
    lambda: &[f64],
    contract_phases: bool,
) -> Result<Vec<f64>> {
    let rows = c.layout().constraint_rows().collect::<Vec<_>>();
    require(
        lambda.is_empty() || lambda.len() == rows.len(),
        "constraint multiplier count",
    )?;
    if lambda.iter().all(|&v| v == 0.) {
        return Ok(vec![0.; at.point.len().pow(2)]);
    }
    if gibbs_blocks(c) {
        return constraint_blocks(c, at, lambda);
    }
    // Keep the original summation order on nonreactive boundaries. Near
    // phase coalescence, regrouping these terms can move the solved pressure.
    let contract = contract_phases
        && c.layout().feasibility()
        && !c.inputs().reactions.is_empty()
        && c.inputs().specification.pressure.is_free()
        && !c.inputs().specification.temperature.is_free()
        && c.condition().is_none()
        && !phase::has_calorics(c)
        && c.model().helmholtz().is_some();
    let mut a = Kernel::new(c.layout().feasibility() && !contract, false);
    let mut h = second(at, |y| {
        targets::row_kernel_into(c, at, y, &[], &mut a)?;
        Ok(rows
            .iter()
            .zip(lambda)
            .fold(Jet::ZERO, |s, (&i, &v)| s + Jet::from_f64(v) * a.rows[i]))
    })?;
    if contract {
        add_phase_curvature(c, at, &rows, lambda, &mut h)?;
    }
    Ok(h)
}

// The labelled row kernel already differentiates the chart, the factor -v
// in the pressure row, and all first and second energy terms. Only the
// phase-local D³F[sum(lambda_i e_i), Dq, Dq] remains.
fn add_phase_curvature(
    c: &CompiledSystem,
    at: &PhasePoint,
    rows: &[usize],
    lambda: &[f64],
    h: &mut [f64],
) -> Result<()> {
    let m = c.model().helmholtz().unwrap();
    let n = at.point.len();
    for (p, f) in at.phases.iter().enumerate() {
        let mut fixed = vec![0.; f.derivative.gradient.len()];
        for (&r, &weight) in rows.iter().zip(lambda) {
            let row = &c.layout().rows()[r];
            if row.phase == p && at.clamped[r].is_none() {
                match row.kind {
                    RowKind::Chemical => fixed[2 + row.index] += weight,
                    RowKind::Pressure => fixed[1] -= weight * f.volume,
                    _ => {}
                }
            }
        }
        if fixed.iter().all(|&a| a == 0.) {
            continue;
        }
        let block = &c.layout().phases()[p];
        let columns = block
            .composition
            .clone()
            .chain(block.volume)
            .collect::<Vec<_>>();
        let mut axes = Vec::with_capacity(columns.len());
        let mut y = Vec::with_capacity(n);
        for &j in &columns {
            seed_first(at, j, &mut y);
            let g = Geometry::new(c, &y, &[])?;
            let phase = &g.phases[p];
            let mut axis = vec![0.; fixed.len()];
            axis[1] = phase.v.mixed();
            for (a, x) in axis[2..].iter_mut().zip(&phase.x) {
                *a = x.mixed();
            }
            axes.push(axis);
        }
        let (status, triangle) = m
            .contracted_energy_hessian(at.temperature, f.volume, &f.composition, &[fixed], &axes)
            .map_err(invalid)?;
        if status != epcsaft_props::actions::PropertyActionStatus::Available {
            return Err(unavailable(format!("energy order 3: {status:?}")));
        }
        let mut k = 0;
        for (a, &i) in columns.iter().enumerate() {
            for &j in &columns[..=a] {
                h[i * n + j] += triangle[k];
                h[j * n + i] = h[i * n + j];
                k += 1;
            }
        }
    }
    require(h.iter().all(|v| v.is_finite()), "nonfinite curvature")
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
    let g = Geometry::new(c, &at.point, &[])?;
    let (thermal, pressure) = targets::thermal_reference(c, &g, &[], &at.present, &[], None)?;
    let rt = R * at.temperature;
    // The physical plane differs from the density gauge by a conserved
    // reference offset. Each phase has its own electroneutrality multiplier.
    let mu = c
        .layout()
        .phases()
        .iter()
        .map(|b| {
            let electric = b.charge_dual.map_or(0., |j| at.point[j]);
            thermal
                .iter()
                .enumerate()
                .map(|(i, th)| {
                    reaction::species_plane(c, &at.point, i)
                        + electric * f64::from(c.inputs().species[i].charge)
                        - at.standard.derivative[0][i]
                        + (rt / pressure).ln()
                        + th[0] / rt
                        - th[1] / R
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut grad = vec![0.; at.point.len()];
    type J = Jet<f64, 4>;
    let mut a = Kernel::new(true, true);
    let mut h = second(at, |y| {
        let g = Geometry::new(c, y, &[])?;
        kernel_at(c, at, y, &[], &g, &mut a)?;
        let material = g
            .phases
            .iter()
            .zip(&mu)
            .fold(J::ZERO, |s, (f, plane)| s + f.amount * dot(plane, &f.x));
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
    for (solid, s) in c.solids().iter().enumerate() {
        if let Some(j) = s.column {
            terms += (reaction::solid_balance(c, &at.point, solid, i) * at.point[j]).abs();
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
    if c.augmented()
        || c.path.is_some()
        || !crate::driver::two_density::eligible(c)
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
                if !d.site_fractions.is_empty() {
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
            RowKind::Fugacity | RowKind::WaterActivity | RowKind::PH | RowKind::Redox => {
                let condition = &c.topology().titrants[i].condition;
                let mut add = |j: usize, w: f64| {
                    if w != 0. {
                        terms[r] += w.abs()
                            * (((f.composition[j] / f.volume).ln()).abs()
                                + f.derivative.gradient[2 + j].abs());
                        inner[r] += w.abs() * errors[p][2 + j];
                    }
                };
                if let Some(st) = &c.open_standards[i] {
                    for (j, &w) in st.request.weights.iter().enumerate() {
                        add(j, w);
                    }
                    terms[r] += st.value.abs();
                } else if let crate::open::OpenCondition::Fugacity { species, .. } = condition {
                    add(*species, 1.);
                }
            }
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
    let audit = if c.augmented() {
        inventory_audit(c, &at)
    } else {
        0.
    };
    Ok(classified_residuals(c, &at, &rows.values)
        .into_iter()
        .map(f64::abs)
        .fold(audit, f64::max))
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

/// Partial D_ab F for two independently labelled control and state tangents.
/// The missing state lane is supplied by the implicit solve J y_ab = -D_ab F.
pub(crate) fn mixed_forcing(
    c: &CompiledSystem,
    at: &PhasePoint,
    tangents: [&[f64]; 2],
    directions: &[Vec<f64>],
) -> Result<Vec<f64>> {
    type J = Jet<f64, 4>;
    let y = at
        .point
        .iter()
        .enumerate()
        .map(|(i, &v)| J::seed(v, &[tangents[0][i], tangents[1][i]]))
        .collect::<Vec<_>>();
    let d = directions[0]
        .iter()
        .zip(&directions[1])
        .map(|(&a, &b)| J::seed(0., &[a, b]))
        .collect::<Vec<_>>();
    Ok(targets::row_kernel(c, at, &y, &d, true)?
        .rows
        .into_iter()
        .map(J::mixed)
        .collect())
}

/// Gradients of relative pressure, log density, log packing, feed-scaled
/// phase amounts and normalized mole fractions for the bubble error test.
pub(crate) fn bubble_projection(
    c: &CompiledSystem,
    at: &PhasePoint,
) -> Result<crate::math::Matrix> {
    let width = at.point.len();
    let mut projection = crate::math::Matrix::from_fn(
        1 + at.phases.len() * (3 + c.n_feed().len()),
        width,
        |_, _| 0.,
    );
    for j in 0..width {
        let g = Geometry::new(c, &first(at, j), &[])?;
        let mut i = 0;
        projection[(i, j)] = g.p.mixed() / at.pressure;
        for f in g.phases {
            let total = sum(&f.x);
            for v in [
                -f.v.log(),
                f.eta.log(),
                f.amount
                    / if c.path.is_some() {
                        g.total
                    } else {
                        Jet::from_f64(c.feed_total())
                    },
            ]
            .into_iter()
            .chain(f.x.iter().map(|&x| x / total))
            {
                i += 1;
                projection[(i, j)] = v.mixed();
            }
        }
    }
    Ok(projection)
}

/// Re-evaluate the neutral fixed-temperature rows before binary64 rounding.
/// The logarithmic chart, packing rule and energy contractions are shared
/// with the ordinary rows. The small residual is converted only at the end.
pub(crate) fn bubble_residual(
    c: &CompiledSystem,
    at: &PhasePoint,
    y: &[WiderFloat],
) -> Result<Vec<f64>> {
    use WiderFloat as W;
    let k = W::from_f64;
    let t = k(at.temperature);
    let pressure = y[c.layout().column(Coordinate::Pressure).unwrap()];
    let model = c.model().helmholtz().unwrap();
    let theta = model
        .active_parameter_values()
        .into_iter()
        .map(k)
        .collect::<Vec<_>>();
    let mut phases = vec![];
    for ((b, spec), f) in c.layout().phases().iter().zip(c.phases()).zip(&at.phases) {
        let mut x = vec![W::ZERO; c.n_feed().len()];
        for (j, &i) in b.composition.clone().zip(&spec.support) {
            x[i] = y[j].exp();
        }
        let v = phase::packing(model, t, &x, &theta) / y[b.volume.unwrap()].exp();
        let amount = b.amount.map_or(k(f.amount), |j| y[j]);
        phases.push((x, v, amount));
    }
    let mut seed = vec![W::ZERO; 2 + c.n_feed().len() + theta.len()];
    let mut out = vec![];
    for row in c.layout().rows() {
        let (x, v, _) = &phases[row.phase];
        let mut gradient = |j: usize| -> Result<W> {
            seed[j] = W::ONE;
            let value = model
                .residual_contraction(t, *v, x, &[&seed])
                .map_err(invalid)?;
            seed[j] = W::ZERO;
            Ok(value)
        };
        let i = row.index;
        let value = match row.kind {
            RowKind::Chemical => {
                (x[i] / *v).log() + gradient(2 + i)? + k(at.standard.derivative[0][i])
                    - reaction::species_plane(c, y, i)
            }
            RowKind::Pressure => W::ONE - *v * (gradient(1)? + pressure / (k(R) * t)),
            RowKind::Normalization => sum(x) - W::ONE,
            RowKind::Moiety => {
                let b = c.b().row(i);
                let feed = at.feed.iter().copied().map(k).collect::<Vec<_>>();
                (phases
                    .iter()
                    .fold(W::ZERO, |s, (x, _, a)| s + *a * dot(b, x))
                    - dot(b, &feed))
                    / k(c.feed_total())
            }
            _ => return Err(invalid("unsupported wider bubble row")),
        };
        out.push(value.checked_f64().map_err(invalid)?);
    }
    Ok(out)
}

/// Audit unscaled extensive conservation before division by the current
/// inventory, including omitted local charge balances on every gauge liquid.
pub(crate) fn inventory_audit(c: &CompiledSystem, at: &PhasePoint) -> f64 {
    let mut largest = 0_f64;
    for f in &at.phases {
        let z: f64 = c
            .inputs()
            .species
            .iter()
            .zip(&f.composition)
            .map(|(s, x)| f64::from(s.charge) * x)
            .sum();
        largest = largest.max(z.abs());
    }
    let first = if matches!(c.condition(), Some(Condition::Azeotrope)) {
        c.rank() - 1
    } else {
        0
    };
    for i in first..c.rank() {
        let b = c.b().row(i);
        let fluids: f64 = at
            .phases
            .iter()
            .map(|f| f.amount * dot(b, &f.composition))
            .sum();
        let solids: f64 = c
            .solids()
            .iter()
            .enumerate()
            .filter_map(|(solid, s)| {
                s.column
                    .map(|j| at.point[j] * reaction::solid_balance(c, &at.point, solid, i))
            })
            .sum();
        largest = largest.max((fluids + solids - dot(b, &at.feed)).abs() / at.feed_total);
    }
    largest
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{compile::compile_declared, declared::*};
    use AmountKind::Free;
    use PhaseKind::{Liquid, Vapor};
    use epcsaft_props::HelmholtzModel;
    mod fixture {
        include!("../../tests/common/gibbs.rs");
    }
    use fixture::*;

    #[test]
    #[ignore = "manual allocation microbenchmark"]
    fn measure_row_jacobian() {
        let m = model(&[0, 0]);
        let c = compile(&m, one(2), inputs(&m, vec![2., 3.]));
        let at = prepare_point(&c, &c.generic_point().unwrap(), Default::default()).unwrap();
        eprintln!("{} kernel calls per Jacobian", at.point.len());
        let repeats = std::env::var("EQ_REPEATS").map_or(1, |n| n.parse::<usize>().unwrap());
        for _ in 0..repeats {
            std::hint::black_box(jacobian_at(&c, &at, false).unwrap());
        }
    }

    #[test]
    #[ignore = "manual allocation microbenchmark"]
    fn measure_kernel_at() {
        let m = model(&[0, 0]);
        let c = compile(&m, one(2), inputs(&m, vec![2., 3.]));
        let at = prepare_point(&c, &c.generic_point().unwrap(), Default::default()).unwrap();
        let y = first(&at, 0);
        let geo = Geometry::new(&c, &y, &[]).unwrap();
        let repeats = std::env::var("EQ_REPEATS").map_or(1, |n| n.parse::<usize>().unwrap());
        let fresh = std::env::var_os("EQ_FRESH").is_some();
        let mut out = Kernel::new(false, false);
        for _ in 0..repeats {
            if fresh {
                out = Kernel::new(false, false);
            }
            kernel_at(&c, &at, &y, &[], &geo, &mut out).unwrap();
            std::hint::black_box(&out);
        }
    }

    #[test]
    fn reused_seeds_match_fresh_columns_and_mixed_partials_bitwise() {
        let m = model(&[0, 0]);
        let c = compile(&m, one(2), inputs(&m, vec![2., 3.]));
        assert!(!gibbs_blocks(&c));
        let at = prepare_point(&c, &c.generic_point().unwrap(), Default::default()).unwrap();
        let n = at.point.len();
        let jac = jacobian_at(&c, &at, false).unwrap();
        let h = objective_hessian_at(&c, &at).unwrap();
        for i in 0..n {
            let y = at
                .point
                .iter()
                .enumerate()
                .map(|(k, &v)| Jet::<f64, 2>::seed(v, &[f64::from(k == i)]))
                .collect::<Vec<_>>();
            let mut fresh = Kernel::new(false, false);
            let geo = Geometry::new(&c, &y, &[]).unwrap();
            kernel_at(&c, &at, &y, &[], &geo, &mut fresh).unwrap();
            for (r, row) in fresh.rows.iter().enumerate() {
                assert_eq!(jac[r * n + i].to_bits(), row.mixed().to_bits());
            }
            for j in 0..=i {
                let y = at
                    .point
                    .iter()
                    .enumerate()
                    .map(|(k, &v)| Jet::<f64, 4>::seed(v, &[f64::from(k == i), f64::from(k == j)]))
                    .collect::<Vec<_>>();
                let mut fresh = Kernel::new(false, false);
                let geo = Geometry::new(&c, &y, &[]).unwrap();
                kernel_at(&c, &at, &y, &[], &geo, &mut fresh).unwrap();
                let expected = fresh.objective.mixed();
                assert_eq!(h[i * n + j].to_bits(), expected.to_bits());
                assert_eq!(h[j * n + i].to_bits(), expected.to_bits());
            }
        }
    }

    #[test]
    fn bubble_curvature_matches_labelled_jets() {
        let m = model(&[0, 0]);
        let mut a = inputs(&m, vec![2., 3.]);
        a.reactions.push(reaction(&[1., -1.], 2.));
        a.specification.pressure = Intensive::Free(Some(5e6));
        let c = compile(&m, vle(2, AmountKind::Pinned(0.)), a);
        assert!(c.layout().feasibility());
        let at = prepare_point(&c, &c.generic_point().unwrap(), Default::default()).unwrap();
        let weights = c
            .layout()
            .constraint_rows()
            .map(|i| i as f64 - 0.6)
            .collect::<Vec<_>>();
        let expected = second(&at, |y| {
            let a = targets::row_kernel(&c, &at, y, &[], true)?;
            Ok(c.layout()
                .constraint_rows()
                .zip(&weights)
                .fold(Jet::ZERO, |v, (i, &w)| v + Jet::from_f64(w) * a.rows[i]))
        })
        .unwrap();
        for (v, r) in constraint_hessian_at(&c, &at, &weights)
            .unwrap()
            .into_iter()
            .zip(expected)
        {
            assert!((v - r).abs() <= 1e-12, "{v} != {r}");
        }
    }

    #[test]
    fn gibbs_blocks_match_labelled_jets() {
        let m = model(&[0, 1, -1, 0]);
        let mut a = inputs(&m, vec![2., 0.1, 0.1, 1.]);
        a.reactions.push(reaction(&[0., 1., 1., -1.], 2.));
        let ionic = compile(&m, one(4), a);
        let m = model(&[0, 0]);
        let neutral = compile(&m, vle(2, Free), inputs(&m, vec![2., 3.]));
        for c in [&ionic, &neutral] {
            assert!(gibbs_blocks(c));
            let at = prepare_point(c, &c.generic_point().unwrap(), Default::default()).unwrap();
            let weights = c
                .layout()
                .constraint_rows()
                .map(|i| i as f64 - 0.6)
                .collect::<Vec<_>>();
            let expected = second(&at, |y| {
                let a = targets::row_kernel(c, &at, y, &[], false)?;
                Ok(c.layout()
                    .constraint_rows()
                    .zip(&weights)
                    .fold(a.objective, |v, (i, &w)| v + Jet::from_f64(w) * a.rows[i]))
            })
            .unwrap();
            for (v, r) in hessian_at(c, &at, &weights)
                .unwrap()
                .into_iter()
                .zip(expected)
            {
                assert!((v - r).abs() <= 1e-12, "{v} != {r}");
            }
            for (j, v) in objective_gradient_at(c, &at)
                .unwrap()
                .into_iter()
                .enumerate()
            {
                let mut fresh = Kernel::new(false, false);
                fresh.evaluate(c, &at, &first(&at, j), &[]).unwrap();
                let r = fresh.objective.mixed();
                assert!((v - r).abs() <= 1e-12, "{v} != {r}");
            }
        }
    }
    #[test]
    fn reused_geometry_clears_absent_species_after_insertion() {
        let m = model(&[0, 0]);
        let c = compile(&m, one(2), inputs(&m, vec![2., 0.]));
        let y = c
            .generic_point()
            .unwrap()
            .into_iter()
            .map(Jet::<f64, 2>::from_f64)
            .collect::<Vec<_>>();
        let mut control = vec![Jet::ZERO; control_width(&c)];
        control[3] = Jet::seed(0., &[1.]);
        let insertion = Geometry::new(&c, &y, &control).unwrap();
        assert_eq!(
            insertion.phases[0].x[1].mixed(),
            1. / insertion.phases[0].amount.center()
        );
        let state = Geometry::with_storage(&c, &y, &[], Some(insertion), None).unwrap();
        assert_eq!(state.phases[0].x[1].mixed(), 0.);
        assert_eq!(state.phases[0].v.mixed(), 0.);
    }
}
