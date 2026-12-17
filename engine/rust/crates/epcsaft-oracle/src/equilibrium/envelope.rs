//! Independent physical replay of the binary envelope. The two drivers
//! adapt their steps to the error of a density predictor. Point indices
//! therefore do not in general specify identical thermodynamic controls.
use super::{Comparison, Disposition, Fixture};
use epcsaft_core::{
    Scalar, WiderFloat as W, numerical_policy as policy,
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_eq::math::{FullPivLU, LuControls, Matrix};
use epcsaft_props::{DerivativeOrder, HelmholtzModel};
use std::collections::HashMap;

type State = [f64; 6];
const FIELDS: [&str; 6] = ["T", "P", "rho.0", "rho.1", "x.2", "x.3"];
const STRICT: f64 = 1e-12;
const WINDOW: f64 = policy::DENSITY_ANCHOR_LOG_WINDOW.value;

fn matrix(m: &HelmholtzModel, s: State, control: usize) -> Option<FullPivLU> {
    let [t, p, _, _, y, z] = s;
    let mut j = Matrix::from_fn(6, 6, |_, _| 0.);
    for l in 0..2 {
        let v = 1. / s[2 + l];
        let x = if l == 0 { [0.5, 0.5] } else { [y, z] };
        let e = m.evaluate(t, v, &x, DerivativeOrder::PhaseHessian).ok()?;
        let n = e.gradient.len();
        for k in 0..6 {
            let dt = f64::from(k == 0);
            let dp = f64::from(k == 1);
            let dr = f64::from(k == 2 + l);
            let dx = |i: usize| f64::from(l == 1 && k == 4 + i);
            let dg = |i: usize| {
                let h = &e.hessian[n * i..];
                t * h[0] * dt - v * h[1] * dr + x[0] * h[2] * dx(0) + x[1] * h[3] * dx(1)
            };
            let q = p / (R * t);
            j[(l, k)] = v * ((e.gradient[1] + q) * dr - dg(1) - q * (dp - dt));
            for i in 0..2 {
                j[(2 + i, k)] += if l == 0 { 1. } else { -1. } * (dx(i) + dr + dg(2 + i));
            }
        }
    }
    j[(4, 4)] = y;
    j[(4, 5)] = z;
    j[(5, control)] = 1.;
    let lu = FullPivLU::factor(
        &j,
        LuControls {
            pivot_tolerance: 6. * f64::EPSILON,
            residual_tolerance: policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value,
        },
    )
    .ok()?;
    (lu.rank() == 6).then_some(lu)
}

// Independent equations in physical units, without the drivers' packing,
// KKT or continuation chart. Pressure rows are scaled by the ideal pressure.
fn residual(m: &HelmholtzModel, s: [W; 6], axis: usize, target: W) -> Option<State> {
    let [t, p, _, _, y, z] = s;
    let mut r = [W::ZERO; 6];
    for l in 0..2 {
        let v = W::ONE / s[2 + l];
        let x = if l == 0 {
            [W::from_f64(0.5); 2]
        } else {
            [y, z]
        };
        let d = |i: usize| {
            let mut a = vec![W::ZERO; 4 + m.active_parameters().len()];
            a[i] = W::ONE;
            m.residual_contraction(t, v, &x, &[&a]).ok()
        };
        r[l] = W::ONE - v * (d(1)? + p / (W::from_f64(R) * t));
        for i in 0..2 {
            let mu = (x[i] / v).log() + d(2 + i)?;
            r[2 + i] += if l == 0 { mu } else { -mu };
        }
    }
    r[4] = y + z - W::ONE;
    r[5] = (s[axis] / target).log();
    binary(r)
}
fn binary(s: [W; 6]) -> Option<State> {
    let mut a = [0.; 6];
    for (x, v) in a.iter_mut().zip(s) {
        *x = v.checked_f64().ok()?;
    }
    Some(a)
}
fn norm(a: &[f64]) -> f64 {
    a.iter().map(|v| v.abs()).fold(0., f64::max)
}

fn replay(m: &HelmholtzModel, s: State, axis: usize, target: f64) -> Option<State> {
    let mut x = s.map(W::from_f64);
    let raw = residual(m, x, axis, x[axis])?;
    if norm(&raw) > STRICT {
        return None;
    }
    let lu = matrix(m, s, axis)?;
    for _ in 0..policy::EQUILIBRIUM_POLISH_STEPS.value as usize {
        let r = residual(m, x, axis, W::from_f64(target))?;
        let d = lu.solve(&r).ok()?;
        if norm(&d) <= STRICT && norm(&r) <= 32. * f64::EPSILON {
            return binary(x);
        }
        if norm(&d) > WINDOW {
            return None;
        }
        for (v, b) in x.iter_mut().zip(d) {
            *v *= W::ONE - W::from_f64(b)
        }
    }
    None
}

fn axis(prev: State, kind: f64) -> Option<usize> {
    match kind {
        0. => Some(0),
        1. => Some(1),
        2. => Some(if prev[4] < prev[5] { 4 } else { 5 }),
        _ => None,
    }
}

// Recover the driving step independently from the preceding point and
// tangent, including the two fixed log-K targets on the critical passage.
fn schedule(m: &HelmholtzModel, path: &[State], axes: &[usize]) -> Option<()> {
    let mut step: f64 = 0.;
    let mut passed = false;
    let mut step_error = 0.;
    for (i, pair) in path.windows(2).enumerate() {
        let [u, v] = [pair[0], pair[1]];
        let k = axes[i + 1];
        let lu = matrix(m, u, k)?;
        let d = lu.solve(&[0., 0., 0., 0., 0., 1.]).ok()?;
        if i == 0 {
            step = 0.2_f64.min(0.9 * WINDOW / d[2].abs().max(d[3].abs()))
        }
        let delta = (v[k] / u[k]).ln();
        let from = (2. * u[k]).ln();
        let switch = (u[2] > u[3]) != (v[2] > v[3]);
        let expected = if i + 2 == path.len() {
            (path[0][1] / u[1]).ln()
        } else if switch {
            if passed || k < 4 || (from + 0.01).abs() > STRICT {
                return None;
            }
            passed = true;
            -2. * from
        } else if !passed && k >= 4 {
            step.min(-0.01 - from)
        } else {
            -step
        };
        if (delta - expected).abs() > STRICT + step_error {
            return None;
        }
        let error = (2..4)
            .map(|j| ((v[j] / u[j]).ln() - delta * d[j]).abs())
            .fold(0., f64::max);
        // Propagate roundoff in the six physical tangent equations into
        // the predictor error, then through the nonlinear step controller.
        let mut amplification = 0.;
        for j in 0..6 {
            let mut unit = [0.; 6];
            unit[j] = 1.;
            let column = lu.solve(&unit).ok()?;
            amplification += norm(&column[2..4]);
        }
        let radius = 32. * f64::EPSILON * (1. + delta.abs() * amplification * norm(&d));
        let next =
            |e: f64| 0.2_f64.min(delta.abs() * 2_f64.min((WINDOW / (2. * e.max(0.))).sqrt()));
        step = next(error);
        step_error = (next(error - radius) - step).max(step - next(error + radius));
    }
    passed.then_some(())
}

pub(super) fn verify(rows: &mut [Comparison]) -> Option<()> {
    let mut index = HashMap::new();
    let mut pending = false;
    for (i, r) in rows
        .iter()
        .enumerate()
        .filter(|(_, r)| r.candidate.key.case == "eq.continuation.envelope")
    {
        let name = r.candidate.key.observable.as_str();
        if r.disposition != Disposition::Pass {
            if r.cause != "outside_limit" || !name.starts_with("point.") {
                return None;
            }
            pending = true;
        }
        index.insert(name.to_owned(), i);
    }
    if !pending {
        return None;
    }
    let values = |key: &str| -> Option<[f64; 2]> {
        let r = &rows[*index.get(key)?];
        Some([r.reference.as_ref()?.value?, r.candidate.value?])
    };
    if values("success")? != [1.; 2]
        || values("critical_points")? != [1.; 2]
        || values("critical.0.success")? != [1.; 2]
    {
        return None;
    }
    let count = values("points")?[0] as usize;
    if count < 3 || count > index.len() {
        return None;
    }
    let mut paths = [vec![], vec![]];
    let mut axes = vec![];
    let mut slots = vec![];
    for i in 0..count {
        let key = |f: &str| format!("point.{i}.{f}");
        let mut a = [[0.; 6]; 2];
        let mut ids = [0; 6];
        for (j, f) in FIELDS.iter().enumerate() {
            let k = key(f);
            ids[j] = *index.get(&k)?;
            [a[0][j], a[1][j]] = values(&k)?;
        }
        for (l, s) in a.into_iter().enumerate() {
            if s.iter().any(|x| !x.is_finite() || *x <= 0.)
                || (values(&key("x.0"))?[l] - 0.5).abs() > STRICT
                || (values(&key("x.1"))?[l] - 0.5).abs() > STRICT
                || s[2] == s[3]
                || values(&key("phase"))?[l] != f64::from(s[2] < s[3])
            {
                return None;
            }
            paths[l].push(s);
        }
        let kind = values(&key("condition"))?[0];
        let k = axis(paths[0][i.saturating_sub(1)], kind)?;
        if axis(paths[1][i.saturating_sub(1)], kind)? != k {
            return None;
        }
        axes.push(k);
        slots.push(ids);
    }
    let m = Fixture::new("envelope", 180.).model.build_model().ok()?;
    for p in &paths {
        schedule(&m, p, &axes)?;
    }
    let mut updates = vec![];
    for (i, ids) in slots.into_iter().enumerate() {
        if ids
            .iter()
            .all(|&j| rows[j].disposition == Disposition::Pass)
        {
            continue;
        }
        if i == 0 || i + 1 == count {
            return None;
        }
        let k = axes[i];
        let target = 0.5 * (paths[0][i][k] + paths[1][i][k]);
        let a = replay(&m, paths[0][i], k, target)?;
        let b = replay(&m, paths[1][i], k, target)?;
        for (j, id) in ids.into_iter().enumerate() {
            if (a[j] - b[j]).abs() > STRICT * a[j].abs().max(b[j].abs()) {
                return None;
            }
            if rows[id].disposition == Disposition::Fail {
                let center = 0.5 * (a[j] + b[j]);
                updates.push((
                    id,
                    center,
                    (
                        (paths[0][i][j] - center).abs(),
                        (paths[1][i][j] - center).abs(),
                    ),
                ));
            }
        }
    }
    for (id, center, errors) in updates {
        let r = &mut rows[id];
        r.disposition = Disposition::PassRoundingNoise;
        r.cause = "wider_common_control";
        r.wider = Some(center);
        r.estimates = Some(errors);
    }
    Some(())
}
