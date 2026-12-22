//! Open rows reuse the phase gradient and a compiled solvent branch.
use super::*;
use crate::open::{ConditionState, ConditionValue};
use epcsaft_props::actions::{ParameterActionDirection, PressureActionDirection};

fn reference<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    g: &Geometry<S>,
    i: usize,
) -> Result<Option<S>> {
    let Some(st) = &c.open_standards[i] else {
        return Ok(None);
    };
    let mut value = S::from_f64(st.value);
    // T, base pressure and active parameters are external and affine. State
    // Jacobian and Hessian sweeps therefore need only the stored value.
    if S::DEGREE == 0
        || (1..S::COUNT)
            .all(|l| g.t.get(l) == 0. && g.p.get(l) == 0. && g.theta.iter().all(|v| v.get(l) == 0.))
    {
        return Ok(Some(value));
    }
    let m = c
        .model()
        .helmholtz()
        .ok_or_else(|| invalid("missing solvent model"))?;
    let path = |a: f64, b: f64| {
        let lane = |v: S| a * v.get(1) + if b == 0. { 0. } else { b * v.get(2) };
        let d = PressureActionDirection {
            temperature: lane(g.t),
            pressure: lane(g.p),
            parameter: m
                .active_parameters()
                .iter()
                .zip(&g.theta)
                .filter_map(|(coordinate, &v)| {
                    let value = lane(v);
                    (value != 0.).then(|| ParameterActionDirection {
                        coordinate: coordinate.clone(),
                        value,
                    })
                })
                .collect(),
            ..Default::default()
        };
        let result = st.center.taylor(m, &st.request.weights, &d, S::DEGREE)?;
        result
            .contraction
            .into_iter()
            .enumerate()
            .map(|(l, x)| {
                x.ok_or_else(|| {
                    unavailable(format!("open reference order {l}: {:?}", result.status[l]))
                })
            })
            .collect::<Result<Vec<_>>>()
    };
    let a = path(1., 0.)?;
    if S::DEGREE == 2 && S::degree(2) == 1 {
        let b = path(0., 1.)?;
        value.set(1, a[1]);
        value.set(2, b[1]);
        value.set(3, path(1., 1.)?[2] - a[2] - b[2]);
    } else {
        for (l, &v) in a.iter().enumerate().skip(1) {
            value.set(l, v);
        }
    }
    Ok(Some(value))
}

pub(super) fn evaluate<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    g: &Geometry<S>,
    control: &[S],
    gradients: &[Vec<S>],
    i: usize,
) -> Result<ConditionValue<S>> {
    let t = &c.topology().titrants[i];
    let p = t.phase;
    let f = &g.phases[p];
    require(positive(f.amount.center()), "vanished condition phase")?;
    let mut log_x = vec![S::ZERO; f.x.len()];
    let mut activity = vec![S::ZERO; f.x.len()];
    let log_v = f.v.log();
    for &j in &c.phases()[p].support {
        log_x[j] = f.x[j].log();
        activity[j] = log_x[j] - log_v + gradients[p][2 + j];
    }
    let state = ConditionState {
        temperature: g.t,
        pressure: f.pressure,
        x: &f.x,
        log_x: &log_x,
        density_activity: &activity,
        log_reference: reference(c, g, i)?,
    };
    let target = S::from_f64(t.condition.target())
        + control
            .get(series::extension_start(c) + i)
            .copied()
            .unwrap_or(S::ZERO);
    t.condition.evaluate(&state, target)
}
