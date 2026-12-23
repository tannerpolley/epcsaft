//! Factorial-normalized Taylor forcing in the full physical chart.
use super::*;
use epcsaft_props::actions::PropertyActionStatus;

pub fn control_width(c: &CompiledSystem) -> usize {
    2 + c.inputs().species.len()
        + c.model()
            .helmholtz()
            .map_or(0, |m| m.active_parameters().len())
}

pub(super) fn source_end(c: &CompiledSystem) -> usize {
    control_width(c) + 4 * c.inputs().reactions.len() + c.solids().len()
}
pub fn target_control(c: &CompiledSystem, kind: TargetKind) -> usize {
    source_end(c)
        + match kind {
            TargetKind::Enthalpy => 0,
            TargetKind::Entropy => 1,
            TargetKind::Volume => 2,
            TargetKind::InternalEnergy => {
                2 + usize::from(
                    c.inputs()
                        .specification
                        .targets
                        .iter()
                        .any(|r| r.0 == TargetKind::Volume),
                )
            }
        }
}
pub fn extended_control_width(c: &CompiledSystem) -> usize {
    extension_start(c) + c.topology().titrants.len() + c.compartment_slots.len()
}
pub(crate) fn extension_start(c: &CompiledSystem) -> usize {
    source_end(c)
        + 2
        + c.inputs()
            .specification
            .targets
            .iter()
            .filter(|r| matches!(r.0, TargetKind::Volume | TargetKind::InternalEnergy))
            .count()
}

pub(super) fn coordinates<S: Scalar>(g: &Geometry<S>, p: usize) -> impl Iterator<Item = S> + '_ {
    let f = &g.phases[p];
    [g.t, f.v]
        .into_iter()
        .chain(f.x.iter().copied())
        .chain(g.theta.iter().copied())
}

pub(super) fn energy_action(
    model: &epcsaft_props::HelmholtzModel,
    at: &PhasePoint,
    p: usize,
    dirs: &[Vec<f64>],
) -> Result<f64> {
    let f = &at.phases[p];
    let v = model
        .residual_energy_action(at.temperature, f.volume, &f.composition, dirs)
        .map_err(invalid)?;
    v.action
        .ok_or_else(|| unavailable(format!("energy order {}: {:?}", dirs.len(), v.status)))
}

/// Extend the property gradient and energy along the physical phase path.
/// Terms beyond the stored Hessian are contractions, never dense E3 or E4.
pub(super) fn energy<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    at: &PhasePoint,
    g: &Geometry<S>,
    p: usize,
    thermal: bool,
    out: &mut Kernel<S>,
) -> Result<S> {
    let k = S::from_f64;
    let d = &at.phases[p].derivative;
    let mut value = k(d.value);
    let gradient = &mut out.gradients[p];
    gradient.clear();
    gradient.extend(d.gradient.iter().copied().map(k));
    let Some(m) = c.model().helmholtz().filter(|_| S::DEGREE > 0) else {
        return Ok(value);
    };
    let w = d.gradient.len();
    require(
        d.hessian.len() == w * w,
        "complete phase Hessian before differentiating",
    )?;
    let delta = &mut out.delta;
    delta.clear();
    delta.reserve(w);
    delta.extend(coordinates(g, p).map(|mut a| {
        a.set(0, if a.center().is_finite() { 0. } else { f64::NAN });
        a
    }));
    for (i, &x) in delta.iter().enumerate() {
        let mut h = dot(&d.hessian[i * w..(i + 1) * w], delta);
        gradient[i] += h;
        for j in 0..S::COUNT {
            h.set(j, 0.5 * h.get(j));
        }
        value += x * (k(d.gradient[i]) + h);
    }
    if S::DEGREE < 2 || !out.curvature {
        return Ok(value);
    }
    // Labelled mixed jet: D²F_i[a,b]. Ordinary path: D²F_i[a,a]/2,
    // D²F_i[a,b] + D³F_i[a,a,a]/6, where b is the quadratic coefficient.
    let lane = |j| delta.iter().map(|v| v.get(j)).collect::<Vec<_>>();
    let a = lane(1);
    let mixed = S::degree(2) == 1;
    let b = lane(2);
    if a.iter().all(|&v| v == 0.) || mixed && b.iter().all(|&v| v == 0.) {
        return Ok(value);
    }
    let action = |dirs: &[Vec<f64>]| energy_action(m, at, p, dirs);
    let third = S::DEGREE == 3;
    if third && thermal {
        value.set(
            3,
            value.get(3) + action(&[a.clone(), a.clone(), a.clone()])? / 6.,
        );
    }
    for i in (usize::from(!thermal)..2).chain(c.phases()[p].support.iter().map(|i| 2 + i)) {
        let mut unit = vec![0.; w];
        unit[i] = 1.;
        let v = &mut gradient[i];
        if mixed {
            v.set(3, v.get(3) + action(&[unit, a.clone(), b.clone()])?);
        } else {
            v.set(
                2,
                v.get(2) + action(&[unit.clone(), a.clone(), a.clone()])? / 2.,
            );
            if third {
                let cross = if b.iter().any(|&v| v != 0.) {
                    action(&[unit.clone(), a.clone(), b.clone()])?
                } else {
                    0.
                };
                v.set(
                    3,
                    v.get(3) + cross + action(&[unit, a.clone(), a.clone(), a.clone()])? / 6.,
                );
            }
        }
    }
    Ok(value)
}

#[derive(Debug, Clone)]
pub struct RowSeries {
    pub rows: Vec<Vec<f64>>,
    pub temperature: Vec<f64>,
    pub pressure: Vec<f64>,
    pub condition_values: Vec<Vec<f64>>,
    pub pressure_offsets: Vec<Vec<f64>>,
    pub feed: Vec<Vec<f64>>,
    pub solid_amount: Vec<Vec<f64>>,
    pub plane: Vec<Vec<f64>>,
    pub solid_affinity: Vec<Vec<f64>>,
    pub solid_gibbs: Vec<Vec<f64>>,
    pub phase: Vec<Vec<Vec<f64>>>,
    /// First unavailable coefficient. Lower orders remain usable.
    pub unavailable: Option<(usize, DeclaredError)>,
}
/// State includes the center. Control directions are T, P, feed, active
/// parameters, optionally four source-law shifts per reaction, a log K shift
/// per solid, then H, S and any declared V and U, in declared target units.
/// Augmented controls append condition targets, fixed offsets (Pa), then
/// prescribed volumes (m³), each block in its declaration order.
/// All outputs are coefficient-major. Within phase[k][p], the order is
/// T, V, species, active parameters, phase amount and packing coordinate.
pub fn evaluate_row_series(
    c: &CompiledSystem,
    at: &PhasePoint,
    state: &[Vec<f64>],
    control: &[f64],
) -> Result<RowSeries> {
    row_series(c, at, state, control, false)
}

// Mixed actions admit the original axes before polarization. With at most
// two parameter directions the pure cubic parameter terms cancel in the sum.
pub(crate) fn row_series(
    c: &CompiledSystem,
    at: &PhasePoint,
    state: &[Vec<f64>],
    control: &[f64],
    polarized: bool,
) -> Result<RowSeries> {
    let width = control_width(c);
    let mode = matches!(
        c.condition(),
        Some(Condition::Critical { .. } | Condition::Spinodal { .. })
    );
    require(
        !state.is_empty()
            && (mode || state.len() <= 4)
            && state[0] == at.point
            && state
                .iter()
                .all(|s| s.len() == at.point.len() && s.iter().all(|x| x.is_finite())),
        "invalid row series state",
    )?;
    require(
        [width, source_end(c), extended_control_width(c)].contains(&control.len())
            && control.iter().all(|v| v.is_finite()),
        "invalid row series controls",
    )?;
    let mut out = RowSeries {
        rows: vec![],
        temperature: vec![],
        pressure: vec![],
        condition_values: vec![],
        pressure_offsets: vec![],
        feed: vec![],
        solid_amount: vec![],
        plane: vec![],
        solid_affinity: vec![],
        solid_gibbs: vec![],
        phase: vec![],
        unavailable: None,
    };
    let mut center = std::borrow::Cow::Borrowed(at);
    for j in 0..state.len() {
        let result = (|| {
            if j == 1 {
                if !c.n_feed().is_empty() {
                    let status = c.feed_support_status(control)?;
                    if status != PropertyActionStatus::Available {
                        return Err(unavailable(format!("{status:?}")));
                    }
                }
                let params = control[2 + c.inputs().species.len()..width]
                    .iter()
                    .any(|&v| v != 0.);
                let insertion = c
                    .conserved_traces()
                    .iter()
                    .any(|&(i, _)| control[i + 2] != 0.);
                if insertion
                    || (params && !at.parameter_actions)
                    || (control[0] != 0. && !at.thermal)
                {
                    let mut prepared = prepare_point(
                        c,
                        &at.point,
                        PrepareOptions {
                            thermal: true,
                            parameter_actions: params,
                            fixed_parameter_hessian: insertion,
                            ..Default::default()
                        },
                    )?;
                    prepared.clamped.clone_from(&at.clamped);
                    prepared.present.clone_from(&at.present);
                    center = std::borrow::Cow::Owned(prepared);
                }
                if center
                    .phases
                    .iter()
                    .any(|f| f.derivative.hessian.is_empty())
                {
                    center.to_mut().complete_hessian(c)?;
                }
            }
            match j {
                0 => append(c, &center, &state[0], &[], 0, &mut out),
                1 => coefficient::<2>(c, &center, state, control, &mut out),
                2 => coefficient::<3>(c, &center, state, control, &mut out),
                3 if !polarized
                    && !c.reference_diagnostics().is_empty()
                    && control[2 + c.inputs().species.len()..width]
                        .iter()
                        .any(|&x| x != 0.) =>
                {
                    Err(unavailable(
                        "third parameter derivative of reference unavailable",
                    ))
                }
                _ if mode => Err(unavailable(format!(
                    "{:?}",
                    SolvedStateActionStatus::EnergyOrderUnavailable
                ))),
                _ => coefficient::<4>(c, &center, state, control, &mut out),
            }
        })();
        if let Err(e) = result {
            if j == 0 {
                return Err(e);
            }
            out.unavailable = Some((j, e));
            break;
        }
    }
    Ok(out)
}
fn coefficient<const N: usize>(
    c: &CompiledSystem,
    at: &PhasePoint,
    state: &[Vec<f64>],
    control: &[f64],
    out: &mut RowSeries,
) -> Result<()> {
    let y = (0..at.point.len())
        .map(|i| Taylor::<f64, N>::from_coefficients(std::array::from_fn(|j| state[j][i])))
        .collect::<Vec<_>>();
    let d = control
        .iter()
        .map(|&v| Taylor::seed(0., v))
        .collect::<Vec<_>>();
    append(c, at, &y, &d, N - 1, out)
}
fn append<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    at: &PhasePoint,
    y: &[S],
    control: &[S],
    j: usize,
    out: &mut RowSeries,
) -> Result<()> {
    let g = Geometry::new(c, y, control)?;
    let result = targets::row_kernel(c, at, y, control, true)?;
    let extract = |values: Vec<S>| values.into_iter().map(|v| v.get(j)).collect::<Vec<_>>();
    out.temperature.push(g.t.get(j));
    out.pressure.push(g.p.get(j));
    if !result.conditions.is_empty() {
        out.condition_values
            .push(result.conditions.iter().map(|v| v.actual.get(j)).collect());
    }
    if !c.compartment_slots.is_empty() {
        out.pressure_offsets
            .push(g.phases.iter().map(|f| f.offset.get(j)).collect());
    }
    if c.augmented() || c.path.is_some() {
        out.feed.push(extract(g.feed));
    }
    out.solid_amount.push(
        c.solids()
            .iter()
            .map(|s| s.column.map_or(0., |i| y[i].get(j)))
            .collect(),
    );
    out.rows.push(extract(result.rows));
    out.plane.push(extract(result.plane));
    out.solid_gibbs.push(extract(result.solid_gibbs));
    out.solid_affinity.push(extract(result.affinity));
    out.phase.push(
        g.phases
            .into_iter()
            .map(|f| {
                [g.t, f.v]
                    .into_iter()
                    .chain(f.x)
                    .chain(g.theta.iter().copied())
                    .chain([f.amount, f.eta])
                    .map(|v| v.get(j))
                    .collect()
            })
            .collect(),
    );
    Ok(())
}
