//! Extensive target rows. Thermal correlations use their declared SI pressure.
use super::*;
use crate::layout::Row;

pub(super) fn caloric<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    g: &Geometry<S>,
    p: usize,
    a: S,
    gradient: &[S],
    control: &[S],
    out: &mut Kernel<S>,
) -> Result<()> {
    let k = S::from_f64;
    let rt = k(R) * g.t;
    let f = &g.phases[p];
    let (thermal, pressure) = thermal_reference(c, g, control)?;
    let mut h = S::ZERO;
    let mut s = S::ZERO;
    for &i in &c.phases()[p].support {
        h += f.x[i] * thermal[i][0];
        s += f.x[i] * (thermal[i][1] - k(R) * (f.x[i] * rt / (f.v * k(pressure))).log());
    }
    let residual_u = -rt * g.t * gradient[0];
    out.enthalpy += f.amount * (h + residual_u - rt * f.v * gradient[1]);
    out.internal += f.amount * (h - rt + residual_u);
    out.entropy += f.amount * (s - k(R) * (a + g.t * gradient[0]));
    Ok(())
}
fn thermal_reference<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    g: &Geometry<S>,
    control: &[S],
) -> Result<(Vec<[S; 2]>, f64)> {
    let record = c
        .model()
        .helmholtz()
        .and_then(|m| m.thermochemistry())
        .ok_or_else(|| unavailable("missing thermochemistry"))?;
    let mut thermal = vec![[S::ZERO; 2]; record.component_intervals.len()];
    let mut missing = vec![];
    for (i, values) in thermal.iter_mut().enumerate() {
        if !c.phases().iter().any(|p| p.support.contains(&i))
            && !c
                .inputs()
                .reactions
                .iter()
                .any(|r| r.stoichiometry[i] != 0.)
        {
            continue;
        }
        if record.component_intervals[i].is_empty() {
            missing.push(i);
            continue;
        }

        let interval = ideal::interval(&record.component_intervals[i], g.t.center())
            .ok_or_else(|| unavailable(format!("missing thermal interval for species {i}")))?;
        if c.inputs().specification.temperature.is_free()
            && c.inputs()
                .specification
                .targets
                .iter()
                .any(|r| r.0 == TargetKind::InternalEnergy)
            && (g.t.center() == interval.lower || g.t.center() == interval.upper)
        {
            return Err(unavailable(
                "caloric derivative at thermal interval boundary",
            ));
        }
        let th = ideal::thermal(&interval.correlation, g.t, record.standard_pressure)
            .map_err(invalid)?;
        *values = [th.h, th.s];
    }
    if !missing.is_empty() || !c.reference_diagnostics().is_empty() {
        let targets = reaction::thermal_targets(c, g, control, record.standard_pressure)?;
        anchor(c, &missing, &mut thermal, &targets)?;
    }
    Ok((thermal, record.standard_pressure))
}

/// Project the same completed reaction reference used by the energy rows
/// on the normalized phase composition, including source-law directions.
pub(crate) fn ideal_enthalpy<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    y: &[S],
    control: &[S],
    phase: usize,
) -> Result<S> {
    let g = Geometry::new(c, y, control)?;
    let (thermal, _) = thermal_reference(c, &g, control)?;
    let x = &g.phases[phase].x;
    Ok(x.iter()
        .zip(thermal)
        .fold(S::ZERO, |h, (&xi, v)| h + xi * v[0])
        / sum(x))
}

pub(super) fn row<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    row: &Row,
    y: &[S],
    control: &[S],
    g: &Geometry<S>,
    out: &Kernel<S>,
) -> Result<S> {
    use RowKind::*;
    let k = S::from_f64;
    let i = row.index;
    let p = row.phase;
    let f = &g.phases[p];
    let block = &c.layout().phases()[p];
    let a = c.inputs();
    let ratio = |i| {
        let j = usize::from(c.phases()[0].amount == AmountKind::Free);
        y[c.layout().phases()[j].composition.start + i]
            - y[c.layout().phases()[1 - j].composition.start + i]
    };
    Ok(match row.kind {
        Normalization => sum(&f.x) - S::ONE,
        Electro => a
            .species
            .iter()
            .zip(&f.x)
            .fold(S::ZERO, |v, (s, &x)| v + k(s.charge as f64) * x),
        PrescribedComposition => {
            y[block.composition.start + i]
                - k(
                    a.prescribed_liquid_composition.as_ref().unwrap()[c.phases()[p].support[i]]
                        .ln(),
                )
        }
        Moiety => {
            let b = c.b().row(i);
            let mut value = S::ZERO;
            for phase in &g.phases {
                value += phase.amount * dot(b, &phase.x);
            }
            for s in c.solids() {
                if let Some(j) = s.column {
                    value += k(s.balance[i]) * y[j];
                }
            }
            (value - dot(b, &g.feed))
                / if a.loading.is_some() {
                    g.total
                } else {
                    k(c.feed_total())
                }
        }
        Enthalpy | Entropy | InternalEnergy | Volume => {
            let (kind, actual) = match row.kind {
                Enthalpy => (TargetKind::Enthalpy, out.enthalpy),
                Entropy => (TargetKind::Entropy, out.entropy),
                Volume => (TargetKind::Volume, out.volume),
                _ => (TargetKind::InternalEnergy, out.internal),
            };
            let target = a
                .specification
                .targets
                .iter()
                .find(|r| r.0 == kind)
                .ok_or_else(|| invalid("target missing"))?
                .1;
            let d = control
                .get(target_control(c, kind))
                .copied()
                .unwrap_or(S::ZERO);
            let target = c
                .molar_targets()
                .iter()
                .find(|v| v.0 == kind)
                .map_or(target, |v| TargetValue::Molar(v.1));
            let v = match target {
                TargetValue::Molar(x) => (k(x) + d) * g.total,
                TargetValue::Extensive(x) => k(x) + d,
            };
            if kind == TargetKind::Volume {
                actual / v - S::ONE
            } else {
                (actual - v)
                    / (g.total
                        * k(R)
                        * if kind == TargetKind::Entropy {
                            S::ONE
                        } else {
                            g.t
                        })
            }
        }
        SaturationPressure => {
            let v = k(a.loading.as_ref().unwrap().pressure_pa);
            (g.p - v) / v
        }
        AzeotropeCondition => ratio(i),
        EnvelopeCondition => {
            let Some(Condition::Envelope { coordinate, target }) = c.condition() else {
                return Err(invalid("missing envelope condition"));
            };
            let actual = match coordinate {
                EnvelopeCoordinate::LogPressure => g.p.log(),
                EnvelopeCoordinate::LogTemperature => g.t.log(),
                EnvelopeCoordinate::LogK(i) => ratio(
                    c.phases()[0]
                        .support
                        .iter()
                        .position(|j| j == i)
                        .ok_or_else(|| invalid("envelope support"))?,
                ),
            };
            actual - k(*target)
        }
        CriticalMode
        | CriticalNormalization
        | CriticalCubic
        | SpinodalMode
        | SpinodalNormalization => {
            // Filled together by row_kernel so all rows share the energy contractions.
            S::ZERO
        }
        _ => return Err(invalid("unknown target row")),
    })
}

/// Complete the requested lane of the row kernel. The mode block shares a
/// single physical path, including the independent feed normalization.
pub(super) fn row_kernel<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    at: &PhasePoint,
    y: &[S],
    control: &[S],
    curvature: bool,
) -> Result<Kernel<S>> {
    use crate::critical::Series;
    use crate::spinodal::{ModeKind, ModePath};
    let mut result = kernel(c, at, y, control, curvature, false)?;
    let kind = match c.condition() {
        Some(Condition::Critical { .. }) => ModeKind::Critical,
        Some(Condition::Spinodal { .. }) => ModeKind::Spinodal,
        _ => return Ok(result),
    };
    let model = c.model().helmholtz().ok_or_else(|| invalid("mode model"))?;
    let g = Geometry::new(c, y, control)?;
    let f = &g.phases[0];
    let start = c
        .layout()
        .column(Coordinate::Mode(0))
        .ok_or_else(|| invalid("mode columns"))?;
    let h = &at.phases[0].derivative;
    let mixed = S::DEGREE == 2 && S::degree(2) == 1;
    // Polarize labelled directions a,b via the ordinary paths
    // (a ± b, ± D_ab). Half their quadratic difference is the mixed lane.
    let coefficient = |sign: f64| -> Result<Vec<f64>> {
        let lift = |v: S| {
            if mixed {
                Series::from_coefficients([v.center(), v.get(1) + sign * v.get(2), sign * v.get(3)])
            } else {
                Series::from_coefficients(std::array::from_fn(|j| {
                    if j < S::COUNT { v.get(j) } else { 0. }
                }))
            }
        };
        let path = ModePath {
            temperature: lift(g.t),
            volume: lift(f.v),
            x: f.x.iter().copied().map(lift).collect(),
            mode: y[start..start + f.x.len()]
                .iter()
                .copied()
                .map(lift)
                .collect(),
            feed: g.feed.iter().map(|&a| lift(a / g.total)).collect(),
            parameters: g
                .theta
                .iter()
                .map(|&a| lift(a - S::from_f64(a.center())))
                .collect(),
        };
        let rows = if h.hessian.is_empty() {
            path.series(model, kind, S::DEGREE)
        } else {
            path.series_at(model, kind, S::DEGREE, h)
        }
        .map_err(invalid)?;
        rows.coefficients
            .into_iter()
            .nth(S::DEGREE)
            .ok_or_else(|| unavailable(format!("{:?}: {:?}", rows.status, rows.failure)))
    };
    let mut values = coefficient(1.)?;
    if mixed {
        for (v, w) in values.iter_mut().zip(coefficient(-1.)?) {
            *v = (*v - w) * 0.5;
        }
    }
    // Layout appends the mode equations, normalization and optional cubic.
    let first = result.rows.len() - values.len();
    for (row, v) in result.rows[first..].iter_mut().zip(values) {
        row.set(S::COUNT - 1, v);
    }
    Ok(result)
}

/// Apparent-Cp hook. Return (directional derivative of gradient, gradient)
/// interleaved in state then control order, with the supplied adjoint frozen.
pub fn enthalpy_adjoint(
    c: &CompiledSystem,
    at: &PhasePoint,
    thermal: &[f64],
    multipliers: impl FnOnce(&[f64]) -> Result<Vec<f64>>,
) -> Result<Vec<f64>> {
    let n = at.point.len();
    let width = n + series::control_width(c);
    require(thermal.len() == width, "enthalpy adjoint direction width")?;
    let mut center = prepare_point(
        c,
        &at.point,
        PrepareOptions {
            thermal: true,
            parameter_actions: true,
            ..Default::default()
        },
    )?;
    center.clamped.clone_from(&at.clamped);
    center.present.clone_from(&at.present);
    let mut actions = vec![];
    for j in 0..width {
        let path = (0..width)
            .map(|i| {
                Jet::<f64, 4>::seed(
                    at.point.get(i).copied().unwrap_or(0.),
                    &[f64::from(i == j), thermal[i]],
                )
            })
            .collect::<Vec<_>>();
        actions.push(kernel(c, &center, &path[..n], &path[n..], true, true)?);
    }
    let gradient = actions
        .iter()
        .map(|a| a.enthalpy.lanes()[1])
        .collect::<Vec<_>>();
    let lambda = multipliers(&gradient)?;
    require(
        lambda.len() == c.layout().rows().len(),
        "enthalpy adjoint multiplier width",
    )?;
    Ok(actions
        .into_iter()
        .flat_map(|a| {
            let q = a.enthalpy + dot(&lambda, &a.rows);
            [q.mixed(), q.lanes()[1]]
        })
        .collect())
}

fn anchor<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    missing: &[usize],
    thermal: &mut [[S; 2]],
    targets: &[[S; 2]],
) -> Result<()> {
    use crate::math::{Matrix, PivotedQr};
    let nu = crate::activities::reaction_matrix(c.inputs());
    let a = Matrix::from_fn(nu.rows(), missing.len(), |i, j| nu[(i, missing[j])]);
    let factor = PivotedQr::factor(&a, crate::compile::lu_controls(&a)).map_err(invalid)?;
    // An unresolved ionic gauge is harmless only when it is the entire
    // null space and no supplied ion would fix that gauge.
    if factor.rank < missing.len() {
        let z = c
            .inputs()
            .species
            .iter()
            .map(|s| s.charge as f64)
            .collect::<Vec<_>>();
        require(
            factor.rank + 1 == missing.len()
                && z.iter().any(|v| *v != 0.)
                && z.iter()
                    .enumerate()
                    .all(|(i, &v)| v == 0. || missing.contains(&i))
                && (0..nu.rows()).all(|i| {
                    epcsaft_core::identity::exact_zero_dot(nu.row(i), &z).unwrap_or(false)
                }),
            "undetermined neutral caloric reference",
        )?;
    }
    for j in 0..2 {
        for lane in 0..S::COUNT {
            let mut values = thermal.iter().map(|v| v[j].get(lane)).collect::<Vec<_>>();
            let rhs = targets
                .iter()
                .enumerate()
                .map(|(i, t)| t[j].get(lane) - dot(nu.row(i), &values))
                .collect::<Vec<_>>();
            let solution = factor.minimum_norm(&rhs).map_err(invalid)?;
            for (&i, value) in missing.iter().zip(solution) {
                values[i] = value;
                thermal[i][j].set(lane, value);
            }
            for (i, t) in targets.iter().enumerate() {
                let target = t[j].get(lane);
                let scale = nu
                    .row(i)
                    .iter()
                    .zip(&values)
                    .fold(target.abs(), |s, (a, b)| s + (a * b).abs());
                require(
                    (dot(nu.row(i), &values) - target).abs() <= f64::EPSILON.sqrt() * scale.max(1.),
                    "inconsistent reaction caloric reference",
                )?;
            }
        }
    }
    Ok(())
}
