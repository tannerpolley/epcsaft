//! Extensive target rows. Thermal correlations use their declared SI pressure.
use super::*;
use crate::{
    layout::Row,
    math::{Matrix, PivotedQr},
    solids::SolidCalorics,
};
use epcsaft_props::{actions::PropertyObservable as O, reference as refs};

/// The crystal correlation is at its source pressure. The dissolution
/// standard is at P_ref, and only the outlet moves from P_ref to P.
pub(crate) fn solid_reference<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    i: usize,
    t: S,
) -> Result<ideal::Thermal<S>> {
    let spec = &c.inputs().solids[i];
    let interval = ideal::interval(&c.solid_calorics()[i], t.center())
        .ok_or_else(|| unavailable("missing thermal interval for solid"))?;
    let p0 = spec
        .dissolution
        .reference
        .and_then(|r| r.reference_pressure_pa)
        .ok_or_else(|| invalid("missing dissolution pressure"))?;
    let source = interval.correlation.source_pressure;
    let mut th = ideal::thermal(&interval.correlation, t, source).map_err(invalid)?;
    th.h += S::from_f64(spec.molar_volume_m3_per_mol * (p0 - source));
    Ok(th)
}

fn moving<S: Lanes<Real = f64>>(v: S) -> bool {
    (1..S::COUNT).any(|j| v.get(j) != 0.)
}

pub(super) fn caloric<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    g: &Geometry<S>,
    p: usize,
    a: S,
    control: &[S],
    present: &[bool],
    out: &mut Kernel<S>,
) -> Result<()> {
    let k = S::from_f64;
    let rt = k(R) * g.t;
    let f = &g.phases[p];
    let (thermal, pressure) = thermal_reference(c, g, control, present, &[], None)?;
    let mut h = S::ZERO;
    let mut s = S::ZERO;
    for &i in &c.phases()[p].support {
        h += f.x[i] * thermal[i][0];
        s += f.x[i] * (thermal[i][1] - k(R) * (f.x[i] * rt / (f.v * k(pressure))).log());
    }
    let gradient = &out.gradients[p];
    let residual_u = -rt * g.t * gradient[0];
    out.enthalpy += f.amount * (h + residual_u - rt * f.v * gradient[1]);
    out.internal += f.amount * (h - rt + residual_u);
    out.entropy += f.amount * (s - k(R) * (a + g.t * gradient[0]));
    Ok(())
}
pub(super) fn thermal_reference<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    g: &Geometry<S>,
    control: &[S],
    present: &[bool],
    crystals: &[Option<SolidCalorics>],
    requested: Option<(usize, O)>,
) -> Result<(Vec<[S; 6]>, f64)> {
    let record = c
        .model()
        .helmholtz()
        .and_then(|m| m.thermochemistry())
        .ok_or_else(|| unavailable("missing thermochemistry"))?;
    let mut thermal = vec![[S::ZERO; 6]; record.component_intervals.len()];
    let property = requested.map(|(_, property)| property);
    let cv = matches!(
        property,
        Some(O::IdealIsochoricHeatCapacity | O::TotalIsochoricHeatCapacity)
    );
    let cp = cv
        || matches!(
            property,
            Some(O::IdealIsobaricHeatCapacity | O::TotalIsobaricHeatCapacity)
        );
    let channels = if cv {
        6
    } else if matches!(
        property,
        Some(O::IdealInternalEnergy | O::TotalInternalEnergy)
    ) {
        4
    } else if cp {
        3
    } else {
        2
    };
    let mut missing = vec![];
    for (i, values) in thermal.iter_mut().enumerate() {
        if !c.phases().iter().any(|p| p.support.contains(&i))
            && !c
                .inputs()
                .reactions
                .iter()
                .any(|r| r.stoichiometry[i] != 0.)
            && !c
                .inputs()
                .solids
                .iter()
                .zip(c.solid_calorics())
                .any(|(s, v)| !v.is_empty() && s.dissolution.stoichiometry[i] != 0.)
        {
            continue;
        }
        if record.component_intervals[i].is_empty() {
            missing.push(i);
            continue;
        }

        let interval = ideal::interval(&record.component_intervals[i], g.t.center())
            .ok_or_else(|| unavailable(format!("missing thermal interval for species {i}")))?;
        if (cp
            || moving(g.t)
            || c.inputs().specification.temperature.is_free()
                && c.inputs()
                    .specification
                    .targets
                    .iter()
                    .any(|r| r.0 == TargetKind::InternalEnergy))
            && (g.t.center() == interval.lower || g.t.center() == interval.upper)
        {
            return Err(unavailable(
                "caloric derivative at thermal interval boundary",
            ));
        }
        let th = ideal::thermal(&interval.correlation, g.t, record.standard_pressure)
            .map_err(invalid)?;
        values[..3].copy_from_slice(&[th.h, th.s, th.cp]);
    }
    // The phase heat capacities need no reaction-derived reference when
    // all missing caloric records belong exclusively to other phases.
    if cp
        && !moving(g.t)
        && !missing.is_empty()
        && let Some((phase, _)) = requested
        && missing
            .iter()
            .all(|i| !c.phases()[phase].support.contains(i))
    {
        return Ok((thermal, record.standard_pressure));
    }
    if missing.is_empty()
        && c.reference_diagnostics().is_empty()
        && c.solid_calorics().iter().all(Vec::is_empty)
    {
        return Ok((thermal, record.standard_pressure));
    }
    let mut laws = c.inputs().reactions.iter().collect::<Vec<_>>();
    let mut selected = Vec::new();
    let mut candidates = Vec::new();
    let at_edge = |v: &ideal::Interval| g.t.center() == v.lower || g.t.center() == v.upper;
    for (i, records) in c.solid_calorics().iter().enumerate() {
        let interval = ideal::interval(records, g.t.center());
        if interval.is_none() && (missing.is_empty() || crystals.get(i).is_none_or(Option::is_none))
        {
            continue;
        }
        let solid = &c.solids()[i];
        if solid.column.is_some() && !present.get(i).copied().unwrap_or(solid.present) {
            candidates.push((interval.is_some_and(at_edge), i));
        } else {
            selected.push(i);
            laws.push(&c.inputs().solids[i].dissolution);
        }
    }
    // Inactive candidates close only missing reference freedoms. Prefer
    // records valid on both sides of the current temperature.
    if !missing.is_empty() && !candidates.is_empty() {
        candidates.sort_by_key(|&(edge, _)| edge);
        let rank = |rows: &[&ReactionSpec]| -> Result<usize> {
            let a = Matrix::from_fn(rows.len(), missing.len(), |i, j| {
                rows[i].stoichiometry[missing[j]]
            });
            Ok(PivotedQr::factor(&a, crate::compile::lu_controls(&a))
                .map_err(invalid)?
                .rank)
        };
        let mut current = rank(&laws)?;
        for (_, i) in candidates {
            laws.push(&c.inputs().solids[i].dissolution);
            let next = rank(&laws)?;
            if next > current {
                current = next;
                selected.push(i);
            } else {
                laws.pop();
            }
        }
    }
    if cp || moving(g.t) {
        let edge = selected
            .iter()
            .any(|&i| ideal::interval(&c.solid_calorics()[i], g.t.center()).is_some_and(at_edge));
        if edge
            || laws.iter().any(|r| {
                matches!(&r.law, ReactionLaw::Correlation(a)
                if g.t.center() == a.temperature_min || g.t.center() == a.temperature_max)
            })
        {
            return Err(unavailable(
                "caloric derivative at thermal interval boundary",
            ));
        }
    }
    let mut targets = reaction::thermal_targets(c, g, control, record.standard_pressure)?
        .into_iter()
        .map(|[h, s]| [h, s, S::ZERO, S::ZERO, S::ZERO, S::ZERO])
        .collect::<Vec<_>>();
    let rt = S::from_f64(R) * g.t;
    for (i, law) in laws.iter().enumerate() {
        let solid = i >= c.inputs().reactions.len();
        if !solid && channels == 2 {
            continue;
        }
        let mut target = [S::ZERO; 6];
        let extra = if cp { 2 } else { 1 };
        let [l, lt, ltt, lp, ltp, lpp] = log_partials(c, g, law, control, i, extra)?;
        let dn = S::from_f64(sum(&law.stoichiometry));
        if solid {
            let j = selected[i - c.inputs().reactions.len()];
            let th = if c.solid_calorics()[j].is_empty() {
                // ASL supplies the same fixed-pressure values and actual
                // derivatives directly on its qualified state.
                let data =
                    crystals[j].ok_or_else(|| unavailable("missing solid thermochemistry"))?;
                let dt = g.t - S::from_f64(g.t.center());
                let lift = |[a, b, d]: [f64; 3]| {
                    S::from_f64(a) + dt * (S::from_f64(b) + dt * S::from_f64(0.5 * d))
                };
                if moving(g.t) && (S::DEGREE > 2 || cp && S::DEGREE > 1) {
                    return Err(unavailable("solid energy order unavailable"));
                }
                ideal::Thermal {
                    h: lift(data.enthalpy),
                    s: lift(data.entropy),
                    cp: S::from_f64(data.enthalpy[1]) + dt * S::from_f64(data.enthalpy[2]),
                }
            } else {
                solid_reference(c, j, g.t)?
            };
            target[0] = th.h + rt * (g.t * lt + dn);
            target[1] = th.s
                + S::from_f64(R)
                    * (l + g.t * lt
                        + dn * (S::ONE + (rt / S::from_f64(record.standard_pressure)).log()));
            target[2] = th.cp;
            targets.push(target);
        }
        if cp {
            targets[i][2] += S::from_f64(R) * (dn + g.t * (S::from_f64(2.) * lt + g.t * ltt));
        }
        targets[i][3] = -rt * lp;
        targets[i][4] = -S::from_f64(R) * lp - rt * ltp;
        targets[i][5] = -rt * lpp;
    }
    let nu = Matrix::from_fn(laws.len(), thermal.len(), |i, j| laws[i].stoichiometry[j]);
    anchor(c, &nu, &missing, &mut thermal, &targets, channels, cp)?;
    Ok((thermal, record.standard_pressure))
}

/// Return ideal H, S, Cp and the Gibbs pressure, TP and PP partials.
pub(crate) fn ideal_calorics<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    y: &[S],
    control: &[S],
    phase: usize,
    present: &[bool],
    crystals: &[Option<SolidCalorics>],
    property: O,
) -> Result<[S; 6]> {
    let g = Geometry::new(c, y, control)?;
    let (thermal, p0) =
        thermal_reference(c, &g, control, present, crystals, Some((phase, property)))?;
    let f = &g.phases[phase];
    let total = sum(&f.x);
    let mut result = [S::ZERO; 6];
    for (&xi, mut th) in f.x.iter().zip(thermal) {
        if xi.center() == 0. {
            continue;
        }
        let x = xi / total;
        th[1] -= S::from_f64(R) * (x * g.t * S::from_f64(R / p0) / f.v).log();
        for (v, a) in result.iter_mut().zip(th) {
            *v += x * a;
        }
    }
    Ok(result)
}

fn caloric_scale<S: Scalar>(total: S, t: S, entropy: bool) -> S {
    total * S::from_f64(R) * if entropy { S::ONE } else { t }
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
                / if a.loading.is_some() || c.augmented() || c.path.is_some() {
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
            let mut d = d;
            if let Some(path) = &c.path
                && let Some((_, delta)) = path.targets.iter().find(|(k, _)| *k == kind)
            {
                d += k(*delta) * y[c.layout().column(Coordinate::Lever(0)).unwrap()];
            }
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
                (actual - v) / caloric_scale(g.total, g.t, kind == TargetKind::Entropy)
            }
        }
        EnvelopeCondition if c.path.is_some() => {
            let path = c.path.as_ref().ok_or_else(|| invalid("missing path"))?;
            let eq = if i < path.ties.len() {
                &path.ties[i]
            } else {
                &path.section
            };
            eq.normal
                .iter()
                .zip(&eq.origin)
                .zip(y)
                .fold(S::ZERO, |s, ((&a, &b), &x)| s + k(a) * (x - k(b)))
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
    let mut result = Kernel::new(curvature, false);
    row_kernel_into(c, at, y, control, &mut result)?;
    Ok(result)
}

pub(super) fn row_kernel_into<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    at: &PhasePoint,
    y: &[S],
    control: &[S],
    result: &mut Kernel<S>,
) -> Result<()> {
    use crate::critical::Series;
    use crate::spinodal::{ModeKind, ModePath};
    result.evaluate(c, at, y, control)?;
    let kind = match c.condition() {
        Some(Condition::Critical { .. }) => ModeKind::Critical,
        Some(Condition::Spinodal { .. }) => ModeKind::Spinodal,
        _ => return Ok(()),
    };
    let model = c.model().helmholtz().ok_or_else(|| invalid("mode model"))?;
    let g = result.geometry.as_ref().unwrap();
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
    let block = c.layout().mode_rows();
    require(block.len() == values.len(), "mode block width")?;
    for (row, v) in result.rows[block].iter_mut().zip(values) {
        row.set(S::COUNT - 1, v);
    }
    Ok(())
}

/// Coefficients of (A_T, A_V, A_n, A_theta) in H + λᵀR. Only the
/// center coefficients multiply D³A. Derivatives of these coefficients
/// are already included by the row kernel with the prepared Hessian.
fn energy_weights(c: &CompiledSystem, at: &PhasePoint, lambda: &[f64]) -> Vec<Vec<f64>> {
    let mut weights = at
        .phases
        .iter()
        .map(|f| vec![0.; f.derivative.gradient.len()])
        .collect::<Vec<_>>();
    let (mut h, mut u, mut s) = (1., 0., 0.);
    for (i, (row, &l)) in c.layout().rows().iter().zip(lambda).enumerate() {
        if at.clamped[i].is_some() {
            continue;
        }
        let scale = |entropy| caloric_scale(at.feed_total, at.temperature, entropy);
        match row.kind {
            RowKind::Chemical => weights[row.phase][2 + row.index] += l,
            RowKind::Pressure => weights[row.phase][1] -= l * at.phases[row.phase].volume,
            RowKind::Enthalpy => h += l / scale(false),
            RowKind::InternalEnergy => u += l / scale(false),
            RowKind::Entropy => s += l / scale(true),
            _ => {}
        }
    }
    let rt = R * at.temperature;
    for (w, f) in weights.iter_mut().zip(&at.phases) {
        w[0] = -f.amount * rt * (at.temperature * (h + u) + s);
        w[1] -= f.amount * rt * h * f.volume;
    }
    weights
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
    // QualifiedState supplies a complete thermal parameter Hessian. The
    // public row hook can also receive an isothermal or gradient-only point.
    let mut prepared;
    let center = if at.thermal
        && (at.parameter_actions || width == n + 2 + c.inputs().species.len())
        && at.phases.iter().all(|f| !f.derivative.hessian.is_empty())
    {
        at
    } else {
        prepared = prepare_point(
            c,
            &at.point,
            PrepareOptions {
                thermal: true,
                parameter_actions: true,
                ..Default::default()
            },
        )?;
        prepared.clamped.clone_from(&at.clamped);
        prepared.present.clone_from(&at.present);
        &prepared
    };
    let columns = adjoint_columns(c, center, thermal, false, multipliers)?;
    Ok(columns.into_iter().flatten().flatten().collect())
}

/// At fixed TP only the state and thermal columns are mandatory. A missing
/// parameter partial disables contractions using that axis, not its siblings.
/// The extended control block also seeds the direct log K and slope terms
/// in standards and thermal_targets. It has no direct EOS contribution.
pub(crate) fn adjoint_columns(
    c: &CompiledSystem,
    center: &PhasePoint,
    thermal: &[f64],
    fixed_tp: bool,
    multipliers: impl FnOnce(&[f64]) -> Result<Vec<f64>>,
) -> Result<Vec<Option<[f64; 2]>>> {
    let n = center.point.len();
    let width = thermal.len();
    let mut actions = Vec::with_capacity(width);
    let mut a = Kernel::new(false, true);
    for j in 0..width {
        if fixed_tp && j == n + 1 {
            actions.push(None);
            continue;
        }
        let path = (0..width)
            .map(|i| {
                Jet::<f64, 4>::seed(
                    center.point.get(i).copied().unwrap_or(0.),
                    &[f64::from(i == j), thermal[i]],
                )
            })
            .collect::<Vec<_>>();
        // Retain the first-order enthalpy lane and all mixed terms
        // through D²A in one pass. Defer D³A until λ is known.
        let (y, control) = path.split_at(n);
        let geo = Geometry::new(c, y, control)?;
        match kernel_at(c, center, y, control, &geo, &mut a) {
            Ok(()) => actions.push(Some((a.enthalpy, std::mem::take(&mut a.rows), geo))),
            Err(_) if fixed_tp && j >= n + 2 + c.inputs().species.len() => actions.push(None),
            Err(e) => return Err(e),
        }
    }
    let gradient = actions[..if fixed_tp { n } else { width }]
        .iter()
        .flatten()
        .map(|(h, _, _)| h.get(1))
        .collect::<Vec<_>>();
    let lambda = multipliers(&gradient)?;
    require(
        lambda.len() == c.layout().rows().len(),
        "enthalpy adjoint multiplier width",
    )?;
    let weights = energy_weights(c, center, &lambda);
    let mut result = Vec::with_capacity(width);
    for action in actions {
        let Some((h, rows, geo)) = action else {
            result.push(None);
            continue;
        };
        let q = h + dot(&lambda, &rows);
        let mut mixed = q.mixed();
        if let Some(model) = c.model().helmholtz() {
            for (p, w) in weights.iter().enumerate() {
                let lane = |j| {
                    series::coordinates(&geo, p)
                        .map(|v| v.get(j))
                        .collect::<Vec<_>>()
                };
                let axis = lane(1);
                if axis.iter().all(|&x| x == 0.) {
                    continue;
                }
                let thermal = lane(2);
                if thermal.iter().any(|&x| x != 0.) {
                    mixed += series::energy_action(model, center, p, &[w.clone(), axis, thermal])?;
                }
            }
        }
        result.push(Some([mixed, q.get(1)]));
    }
    Ok(result)
}

fn anchor<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    nu: &Matrix,
    missing: &[usize],
    thermal: &mut [[S; 6]],
    targets: &[[S; 6]],
    channels: usize,
    cp: bool,
) -> Result<()> {
    // Duplicate rows still constrain consistency, but must not change
    // the minimum-norm charge gauge or weight the reference solution.
    let mut distinct: Vec<usize> = Vec::new();
    for i in 0..nu.rows() {
        if !distinct
            .iter()
            .any(|&r| missing.iter().all(|&j| nu[(i, j)] == nu[(r, j)]))
        {
            distinct.push(i);
        }
    }
    let a = Matrix::from_fn(distinct.len(), missing.len(), |i, j| {
        nu[(distinct[i], missing[j])]
    });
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
    for j in 0..channels {
        if j == 2 && !cp {
            continue;
        }
        for lane in 0..S::COUNT {
            let mut values = thermal.iter().map(|v| v[j].get(lane)).collect::<Vec<_>>();
            let rhs = distinct
                .iter()
                .map(|&i| targets[i][j].get(lane) - dot(nu.row(i), &values))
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

/// Log K in the density basis and its T, TT, P, TP and PP partials.
/// A mixed column carries the factorial of each remaining axis separately.
fn log_partials<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    g: &Geometry<S>,
    law: &ReactionSpec,
    control: &[S],
    i: usize,
    extra: usize,
) -> Result<[S; 6]> {
    let k = S::from_f64;
    let t = g.t;
    let mut out = [S::ZERO; 6];
    match &law.law {
        ReactionLaw::Correlation(a) => {
            let [a0, b, cc, d, e, f] = a.coefficients;
            let source = epcsaft_props::ReactionLogPolynomial {
                a: a0,
                b,
                c: cc,
                d,
                e,
                f,
                reference_temperature: a.reference_temperature,
                temperature_min: a.temperature_min,
                temperature_max: a.temperature_max,
                standard_state_id: a.standard_state_id.clone(),
            };
            for (j, v) in out.iter_mut().enumerate().take(extra + 1) {
                *v = epcsaft_props::reaction_log_value(&source, t, j).map_err(invalid)?;
            }
            if i < c.inputs().reactions.len() {
                let start = control_width(c) + 4 * i;
                if let Some(q) = control.get(start..start + 4) {
                    out[1] += -q[1] / (t * t) + q[2] / t + q[3];
                    out[2] += k(2.) * q[1] / (t * t * t) - q[2] / (t * t);
                }
            }
        }
        _ if i >= c.inputs().reactions.len() => {
            return Err(unavailable("solid log K carries no temperature slope"));
        }
        ReactionLaw::AffinityJPerMol(v) => {
            out[1] = k(*v / R) / (t * t);
            out[2] = -k(2.) * out[1] / t;
        }
        ReactionLaw::EquilibriumConstant(_) => {}
        ReactionLaw::SpeciesThermochemistry => {
            return Err(unavailable("species-derived anchor unavailable"));
        }
    }
    let Some(reference) = law.reference else {
        return Ok(out);
    };
    let d = c
        .inputs()
        .source_reference
        .as_ref()
        .ok_or_else(|| invalid("missing source reference"))?;
    let decl = refs::NeutralReferenceDeclaration {
        solvent_index: d
            .solvent_index
            .ok_or_else(|| invalid("missing reference solvent"))?,
        solute_molality_ratios: d.solute_molality_ratios.clone(),
        standard_molality_mol_per_kg: d.standard_molality_mol_per_kg,
        species_reference: d
            .species_reference
            .iter()
            .map(|v| match v {
                SpeciesReference::InfiniteDilution => refs::SpeciesReference::InfiniteDilution,
                SpeciesReference::PureLiquid => refs::SpeciesReference::PureLiquid,
                SpeciesReference::PureGas => refs::SpeciesReference::PureGas,
            })
            .collect(),
    };
    let row = refs::ReactionReference {
        stoichiometry: law.stoichiometry.clone(),
        reference_pressure_pa: reference.reference_pressure_pa,
        source_basis: match reference.source_basis {
            ReferenceSourceBasis::CommonMolalityInfiniteDilution => {
                refs::ReferenceSourceBasis::CommonMolalityInfiniteDilution
            }
            ReferenceSourceBasis::RawMoleFractionInfiniteDilution => {
                refs::ReferenceSourceBasis::RawMoleFractionInfiniteDilution
            }
        },
    };
    let active = g
        .theta
        .iter()
        .enumerate()
        .filter_map(|(i, &v)| moving(v).then_some(i))
        .collect::<Vec<_>>();
    let varying =
        moving(t) || moving(g.p) && reference.reference_pressure_pa.is_none() || !active.is_empty();
    // Projection rejects mixed Cp actions with three moving reference
    // directions. If one direction is stationary, the unneeded pure
    // degree-five term cancels in polarization.
    let order = extra + if varying { S::DEGREE } else { 0 };
    let columns = c
        .model()
        .helmholtz()
        .ok_or_else(|| invalid("missing reference EOS"))?
        .reaction_references_with_parameters(
            t.center(),
            g.p.center(),
            &decl,
            &[row],
            order.min(4),
            &active,
        )
        .map_err(invalid)?;
    out[0] += k(columns[0].log_scale);
    let power = |v: S, n: usize| (1..=n).fold(S::ONE, |p, j| p * (v - k(v.center())) / k(j as f64));
    for col in &columns[0].derivatives {
        let mut weight = S::ONE;
        for (j, &a) in col.parameters.iter().enumerate() {
            weight *= (g.theta[a] - k(g.theta[a].center()))
                / k((1 + col.parameters[..j].iter().filter(|&&b| a == b).count()) as f64);
        }
        for (v, (nt, np)) in out
            .iter_mut()
            .zip([(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (0, 2)])
        {
            if nt + np > extra || col.temperature_order < nt || col.pressure_order < np {
                continue;
            }
            let w =
                weight * power(t, col.temperature_order - nt) * power(g.p, col.pressure_order - np);
            if w.center() != 0. || moving(w) {
                *v += w * k(col
                    .value
                    .ok_or_else(|| unavailable(format!("reference action {:?}", col.status)))?);
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        compile::compile_declared,
        declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology},
        sensitivity::{
            QualifiedState, SolvedStateActionDirection as Direction, SolvedStateCaloricCenter,
            SolvedStateObservable as Observable, solved_state_actions, solved_state_first_actions,
        },
    };
    use AmountKind::Free;
    use PhaseKind::{Liquid, Vapor};
    use epcsaft_props::{
        ActiveParameter, HelmholtzModel, ParameterFamily, ThermochemistryRecord,
        ideal::{Anchor, Correlation, Form, Interval},
    };
    mod fixture {
        include!("../../tests/common/gibbs.rs");
    }
    use fixture::*;

    fn fluid(z: &[i32]) -> HelmholtzModel {
        let interval = Interval {
            lower: 200.,
            upper: 500.,
            lower_inclusive: true,
            upper_inclusive: true,
            correlation: Correlation {
                source_pressure: 1e5,
                form: Form::Polynomial(
                    vec![35., 0.1],
                    Anchor {
                        t: 300.,
                        h: 1000.,
                        s: 40.,
                    },
                ),
            },
        };
        HelmholtzModel::with_options(
            model(z).parameters().clone(),
            vec![ActiveParameter {
                family: ParameterFamily::SigmaConstant,
                indices: vec![0],
            }],
            Some(ThermochemistryRecord {
                standard_pressure: 1e5,
                component_intervals: vec![vec![interval]; z.len()],
                formation_references: vec![],
            }),
            Default::default(),
        )
        .unwrap()
    }

    fn close(x: f64, y: f64) {
        assert!(
            (x - y).abs() <= 1e-12 * y.abs().max(1.),
            "{x:.16e} vs {y:.16e}"
        );
    }

    #[test]
    fn solved_cp_batches_match_mixed_enthalpy() {
        use SolvedStateObservableKind::{EquilibriumIsobaricHeatCapacity, SystemEnthalpy};
        let m = fluid(&[0, 0]);
        let mut inputs = inputs(&m, vec![1., 3.]);
        inputs.specification.temperature = Intensive::Fixed(330.);
        inputs.specification.pressure = Intensive::Fixed(1.5e6);
        let c = compile(&m, one(2), inputs);
        let solution = crate::driver::solve_compiled(&c).unwrap();
        assert!(solution.success, "{:?}", solution.residual_norm);
        let at = solution.state.unwrap();
        let s = QualifiedState::new(&c, &at.point);
        let t = Direction {
            temperature_k: 1.,
            ..Default::default()
        };
        let ds = [
            Direction {
                feed_amounts_mol: vec![1., 0.],
                ..Default::default()
            },
            Direction {
                active_parameters: vec![1.],
                ..Default::default()
            },
            t.clone(),
        ];
        let cp = [Observable::new(EquilibriumIsobaricHeatCapacity)];
        let batches =
            solved_state_first_actions(&s, &cp, &ds, &mut SolvedStateCaloricCenter::default())
                .unwrap();
        let h = [Observable::new(SystemEnthalpy)];
        let value = solved_state_actions(&s, &h, std::slice::from_ref(&t))
            .unwrap()
            .results[0]
            .action
            .unwrap()
            / c.feed_total();
        assert_eq!(batches.len(), ds.len());
        for (i, (b, d)) in batches.iter().zip(ds).enumerate() {
            assert_eq!(b.used_adjoint, i != 2, "{b:?}");
            let feed = d.feed_amounts_mol.iter().sum::<f64>();
            let mixed = solved_state_actions(&s, &h, &[t.clone(), d])
                .unwrap()
                .results[0]
                .action
                .unwrap();
            close(b.results[0].value.unwrap(), value);
            close(
                b.results[0].action.unwrap(),
                (mixed - feed * value) / c.feed_total(),
            );
        }
    }

    fn reactive(boundary: bool) -> CompiledSystem {
        let base = fluid(&[0, 1, -1, 0]);
        let mut record = base.thermochemistry().unwrap().clone();
        // The salt reaction fixes the ion pair's caloric reference. Only
        // the charge gauge is undetermined.
        record.component_intervals[1].clear();
        record.component_intervals[2].clear();
        if boundary {
            record.component_intervals[0][0].lower = 280.;
        }
        let m = HelmholtzModel::with_options(
            base.parameters().clone(),
            base.active_parameters().to_vec(),
            Some(record),
            Default::default(),
        )
        .unwrap();
        let mut a = inputs(&m, vec![2., 0.1, 0.1, 1.]);
        a.source_reference = Some(NeutralReference {
            solvent_index: Some(0),
            solute_molality_ratios: vec![0., 1., 1., 1.],
            standard_molality_mol_per_kg: 1.,
            species_reference: vec![],
        });
        a.reactions.push(ReactionSpec {
            name: "salt".into(),
            stoichiometry: vec![0., 1., 1., -1.],
            law: ReactionLaw::Correlation(ReactionLogPolynomial {
                coefficients: [-2., 150., 1., 0., 0., 0.],
                reference_temperature: 300.,
                temperature_min: 200.,
                temperature_max: 500.,
                standard_state_id: "molality".into(),
            }),
            reference: Some(ReactionReference {
                reference_pressure_pa: Some(5e6),
                source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
            }),
        });
        compile(&m, one(4), a)
    }

    #[test]
    fn reactive_cp_reuses_one_reverse_and_matches_polarization() {
        use SolvedStateObservableKind::{EquilibriumIsobaricHeatCapacity, SystemEnthalpy};
        let c = reactive(false);
        let solution = crate::driver::solve_compiled(&c).unwrap();
        assert!(solution.success, "{:?}", solution.residual_norm);
        let at = solution.state.unwrap();
        let s = QualifiedState::new(&c, &at.point);
        let t = Direction {
            temperature_k: 1.,
            ..Default::default()
        };
        let ds = [
            Direction {
                active_parameters: vec![1.],
                ..Default::default()
            },
            Direction {
                feed_amounts_mol: vec![0., 0., 0., 1.],
                ..Default::default()
            },
            Direction {
                reaction_coefficients: vec![[1., -300., 0., 0.]],
                ..Default::default()
            },
            Direction {
                pressure_pa: 1.,
                ..Default::default()
            },
        ];
        let cp = Observable::new(EquilibriumIsobaricHeatCapacity);
        let h = Observable::new(SystemEnthalpy);
        let mut cache = SolvedStateCaloricCenter::default();
        let batches = solved_state_first_actions(&s, &[cp], &ds, &mut cache).unwrap();
        assert_eq!(batches[0].linear_solves, 3, "{:?}", batches[0]);
        assert_eq!(batches[1].linear_solves, 1);
        assert_eq!(batches[2].linear_solves, 1);
        let value = solved_state_actions(&s, &[h], std::slice::from_ref(&t))
            .unwrap()
            .results[0]
            .action
            .unwrap()
            / c.feed_total();
        for (i, (b, d)) in batches.iter().zip(&ds).enumerate() {
            assert_eq!(b.used_adjoint, i < 3, "{b:?}");
            let mixed = solved_state_actions(&s, &[h], &[t.clone(), d.clone()])
                .unwrap()
                .results[0]
                .action
                .unwrap();
            let feed = d.feed_amounts_mol.iter().sum::<f64>();
            close(b.results[0].value.unwrap(), value);
            close(
                b.results[0].action.unwrap(),
                (mixed - feed * value) / c.feed_total(),
            );
        }
        // A rejected direction must not borrow the previous action or lose
        // the independently available thermal value.
        let refused = Direction {
            feed_amounts_mol: vec![0., 1., 0., 0.],
            ..Default::default()
        };
        let b = solved_state_first_actions(&s, &[cp], &[refused], &mut cache)
            .unwrap()
            .remove(0);
        assert_eq!(b.results[0].status, SolvedStateActionStatus::IonicInsertion);
        assert!(!b.used_adjoint && b.results[0].action.is_none());
        close(b.results[0].value.unwrap(), value);
        let mixed = solved_state_actions(&s, &[cp, h], &ds[..1]).unwrap();
        assert!(mixed.used_adjoint && mixed.results[1].action.is_some());
        close(
            mixed.results[0].action.unwrap(),
            batches[0].results[0].action.unwrap(),
        );
    }

    #[test]
    fn unavailable_log_k_slope_does_not_disable_eos_columns() {
        let source = reactive(false);
        let mut a = source.inputs().clone();
        a.reactions[0].law = ReactionLaw::EquilibriumConstant(1.);
        let c = compile(source.model().helmholtz().unwrap(), one(4), a);
        let solution = crate::driver::solve_compiled(&c).unwrap();
        assert!(solution.success);
        let at = solution.state.unwrap();
        let s = QualifiedState::new(&c, &at.point);
        let cp = Observable::new(SolvedStateObservableKind::EquilibriumIsobaricHeatCapacity);
        let ds = [
            Direction {
                active_parameters: vec![1.],
                ..Default::default()
            },
            Direction {
                reaction_coefficients: vec![[0., 1., 0., 0.]],
                ..Default::default()
            },
        ];
        let b = solved_state_first_actions(&s, &[cp], &ds, &mut Default::default()).unwrap();
        assert!(b[0].used_adjoint && b[0].results[0].action.is_some());
        assert_eq!(
            b[1].results[0].status,
            SolvedStateActionStatus::ReferenceUnavailable
        );
        assert!(!b[1].used_adjoint && b[1].results[0].action.is_none());
        assert_eq!(b[1].results[0].value, b[0].results[0].value);
    }

    #[test]
    fn reactive_cp_preserves_thermal_boundary_refusal() {
        let c = reactive(true);
        let solution = crate::driver::solve_compiled(&c).unwrap();
        assert!(solution.success);
        let at = solution.state.unwrap();
        let s = QualifiedState::new(&c, &at.point);
        let b = solved_state_actions(
            &s,
            &[Observable::new(
                SolvedStateObservableKind::EquilibriumIsobaricHeatCapacity,
            )],
            &[Direction {
                active_parameters: vec![1.],
                ..Default::default()
            }],
        )
        .unwrap();
        assert!(!b.used_adjoint);
        assert_eq!(
            b.results[0].status,
            SolvedStateActionStatus::ThermalBoundary
        );
        assert_eq!(b.results[0].action, None);
    }

    #[test]
    fn contracted_adjoint_matches_each_explicit_partial() {
        let m = fluid(&[0, 0]);
        let target = |kind| {
            let mut a = inputs(&m, vec![1., 3.]);
            a.specification.temperature = Intensive::Free(Some(280.));
            a.specification
                .targets
                .push((kind, TargetValue::Molar(-250.)));
            if kind == TargetKind::InternalEnergy {
                a.specification.pressure = Intensive::Free(Some(2e6));
                a.specification
                    .targets
                    .push((TargetKind::Volume, TargetValue::Molar(0.003)));
            } else {
                // Both species have the same ideal caloric record.
                a.reactions.push(reaction(&[1., -1.], 1.));
            }
            compile(&m, one(2), a)
        };
        // Per phase: two log fractions, packing, T and active sigma.
        // The absent neutral replaces one log fraction by its feed insertion.
        for (c, active, explicit) in [
            (compile(&m, vle(2, Free), inputs(&m, vec![1., 3.])), 10, 40),
            (compile(&m, one(2), inputs(&m, vec![0., 3.])), 5, 15),
            (target(TargetKind::Enthalpy), 5, 20),
            (target(TargetKind::Entropy), 5, 20),
            (target(TargetKind::InternalEnergy), 5, 20),
        ] {
            let clamp = c
                .layout()
                .rows()
                .iter()
                .position(|r| r.kind == RowKind::Chemical)
                .unwrap();
            let at = prepare_point(
                &c,
                &c.generic_point().unwrap(),
                PrepareOptions {
                    thermal: true,
                    parameter_actions: true,
                    clamped_rows: vec![clamp],
                    ..Default::default()
                },
            )
            .unwrap();
            let n = at.point.len();
            let width = n + control_width(&c);
            let mut thermal = vec![0.; width];
            thermal[c.layout().column(Coordinate::Temperature).unwrap_or(n)] = 1.;
            thermal[0] = 0.003;
            thermal[width - 1] = -0.002;
            let lambda: Vec<_> = c
                .layout()
                .rows()
                .iter()
                .enumerate()
                .map(|(i, row)| {
                    // Cancel the volume-gradient term of H on the first phase.
                    if row.kind == RowKind::Pressure && row.phase == 0 {
                        -R * at.temperature * at.phases[0].amount
                    } else {
                        1.3 * (i + 1) as f64
                    }
                })
                .collect();
            let before = m.counters().directional_paths;
            let mut gradient = Vec::new();
            let mut expected = Vec::new();
            for j in 0..width {
                let y: Vec<_> = (0..width)
                    .map(|i| {
                        Jet::<f64, 4>::seed(
                            at.point.get(i).copied().unwrap_or(0.),
                            &[f64::from(i == j), thermal[i]],
                        )
                    })
                    .collect();
                let mut a = Kernel::new(true, true);
                a.evaluate(&c, &at, &y[..n], &y[n..]).unwrap();
                gradient.push(a.enthalpy.get(1));
                let q = a.enthalpy + dot(&lambda, &a.rows);
                expected.extend([q.mixed(), q.get(1)]);
            }
            let after = m.counters().directional_paths;
            assert_eq!(after - before, explicit);
            let actual = enthalpy_adjoint(&c, &at, &thermal, |g| {
                assert_eq!(g, gradient);
                Ok(lambda)
            })
            .unwrap();
            assert_eq!(actual.len(), expected.len());
            for (x, y) in actual.into_iter().zip(expected) {
                close(x, y);
            }
            assert_eq!(m.counters().directional_paths - after, active);
        }
    }

    #[test]
    fn dry_ionic_insertion_still_refuses_the_third_action() {
        let m = fluid(&[0, 1, -1]);
        let c = compile(&m, one(3), inputs(&m, vec![1., 0., 0.]));
        let at = prepare_point(&c, &c.generic_point().unwrap(), Default::default()).unwrap();
        let mut thermal = vec![0.; at.point.len() + control_width(&c)];
        thermal[at.point.len()] = 1.;
        let failure =
            enthalpy_adjoint(&c, &at, &thermal, |_| Ok(vec![0.; c.layout().rows().len()]))
                .unwrap_err();
        assert!(
            matches!(failure, DeclaredError::RefusedOperation { detail, .. } if detail == "energy order 3: IonicInsertion")
        );
    }
}
