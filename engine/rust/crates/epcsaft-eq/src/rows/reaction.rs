//! Density-gauge reaction standards, solution plane and S6 solid potentials.
use super::*;
use crate::activities::reaction_standard_series;
use epcsaft_props::{CageOccupancyEvaluation, GuestFugacity, reference as refs};

/// Raw conserved plane, before the row output changes to standard minus plane.
pub(crate) fn cage_saturation<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    solid: usize,
    t: S,
    raw_plane: &[S],
    standards: &[S],
) -> Result<Option<CageOccupancyEvaluation<S>>> {
    let spec = c
        .inputs()
        .solids
        .get(solid)
        .ok_or_else(|| invalid("solid index"))?;
    let Some(cage) = &spec.cage else {
        return Ok(None);
    };
    let fugacities = cage.cages[0]
        .guests
        .iter()
        .map(|guest| {
            let j = guest.species_index;
            if c.removed_species().contains(&j) {
                GuestFugacity::Absent
            } else {
                GuestFugacity::LogFugacity(raw_plane[j] - standards[j] + (S::from_f64(R) * t).log())
            }
        })
        .collect::<Vec<_>>();
    cage.evaluate(t, &fugacities).map(Some).map_err(invalid)
}

/// Per-cage fractions and total uptake per mole of lattice water, in declaration order.
pub fn cage_occupancy(
    c: &CompiledSystem,
    at: &PhasePoint,
    solid: usize,
) -> Result<Option<CageOccupancyEvaluation<f64>>> {
    if c.inputs()
        .solids
        .get(solid)
        .ok_or_else(|| invalid("solid index"))?
        .cage
        .is_none()
    {
        return Ok(None);
    }
    let standards = &at.standard.derivative[0];
    let plane = (0..standards.len())
        .map(|i| species_plane(c, &at.point, i))
        .collect::<Vec<_>>();
    cage_saturation(c, solid, at.temperature, &plane, standards)
}

pub(super) fn species_plane<S: Scalar>(c: &CompiledSystem, y: &[S], i: usize) -> S {
    y[c.layout().primal_size()..]
        .iter()
        .take(c.rank())
        .enumerate()
        .fold(S::ZERO, |s, (j, &a)| s + a * S::from_f64(c.b()[(j, i)]))
}

pub(super) fn mass_action<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    index: usize,
    y: &[S],
) -> Result<S> {
    let k = S::from_f64;
    let (r, law) = c
        .inputs()
        .reactions
        .iter()
        .enumerate()
        .filter(|(_, r)| {
            c.removed_species()
                .iter()
                .all(|&i| r.stoichiometry[i] == 0.)
        })
        .nth(index)
        .ok_or_else(|| invalid("missing active reaction"))?;
    let shift = k(y
        .iter()
        .map(|v| v.center())
        .fold(f64::NEG_INFINITY, f64::max));
    let log_total = shift + y.iter().fold(S::ZERO, |s, &v| s + (v - shift).exp()).log();
    let mut v = -k(c.ideal_log_k()[r]);
    for (&a, &i) in y.iter().zip(&c.phases()[0].support) {
        let activity = match c.model() {
            CompiledModel::IdealMolarity {
                solution_volume_m3,
                solvent_index,
            } => {
                if *solvent_index == Some(i) {
                    S::ZERO
                } else {
                    a + k(c.feed_total().ln() - solution_volume_m3.ln() - 1000f64.ln())
                }
            }
            _ => a - log_total,
        };
        v += k(law.stoichiometry[i]) * activity;
    }
    Ok(v)
}
fn varies<S: Lanes<Real = f64>>(x: S) -> bool {
    (1..S::COUNT).any(|j| x.get(j) != 0.)
}
fn power<S: Scalar>(v: S, n: usize) -> S {
    (1..=n).fold(S::ONE, |a, j| a * v / S::from_f64(j as f64))
}
pub(super) fn standards<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    at: &PhasePoint,
    g: &Geometry<S>,
    control: &[S],
    v: &mut Vec<S>,
) -> Result<()> {
    let k = S::from_f64;
    let dt = g.t - k(at.temperature);
    // Communicating phases share one standard. Only the declared base
    // pressure moves a system-following source, never a compartment offset.
    let dp = g.p - k(at.pressure);
    // A state-only seed at fixed T and P needs just the prepared center.
    // Source-law and parameter actions still go through the full lift.
    if control.is_empty() && dt.center() == 0. && dp.center() == 0. && !varies(dt) && !varies(dp) {
        v.clear();
        v.extend(at.standard.derivative[0].iter().copied().map(k));
        return Ok(());
    }
    let requested;
    let st = if (varies(dt)
        || varies(dp) && (!c.inputs().specification.pressure.is_free() || S::DEGREE > 2))
        && at.standard.derivative.len() <= S::DEGREE
    {
        requested = reaction_standard_series(
            c.model(),
            c.inputs(),
            at.temperature,
            at.pressure,
            S::DEGREE,
        )?
        .standard;
        &requested
    } else {
        &at.standard
    };
    v.clear();
    v.resize(c.inputs().species.len(), S::ZERO);
    let mut add = |a, b, column: &[f64]| {
        let weight = power(dt, a) * power(dp, b);
        for (s, &d) in v.iter_mut().zip(column) {
            *s += weight * k(d);
        }
    };
    for (a, d) in st.derivative.iter().enumerate() {
        add(a, 0, d);
    }
    add(0, 1, &st.pressure_derivative);
    add(0, 2, &st.pressure_second_derivative);
    for (a, b, d) in &st.mixed {
        add(*a, *b, d);
    }
    let start = control_width(c);
    let end = start + 4 * c.inputs().reactions.len();
    let source = control
        .get(start..end)
        .filter(|v| v.iter().any(|&x| varies(x)));
    if source.is_some()
        || (!st.reference_diagnostics.is_empty() && g.theta.iter().any(|&v| varies(v)))
    {
        let nu = crate::activities::reaction_matrix(c.inputs());
        let qr = crate::math::PivotedQr::factor(&nu, crate::compile::lu_controls(&nu))
            .map_err(invalid)?;
        let mut rhs = vec![S::ZERO; nu.rows()];
        if g.theta.iter().any(|&v| varies(v)) && !st.reference_diagnostics.is_empty() {
            let columns = reference_columns(c, g, &c.inputs().reactions, false)?;
            for (d, col) in st.reference_diagnostics.iter().zip(columns.iter()) {
                rhs[d.reaction_index] = -reference_action(g, col, ReferencePart::Parameters)?;
            }
        }
        if let Some(source) = source {
            for ((q, law), v) in source
                .chunks_exact(4)
                .zip(&c.inputs().reactions)
                .zip(&mut rhs)
            {
                let tr = match &law.law {
                    ReactionLaw::Correlation(a) => a.reference_temperature,
                    _ => {
                        require(
                            !q[1..].iter().any(|&x| varies(x)),
                            "thermal coefficient action requires a correlation",
                        )?;
                        1.
                    }
                };
                *v -= q[0] + q[1] / g.t + q[2] * (g.t / k(tr)).log() + q[3] * g.t;
            }
        }
        for j in 1..S::COUNT {
            let column = qr
                .minimum_norm(&rhs.iter().map(|s| s.get(j)).collect::<Vec<_>>())
                .map_err(invalid)?;
            for (s, a) in v.iter_mut().zip(column) {
                s.set(j, s.get(j) + a);
            }
        }
    }
    Ok(())
}

// Reference actions must be taken on the source pressure branch, including
// mixed thermal/parameter columns. A missing column cannot be replaced by zero.
#[derive(Clone, Copy, PartialEq)]
enum ReferencePart {
    Parameters,
    Increment,
    Value,
    Temperature,
}
fn reference_columns<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    g: &Geometry<S>,
    laws: &[ReactionSpec],
    thermal: bool,
) -> Result<std::sync::Arc<Vec<refs::ReactionDiagnostic>>> {
    let active = g
        .theta
        .iter()
        .enumerate()
        .filter_map(|(i, &a)| varies(a).then_some(i))
        .collect::<Vec<_>>();
    let delta = |x: S| x - S::from_f64(x.center());
    let mut pairs = vec![];
    for (j, &a) in active.iter().enumerate() {
        for &b in &active[j..] {
            if varies(delta(g.theta[a]) * delta(g.theta[b])) {
                pairs.push((a, b));
            }
        }
    }
    // Parameter axes at a solved center are visited separately by the
    // sensitivity kernel. Lift their union once, without a dense theta² block.
    let parameters = if active.is_empty() {
        vec![]
    } else {
        (0..g.theta.len()).collect()
    };
    let order = S::DEGREE + usize::from(thermal);
    let pressure_order = (1..=S::DEGREE)
        .rev()
        .find(|&i| varies(power(delta(g.p), i)))
        .unwrap_or_default();
    let temperature_order = (1..=S::DEGREE)
        .rev()
        .find(|&i| varies(power(delta(g.t), i)))
        .unwrap_or_default()
        + usize::from(thermal);
    reference_batch(
        c,
        g.t.center(),
        g.p.center(),
        laws,
        refs::ReferenceOrders {
            order,
            parameters: &parameters,
            pairs: &pairs,
            pressure_order,
            temperature_order,
        },
    )
}
fn reference_batch(
    c: &CompiledSystem,
    t: f64,
    p: f64,
    laws: &[ReactionSpec],
    orders: refs::ReferenceOrders<'_>,
) -> Result<std::sync::Arc<Vec<refs::ReactionDiagnostic>>> {
    let m = c
        .model()
        .helmholtz()
        .ok_or_else(|| invalid("missing reference EOS"))?;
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
            .map(|a| match a {
                SpeciesReference::PureLiquid => refs::SpeciesReference::PureLiquid,
                SpeciesReference::PureGas => refs::SpeciesReference::PureGas,
                SpeciesReference::InfiniteDilution => refs::SpeciesReference::InfiniteDilution,
            })
            .collect(),
    };
    let rows = laws
        .iter()
        .filter_map(|law| {
            let r = law.reference?;
            Some(refs::ReactionReference {
                stoichiometry: law.stoichiometry.clone(),
                reference_pressure_pa: r.reference_pressure_pa,
                source_basis: match r.source_basis {
                    ReferenceSourceBasis::CommonMolalityInfiniteDilution => {
                        refs::ReferenceSourceBasis::CommonMolalityInfiniteDilution
                    }
                    ReferenceSourceBasis::RawMoleFractionInfiniteDilution => {
                        refs::ReferenceSourceBasis::RawMoleFractionInfiniteDilution
                    }
                },
            })
        })
        .collect::<Vec<_>>();
    m.reaction_reference_actions(t, p, &decl, &rows, orders)
        .map_err(invalid)
}

// Isothermal boundary iterations consume d/dP and d²/dP² only. Reuse
// the ordinary standard-state center and its minimum-norm species gauge.
pub(super) fn pressure_standard(
    c: &CompiledSystem,
    t: f64,
    p: f64,
) -> Result<crate::activities::StandardTerm> {
    let cols = reference_batch(
        c,
        t,
        p,
        &c.inputs().reactions,
        refs::ReferenceOrders {
            order: 2,
            parameters: &[],
            pairs: &[],
            pressure_order: 2,
            temperature_order: 0,
        },
    )?;
    let mut st = reaction_standard_series(c.model(), c.inputs(), t, p, 0)?.standard;
    for (d, col) in st.reference_diagnostics.iter_mut().zip(cols.iter()) {
        d.reference.clone_from(col);
    }
    let nu = crate::activities::reaction_matrix(c.inputs());
    let qr =
        crate::math::PivotedQr::factor(&nu, crate::compile::lu_controls(&nu)).map_err(invalid)?;
    for (b, column) in [
        (1, &mut st.pressure_derivative),
        (2, &mut st.pressure_second_derivative),
    ] {
        let mut rhs = vec![0.; nu.rows()];
        for d in &st.reference_diagnostics {
            rhs[d.reaction_index] =
                -d.partial(0, b)
                    .ok_or_else(|| DeclaredError::RefusedOperation {
                        operation: RefusedOperation::SourceRecovery,
                        detail: format!(
                            "reaction {} reference derivative (0,{b}) unavailable",
                            d.reaction_index
                        ),
                    })?;
        }
        *column = qr.minimum_norm(&rhs).map_err(invalid)?;
        let residual = crate::stoichiometry::product(&nu, column)
            .iter()
            .zip(&rhs)
            .fold(0f64, |v, (a, b)| v.hypot(a - b));
        let criterion = f64::EPSILON.sqrt() * rhs.iter().copied().fold(0f64, f64::hypot).max(1.);
        require(
            residual.is_finite() && residual <= criterion,
            "inconsistent standard state",
        )?;
    }
    Ok(st)
}
fn reference_action<S: Lanes<Real = f64>>(
    g: &Geometry<S>,
    column: &refs::ReactionDiagnostic,
    part: ReferencePart,
) -> Result<S> {
    let derivative = usize::from(part == ReferencePart::Temperature);
    let delta = |x: S| x - S::from_f64(x.center());
    let mut v = if part == ReferencePart::Value {
        S::from_f64(column.log_scale)
    } else {
        S::ZERO
    };
    for col in &column.derivatives {
        if col.temperature_order < derivative
            || (col.parameters.is_empty()
                && (part == ReferencePart::Parameters
                    || (part == ReferencePart::Increment && col.temperature_order == 0)))
        {
            continue;
        }
        let mut w = power(delta(g.t), col.temperature_order - derivative)
            * power(delta(g.p), col.pressure_order);
        for (j, &i) in col.parameters.iter().enumerate() {
            w *= delta(g.theta[i])
                / S::from_f64((1 + col.parameters[..j].iter().filter(|&&a| a == i).count()) as f64);
        }
        if varies(w) || w.center() != 0. {
            v += w * S::from_f64(
                col.value
                    .ok_or_else(|| unavailable(format!("reference action {:?}", col.status)))?,
            );
        }
    }
    Ok(v)
}
/// Conserved inventory per mole of solid (lattice water for a hydrate).
pub(crate) fn solid_balance<S: Scalar>(c: &CompiledSystem, y: &[S], solid: usize, row: usize) -> S {
    let mut value = S::from_f64(c.solids()[solid].balance[row]);
    if let Some(h) = &c.inputs().solids[solid].cage {
        for (j, &col) in c.layout().columns().iter().enumerate() {
            if let Coordinate::LogCageFraction(i, m, slot) = col
                && i == solid
                && slot > 0
            {
                let site = &h.cages[m];
                let species = site.guests[slot - 1].species_index;
                value +=
                    y[j].exp() * S::from_f64(site.multiplicity_per_water * c.b()[(row, species)]);
            }
        }
    }
    value
}

/// Guest free energy on the same density standard as the fluid.
/// The empty slot has only its mixing term.
fn slot_energy<S: Scalar<Real = f64>>(
    site: &epcsaft_props::CageSpec,
    slot: usize,
    u: S,
    t: S,
    standards: &[S],
) -> S {
    if slot == 0 {
        return u;
    }
    let guest = site.guests[slot - 1];
    u + standards[guest.species_index]
        - guest.occupancy.log_constant(t).unwrap()
        - (S::from_f64(R) * t).log()
}

pub(super) fn cage_row<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    y: &[S],
    j: usize,
    t: S,
    out: &Kernel<S>,
) -> S {
    let Coordinate::LogCageFraction(i, m, slot) = c.layout().columns()[j] else {
        unreachable!()
    };
    if slot == 0 {
        return c.layout().columns()[j..]
            .iter()
            .zip(&y[j..])
            .take_while(
                |&(&col, _)| matches!(col, Coordinate::LogCageFraction(s, k, _) if s == i && k == m),
            )
            .fold(-S::ONE, |sum, (_, &u)| sum + u.exp());
    }
    let site = &c.inputs().solids[i].cage.as_ref().unwrap().cages[m];
    let empty = c
        .layout()
        .column(Coordinate::LogCageFraction(i, m, 0))
        .unwrap();
    slot_energy(site, slot, y[j], t, &out.standards)
        - y[empty]
        - out.plane[site.guests[slot - 1].species_index]
}

pub(super) fn solids<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    at: &PhasePoint,
    g: &Geometry<S>,
    y: &[S],
    control: &[S],
    out: &mut Kernel<S>,
) -> Result<()> {
    let k = S::from_f64;
    for (i, (s, spec)) in c.solids().iter().zip(&c.inputs().solids).enumerate() {
        let law = &spec.dissolution;
        let p0 = law
            .reference
            .and_then(|a| a.reference_pressure_pa)
            .ok_or_else(|| invalid("missing solid reference pressure"))?;
        let mut log_k = k(at.solid_log_k[i])
            + control
                .get(series::source_end(c) - c.solids().len() + i)
                .copied()
                .unwrap_or(S::ZERO);
        if varies(g.t) || g.theta.iter().any(|&v| varies(v)) {
            let cols = reference_columns(c, g, std::slice::from_ref(law), false)?;
            log_k += reference_action(g, &cols[0], ReferencePart::Increment)?;
            if varies(g.t) {
                let ReactionLaw::Correlation(poly) = &law.law else {
                    return Err(unavailable("solid ln K temperature slope unavailable"));
                };
                let v = correlation(poly, g.t, 0)?;
                log_k += v - k(v.center());
            }
        }
        let gs = log_k
            + k(spec.molar_volume_m3_per_mol) * (g.p - k(p0)) / (k(R) * g.t)
            + dot(&law.stoichiometry, &out.standards);
        out.solid_gibbs.push(gs);
        let mut affinity = dot(&s.balance, &y[c.layout().primal_size()..]) - gs;
        if let Some(value) = cage_saturation(c, i, g.t, &out.plane, &out.standards)? {
            affinity += value.saturation_term;
        }
        out.affinity.push(affinity);
        if let Some(j) = s.column {
            let mut energy = gs;
            if let Some(h) = &spec.cage {
                for (k, &col) in c.layout().columns().iter().enumerate() {
                    if let Coordinate::LogCageFraction(s, m, slot) = col
                        && s == i
                    {
                        let site = &h.cages[m];
                        energy += S::from_f64(site.multiplicity_per_water)
                            * y[k].exp()
                            * slot_energy(site, slot, y[k], g.t, &out.standards);
                    }
                }
            }
            out.objective += y[j] * energy;
        }
    }
    Ok(())
}
pub fn solid_gibbs(c: &CompiledSystem, at: &PhasePoint, i: usize) -> Result<f64> {
    c.solids().get(i).ok_or_else(|| invalid("solid index"))?;
    let spec = &c.inputs().solids[i];
    let law = &spec.dissolution;
    let p0 = law
        .reference
        .and_then(|a| a.reference_pressure_pa)
        .ok_or_else(|| invalid("missing solid reference pressure"))?;
    Ok(at.solid_log_k[i]
        + spec.molar_volume_m3_per_mol * (at.pressure - p0) / (R * at.temperature)
        + dot(&law.stoichiometry, &at.standard.derivative[0]))
}
pub fn solid_affinity(c: &CompiledSystem, at: &PhasePoint, i: usize) -> Result<f64> {
    let gs = solid_gibbs(c, at, i)?;
    let mut affinity = dot(
        &c.solids()[i].balance,
        &at.point[c.layout().primal_size()..],
    ) - gs;
    if let Some(value) = cage_occupancy(c, at, i)? {
        affinity += value.saturation_term;
    }
    Ok(affinity)
}

fn correlation<S: Scalar>(poly: &ReactionLogPolynomial, t: S, order: usize) -> Result<S> {
    let [a, b, cc, d, e, f] = poly.coefficients;
    epcsaft_props::reaction_log_value(
        &epcsaft_props::ReactionLogPolynomial {
            a,
            b,
            c: cc,
            d,
            e,
            f,
            reference_temperature: poly.reference_temperature,
            temperature_min: poly.temperature_min,
            temperature_max: poly.temperature_max,
            standard_state_id: poly.standard_state_id.clone(),
        },
        t,
        order,
    )
    .map_err(invalid)
}

/// Convert the reaction standard in the density gauge to the ideal thermal
/// pressure basis. Differentiating g = h - T s + RT ln(RT/P0) gives both
/// constraints on species whose caloric records are missing.
pub(super) fn thermal_targets<S: Lanes<Real = f64>>(
    c: &CompiledSystem,
    g: &Geometry<S>,
    control: &[S],
    p0: f64,
) -> Result<Vec<[S; 2]>> {
    let k = S::from_f64;
    let t = g.t;
    let rt = k(R) * t;
    let columns = if c
        .inputs()
        .reactions
        .iter()
        .any(|law| law.reference.is_some())
    {
        reference_columns(c, g, &c.inputs().reactions, true)?
    } else {
        Default::default()
    };
    let mut refs = columns.iter();
    let mut out = vec![];
    for (i, law) in c.inputs().reactions.iter().enumerate() {
        let (mut l, mut slope, tr) = match &law.law {
            ReactionLaw::Correlation(a) => (
                correlation(a, t, 0)?,
                correlation(a, t, 1)?,
                a.reference_temperature,
            ),
            ReactionLaw::EquilibriumConstant(v) => (k(v.ln()), S::ZERO, 1.),
            ReactionLaw::AffinityJPerMol(v) => (-k(*v) / rt, k(*v) / (rt * t), 1.),
            ReactionLaw::SpeciesThermochemistry => {
                return Err(unavailable("species-derived anchor unavailable"));
            }
        };
        if law.reference.is_some() {
            let col = refs
                .next()
                .ok_or_else(|| invalid("missing reaction reference"))?;
            l += reference_action(g, col, ReferencePart::Value)?;
            slope += reference_action(g, col, ReferencePart::Temperature)?;
        }
        let j = control_width(c) + 4 * i;
        if let Some(q) = control.get(j..j + 4) {
            l += q[0] + q[1] / t + q[2] * (t / k(tr)).log() + q[3] * t;
            slope += -q[1] / (t * t) + q[2] / t + q[3];
        }
        let dn = k(sum(&law.stoichiometry));
        out.push([
            rt * (t * slope + dn),
            k(R) * (l + t * slope + dn * (S::ONE + (rt / k(p0)).log())),
        ]);
    }
    Ok(out)
}
