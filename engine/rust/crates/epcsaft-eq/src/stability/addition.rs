//! Initialization of a new physical declaration, with conserved amounts.
use super::{
    split::{append, controls},
    trials::*,
};
use crate::{
    compile::{CompiledSystem, compile_declared},
    declared::{DeclaredProblem, DeclaredTopology},
    driver::{EquilibriumResult, StartPoint, TopologyEvent},
    inventory::frozen_assemblage,
    math::Matrix,
    problem::*,
    rows::{self, PrepareOptions},
};
use epcsaft_core::{numerical_policy as policy, physical_constants::GAS_CONSTANT_J_PER_MOL_K as R};
use epcsaft_props::{DerivativeOrder, HelmholtzModel, density::DensityBranch};

pub(super) fn declaration(
    c: &CompiledSystem,
    phases: Vec<PhaseSpec>,
    mut seed: Vec<f64>,
    previous: &[f64],
) -> Result<(CompiledSystem, StartPoint)> {
    let mut phases = phases.into_iter();
    let topology = DeclaredTopology::new(
        phases.next().ok_or_else(|| invalid("empty declaration"))?,
        phases.collect(),
    )?;
    let problem = DeclaredProblem::new(topology, c.inputs().clone())?
        .with_solid_calorics(c.solid_calorics().to_vec())?;
    let next = compile_declared(c.model(), &problem)?;
    if !seed.is_empty() {
        // Preserve crystal inventories and any free intensives when
        // rebuilding a topology after a vanished branch.
        for &coordinate in &next.layout().columns()[seed.len()..next.layout().primal_size()] {
            seed.push(
                c.layout()
                    .column(coordinate)
                    .and_then(|j| previous.get(j))
                    .copied()
                    .unwrap_or_default(),
            );
        }
        require(
            seed.len() == next.layout().primal_size(),
            "split seed width",
        )?;
        seed.resize(next.layout().unknown_count(), 0.);
    }
    Ok((next, StartPoint::coordinates(seed)))
}

fn fraction(z: &[f64], k: &[f64]) -> Option<f64> {
    if !k.iter().copied().all(positive) {
        return None;
    }
    let rr = |b: f64| {
        z.iter()
            .zip(k)
            .map(|(x, k)| x * (k - 1.) / ((1. - b) + b * k))
            .sum::<f64>()
    };
    if rr(0.) <= 0. || rr(1.) >= 0. {
        return None;
    }
    let (mut lo, mut hi) = (0., 1.);
    loop {
        let mid = (lo + hi) * 0.5;
        let f = rr(mid);
        if f == 0. || mid == lo || mid == hi {
            return (mid > 0. && mid < 1.).then_some(mid);
        }
        if f > 0. {
            lo = mid;
        } else {
            hi = mid;
        }
    }
}
pub(super) fn k_seed(
    c: &CompiledSystem,
    liquid: f64,
    vapor: Option<f64>,
) -> Result<(CompiledSystem, StartPoint)> {
    let m = model(c)?;
    let (t, p) = (c.seed_temperature(), c.seed_pressure());
    let z = c.feed_composition();
    let (mut x, mut y) = (z.to_vec(), z.to_vec());
    let (mut l, mut v) = (liquid, vapor.unwrap_or(p / (R * t)));
    require(
        vapor.is_none() || (l / v).ln().abs() > policy::PHASE_COINCIDENCE_DISTANCE.value,
        "coincident parent roots",
    )?;
    let mut k = vec![1.; z.len()];
    let mut beta = 0.;
    let mut prior = None::<[f64; 2]>;
    let density = |kind, x: &[f64], rho: f64, previous: Option<f64>| -> Result<f64> {
        let branch = if kind == PhaseKind::Liquid {
            DensityBranch::Liquid
        } else {
            DensityBranch::Vapor
        };
        let r = super::tpd::continuation_root(
            m,
            t,
            p,
            x,
            branch,
            super::tpd::density_start(rho, previous),
        )
        .map_err(invalid)?;
        require(r.regular(), "unresolved SSI density")?;
        Ok(r.molar_density)
    };
    for pass in 0..=policy::TANGENT_PLANE_SUBSTITUTIONS.value as usize {
        if pass > 0 {
            let old = [l, v];
            l = density(PhaseKind::Liquid, &x, l, prior.map(|d| d[0]))?;
            v = density(PhaseKind::Vapor, &y, v, prior.map(|d| d[1]))?;
            prior = Some(old);
            require(
                l > v && (l / v).ln() > policy::PHASE_COINCIDENCE_DISTANCE.value,
                "collapsed or reversed K branches",
            )?;
        }
        let dl = m
            .evaluate(t, l.recip(), &x, DerivativeOrder::FixedParameterGradient)
            .map_err(invalid)?;
        let dv = if pass == 0 && vapor.is_none() {
            None
        } else {
            Some(
                m.evaluate(t, v.recip(), &y, DerivativeOrder::FixedParameterGradient)
                    .map_err(invalid)?,
            )
        };
        for &i in &c.phases()[0].support {
            k[i] = ((l / v).ln() + dl.gradient[2 + i]
                - dv.as_ref().map_or(0., |d| d.gradient[2 + i]))
            .exp();
        }
        beta = fraction(z, &k).ok_or_else(|| invalid("no interior Rachford-Rice root"))?;
        for i in 0..z.len() {
            x[i] = z[i] / (1. - beta + beta * k[i]);
            y[i] = k[i] * x[i];
        }
    }
    let mut phases = c.phases().to_vec();
    let mut other = phases[0].clone();
    other.kind = if other.kind == PhaseKind::Liquid {
        PhaseKind::Vapor
    } else {
        PhaseKind::Liquid
    };
    other.name = if other.kind == PhaseKind::Liquid {
        "L2"
    } else {
        "V2"
    }
    .into();
    phases.push(other);
    let mut seed = vec![];
    for spec in &phases {
        let (x, n, rho) = if spec.kind == PhaseKind::Liquid {
            (&x, 1. - beta, l)
        } else {
            (&y, beta, v)
        };
        append(
            &mut seed,
            spec,
            x,
            c.feed_total() * n,
            m.packing_fraction_coefficient(t, x).map_err(invalid)? * rho,
        );
    }
    declaration(c, phases, seed, &[])
}
pub(super) fn margin(r: &StabilityReport) -> f64 {
    let solids = r.solid_candidate.as_ref().map_or(0., |s| {
        s.rows
            .iter()
            .zip(&s.margins)
            .map(|(row, m)| {
                row.amount_mol.abs() * row.affinity.abs()
                    + m * row.affinity.abs()
                    + f64::EPSILON * row.objective_over_rt_mol.abs()
            })
            .sum::<f64>()
    });
    solids
        + r.present_phases
            .iter()
            .map(|q| q["amount_mol"] * q["energy_error_over_rt"])
            .sum::<f64>()
}
/// Lower ln(packing) bound that keeps a charged liquid on its condensed side:
/// the liquid-side negative-slope density at composition `x`. Other phases,
/// other permittivity forms and scans without a density loop have none.
pub(crate) fn liquid_packing_bound(
    m: &HelmholtzModel,
    spec: &PhaseSpec,
    temperature: f64,
    pressure: f64,
    x: &[f64],
) -> Result<Option<f64>> {
    let fixed = &m.parameters().fixed;
    if spec.kind != PhaseKind::Liquid
        || spec.support.iter().all(|&i| fixed.charge_number[i] == 0)
        || !epcsaft_core::parameters::condensed_only_permittivity(fixed.permittivity_form)
    {
        return Ok(None);
    }
    let liquid = root(m, temperature, pressure, x, spec.kind)?;
    let Some(rho) = liquid.density_loop.outer(DensityBranch::Liquid) else {
        return Ok(None);
    };
    let coefficient = m
        .packing_fraction_coefficient(temperature, x)
        .map_err(invalid)?;
    Ok(Some((rho * coefficient).ln()))
}
pub(super) fn add(
    parent: &EquilibriumResult,
    r: &StabilityReport,
    t: &StabilityTrial,
    reduced: bool,
) -> Result<(CompiledSystem, StartPoint)> {
    let c = &parent.compiled;
    let at = parent
        .state
        .as_ref()
        .ok_or_else(|| invalid("missing parent state"))?;
    let mut p = t.phase.clone();
    if let Some(&side) = t.quantities.get("density_side") {
        if side > 0. {
            p.kind = PhaseKind::Liquid;
        } else if side < 0. {
            p.kind = PhaseKind::Vapor;
        }
    }
    require(
        p.kind != PhaseKind::Vapor || p.support.iter().all(|&i| c.inputs().species[i].charge == 0),
        "charged vapor entry",
    )?;
    p.composition_guess.clear();
    p.packing_guess = None;
    let label = if p.kind == PhaseKind::Vapor { "V" } else { "L" };
    let mut index = c.phases().len() + 1;
    while c
        .phases()
        .iter()
        .any(|s| s.name == format!("{label}{index}"))
    {
        index += 1;
    }
    p.name = format!("{label}{index}");
    if reduced {
        p.support
            .retain(|i| !t.quantities.contains_key(&format!("clamped_{i}")));
    }
    let mut phases = c.phases().to_vec();
    let mut seed = if reduced {
        t.reduced_split_coordinates.clone()
    } else {
        t.split_coordinates.clone()
    };
    let mut previous = at.point.clone();
    let present = c
        .solids()
        .iter()
        .zip(&at.present)
        .filter_map(|(s, &active)| active.then_some(s))
        .collect::<Vec<_>>();
    if phases.len() + present.len()
        >= c.layout().amount_rank() + c.inputs().specification.targets.len()
    {
        let mut w = t.composition.clone();
        let mut cost = t.quantities["tpd_over_rt"];
        if reduced {
            for (i, x) in w.iter_mut().enumerate() {
                if !p.support.contains(&i) {
                    *x = 0.;
                }
            }
            let sum = w.iter().sum::<f64>();
            for x in &mut w {
                *x /= sum;
            }
            let (q, _) = energy(
                model(c)?,
                at.temperature,
                at.pressure,
                &w,
                t.quantities["volume_m3_per_mol"],
                &r.standard_over_rt,
            )?;
            cost = q["g_over_rt"] - dot(&w, &r.plane_over_rt);
        }
        require(
            cost < -policy::EQUILIBRIUM_ROW_RESIDUAL.value,
            "replacement entry criterion",
        )?;
        let entry = phases.len() + present.len();
        let cols = Matrix::from_fn(c.rank(), entry + 1, |i, j| {
            if let Some(f) = at.phases.get(j) {
                dot(c.b().row(i), &f.composition)
            } else if j == entry {
                dot(c.b().row(i), &w)
            } else {
                present[j - phases.len()].balance[i]
            }
        });
        let sol = frozen_assemblage(c.balance(), &cols, &[cost], controls(c)).map_err(invalid)?;
        for (i, s) in present.iter().enumerate() {
            previous[s
                .column
                .ok_or_else(|| invalid("pinned solid on free face"))?] =
                sol.amounts_mol[phases.len() + i];
        }
        let n = sol.amounts_mol[entry];
        require(-cost * n > margin(r), "replacement gain below uncertainty")?;
        seed.clear();
        phases.clear();
        for (j, spec) in c.phases().iter().enumerate() {
            let amount = sol.amounts_mol[j];
            if amount > 0. {
                phases.push(spec.clone());
                let f = &at.phases[j];
                append(&mut seed, spec, &f.composition, amount, f.eta);
            }
        }
        let eta = model(c)?
            .packing_fraction_coefficient(at.temperature, &w)
            .map_err(invalid)?
            / t.quantities["volume_m3_per_mol"];
        append(&mut seed, &p, &w, n, eta);
    }
    let lower = liquid_packing_bound(model(c)?, &p, at.temperature, at.pressure, &t.composition)?;
    let entry = phases.len();
    phases.push(p);
    let (system, mut start) = declaration(c, phases, seed, &previous)?;
    start.log_packing_lower_bounds = lower.map(|v| (entry, v)).into_iter().collect();
    Ok((system, start))
}
pub(super) fn omission_admitted(result: &EquilibriumResult, trial: &StabilityTrial) -> bool {
    let c = &result.compiled;
    let Some(at) = &result.state else {
        return false;
    };
    let Some(f) = at.phases.last() else {
        return false;
    };
    let lambda = &at.point[c.layout().primal_size()..];
    trial
        .phase
        .support
        .iter()
        .filter(|i| !c.phases().last().unwrap().support.contains(i))
        .all(|&i| {
            let estimate =
                f.volume.ln() - f.derivative.gradient[i + 2] - at.standard.derivative[0][i]
                    + dot(&c.b().column(i), lambda);
            let bound = policy::EQUILIBRIUM_COMPOSITION_BOX
                .value
                .min(
                    policy::EQUILIBRIUM_BOX_INVENTORY_FRACTION.value
                        * c.inventory_upper_bounds()[i],
                )
                .max(policy::EQUILIBRIUM_BOX_FLOOR.value);
            estimate.is_finite() && estimate < bound.ln()
        })
}
pub(super) fn remove(
    result: &EquilibriumResult,
    removed: &mut Vec<Removed>,
) -> Result<(CompiledSystem, StartPoint)> {
    let c = &result.compiled;
    let at = rows::prepare_point(c, result.coordinates(), PrepareOptions::default())?;
    let (drop, recipient) = match result.topology_event {
        TopologyEvent::Coalescence(i, j) => (j, Some(i)),
        TopologyEvent::PhaseDisappearance(j) => (j, None),
        _ => return Err(invalid("no removal event")),
    };
    let gone = &at.phases[drop];
    let old = &c.phases()[drop];
    removed.push((old.clone(), gone.composition.clone()));
    let keep = (0..at.phases.len())
        .find(|&j| {
            j != drop
                && recipient.is_none_or(|i| i == j)
                && old
                    .support
                    .iter()
                    .all(|i| c.phases()[j].support.contains(i))
        })
        .ok_or_else(|| invalid("no inventory recipient"))?;
    let tol = policy::ADDITION_MATERIAL_BALANCE.value * at.feed_total.max(1.);
    // A free-intensive correction can continue past the phase boundary
    // by more than roundoff. Fixed TP still permits only a tiny defect.
    let handoff = c
        .inputs()
        .specification
        .pair()
        .is_some_and(|p| p != FlashPair::Tp);
    // Transfer the signed defect without clipping it. Only the reduced,
    // re-solved cell can be admitted, never a negative phase.
    require(
        (nonnegative(gone.amount)
            || (recipient.is_none()
                && (gone.amount >= -tol || handoff && gone.amount.is_finite())))
            && positive(at.phases[keep].amount)
            && positive(at.phases[keep].amount + gone.amount),
        "invalid removal amounts",
    )?;
    let mut phases = vec![];
    let mut seed = vec![];
    let m = model(c)?;
    let mut defect = vec![0.; c.b().cols()];
    for (j, f) in at.phases.iter().enumerate().filter(|(j, _)| *j != drop) {
        let spec = &c.phases()[j];
        let mut x: Vec<_> = f
            .composition
            .iter()
            .zip(&gone.composition)
            .map(|(v, w)| v * f.amount + if j == keep { w * gone.amount } else { 0. })
            .collect();
        let amount = x.iter().sum::<f64>();
        for (d, v) in defect.iter_mut().zip(&mut x) {
            let old = *v;
            *v /= amount;
            *d += amount * *v - old;
        }
        require(
            spec.support.iter().all(|&i| positive(x[i]))
                && charge(&x, &m.parameters().fixed.charge_number).abs()
                    <= policy::COMPOSITION_SUM_TOLERANCE.value,
            "removal destroys support or charge",
        )?;
        let rho = if j == keep {
            root(m, at.temperature, at.pressure, &x, spec.kind)?.molar_density
        } else {
            f.volume.recip()
        };
        append(
            &mut seed,
            spec,
            &x,
            amount,
            m.packing_fraction_coefficient(at.temperature, &x)
                .map_err(invalid)?
                * rho,
        );
        phases.push(spec.clone());
    }
    require(
        norm(&defect) <= tol && (0..c.rank()).all(|k| dot(c.b().row(k), &defect).abs() <= tol),
        "removal loses inventory",
    )?;
    declaration(c, phases, seed, &at.point)
}

/// Recheck condensed-domain liquids on the accepted label root before
/// publishing a lower-G addition, retaining the actual anchor distances.
pub(super) fn liquid_anchors(result: &EquilibriumResult) -> Result<Values> {
    let mut anchors = Values::new();
    let c = &result.compiled;
    let m = model(c)?;
    let fixed = &m.parameters().fixed;
    if !epcsaft_core::parameters::condensed_only_permittivity(fixed.permittivity_form) {
        return Ok(anchors);
    }
    let at = result
        .state
        .as_ref()
        .ok_or_else(|| invalid("missing addition state"))?;
    for (p, f) in c.phases().iter().zip(&at.phases) {
        if p.kind != PhaseKind::Liquid || !p.support.iter().any(|&i| fixed.charge_number[i] != 0) {
            continue;
        }
        let liquid = root(m, at.temperature, at.pressure, &f.composition, p.kind)?;
        let distance = (liquid.molar_density * f.volume).ln().abs();
        require(
            liquid.density_side() == epcsaft_props::density::DensitySide::Liquid
                && distance <= policy::DENSITY_ANCHOR_LOG_WINDOW.value,
            "addition outside condensed domain",
        )?;
        anchors.insert(
            format!("addition_{}_root_residual", p.name),
            liquid.convergence.residual,
        );
        anchors.insert(
            format!("addition_{}_root_log_displacement", p.name),
            distance,
        );
    }
    Ok(anchors)
}

#[test]
fn unity_ratios_cannot_supply_an_interior_seed() {
    let z = [0.5, 0.5];
    assert_eq!(fraction(&z, &[1., 1.]), None);
    assert_eq!(fraction(&z, &[2., 0.5]), Some(0.5));
}
