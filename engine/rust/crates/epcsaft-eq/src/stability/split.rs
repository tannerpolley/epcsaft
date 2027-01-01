//! Conserving donor directions and finite, extensive Gibbs comparisons.
use super::trials::*;
use crate::{
    compile::{CompiledSystem, compile_reaction_relaxed_split, lu_controls},
    declared::{DeclaredProblem, DeclaredTopology},
    driver::{StartPoint, try_solve_compiled},
    inventory::{Donors, donor_transfer},
    math::{Matrix, SimplexControls},
    problem::*,
    rows::PhaseEvaluation,
};
use epcsaft_core::{numerical_policy as policy, physical_constants::GAS_CONSTANT_J_PER_MOL_K as R};
use epcsaft_props::DerivativeOrder;

pub(super) fn controls(c: &CompiledSystem) -> SimplexControls {
    let tol = policy::COMPOSITION_SUM_TOLERANCE.value;
    SimplexControls {
        lu: lu_controls(c.b()),
        feasibility_tolerance: tol,
        optimality_tolerance: tol,
        ray_tolerance: tol,
        row_scale_cap: tol.recip(),
        max_iterations: policy::EQUILIBRIUM_MAX_ITERATIONS.value as usize,
    }
}
pub(super) fn append(y: &mut Vec<f64>, p: &PhaseSpec, x: &[f64], n: f64, eta: f64) {
    y.extend(p.support.iter().map(|&i| x[i].ln()));
    y.push(n);
    y.push(eta.ln());
}
fn accepted(t: &mut StabilityTrial, seed: Vec<f64>, beta: f64, delta: f64, error: f64) {
    t.resolved_descent = true;
    t.evidence = "numerically_resolved_descending_split_with_estimated_uncertainty".into();
    t.split_coordinates = seed;
    t.quantities.insert("split_beta_mol".into(), beta);
    t.quantities.insert("split_delta_g_over_rt".into(), delta);
    t.quantities
        .insert("split_error_estimate_over_rt".into(), error);
}
pub(super) fn verify(
    search: &mut Search<'_, '_>,
    r: &StabilityReport,
    t: &mut StabilityTrial,
) -> Result<()> {
    let a = search.parent;
    let c = a.c;
    let at = &a.at;
    let w = &t.composition;
    let z = &a.model.parameters().fixed.charge_number;
    let mut takes = vec![vec![]; at.phases.len()];
    let withdraw = a.reservoir.as_ref().map_or_else(
        || w.clone(),
        |(_, map)| (0..w.len()).map(|i| dot(map.row(i), w)).collect(),
    );
    let transferred = withdraw.iter().sum::<f64>();
    let mut capacity = 0.;
    for (p, f) in at.phases.iter().enumerate() {
        let cap = withdraw
            .iter()
            .zip(&f.composition)
            .filter(|(v, _)| **v > 0.)
            .map(|(v, x)| f.amount * x / v)
            .fold(
                if transferred > 0. {
                    f.amount / transferred
                } else {
                    f64::INFINITY
                },
                f64::min,
            );
        if cap > capacity {
            capacity = cap;
            t.donor = Some(p);
        }
    }
    let supplied = search.options.mode == StabilitySearchMode::Supplied;
    let collective = a.reservoir.is_none()
        && t.donor.is_none()
        && !supplied
        && search.options.mode != StabilitySearchMode::Fitting;
    let mut exchange = 0.;
    if let Some(p) = t.donor {
        takes[p] = withdraw;
    } else if collective {
        t.evidence = "indeterminate".into();
        let supply = Matrix::from_fn(takes.len(), w.len(), |j, i| {
            at.phases[j].amount * at.phases[j].composition[i]
        });
        let tr = donor_transfer(
            Donors {
                balances: c.b(),
                charges: z,
                available_mol: &supply,
                feed_total_mol: at.feed_total,
            },
            w,
            0.,
            controls(c),
        )
        .map_err(invalid)?;
        capacity = tr.capacity_mol;
        takes = tr.per_mole;
        let mut defect = w.clone();
        for take in &takes {
            require(
                charge(take, z).abs()
                    <= policy::COMPOSITION_SUM_TOLERANCE.value * take.iter().sum::<f64>(),
                "charged donor withdrawal",
            )?;
            for (v, n) in defect.iter_mut().zip(take) {
                *v -= n;
            }
        }
        exchange = dot(&defect, &r.plane_over_rt).abs();
        require(
            (0..c.rank()).all(|k| {
                capacity * dot(c.b().row(k), &defect).abs()
                    <= policy::ADDITION_MATERIAL_BALANCE.value * at.feed_total.max(1.)
            }),
            "donor transfer loses inventory",
        )?;
        t.evidence = "no_resolved_descent".into();
    }
    if !positive(capacity) {
        t.evidence = if supplied {
            "evaluated_without_positive_donor"
        } else {
            "negative_plane_without_positive_donor"
        }
        .into();
        t.message = "no positive conserved withdrawal".into();
        return Ok(());
    }
    let q = &mut t.quantities;
    let u = &search.options.standard_uncertainty_over_rt;
    let mut standard = dot(w, u);
    let gamma = (w.len() + 3) as f64 * f64::EPSILON;
    let (mut chemical, mut pressure, mut error) = (0., 0., q["energy_error_over_rt"] + exchange);
    for (j, take) in takes.iter().enumerate().filter(|(_, v)| !v.is_empty()) {
        let old = &r.present_phases[j];
        let n = take.iter().sum::<f64>();
        let correction = n * old["pressure_row"];
        chemical += dot(take, &a.mu[j]);
        pressure += correction;
        standard += take.iter().zip(u).map(|(v, e)| v.abs() * e).sum::<f64>();
        let scale = take
            .iter()
            .zip(&a.mu[j])
            .map(|(x, y)| (x * y).abs())
            .sum::<f64>();
        error += take.iter().map(|x| x.abs()).sum::<f64>()
            * old["association_energy_estimate_over_rt"]
            + gamma * (scale + correction.abs() + q["g_over_rt"].abs());
        if collective {
            q.insert(format!("donor_{j}_withdrawal_mol"), capacity * n);
        }
    }
    if let Some((system, _)) = &a.reservoir {
        exchange = (dot(w, &r.plane_over_rt) - chemical).abs();
        require(
            exchange <= system.inputs().policy.tolerances.row,
            "vapor transfer plane residual",
        )?;
        error += exchange;
    }
    error += standard
        + if collective {
            a.feasibility / capacity
        } else {
            0.
        };
    let slope = q["g_over_rt"] - chemical + pressure;
    let tpd = q["tpd_over_rt"];
    q.insert("donor_capacity_mol".into(), capacity);
    q.insert("donor_slope_over_rt".into(), slope);
    q.insert("donor_chemical_contraction_over_rt".into(), chemical);
    q.insert("donor_correction_over_rt".into(), slope - tpd);
    q.insert("descent_error_estimate_over_rt".into(), error);
    q.insert("standard_error_estimate_over_rt".into(), standard);
    q.insert("feasibility_error_estimate_over_rt".into(), a.feasibility);
    if supplied {
        return Ok(());
    }
    if search.explicit_search
        && !c.inputs().reactions.is_empty()
        && q.get("density_side").is_some_and(|s| *s < 0.)
        && search.options.mode != StabilitySearchMode::Fitting
        && c.rank() > 1
        && let Some(j) = t.donor
        && !t.present_phase_comparisons.iter().any(|d| {
            d.composition_max_distance.max(d.volume_log_distance)
                <= policy::PHASE_COINCIDENCE_DISTANCE.value
        })
        && tpd < -q["tpd_error_estimate_over_rt"]
    {
        t.evidence = "indeterminate".into();
        q.insert("reaction_relaxed".into(), 1.);
        if let Some(previous) = r.trials.iter().find(|v| {
            v.donor == t.donor
                && v.phase.support == t.phase.support
                && v.composition == t.composition
                && v.quantities.get("volume_m3_per_mol") == t.quantities.get("volume_m3_per_mol")
                && v.quantities.contains_key("reaction_relaxed")
        }) {
            t.split_checks.clone_from(&previous.split_checks);
            t.split_coordinates.clone_from(&previous.split_coordinates);
            t.evidence.clone_from(&previous.evidence);
            t.message.clone_from(&previous.message);
            t.resolved_descent = previous.resolved_descent;
            for (key, value) in &previous.quantities {
                if key.starts_with("split_") {
                    t.quantities.insert(key.clone(), *value);
                }
            }
            return Ok(());
        }
        return relaxed(search, r, t, j);
    }
    if !(tpd < 0. && slope < -error) {
        return Ok(());
    }
    t.evidence = "indeterminate".into();
    let mut beta = capacity;
    for _ in 0..=8 {
        if search.work.expired() {
            return Err(DeclaredError::Budget(None));
        }
        beta *= 0.5;
        let mut check = Values::from([("beta_mol".into(), beta), ("admitted".into(), 0.)]);
        let attempt = finite(a, r, t, &takes, beta, standard + exchange, &mut check);
        t.split_checks.push(check);
        match attempt {
            Ok((seed, delta, margin)) if delta < -margin => {
                let omitted: Vec<_> = t
                    .phase
                    .support
                    .iter()
                    .copied()
                    .filter(|i| t.quantities.contains_key(&format!("clamped_{i}")))
                    .collect();
                if a.reservoir.is_none()
                    && !omitted.is_empty()
                    && omitted.iter().all(|&i| z[i] == 0)
                {
                    let mut reduced = t.clone();
                    reduced.phase.support.retain(|i| !omitted.contains(i));
                    for &i in &omitted {
                        reduced.composition[i] = 0.;
                    }
                    let share = reduced.composition.iter().sum::<f64>();
                    if positive(share) {
                        for v in &mut reduced.composition {
                            *v /= share;
                        }
                        for take in takes.iter_mut().filter(|v| !v.is_empty()) {
                            for &i in &omitted {
                                take[i] = 0.;
                            }
                            for v in take {
                                *v /= share;
                            }
                        }
                        if let Ok((smaller, _, _)) = finite(
                            a,
                            r,
                            &reduced,
                            &takes,
                            beta * share,
                            standard + exchange,
                            &mut Values::new(),
                        ) {
                            t.reduced_split_coordinates = smaller;
                        }
                    }
                }
                accepted(t, seed, beta, delta, margin);
                return Ok(());
            }
            Err(e) => t.message += &format!(" finite split: {e:?}"),
            _ => {}
        }
    }
    Ok(())
}
fn finite(
    a: &Parent<'_>,
    r: &StabilityReport,
    t: &StabilityTrial,
    takes: &[Vec<f64>],
    beta: f64,
    extra: f64,
    check: &mut Values,
) -> Result<(Vec<f64>, f64, f64)> {
    let at = &a.at;
    let mut seed = vec![];
    let w = &t.composition;
    let moved = beta * t.quantities["g_over_rt"];
    let mut delta = moved;
    let mut scale = moved.abs();
    let mut error = a.repair_error + beta * (extra + t.quantities["energy_error_over_rt"]);
    if t.donor.is_none() {
        error += a.feasibility;
    }
    let mut defect: Vec<_> = w.iter().map(|v| beta * v.ln().exp()).collect();
    let tol = policy::COMPOSITION_SUM_TOLERANCE.value;
    for (j, (f, take)) in at.phases.iter().zip(takes).enumerate() {
        let p = &a.c.phases()[j];
        if take.is_empty() {
            append(&mut seed, p, &f.composition, f.amount, f.eta);
            continue;
        }
        let n = f.amount - beta * take.iter().sum::<f64>();
        let mut x = vec![0.; w.len()];
        for &i in &p.support {
            let before = f.amount * f.composition[i];
            x[i] = (before - beta * take[i]) / n;
            require(
                positive(n) && positive(x[i]),
                "split destroys donor support",
            )?;
            defect[i] += n * x[i].ln().exp() - before;
        }
        let charge = charge(&x, &a.model.parameters().fixed.charge_number);
        let sum = x.iter().sum::<f64>() - 1.;
        check.insert("charge_residual".into(), charge);
        check.insert("normalization_residual".into(), sum);
        require(
            charge.abs().max(sum.abs()) <= tol,
            "split composition residual",
        )?;
        let v = if t.donor.is_some() {
            root(a.model, at.temperature, at.pressure, &x, p.kind)?
                .molar_density
                .recip()
        } else {
            f.volume
        };
        let (q, _) = energy(
            a.model,
            at.temperature,
            at.pressure,
            &x,
            v,
            &r.standard_over_rt,
        )?;
        let before = f.amount * r.present_phases[j]["g_over_rt"];
        let after = n * q["g_over_rt"];
        delta += after - before;
        scale += after.abs() + before.abs();
        error +=
            n * q["energy_error_over_rt"] + f.amount * r.present_phases[j]["energy_error_over_rt"];
        append(
            &mut seed,
            p,
            &x,
            n,
            a.model
                .packing_fraction_coefficient(at.temperature, &x)
                .map_err(invalid)?
                / v,
        );
    }
    let system = a.reservoir.as_ref().map_or(a.c, |(c, _)| *c);
    let moiety = (0..system.rank())
        .map(|k| dot(system.b().row(k), &defect).abs())
        .fold(0., f64::max);
    let limit = policy::ADDITION_MATERIAL_BALANCE.value * at.feed_total.max(1.);
    check.insert("moiety_error_mol".into(), moiety);
    let conserve_species =
        a.reservoir.is_none() && (t.donor.is_some() || system.inputs().reactions.is_empty());
    if conserve_species {
        check.insert("component_error_mol".into(), norm(&defect));
    }
    require(
        moiety <= limit && (!conserve_species || norm(&defect) <= limit),
        "finite split inventory defect",
    )?;
    append(
        &mut seed,
        &t.phase,
        w,
        beta,
        t.quantities["packing_fraction"],
    );
    error += (w.len() + 3) as f64 * f64::EPSILON * scale;
    if t.donor.is_none() {
        error += dot(&defect, &r.plane_over_rt).abs();
    }
    check.insert("admitted".into(), 1.);
    check.insert("delta_g_over_rt".into(), delta);
    check.insert("error_estimate_over_rt".into(), error);
    Ok((seed, delta, error))
}

// Fixed-volume order-zero reference Taylor contraction along an extensive
// donor path. Pressure-closed reference states cannot represent this path.
fn motion(
    a: &Parent<'_>,
    f: &PhaseEvaluation,
    dn: &[f64],
    dv: f64,
) -> Result<(f64, f64, f64, bool, usize)> {
    let mut nodes = [None; 129];
    let mut direction = vec![0.; 2 + dn.len() + a.model.active_parameters().len()];
    direction[2..2 + dn.len()].copy_from_slice(dn);
    let sample = |s: f64| -> Result<(f64, f64)> {
        let n = f.amount + s * dn.iter().sum::<f64>();
        let v = (f.amount * f.volume + s * dv) / n;
        require(positive(v) && positive(n), "nonpositive Gibbs path")?;
        let x: Vec<_> = f
            .composition
            .iter()
            .zip(dn)
            .map(|(x, d)| (f.amount * x + s * d) / n)
            .collect();
        let temp = a.at.temperature;
        let d = a
            .model
            .evaluate(temp, v, &x, DerivativeOrder::IsothermalPhaseGradient)
            .map_err(invalid)?;
        let mechanical = (a.at.pressure / (R * temp) - v.recip() + d.gradient[1]) * dv;
        let contraction = a
            .model
            .residual_contraction(temp, v, &x, &[&direction])
            .map_err(invalid)?;
        let mut value = mechanical + contraction;
        let mut scale = mechanical.abs() + contraction.abs();
        let mut floor = dv.abs() * d.gradient_floor;
        for (i, &w) in x.iter().enumerate().filter(|(_, w)| **w > 0.) {
            let term = (w / v).ln() + a.shift[i];
            value += dn[i] * term;
            scale += dn[i].abs() * (term.abs() + a.shift[i].abs() + d.gradient[2 + i].abs());
            floor += dn[i].abs() * d.gradient_floor;
        }
        Ok((
            value,
            floor + (8 * x.len() + 24) as f64 * f64::EPSILON * scale,
        ))
    };
    let (mut previous, mut last_floor, mut refined) = (f64::NAN, f64::NAN, false);
    for n in [4, 8, 16, 32, 64, 128] {
        let (mut integral, mut floor) = (0., 0.);
        for i in 0..=n {
            let node = &mut nodes[i * (128 / n)];
            let (v, e) = if let Some(pair) = *node {
                pair
            } else {
                let pair = sample(i as f64 / n as f64)?;
                *node = Some(pair);
                pair
            };
            let weight = if i == 0 || i == n {
                1.
            } else if i % 2 == 1 {
                4.
            } else {
                2.
            } / (3 * n) as f64;
            integral += weight * v;
            floor += weight * e;
        }
        let quad = (integral - previous).abs() / 15.;
        let next = quad <= floor + last_floor;
        let qualified = n >= 32 && refined && next;
        if qualified || n == 128 {
            return Ok((integral, floor, quad, qualified, n));
        }
        previous = integral;
        last_floor = floor;
        refined = next;
    }
    unreachable!()
}
fn relaxed(
    search: &mut Search<'_, '_>,
    r: &StabilityReport,
    t: &mut StabilityTrial,
    j: usize,
) -> Result<()> {
    let a = search.parent;
    let f = &a.at.phases[j];
    let mut input = a.c.inputs().clone();
    input.specification = Specification {
        temperature: Intensive::Fixed(a.at.temperature),
        pressure: Intensive::Fixed(a.at.pressure),
        targets: vec![],
    };
    input.loading = None;
    input.solids.clear();
    input.feed = Feed {
        kind: FeedKind::Amounts,
        values: f.composition.iter().map(|x| x * f.amount).collect(),
        solvent: vec![],
        solvent_mass_kg: 1.,
    };
    let mut donor = a.c.phases()[j].clone();
    donor.amount = AmountKind::Free;
    donor.packing_guess = Some(f.eta);
    donor.composition_guess = donor.support.iter().map(|&i| f.composition[i]).collect();
    let mut vapor = t.phase.clone();
    vapor.name = "reaction-relaxed-trial".into();
    vapor.kind = PhaseKind::Vapor;
    vapor.packing_guess = Some(t.quantities["packing_fraction"]);
    vapor.composition_guess = vapor.support.iter().map(|&i| t.composition[i]).collect();
    let problem = DeclaredProblem::new(DeclaredTopology::new(donor, vec![vapor])?, input)?;
    let c = compile_reaction_relaxed_split(a.c.model(), &problem)?;
    let result = try_solve_compiled(&c, &StartPoint::default(), search.backend, search.work)?;
    let mut end = StabilityReport::default();
    if !result.success {
        return Err(result
            .failure
            .unwrap_or_else(|| invalid("reaction-relaxed split has no accepted endpoint")));
    }
    let b = Parent::new(&c, &result, &mut end)?;
    require(
        r.standard_over_rt == end.standard_over_rt,
        "reaction-relaxed reference changed",
    )?;
    let (left, added) = (&b.at.phases[0], &b.at.phases[1]);
    let dn: Vec<_> = f
        .composition
        .iter()
        .zip(&left.composition)
        .map(|(x, y)| left.amount * y - f.amount * x)
        .collect();
    let change: Vec<_> = dn
        .iter()
        .zip(&added.composition)
        .map(|(v, x)| v + added.amount * x)
        .collect();
    require(
        (0..a.c.rank()).all(|k| {
            dot(a.c.b().row(k), &change).abs()
                <= policy::ADDITION_MATERIAL_BALANCE.value * f.amount.max(1.)
        }),
        "relaxed inventory defect",
    )?;
    let (integral, floor, quad, qualified, n) =
        motion(a, f, &dn, left.amount * left.volume - f.amount * f.volume)?;
    let plane = dot(&change, &r.plane_over_rt);
    let delta = integral
        + added.amount
            * (end.present_phases[1]["g_over_rt"] - dot(&added.composition, &r.plane_over_rt))
        + plane;
    let mut common = a.repair_error + b.repair_error + plane.abs();
    for (i, &d) in dn.iter().enumerate() {
        let magnitude = d.abs() + added.amount * added.composition[i];
        if magnitude > 0. {
            common += magnitude
                * (a.errors[i]
                    + search
                        .options
                        .standard_uncertainty_over_rt
                        .get(i)
                        .copied()
                        .unwrap_or_default());
        }
    }
    let mut endpoint = -f.amount * r.present_phases[j]["g_over_rt"];
    let mut scale = endpoint.abs();
    let mut endpoint_error = common
        + a.feasibility
        + b.feasibility
        + f.amount * r.present_phases[j]["energy_error_over_rt"];
    for q in &end.present_phases {
        endpoint += q["amount_mol"] * q["g_over_rt"];
        scale += q["amount_mol"] * q["g_over_rt"].abs();
        endpoint_error += q["amount_mol"] * q["energy_error_over_rt"];
    }
    endpoint_error += (dn.len() + 3) as f64 * f64::EPSILON * scale;
    let error =
        common + added.amount * end.present_phases[1]["energy_error_over_rt"] + floor + quad;
    record_relaxed(
        t,
        added.amount,
        (delta, error),
        (endpoint, endpoint_error),
        (floor, quad, qualified, n),
        end.standard_over_rt == r.standard_over_rt,
        || {
            let start: usize = a.c.phases()[..j].iter().map(|p| p.support.len() + 2).sum();
            let width = a.c.phases()[j].support.len() + 2;
            let mut seed = r.candidate_coordinates.clone();
            seed[start..start + width].copy_from_slice(&end.candidate_coordinates[..width]);
            seed.extend_from_slice(&end.candidate_coordinates[width..]);
            seed
        },
    );
    Ok(())
}

fn record_relaxed(
    t: &mut StabilityTrial,
    beta: f64,
    (delta, error): (f64, f64),
    (endpoint, endpoint_error): (f64, f64),
    (floor, quad, qualified, n): (f64, f64, bool, usize),
    same_standards: bool,
    seed: impl FnOnce() -> Vec<f64>,
) {
    let capped = !qualified
        && endpoint < -endpoint_error
        && (endpoint - delta).abs() <= error + endpoint_error
        && same_standards;
    t.split_checks.push(Values::from([
        ("quadrature_panels".into(), n as f64),
        ("integral_qualified".into(), f64::from(qualified)),
        ("quadrature_error_over_rt_mol".into(), quad),
        ("integration_floor_over_rt_mol".into(), floor),
        ("gibbs_change_over_rt_mol".into(), delta),
        ("complete_error_over_rt_mol".into(), error),
        ("endpoint_gibbs_change_over_rt_mol".into(), endpoint),
        ("endpoint_error_over_rt_mol".into(), endpoint_error),
        ("admitted".into(), f64::from(qualified || capped)),
    ]));
    if delta < -error && (qualified || capped) {
        if capped {
            t.message += " incomplete Gibbs integral refinement";
            accepted(t, seed(), beta, endpoint, endpoint_error);
        } else {
            accepted(t, seed(), beta, delta, error);
        }
    } else if qualified && delta > error {
        t.evidence = "no_resolved_descent".into();
    } else {
        t.message += " unresolved reaction-relaxed Gibbs integral";
    }
}

#[test]
fn relaxed_split_witness_uses_the_corroborating_pair_only_when_unqualified() {
    let trial = |qualified, delta, endpoint, same_standards| {
        let mut t = blank(phase(PhaseKind::Liquid, vec![0], "trial"), "test".into());
        record_relaxed(
            &mut t,
            1.,
            (delta, 2.),
            (endpoint, 1.),
            (0.25, 0.5, qualified, 128),
            same_standards,
            || vec![1.],
        );
        let check = &t.split_checks[0];
        assert_eq!(check["quadrature_panels"], 128.);
        assert_eq!(check["integral_qualified"], f64::from(qualified));
        assert_eq!(check["gibbs_change_over_rt_mol"], delta);
        assert_eq!(check["complete_error_over_rt_mol"], 2.);
        assert_eq!(check["endpoint_gibbs_change_over_rt_mol"], endpoint);
        assert_eq!(check["endpoint_error_over_rt_mol"], 1.);
        t
    };
    for (qualified, center, error) in [(true, -5., 2.), (false, -4., 1.)] {
        let t = trial(qualified, -5., -4., true);
        assert!(t.resolved_descent);
        assert_eq!(t.quantities["split_delta_g_over_rt"], center);
        assert_eq!(t.quantities["split_error_estimate_over_rt"], error);
        assert_eq!(
            t.message.contains("incomplete Gibbs integral refinement"),
            !qualified
        );
    }
    for t in [
        trial(false, -5., -9., true),  // disjoint intervals
        trial(false, -5., -4., false), // different standards
        trial(false, -2., -4., true),  // integral touches zero
        trial(false, -3., -1., true),  // endpoint touches zero
    ] {
        assert!(!t.resolved_descent);
        assert!(!t.quantities.contains_key("split_delta_g_over_rt"));
        assert!(!t.quantities.contains_key("split_error_estimate_over_rt"));
        assert!(
            t.message
                .contains("unresolved reaction-relaxed Gibbs integral")
        );
    }
}

#[test]
fn half_withdrawal_cannot_verify_a_finite_split() {
    let r = fold_tests::parent();
    let mut report = StabilityReport::default();
    let a = Parent::new(&r.compiled, &r, &mut report).unwrap();
    let point = fold_tests::point(&a);
    let mut trial = blank(a.c.phases()[0].clone(), "test".into());
    trial.composition = point.x;
    trial.donor = Some(0);
    trial.quantities = energy(
        a.model,
        a.at.temperature,
        a.at.pressure,
        &trial.composition,
        point.density.recip(),
        &report.standard_over_rt,
    )
    .unwrap()
    .0;
    let take = trial.composition.iter().map(|v| 0.5 * v).collect();
    let mut check = Values::from([("admitted".into(), 0.)]);
    let error = finite(&a, &report, &trial, &[take], 0.1, 0., &mut check).unwrap_err();
    assert!(format!("{error:?}").contains("finite split inventory defect"));
    assert_eq!(check["admitted"], 0.);
    assert!(check["moiety_error_mol"] > policy::ADDITION_MATERIAL_BALANCE.value * a.at.feed_total);
}
