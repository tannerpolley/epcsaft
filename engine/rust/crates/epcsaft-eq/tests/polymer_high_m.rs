//! #468 R6. Declared liquid splits, with no claim of global stability.
use AmountKind::Free;
use PhaseKind::{Liquid, Vapor};
use epcsaft_eq::{
    compile::*,
    declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology},
    driver::*,
    layout::Coordinate,
    nlp::PounceBackend,
    nlp_view::EquilibriumNlpView,
    problem::*,
    rows,
};
use epcsaft_props::HelmholtzModel;
use std::sync::Arc;

#[path = "common/gibbs.rs"]
#[allow(dead_code)]
mod gibbs;

fn binary(m: f64, k: f64) -> HelmholtzModel {
    let mut p = gibbs::model(&[0, 0]).parameters().clone();
    p.segment_count = vec![3.0576, m];
    p.sigma_constant = vec![3.7983, 3.8];
    p.dispersion_energy_over_k = vec![236.77, 200.];
    p.k_ij = vec![0., k, k, 0.];
    // The readiness fixture uses 28 g per mole of segments for mass metadata.
    Arc::make_mut(&mut p.fixed).molar_mass_kg_per_mol = vec![0.086177, 0.028 * m];
    HelmholtzModel::new(p, vec![]).unwrap()
}

fn system(md: &HelmholtzModel, t: f64, x: f64, rich: f64, exclude: bool) -> CompiledSystem {
    let mut a = gibbs::inputs(md, vec![1. - x, x]);
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Fixed(5e6);
    let mut left = gibbs::phase(Liquid, Free, if exclude { &[0] } else { &[0, 1] });
    left.composition_guess = if exclude {
        vec![1.]
    } else {
        vec![1. - 1e-8, 1e-8]
    };
    let mut right = gibbs::phase(Liquid, Free, &[0, 1]);
    right.name = "second".into();
    right.composition_guess = vec![1. - rich, rich];
    gibbs::compile(md, DeclaredTopology::new(left, vec![right]).unwrap(), a)
}

fn coordinate_solve(c: &CompiledSystem, beta: f64) -> EquilibriumResult {
    let mut y = cold_start(c).unwrap();
    for (i, v) in [1. - beta, beta].into_iter().enumerate() {
        y[c.layout().column(Coordinate::Amount(i)).unwrap()] = v;
    }
    let r = try_solve_compiled(
        c,
        &StartPoint::coordinates(y),
        &mut PounceBackend,
        &mut DriverLimits::new(&c.inputs().limits),
    )
    .unwrap();
    assert!(r.optimizer_outcome.is_some());
    r
}

fn order(s: &rows::PhasePoint) -> [usize; 2] {
    if s.phases[0].composition[1] <= s.phases[1].composition[1] {
        [0, 1]
    } else {
        [1, 0]
    }
}

fn split(r: &EquilibriumResult) -> [f64; 4] {
    let s = r.state.as_ref().unwrap();
    let [i, f] = order(s).map(|j| &s.phases[j]);
    [i.amount, f.amount, i.composition[0], f.composition[0]]
}

fn max_delta(a: &EquilibriumResult, b: &EquilibriumResult) -> f64 {
    split(a)
        .into_iter()
        .zip(split(b))
        .map(|(x, y)| (x - y).abs())
        .fold(0., f64::max)
}

fn report(label: &str, r: &EquilibriumResult) {
    let s = r.state.as_ref().unwrap();
    let policy = &r.compiled.inputs().policy;
    println!(
        "{label} work={:?}",
        r.attempts
            .iter()
            .map(|a| (a.kind, a.work.iterations))
            .collect::<Vec<_>>()
    );
    println!(
        "{label} minimum_amount/threshold={} norm/row={} reduced_hessian={:?} band={:?}",
        s.phases[0].amount.min(s.phases[1].amount)
            / (s.feed_total * policy.phase_disappearance_amount),
        r.residual_norm / policy.tolerances.row,
        r.reduced_hessian_minimum,
        r.reduced_hessian_band
    );
    println!(
        "{label} success={} norm={} event={:?} failure={:?} point={:?} split={:?} raw_rows={:?} numerical={:?} classified={:?} clamped={:?} records={:?}",
        r.success,
        r.residual_norm,
        r.topology_event,
        r.failure,
        s.point,
        split(r),
        r.raw_residuals,
        r.numerical_residuals,
        r.classified_residuals,
        s.clamped,
        r.clamped_species
    );
}

// Rebuild the original chemical equations without the trace-coordinate rows.
fn unclamped(c: &CompiledSystem, y: &[f64], label: &str) -> (usize, f64, f64) {
    let s = rows::prepare_point(c, y, Default::default()).unwrap();
    let [i, f] = order(&s);
    let j = c
        .layout()
        .column(Coordinate::LogMoleFraction {
            phase: i,
            species: 1,
        })
        .unwrap();
    let mu = |p: usize| rows::chemical_row(c, &s, p, 1, s.phases[p].composition[1]).unwrap();
    let d = mu(i) - mu(f);
    let lean = &s.phases[i];
    let complementarity = lean.amount * lean.composition[1] * d / s.feed_total;
    println!(
        "{label} lean={i} ln_x={} d={d} ln_x_star={} amount*x*d/total={complementarity:e}",
        y[j],
        y[j] - d,
    );
    (j, d, complementarity)
}

#[test]
fn declared_liquid_splits() {
    let mut failures = vec![];
    for m in [100., 1000., 10000.] {
        // Readiness fixture, 60% of the rich seed's segments from polymer.
        let rich = 0.6 / m / (0.6 / m + 0.4 / 3.0576);
        for t in [300., 450.] {
            for k in [0.05, 0.10] {
                let md = binary(m, k);
                for x in [1e-5, 1. / (1. + m)] {
                    if !qualify(&md, m, t, k, x, rich) {
                        failures.push((m, t, k, x))
                    }
                }
            }
        }
    }
    assert!(failures.is_empty(), "{failures:?}");
}

fn qualify(md: &HelmholtzModel, m: f64, t: f64, k: f64, x: f64, rich: f64) -> bool {
    let case = (m, t, k, x);
    let control = case == (100., 450., 0.05, 1e-5);
    println!(
        "R6 {case:?} P=5e6 {}",
        if control {
            "one-phase negative control"
        } else {
            "declared split"
        }
    );
    let c = system(md, t, x, rich, false);
    let tol = c.inputs().policy.tolerances.row;
    let beta = x / rich;
    let r = coordinate_solve(&c, beta);
    report("coordinate", &r);
    let cold = solve_compiled(&c).unwrap();
    report("cold", &cold);
    let delta_from = |other: &EquilibriumResult| {
        let (a, b) = (split(&r), split(other));
        std::array::from_fn::<_, 4, _>(|i| a[i] - b[i])
    };
    let start_delta = delta_from(&cold);
    if !cold.success {
        unclamped(&c, cold.coordinates(), "cold_final");
    }
    println!("start_delta={start_delta:?} row={tol}");
    let raw = &r.raw_point;
    let outcome = r.optimizer_outcome.as_ref().unwrap();
    let bounds = EquilibriumNlpView::new(&c, raw, false)
        .unwrap()
        .physical_bounds();
    let push = r.solver_settings.as_ref().unwrap().bound_push;
    let dual = r.dual.as_ref().unwrap();
    let (j, _, _) = unclamped(&c, raw, "raw");
    let (final_j, d, complementarity) = unclamped(&c, r.coordinates(), "final");
    let slack = raw[j] - bounds[j].0;
    let active = slack <= push * bounds[j].0.abs().max(1.);
    let clamp = !r.clamped_species.is_empty();
    println!(
        "ordinary split bounds={bounds:?} push={push} active={active} clamp={clamp} slack*z_l={} raw={raw:?} dual={dual:?} status={:?} endpoint={:?}",
        slack * dual.z_l[j],
        outcome.status,
        outcome.evidence.endpoint
    );
    let mut ok = r.success != control
        && outcome.evidence.endpoint.is_some()
        && bounds[j].0 == 1e-8_f64.ln()
        && clamp
            == r.state
                .as_ref()
                .unwrap()
                .clamped
                .iter()
                .any(Option::is_some);
    if control {
        ok &= !cold.success
            && matches!(
                cold.topology_event,
                TopologyEvent::PhaseDisappearance(_) | TopologyEvent::Coalescence(..)
            )
            && matches!(r.topology_event, TopologyEvent::PhaseDisappearance(_));
    } else {
        ok &= cold.success && start_delta.iter().all(|v| v.abs() <= tol);
        if case == (100., 300., 0.05, 1e-5) || case == (1000., 450., 0.05, 1. / 1001.) {
            let top =
                DeclaredTopology::new(c.phases()[1].clone(), vec![c.phases()[0].clone()]).unwrap();
            let reversed = solve_compiled(&gibbs::compile(md, top, c.inputs().clone())).unwrap();
            let delta = max_delta(&cold, &reversed);
            println!("reversed_delta={delta:e}");
            ok &= reversed.success && delta <= tol;
        }
    }
    if r.success {
        ok &= active != ((m, t, k) == (100., 450., 0.05))
            && r.residual_norm <= tol
            && if clamp {
                active
                    && d > 0.
                    && complementarity <= tol
                    && r.clamped_species
                        .iter()
                        .all(|q| q.species == 1 && q.violation <= tol)
            } else {
                d.abs() <= tol
            };
        if !control && (active || clamp) {
            let reduced = system(md, t, x, rich, true);
            let seed = cold_start(&reduced).unwrap();
            for (p, w) in [1. - beta, beta].into_iter().enumerate() {
                let amount = seed[reduced.layout().column(Coordinate::Amount(p)).unwrap()];
                let error = (amount - reduced.feed_total() * w).abs();
                println!("excluded_seed_error={error:e}");
                ok &= error <= 4. * f64::EPSILON * (1. + beta / rich);
            }
            let excluded = coordinate_solve(&reduced, beta);
            let excluded_cold = solve_compiled(&reduced).unwrap();
            let gap = max_delta(&excluded, &excluded_cold);
            println!("excluded_cold_delta={gap:e}");
            ok &= excluded_cold.success && gap <= tol;
            report("excluded", &excluded);
            let delta = delta_from(&excluded);
            let met = delta.iter().all(|v| v.abs() <= tol);
            let lean_x = r.coordinates()[final_j].exp();
            println!("excluded_delta={delta:?} row={tol} met={met} lean_x={lean_x:e}");
            ok &= excluded.success && excluded.residual_norm <= tol;
            // A finite polished lean inventory is removed on exclusion.
            // For these four feeds exclusion changes the split beyond
            // the row criterion. Retain the miss and test its sign.
            if matches!((m, t, k), (100., 300., 0.05) | (100., 450., 0.1)) {
                println!(
                    "SUPPORT SENSITIVE {case:?} lean_x/row={} rich_amount_delta/row={}",
                    lean_x / tol,
                    delta[1] / tol
                );
                ok &= !met
                    && !clamp
                    && lean_x > tol
                    && delta[1] < -tol
                    && delta[2] < -tol
                    && (delta[2] + lean_x).abs() <= tol;
            } else {
                ok &= met;
            }
        }
    }
    ok
}
