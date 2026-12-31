//! Negative controls for monitored tangent-plane trials.
use super::*;
use crate::{
    compile::{CompiledModel, compile_declared},
    continuation::{path_start, release_intensive},
    declared::DeclaredInputs,
    driver::solve_compiled,
    nlp::{self, PounceBackend},
};
use AmountKind::Free;
use PhaseKind::{Liquid, Vapor};
#[allow(dead_code)]
mod gibbs {
    include!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/common/gibbs.rs"
    ));
}

#[allow(dead_code)]
mod diagrams {
    use crate as epcsaft_eq;
    include!("../../tests/common/diagrams.rs");
}

#[test]
fn a1_ideal_gas_seed_returns_to_the_ethanol_rich_liquid() {
    // Freeze the two-liquid plane and vapor start together. Re-solving the
    // parent changes the last bits of the shift on this nearly flat section.
    let model = diagrams::gross(&[0, 1]);
    let plane = TangentPlane {
        model: &model,
        temperature: 343.15,
        pressure: 85843821.4086897,
        kind: Vapor,
        d: vec![-4.291431954174698, -2.9298671900662168],
    };
    let trial = plane.minimize_shifted(
        &[0.796013895189272, 0.20398610481072801],
        20347.876955314598,
        Some(&DriverLimits::default()),
    );
    assert!(trial.converged());
    let q = trial.point.unwrap();
    let dx = (q.x[0] - 0.18198550304262956).abs();
    let drho = (q.density / 38108.42126499129).ln().abs();
    assert!(dx.max(drho) < policy::PHASE_COINCIDENCE_DISTANCE.value);
    assert!(q.residual() < policy::EQUILIBRIUM_POLISH_CORRECTION.value);
}

fn released(c: CompiledSystem) -> EquilibriumResult {
    let r = solve_compiled(&c).unwrap();
    assert!(r.success, "{:?}", r.failure);
    let path = release_intensive(&c, Coordinate::Temperature).unwrap();
    let start = path_start(&path, &c, r.coordinates()).unwrap();
    let r = try_solve_compiled(
        &path,
        &start,
        &mut PounceBackend,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(r.success, "{:?}", r.failure);
    r
}

fn vapor(reacting: bool) -> EquilibriumResult {
    let m = gibbs::model(&[0, 0]);
    let mut a = gibbs::inputs(&m, vec![2., 2.]);
    a.specification.temperature = Intensive::Fixed(200.);
    a.specification.pressure = Intensive::Fixed(4e5);
    if reacting {
        a.reactions.push(gibbs::reaction(&[-1., 1.], 1.));
    }
    let top = DeclaredTopology::new(gibbs::phase(Vapor, Free, &[0, 1]), vec![]).unwrap();
    released(gibbs::compile(&m, top, a))
}

struct Count(usize);
impl NlpBackend for Count {
    fn solve(
        &mut self,
        p: std::rc::Rc<std::cell::RefCell<dyn nlp::NlpProblem>>,
        s: &nlp::Start,
        o: &nlp::Options,
    ) -> std::result::Result<nlp::SolveOutcome, nlp::DriverDefect> {
        self.0 += 1;
        let mut out = PounceBackend.solve(p, s, o)?;
        if o.max_iter == 1 {
            // A successful polish can rescue a bare iteration cap. Model a
            // capped attempt with no endpoint available for that correction.
            out.status = nlp::Status::MaximumIterationsExceeded;
            out.evidence.endpoint = None;
        }
        Ok(out)
    }
}

fn search<'a, 'b>(
    parent: &'a Parent<'b>,
    backend: &'a mut dyn NlpBackend,
    work: &'a mut DriverLimits,
) -> Search<'a, 'b> {
    static FULL: StabilityOptions = StabilityOptions {
        mode: StabilitySearchMode::Full,
        trials: None,
        declaration_budget: None,
        trial_budget: None,
        standard_uncertainty_over_rt: vec![],
        grid: None,
    };
    Search {
        parent,
        backend,
        work,
        explicit_search: true,
        options: &FULL,
        optimizers: TrialSolves::default(),
    }
}

#[test]
fn stationary_saddle_fails_both_curvature_checks() {
    // Equal components with unlike repulsion have a stationary maximum in
    // composition at x=1/2. Freeze the plane there, away from the donor.
    let mut p = gibbs::model(&[0, 0]).parameters().clone();
    p.segment_count[1] = p.segment_count[0];
    p.sigma_constant[1] = p.sigma_constant[0];
    p.dispersion_energy_over_k[1] = p.dispersion_energy_over_k[0];
    p.k_ij[1] = 0.5;
    p.k_ij[2] = 0.5;
    let m = HelmholtzModel::new(p, vec![]).unwrap();
    let mut input = gibbs::inputs(&m, vec![0.99, 0.01]);
    input.specification.temperature = Intensive::Fixed(135.);
    let z = released(gibbs::compile(&m, gibbs::one(2), input));
    let mut report = StabilityReport::default();
    let mut a = Parent::new(&z.compiled, &z, &mut report).unwrap();
    let x = [0.5, 0.5];
    let rho = root(&m, 135., 5e6, &x, Liquid).unwrap().molar_density;
    let (_, mu) = energy(&m, 135., 5e6, &x, 1. / rho, &[0.; 2]).unwrap();
    a.shift = mu.iter().map(|g| -g).collect();
    let plane = TangentPlane {
        model: &m,
        temperature: 135.,
        pressure: 5e6,
        kind: Liquid,
        d: a.shift.clone(),
    };
    let s = plane.minimize_shifted(&x, rho, Some(&DriverLimits::default()));
    assert_eq!(s.iterations, 0);
    assert_eq!(
        s.first_factor_error,
        Some(crate::math::MathError::NotPositiveDefinite)
    );
    assert!(!s.converged());
    let mut t = blank(
        gibbs::phase(Liquid, Free, &[0, 1]),
        "positive-neutral-base".into(),
    );
    let mut w = DriverLimits::default();
    let point = TrialPoint {
        composition: x.to_vec(),
        packing: m.packing_fraction_coefficient(135., &x).unwrap() * rho,
        dual: Some(0.),
        sole_start: None,
        path_fallback: true,
    };
    let err = search(&a, &mut PounceBackend, &mut w)
        .admit(&report, &mut t, point, false)
        .unwrap_err();
    assert!(
        format!("{err:?}").contains("NotPositiveDefinite"),
        "{err:?}"
    );
    assert_eq!((w.consumed.evaluations, w.consumed.hessian_calls), (2, 1));
}

#[test]
fn fallback_recloses_on_present_vapor_and_refuses_displaced_or_unmatched_roots() {
    let z = vapor(false);
    let mut r = StabilityReport::default();
    let a = Parent::new(&z.compiled, &z, &mut r).unwrap();
    let f = &a.at.phases[0];
    let liquid = root(
        a.model,
        a.at.temperature,
        a.at.pressure,
        &f.composition,
        Liquid,
    )
    .unwrap();
    assert!(liquid.molar_density * f.volume > 2.);
    let admit = |x: Vec<f64>, v: f64| {
        let mut t = blank(
            gibbs::phase(Liquid, Free, &[0, 1]),
            "positive-neutral-base".into(),
        );
        let packing = a
            .model
            .packing_fraction_coefficient(a.at.temperature, &x)
            .unwrap()
            / v;
        t.optimizer = Some(nlp::SolveOutcome {
            status: nlp::Status::SolveSucceeded,
            stop: None,
            evidence: Default::default(),
        });
        t.quantities.insert("optimizer_success".into(), 1.);
        let point = TrialPoint {
            composition: x,
            packing,
            dual: Some(0.),
            sole_start: None,
            path_fallback: true,
        };
        let result = search(&a, &mut PounceBackend, &mut DriverLimits::default())
            .admit(&r, &mut t, point, false);
        (result, t)
    };
    let (ok, t) = admit(f.composition.clone(), f.volume);
    ok.unwrap();
    assert_eq!(t.disposition, TrialDisposition::ReturnedToParent);
    assert_eq!(t.quantities["density_side"], -1.);
    let (err, _) = admit(f.composition.clone(), f.volume * (1. + 1e-8));
    assert!(format!("{:?}", err.unwrap_err()).contains("displacement"));
    let x = vec![0.49, 0.51];
    let sibling = root(a.model, a.at.temperature, a.at.pressure, &x, Vapor).unwrap();
    let (err, t) = admit(x, sibling.molar_density.recip());
    assert!(format!("{:?}", err.unwrap_err()).contains("displacement"));
    assert!(t.quantities["cold_root_log_displacement"] > policy::DENSITY_ANCHOR_LOG_WINDOW.value);
}

#[test]
fn failed_path_search_never_retains_a_negative_iterate_or_restarts_a_lineage() {
    let z = vapor(false);
    let mut r = StabilityReport::default();
    let mut a = Parent::new(&z.compiled, &z, &mut r).unwrap();
    // A large common plane offset leaves a negative, nonstationary seed.
    // Its substitution overflows, forcing the generated-seed driver route.
    a.shift.iter_mut().for_each(|d| *d -= 709.);
    let f = &a.at.phases[0];
    let plane = TangentPlane {
        model: a.model,
        temperature: a.at.temperature,
        pressure: a.at.pressure,
        kind: Vapor,
        d: a.shift.clone(),
    };
    let s = plane.minimize_shifted(&[0.99, 0.01], 1. / f.volume, Some(&DriverLimits::default()));
    assert!(!s.converged() && s.point.is_some_and(|p| p.tpd < 0. && p.residual() > 1.));
    let run = |name: &str, work: &mut DriverLimits, backend: &mut Count| {
        let t = search(&a, backend, work)
            .visit(
                &r,
                gibbs::phase(Vapor, Free, &[0, 1]),
                name.into(),
                Ok(vec![0.99, 0.01]),
                false,
            )
            .unwrap();
        let mut report = StabilityReport {
            completed: true,
            ..Default::default()
        };
        report.record_trial(t, StabilitySearchMode::Full);
        report
    };
    let mut backend = Count(0);
    let t = &run("path-minimum", &mut DriverLimits::default(), &mut backend).trials[0];
    assert!(t.message.contains("unresolved minimizing trial") && !retained(t));
    assert_eq!(backend.0, 0);
    for cap in [2, 3] {
        let mut work = DriverLimits::default();
        work.remaining.evaluations = cap;
        let q = run("positive-neutral-base", &mut work, &mut backend);
        assert!(
            !q.completed && q.trials[0].evidence == "budget_exhausted",
            "{:?}",
            q.trials
        );
        assert_eq!(work.remaining.evaluations, 0);
        if cap == 2 {
            assert_eq!(backend.0, 0);
        }
    }
    let mut full = DriverLimits::default();
    let recovered = run("positive-neutral-base", &mut full, &mut backend);
    let trial = &recovered.trials[0];
    assert_eq!(
        trial.disposition,
        TrialDisposition::ReturnedToParent,
        "{trial:?}"
    );
    assert!(trial.optimizer.is_some() && trial.quantities["cold_stationarity_residual"] <= 1e-10);
    // Exhaust the shared ledger on the final driver evaluation, then on
    // the independent cold point. Neither may publish this same endpoint.
    for remaining in [2, 1] {
        let mut work = DriverLimits::default();
        work.remaining.evaluations = full.budget_spent().evaluations - remaining;
        let q = run("positive-neutral-base", &mut work, &mut backend);
        assert!(
            !q.completed && q.trials[0].evidence == "budget_exhausted",
            "{:?}",
            q.trials
        );
    }
    let mut work = DriverLimits::default();
    work.attempt_iterations = Some(1);
    let q = run("positive-neutral-base", &mut work, &mut backend);
    let t = &q.trials[0];
    assert!(q.completed && !work.exhausted() && backend.0 > 0);
    assert!(!retained(t) && !t.quantities.contains_key("retained_tpd_over_rt"));
    assert!(
        t.message.contains("Michelsen")
            && t.message.contains("unresolved minimizing trial")
            && t.message.contains("Budget"),
        "{}",
        t.message
    );
}

#[test]
fn reacting_binary_generated_and_tracked_trials_keep_the_driver_window() {
    let z = vapor(true);
    let mut r = StabilityReport::default();
    let a = Parent::new(&z.compiled, &z, &mut r).unwrap();
    let f = &a.at.phases[0];
    for name in ["positive-neutral-base", "path-minimum"] {
        let mut w = DriverLimits::default();
        let mut backend = PounceBackend;
        let mut search = search(&a, &mut backend, &mut w);
        let mut t = blank(gibbs::phase(Vapor, Free, &[0, 1]), name.into());
        let mut path_fallback = false;
        let (x, eta, dual, _) = search
            .optimize(
                &mut t,
                0,
                &f.composition,
                f.eta,
                &mut None,
                &mut path_fallback,
            )
            .unwrap();
        assert!(
            !path_fallback
                && t.optimizer.is_some()
                && !t.quantities.contains_key("tangent_plane_iterations")
        );
        // Inject a driver displacement between row and anchor tolerances.
        let point = TrialPoint {
            composition: x,
            packing: eta * (1. + 1e-7),
            dual: Some(dual),
            sole_start: None,
            path_fallback,
        };
        search.admit(&r, &mut t, point, false).unwrap();
        let shift = (t.quantities["volume_m3_per_mol"] / f.volume).ln().abs();
        assert!(
            shift > policy::EQUILIBRIUM_ROW_RESIDUAL.value
                && shift < policy::DENSITY_ANCHOR_LOG_WINDOW.value
        );
    }
}

#[test]
fn optional_polish_reserves_the_curvature_check() {
    let z = vapor(false);
    let mut report = StabilityReport::default();
    let a = Parent::new(&z.compiled, &z, &mut report).unwrap();
    let f = &a.at.phases[0];
    let plane = TangentPlane {
        model: a.model,
        temperature: a.at.temperature,
        pressure: a.at.pressure,
        kind: Vapor,
        d: a.shift.clone(),
    };
    // A common amount scaling adds ln(scale) to every stationary row
    // without changing the composition or the pressure root.
    let scale = 1. + 0.5 * policy::EQUILIBRIUM_ROW_RESIDUAL.value;
    let seed: Vec<_> = f.composition.iter().map(|x| scale * x).collect();
    let run = |evaluations, hessians, iterations| {
        let mut limits = DriverLimits::default();
        limits.remaining.evaluations = evaluations;
        limits.remaining.hessian_calls = hessians;
        limits.remaining.iterations = iterations;
        plane.minimize_shifted(&seed, f.volume.recip(), Some(&limits))
    };
    let polished = run(4, 2, 1);
    assert!(polished.converged());
    assert_eq!((polished.iterations, polished.accepted_newton), (1, 1));
    assert_eq!((polished.evaluations, polished.hessian_calls), (4, 2));
    for (e, h, i) in [(3, 2, 1), (4, 1, 1), (4, 2, 0)] {
        let kept = run(e, h, i);
        assert!(kept.converged());
        assert_eq!(
            (kept.evaluations, kept.hessian_calls, kept.iterations),
            (2, 1, 0)
        );
        assert!(kept.point.unwrap().residual() > polished.point.as_ref().unwrap().residual());
    }
}

#[test]
fn path_budget_stops_before_cold_evaluation_or_curvature() {
    let z = vapor(false);
    let mut r = StabilityReport::default();
    let a = Parent::new(&z.compiled, &z, &mut r).unwrap();
    let f = &a.at.phases[0];
    for (evals, hessians, expired, used) in [(1, 1, false, 1), (2, 0, false, 0), (2, 1, true, 0)] {
        let mut work = DriverLimits::default();
        work.remaining.evaluations = evals;
        work.remaining.hessian_calls = hessians;
        work.deadline = expired.then(std::time::Instant::now);
        let mut t = blank(
            gibbs::phase(Vapor, Free, &[0, 1]),
            "positive-neutral-base".into(),
        );
        let result = search(&a, &mut PounceBackend, &mut work).fallback_root(
            &mut t,
            &f.composition,
            f.volume,
            Vapor,
        );
        assert!(matches!(result, Err(DeclaredError::Budget(None))));
        assert_eq!(
            (work.consumed.evaluations, work.consumed.hessian_calls),
            (used, 0)
        );
    }
}

#[test]
fn reduction_budget_refuses_the_generated_trial_without_a_driver() {
    // The rounded C2 point has repeated rejected full steps on the equal seed.
    let mut p = gibbs::model(&[0, 0]).parameters().clone();
    p.segment_count = vec![2.0729, 5.6877];
    p.sigma_constant = vec![2.7852, 3.9143];
    p.dispersion_energy_over_k = vec![169.21, 249.78];
    let m = HelmholtzModel::new(p, vec![]).unwrap();
    let mut a = gibbs::inputs(&m, vec![0.99569, 1. - 0.99569]);
    a.specification.temperature = Intensive::Fixed(312.651);
    a.specification.pressure = Intensive::Fixed(8399000.);
    let z = released(gibbs::compile(&m, gibbs::one(2), a));
    let mut backend = Count(0);
    let mut limits = DriverLimits::default();
    limits.remaining.evaluations = 20;
    let scan = stability_test(
        &mut backend,
        &z.compiled,
        &z,
        &StabilityOptions::default(),
        &mut limits,
    )
    .unwrap();
    let t = &scan.trials[0];
    assert!(t.quantities["tangent_plane_step_reductions"] > 0.);
    assert!(!scan.completed && t.evidence == "budget_exhausted");
    assert_eq!((limits.consumed.evaluations, backend.0), (20, 0));
}

// Freeze the plane at a stationary present liquid without re-solving the parent.
fn a1_plane(m: &HelmholtzModel, p: f64, x: f64) -> (TangentPlane<'_>, f64) {
    let y = [x, 1. - x];
    let rho = root(m, 343.15, p, &y, Liquid).unwrap().molar_density;
    let (_, mu) = energy(m, 343.15, p, &y, 1. / rho, &[0.; 2]).unwrap();
    let d = mu.iter().map(|g| -g).collect();
    (
        TangentPlane {
            model: m,
            temperature: 343.15,
            pressure: p,
            kind: Liquid,
            d,
        },
        rho,
    )
}

#[test]
fn near_critical_polish_reaches_the_present_liquid() {
    let m = diagrams::gross(&[0, 1]);
    let results = [
        (
            387,
            85843877.19982769,
            0.1812510520651395,
            0.18124352155274692,
            38147.81384079938,
            1,
        ),
        (
            374,
            85846125.00565702,
            0.1817713663959164,
            0.18180000815713515,
            38118.292708552864,
            2,
        ),
    ]
    .map(|(id, p, x, x0, density, required)| {
        let (plane, rho) = a1_plane(&m, p, x);
        let s = plane.minimize_shifted(&[x0, 1. - x0], density, Some(&DriverLimits::default()));
        assert!(s.converged(), "Auxiliary({id})");
        let q = s.point.unwrap();
        let dx = (q.x[0] - x).abs();
        let drho = (q.density / rho).ln().abs();
        let message = format!(
            "Auxiliary({id}) dx={dx:e} drho={drho:e} residual={:e} accepted_newton={}",
            q.residual(),
            s.accepted_newton
        );
        (dx, drho, s.accepted_newton, required, message)
    });
    for (dx, drho, accepted, required, message) in results {
        assert!(dx <= policy::PHASE_COINCIDENCE_DISTANCE.value, "{message}");
        assert!(
            drho <= policy::PHASE_COINCIDENCE_DISTANCE.value,
            "{message}"
        );
        assert!(accepted >= required, "{message}");
    }
}

#[test]
fn near_critical_polish_keeps_a_distinct_liquid() {
    let m = diagrams::gross(&[0, 1]);
    let x = 0.1812510520651395;
    let (plane, _) = a1_plane(&m, 85843877.19982769, x);
    let x0 = 0.18197957475059678;
    let s = plane.minimize_shifted(
        &[x0, 1. - x0],
        38108.73643528247,
        Some(&DriverLimits::default()),
    );
    assert!(s.converged());
    let q = s.point.unwrap();
    assert!((q.x[0] - x).abs() > 1e-4);
    assert!((q.x[0] - x0).abs() < 1e-5);
}

#[test]
fn near_critical_polish_refuses_degenerate_contraction() {
    let m = diagrams::gross(&[0, 1]);
    let xc = 0.18161511117614498;
    let pc = 85846777.47533128;
    let (plane, _) = a1_plane(&m, pc, xc);
    for x0 in [xc - 1e-4, xc + 1e-4] {
        let seed = [x0, 1. - x0];
        let density = root(&m, 343.15, pc, &seed, Liquid).unwrap().molar_density;
        let s = plane.minimize_shifted(&seed, density, Some(&DriverLimits::default()));
        assert!(s.converged());
        let q = s.point.unwrap();
        assert_eq!(s.accepted_newton, 0);
        assert_eq!(q.x[0], x0 / seed.iter().sum::<f64>());
    }
}

#[test]
fn interrupted_polish_returns_the_verified_start() {
    let m = diagrams::gross(&[0, 1]);
    let (plane, _) = a1_plane(&m, 85846125.00565702, 0.1817713663959164);
    let x0 = 0.18180000815713515;
    let seed = [x0, 1. - x0];
    let mut limits = DriverLimits::default();
    limits.remaining.evaluations = 4;
    let s = plane.minimize_shifted(&seed, 38118.292708552864, Some(&limits));
    assert!(s.converged());
    assert_eq!(s.evaluations, 4);
    assert_eq!(s.accepted_newton, 1);
    let q = s.point.unwrap();
    assert!(q.residual() <= policy::EQUILIBRIUM_ROW_RESIDUAL.value);
    assert_eq!(q.x[0], x0 / seed.iter().sum::<f64>());
}
