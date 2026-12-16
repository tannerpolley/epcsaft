use epcsaft_core::{
    Failure, Scalar, WiderFloat as W,
    numerical_policy::{CLOSE_PACKING_FRACTION, COMPOSITION_SUM_TOLERANCE},
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_props::{
    DerivativeOrder::*,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
    *,
};
use std::{
    cell::RefCell,
    panic::{AssertUnwindSafe, catch_unwind},
    sync::{Arc, Barrier},
    thread,
};

fn fluid() -> HelmholtzModel {
    let mut d = ParameterDocument {
        component_ids: vec!["fluid".into()],
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    for (field, magnitude, unit) in [
        ("charge_number", 0., "elementary-charge"),
        ("molar_mass", 18., "gram / mole"),
        ("segment_count", 1.5, "dimensionless"),
        ("sigma_constant", 3.2, "angstrom"),
        ("dispersion_energy_over_k", 180., "kelvin"),
    ] {
        d.entries.push(ParameterEntry {
            field: field.into(),
            magnitude,
            unit: unit.into(),
            index: vec![0],
            identity: field.into(),
        });
    }
    HelmholtzModel::new(
        build_parameters(&d).unwrap(),
        vec![ActiveParameter {
            family: ParameterFamily::SigmaConstant,
            indices: vec![0],
        }],
    )
    .unwrap()
}
#[test]
fn identity_reentry_and_interrupted_scratch() {
    let a = fluid();
    let b = a.with_active_values(&[3.4]).unwrap();
    assert_eq!(a.active_parameter_values(), [3.2]);
    assert_eq!(b.active_parameter_values(), [3.4]);
    assert!(a.with_active_values(&[-1.]).is_err());
    let interrupted = catch_unwind(AssertUnwindSafe(|| {
        let _: Result<(), Failure> = with_workspace(&a, |ws| {
            ws.center.geometry.x.push(3.);
            ws.counters.forward = 23;
            assert!(
                a.clone()
                    .evaluate(300., 0.01, &[1.], Value)
                    .unwrap_err()
                    .to_string()
                    .contains("re-entrant HelmholtzModel evaluation")
            );
            b.evaluate(300., 0.01, &[1.], Value)?;
            panic!("interrupt calculation")
        });
    }));
    assert!(interrupted.is_err());
    assert_eq!(a.counters(), SweepCounters::default());
    assert_eq!(b.counters().forward, 1);
    with_workspace(&a, |ws| {
        assert!(ws.center.geometry.x.is_empty());
        assert_eq!(ws.counters.forward, 0);
        a.evaluate_point(ws, 300., 0.01, &[1.], Value)
    })
    .unwrap();
    assert_eq!(a.counters().forward, 1);
}
#[test]
fn idle_eviction_is_lru_and_never_evicts_an_active_lease() {
    let a = fluid();
    let models = (0..9).map(|_| fluid()).collect::<Vec<_>>();
    with_workspace(&a, |_| {
        for m in &models[..8] {
            with_workspace(m, |w| {
                w.center.geometry.x.push(42.);
                Ok(())
            })?
        }
        with_workspace(&models[0], |_| Ok(()))?;
        with_workspace(&models[8], |_| Ok(()))?;
        with_workspace(&models[0], |w| {
            assert_eq!(w.center.geometry.x, [42.]);
            Ok(())
        })?;
        with_workspace(&models[1], |w| {
            assert!(w.center.geometry.x.is_empty());
            Ok(())
        })?;
        assert!(with_workspace(&a, |_| Ok(())).is_err());
        Ok(())
    })
    .unwrap();
}
#[test]
fn simultaneous_leases_have_no_global_slot_limit() {
    const THREADS: usize = 264;
    let model = fluid();
    let gate = Barrier::new(THREADS);
    thread::scope(|scope| {
        for _ in 0..THREADS {
            scope.spawn(|| {
                with_workspace(&model, |ws| {
                    gate.wait();
                    let point = model.evaluate_point(ws, 320., 0.001, &[1.], Value)?;
                    assert!(point.value < 0.);
                    Ok(())
                })
                .unwrap()
            });
        }
    });
    assert_eq!(model.counters().forward, THREADS);
}
#[test]
fn evaluation_in_tls_destructor() {
    struct Late(HelmholtzModel);
    impl Drop for Late {
        fn drop(&mut self) {
            with_workspace(&self.0, |w| {
                w.counters.forward += 1;
                Ok(())
            })
            .unwrap()
        }
    }
    thread_local! {static LATE:RefCell<Option<Late>>=const{RefCell::new(None)};}
    let model = fluid();
    let clone = model.clone();
    thread::spawn(move || {
        LATE.with(|v| *v.borrow_mut() = Some(Late(clone.clone())));
        with_workspace(&clone, |_| Ok(())).unwrap();
    })
    .join()
    .unwrap();
    assert_eq!(model.counters().forward, 1);
}
#[test]
fn immutable_fifo_snapshots_and_order_coverage() {
    let m = fluid();
    let center = |x: f64| {
        m.reference_center(&[x], || m.evaluate(310., 0.001, &[1.], Value))
            .unwrap()
    };
    let old = center(0.);
    assert!(!Arc::ptr_eq(&old, &center(-0.)));
    for i in 1..15 {
        center(f64::from(i));
    }
    assert!(Arc::ptr_eq(&old, &center(0.)));
    center(15.);
    assert!(!Arc::ptr_eq(&old, &center(0.)));
    assert!(old.value < 0.);
    let reference = |x: f64, k: f64| m.reaction_reference(&[x, k, 1.], 1..2, || Ok(k)).unwrap();
    let oldest = reference(0., 3.);
    assert!(Arc::ptr_eq(&oldest, &reference(0., 1.)));
    assert!(!Arc::ptr_eq(&oldest, &reference(0., 4.)));
    assert!(!Arc::ptr_eq(&oldest, &reference(-0., 3.)));
    for i in 1..254 {
        reference(f64::from(i), 3.);
    }
    assert!(Arc::ptr_eq(&oldest, &reference(0., 2.)));
    reference(254., 3.);
    assert!(!Arc::ptr_eq(&oldest, &reference(0., 3.)));
    assert_eq!(*oldest, 3.);
}
#[test]
fn shared_reference_computation_is_unlocked_and_deduplicated() {
    let m = fluid();
    let barrier = Barrier::new(2);
    let request = || {
        m.reaction_reference(&[1.], 0..0, || {
            barrier.wait();
            Ok(17)
        })
        .unwrap()
    };
    thread::scope(|scope| {
        let other = scope.spawn(request);
        assert!(Arc::ptr_eq(&request(), &other.join().unwrap()));
    });
}
fn close(a: f64, b: f64) {
    assert!(
        (a - b).abs() <= COMPOSITION_SUM_TOLERANCE.value * a.abs().max(b.abs()).max(1.),
        "{a} != {b}"
    );
}
#[test]
fn extensive_chart_derivatives_and_deferred_completion() {
    let model = fluid();
    let (t, v, n) = (325., 0.00075, 1.3);
    let full = model.evaluate(t, v, &[n], Hessian).unwrap();
    // One center and ten labelled pairs. Each pair also carries its
    // first derivatives, including the active sigma column.
    assert_eq!(model.counters().forward, 11);
    let first = model.evaluate(t, v, &[n], Gradient).unwrap();
    assert_eq!(full.gradient, first.gradient);
    assert_eq!(full.gradient.len(), 4);
    assert_eq!(full.hessian.len(), 16);
    // With only one molecular size, the residual depends on sigma through
    // n*sigma^3/V. This also checks mixed theta columns independently.
    let sigma = model.active_parameter_values()[0];
    close(sigma * full.gradient[3], -3. * v * full.gradient[1]);
    close(
        sigma * full.hessian[7],
        -3. * (full.gradient[1] + v * full.hessian[5]),
    );
    close(
        sigma * full.hessian[15] + full.gradient[3],
        -3. * v * full.hessian[7],
    );
    close(full.value, v * full.gradient[1] + n * full.gradient[2]);
    for i in 0..4 {
        close(
            v * full.hessian[4 * i + 1] + n * full.hessian[4 * i + 2],
            if i == 0 || i == 3 {
                full.gradient[i]
            } else {
                0.
            },
        );
        for j in 0..4 {
            assert_eq!(full.hessian[4 * i + j], full.hessian[4 * j + i]);
        }
    }
    let iso = model.isothermal(t, v, &[n]).unwrap();
    let pure = model.pure_isothermal(t, v, n).unwrap();
    for i in 1..=2 {
        close(iso.gradient[i], full.gradient[i]);
        close(pure.derivative.gradient[i], full.gradient[i]);
        for j in 1..=2 {
            close(iso.hessian[4 * i + j], full.hessian[4 * i + j]);
            close(pure.derivative.hessian[4 * i + j], full.hessian[4 * i + j]);
        }
    }
    close(pure.pressure, R * t * (n / v - full.gradient[1]));
    close(
        pure.pressure_density_derivative,
        R * t * (1. + v * v * full.hessian[5] / n),
    );
    let mut phase = model.evaluate(t, v, &[n], IsothermalPhaseGradient).unwrap();
    assert!(phase.hessian.is_empty());
    assert!(fluid().complete_phase_hessian(&mut phase).is_err());
    model.complete_phase_hessian(&mut phase).unwrap();
    assert_eq!(phase.hessian, iso.hessian);
    assert!(model.complete_phase_hessian(&mut phase).is_err());
    let wide = model
        .pure_isothermal(W::from_f64(t), W::from_f64(v), W::from_f64(n))
        .unwrap();
    close(wide.pressure.checked_f64().unwrap(), pure.pressure);
    let coefficient = model.packing_fraction_coefficient(t, &[1.]).unwrap();
    close(
        coefficient * model.molar_density_upper_bound(t, &[1.]).unwrap(),
        CLOSE_PACKING_FRACTION.value,
    );
}
#[test]
fn labelled_contractions_obey_extensivity_at_every_order() {
    let m = fluid();
    let (t, v, n) = (317., 0.001, 1.2);
    let scale = [0., v, n, 0.];
    let dv = [0., v, 0., 0.];
    let energy = m.evaluate(t, v, &[n], Hessian).unwrap();
    close(
        m.residual_contraction(t, v, &[n], &[&scale]).unwrap(),
        energy.value,
    );
    let mut path = vec![&dv[..]];
    for order in 2..=5 {
        let lower = m.residual_contraction(t, v, &[n], &path).unwrap();
        path.push(&scale);
        close(
            m.residual_contraction(t, v, &[n], &path).unwrap(),
            f64::from(2 - order) * lower,
        );
        *path.last_mut().unwrap() = &dv;
    }
    assert_eq!(m.counters().maximum_energy_order, 5);
}
