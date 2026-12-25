//! Registered margin callbacks use the raw, charge-projected pressure chart.
mod common;
use common::Call;
use epcsaft_props::surface::asl_record::{PhaseMarginAslRecord, PropertyAslRecord};
const EXACT: usize = 43;
const FIRST: usize = 44;

fn brine() -> PhaseMarginAslRecord {
    PhaseMarginAslRecord {
        model: PropertyAslRecord::decode(include_str!(
            "../../../../tests/fixtures/asl/property.v5.txt"
        ))
        .unwrap()
        .model,
        parent: 0,
        trial: 1,
        support: vec![0],
        composition: vec![1.],
    }
}

#[test]
fn projected_curvature_and_first_order_mask() {
    let mut call = Call::new(
        brine().encode().unwrap(),
        vec![298.15, 3000., 1.92, 0.04, 0.04],
        0,
    );
    let tau = call.call(EXACT, 0, 2).unwrap();
    let (g, h) = (call.g.clone(), call.h.clone());
    assert_eq!(call.call(FIRST, 0, 2).unwrap(), tau);
    assert_eq!(call.g, g);
    assert!(call.h.iter().all(|v| v.is_nan()));
    // Euler's identity differentiated in each weight: H_ww w = -g_w.
    for (i, &gi) in g.iter().enumerate().skip(2) {
        let mut sum = gi;
        let mut scale = gi.abs();
        for (j, w) in call.q.iter().enumerate().skip(2) {
            let k = i.max(j);
            let v = w * h[k * (k + 1) / 2 + i.min(j)];
            sum += v;
            scale += v.abs();
        }
        assert!(sum.abs() <= 1e-10 * scale);
    }
    call.fixed[1] = 1;
    assert_eq!(call.call(FIRST, 0, 2).unwrap(), tau);
    assert_eq!(call.h[1], 9.);
    assert!(call.h[0].is_nan());
    for w in &mut call.q[2..] {
        *w *= 7.;
    }
    assert!((call.call(EXACT, 0, 2).unwrap() - tau).abs() <= 1e-12);
}

#[test]
fn support_precedence_and_asl_prefixes() {
    for (support, reason) in [
        (
            vec![1],
            "charged_trial_support:2:trial: trial support contains ions",
        ),
        (
            vec![1, 1],
            "invalid_support:2:trial: invalid support or amount at component 1",
        ),
        (
            vec![99],
            "invalid_support:2:trial: invalid support or amount at component 99",
        ),
    ] {
        let record = PhaseMarginAslRecord {
            composition: vec![1.; support.len()],
            support,
            ..brine()
        };
        let mut call = Call::new(record.encode().unwrap(), vec![-1., 0., 0., 0., 0.], 0);
        for (order, prefix) in ["", "'", "\""].iter().enumerate() {
            assert_eq!(
                call.call(EXACT, 2, order).unwrap_err(),
                format!("{prefix}epcsaft_phase_margin:{reason}")
            );
        }
    }
}
