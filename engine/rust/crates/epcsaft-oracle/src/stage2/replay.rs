//! Relabel both components, including their amounts and parameter coordinates.
//! Only the scalar contractions are invariant without an output permutation.
use super::{Point, RequestCase, request};
use epcsaft_core::{Scalar, WiderFloat as W, physical_constants::GAS_CONSTANT_J_PER_MOL_K};
use epcsaft_props::{HelmholtzModel, density::DensityRequest};

pub(super) fn binary(out: &mut Vec<RequestCase>, op: &str, order: u8) {
    let mut point = Point::new("binary");
    let mut primary = request(&point, op, order);
    if primary.rows.iter().any(eligible) {
        if op == "pressure_derivatives" {
            attach_wide(out, &point, &mut primary);
        }
        point.name = "reverse";
        point.x.reverse();
        let d = &mut point.record.model.document;
        d.component_ids.reverse();
        for entry in &mut d.entries {
            for i in &mut entry.index {
                *i = 1 - *i;
            }
        }
        let mut replay = request(&point, op, order);
        if op == "pressure_derivatives" {
            attach_wide(out, &point, &mut replay);
        }
        for (a, b) in primary.rows.iter_mut().zip(&mut replay.rows) {
            if eligible(a) && eligible(b) {
                a.replays.push(b.candidate.key.clone());
                b.replays.push(a.candidate.key.clone());
            }
        }
        out.push(replay);
    }
    out.push(primary);
}

fn attach_wide(out: &mut Vec<RequestCase>, point: &Point, case: &mut RequestCase) {
    let wide = request(point, "pressure_cv_wide", 0);
    for row in &wide.rows {
        let key = &row.candidate.key;
        let original = case
            .rows
            .iter_mut()
            .find(|r| r.candidate.key.observable == key.observable)
            .unwrap();
        assert!(eligible(original));
        original.replays.push(key.clone());
    }
    out.push(wide);
}

fn eligible(row: &crate::compare::Expected) -> bool {
    let k = &row.candidate.key;
    matches!(k.order, 4 | 5) && k.observable.ends_with(".action") && row.candidate.value.is_some()
}

// At fixed T, d²Cv/dP² = (Cv_VV - Cv_V P_VV/P_V)/P_V².
// Use independent labelled energy contractions on the same pressure branch.
pub(super) fn wide_cv_pp(m: &HelmholtzModel, q: &Point, dp: f64) -> f64 {
    let root = m
        .density_root(
            q.t,
            q.p,
            &q.x,
            DensityRequest {
                branch: q.branch,
                ..Default::default()
            },
        )
        .unwrap();
    let t = W::from_f64(q.t);
    let v = W::ONE / W::from_f64(root.molar_density);
    let x = q.x.iter().copied().map(W::from_f64).collect::<Vec<_>>();
    let mut dt = vec![W::ZERO; x.len() + 2];
    let mut dv = dt.clone();
    dt[0] = W::ONE;
    dv[1] = W::ONE;
    let f = |directions: &[&[W]]| m.residual_contraction(t, v, &x, directions).unwrap();
    let r = W::from_f64(GAS_CONSTANT_J_PER_MOL_K);
    let two = W::from_f64(2.);
    let pv = -r * t * (W::ONE / (v * v) + f(&[&dv, &dv]));
    let pvv = r * t * (two / (v * v * v) - f(&[&dv, &dv, &dv]));
    let cv_v = -r * (two * t * f(&[&dt, &dv]) + t * t * f(&[&dt, &dt, &dv]));
    let cv_vv = -r * (two * t * f(&[&dt, &dv, &dv]) + t * t * f(&[&dt, &dt, &dv, &dv]));
    let vp = W::from_f64(dp) / pv;
    ((cv_vv - cv_v * pvv / pv) * vp * vp).checked_f64().unwrap()
}
