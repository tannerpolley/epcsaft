//! Relabel both components, including their amounts and parameter coordinates.
//! Only the scalar contractions are invariant without an output permutation.
use super::{Point, RequestCase, request};

pub(super) fn binary(out: &mut Vec<RequestCase>, op: &str, order: u8) {
    let mut point = Point::new("binary");
    let mut primary = request(&point, op, order);
    if primary.rows.iter().any(eligible) {
        point.name = "reverse";
        point.x.reverse();
        let d = &mut point.record.model.document;
        d.component_ids.reverse();
        for entry in &mut d.entries {
            for i in &mut entry.index {
                *i = 1 - *i;
            }
        }
        let replay = request(&point, op, order);
        for row in primary.rows.iter_mut().filter(|r| eligible(r)) {
            let mut key = row.candidate.key.clone();
            key.case.clone_from(&replay.id);
            row.replays.push(key);
        }
        out.push(replay);
    }
    out.push(primary);
}
fn eligible(row: &crate::compare::Expected) -> bool {
    let k = &row.candidate.key;
    matches!(k.order, 4 | 5) && k.observable.ends_with(".action") && row.candidate.value.is_some()
}
