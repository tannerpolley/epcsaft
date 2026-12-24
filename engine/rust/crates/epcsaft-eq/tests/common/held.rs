//! Five-component subset of held-2014-strategy2/2 at 298.15 K.
//! The ordered parameter entries follow the single packet's native document.
use epcsaft_props::{
    HelmholtzModel,
    surface::{ParameterDocument, build_parameters},
};
pub fn model() -> HelmholtzModel {
    try_model().unwrap()
}
pub fn try_model() -> Option<HelmholtzModel> {
    try_chlorides(3)
}
/// Keep water, the requested prefix of Na, K, Mg, and chloride.
pub fn chlorides(cations: usize) -> HelmholtzModel {
    try_chlorides(cations).unwrap()
}
pub fn try_chlorides(cations: usize) -> Option<HelmholtzModel> {
    assert!((1..=3).contains(&cations));
    let mut d = document()?;
    d.component_ids.drain(1 + cations..4);
    // The only site and sigma-term indices are 0 and 1, and stay unchanged.
    d.entries.retain_mut(|e| {
        for i in &mut e.index {
            if *i == 4 {
                *i = 1 + cations;
            } else if *i > cations {
                return false;
            }
        }
        true
    });
    Some(HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap())
}

// Each fixture can also be included alone by an integration test.
#[allow(clippy::duplicate_mod)]
#[path = "packet.rs"]
mod packet;
fn document() -> Option<ParameterDocument> {
    let mut d = packet::load(
        "held-2014-strategy2/2",
        2,
        [
            "water",
            "sodium-cation",
            "potassium-cation",
            "magnesium-cation",
            "chloride-anion",
        ],
    )?;
    assert_eq!(d.entries.len(), 43);
    for e in &mut d.entries {
        e.identity = format!("{}/{:?}", e.field, e.index);
    }
    Some(d)
}
