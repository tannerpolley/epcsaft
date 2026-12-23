//! Borrow request-only point data for the duration of the selected action.
use epcsaft_props::actions::IonDiffusivities;
pub type Point = (String, Vec<Option<f64>>);
pub fn borrow((source_id, values): &Point) -> IonDiffusivities<'_> {
    IonDiffusivities { source_id, values }
}
