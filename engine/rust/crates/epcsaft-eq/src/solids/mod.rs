//! Pure stoichiometric solids and their saturation boundaries.
//! Solid ordinals always follow declaration order, including zero pins.
//! Affinity and SI here use natural logarithms. Divide by ln(10) for decades.
mod active;
mod admission;
mod fusion;
mod rows;
mod ties;

pub use active::*;
pub use admission::*;
pub use fusion::*;
pub use rows::*;
pub use ties::TieGroup;

use crate::{inventory::InventoryError, math::MathError, sensitivity::SensitivityError};

#[derive(Debug)]
pub enum SolidError {
    Invalid(&'static str),
    Math(MathError),
    Inventory(InventoryError),
    Sensitivity(SensitivityError),
    Boundary(crate::boundary_event::BoundaryError),
    RepeatedSupport,
    RoundLimit,
    UnresolvedAffinity(usize),
    UnresolvedAddition { gain: f64, error: f64 },
    MissingFluidChange,
    UnresolvedDecrease(GibbsChange),
    ViolatedRow(usize),
}

impl From<MathError> for SolidError {
    fn from(e: MathError) -> Self {
        Self::Math(e)
    }
}
impl From<InventoryError> for SolidError {
    fn from(e: InventoryError) -> Self {
        Self::Inventory(e)
    }
}
impl From<SensitivityError> for SolidError {
    fn from(e: SensitivityError) -> Self {
        Self::Sensitivity(e)
    }
}

type Result<T> = std::result::Result<T, SolidError>;
