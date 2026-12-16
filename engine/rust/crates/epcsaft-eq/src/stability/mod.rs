//! Finite stability searches and neutral tangent-plane minimization.
pub mod grid;
pub mod tpd;

pub use grid::{Coverage, Grid, GridError, Node, Schedule, Vertex};
pub use tpd::{TangentPlane, TpdPoint, TpdSearch};
