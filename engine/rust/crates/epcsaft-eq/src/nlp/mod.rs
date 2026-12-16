//! Solver-independent nonlinear programs in the caller's variable and objective chart.
mod options;
mod outcome;
mod pounce;
mod problem;

pub use options::Options;
pub use outcome::{
    Cause, DriverDefect, Endpoint, Evidence, Iteration, Operation, Rejection, SolveOutcome, Status,
};
pub use pounce::PounceBackend;
pub use problem::{
    Curvature, Dual, IterationObservation, Layout, Mode, NlpBackend, NlpProblem, Purpose, Start,
    Stop, Trial, TrialOutcome,
};
