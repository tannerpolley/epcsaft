use super::{Dual, Mode, Stop};
use pounce_rs::ApplicationReturnStatus as Code;

#[derive(Debug, Clone, PartialEq)]
pub enum Cause {
    InvalidInput(String),
    UnsupportedCurvature,
    MissingIterate(Mode),
    MissingSlack(usize),
    Callback(String),
    Panic(String),
    Initialization(String),
    Fatal(i32),
}
#[derive(Debug, Clone, PartialEq)]
pub struct DriverDefect {
    pub cause: Cause,
    pub evidence: Box<Evidence>,
}
#[derive(Debug, Clone, PartialEq)]
pub struct Endpoint {
    pub x: Vec<f64>,
    pub g: Vec<f64>,
    pub f: f64,
    pub dual: Dual,
}
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Evidence {
    pub endpoint: Option<Endpoint>,
    pub solver_return: Option<String>,
    pub application: Option<i32>,
    pub evals: [usize; 5],
    pub iterations: Vec<Iteration>,
    pub rejected: Vec<Rejection>,
}
#[derive(Debug, Clone, PartialEq)]
pub struct SolveOutcome {
    pub status: Status,
    pub stop: Option<Stop>,
    pub evidence: Evidence,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Iteration {
    pub mode: Mode,
    pub iter: i32,
    pub obj_value: f64,
    pub inf_pr: f64,
    pub inf_du: f64,
    pub mu: f64,
    pub d_norm: f64,
    pub regularization_size: f64,
    pub alpha_du: f64,
    pub alpha_pr: f64,
    pub ls_trials: i32,
}

/// Numeric callback order in Evidence::evals.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Operation {
    F,
    GradF,
    G,
    JacG,
    H,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Rejection {
    pub operation: Operation,
    pub x: Vec<f64>,
    pub iter: Option<i32>,
    pub mode: Option<Mode>,
    pub reason: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Status {
    SolveSucceeded,
    SolvedToAcceptableLevel,
    InfeasibleProblemDetected,
    SearchDirectionBecomesTooSmall,
    DivergingIterates,
    UserRequestedStop,
    FeasiblePointFound,
    MaximumIterationsExceeded,
    RestorationFailed,
    ErrorInStepComputation,
    MaximumCpuTimeExceeded,
    MaximumWallTimeExceeded,
    NotEnoughDegreesOfFreedom,
    InvalidNumberDetected,
}
#[cfg_attr(not(test), allow(dead_code))]
pub(super) fn application_status(code: Code) -> Result<Status, Cause> {
    Ok(match code {
        Code::SolveSucceeded => Status::SolveSucceeded,
        Code::SolvedToAcceptableLevel => Status::SolvedToAcceptableLevel,
        Code::InfeasibleProblemDetected => Status::InfeasibleProblemDetected,
        Code::SearchDirectionBecomesTooSmall => Status::SearchDirectionBecomesTooSmall,
        Code::DivergingIterates => Status::DivergingIterates,
        Code::UserRequestedStop => Status::UserRequestedStop,
        Code::FeasiblePointFound => Status::FeasiblePointFound,
        Code::MaximumIterationsExceeded => Status::MaximumIterationsExceeded,
        Code::RestorationFailed => Status::RestorationFailed,
        Code::ErrorInStepComputation => Status::ErrorInStepComputation,
        Code::MaximumCpuTimeExceeded => Status::MaximumCpuTimeExceeded,
        Code::MaximumWallTimeExceeded => Status::MaximumWallTimeExceeded,
        Code::NotEnoughDegreesOfFreedom => Status::NotEnoughDegreesOfFreedom,
        Code::InvalidNumberDetected => Status::InvalidNumberDetected,
        Code::InvalidProblemDefinition
        | Code::InvalidOption
        | Code::UnrecoverableException
        | Code::NonIpoptExceptionThrown
        | Code::InsufficientMemory
        | Code::InternalError => return Err(Cause::Fatal(code as i32)),
    })
}
#[test]
fn all_application_codes_preserve_name_or_fatal_number() {
    for (code, raw) in [
        (Code::SolveSucceeded, 0),
        (Code::SolvedToAcceptableLevel, 1),
        (Code::InfeasibleProblemDetected, 2),
        (Code::SearchDirectionBecomesTooSmall, 3),
        (Code::DivergingIterates, 4),
        (Code::UserRequestedStop, 5),
        (Code::FeasiblePointFound, 6),
        (Code::MaximumIterationsExceeded, -1),
        (Code::RestorationFailed, -2),
        (Code::ErrorInStepComputation, -3),
        (Code::MaximumCpuTimeExceeded, -4),
        (Code::MaximumWallTimeExceeded, -5),
        (Code::NotEnoughDegreesOfFreedom, -10),
        (Code::InvalidNumberDetected, -13),
        (Code::InvalidProblemDefinition, -11),
        (Code::InvalidOption, -12),
        (Code::UnrecoverableException, -100),
        (Code::NonIpoptExceptionThrown, -101),
        (Code::InsufficientMemory, -102),
        (Code::InternalError, -199),
    ] {
        assert_eq!(code as i32, raw);
        if matches!(raw, -11 | -12 | -100 | -101 | -102 | -199) {
            assert_eq!(application_status(code), Err(Cause::Fatal(raw)));
        } else {
            assert_eq!(
                format!("{:?}", application_status(code).unwrap()),
                format!("{code:?}")
            );
        }
    }
}
