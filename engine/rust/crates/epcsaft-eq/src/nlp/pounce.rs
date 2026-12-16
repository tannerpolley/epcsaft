use super::{Cause, DriverDefect, NlpBackend, NlpProblem, Options, SolveOutcome, Start};
use std::{cell::RefCell, rc::Rc};

pub struct PounceBackend;

impl NlpBackend for PounceBackend {
    fn solve(
        &mut self,
        _problem: Rc<RefCell<dyn NlpProblem>>,
        _start: &Start,
        _options: &Options,
    ) -> Result<SolveOutcome, DriverDefect> {
        Err(DriverDefect {
            cause: Cause::Initialization("unimplemented".into()),
            evidence: Box::default(),
        })
    }
}
