use super::{Cause, DriverDefect, Options, SolveOutcome};
use std::{cell::RefCell, collections::HashSet, rc::Rc};

pub trait NlpBackend {
    fn solve(
        &mut self,
        problem: Rc<RefCell<dyn NlpProblem>>,
        start: &Start,
        options: &Options,
    ) -> Result<SolveOutcome, DriverDefect>;
}

#[derive(Debug, Clone, PartialEq, Copy, Eq)]
pub enum Curvature {
    Exact,
    LimitedMemory,
}

#[derive(Debug, Clone, PartialEq, Copy, Eq)]
pub enum Purpose {
    Equilibrium,
    Estimation,
}

#[derive(Debug, Clone, PartialEq, Copy, Eq)]
pub enum Mode {
    Regular,
    Restoration,
}

#[derive(Debug, Clone, PartialEq)]
pub enum TrialOutcome<T = ()> {
    Accept(T),
    RejectBacktrack(String),
}
pub type Trial<T = ()> = Result<TrialOutcome<T>, DriverDefect>;
#[derive(Debug, Clone, PartialEq)]
pub struct Dual {
    pub lambda: Vec<f64>,
    pub z_l: Vec<f64>,
    pub z_u: Vec<f64>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Start {
    pub x: Vec<f64>,
    pub warm: Option<Dual>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Layout {
    pub purpose: Purpose,
    pub curvature: Curvature,
    pub x_bounds: Vec<(f64, f64)>,
    pub g_bounds: Vec<(f64, f64)>,
    /// Fixed zero-based (constraint, variable) order for jac_g.
    pub jac: Vec<(usize, usize)>,
    /// Zero-based lower triangle in h output order, empty for limited memory.
    pub hess: Vec<(usize, usize)>,
    pub free_amounts: Vec<usize>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct IterationObservation<'a> {
    pub mode: Mode,
    pub iter: i32,
    pub x: &'a [f64],
    /// Live relaxed lower bounds, before subtracting from the primal iterate.
    pub x_l_alg: &'a [f64],
    pub z_l: &'a [f64],
    pub z_u: &'a [f64],
}

#[derive(Debug, Clone, PartialEq, Copy, Eq)]
pub enum Stop {
    Cancelled,
    WorkLimit,
    WarmRestoration,
}

/// Values and derivatives use the same chart as the bounds and starting point.
pub trait NlpProblem {
    fn layout(&self) -> Layout;
    fn f(&mut self, x: &[f64]) -> Trial<f64>;
    fn grad_f(&mut self, x: &[f64], out: &mut [f64]) -> Trial;
    fn g(&mut self, x: &[f64], out: &mut [f64]) -> Trial;
    fn jac_g(&mut self, x: &[f64], out: &mut [f64]) -> Trial;
    /// Fill the Hessian of obj_factor * f + lambdaᵀg for these multipliers.
    fn h(&mut self, x: &[f64], obj_factor: f64, lambda: &[f64], out: &mut [f64]) -> Trial;
    fn check_work(&mut self) -> Result<Option<Stop>, DriverDefect>;
    fn observe(&mut self, it: IterationObservation<'_>) -> Result<Option<Stop>, DriverDefect>;
}

// Called before constructing the TNLP in the adapter.
#[cfg_attr(not(test), allow(dead_code))]
impl Layout {
    pub(super) fn validate(&self, start: &Start) -> Result<(), Cause> {
        if self.purpose == Purpose::Equilibrium && self.curvature != Curvature::Exact {
            return Err(Cause::UnsupportedCurvature);
        }
        let n = self.x_bounds.len();
        let m = self.g_bounds.len();
        let invalid = |msg: &str| Cause::InvalidInput(msg.into());
        for size in [n, m, self.jac.len(), self.hess.len()] {
            pounce_rs::Index::try_from(size).map_err(|_| invalid("NLP dimension exceeds Index"))?;
        }
        if n == 0
            || !self
                .x_bounds
                .iter()
                .chain(&self.g_bounds)
                .all(|&(l, u)| l <= u && l != f64::INFINITY && u != f64::NEG_INFINITY)
        {
            return Err(invalid("empty variable set or invalid bounds"));
        }
        let valid = |v: &[f64], len| v.len() == len && v.iter().all(|x| x.is_finite());
        if !valid(&start.x, n)
            || start
                .warm
                .as_ref()
                .is_some_and(|d| !valid(&d.lambda, m) || !valid(&d.z_l, n) || !valid(&d.z_u, n))
        {
            return Err(invalid(
                "start has incorrect dimensions or nonfinite values",
            ));
        }
        let mut free = HashSet::new();
        for &i in &self.free_amounts {
            // Pounce treats lower bounds at or below -1e19 as absent.
            if !free.insert(i)
                || !self.x_bounds.get(i).is_some_and(|&(l, u)| {
                    l > pounce_rs::pounce_nlp::tnlp_adapter::DEFAULT_NLP_LOWER_BOUND_INF && l < u
                })
            {
                return Err(invalid("invalid or duplicate free amount column"));
            }
        }
        if self.curvature == Curvature::LimitedMemory && !self.hess.is_empty() {
            return Err(invalid("limited-memory requires empty Hessian structure"));
        }
        for (coords, rows, lower) in [(&self.jac, m, false), (&self.hess, n, true)] {
            let mut seen = HashSet::new();
            for &(i, j) in coords {
                if i >= rows || j >= n || (lower && j > i) || !seen.insert((i, j)) {
                    return Err(invalid("invalid or duplicate derivative coordinate"));
                }
            }
        }
        Ok(())
    }
}

const EQUILIBRIUM_AMOUNT_STEP_RETENTION: f64 = 0.1;

/// Use the observed relaxed bound in either mode. A missing bound takes
/// precedence over a rejected step in another column.
#[cfg_attr(not(test), allow(dead_code))]
pub(super) fn step_admitted(
    free: &[usize],
    base: &[f64],
    lower: &[f64],
    trial: &[f64],
) -> Result<bool, Cause> {
    let mut admitted = true;
    for &i in free {
        if trial[i] == base[i] {
            continue;
        }
        let l = lower
            .get(i)
            .copied()
            .filter(|x| x.is_finite())
            .ok_or(Cause::MissingSlack(i))?;
        if base[i] > l && trial[i] - l < EQUILIBRIUM_AMOUNT_STEP_RETENTION * (base[i] - l) {
            admitted = false;
        }
    }
    Ok(admitted)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn retention_boundary_and_missing_slack_priority() {
        for (trial, expected) in [(-0.5, false), (0., true), (1., true)] {
            assert_eq!(step_admitted(&[0], &[9.], &[-1.], &[trial]), Ok(expected));
        }
        assert_eq!(step_admitted(&[0], &[9.], &[], &[9.]), Ok(true));
        assert_eq!(
            step_admitted(&[0], &[9.], &[], &[8.]),
            Err(Cause::MissingSlack(0))
        );
        assert_eq!(
            step_admitted(&[0, 1], &[9., 9.], &[-1., f64::NAN], &[-0.5, 8.]),
            Err(Cause::MissingSlack(1))
        );
    }

    #[test]
    fn reject_invalid_layouts_before_evaluation() {
        let layout = Layout {
            purpose: Purpose::Equilibrium,
            curvature: Curvature::Exact,
            x_bounds: vec![(0., 1.), (2., 2.)],
            g_bounds: vec![(-1., 1.)],
            jac: vec![(0, 1)],
            hess: vec![(1, 0)],
            free_amounts: vec![0],
        };
        let start = Start {
            x: vec![0.5, 2.],
            warm: Some(Dual {
                lambda: vec![0.],
                z_l: vec![0.; 2],
                z_u: vec![0.; 2],
            }),
        };
        assert_eq!(layout.validate(&start), Ok(()));
        let mut limited = layout.clone();
        limited.curvature = Curvature::LimitedMemory;
        assert_eq!(limited.validate(&start), Err(Cause::UnsupportedCurvature));
        limited.purpose = Purpose::Estimation;
        assert!(limited.validate(&start).is_err());
        limited.hess.clear();
        assert_eq!(limited.validate(&start), Ok(()));
        for change in [
            |l: &mut Layout| l.free_amounts.push(0),
            |l| l.free_amounts.push(1),
            |l| l.free_amounts.push(2),
            |l| l.x_bounds[0].0 = f64::NEG_INFINITY,
            |l| l.g_bounds[0].1 = -2.,
            |l| l.jac.push((0, 1)),
            |l| l.jac.push((1, 0)),
            |l| l.hess.push((0, 1)),
            |l| l.hess.push((1, 0)),
            |l| l.hess.push((2, 1)),
        ] as [fn(&mut Layout); 10]
        {
            let mut bad = layout.clone();
            change(&mut bad);
            assert!(matches!(bad.validate(&start), Err(Cause::InvalidInput(_))));
        }
        let mut bad = start.clone();
        bad.warm.as_mut().unwrap().lambda.clear();
        assert!(layout.validate(&bad).is_err());
        bad = start.clone();
        bad.warm.as_mut().unwrap().z_u[1] = f64::NAN;
        assert!(layout.validate(&bad).is_err());
        bad = start;
        bad.x.pop();
        assert!(layout.validate(&bad).is_err());
    }
}
