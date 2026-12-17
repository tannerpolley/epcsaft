//! Dependent Born diameters for single-ion solvation equalities (ALG-FIT).
//! The caller supplies each declared reference state and its exact EOS actions.
use crate::{Error, finite, linear::Matrix};

#[derive(Debug, Clone, Copy)]
pub struct HydrationHold {
    pub ion: usize,
    pub ion_indices: [usize; 2],
    /// Observed solvation Gibbs energy in J/mol.
    pub target: f64,
    /// Baseline Born diameter and bracket in angstroms.
    pub initial: f64,
    pub lower: f64,
    pub upper: f64,
    pub energy_tolerance: f64,
    pub diameter_tolerance: f64,
    pub maximum_iterations: usize,
}

#[derive(Debug, Clone)]
pub struct HoldEvaluation {
    pub value: f64,
    pub derivative: f64,
    /// Partial derivatives at fixed diameter, in independent EOS row order.
    pub independent_derivative: Vec<f64>,
}

#[derive(Debug, Clone)]
pub struct HoldResult {
    pub diameter: f64,
    pub energy_error: f64,
    pub correction: f64,
    pub uncertainty: f64,
    pub derivative: f64,
    /// Full EOS gradient, including the held diameter rows.
    pub parameter_derivative: Vec<f64>,
    pub iterations: usize,
    pub rank_cutoff: f64,
    pub rank: epcsaft_core::convergence::NumericalRank,
}

#[derive(Debug, Clone)]
pub struct EvaluatedCoordinates {
    /// Independent EOS, held Born, then reaction rows.
    pub physical: Vec<f64>,
    pub map: Matrix,
    pub holds: Vec<HoldResult>,
}

#[derive(Debug)]
pub enum HoldError {
    Coordinates(Error),
    Refused {
        index: usize,
        ion: usize,
        cause: HoldFailure,
    },
}

#[derive(Debug)]
pub enum HoldFailure {
    InvalidControls,
    Duplicate,
    IndependentlyActive,
    Coupled,
    Reference {
        diameter: f64,
        cause: String,
    },
    InvalidAction(Error),
    OutsideBracket {
        low_error: f64,
        high_error: f64,
    },
    Singular {
        diameter: f64,
        energy_error: f64,
        derivative: f64,
        cutoff: f64,
        iteration: usize,
    },
    Exhausted(Box<HoldResult>),
}

impl HydrationHold {
    fn solve(
        &self,
        independent: usize,
        index: usize,
        count: usize,
        mut evaluate: impl FnMut(f64) -> Result<HoldEvaluation, String>,
    ) -> Result<HoldResult, HoldFailure> {
        let mut at = |diameter| {
            let action =
                evaluate(diameter).map_err(|cause| HoldFailure::Reference { diameter, cause })?;
            if action.independent_derivative.len() != independent {
                return Err(HoldFailure::InvalidAction(Error::Shape));
            }
            let error = action.value - self.target;
            if !error.is_finite() || finite(&action.independent_derivative).is_err() {
                return Err(HoldFailure::InvalidAction(Error::NonFinite));
            }
            Ok((error, action))
        };
        let (mut lower, mut upper) = (self.lower, self.upper);
        let mut low = at(lower)?.0;
        let high = at(upper)?.0;
        if low != 0.0 && high != 0.0 && low.is_sign_negative() == high.is_sign_negative() {
            return Err(HoldFailure::OutsideBracket {
                low_error: low,
                high_error: high,
            });
        }
        let mut diameter = self.initial.clamp(lower, upper);
        for iteration in 1..=self.maximum_iterations {
            let (error, action) = at(diameter)?;
            let hd = action.derivative;
            let cutoff = f64::EPSILON * self.target.abs().max(1.0) / diameter.max(1.0);
            if !hd.is_finite() || hd.abs() <= cutoff {
                return Err(HoldFailure::Singular {
                    diameter,
                    energy_error: error,
                    derivative: hd,
                    cutoff,
                    iteration,
                });
            }
            let step = error / hd;
            let uncertainty = step.abs().min(upper - lower);
            let converged =
                error.abs() <= self.energy_tolerance && uncertainty <= self.diameter_tolerance;
            if converged || iteration == self.maximum_iterations {
                let mut gradient = action.independent_derivative;
                gradient.resize(independent + count, 0.0);
                gradient[independent + index] = hd;
                let result = HoldResult {
                    diameter,
                    energy_error: error,
                    correction: step.abs(),
                    uncertainty,
                    derivative: hd,
                    parameter_derivative: gradient,
                    iterations: iteration,
                    rank_cutoff: cutoff,
                    rank: epcsaft_core::convergence::NumericalRank {
                        basis: "hydration energy derivative with respect to Born diameter".into(),
                        dimension: 1,
                        rank: 1,
                        threshold: cutoff,
                        ..Default::default()
                    },
                };
                return if converged {
                    Ok(result)
                } else {
                    Err(HoldFailure::Exhausted(Box::new(result)))
                };
            }
            if error.is_sign_negative() == low.is_sign_negative() {
                lower = diameter;
                low = error;
            } else {
                upper = diameter;
            }
            let next = diameter - step;
            diameter = if next > lower && next < upper {
                next
            } else {
                lower.midpoint(upper)
            };
        }
        unreachable!("positive iteration budget checked at declaration")
    }
}

/// Insert independent hydration roots into a trial's physical vector and map.
/// The supplied map starts with the independent EOS rows and ends with reactions.
/// The callback receives the hold index, trial diameter and independent EOS values.
/// No solved state survives this call. A refusal never publishes a partial map.
pub fn evaluate_coordinates(
    independent: &[f64],
    reactions: &[f64],
    map: &Matrix,
    active_born_ions: &[usize],
    holds: &[HydrationHold],
    mut evaluate: impl FnMut(usize, f64, &[f64]) -> Result<HoldEvaluation, String>,
) -> Result<EvaluatedCoordinates, HoldError> {
    let n = independent.len();
    if map.rows() != n + reactions.len() {
        return Err(HoldError::Coordinates(Error::Shape));
    }
    for values in [independent, reactions, map.values()] {
        finite(values).map_err(HoldError::Coordinates)?;
    }
    let refused = |index: usize, cause| HoldError::Refused {
        index,
        ion: holds[index].ion,
        cause,
    };
    for (i, h) in holds.iter().enumerate() {
        if holds[..i].iter().any(|other| other.ion == h.ion) {
            return Err(refused(i, HoldFailure::Duplicate));
        }
        if active_born_ions.contains(&h.ion) {
            return Err(refused(i, HoldFailure::IndependentlyActive));
        }
        if !h.initial.is_finite()
            || !h.target.is_finite()
            || !h.ion_indices.contains(&h.ion)
            || h.ion_indices[0] == h.ion_indices[1]
            || [h.lower, h.upper, h.energy_tolerance, h.diameter_tolerance]
                .iter()
                .any(|v| !v.is_finite() || *v <= 0.0)
            || h.lower >= h.upper
            || h.maximum_iterations == 0
        {
            return Err(refused(i, HoldFailure::InvalidControls));
        }
    }
    let mut physical = independent.to_vec();
    let mut combined = Matrix::from_fn(map.rows() + holds.len(), map.cols(), |r, c| {
        if r < n {
            map[(r, c)]
        } else if r < n + holds.len() {
            0.0
        } else {
            map[(r - holds.len(), c)]
        }
    });
    let mut results = Vec::with_capacity(holds.len());
    for (i, h) in holds.iter().enumerate() {
        if holds
            .iter()
            .enumerate()
            .any(|(j, other)| j != i && other.ion_indices.contains(&h.ion))
        {
            return Err(refused(i, HoldFailure::Coupled));
        }
        let root = h
            .solve(n, i, holds.len(), |d| evaluate(i, d, independent))
            .map_err(|e| refused(i, e))?;
        // EqID dependent_born_diameter_derivative: H_d d' + H_theta M = 0.
        for c in 0..map.cols() {
            for r in 0..n {
                combined[(n + i, c)] -=
                    root.parameter_derivative[r] * map[(r, c)] / root.derivative;
            }
            if !combined[(n + i, c)].is_finite() {
                return Err(refused(i, HoldFailure::InvalidAction(Error::NonFinite)));
            }
        }
        physical.push(root.diameter);
        results.push(root);
    }
    physical.extend_from_slice(reactions);
    Ok(EvaluatedCoordinates {
        physical,
        map: combined,
        holds: results,
    })
}
