//! Symmetric paired mean spherical field. Inputs use Å, Å⁻³ and Å³.
use crate::{association::SiteBase, electrolyte::paired_ratio};
use core::cell::Cell;
use epcsaft_core::{
    Failure, Scalar,
    convergence::{Convergence, Stop, classify},
    implicit::{Lanes, lift},
    linear_error::backward_error,
    numerical_policy::{DENSITY_MAX_ITERATIONS, DENSITY_ROOT_RESIDUAL},
    physical_constants::PI,
};

#[derive(Clone, Copy, Debug)]
pub struct PairedInputs<S> {
    pub positive: S,
    pub negative: S,
    pub lambda: S,
    pub diameter: S,
    pub strength: S,
}
#[derive(Clone, Copy, Debug)]
pub struct PairedFieldEvaluation<S> {
    pub bonds: S,
    pub free_mean: S,
    pub residual: S,
    pub slope: S,
}
#[derive(Clone, Copy, Debug)]
pub struct PairedField<S> {
    pub u: S,
    pub unpaired: S,
    pub bonds: S,
    pub free_mean: S,
    pub change: S,
}
#[derive(Debug)]
pub struct Root<B> {
    pub u: B,
    pub lower: B,
    pub upper: B,
    pub slope: B,
    pub residual: B,
    pub scaled_residual: B,
    pub convergence: Convergence,
}
#[derive(Debug)]
pub struct PairedWork<S: Scalar> {
    pub root: Option<Root<S::Real>>,
    pub u: S,
    pub residual: S,
    pub scaled_residual: S,
    pub failure: Option<Failure>,
}
impl<S: Scalar> Default for PairedWork<S> {
    fn default() -> Self {
        Self {
            root: None,
            u: S::ZERO,
            residual: S::ZERO,
            scaled_residual: S::ZERO,
            failure: None,
        }
    }
}

pub fn field<S: Scalar>(u: S, inputs: &PairedInputs<S>) -> PairedFieldEvaluation<S> {
    let PairedInputs {
        positive: p,
        negative: m,
        lambda,
        diameter: d,
        strength: k,
    } = *inputs;
    let two = S::from_f64(2.);
    let c = (p + m) / two;
    let h = S::ONE + u;
    let h3 = h * h * h;
    let delta = k * paired_ratio(u, lambda / d);
    let imbalance = (p - m) * delta;
    let w = (S::ONE + S::from_f64(4.) * c * delta + imbalance * imbalance).sqrt();
    let bonds = two * delta * p * m / (S::ONE + two * c * delta + w);
    // Avoid subtracting nearly equal total and bonded populations.
    let free_mean = (two * c + (p - m) * imbalance / two) / (S::ONE + w);
    let mobile = c * u + free_mean;
    let root = (S::from_f64(2. * PI) * lambda * d * d * mobile / h3).sqrt();
    let db = -two * lambda * bonds / (d * h3 * w);
    PairedFieldEvaluation {
        bonds,
        free_mean,
        residual: u - root,
        slope: S::ONE - root / two * ((c - db) / mobile - S::from_f64(3.) / h),
    }
}

pub fn unpaired<S: Scalar>(c: S, lambda: S, d: S) -> S {
    let t = (S::from_f64(8. * PI) * lambda * c).sqrt() * d;
    t / (S::ONE + (S::ONE + S::from_f64(2.) * t).sqrt())
}
fn baseline<S: Scalar>(i: &PairedInputs<S>) -> S {
    unpaired(
        (i.positive + i.negative) / S::from_f64(2.),
        i.lambda,
        i.diameter,
    )
}
pub fn screening_change<S: Scalar>(u: S, inputs: &PairedInputs<S>) -> S {
    let v = baseline(inputs);
    let d = inputs.diameter;
    let twice = S::from_f64(2.) * v;
    (u - v) * (u - v) * (u + twice + (u * u + S::from_f64(2.) * u * v + S::from_f64(3.) * v * v))
        / (S::from_f64(3. * PI) * d * d * d * (S::ONE + u))
}

fn solve<B: SiteBase>(i: &PairedInputs<B>) -> Result<Root<B>, Failure> {
    let PairedInputs {
        positive: p,
        negative: m,
        lambda,
        diameter: d,
        strength: k,
    } = *i;
    if ![p, m, lambda, d, k].into_iter().all(Scalar::is_finite)
        || p < B::ZERO
        || m < B::ZERO
        || p + m <= B::ZERO
        || lambda <= B::ZERO
        || d <= B::ZERO
        || k < B::ZERO
    {
        return Err(Failure::Domain("invalid paired field inputs".into()));
    }
    let mut lower = B::ZERO;
    let mut upper = baseline(i);
    let mut u = upper;
    let limit = DENSITY_MAX_ITERATIONS.value as usize;
    let target = B::from_f64(DENSITY_ROOT_RESIDUAL.value);
    let mut evaluations = 0;
    loop {
        evaluations += 1;
        let PairedFieldEvaluation {
            residual, slope, ..
        } = field(u, i);
        let relative = residual.abs() / u;
        if relative <= target || !relative.is_finite() || evaluations == limit {
            // Only the shared report is binary64. Decide in the working base.
            let reported = relative
                .binary()
                .unwrap_or_else(|_| if relative < B::ONE { 0. } else { f64::INFINITY });
            let mut stop = classify(
                reported,
                &DENSITY_ROOT_RESIDUAL,
                None,
                None,
                evaluations == limit,
                None,
                false,
            );
            if !slope.is_finite() || !relative.is_finite() {
                stop = Stop::Nonfinite;
            } else if slope <= B::ZERO {
                stop = Stop::Singular;
            } else if stop == Stop::Converged && relative > target {
                stop = Stop::BudgetExhausted;
            }
            let convergence = Convergence {
                residual: reported,
                criterion: Some(DENSITY_ROOT_RESIDUAL),
                evaluations,
                iterations: evaluations - 1,
                stop,
                cause: "symmetric paired screening".into(),
                ..Default::default()
            };
            return Ok(Root {
                u,
                lower,
                upper,
                slope,
                residual,
                scaled_residual: relative,
                convergence,
            });
        }
        if residual > B::ZERO {
            upper = u;
        } else {
            lower = u;
        }
        let next = u - residual / slope;
        u = if lower < next && next < upper {
            next
        } else {
            lower + (upper - lower) / B::from_f64(2.)
        };
    }
}

pub fn paired_field<S: Lanes>(
    i: &PairedInputs<S>,
    work: &mut PairedWork<S>,
) -> Result<PairedField<S>, Failure>
where
    S::Real: SiteBase,
{
    *work = Default::default();
    let result = evaluate(i, work);
    work.failure = result.as_ref().err().cloned();
    result
}

fn evaluate<S: Lanes>(i: &PairedInputs<S>, w: &mut PairedWork<S>) -> Result<PairedField<S>, Failure>
where
    S::Real: SiteBase,
{
    let center = PairedInputs {
        positive: i.positive.center(),
        negative: i.negative.center(),
        lambda: i.lambda.center(),
        diameter: i.diameter.center(),
        strength: i.strength.center(),
    };
    let root = w.root.insert(solve(&center)?);
    w.u = S::constant(root.u);
    w.residual = S::constant(root.residual);
    w.scaled_residual = S::constant(root.scaled_residual);
    if root.convergence.stop != Stop::Converged {
        return Err(Failure::Convergence(Box::new(root.convergence.clone())));
    }
    let slope = root.slope;
    let forcing = Cell::new(S::ZERO);
    let corrected = Cell::new(S::ZERO);
    lift(
        core::slice::from_mut(&mut w.u),
        core::slice::from_mut(&mut w.residual),
        &mut [S::Real::ZERO],
        |y, r| {
            forcing.set(r[0]);
            corrected.set(y[0]);
            r[0] = field(y[0], i).residual;
            Ok(())
        },
        |rhs| {
            rhs[0] /= slope;
            Ok(())
        },
        |lane, r| {
            let ratio = backward_error(
                r[0].get(lane).abs(),
                slope.abs(),
                corrected.get().get(lane).abs(),
                forcing.get().get(lane).abs(),
            );
            w.scaled_residual.set(lane, ratio);
            if !ratio.is_finite() || ratio > S::Real::from_f64(DENSITY_ROOT_RESIDUAL.value) {
                return Err(Failure::Unavailable {
                    order: S::degree(lane),
                    cause: "paired screening action residual".into(),
                });
            }
            Ok(())
        },
    )?;
    let u = w.u;
    let state = field(u, i);
    Ok(PairedField {
        u,
        unpaired: baseline(i),
        bonds: state.bonds,
        free_mean: state.free_mean,
        change: screening_change(u, i),
    })
}
