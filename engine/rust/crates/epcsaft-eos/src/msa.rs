//! Primitive mean spherical approximation. Lengths are in angstroms and
//! number and reduced Helmholtz energy densities in inverse cubic angstroms.

use core::{any::Any, cell::Cell};
use epcsaft_core::convergence::{Convergence, Stop, classify};
use epcsaft_core::implicit::{Lanes, lift};
use epcsaft_core::linear_error::backward_error;
use epcsaft_core::numerical_policy::{DENSITY_MAX_ITERATIONS, DENSITY_ROOT_RESIDUAL};
use epcsaft_core::physical_constants::PI;
use epcsaft_core::{Base, Failure, Scalar, WiderFloat};

#[derive(Debug, Clone, Copy)]
pub struct Ion<S> {
    pub n: S,
    pub d: S,
    pub z: S,
}

#[derive(Debug, Clone, Copy)]
pub struct Primitive<S> {
    pub gamma: S,
    pub coupling: S,
    pub density: S,
}

#[derive(Debug)]
pub struct PrimitiveMoments<S> {
    pub denominator: S,
    pub packing: S,
    pub coupling: S,
    pub q: S,
    pub q_gamma: S,
    pub h_moment: S,
    pub charge_square: S,
    pub energy: S,
    inverse: Vec<S>,
}

impl<S: Scalar> Default for PrimitiveMoments<S> {
    fn default() -> Self {
        Self {
            denominator: S::ZERO,
            packing: S::ZERO,
            coupling: S::ZERO,
            q: S::ZERO,
            q_gamma: S::ZERO,
            h_moment: S::ZERO,
            charge_square: S::ZERO,
            energy: S::ZERO,
            inverse: vec![],
        }
    }
}

impl<S: Scalar> PrimitiveMoments<S> {
    fn reset(&mut self) {
        let mut inverse = core::mem::take(&mut self.inverse);
        inverse.clear();
        *self = Self {
            inverse,
            ..Default::default()
        };
    }
}

#[derive(Debug)]
pub struct RootState<B> {
    pub gamma: B,
    pub lower: B,
    pub upper: B,
    pub slope: B,
    pub residual: B,
    pub scaled_residual: B,
    pub convergence: Convergence,
}

#[derive(Debug)]
pub struct PrimitiveWork<S: Scalar> {
    centers: Vec<Ion<S::Real>>,
    central: PrimitiveMoments<S::Real>,
    pub moments: PrimitiveMoments<S>,
    pub root: Option<RootState<S::Real>>,
    pub gamma: S,
    pub residual: S,
    pub scaled_residual: S,
    pub failure: Option<Failure>,
}

impl<S: Scalar> Default for PrimitiveWork<S> {
    fn default() -> Self {
        Self {
            centers: vec![],
            central: Default::default(),
            moments: Default::default(),
            root: None,
            gamma: S::ZERO,
            residual: S::ZERO,
            scaled_residual: S::ZERO,
            failure: None,
        }
    }
}

/// Evaluate the screening moments, including the partial derivative of Q
/// with respect to gamma at fixed input densities, diameters and charges.
pub fn moments<S: Scalar>(
    gamma: S,
    ions: &[Ion<S>],
    scratch: &mut PrimitiveMoments<S>,
) -> Result<(), Failure> {
    let m = scratch;
    m.reset();
    m.denominator = S::from_f64(2. / PI);
    for &Ion { n, d, z } in ions {
        if !n.center().is_finite() || !d.center().is_finite() || !z.center().is_finite() {
            return Err(Failure::Domain(
                "MSA requires finite inputs and a positive Bjerrum length".into(),
            ));
        }
        if n.center() < S::Real::ZERO || d.center() <= S::Real::ZERO {
            return Err(Failure::Domain(
                "MSA requires nonnegative ion densities and positive contact diameters".into(),
            ));
        }
        let volume = n * d * d * d;
        let h = S::ONE / (S::ONE + gamma * d);
        m.inverse.push(h);
        m.packing += volume;
        m.denominator += volume * h;
        m.coupling += n * z * d * h;
        m.charge_square += n * z * z;
        m.energy += n * z * z * h;
    }
    let packing_limit = S::Real::from_f64(6. / PI);
    if !m.packing.center().is_finite() || m.packing.center() >= packing_limit {
        return Err(Failure::Domain(
            "MSA ion packing requires positive Delta".into(),
        ));
    }
    m.denominator -= m.packing / S::from_f64(3.);
    m.coupling /= m.denominator;
    m.energy = gamma * m.energy + m.denominator * m.coupling * m.coupling;
    let mut moment = S::ZERO;
    for (&Ion { n, d, z }, &h) in ions.iter().zip(&m.inverse) {
        let effective = (z - m.coupling * d * d) * h;
        let q = n * effective * effective;
        m.q += q;
        m.h_moment += n * effective * d * d * h;
        moment += q * d * h;
    }
    m.q_gamma = S::from_f64(2.) * (m.h_moment * m.h_moment / m.denominator - moment);
    Ok(())
}

// The shared convergence record has a binary64 field. Project only the
// final diagnostic, retaining the original residual and decision in B.
fn diagnostic<B: Base>(value: B) -> f64 {
    let number = &value as &dyn Any;
    if let Some(&v) = number.downcast_ref::<f64>() {
        return v;
    }
    let v = number
        .downcast_ref::<WiderFloat>()
        .expect("supported lane base");
    v.checked_f64()
        .unwrap_or_else(|_| if value < B::ONE { 0. } else { f64::INFINITY })
}

fn solve<B: Base>(
    length: B,
    ions: &[Ion<B>],
    m: &mut PrimitiveMoments<B>,
    mut cause: String,
) -> Result<RootState<B>, Failure> {
    if !length.is_finite() || length <= B::ZERO {
        return Err(Failure::Domain(
            "MSA requires finite inputs and a positive Bjerrum length".into(),
        ));
    }
    moments(B::ZERO, ions, m)?;
    let scale = (B::from_f64(PI) * length).sqrt();
    let mut lower = B::ZERO;
    let mut upper = scale * m.q.sqrt();
    if upper <= B::ZERO || !upper.is_finite() {
        return Err(Failure::Domain(
            "MSA requires a finite positive screening bracket".into(),
        ));
    }
    let start = scale * m.charge_square.sqrt();
    let mut gamma = if start < upper { start } else { upper };
    let maximum = DENSITY_MAX_ITERATIONS.value as usize;
    let target = B::from_f64(DENSITY_ROOT_RESIDUAL.value);
    let mut evaluations = 0;
    loop {
        evaluations += 1;
        moments(gamma, ions, m)?;
        let root = m.q.sqrt();
        let slope = B::ONE - scale * m.q_gamma / (B::from_f64(2.) * root);
        let residual = gamma - scale * root;
        let relative = residual.abs() / gamma;
        if relative <= target || !relative.is_finite() || evaluations == maximum {
            let reported = diagnostic(relative);
            let mut stop = classify(
                reported,
                &DENSITY_ROOT_RESIDUAL,
                None,
                None,
                evaluations == maximum,
                None,
                false,
            );
            // A wider residual just above the target may round onto it.
            if stop == Stop::Converged && relative > target {
                stop = Stop::BudgetExhausted;
            }
            cause.clear();
            cause.push_str("MSA screening");
            let convergence = Convergence {
                residual: reported,
                criterion: Some(DENSITY_ROOT_RESIDUAL),
                iterations: evaluations - 1,
                evaluations,
                stop,
                cause,
                ..Default::default()
            };
            return Ok(RootState {
                gamma,
                lower,
                upper,
                slope,
                residual,
                scaled_residual: relative,
                convergence,
            });
        }
        if residual > B::ZERO {
            upper = gamma;
        } else {
            lower = gamma;
        }
        let next = gamma - residual / slope;
        gamma = if lower < next && next < upper {
            next
        } else {
            lower + (upper - lower) / B::from_f64(2.)
        };
    }
}

fn evaluate<S: Lanes>(
    length: S,
    ions: &[Ion<S>],
    work: &mut PrimitiveWork<S>,
) -> Result<Primitive<S>, Failure> {
    work.centers.clear();
    work.centers.extend(ions.iter().map(|ion| Ion {
        n: ion.n.center(),
        d: ion.d.center(),
        z: ion.z.center(),
    }));
    let cause = work
        .root
        .take()
        .map(|r| r.convergence.cause)
        .unwrap_or_default();
    work.root = Some(solve(
        length.center(),
        &work.centers,
        &mut work.central,
        cause,
    )?);
    let state = work.root.as_ref().unwrap();
    work.gamma = S::constant(state.gamma);
    work.residual = S::constant(state.residual);
    work.scaled_residual = S::constant(state.scaled_residual);
    let slope = state.slope;
    if state.convergence.stop != Stop::Converged {
        return Err(Failure::Convergence(Box::new(state.convergence.clone())));
    }
    if !slope.is_finite() || slope == S::Real::ZERO {
        return Err(Failure::Arithmetic("invalid MSA screening slope"));
    }

    let scale = (S::from_f64(PI) * length).sqrt();
    // lift evaluates once before and once after inserting each degree.
    // Retain the forcing and the corrected solution for the row check.
    let forcing = Cell::new(S::ZERO);
    let corrected = Cell::new(S::ZERO);
    lift(
        core::slice::from_mut(&mut work.gamma),
        core::slice::from_mut(&mut work.residual),
        &mut [S::Real::ZERO],
        |y, r| {
            forcing.set(r[0]);
            corrected.set(y[0]);
            moments(y[0], ions, &mut work.moments)?;
            r[0] = y[0] - scale * work.moments.q.sqrt();
            Ok(())
        },
        |rhs| {
            rhs[0] /= slope;
            Ok(())
        },
        |i, r| {
            let ratio = backward_error(
                r[0].get(i).abs(),
                slope.abs(),
                corrected.get().get(i).abs(),
                forcing.get().get(i).abs(),
            );
            work.scaled_residual.set(i, ratio);
            if !ratio.is_finite() || ratio > S::Real::from_f64(DENSITY_ROOT_RESIDUAL.value) {
                return Err(Failure::Unavailable {
                    order: S::degree(i),
                    cause: "MSA screening action residual".into(),
                });
            }
            Ok(())
        },
    )?;
    let gamma = work.gamma;
    // For active scalars the last check already evaluated all moments
    // at the fully lifted root. Plain scalars have no lift evaluations.
    if S::DEGREE == 0 {
        moments(gamma, ions, &mut work.moments)?;
    }
    let coupling = work.moments.coupling;
    let density = -length * work.moments.energy + gamma * gamma * gamma / S::from_f64(3. * PI);
    if !coupling.is_finite() || !density.is_finite() {
        return Err(Failure::Arithmetic("nonfinite MSA energy"));
    }
    Ok(Primitive {
        gamma,
        coupling,
        density,
    })
}

/// Solve the positive central root, then lift its defining equation. All
/// declared ions, including those with a zero central density, participate.
pub fn primitive<S: Lanes>(
    length: S,
    ions: &[Ion<S>],
    work: &mut PrimitiveWork<S>,
) -> Result<Primitive<S>, Failure> {
    work.moments.reset();
    work.gamma = S::ZERO;
    work.residual = S::ZERO;
    work.scaled_residual = S::ZERO;
    let result = evaluate(length, ions, work);
    work.failure = result.as_ref().err().cloned();
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use epcsaft_core::{Jet, Taylor};

    fn close<B: Base>(actual: B, expected: B) {
        let bound = B::from_f64(DENSITY_ROOT_RESIDUAL.value) * expected.abs();
        assert!(
            (actual - expected).abs() <= bound,
            "{actual:?} vs {expected:?}"
        );
    }

    #[test]
    fn equal_diameter_closed_form() {
        for n in [1e-11, 1e-6, 0.004] {
            let d = 4.25;
            let length = 7.14;
            let ions = [
                Ion { n, d, z: 2. },
                Ion {
                    n: 2. * n,
                    d,
                    z: -1.,
                },
            ];
            let mut work = Default::default();
            let result = primitive(length, &ions, &mut work).unwrap();
            let k = (4. * PI * length * 6. * n).sqrt();
            let exact = k / (1. + (1. + 2. * k * d).sqrt());
            close(result.gamma, exact);
            close(
                result.density,
                -exact.powi(3) * (2. + 3. * exact * d) / (3. * PI),
            );
            assert_eq!(result.coupling, 0.);
            let state = work.root.unwrap();
            assert!(state.lower <= result.gamma && result.gamma <= state.upper);
            assert_eq!(state.convergence.stop, Stop::Converged);
            assert_eq!(state.convergence.criterion, Some(DENSITY_ROOT_RESIDUAL));
            assert_eq!(
                state.convergence.iterations + 1,
                state.convergence.evaluations
            );
            close(
                state.slope,
                1. + k * d / (2. * (1. + d * result.gamma).powi(2)),
            );
        }
    }

    #[test]
    fn unequal_diameter_bisection_reference_and_bracket() {
        let mut work = Default::default();
        let ions = [
            Ion {
                n: 0.0004,
                d: 3.,
                z: 2.,
            },
            Ion {
                n: 0.0008,
                d: 4.25,
                z: -1.,
            },
        ];
        let result = primitive(7.14, &ions, &mut work).unwrap();
        // Independent wide bisection in properties_msa_checks.cpp::primitive_reference.
        close(result.gamma, 0.1529675520689036);
        close(result.density, -0.0013494282243036085);
        close(
            -result.gamma.powi(3) / (3. * PI) - 2. * 7.14 * result.coupling.powi(2) / PI,
            -0.0003815915148116436,
        );
        assert!(result.coupling < 0.);
        let ions = [
            Ion {
                n: 0.004,
                d: 1.,
                z: 1.,
            },
            Ion {
                n: 0.001,
                d: 5.,
                z: 1.,
            },
            Ion {
                n: 0.005,
                d: 2.,
                z: -1.,
            },
        ];
        let result = primitive(1e-9, &ions, &mut work).unwrap();
        // The bare charge-square estimate is not a valid upper bracket.
        assert!(result.gamma > (PI * 1e-9 * 0.01).sqrt());
        let tolerance = 0.5e-13;
        assert!((result.gamma - 5.6120130e-6).abs() < tolerance);
    }

    #[test]
    fn wider_center_below_binary64_density_range() {
        let n = WiderFloat::from_f64(2.).powi(-1200);
        let ions = [
            Ion {
                n,
                d: WiderFloat::ONE,
                z: WiderFloat::ONE,
            },
            Ion {
                n,
                d: WiderFloat::ONE,
                z: -WiderFloat::ONE,
            },
        ];
        let result = primitive(WiderFloat::ONE, &ions, &mut Default::default()).unwrap();
        close(result.gamma, (WiderFloat::from_f64(2. * PI) * n).sqrt());
        assert!(result.density < WiderFloat::ZERO && result.density.is_finite());
    }

    fn action<S: Lanes>(u: S) -> Primitive<S> {
        let length = S::from_f64(7.14) * (S::ONE + u + u * u);
        let ions = [
            Ion {
                n: S::from_f64(0.0004),
                d: S::from_f64(3.),
                z: S::from_f64(2.),
            },
            Ion {
                n: S::from_f64(0.0008),
                d: S::from_f64(4.25) * (S::ONE - u * S::from_f64(0.1)),
                z: -S::ONE,
            },
            // A zero center still contributes to every transverse derivative.
            Ion {
                n: S::from_f64(0.0001) * u,
                d: S::from_f64(2.),
                z: S::ONE,
            },
        ];
        let mut work = Default::default();
        let result = primitive(length, &ions, &mut work).unwrap();
        let gamma = result.gamma;
        // Independent squared screening equation and coupling balance.
        let mut q = S::ZERO;
        let mut numerator = S::ZERO;
        let mut denominator = S::from_f64(2. / PI);
        for Ion { n, d, z } in ions {
            let contact = S::ONE + gamma * d;
            q += n * ((z - result.coupling * d * d) / contact).powi(2);
            numerator += n * d * z / contact;
            denominator += n * d * d * d * (S::ONE / contact - S::from_f64(1. / 3.));
        }
        let left = gamma * gamma;
        let right = S::from_f64(PI) * length * q;
        for i in 0..S::COUNT {
            close(left.get(i), right.get(i));
            close((denominator * result.coupling).get(i), numerator.get(i));
            assert!(work.scaled_residual.get(i) <= S::Real::from_f64(DENSITY_ROOT_RESIDUAL.value));
        }
        result
    }

    fn compare_paths<B: Base, const N: usize, const K: usize>() {
        let jet = action(Jet::<B, N>::seed(B::ZERO, &[B::ONE; 5][..K - 1]));
        let series = action(Taylor::<B, K>::seed(B::ZERO, B::ONE));
        for i in 0..N {
            let degree = i.count_ones() as usize;
            close(jet.gamma.get(i), series.gamma.derivative(degree));
            close(jet.coupling.get(i), series.coupling.derivative(degree));
            close(jet.density.get(i), series.density.derivative(degree));
        }
    }

    #[test]
    fn nonlinear_repeated_directions_through_fifth_order() {
        fn check<B: Base>() {
            compare_paths::<B, 2, 2>();
            compare_paths::<B, 4, 3>();
            compare_paths::<B, 8, 4>();
            compare_paths::<B, 16, 5>();
            compare_paths::<B, 32, 6>();
        }
        check::<f64>();
        check::<WiderFloat>();
    }

    #[test]
    fn mixed_length_density_and_diameter_actions() {
        type J = Jet<f64, 8>;
        let length = J::seed(7.14, &[1., 0., 0.]);
        let n = J::seed(0.0004, &[0., 0.0004, 0.]);
        let d = J::seed(3., &[0., 0., 1.]);
        let ions = [Ion { n, d, z: J::ONE }, Ion { n, d, z: -J::ONE }];
        let result = primitive(length, &ions, &mut Default::default()).unwrap();
        let k = (J::constant(8. * PI) * length * n).sqrt();
        let exact = k / (J::ONE + (J::ONE + J::constant(2.) * k * d).sqrt());
        let energy =
            -exact.powi(3) * (J::constant(2.) + J::constant(3.) * exact * d) / J::constant(3. * PI);
        for i in 0..8 {
            close(result.gamma.get(i), exact.get(i));
            close(result.density.get(i), energy.get(i));
        }
    }

    #[test]
    fn refusal_retains_lower_order_solution() {
        type T = Taylor<f64, 4>;
        let ion = Ion {
            n: T::constant(0.001),
            d: T::constant(3.),
            z: T::ONE,
        };
        let ions = [ion, Ion { z: -T::ONE, ..ion }];
        let mut work = Default::default();
        let good = primitive(T::seed(7., 1.), &ions, &mut work).unwrap();
        let bad = T::from_coefficients([7., 1., 0., f64::NAN]);
        let failure = primitive(bad, &ions, &mut work).unwrap_err();
        assert_eq!(failure, Failure::Arithmetic("nonfinite implicit forcing"));
        assert_eq!(work.failure, Some(failure));
        assert_eq!(
            &work.gamma.coefficients()[..3],
            &good.gamma.coefficients()[..3]
        );
        assert!(work.residual.get(3).is_nan());
        assert_eq!(work.root.unwrap().convergence.stop, Stop::Converged);
    }

    #[test]
    fn domain_and_reused_work() {
        let mut work = Default::default();
        let ion = Ion {
            n: 0.001,
            d: 3.,
            z: 1.,
        };
        primitive(7., &[ion], &mut work).unwrap();
        for (length, input) in [
            (0., ion),
            (f64::INFINITY, ion),
            (7., Ion { n: -1., ..ion }),
            (7., Ion { d: 0., ..ion }),
            (7., Ion { z: f64::NAN, ..ion }),
            (
                7.,
                Ion {
                    n: 6. / PI,
                    d: 1.,
                    ..ion
                },
            ),
            (7., Ion { n: 0., ..ion }),
        ] {
            let failure = primitive(length, &[input], &mut work).unwrap_err();
            assert!(matches!(failure, Failure::Domain(_)));
            assert_eq!(work.failure, Some(failure));
            assert!(work.root.is_none());
        }
        primitive(7., &[ion], &mut work).unwrap();
        assert!(work.failure.is_none());
    }
}
