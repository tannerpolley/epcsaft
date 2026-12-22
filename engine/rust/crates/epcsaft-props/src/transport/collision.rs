//! Neufeld–Janzen–Aziz reduced collision integrals (ALG-TRANSPORT).
use epcsaft_core::Scalar;

pub(super) fn omega11<S: Scalar>(t: S) -> S {
    let c = S::from_f64;
    c(1.06036) * t.pow(c(-0.15610))
        + c(0.19300) * (c(-0.47635) * t).exp()
        + c(1.03587) * (c(-1.52996) * t).exp()
        + c(1.76474) * (c(-3.89411) * t).exp()
}
pub(super) fn omega22<S: Scalar>(t: S) -> S {
    let c = S::from_f64;
    c(1.16145) * t.pow(c(-0.14874))
        + c(0.52487) * (c(-0.77320) * t).exp()
        + c(2.16178) * (c(-2.43787) * t).exp()
        - c(6.435e-4) * t.pow(c(0.14874)) * (c(18.0323) * t.pow(c(-0.76830)) - c(7.27371)).sin()
}

/// Kim–Monroe diffusion integral, distinct from the pure self correlation.
pub(super) fn binary_integral<S: Scalar>(t: S) -> S {
    let b = [
        2.6431984,
        0.0060432255,
        -0.15158773,
        0.054237938,
        -0.0090468682,
        0.00061742007,
    ];
    let c = [
        1.6690746,
        -0.69145890,
        0.15502132,
        -0.020642189,
        0.0015402077,
        -0.000049729535,
    ];
    let log = t.log();
    let (mut inverse, mut power) = (S::ONE, S::ONE);
    let mut value = S::from_f64(-1.1036729);
    for (a, b) in b.into_iter().zip(c) {
        inverse /= t;
        power *= log;
        value += S::from_f64(a) * inverse + S::from_f64(b) * power;
    }
    value
}
