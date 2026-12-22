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
