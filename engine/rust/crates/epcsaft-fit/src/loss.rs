//! Data loss on squared, already whitened residuals.
use crate::{Error, Result, finite};

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Loss {
    None,
    Huber(f64),
    SoftLOne(f64),
    Cauchy(f64),
    Arctan(f64),
}
#[derive(Debug, Clone, Copy)]
pub struct Rho {
    pub value: f64,
    pub first: f64,
    pub second: f64,
    /// Second derivative of ρ(r²)/2 with respect to r.
    pub curvature: f64,
}
impl Loss {
    pub fn evaluate(self, s: f64) -> Result<Rho> {
        if !s.is_finite() || s < 0.0 {
            return Err(Error::InvalidInput);
        }
        let a = match self {
            Self::None => 1.0,
            Self::Huber(a) | Self::SoftLOne(a) | Self::Cauchy(a) | Self::Arctan(a) => a,
        };
        if !a.is_finite() || a <= 0.0 {
            return Err(Error::InvalidInput);
        }
        let ratio = (s / a) / a;
        let (value, first, second, curvature) = match self {
            Self::None => (s, 1.0, 0.0, 1.0),
            Self::Huber(_) if s <= a * a => (s, 1.0, 0.0, 1.0),
            Self::Huber(_) => {
                let first = a / s.sqrt();
                (a * (2.0 * s.sqrt() - a), first, -0.5 * first / s, 0.0)
            }
            Self::SoftLOne(_) => {
                let first = 1.0 / (1.0 + ratio).sqrt();
                let curvature = first * first * first;
                (
                    s * (2.0 * first / (1.0 + first)),
                    first,
                    -0.5 * curvature / a / a,
                    curvature,
                )
            }
            Self::Cauchy(_) => {
                let first = 1.0 / (1.0 + ratio);
                let value = if ratio == 0.0 {
                    s
                } else if ratio.is_infinite() {
                    a * a * (s.ln() - 2.0 * a.ln())
                } else {
                    s * (ratio.ln_1p() / ratio)
                };
                (
                    value,
                    first,
                    -first * first / a / a,
                    first * (2.0 * first - 1.0),
                )
            }
            Self::Arctan(_) => {
                let t = s / a;
                let first = 1.0 / (1.0 + t * t);
                let second = -2.0 * (t * first) * first / a;
                (
                    if t == 0.0 { s } else { a * t.atan() },
                    first,
                    second,
                    first * (4.0 * first - 3.0),
                )
            }
        };
        finite(&[value, first, second, curvature])?;
        Ok(Rho {
            value,
            first,
            second,
            curvature,
        })
    }
}
