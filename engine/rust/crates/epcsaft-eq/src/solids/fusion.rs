//! Dissolution into pure liquid at the melting reference pressure.
use crate::problem::{ReactionLogPolynomial, Result, positive, require};
use epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K as R;

pub(crate) const PURE_LIQUID_STANDARD: &str = "pure-liquid-mole-fraction";

/// SI molar inputs. The heat capacity difference is liquid minus solid.
#[derive(Clone, Copy, Debug)]
pub struct FusionData {
    pub t_m: f64,
    pub p_m: f64,
    pub delta_h_m: f64,
    pub delta_cp: f64,
    pub molar_volume: f64,
    pub temperature_range: [f64; 2],
}

/// The source pressure belongs to ReactionReference, outside the polynomial.
pub fn fusion_log_k_law(data: &FusionData) -> Result<ReactionLogPolynomial> {
    let FusionData {
        t_m,
        p_m,
        delta_h_m: h,
        delta_cp: cp,
        molar_volume,
        temperature_range: [lo, hi],
    } = *data;
    require(
        [t_m, p_m, h, molar_volume, lo, hi]
            .into_iter()
            .all(positive)
            && cp.is_finite()
            && (lo..=hi).contains(&t_m)
            && [lo, hi].into_iter().all(|t| positive(h + cp * (t - t_m))),
        "invalid fusion data or nonpositive heat of fusion in range",
    )?;
    let coefficients = [
        h / (R * t_m) - cp / R,
        (cp * t_m - h) / R,
        cp / R,
        0.,
        0.,
        0.,
    ];
    require(
        coefficients.iter().all(|x| x.is_finite()),
        "nonfinite fusion coefficients",
    )?;
    Ok(ReactionLogPolynomial {
        coefficients,
        reference_temperature: t_m,
        temperature_min: lo,
        temperature_max: hi,
        standard_state_id: PURE_LIQUID_STANDARD.into(),
    })
}
