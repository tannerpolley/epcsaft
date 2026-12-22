//! Condition algebra at one already evaluated phase. Arrays use model-wide
//! indices. Excluded species are never logged or used in a contraction.
use super::{OpenCondition, RedoxTarget};
use crate::problem::*;
use epcsaft_core::{
    Scalar,
    physical_constants::{GAS_CONSTANT_J_PER_MOL_K as R, MOLAR_CHARGE_C_PER_MOL as F},
};
use std::f64::consts::LN_10;

pub struct ConditionState<'a, S> {
    pub temperature: S,
    pub pressure: S,
    pub x: &'a [S],
    pub log_x: &'a [S],
    /// L_i = ln(x_i rho/rho°) + mu_i^res/(RT).
    pub density_activity: &'a [S],
    /// Contraction from the matching ReferenceRequest.
    pub log_reference: Option<S>,
}

#[derive(Clone, Copy, Debug)]
pub struct ConditionValue<S> {
    pub actual: S,
    pub raw: S,
    pub residual: S,
    pub raw_target_derivative: S,
}

impl OpenCondition {
    /// The target is lifted separately to carry external control directions.
    pub fn evaluate<S: Scalar<Real = f64>>(
        &self,
        state: &ConditionState<S>,
        target: S,
    ) -> Result<ConditionValue<S>> {
        let k = S::from_f64;
        let x = state.x;
        let t = state.temperature;
        let p = state.pressure;
        require(
            positive(t.center())
                && positive(p.center())
                && x.len() == state.log_x.len()
                && x.len() == state.density_activity.len(),
            "invalid condition state",
        )?;
        let rt = k(R) * t;
        let reference = || {
            state
                .log_reference
                .ok_or_else(|| DeclaredError::InvalidInput("missing condition standard".into()))
        };
        let occupied = |i: usize| {
            require(
                x.get(i).is_some_and(|v| positive(v.center())),
                "condition species absent",
            )
        };
        let l = |i: usize| {
            occupied(i)?;
            Ok(state.density_activity[i])
        };
        let log_row = |log_actual: S| -> Result<_> {
            require(positive(target.center()), "expected positive target")?;
            Ok((log_actual.exp(), log_actual - target.log(), -target.recip()))
        };
        let mut scale = S::ONE;
        let (actual, raw, raw_target_derivative) = match self {
            Self::Fugacity { species, .. } => log_row(l(*species)? + rt.log())?,
            Self::PartialPressure { species, .. } => {
                occupied(*species)?;
                log_row(state.log_x[*species] + p.log())?
            }
            Self::WaterActivity { solvent, .. } => log_row(l(*solvent)? - reference()?)?,
            Self::PH {
                solvent, hydrogen, ..
            } => {
                occupied(*solvent)?;
                let log_a = l(*hydrogen)? - reference()?;
                (-log_a / k(LN_10), log_a + k(LN_10) * target, k(LN_10))
            }
            Self::Redox {
                reaction,
                standard,
                target: unit,
            } => {
                occupied(standard.solvent)?;
                require(
                    reaction.stoichiometry.len() == x.len(),
                    "half reaction width",
                )?;
                let mut log_q = S::ZERO;
                for (i, &v) in reaction.stoichiometry.iter().enumerate() {
                    if v != 0. {
                        log_q += k(v) * l(i)?;
                    }
                }
                let affinity = log_q - reference()? - reaction.log_k(t)?;
                let slope = k(reaction.nu_e)
                    * match unit {
                        RedoxTarget::Pe(_) => k(LN_10),
                        RedoxTarget::EhV(_) => k(F) / rt,
                    };
                (affinity / slope, affinity - slope * target, -slope)
            }
            Self::LoadingRatio {
                numerator,
                denominator,
                ..
            } => {
                require(
                    x.len() == numerator.len() && x.len() == denominator.len(),
                    "loading width",
                )?;
                let (mut a, mut b, mut raw) = (S::ZERO, S::ZERO, S::ZERO);
                for ((&ai, &bi), &xi) in numerator.iter().zip(denominator).zip(x) {
                    a += k(ai) * xi;
                    b += k(bi) * xi;
                    raw += (k(ai) - target * k(bi)) * xi;
                }
                require(positive(b.center()), "nonpositive loading denominator")?;
                scale = b;
                (a / b, raw, -b)
            }
        };
        let residual = raw / scale;
        require(
            [actual, raw, residual, raw_target_derivative]
                .into_iter()
                .all(Scalar::is_finite),
            "nonfinite open condition",
        )?;
        Ok(ConditionValue {
            actual,
            raw,
            residual,
            raw_target_derivative,
        })
    }
}
