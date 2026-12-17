//! Compare physical values only after declaration, branch and endpoint admission.
use epcsaft_core::numerical_policy::LOG_RATIO_NEAR_UNITY;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Quantity {
    Linear,
    Positive,
    LogPositive,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ComparisonMode {
    Strict,
    EstimatedError,
}
#[derive(Clone, Debug)]
pub struct NumericalEstimate {
    pub absolute: f64,
    pub chart: f64,
    pub available: bool,
    pub resolved: bool,
    pub cause: String,
}
impl Default for NumericalEstimate {
    fn default() -> Self {
        Self {
            absolute: f64::NAN,
            chart: f64::NAN,
            available: false,
            resolved: false,
            cause: "not_evaluated".into(),
        }
    }
}
#[derive(Clone, Copy, Debug)]
pub struct ComparisonEligibility {
    pub declaration: bool,
    pub branch: bool,
    pub phase_matching: bool,
    pub inventory: bool,
    pub residual_a: bool,
    pub residual_b: bool,
    pub admission_a: bool,
    pub admission_b: bool,
}
impl Default for ComparisonEligibility {
    fn default() -> Self {
        Self {
            declaration: true,
            branch: true,
            phase_matching: true,
            inventory: true,
            residual_a: true,
            residual_b: true,
            admission_a: true,
            admission_b: true,
        }
    }
}
impl ComparisonEligibility {
    pub fn valid(self) -> bool {
        self.declaration
            && self.branch
            && self.phase_matching
            && self.inventory
            && self.residual_a
            && self.residual_b
            && self.admission_a
            && self.admission_b
    }
}
#[derive(Clone, Debug)]
pub struct EquilibriumComparison {
    pub judgment: &'static str,
    pub cause: &'static str,
    pub difference: f64,
    pub chart_difference: f64,
    pub radius_sum: f64,
}
#[allow(clippy::too_many_arguments)]
pub fn compare_equilibrium_quantity(
    quantity: Quantity,
    a: f64,
    b: f64,
    allowance: f64,
    ea: &NumericalEstimate,
    eb: &NumericalEstimate,
    eligibility: ComparisonEligibility,
    mode: ComparisonMode,
) -> EquilibriumComparison {
    let difference = (a - b).abs();
    let mut out = EquilibriumComparison {
        difference,
        chart_difference: 0.,
        radius_sum: 0.,
        judgment: "failed",
        cause: "",
    };
    let usable = |e: &NumericalEstimate| {
        e.available
            && e.resolved
            && e.absolute.is_finite()
            && e.chart.is_finite()
            && e.absolute >= 0.
            && e.chart >= 0.
    };
    out.cause = if !a.is_finite() || !b.is_finite() || !allowance.is_finite() || allowance < 0. {
        "nonfinite_operand"
    } else if quantity == Quantity::Positive && (a <= 0. || b <= 0.) {
        "positive_domain"
    } else {
        out.chart_difference = if quantity == Quantity::Positive {
            let rel = (a - b) / b;
            if rel.abs() < LOG_RATIO_NEAR_UNITY.value {
                rel.ln_1p().abs()
            } else {
                (a.ln() - b.ln()).abs()
            }
        } else {
            difference
        };
        if !eligibility.valid() {
            "prerequisite"
        } else if difference <= allowance {
            out.judgment = "ordinary";
            "ordinary_allowance"
        } else if mode == ComparisonMode::Strict {
            "strict_comparison"
        } else if !usable(ea) || !usable(eb) {
            "unavailable_or_unresolved"
        } else if ea.absolute <= allowance && eb.absolute <= allowance {
            "ordinary_achievable"
        } else {
            out.radius_sum = if quantity == Quantity::Linear {
                ea.absolute + eb.absolute
            } else {
                ea.chart + eb.chart
            };
            if !out.radius_sum.is_finite() {
                "nonfinite_sum"
            } else if out.chart_difference <= out.radius_sum {
                out.judgment = "estimated_error";
                "consistent_within_estimated_numerical_error"
            } else {
                "outside_estimates"
            }
        }
    };
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn chart_and_prerequisites() {
        let e = NumericalEstimate {
            absolute: 1.,
            chart: 0.01,
            available: true,
            resolved: true,
            cause: String::new(),
        };
        let compare = |q, b, valid| {
            compare_equilibrium_quantity(
                q,
                100.,
                b,
                0.,
                &e,
                &e,
                ComparisonEligibility {
                    branch: valid,
                    ..Default::default()
                },
                ComparisonMode::EstimatedError,
            )
        };
        assert_eq!(
            compare(Quantity::Positive, 102., true).judgment,
            "estimated_error"
        );
        assert_eq!(
            compare(Quantity::LogPositive, 102., true).cause,
            "outside_estimates"
        );
        assert_eq!(compare(Quantity::Linear, 100., false).cause, "prerequisite");
        assert_eq!(
            compare(Quantity::Positive, 0., true).cause,
            "positive_domain"
        );
    }
}
