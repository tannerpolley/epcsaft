use epcsaft_core::{Scalar, WiderFloat};
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Key {
    pub case: String,
    pub observable: String,
    pub order: u8,
    pub indices: String,
    pub unit: String,
}

#[derive(Clone, Debug)]
pub struct Row {
    pub key: Key,
    pub value: Option<f64>,
    pub cause: String,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Mode {
    ExactBits,
    Relative1e12,
}

#[derive(Clone, Debug)]
pub struct Expected {
    pub candidate: Row,
    pub mode: Mode,
    pub natural_scale: Option<f64>,
    /// Independent replays in this batch, mapped back to the same observable and labels.
    pub replays: Vec<Key>,
    // Wider replay and candidate-independent absolute cancellation budget.
    wider: Option<(WiderFloat, f64)>,
}
impl Expected {
    pub(crate) fn set_wider_replay(&mut self, value: WiderFloat, scale: WiderFloat) {
        let budget = scale * WiderFloat::from_f64(32.0 * f64::EPSILON);
        self.wider = budget.checked_f64().ok().map(|b| (value, b));
    }
    pub fn new(candidate: Row, mode: Mode) -> Self {
        Self {
            candidate,
            mode,
            natural_scale: None,
            replays: Vec::new(),
            wider: None,
        }
    }
}
#[derive(Debug, PartialEq)]
pub enum Disposition {
    Pass,
    MatchedRefusal,
    PassRoundingNoise,
    Fail,
    Undecided,
}

#[derive(Debug)]
pub struct Comparison {
    pub candidate: Row,
    pub reference: Option<Row>,
    pub scale: Option<f64>,
    pub limit: Option<f64>,
    pub difference: Option<f64>,
    pub wider: Option<f64>,
    pub cancellation_budget: Option<f64>,
    pub estimates: Option<(f64, f64)>,
    pub disposition: Disposition,
    pub cause: &'static str,
}

pub(crate) fn compare_expected(
    reference: Option<Row>,
    expected: &Expected,
    estimates: Option<(f64, f64)>,
) -> Comparison {
    let mut result = compare(
        reference,
        expected.candidate.clone(),
        expected.mode,
        expected.natural_scale,
        estimates,
    );
    if let Some((wide, budget)) = expected.wider
        && expected.mode == Mode::Relative1e12
        && expected.candidate.key.order < 4
        && let Some(a) = result.reference.as_ref().and_then(|r| r.value)
        && let (Some(limit), Some(diff)) = (result.limit, result.difference)
    {
        let Ok(error) = (WiderFloat::from_f64(a) - wide).checked_f64() else {
            return result;
        };
        let Some(b) = result.candidate.value else {
            return result;
        };
        let Ok(candidate_error) = (WiderFloat::from_f64(b) - wide).checked_f64() else {
            return result;
        };
        let cpp = error.abs();
        let rust = candidate_error.abs();
        result.wider = wide.checked_f64().ok();
        result.cancellation_budget = Some(budget);
        result.estimates = Some((cpp, rust));
        if result.disposition == Disposition::Fail
            && budget.is_finite()
            && budget > 0.
            && cpp.is_finite()
            && rust.is_finite()
            && cpp.max(rust) > limit
            && cpp <= budget
            && rust <= budget
            && (cpp + rust).is_finite()
            && diff <= cpp + rust
        {
            result.disposition = Disposition::PassRoundingNoise;
            result.cause = "wider_cancellation";
        }
    }
    result
}

// Natural scales are declared by physical identity before observing the values.
// Estimates are independent absolute replay changes in this row's units.
pub fn compare(
    reference: Option<Row>,
    candidate: Row,
    mode: Mode,
    natural_scale: Option<f64>,
    estimates: Option<(f64, f64)>,
) -> Comparison {
    use Disposition::*;
    let mut result = Comparison {
        candidate,
        reference,
        scale: None,
        limit: None,
        difference: None,
        wider: None,
        cancellation_budget: None,
        estimates,
        disposition: Undecided,
        cause: "missing_reference",
    };
    let candidate = &result.candidate;
    let Some(row) = &result.reference else {
        return result;
    };
    result.disposition = Fail;
    if row.key != candidate.key
        || row.cause != candidate.cause
        || row.value.is_some() != candidate.value.is_some()
    {
        result.cause = "metadata_mismatch";
        return result;
    }
    let (Some(a), Some(b)) = (row.value, candidate.value) else {
        result.disposition = MatchedRefusal;
        result.cause = "matched_refusal";
        return result;
    };
    let scale = natural_scale.unwrap_or_else(|| a.abs().max(b.abs()));
    if !a.is_finite() || !b.is_finite() || !scale.is_finite() || scale < 0.0 {
        result.cause = "invalid_operand_or_scale";
        return result;
    }
    // Both the absolute coefficient and relative tolerance are 1e-12 in #610.
    let limit = if mode == Mode::ExactBits {
        0.
    } else {
        1e-12 * scale
    };
    let difference = (a - b).abs();
    result.scale = Some(scale);
    result.limit = Some(limit);
    result.difference = Some(difference);
    result.cause = "-";
    if mode == Mode::ExactBits {
        if a.to_bits() == b.to_bits() {
            result.disposition = Pass;
        } else {
            result.cause = "bits_mismatch";
        }
    } else if difference <= limit {
        result.disposition = Pass;
    } else if matches!(row.key.order, 4 | 5)
        && let Some((cpp, rust)) = estimates
        && cpp >= 0.0
        && rust >= 0.0
        && (cpp + rust).is_finite()
        && difference <= cpp + rust
    {
        result.disposition = PassRoundingNoise;
    } else {
        result.cause = "outside_limit";
    }
    result
}

#[cfg(test)]
mod tests {
    use super::{Disposition::*, *};
    use crate::CASES;
    fn compare(
        a: Option<Row>,
        b: Row,
        scale: Option<f64>,
        bounds: Option<(f64, f64)>,
    ) -> Comparison {
        super::compare(a, b, Mode::Relative1e12, scale, bounds)
    }
    #[test]
    fn exact_bits_never_use_rounding() {
        assert_eq!(
            super::compare(
                Some(row(0., 4)),
                row(-0., 4),
                Mode::ExactBits,
                None,
                Some((1., 1.))
            )
            .disposition,
            Fail
        );
    }

    fn row(value: f64, order: u8) -> Row {
        let mut row = CASES[0].candidate(1.0);
        row.key.order = order;
        row.value = Some(value);
        row
    }

    #[test]
    fn refusals_require_the_same_cause() {
        let mut a = row(0., 5);
        a.value = None;
        a.cause = "domain".into();
        let mut b = a.clone();
        assert_eq!(
            compare(Some(a.clone()), b.clone(), None, None).disposition,
            MatchedRefusal
        );
        b.cause = "residual_range".into();
        assert_eq!(compare(Some(a), b, None, None).disposition, Fail);
    }

    #[test]
    fn strict_and_natural_scales() {
        for (delta, expected) in [(3e-13, Pass), (3e-12, Fail)] {
            assert_eq!(
                compare(Some(row(1., 0)), row(1. + delta, 0), None, None).disposition,
                expected
            );
        }
        let zero = Some(row(0., 0));
        let small = row(2e-12, 0);
        assert_eq!(
            compare(zero.clone(), small.clone(), None, None).disposition,
            Fail
        );
        assert_eq!(
            compare(zero.clone(), small.clone(), Some(2.), None).disposition,
            Pass
        );
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(
                compare(zero.clone(), row(bad, 0), None, None).disposition,
                Fail
            );
            assert_eq!(
                compare(Some(row(bad, 0)), small.clone(), None, None).disposition,
                Fail
            );
            assert_eq!(
                compare(zero.clone(), small.clone(), Some(bad), None).disposition,
                Fail
            );
        }
    }

    #[test]
    fn rounding_requires_matching_rows_and_bounded_evidence() {
        let bounds = Some((2e-12, 2e-12));
        for order in [3, 4, 5, 6] {
            let a = Some(row(1., order));
            let b = row(1. + 3e-12, order);
            assert_eq!(
                compare(a.clone(), b.clone(), None, bounds).disposition,
                if matches!(order, 4 | 5) {
                    PassRoundingNoise
                } else {
                    Fail
                }
            );
            for insufficient in [
                None,
                Some((1e-12, 1e-12)),
                Some((f64::INFINITY, 0.)),
                Some((0., f64::NAN)),
            ] {
                assert_eq!(
                    compare(a.clone(), b.clone(), None, insufficient).disposition,
                    Fail
                );
            }
            for mismatch in [
                Row {
                    value: None,
                    ..b.clone()
                },
                Row {
                    cause: "unavailable".into(),
                    ..b.clone()
                },
                Row {
                    key: Key {
                        unit: "bar".into(),
                        ..b.key.clone()
                    },
                    ..b.clone()
                },
            ] {
                assert_eq!(compare(a.clone(), mismatch, None, bounds).disposition, Fail);
            }
        }
    }
}
