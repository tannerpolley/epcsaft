#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Key {
    pub case: &'static str,
    pub observable: &'static str,
    pub order: u8,
    pub indices: &'static str,
    pub unit: &'static str,
}

#[derive(Clone, Copy, Debug)]
pub struct Row {
    pub key: Key,
    pub value: Option<f64>,
    pub cause: &'static str,
}

#[derive(Debug, PartialEq)]
pub enum Disposition {
    Pass,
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
    pub estimates: Option<(f64, f64)>,
    pub disposition: Disposition,
    pub cause: &'static str,
}

// Natural scales are declared by physical identity before observing the values.
// Estimates are independent absolute replay changes in this row's units.
pub fn compare(
    reference: Option<Row>,
    candidate: Row,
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
        estimates,
        disposition: Undecided,
        cause: "missing_reference",
    };
    let Some(row) = reference else { return result };
    result.disposition = Fail;
    if row.key != candidate.key
        || row.cause != candidate.cause
        || row.value.is_some() != candidate.value.is_some()
    {
        result.cause = "metadata_mismatch";
        return result;
    }
    let (Some(a), Some(b)) = (row.value, candidate.value) else {
        result.disposition = Undecided;
        result.cause = row.cause;
        return result;
    };
    let scale = natural_scale.unwrap_or_else(|| a.abs().max(b.abs()));
    if !a.is_finite() || !b.is_finite() || !scale.is_finite() || scale < 0.0 {
        result.cause = "invalid_operand_or_scale";
        return result;
    }
    // Both the absolute coefficient and relative tolerance are 1e-12 in #610.
    let limit = 1e-12 * scale;
    let difference = (a - b).abs();
    result.scale = Some(scale);
    result.limit = Some(limit);
    result.difference = Some(difference);
    result.cause = "-";
    if difference <= limit {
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

    fn row(value: f64, order: u8) -> Row {
        let mut row = CASES[0].candidate(1.0);
        row.key.order = order;
        row.value = Some(value);
        row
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
        assert_eq!(compare(zero, small, None, None).disposition, Fail);
        assert_eq!(compare(zero, small, Some(2.), None).disposition, Pass);
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(compare(zero, row(bad, 0), None, None).disposition, Fail);
            assert_eq!(
                compare(Some(row(bad, 0)), small, None, None).disposition,
                Fail
            );
            assert_eq!(compare(zero, small, Some(bad), None).disposition, Fail);
        }
    }

    #[test]
    fn rounding_requires_matching_rows_and_bounded_evidence() {
        let bounds = Some((2e-12, 2e-12));
        for order in [3, 4, 5, 6] {
            let a = Some(row(1., order));
            let b = row(1. + 3e-12, order);
            assert_eq!(
                compare(a, b, None, bounds).disposition,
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
                assert_eq!(compare(a, b, None, insufficient).disposition, Fail);
            }
            for mismatch in [
                Row { value: None, ..b },
                Row {
                    cause: "unavailable",
                    ..b
                },
                Row {
                    key: Key {
                        unit: "bar",
                        ..b.key
                    },
                    ..b
                },
            ] {
                assert_eq!(compare(a, mismatch, None, bounds).disposition, Fail);
            }
        }
    }
}
