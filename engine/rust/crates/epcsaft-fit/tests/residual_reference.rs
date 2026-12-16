use epcsaft_fit::{
    api::{CheckMetric::*, ObservationStatus::*},
    residual::{ResidualForm::*, *},
};
use std::f64::consts::LN_10;

#[test]
fn signed_errors_and_slopes() {
    for (form, logged, y, t, s, expected, slope) in [
        (Difference, false, -2., 2., 4., -1., 0.25),
        (Difference, true, -2., -4., 2., 1., 0.5),
        (LogRatio, true, -2., 1., 0., -2., 1.),
        (LogRatio, false, 2., 2., 0., 0., 0.5),
    ] {
        let eval = |v| residual(form, logged, v, t, s).unwrap();
        assert_eq!(eval(y), expected);
        let exact = residual_slope(form, logged, y, s).unwrap();
        assert_eq!(exact, slope);
        // Binary step keeps subtraction exact on linear rows and the
        // centered log truncation below the requested derivative tolerance.
        let h = 2f64.powi(-20);
        let tolerance = 1e-12;
        assert!(((eval(y + h) - eval(y - h)) / (2. * h) - exact).abs() <= tolerance);
    }
}

#[test]
fn log_accuracy_at_both_extremes() {
    let t: f64 = 1e100;
    let y = t * (1. + 1e-12);
    let near = residual(LogRatio, false, y, t, 1.).unwrap();
    assert_eq!(near, ((y - t) / t).ln_1p());
    assert_ne!(near, y.ln() - t.ln());
    assert_eq!(
        residual(LogRatio, false, t, 1e-300, 1.),
        Ok(t.ln() - 1e-300f64.ln())
    );
    assert_eq!(residual(LogRatio, true, -2., 4., 1.), Ok(-2. - 4f64.ln()));
}

#[test]
fn checks_use_native_units_or_decades() {
    for form in [Difference, LogRatio] {
        for logged in [false, true] {
            assert_eq!(
                check_error(AbsoluteDifference, form, logged, -3., -1.),
                Some((-2., 1.))
            );
            let (e, d) = if !logged {
                (2f64.ln() - 8f64.ln(), 0.5)
            } else if form == Difference {
                (-6., 1.)
            } else {
                (2. - 8f64.ln(), 1.)
            };
            assert_eq!(
                check_error(AbsoluteLog10Ratio, form, logged, 2., 8.),
                Some((e / LN_10, d / LN_10))
            );
            for metric in [AbsoluteDifference, AbsoluteLog10Ratio] {
                assert_eq!(check_error(metric, form, logged, f64::INFINITY, 2.), None);
                assert_eq!(check_error(metric, form, logged, 2., f64::NAN), None);
            }
        }
        for bad in [0., -1.] {
            assert_eq!(check_error(AbsoluteLog10Ratio, form, false, bad, 1.), None);
            assert_eq!(check_error(AbsoluteLog10Ratio, form, false, 1., bad), None);
        }
    }
    assert_eq!(
        check_error(AbsoluteLog10Ratio, Difference, true, -3., -1.),
        Some((-2. / LN_10, 1. / LN_10))
    );
    assert_eq!(
        check_error(AbsoluteLog10Ratio, LogRatio, true, -3., -1.),
        None
    );
}

#[test]
fn invalid_declarations_and_predictions() {
    for bad in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(validate_residual_declaration(Difference, 1., bad).is_err());
        assert!(residual_slope(Difference, false, 1., bad).is_err());
        assert!(validate_residual_declaration(LogRatio, bad, 1.).is_err());
        assert!(residual(LogRatio, false, bad, 1., 1.).is_err());
    }
    assert_eq!(
        residual(LogRatio, false, 0., 1., 1.),
        Err(NonpositiveLogArgument)
    );
    assert_eq!(
        residual(LogRatio, true, -1., 0., 1.),
        Err(NonpositiveLogArgument)
    );
    assert_eq!(residual(Difference, true, f64::NAN, 0., 1.), Err(Nonfinite));
    assert_eq!(
        validate_residual_declaration(Difference, f64::INFINITY, 1.),
        Err(Nonfinite)
    );
}
