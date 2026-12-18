use crate::stage2::rows::Rows;
use epcsaft_core::convergence::Convergence;
use epcsaft_fit::api::NativeTrialFailure;

impl Rows<'_> {
    /// Physical scale for a declared zero (never inferred from the discrepancy).
    pub(super) fn zero_scale(&mut self, scale: f64) {
        self.1.last_mut().unwrap().natural_scale = Some(scale);
    }
    pub(super) fn solver(&mut self, k: &str, value: &str) {
        self.chunks(
            k,
            match value {
                "Success" => "SUCCESS",
                "SolveSucceeded" => "Solve_Succeeded",
                other => other,
            },
        )
    }
    pub(super) fn number(&mut self, k: &str, x: impl Into<Option<f64>>, unit: &str) {
        self.scalar(k, x.into(), unit, "not_evaluated", 0)
    }
    pub(super) fn scalar(&mut self, k: &str, x: Option<f64>, unit: &str, cause: &str, order: u8) {
        let why = match x {
            Some(v) if v.is_nan() => "nan",
            Some(f64::INFINITY) => "positive_infinity",
            Some(f64::NEG_INFINITY) => "negative_infinity",
            _ => cause,
        };
        self.add(k, order, unit, x.filter(|v| v.is_finite()), why)
    }
    pub(super) fn floats(&mut self, k: &str, v: &[f64]) {
        self.tag(&format!("{k}.size"), v.len());
        for (i, &x) in v.iter().enumerate() {
            self.number(&format!("{k}.{i}"), x, "1")
        }
    }
    pub(super) fn tags(&mut self, k: &str, v: &[usize]) {
        self.tag(&format!("{k}.size"), v.len());
        for (i, &x) in v.iter().enumerate() {
            self.tag(&format!("{k}.{i}"), x)
        }
    }
    pub(super) fn convergence(&mut self, k: &str, c: Option<&Convergence>, unit: &str) {
        self.tag(&format!("{k}.present"), c.is_some() as usize);
        let Some(c) = c else { return };
        self.tag(&format!("{k}.stop"), c.stop as usize);
        self.tag(&format!("{k}.limit"), c.limit as usize);
        self.chunks(&format!("{k}.cause"), &c.cause);
        self.number(&format!("{k}.residual"), c.residual, unit);
        // Each link closes a one-mole fixed feed.
        if c.stop == epcsaft_core::convergence::Stop::Converged && unit == "mol" {
            self.zero_scale(1.);
        }
        if let Some(t) = &c.criterion {
            self.number(&format!("{k}.tolerance"), t.value, unit)
        }
        self.tag(&format!("{k}.iterations"), c.iterations);
        self.tag(&format!("{k}.evaluations"), c.evaluations);
        if let Some(r) = &c.rank {
            self.tag(&format!("{k}.rank"), r.rank);
            self.tag(&format!("{k}.dimension"), r.dimension);
            self.number(&format!("{k}.threshold"), r.threshold, "1")
        }
    }
    pub(super) fn failures(&mut self, k: &str, v: &[NativeTrialFailure]) {
        self.tag(&format!("{k}failures"), v.len());
        for (i, f) in v.iter().enumerate() {
            let k = format!("{k}failure.{i}.");
            self.tag(&format!("{k}trial"), f.trial);
            self.tag(&format!("{k}observation"), f.observation);
            self.floats(&format!("{k}optimizer"), &f.optimizer);
            self.tag(&format!("{k}status"), f.status as usize);
            self.tag(&format!("{k}jacobian"), f.jacobian as usize);
            self.chunks(&format!("{k}message"), &f.message);
            self.number(&format!("{k}central"), f.central_value, "1");
            self.convergence(
                &format!("{k}first_failure"),
                f.first_numerical_failure.as_ref(),
                "1",
            );
            self.convergence(&format!("{k}convergence"), f.convergence.as_ref(), "1");
        }
    }
}
