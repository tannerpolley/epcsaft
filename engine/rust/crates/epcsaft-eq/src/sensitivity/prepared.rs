//! Prepared outlet and feed charts keep immutable borrows of the compilation
//! and original point. The descriptor's classification is snapshotted as well.
use super::{
    QualifiedState, SolvedStateActionBatch, SolvedStateActionDirection, SolvedStateObservable,
    actions::{Center, validate},
};
use crate::problem::{self, SolvedStateObservableKind as Kind, require};

pub(super) fn same_state(a: &QualifiedState<'_>, b: &QualifiedState<'_>) -> bool {
    std::ptr::eq(a.system, b.system)
        && a.point.len() == b.point.len()
        && a.point
            .iter()
            .zip(b.point)
            .all(|(x, y)| x.to_bits() == y.to_bits())
        && a.requested_row == b.requested_row
        && a.classified_residual_norm == b.classified_residual_norm
        && a.raw_residual_norm == b.raw_residual_norm
        && a.active_solids == b.active_solids
        && a.weak_solids == b.weak_solids
        && a.clamped_rows == b.clamped_rows
        && a.ties == b.ties
        && a.solid_calorics == b.solid_calorics
}

pub struct PreparedSensitivity<'a> {
    center: Center<'a>,
    observables: Vec<SolvedStateObservable>,
    controls: Vec<Vec<f64>>,
}
impl<'a> PreparedSensitivity<'a> {
    pub fn new(
        s: &QualifiedState<'a>,
        os: &[SolvedStateObservable],
        ds: &[SolvedStateActionDirection],
    ) -> problem::Result<Self> {
        let controls = validate(s, os, ds)?;
        let c = s.system;
        let spec = &c.inputs().specification;
        let amounts = c.solids().is_empty()
            && c.model()
                .helmholtz()
                .is_some_and(|m| m.active_parameters().is_empty())
            && os.iter().all(|o| o.kind == Kind::PhaseComponentAmount)
            && controls.iter().all(|d| {
                d[..2]
                    .iter()
                    .chain(&d[2 + c.inputs().species.len()..])
                    .all(|&v| v == 0.)
            });
        let outlets = os.iter().all(|o| {
            matches!(
                o.kind,
                Kind::PhaseEnthalpy | Kind::SolidEnthalpy | Kind::SolidSaturationIndex
            )
        });
        require(
            (amounts || outlets || c.augmented())
                && ds.len() <= 2
                && s.clamped_rows.is_empty()
                && !spec.temperature.is_free()
                && !spec.pressure.is_free()
                && spec.targets.is_empty()
                && c.condition().is_none(),
            "unsupported prepared sensitivity chart",
        )?;
        let center = Center::new(s).map_err(|e| problem::DeclaredError::RefusedOperation {
            operation: problem::RefusedOperation::SolvedStateAction,
            detail: problem::solved_state_status_name(e).into(),
        })?;
        Ok(Self {
            center,
            observables: os.to_vec(),
            controls,
        })
    }
    pub fn actions(
        &mut self,
        s: &QualifiedState<'_>,
        os: &[SolvedStateObservable],
        ds: &[SolvedStateActionDirection],
    ) -> problem::Result<SolvedStateActionBatch> {
        let controls = validate(s, os, ds)?;
        require(
            same_state(&self.center.state, s)
                && self.observables == os
                && self.controls == controls,
            "stale prepared sensitivity fingerprint",
        )?;
        Ok(self.center.evaluate(os, &controls))
    }
}
