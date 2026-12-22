use super::*;
use epcsaft_core::parameters::PropertyForm::*;

impl Path<'_> {
    pub(super) fn transport(&self, o: PropertyObservable, i: Option<usize>) -> Value {
        let issue = |cause: crate::transport::Issue| {
            let (status, message) = cause.describe();
            self.transport_issue.set(Some(message));
            status
        };
        if !self.regular {
            return Err(issue(crate::transport::Issue::UnsupportedTransport));
        }
        if self.model.parameters().fixed.properties.rows.is_empty() {
            return Err(issue(crate::transport::Issue::MissingTransport));
        }
        self.support(None)?;
        let p = crate::parameters::lift(
            self.model.parameters(),
            self.model.active_parameters(),
            &self.theta,
        );
        crate::transport::evaluate(&p, self.t, self.rho, &self.x, self.residual(2)?, o, i)
            .map_err(issue)
    }

    pub(super) fn form(&self, o: PropertyObservable, i: Option<usize>) -> Option<&'static str> {
        if !matches!(o, Viscosity | ThermalConductivity | SelfDiffusion) {
            return None;
        }
        let i = i.or_else(|| self.amounts.iter().position(|&v| v > 0.))?;
        Some(
            match crate::transport::row(self.model.parameters(), o, i)?.form {
                MolecularCubic => "molecular_cubic",
                SegmentCubic => "segment_cubic",
                InternalSwitch => "internal_switch",
                SelfCubic => "self_cubic",
                SelfFiveTerm => "self_five_term",
                _ => return None,
            },
        )
    }
}
