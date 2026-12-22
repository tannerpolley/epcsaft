use super::*;
use epcsaft_core::parameters::PropertyForm::*;

impl Path<'_> {
    pub(super) fn transport(&self, o: PropertyObservable, i: Option<usize>) -> Value {
        let issue = |cause: crate::transport::Issue| {
            let (status, message) = cause.describe();
            self.transport_issue.set(Some((Some(cause), message)));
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
            .inspect(|_| {
                for (j, x) in self.x.iter().enumerate() {
                    if !x.lanes().iter().any(|&v| v != 0.) {
                        continue;
                    }
                    let Some(row) = crate::transport::row(&p, o, j) else {
                        continue;
                    };
                    let [t_min, t_max, p_min, p_max] = row.bounds;
                    let t = self.t.center();
                    if t_min.is_some_and(|v| t < v) || t_max.is_some_and(|v| t > v) {
                        self.transport_issue
                            .set(Some((None, "temperature outside transport domain")));
                    } else if (p_min.is_some() || p_max.is_some())
                        && self
                            .target
                            .map_or_else(|| self.eos_pressure(), Ok)
                            .is_ok_and(|a| {
                                p_min.is_some_and(|v| a.center() < v)
                                    || p_max.is_some_and(|v| a.center() > v)
                            })
                    {
                        self.transport_issue
                            .set(Some((None, "pressure outside transport domain")));
                    }
                }
            })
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
