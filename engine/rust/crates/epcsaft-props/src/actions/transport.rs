use super::*;
use crate::transport::binary;
use epcsaft_core::parameters::PropertyForm::*;

impl Path<'_> {
    pub(super) fn transport(
        &self,
        o: PropertyObservable,
        i: Option<usize>,
        pair: Option<(usize, usize)>,
    ) -> Value {
        let issue = |cause: crate::transport::Issue| {
            let (status, message) = cause.describe();
            self.transport_issue.set(Some((Some(cause), message)));
            status
        };
        if o == IndependentIonConductivity {
            let fixed = &self.model.parameters().fixed;
            if !self.liquid
                || !fixed.electrolyte_form.declared()
                || !fixed.charge_number.iter().any(|&z| z != 0)
            {
                return Err(issue(TransportIssue::UnsupportedTransport));
            }
            if self.regular && self.ionic_motion() != 0 {
                return Err(IonicInsertion);
            }
            return crate::transport::ionic::conductivity(
                self.t,
                self.rho,
                &self.x,
                &fixed.charge_number,
                self.ions,
            )
            .map_err(issue);
        }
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
        let observe = |row: &epcsaft_core::parameters::PropertyRow| {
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
        };
        let entropy = self.residual(2)?;
        if binary::selected(&p, o, i, &self.amounts) {
            let input = binary::Binary {
                model: self.model,
                p: &p,
                theta: &self.theta,
                t: self.t,
                rho: self.rho,
                x: &self.x,
                entropy,
                k: self.k,
                prepared: &self.binary,
            };
            let (value, records) = input.evaluate(i, pair, observe).map_err(issue)?;
            self.references.replace(records);
            return Ok(value);
        }
        crate::transport::evaluate(&p, self.t, self.rho, &self.x, entropy, o, i)
            .inspect(|_| {
                for (j, x) in self.x.iter().enumerate() {
                    if x.lanes().iter().any(|&v| v != 0.)
                        && let Some(row) = crate::transport::row(&p, o, j)
                    {
                        observe(row);
                    }
                }
            })
            .map_err(issue)
    }

    pub(super) fn form(&self, o: PropertyObservable, i: Option<usize>) -> Option<&'static str> {
        if binary::selected(self.model.parameters(), o, i, &self.amounts) {
            return Some("binary_entropy");
        }
        if o == IndependentIonConductivity {
            return Some("independent_ion_estimate");
        }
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
