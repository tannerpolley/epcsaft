use super::*;
#[derive(Clone, Debug)]
pub(super) struct Node {
    pub r: Vector,
    pub w: f64,
    pub g: Vector,
    pub h: Matrix,
    pub dw: Vector,
}
pub(super) struct Field<'a> {
    model: &'a HelmholtzModel,
    t: f64,
    ws: Workspace,
    p: f64,
    pub scale: f64,
    pub ids: Vec<usize>,
    pub ends: Vec<Node>,
    mu: Vector,
    directions: &'a [Direction],
    dmu: Vec<Vector>,
}
impl<'a> Field<'a> {
    pub fn new(
        model: &'a HelmholtzModel,
        t: f64,
        p: f64,
        ends: [Endpoint; 2],
        directions: &'a [Direction],
        out: &mut Interface,
    ) -> Result<Self> {
        let z = &model.parameters().fixed.charge_number;
        if !(p > 0. && t > 0. && p.is_finite() && t.is_finite()) {
            return Err(Invalid("positive bulk temperature and pressure required"));
        }
        let scale = ends[0].density.max(ends[1].density);
        for end in &ends {
            model.validate_composition(&end.composition)?;
            if !(end.density > 0. && end.density.is_finite()) {
                return Err(Invalid("missing endpoint"));
            }
        }
        let mut ids = vec![];
        for (i, &charge) in z.iter().enumerate() {
            let occupied = ends.each_ref().map(|e| e.composition[i] > 0.);
            if occupied[0] != occupied[1] {
                return Err(Invalid("one-sided support"));
            }
            if occupied[0] {
                if charge != 0 {
                    return Err(Invalid("charged interface"));
                }
                ids.push(i);
            }
        }
        for d in directions {
            if d.parameters.len() != model.active_parameters().len()
                || d.parameters
                    .iter()
                    .chain(&d.density)
                    .chain([&d.temperature, &d.pressure])
                    .any(|v| !v.is_finite())
            {
                return Err(Invalid("invalid endpoint direction"));
            }
        }
        out.support = ids.clone();
        out.endpoints = ends
            .each_ref()
            .map(|e| ids.iter().map(|&i| e.density * e.composition[i]).collect());
        if peak(&diff(&out.endpoints[0], &out.endpoints[1])) <= f64::EPSILON.sqrt() * scale {
            return Err(Invalid("coalesced endpoints"));
        }
        let mut field = Self {
            model,
            t,
            ws: Workspace::default(),
            p: p / (R * t * scale),
            scale,
            ids,
            ends: vec![],
            mu: vec![],
            directions,
            dmu: vec![],
        };
        let mut tangents = vec![];
        let diag = &mut out.diagnostics;
        for (k, end) in ends.iter().enumerate() {
            let r: Vector = out.endpoints[k].iter().map(|v| v / scale).collect();
            let (node, mut dmu) = field.raw(&r, true)?;
            stable(&node.h)?;
            let pressure = dot(&node.g, &r) - node.w;
            diag.bulk_pressure_error[k] = (pressure - field.p) * scale * R * t;
            for (j, d) in directions.iter().enumerate() {
                let dr = d.motion(k, end, scale, &field.ids)?;
                dmu[j] = add(&dmu[j], 1., &node.h.apply(&dr));
            }
            tangents.push(dmu);
            field.ends.push(node);
        }
        let [a, b] = [&field.ends[0], &field.ends[1]];
        diag.bulk_mu_error = peak(&diff(&a.g, &b.g));
        field.mu = add(&a.g, 0.5, &diff(&b.g, &a.g));
        for (k, node) in field.ends.iter_mut().enumerate() {
            node.w += field.p - dot(&node.r, &field.mu);
            diag.bulk_energy_error[k] = node.w;
            node.g = diff(&node.g, &field.mu);
        }
        // A pressure obtained by subtracting liquid free energies carries a
        // cancellation floor even at low saturation pressure.
        let floor = CANCELLATION_FLOOR * scale * R * t * (1. + peak(&field.mu));
        if diag.bulk_mu_error > EQUILIBRIUM_ROW_RESIDUAL.value
            || peak(&diag.bulk_pressure_error) > EQUILIBRIUM_ROW_RESIDUAL.value * p + floor
            || peak(&diag.bulk_energy_error) > EQUILIBRIUM_ROW_RESIDUAL.value
        {
            return Err(Unresolved(format!(
                "bulk mismatch: dmu/RT={}, dP (Pa)={:?}, W/RT/rho*={:?}",
                diag.bulk_mu_error, diag.bulk_pressure_error, diag.bulk_energy_error
            )));
        }
        for (j, d) in directions.iter().enumerate() {
            let (u, v) = (&tangents[0][j], &tangents[1][j]);
            let mut error = peak(&diff(u, v));
            for (k, end) in field.ends.iter_mut().enumerate() {
                end.dw[j] += d.pressure / (R * t * scale) - dot(&end.r, &tangents[k][j]);
                error = error.max(end.dw[j].abs());
            }
            diag.tangent_mismatch.push(error);
            if !error.is_finite()
                || error > EQUILIBRIUM_ROW_RESIDUAL.value * peak(u).max(peak(v)).max(1.)
            {
                return Err(Unresolved(format!("endpoint tangent mismatch {error}")));
            }
            field.dmu.push(add(u, 0.5, &diff(v, u)));
        }
        Ok(field)
    }
    // f, mu and H at fixed unit volume, before subtraction of the common tangent.
    fn raw(&mut self, r: &[f64], endpoint: bool) -> Result<(Node, Vec<Vector>)> {
        let mut amounts = vec![0.; self.model.parameters().fixed.charge_number.len()];
        for (&i, &v) in self.ids.iter().zip(r) {
            if !(v > 0. && v.is_finite()) {
                return Err(Invalid("nonpositive partial density"));
            }
            amounts[i] = self.scale * v;
        }
        let order = if self.directions.is_empty() {
            DerivativeOrder::IsothermalPhaseHessian
        } else {
            DerivativeOrder::PhaseParameterHessian
        };
        let e = self
            .model
            .evaluate_point(&mut self.ws, self.t, 1., &amounts, order)?;
        let width = e.gradient.len();
        let n = r.len();
        let mut f = e.value / self.scale;
        let mut mu = vec![];
        for (&i, &v) in self.ids.iter().zip(r) {
            let log = amounts[i].ln();
            f += v * (log - 1.);
            mu.push(e.gradient[i + 2] + log);
        }
        let h = Matrix::from_fn(n, n, |i, j| {
            self.scale * e.hessian[(self.ids[i] + 2) * width + self.ids[j] + 2]
                + if i == j { 1. / r[i] } else { 0. }
        })
        .symmetric_part();
        let mut df = vec![];
        let mut dmu = vec![];
        for d in self.directions {
            let direct = |row: &[f64]| {
                d.temperature * row[0] + dot(&row[amounts.len() + 2..], &d.parameters)
            };
            df.push(f * d.temperature / self.t + direct(&e.gradient) / self.scale);
            if endpoint {
                dmu.push(
                    self.ids
                        .iter()
                        .enumerate()
                        .map(|(j, i)| {
                            mu[j] * d.temperature / self.t
                                + direct(&e.hessian[(i + 2) * width..(i + 3) * width])
                        })
                        .collect(),
                );
            }
        }
        Ok((
            Node {
                r: r.to_vec(),
                w: f,
                g: mu,
                h,
                dw: df,
            },
            dmu,
        ))
    }
    pub fn at(&mut self, r: &[f64]) -> Result<Node> {
        let (mut node, _) = self.raw(r, false)?;
        node.g = diff(&node.g, &self.mu);
        node.w += self.p - dot(&self.mu, r);
        for (j, w) in node.dw.iter_mut().enumerate() {
            *w += self.directions[j].pressure / (R * self.t * self.scale) - dot(&self.dmu[j], r)
        }
        let k = usize::from(peak(&diff(r, &self.ends[1].r)) < peak(&diff(r, &self.ends[0].r)));
        let dr = diff(r, &self.ends[k].r);
        if node.w.abs() < f64::EPSILON.sqrt() && peak(&dr) < f64::EPSILON.sqrt().sqrt().sqrt() {
            // Integral remainder on the nearest tangent. Keep measured bulk offsets
            // separately in diagnostics when the tail is below the subtraction floor.
            let mid = add(&self.ends[k].r, 0.5, &dr);
            let h = self.raw(&mid, false)?.0.h;
            let end = &self.ends[k];
            let remainder = (quadratic(&end.h, &dr) + 2. * quadratic(&h, &dr)) / 6.;
            node.w = remainder + dot(&end.g, &dr);
        }
        Ok(node)
    }
}

/// Fixed-volume local potential. Manufactured wells exercise the same continuation
/// and discretization as the EOS, including the off-grid evaluations.
pub(super) trait Potential {
    fn ends(&self) -> &[Node];
    fn at(&mut self, r: &[f64]) -> Result<Node>;
}
impl Potential for Field<'_> {
    fn ends(&self) -> &[Node] {
        &self.ends
    }
    fn at(&mut self, r: &[f64]) -> Result<Node> {
        self.at(r)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::surface::{ParameterDocument, ParameterEntry, build_parameters};
    #[test]
    fn fixed_volume_hessian_and_linear_gauge() {
        let mut doc = ParameterDocument {
            component_ids: vec!["a".into(), "b".into()],
            base_choice: "pc-saft".into(),
            association_choice: "none".into(),
            electrolyte_choice: "none".into(),
            polar_choice: "none".into(),
            permittivity_choice: "none".into(),
            ..Default::default()
        };
        for i in 0..2 {
            for (field, magnitude, unit) in [
                ("charge_number", 0., "elementary-charge"),
                ("segment_count", [1., 2.][i], "dimensionless"),
                ("sigma_constant", [3.2, 3.7][i], "angstrom"),
                ("dispersion_energy_over_k", [150., 200.][i], "kelvin"),
                ("molar_mass", [18., 42.][i], "gram / mole"),
            ] {
                doc.entries.push(ParameterEntry {
                    field: field.into(),
                    identity: format!("{i}/{field}"),
                    index: vec![i],
                    magnitude,
                    unit: unit.into(),
                });
            }
        }
        doc.entries.push(ParameterEntry {
            field: "k_ij".into(),
            identity: "a/b".into(),
            index: vec![0, 1],
            magnitude: 0.02,
            unit: "dimensionless".into(),
        });
        let model = HelmholtzModel::new(build_parameters(&doc).unwrap(), vec![]).unwrap();
        let mut f = Field {
            model: &model,
            t: 300.,
            ws: Workspace::default(),
            p: 0.,
            scale: 5000.,
            ids: vec![0, 1],
            ends: vec![],
            mu: vec![],
            directions: &[],
            dmu: vec![],
        };
        let r = [0.28, 0.56];
        let x = f.raw(&r, false).unwrap().0;
        for i in 0..2 {
            let mut errors = vec![];
            for step in [1e-3, 5e-4, 2.5e-4] {
                let mut delta = [0.; 2];
                delta[i] = step;
                let lo = f.raw(&diff(&r, &delta), false).unwrap().0;
                let hi = f.raw(&add(&r, 1., &delta), false).unwrap().0;
                let mut error = ((hi.w - lo.w) / (2. * step) - x.g[i]).abs();
                for j in 0..2 {
                    error = error.max(((hi.g[j] - lo.g[j]) / (2. * step) - x.h[(i, j)]).abs())
                }
                errors.push(error);
            }
            assert!(errors[2] < errors[0] / 12. && errors[2] < 1e-5);
        }
        let y = f.raw(&[0.3, 0.4], false).unwrap().0;
        let gauge = [-6.1, 4.8];
        let w = x.w - y.w - dot(&y.g, &diff(&x.r, &y.r));
        let shifted = (x.w + dot(&gauge, &x.r))
            - (y.w + dot(&gauge, &y.r))
            - dot(&add(&y.g, 1., &gauge), &diff(&x.r, &y.r));
        assert!((shifted - w).abs() < 1e-12);
    }
}
