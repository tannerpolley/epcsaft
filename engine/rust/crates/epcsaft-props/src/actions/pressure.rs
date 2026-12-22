//! Pressure is an independent coordinate. At each mask degree only the
//! linear term of the density correction is missing from the EOS pressure.
use super::*;
use crate::density::DensityError;
use epcsaft_core::convergence::{DifferenceCheck, admit_difference_parameters, difference_check};

type ReferenceValue = Result<(f64, f64), PropertyActionStatus>;

impl Path<'_> {
    fn close(&mut self, root: &DensityRoot) -> Result<f64, PropertyActionStatus> {
        if !root.regular() {
            return Err(DensityUnavailable);
        }
        let slope = root.pressure_density_derivative;
        if !positive(slope) {
            return Err(PressureSingular);
        }
        let target = self.target.unwrap();
        let center_scale = target.lanes()[0]
            .abs()
            .max((root.molar_density * R * self.t.lanes()[0]).abs());
        let mut worst = 0_f64;
        let mut scales = [0.; 16];
        for degree in 1..=self.k {
            let known = self.eos_pressure()?;
            let mut c = *self.rho.lanes();
            for (mask, rho) in c.iter_mut().enumerate().take(1 << self.k) {
                if mask.count_ones() as usize != degree {
                    continue;
                }
                let a = target.lanes()[mask];
                let b = known.lanes()[mask];
                *rho = (a - b) / slope;
                if !rho.is_finite() {
                    return Err(Nonfinite);
                }
                scales[mask] = center_scale.max(a.abs() + b.abs() + (slope * *rho).abs());
            }
            self.rho = J::from_lanes(c);
            self.cache.get_mut().clear();
        }
        // Replay the defining pressure equation with every lifted mask.
        if self.k > 0 {
            let actual = self.eos_pressure()?;
            for (mask, &scale) in scales.iter().enumerate().take(1 << self.k).skip(1) {
                let defect = (actual.lanes()[mask] - target.lanes()[mask]).abs();
                if !defect.is_finite() || !scale.is_finite() {
                    return Err(Nonfinite);
                }
                if defect != 0. {
                    worst = worst.max(defect / scale)
                }
            }
        }
        if worst > policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value {
            return Err(PressureSingular);
        }
        Ok(worst)
    }
}
impl HelmholtzModel {
    pub(crate) fn at_root(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        obs: &[PropertyObservable],
        d: &[PressureActionDirection],
        root: &DensityRoot,
    ) -> PropertyActionBatch {
        self.selected_at_root(t, p, x, obs, d, root, None, None)
    }
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn selected_at_root(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        obs: &[PropertyObservable],
        d: &[PressureActionDirection],
        root: &DensityRoot,
        components: Option<&[usize]>,
        ions: Option<IonDiffusivities<'_>>,
    ) -> PropertyActionBatch {
        // Evaluate mixed parameter columns in the same order as the ASL
        // upper triangle, then restore the caller's first-action order.
        let reversed = if let [a, b] = d
            && let ([left], [right]) = (a.parameter.as_slice(), b.parameter.as_slice())
            && let Some(i) = self
                .active_parameters()
                .iter()
                .position(|p| *p == left.coordinate)
            && self.active_parameters()[..i].contains(&right.coordinate)
        {
            Some([b.clone(), a.clone()])
        } else {
            None
        };
        let directions = reversed.as_ref().map_or(d, |pair| pair.as_slice());
        crate::with_workspace(self, |ws| {
            let workspace = RefCell::new(&mut *ws);
            let mut a = Path::new(self, t, root.molar_density, x, directions, Some(p));
            a.workspace = Some(&workspace);
            a.liquid = root.requested_branch == DensityBranch::Liquid;
            a.ions = ions;
            if root.pressure_replayed {
                a.replay = Some(root.pressure_closure.achieved_pressure_pa)
            }
            let closure = a.close(root);
            let mut out = a.batch(obs, closure.err().unwrap_or(Available), components);
            if let Ok(residual) = closure {
                out.pressure_coefficient_residual = residual;
                out.density_action = (0..d.len()).map(|j| a.rho.lanes()[1 << j]).collect();
                if reversed.is_some() {
                    out.density_action.swap(0, 1);
                }
                if d.len() >= 2 {
                    out.density_mixed_action = Some(a.rho.lanes()[(1 << d.len()) - 1])
                }
            }
            if out.density_status != Available {
                out.density_message = if root.convergence.cause.is_empty() {
                    format!("pressure chart: {:?}", out.density_status)
                } else {
                    root.convergence.cause.clone()
                };
            }
            out.density_convergence =
                (root.convergence.stop != Stop::Converged).then(|| root.convergence.clone());
            out.first_numerical_failure = root
                .first_numerical_failure
                .clone()
                .or_else(|| out.density_convergence.clone());
            out.root = Some(root.clone());
            Ok(out)
        })
        .unwrap_or_else(|e| self.resolved(t, p, x, obs, d, &Err(e.into())))
    }
    pub(crate) fn reference_column(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        d: &[PressureActionDirection],
        root: &DensityRoot,
        weights: &[f64],
    ) -> Result<f64, PropertyActionStatus> {
        self.reference_partials(t, p, x, d, root, weights)
            .map(|(mu, _)| mu)
    }
    pub(crate) fn reference_partials(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        d: &[PressureActionDirection],
        root: &DensityRoot,
        weights: &[f64],
    ) -> ReferenceValue {
        self.reference_contraction(t, p, x, d, root)?(weights)
    }

    // A pressure lift and its cached species insertions serve every reaction
    // at this center and labelled direction.
    pub(crate) fn reference_contraction<'a>(
        &'a self,
        t: f64,
        p: f64,
        x: &[f64],
        d: &[PressureActionDirection],
        root: &DensityRoot,
    ) -> Result<impl Fn(&[f64]) -> ReferenceValue + use<'a>, PropertyActionStatus> {
        let mut a = Path::new(self, t, root.molar_density, x, d, Some(p));
        a.close(root)?;
        let mask = (1 << d.len()) - 1;
        Ok(move |weights: &[f64]| {
            let mut mu = J::ZERO;
            for (i, &w) in weights.iter().enumerate().filter(|(_, w)| **w != 0.) {
                a.support(Some(i))?;
                mu += J::from_f64(w) * a.f(&[i + 2])?;
            }
            // Cancel the common density gauge before combining reaction terms.
            let v = J::ONE / a.rho;
            let value = mu.lanes()[mask] + weights.iter().sum::<f64>() * a.rho.log().lanes()[mask];
            let volume = v.lanes()[mask];
            (value.is_finite() && volume.is_finite())
                .then_some((value, volume))
                .ok_or(Nonfinite)
        })
    }
    /// Shared density center for native pressure actions and the ASL chart.
    pub fn pressure_center(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        branch: DensityBranch,
        anchor: Option<f64>,
    ) -> Result<DensityRoot, DensityError> {
        self.density_root(t, p, x, Self::pressure_request(branch, anchor))
    }
    pub(super) fn resolved(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        obs: &[PropertyObservable],
        d: &[PressureActionDirection],
        root: &Result<DensityRoot, DensityError>,
    ) -> PropertyActionBatch {
        match root {
            Ok(q) => self.at_root(t, p, x, obs, d, q),
            Err(e) => {
                let density_message = match e {
                    DensityError::DensityUnavailable(Failure::Domain(message)) => message.clone(),
                    _ => e.to_string(),
                };
                let density_convergence = match e {
                    DensityError::Structure(error) => error.first_numerical_failure.clone(),
                    DensityError::DensityUnavailable(Failure::Convergence(c)) => {
                        Some(c.as_ref().clone())
                    }
                    _ => None,
                };
                let mut first_numerical_failure = density_convergence.clone();
                if let DensityError::DensityUnavailable(failure) = e
                    && !matches!(failure, Failure::Domain(_))
                {
                    epcsaft_core::trace::retain_failure(
                        &mut first_numerical_failure,
                        failure,
                        "density closure",
                    );
                }
                first_numerical_failure.get_or_insert_with(|| {
                    epcsaft_core::convergence::refusal(
                        format!("density closure: {density_message}"),
                        epcsaft_core::convergence::WorkLimit::None,
                    )
                });
                let mut results = vec![];
                for &o in obs {
                    for Row { component: i, pair } in o.rows(x.len()) {
                        let controlled = o == Pressure;
                        results.push(PropertyActionResult {
                            observable: o,
                            component: i,
                            pair,
                            unit: dense::unit(o),
                            form: None,
                            diffusion_references: vec![],
                            diagnostic: None,
                            transport_refusal: None,
                            value: controlled.then_some(p),
                            action: (controlled && !d.is_empty())
                                .then(|| if d.len() == 1 { d[0].pressure } else { 0. }),
                            status: if controlled {
                                Available
                            } else {
                                DensityUnavailable
                            },
                            energy_order: if controlled {
                                0
                            } else {
                                d.len() + 1 + usize::from(o.kind() >= 3)
                            },
                        })
                    }
                }
                PropertyActionBatch {
                    maximum_energy_order: results
                        .iter()
                        .map(|r| r.energy_order)
                        .max()
                        .unwrap_or_default(),
                    results,
                    density_status: DensityUnavailable,
                    density_message,
                    density_convergence,
                    first_numerical_failure,
                    site_conditioning: None,
                    association_residual: None,
                    molar_density: None,
                    density_action: vec![],
                    density_mixed_action: None,
                    root: None,
                    pressure_coefficient_residual: 0.,
                }
            }
        }
    }
    pub fn pressure_actions(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        branch: DensityBranch,
        obs: &[PropertyObservable],
        d: &[PressureActionDirection],
    ) -> Result<PropertyActionBatch, Failure> {
        require(d.len() <= 3, "pressure action order")?;
        self.validate_actions(t, p, x, obs, d, false)?;
        Ok(self.resolved(
            t,
            p,
            x,
            obs,
            d,
            &self.pressure_center(t, p, x, branch, None),
        ))
    }
    pub fn pressure_actions_at_root(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        obs: &[PropertyObservable],
        d: &[PressureActionDirection],
        root: &DensityRoot,
    ) -> Result<PropertyActionBatch, Failure> {
        require(d.len() <= 3, "pressure action order")?;
        self.validate_actions(t, p, x, obs, d, false)?;
        Ok(self.at_root(t, p, x, obs, d, root))
    }
    pub fn pressure_first_actions_at_root(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        obs: &[PropertyObservable],
        d: &[PressureActionDirection],
        root: &DensityRoot,
    ) -> Result<Vec<PropertyActionBatch>, Failure> {
        require(!d.is_empty(), "empty first directions")?;
        self.validate_actions(t, p, x, obs, d, false)?;
        Ok(d.iter()
            .map(|dir| self.at_root(t, p, x, obs, std::slice::from_ref(dir), root))
            .collect())
    }
    pub fn pressure_first_actions(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        branch: DensityBranch,
        obs: &[PropertyObservable],
        d: &[PressureActionDirection],
    ) -> Result<Vec<PropertyActionBatch>, Failure> {
        require(!d.is_empty(), "empty first directions")?;
        self.validate_actions(t, p, x, obs, d, false)?;
        let root = self.pressure_center(t, p, x, branch, None);
        Ok(d.iter()
            .map(|a| self.resolved(t, p, x, obs, std::slice::from_ref(a), &root))
            .collect())
    }
    #[allow(clippy::too_many_arguments)]
    pub fn pressure_action_difference(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        branch: DensityBranch,
        obs: &[PropertyObservable],
        d: &PressureActionDirection,
        step: f64,
        tau: f64,
        kappa: f64,
    ) -> Result<Vec<DifferenceCheck>, Failure> {
        admit_difference_parameters(step, tau, kappa)?;
        if d.parameter
            .iter()
            .any(|a| a.value.is_finite() && a.value != 0.)
            || (d.composition.len() == x.len()
                && d.composition.iter().sum::<f64>().abs()
                    > x.len() as f64
                        * f64::EPSILON
                        * d.composition.iter().map(|v| v.abs()).sum::<f64>())
        {
            return Ok(obs
                .iter()
                .map(|o| DifferenceCheck {
                    label: format!("{o:?}"),
                    status: "unsupported_direction".into(),
                    ..Default::default()
                })
                .collect());
        }
        let exact = self.pressure_actions(t, p, x, branch, obs, std::slice::from_ref(d))?;
        let mut sides = vec![];
        let mut refusal = exact
            .molar_density
            .is_none()
            .then_some(("neighbor_unavailable", exact.density_message.clone()));
        for h in [step, -step] {
            if refusal.is_some() {
                break;
            }
            let a = t + h * d.temperature;
            let b = p + h * d.pressure;
            let w = x
                .iter()
                .zip(&d.composition)
                .map(|(x, y)| x + h * y)
                .collect::<Vec<_>>();
            let root = self.pressure_center(a, b, &w, branch, exact.molar_density);
            let side = self.resolved(a, b, &w, obs, std::slice::from_ref(d), &root);
            match exact.molar_density.zip(side.molar_density) {
                None => refusal = Some(("neighbor_unavailable", side.density_message.clone())),
                Some((r, s))
                    if side.results.len() != exact.results.len()
                        || (s / r).ln().abs() > policy::DENSITY_ANCHOR_LOG_WINDOW.value =>
                {
                    refusal = Some(("branch_changed", side.density_message.clone()))
                }
                _ => {}
            }
            sides.push(side);
        }
        exact
            .results
            .iter()
            .enumerate()
            .map(|(i, r)| {
                let label = format!("{:?}{:?}", r.observable, r.component);
                if let Some((status, cause)) = &refusal {
                    return Ok(DifferenceCheck {
                        label,
                        status: (*status).into(),
                        cause: cause.clone(),
                        ..Default::default()
                    });
                }
                let plus = sides[0].results[i].value.unwrap_or(f64::NAN);
                let minus = sides[1].results[i].value.unwrap_or(f64::NAN);
                difference_check(
                    label,
                    r.action.unwrap_or(f64::NAN),
                    plus,
                    minus,
                    f64::EPSILON * plus.abs(),
                    f64::EPSILON * minus.abs(),
                    step,
                    tau,
                    kappa,
                )
            })
            .collect()
    }
}
