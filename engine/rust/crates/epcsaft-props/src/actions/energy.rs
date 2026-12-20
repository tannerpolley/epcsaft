//! Labelled derivatives of the extensive residual Helmholtz energy in mol.
use super::*;
use crate::{Workspace, parameters::lift, with_workspace};
use epcsaft_core::Taylor;
use epcsaft_eos::{State, association, energy};

#[derive(Clone, Debug)]
pub struct ResidualEnergyAction {
    pub action: Option<f64>,
    pub status: PropertyActionStatus,
}
#[derive(Clone, Debug)]
pub struct ResidualEnergyGradient {
    pub gradient: Vec<f64>,
    pub status: PropertyActionStatus,
}

pub fn site_conditioning(point: &[f64], amplification: f64, iterations: usize) -> NumericalRank {
    use epcsaft_core::convergence as c;
    // The native factor is published only after its full-rank pivot test.
    let n = point.len();
    let mut rank = c::NumericalRank {
        basis: "implicit_site_fractions".into(),
        rank: n,
        dimension: n,
        threshold: policy::ASSOCIATION_JACOBIAN_RANK.value * n as f64,
        ..Default::default()
    };

    c::observe_conditioning(
        &mut rank,
        c::ConditioningObservation {
            operation: "association".into(),
            norm: "pivot".into(),
            method: "rank/pivot".into(),
            point_kind: "endpoint".into(),
            cause: String::new(),
            condition: amplification,
            iteration: iterations,
            available: true,
            ..Default::default()
        },
        point,
    );
    rank
}

pub(super) fn classify(e: Failure) -> PropertyActionStatus {
    match e {
        Failure::Unavailable { cause, .. } => match cause.as_str() {
            "EnergyOrderUnavailable" => EnergyOrderUnavailable,
            "IonicInsertion" | "dry cation mixing transverse action" => IonicInsertion,
            "SupportChange" | "multiple entering carriers" => SupportChange,
            "UnlikeEnergyRoot" | "singular unlike geometric energy" => UnlikeEnergyRoot,
            "AssociationSingular" => AssociationSingular,
            "AssociationIllConditioned" => AssociationIllConditioned,
            "AssociationResidual" => AssociationResidual,
            s if s.starts_with("association_action_residual") => AssociationResidual,
            _ => CentralPropertyUnavailable,
        },
        Failure::Convergence(c) => match c.stop {
            epcsaft_core::convergence::Stop::Singular => AssociationSingular,
            epcsaft_core::convergence::Stop::IllConditioned => AssociationIllConditioned,
            epcsaft_core::convergence::Stop::Nonfinite => Nonfinite,
            _ => CentralPropertyUnavailable,
        },
        Failure::Arithmetic(_) => Nonfinite,
        _ => CentralPropertyUnavailable,
    }
}

impl HelmholtzModel {
    fn repeated_action<const N: usize>(
        &self,
        t: f64,
        v: f64,
        n: &[f64],
        direction: &[f64],
        k: usize,
        scratch: &mut epcsaft_eos::Workspace<Taylor<f64, N>>,
    ) -> Result<f64, Failure> {
        let seed = |i: usize, x| Taylor::<f64, N>::seed(x, direction[i]);
        let mut state = State::new(
            seed(0, t),
            seed(1, v),
            n.iter().enumerate().map(|(i, &a)| seed(i + 2, a)).collect(),
        );
        state.order = k;
        let theta = self
            .active_parameter_values()
            .into_iter()
            .enumerate()
            .map(|(i, a)| seed(i + n.len() + 2, a))
            .collect::<Vec<_>>();
        let p = lift(self.parameters(), self.active_parameters(), &theta);
        scratch.association.request_sweep(&p.fixed, false);
        Ok(energy(&state, &p, scratch)?.residual.derivative(k))
    }

    /// Directions are ordered (T, V, n, active coordinates). Each label appears once.
    pub fn residual_energy_action(
        &self,
        t: f64,
        v: f64,
        n: &[f64],
        d: &[Vec<f64>],
    ) -> Result<ResidualEnergyAction, Failure> {
        self.validate_point(t, v, n)?;
        require(
            !d.is_empty()
                && d.iter().all(|a| {
                    a.len() == 2 + n.len() + self.active_parameters().len()
                        && a.iter().all(|v| v.is_finite())
                }),
            "energy direction shape or values",
        )?;
        let k = d.len();
        let result = if k > 5 {
            Err(EnergyOrderUnavailable)
        } else if k >= 3 && d.iter().all(|a| a == &d[0]) {
            // Ordinary series store coefficients, not raw derivatives.
            with_workspace(self, |ws| {
                ws.counters.forward += 1;
                ws.counters.directional_paths += 1;
                ws.counters.maximum_energy_order = ws.counters.maximum_energy_order.max(k);
                if k == 3 {
                    self.repeated_action(t, v, n, &d[0], k, &mut ws.cubic)
                } else {
                    self.repeated_action(t, v, n, &d[0], k, &mut ws.taylor)
                }
            })
            .map_err(classify)
        } else {
            self.residual_contraction(t, v, n, &d.iter().map(Vec::as_slice).collect::<Vec<_>>())
                .map_err(classify)
        };
        Ok(match result {
            Ok(a) if a.is_finite() => ResidualEnergyAction {
                status: Available,
                action: Some(a),
            },
            _ => ResidualEnergyAction {
                status: result.err().unwrap_or(Nonfinite),
                action: None,
            },
        })
    }
    /// Lower triangle, in row-major order, with one to three fixed contractions.
    pub fn contracted_energy_hessian(
        &self,
        t: f64,
        v: f64,
        n: &[f64],
        fixed: &[Vec<f64>],
        axes: &[Vec<f64>],
    ) -> Result<(PropertyActionStatus, Vec<f64>), Failure> {
        require(
            (1..=3).contains(&fixed.len()),
            "energy Hessian contraction order",
        )?;
        let mut triangle = vec![];
        for (i, a) in axes.iter().enumerate() {
            for b in &axes[..=i] {
                let mut d = fixed.to_vec();
                d.extend([a.clone(), b.clone()]);
                let r = self.residual_energy_action(t, v, n, &d)?;
                let Some(x) = r.action else {
                    return Ok((r.status, vec![]));
                };
                triangle.push(x);
            }
        }
        Ok((Available, triangle))
    }
    pub fn repeated_direction_energy_gradient(
        &self,
        t: f64,
        v: f64,
        n: &[f64],
        d: &[f64],
        coordinates: &[usize],
    ) -> Result<ResidualEnergyGradient, Failure> {
        let mut gradient = vec![];
        for &i in coordinates {
            require(i < d.len(), "energy coordinate")?;
            let mut e = vec![0.; d.len()];
            e[i] = 1.;
            let r = self.residual_energy_action(t, v, n, &[d.to_vec(), d.to_vec(), e])?;
            let Some(a) = r.action else {
                return Ok(ResidualEnergyGradient {
                    status: r.status,
                    gradient: vec![],
                });
            };
            gradient.push(a)
        }
        Ok(ResidualEnergyGradient {
            status: Available,
            gradient,
        })
    }
    /// Bound the energy error of each ordinary coefficient by the implicit
    /// site adjoint applied to the mass-action defects.
    pub fn residual_coefficient_errors(
        &self,
        path: &[Vec<f64>],
        sites: &[f64],
    ) -> Result<Vec<f64>, Failure> {
        let n = self.parameters().component_count();
        require((1..=4).contains(&path.len()), "coefficient order")?;
        let width = path[0].len();
        require(
            (width == n + 2 || width == n + 2 + self.active_parameters().len())
                && path
                    .iter()
                    .all(|a| a.len() == width && a.iter().all(|x| x.is_finite())),
            "coefficient path",
        )?;
        if sites.is_empty() {
            return Ok(vec![0.; path.len()]);
        }
        require(
            sites.len() == self.parameters().site_count()
                && sites
                    .iter()
                    .all(|&v| positive(v) && v <= policy::SITE_FRACTION_CEILING.value),
            "invalid site center",
        )?;
        with_workspace(self, |ws| {
            let series = |i: usize| {
                Taylor::from_coefficients(std::array::from_fn(|k| path.get(k).map_or(0., |a| a[i])))
            };
            let mut s = State::new(series(0), series(1), (2..n + 2).map(series).collect());
            s.order = path.len() - 1;
            s.regular = s
                .amounts
                .iter()
                .zip(&self.parameters().fixed.charge_number)
                .all(|(a, &z)| z == 0 || a.center() == 0.);
            let p = lift(
                self.parameters(),
                self.active_parameters(),
                &(n + 2..width).map(series).collect::<Vec<_>>(),
            );
            let w = &mut ws.taylor;
            let terms = energy(&s, &p, w)?;
            let g = &w.geometry;
            let f = &p.fixed;
            let delta = std::mem::take(&mut w.association.delta);
            let x = g.x.iter().map(|a| a.center()).collect::<Vec<_>>();
            let strength = delta.iter().map(|a| a.center()).collect::<Vec<_>>();
            let center = association::Center {
                t: g.t.center(),
                rho: g.rho.center(),
                r: g.r.center(),
                eta: g.eta.center(),
                mode: g.mode,
                x: &x,
                p: f,
                delta: &strength,
            };
            association::factor(&center, sites, &mut w.association)?;
            association::lift_sites(
                &association::Inputs::new(g, f, &delta),
                sites,
                &mut w.association,
            )?;
            let y = &w.association.sites;
            let mut rows = association::Products::default();
            association::products(g.r, &g.x, f, y, &delta, &mut rows);
            let weights = g.pathway_weights.unwrap_or([Taylor::ZERO; 2]);
            let total = s.amounts.iter().copied().fold(Taylor::ZERO, |a, b| a + b);
            let gradient = association::site_gradient(total, g.r, &g.x, f, y, &delta, weights);
            let factor = w
                .association
                .jacobian
                .as_ref()
                .ok_or(Failure::Shape("missing site factor"))?;
            let ns = sites.len();
            let allowance = rows
                .residuals
                .iter()
                .map(|a| a.center().abs())
                .fold(f64::EPSILON * ns as f64, f64::max);
            // Solve J(t)^T lambda(t) = F_y(t) coefficient by coefficient.
            // The constant Jacobian is the same factor used by the primal lift.
            let mut multipliers: Vec<Vec<f64>> = vec![];
            let mut errors = vec![];
            for k in 0..path.len() {
                let mut rhs = gradient
                    .iter()
                    .map(|v| v.coefficients()[k])
                    .collect::<Vec<_>>();
                for (j, lambda) in multipliers.iter().enumerate() {
                    for (b, v) in rhs.iter_mut().enumerate() {
                        let scale = g.r
                            * g.x[f.site_component[b] as usize]
                            * Taylor::from_f64(f64::from(f.site_multiplicity[b]));
                        *v -= lambda[b] * rows.q[b].coefficients()[k - j];
                        for (a, &l) in lambda.iter().enumerate() {
                            *v -= l * (y[a] * scale * delta[a * ns + b]).coefficients()[k - j]
                        }
                    }
                }
                multipliers.push(factor.solve_transpose(&rhs));
                let mut error = terms.residual.coefficients()[k].abs() * f64::EPSILON;
                for (j, lambda) in multipliers.iter().enumerate() {
                    for (l, r) in lambda.iter().zip(&rows.residuals) {
                        error += l.abs()
                            * (r.coefficients()[k - j].abs() + if j == k { allowance } else { 0. })
                    }
                }
                if k == 1 && f.site_pathway.is_empty() && f.site_correction.is_empty() {
                    for (a, v) in y.iter().enumerate() {
                        error += allowance
                            * (path[0][2 + f.site_component[a] as usize]
                                * f64::from(f.site_multiplicity[a])
                                * v.coefficients()[1]
                                / sites[a])
                                .abs()
                    }
                }
                if !error.is_finite() {
                    return Err(Failure::Arithmetic("nonfinite site adjoint error"));
                }
                errors.push(error)
            }
            w.association.delta = delta;
            Ok(errors)
        })
    }
}

// A path can already contain mixed density coefficients. Append independent
// partial labels above its low mask bits, then extract the labelled block.
impl Path<'_> {
    fn sweep<const N: usize>(
        &self,
        axes: &[usize],
        scratch: &mut epcsaft_eos::Workspace<Jet<f64, N>>,
        buffer: &mut Option<epcsaft_core::Parameters<Jet<f64, N>>>,
    ) -> Result<J, Failure> {
        let size = 1 << self.k;
        let seed = |i: usize, a: J| {
            let mut c = [0.; N];
            c[..size].copy_from_slice(&a.lanes()[..size]);
            for (j, &axis) in axes.iter().enumerate() {
                if i == axis {
                    c[size << j] = 1.
                }
            }
            Jet::from_lanes(c)
        };
        let mut s = State::new(
            seed(0, self.t),
            seed(1, J::ONE / self.rho),
            self.x
                .iter()
                .enumerate()
                .map(|(i, &a)| seed(i + 2, a))
                .collect(),
        );
        s.regular = self.regular;
        s.order = self.k + axes.len();
        let theta = self
            .theta
            .iter()
            .enumerate()
            .map(|(i, &a)| seed(i + self.x.len() + 2, a));
        let p = buffer.get_or_insert_with(|| crate::parameters::empty(self.model.parameters()));
        crate::parameters::lift_into(
            self.model.parameters(),
            self.model.active_parameters(),
            theta,
            p,
        );
        let capture = !p.fixed.site_component.is_empty()
            && p.fixed.site_pathway.is_empty()
            && p.fixed.site_correction.is_empty();
        if capture {
            let owner = self.model.identity();
            let v = 1. / self.rho.center();
            if let Some(token) = self.center.get() {
                scratch.association.request_energy_only(
                    owner,
                    self.t.center(),
                    v,
                    &self.amounts,
                    Some(token),
                );
            } else {
                scratch
                    .association
                    .request_capture(owner, self.t.center(), v, &self.amounts);
            }
        } else {
            scratch.association.request_sweep(&p.fixed, false);
        }
        epcsaft_eos::helmholtz::energy_ref(&s, p, scratch)?;
        let terms = scratch.last.as_deref().expect("completed energy sweep");
        if capture
            && self.center.get().is_none()
            && let Some(token) = scratch.association.accepted_center()
        {
            let _ = self.center.set(token);
        }
        let sites = &scratch.association;
        if !terms.site_fraction.is_empty()
            && let Some(factor) = &sites.jacobian
        {
            let previous = self.association_residual.get().unwrap_or_default();
            self.association_residual
                .set(Some(previous.max(sites.diagnostics.worst.normalized)));
            if !self.model.solver_options().nested_solve {
                self.site_conditioning.get_or_init(|| {
                    let point = terms
                        .site_fraction
                        .iter()
                        .map(|v| v.center())
                        .collect::<Vec<_>>();
                    Arc::new(site_conditioning(
                        &point,
                        factor.amplification,
                        sites.diagnostics.record.iterations,
                    ))
                });
            }
        }
        let f = terms.residual;
        let offset = ((1 << axes.len()) - 1) * size;
        let mut c = [0.; 16];
        c[..size].copy_from_slice(&f.lanes()[offset..offset + size]);
        Ok(J::from_lanes(c))
    }

    pub(super) fn partial(&self, axes: &[usize]) -> Result<J, PropertyActionStatus> {
        let order = self.k + axes.len();
        let evaluate = |w: &mut Workspace| {
            w.counters.forward += 1;
            w.counters.directional_paths += 1;
            w.counters.maximum_energy_order = w.counters.maximum_energy_order.max(order);
            match order {
                0 | 1 => self.sweep(axes, &mut w.first, &mut w.first_parameters),
                2 => self.sweep(axes, &mut w.second, &mut w.second_parameters),
                3 => self.sweep(axes, &mut w.third, &mut w.third_parameters),
                4 => self.sweep(axes, &mut w.fourth, &mut w.fourth_parameters),
                _ => self.sweep(axes, &mut w.fifth, &mut w.fifth_parameters),
            }
        };
        match self.workspace {
            Some(ws) => evaluate(&mut ws.borrow_mut()),
            None => with_workspace(self.model, evaluate),
        }
        .map_err(classify)
    }
}
