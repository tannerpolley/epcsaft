mod redistribution;
use super::*;
use epcsaft_props::density::{DensityRequest, DensitySide, DensityStart};
use polish::Point;
pub use redistribution::Redistribution;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum TopologyEvent {
    #[default]
    None,
    PhaseDisappearance(usize),
    Coalescence(usize, usize),
    SolidChange(usize),
}
pub fn check_topology(c: &CompiledSystem, y: &[f64]) -> Result<TopologyEvent> {
    require(
        y.len() >= c.layout().primal_size(),
        "topology coordinate width",
    )?;
    if c.inputs().model.is_ideal_solution() {
        return Ok(TopologyEvent::None);
    }
    let total = if let Some(path) = &c.path {
        c.feed_total()
            + path
                .levers
                .iter()
                .enumerate()
                .map(|(i, l)| {
                    y[c.layout().column(Coordinate::Lever(i)).unwrap()]
                        * l.direction.iter().sum::<f64>()
                })
                .sum::<f64>()
    } else if c.topology().titrants.is_empty() {
        c.feed_total()
    } else {
        let xi = (0..c.topology().titrants.len())
            .map(|i| y[c.layout().column(Coordinate::Titrant(i)).unwrap()])
            .collect::<Vec<_>>();
        crate::open::affine_feed(&c.base_feed, &c.topology().titrants, &xi)?
            .iter()
            .sum()
    };
    let mut phases = vec![];
    for (p, b) in c.layout().phases().iter().enumerate() {
        if b.amount
            .is_some_and(|j| y[j] / total <= c.inputs().policy.phase_disappearance_amount)
        {
            return Ok(TopologyEvent::PhaseDisappearance(p));
        }
        let mut x = vec![0.; c.inputs().species.len()];
        for (j, &i) in b.composition.clone().zip(&c.phases()[p].support) {
            x[i] = y[j].exp()
        }
        let sum = x.iter().sum::<f64>();
        require(positive(sum), "invalid topology composition")?;
        for xi in &mut x {
            *xi /= sum
        }
        phases.push((x, y[b.volume.unwrap()]));
    }
    for (i, (x, v)) in phases.iter().enumerate() {
        for (j, (other, u)) in phases.iter().enumerate().skip(i + 1) {
            let distance = x
                .iter()
                .zip(other)
                .map(|(a, b)| (a - b).abs())
                .fold((v - u).abs(), f64::max);
            if distance <= policy::PHASE_COINCIDENCE_DISTANCE.value
                && !c.distinct_compartments(i, j, y)
            {
                return Ok(TopologyEvent::Coalescence(i, j));
            }
        }
    }
    Ok(TopologyEvent::None)
}
pub(super) fn retain(c: &CompiledSystem, p: &Point, r: &mut EquilibriumResult) {
    if r.first_numerical_failure.is_none() {
        r.first_numerical_failure =
            p.at.phases
                .iter()
                .find_map(|f| f.derivative.first_numerical_failure.clone());
    }
    r.state = Some(p.at.clone());
    r.objective = p.rows.objective;
    r.conditions.clone_from(&p.rows.conditions);
    r.raw_residuals = p.rows.values.clone();
    r.numerical_residuals = p.numerical.clone();
    r.classified_residuals = p.classified.clone();
    r.residual_norm = norm(&p.classified);
    r.floor = p.rows.floor;
    r.requested_tolerance_met = r.residual_norm <= c.inputs().policy.tolerances.row;
    r.active_solids = p.at.present.clone();
}
fn controls() -> JacobiControls {
    JacobiControls {
        tolerance: f64::EPSILON,
        max_sweeps: policy::EQUILIBRIUM_MAX_ITERATIONS.value as usize,
    }
}
fn branches(
    c: &CompiledSystem,
    at: &PhasePoint,
    start: &StartPoint,
    r: &mut EquilibriumResult,
    limits: &mut DriverLimits,
) -> Result<()> {
    let Some(m) = c
        .model()
        .helmholtz()
        .filter(|m| !m.parameters().fixed.ideal_gas)
    else {
        r.mechanical_slope_ok = true;
        return Ok(());
    };
    require(
        start.anchors.is_empty() || start.anchors.len() == at.phases.len(),
        "anchor count",
    )?;
    for (i, f) in at.phases.iter().enumerate() {
        let kind = c.phases()[i].kind;
        let policy = &c.inputs().policy;
        require(
            (policy.packing_floor..=policy.packing_ceiling).contains(&f.eta),
            "packing domain",
        )?;
        // Initial admission enforces declared labels. Anchored correctors
        // follow the previous roots and let continuation detect identity swaps.
        if start.anchors.is_empty()
            && kind == PhaseKind::Liquid
            && let Some((v, spec)) = at
                .phases
                .iter()
                .zip(c.phases())
                .find(|(other, spec)| spec.kind == PhaseKind::Vapor && f.eta <= other.eta)
        {
            use epcsaft_core::convergence::optional_number;
            return Err(DeclaredError::InvalidInput(format!(
                "declared liquid {} (packing fraction {}) is not more densely packed than declared vapor {} ({}): swapped phase labels",
                c.phases()[i].name,
                optional_number(Some(f.eta)),
                spec.name,
                optional_number(Some(v.eta))
            )));
        }
        let sum = f.composition.iter().sum::<f64>();
        let x = f.composition.iter().map(|v| v / sum).collect::<Vec<_>>();
        let rho = sum / f.volume;
        let h = &f.derivative;
        let slope = sum + f.volume.powi(2) * h.hessian[h.gradient.len() + 1];
        if !positive(slope) {
            r.unstable = slope < 0.;
            return Err(refusal(("mechanical slope / RT", i, slope / sum)));
        }
        // A trial can return to its parent on another stable root. Check
        // its reconstructed volume in the trial evaluator before scoring.
        if c.stability_trial && c.log_charge_rows().is_empty() {
            continue;
        }
        let anchor = start.anchors.get(i).copied();
        if limits.expired() || limits.remaining.evaluations == 0 {
            return Err(DeclaredError::Budget(None));
        }
        if c.path.is_some() {
            limits.evaluate()?;
        }
        let root = m
            .density_root(
                at.temperature,
                f.pressure,
                &x,
                DensityRequest {
                    branch: attempt::branch(kind),
                    start: anchor.map_or(DensityStart::Automatic, DensityStart::Anchor),
                    ..Default::default()
                },
            )
            .map_err(refusal)?;
        let reference = anchor.unwrap_or(root.molar_density);
        let window = policy::DENSITY_ANCHOR_LOG_WINDOW.value;
        require(
            root.convergence
                .criterion
                .is_some_and(|tol| root.convergence.residual <= tol.value)
                && (rho / reference).ln().abs() <= window
                && (root.molar_density / reference).ln().abs() <= window,
            "density outside anchored branch",
        )?;
        let homogeneous = c.phases().len() == 1
            && kind == PhaseKind::Liquid
            && c.inputs().species.iter().all(|s| s.charge == 0)
            && root.density_side() == DensitySide::BetweenLoops;
        if anchor.is_none()
            && !homogeneous
            && let Some(detail) = root.density_loop.density_reference_refusal(
                root.branch,
                root.molar_density,
                attempt::branch(kind),
            )
        {
            return Err(DeclaredError::InvalidInput(detail));
        }
        if c.inputs().specification.pair() == Some(FlashPair::Uv) && c.inputs().reactions.is_empty()
        {
            if c.path.is_some() {
                limits.evaluate()?;
            }
            let state = m
                .state(at.temperature, rho, &x, true, Default::default())
                .map_err(refusal)?;
            require(
                state
                    .caloric(epcsaft_props::PropertyObservable::TotalIsochoricHeatCapacity)
                    .is_some_and(positive),
                "nonpositive UV heat capacity",
            )?
        }
        if (c.path.is_some()
            || !c.inputs().specification.targets.is_empty()
            || c.phases()
                .iter()
                .any(|p| p.amount == AmountKind::Pinned(0.)))
            && c.inputs().reactions.is_empty()
            && c.inputs().species.iter().all(|s| s.charge == 0)
            && x.iter().copied().all(positive)
        {
            let spectrum =
                crate::spinodal::HelmholtzSpectrum::from_hessian(h, &x, &x, None, controls())
                    .map_err(refusal)?;
            if spectrum.lowest_eigenvalue() < -spectrum.band {
                r.unstable = true;
                return Err(refusal((
                    "local phase instability",
                    i,
                    spectrum.lowest_eigenvalue(),
                    spectrum.band,
                )));
            }
        }
    }
    r.mechanical_slope_ok = true;
    Ok(())
}
fn magnitude(a: &Matrix) -> f64 {
    crate::math::euclidean_norm((0..a.rows()).flat_map(|i| a.row(i)).copied())
}
fn reduce(h: &Matrix, a: &Matrix, amounts: Option<&mut Redistribution>) -> Result<(f64, f64)> {
    let svd = Svd::factor(a, controls()).map_err(refusal)?;
    let scale = svd.values.first().copied().unwrap_or_default();
    let rank = svd
        .values
        .iter()
        .filter(|&&v| v > scale * lu_controls(a).pivot_tolerance)
        .count();
    let n = h.rows();
    if rank == n {
        return Ok((1., 1.));
    }
    let z = &svd.v;
    let hz = Matrix::from_fn(n, n - rank, |i, j| {
        (0..n).map(|k| h[(i, k)] * z[(k, j + rank)]).sum()
    });
    let reduced = Matrix::from_fn(n - rank, n - rank, |i, j| {
        let (i, j) = (i.min(j), i.max(j));
        (0..n).map(|k| z[(k, i + rank)] * hz[(k, j)]).sum()
    });
    let (eigen, _) = symmetric_eigen(&reduced, controls()).map_err(refusal)?;
    if let Some(info) = amounts {
        info.project(z, rank, &reduced, &eigen);
    }
    Ok((
        eigen[0],
        if rank == 0 {
            1.
        } else {
            scale / svd.values[rank - 1]
        },
    ))
}
struct Curvature {
    redistribution: Option<Redistribution>,
    physical_minimum: f64,
    minimum: f64,
    band: f64,
    scale: Vec<f64>,
    magnitude: f64,
    weights: Vec<f64>,
}
fn curvature(c: &CompiledSystem, at: &PhasePoint, frozen: Option<&[f64]>) -> Result<Curvature> {
    let pair = c.inputs().specification.pair();
    let uv = pair == Some(FlashPair::Uv);
    let volume = pair.is_some_and(FlashPair::isochoric);
    // PH and PS are judged on the fixed-TP manifold. At fixed V the
    // pressure term is the Lagrange multiplier of the volume row.
    let fixed;
    let state;
    let (base, p) = if c.layout().feasibility() && !volume && c.path.is_none() {
        let mut inputs = c.inputs().clone();
        inputs.specification = Specification {
            temperature: Intensive::Fixed(at.temperature),
            pressure: Intensive::Fixed(at.pressure),
            targets: vec![],
        };
        fixed = crate::compile::compile_declared(
            c.model(),
            &crate::declared::DeclaredProblem::new(c.topology().clone(), inputs)?
                .with_solid_calorics(c.solid_calorics().to_vec())?,
        )?;
        let mut y = fixed
            .layout()
            .columns()
            .iter()
            .take(fixed.layout().primal_size())
            .map(|&col| {
                c.layout()
                    .column(col)
                    .map(|j| at.point[j])
                    .ok_or_else(|| refusal("missing physical coordinate"))
            })
            .collect::<Result<Vec<_>>>()?;
        attempt::multipliers(&fixed, &mut y)?;
        state = rows::prepare_point(
            &fixed,
            &y,
            rows::PrepareOptions {
                solid_present: Some(at.present.clone()),
                ..Default::default()
            },
        )?;
        (&fixed, &state)
    } else {
        (c, at)
    };
    let variables = base
        .layout()
        .columns()
        .iter()
        .enumerate()
        .take(base.layout().primal_size())
        .filter_map(|(i, &col)| {
            (!(volume && col == Coordinate::Pressure
                || c.path.is_some()
                    && matches!(
                        col,
                        Coordinate::Pressure | Coordinate::Temperature | Coordinate::Lever(_)
                    )))
            .then_some(i)
        })
        .collect::<Vec<_>>();
    let n = variables.len();
    let jac = rows::jacobian_at(c, at, false)?;
    let indices = c
        .layout()
        .rows()
        .iter()
        .enumerate()
        .filter_map(|(i, row)| {
            use RowKind::*;
            match row.kind {
                SolidAffinity if !at.present[row.index] => Some(i),
                EnvelopeCondition if c.path.is_some() => None,
                Enthalpy | Entropy => None,
                InternalEnergy if !uv => None,
                Volume if !volume => None,
                k if k.stationarity() => None,
                _ => Some(i),
            }
        })
        .collect::<Vec<_>>();
    let cols = variables
        .iter()
        .map(|&index| {
            c.layout()
                .column(base.layout().columns()[index])
                .ok_or_else(|| refusal("missing physical column"))
        })
        .collect::<Result<Vec<_>>>()?;
    let constraints = Matrix::from_fn(indices.len(), n, |i, j| {
        jac[indices[i] * at.point.len() + cols[j]]
    });
    let weights = base
        .layout()
        .constraint_rows()
        .map(|i| {
            let row = base.layout().rows()[i];
            match row.kind {
                RowKind::Moiety => -p.feed_total * p.point[base.layout().primal_size() + row.index],
                RowKind::Electro => {
                    -p.phases[row.phase].amount
                        * p.point[base.layout().phases()[row.phase].charge_dual.unwrap()]
                }
                _ => 0.,
            }
        })
        .collect::<Vec<_>>();
    let (objective, weighted) = if uv {
        (
            rows::entropy_hessian_at(c, at)?,
            vec![0.; at.point.len().pow(2)],
        )
    } else {
        (
            if volume || c.path.is_some() {
                rows::thermodynamic_hessian_at(base, p)?
            } else {
                rows::objective_hessian_at(base, p)?
            },
            rows::constraint_hessian_at(base, p, &weights)?,
        )
    };
    let index = |i: usize, j: usize| variables[i] * p.point.len() + variables[j];
    let mag = Matrix::from_fn(n, n, |i, j| {
        objective[index(i, j)].abs() + weighted[index(i, j)].abs()
    });
    let d = frozen.map_or_else(
        || {
            (0..n)
                .map(|i| {
                    // UV can cancel a log-composition diagonal exactly on a
                    // normalized pure phase. Its off-diagonal couplings still
                    // set a finite scale. Never magnify residual roundoff.
                    let size = if uv {
                        mag.row(i).iter().copied().fold(0., f64::max)
                    } else {
                        mag[(i, i)]
                    };
                    if size > 0. { size.sqrt().recip() } else { 1. }
                })
                .collect::<Vec<_>>()
        },
        |v| v.to_vec(),
    );
    let h = Matrix::from_fn(n, n, |i, j| {
        d[i] * (objective[index(i, j)] + weighted[index(i, j)]) * d[j]
    });
    let a = Matrix::from_fn(indices.len(), n, |i, j| constraints[(i, j)] * d[j]);
    let size = magnitude(&Matrix::from_fn(n, n, |i, j| d[i] * mag[(i, j)] * d[j]));
    let mut redistribution = if c.path.is_some() {
        Some(Redistribution::new(c, at, &variables, &d)?)
    } else {
        None
    };
    let (minimum, kappa) = reduce(&h, &a, redistribution.as_mut())?;
    let unscaled = Matrix::from_fn(n, n, |i, j| objective[index(i, j)] + weighted[index(i, j)]);
    let physical_minimum = reduce(&unscaled, &constraints, None)?.0;
    let band = f64::EPSILON * (n as f64 * size + 2. * kappa * magnitude(&h));
    Ok(Curvature {
        redistribution,
        physical_minimum,
        minimum,
        band,
        scale: d,
        magnitude: size,
        weights,
    })
}
/// Recompile the original declaration at n(xi). No target or dose appears
/// on this tangent. Keep the classified solid face and the chemical clamps.
pub(super) fn closed_system(c: &CompiledSystem, feed: &[f64]) -> Result<CompiledSystem> {
    let original = c
        .problem()
        .ok_or_else(|| refusal("missing open declaration"))?;
    let mut top = original.topology().clone();
    top.titrants.clear();
    let mut inputs = original.inputs().clone();
    inputs.feed.values = feed.to_vec();
    let fixed = crate::compile::compile_declared(
        c.model(),
        &DeclaredProblem::new(top, inputs)?.with_solid_calorics(c.solid_calorics().to_vec())?,
    )?;
    require(
        fixed.b() == c.b() && fixed.phases() == c.phases(),
        "lost support at solved titrant inventory",
    )?;
    Ok(fixed)
}
fn frozen(c: &CompiledSystem, at: &PhasePoint) -> Result<(CompiledSystem, Point)> {
    let fixed = closed_system(c, &at.feed)?;
    let y = fixed
        .layout()
        .columns()
        .iter()
        .map(|&col| {
            c.layout()
                .column(col)
                .map(|i| at.point[i])
                .ok_or_else(|| refusal("changed frozen coordinate"))
        })
        .collect::<Result<Vec<_>>>()?;
    let options = PrepareOptions {
        solid_present: Some(at.present.clone()),
        clamped_rows: at
            .clamped
            .iter()
            .enumerate()
            .filter_map(|(i, v)| v.map(|_| i))
            .collect(),
        ..Default::default()
    };
    let p = Point::new(&fixed, y, options)?;
    require(
        norm(&p.classified) <= c.inputs().policy.tolerances.row,
        "frozen inventory residual",
    )?;
    Ok((fixed, p))
}

impl EquilibriumResult {
    pub fn closed_inventory(&self) -> Result<Self> {
        let at = self
            .state
            .as_ref()
            .filter(|_| self.success && !self.compiled.topology().titrants.is_empty())
            .ok_or_else(|| refusal("expected solved titrant inventory"))?;
        let (fixed, p) = frozen(&self.compiled, at)?;
        let mut r = Self::empty(&fixed);
        retain(&fixed, &p, &mut r);
        r.success = true;
        r.converged = true;
        r.solid_candidate = self.solid_candidate.clone();
        r.mechanical_slope_ok = self.mechanical_slope_ok;
        r.reduced_hessian_ok = self.reduced_hessian_ok;
        r.reduced_hessian_minimum = self.reduced_hessian_minimum;
        r.reduced_hessian_equilibrated = self.reduced_hessian_equilibrated;
        r.reduced_hessian_band = self.reduced_hessian_band;
        Ok(r)
    }
}

// Reuse the endpoint certificate, including the correction-dependent
// uncertainty band. A missing minimum cannot resolve a coincident pair.
pub(super) fn resolved_curvature(c: &CompiledSystem, y: &[f64]) -> bool {
    let Ok(p) = Point::new(c, y.to_vec(), Default::default()) else {
        return false;
    };
    let mut r = EquilibriumResult::empty(c);
    certify(c, &p, &mut r).is_ok() && r.reduced_hessian_equilibrated.is_some()
}

fn certify(c: &CompiledSystem, p: &Point, r: &mut EquilibriumResult) -> Result<()> {
    let at = &p.at;
    // A scalar row evaluator can represent an overcomplete ionic chart.
    // Admission additionally needs independent neutral amount columns.
    if !c.augmented()
        && c.condition().is_none()
        && c.inputs().loading.is_none()
        && c.inputs().prescribed_liquid_composition.is_none()
        && !c.stability_trial
    {
        let bulk = c.layout().free_amounts().count() + at.present.iter().filter(|&&x| x).count();
        require(
            bulk <= c.layout().amount_rank()
                + c.inputs().specification.targets.len()
                + usize::from(c.path.is_some()),
            "phase count exceeds balance rank on the neutral support",
        )?;
    }
    let scale = p.scale(c);
    let width = at.point.len();
    let j = Matrix::new(width, width, rows::jacobian_at(c, at, false)?).map_err(refusal)?;
    let n = j.rows();
    let policy = sensitivity_policy(&j);
    if !c.topology().titrants.is_empty() {
        let response = closed_response(c, at, &j).map_err(|status| {
            r.response_failure = Some(status);
            refusal(("closed titrant response", status))
        })?;
        let rank = response.rank;
        r.response = Some(Arc::new(response));
        if rank < c.topology().titrants.len() {
            r.response_failure = Some(SolvedStateActionStatus::RankDeficient);
            return Err(refusal((
                "rank-deficient titrant response",
                rank,
                c.topology().titrants.len(),
            )));
        }
    }
    let required_rank = c.topology().rigid_count() > 0
        || r.active_solids.iter().any(|x| *x)
        || c.inputs().model.is_ideal_solution()
        || c.inputs().prescribed_liquid_composition.is_some()
        || !c.inputs().specification.targets.is_empty()
        || !r.clamped_species.is_empty();
    if required_rank {
        let factor = sensitivity::EquilibratedFactor::new(&j, policy).map_err(refusal)?;
        let clamps = at
            .clamped
            .iter()
            .enumerate()
            .filter_map(|(row, &col)| {
                col.map(|component| sensitivity::ClampedRow {
                    row,
                    component,
                    solvent_ratio_phase: None,
                })
            })
            .collect::<Vec<_>>();
        factor
            .probe_clamps(&clamps, c.layout().primal_size(), &scale)
            .map_err(refusal)?;
    }
    let (nj, chart) = p.numerical_jacobian(
        c,
        &(0..n).flat_map(|i| j.row(i)).copied().collect::<Vec<_>>(),
    )?;
    if !c.log_charge_rows().is_empty() {
        require(
            FullPivLU::factor(&nj, lu_controls(&nj))
                .map_err(refusal)?
                .rank()
                == n,
            "singular log-charge equations",
        )?;
    }
    let rhs = p.numerical.iter().map(|v| -v).collect::<Vec<_>>();
    if let Ok(d) = FullPivLU::factor(&nj, lu_controls(&nj)).and_then(|lu| lu.solve(&rhs)) {
        r.correction = d;
        for (v, s) in r.correction.iter_mut().zip(chart) {
            *v *= s;
        }
    }
    if c.topology().rigid_count() > 0 {
        let cur = rows::membrane::rigid_curvature(c, at)?;
        r.reduced_hessian_equilibrated = cur.minimum;
        r.reduced_hessian_band = Some(cur.band);
        if let Some(v) = cur.minimum
            && (!v.is_finite() || v <= cur.band)
        {
            r.unstable = v < -cur.band;
            return Err(refusal(("rigid projected minimum and band", v, cur.band)));
        }
        r.reduced_hessian_ok = true;
        return Ok(());
    }
    if c.path.is_some() {
        if c.inputs().prescribed_liquid_composition.is_none()
            && c.layout().section_row().is_some()
            && c.condition().is_none()
            && c.phases().iter().all(|f| f.amount == AmountKind::Free)
        {
            let bulk =
                c.layout().free_amounts().count() + at.present.iter().filter(|&&x| x).count();
            if bulk > c.layout().amount_rank() && c.inputs().specification.targets.is_empty() {
                let cur = curvature(c, at, None)?;
                r.reduced_hessian_minimum = Some(cur.physical_minimum);
                r.reduced_hessian_equilibrated = Some(cur.minimum);
                r.reduced_hessian_band = Some(cur.band);
                r.redistribution = cur.redistribution;
                r.unstable = cur.minimum < -cur.band;
                require(!r.unstable, "negative transverse curvature")?;
                require(
                    r.redistribution
                        .as_ref()
                        .is_some_and(|a| a.admitted(cur.band)),
                    "unresolved_degeneracy",
                )?;
                r.reduced_hessian_ok = true;
                return Ok(());
            }
            let fixed = c.frozen_path(at)?;
            let columns = fixed
                .layout()
                .columns()
                .iter()
                .map(|&col| {
                    c.layout()
                        .column(col)
                        .ok_or_else(|| refusal("lost physical coordinate"))
                })
                .collect::<Result<Vec<_>>>()?;
            let point = Point::new(
                &fixed,
                columns.iter().map(|&j| at.point[j]).collect(),
                Default::default(),
            )?;
            require(
                norm(&point.classified) <= c.inputs().policy.tolerances.row,
                "frozen path residual",
            )?;
            let correction = std::mem::take(&mut r.correction);
            if !correction.is_empty() {
                r.correction = columns.iter().map(|&j| correction[j]).collect();
            }
            let result = certify_minimum(&fixed, &point, r);
            r.correction = correction;
            return result;
        }
        return Ok(());
    }
    certify_minimum(c, p, r)
}
fn certify_minimum(c: &CompiledSystem, p: &Point, r: &mut EquilibriumResult) -> Result<()> {
    let at = &p.at;
    let scale = p.scale(c);
    let isochoric = c
        .inputs()
        .specification
        .pair()
        .is_some_and(FlashPair::isochoric);
    let gibbs = !c.inputs().specification.targets.is_empty() && !isochoric;
    if !c.layout().feasibility()
        || isochoric
        || (gibbs
            && c.phases().len() + at.present.iter().filter(|&&x| x).count()
                <= c.layout().amount_rank())
    {
        let cur = curvature(c, at, None)?;
        let mut band = cur.band;
        if !r.correction.is_empty() {
            let step = r
                .correction
                .iter()
                .zip(&scale)
                .take(c.layout().primal_size())
                .map(|(x, s)| x.abs() / s)
                .fold(0., f64::max);
            let moved = at
                .point
                .iter()
                .zip(&r.correction)
                .map(|(x, d)| x + d)
                .collect::<Vec<_>>();
            let weight_error = if norm(&cur.weights) > 0. {
                norm(&r.correction[c.layout().primal_size()..]) * at.feed_total / norm(&cur.weights)
            } else {
                0.
            };
            if cur.minimum.abs() <= band + cur.magnitude * (step + weight_error) {
                let next = rows::prepare_point(c, &moved, p.options())?;
                band += (cur.minimum - curvature(c, &next, Some(&cur.scale))?.minimum).abs();
            }
        }
        r.reduced_hessian_minimum = Some(cur.physical_minimum);
        r.reduced_hessian_equilibrated = Some(cur.minimum);
        r.reduced_hessian_band = Some(band);
        if !cur.minimum.is_finite() || cur.minimum <= band {
            r.unstable = cur.minimum < -band;
            return Err(refusal((
                "reduced Hessian minimum and band",
                cur.minimum,
                band,
            )));
        }
    }
    r.reduced_hessian_ok = true;
    Ok(())
}
pub(super) fn qualify(
    c: &CompiledSystem,
    p: Point,
    start: &StartPoint,
    correct: bool,
    limits: &mut DriverLimits,
    r: &mut EquilibriumResult,
) -> Result<()> {
    retain(c, &p, r);
    r.topology_event = check_topology(c, &p.at.point)?;
    if let TopologyEvent::PhaseDisappearance(i) = r.topology_event {
        let f = &p.at.phases[i];
        r.vanished_phase = Some((i, f.amount, f.composition.clone()));
    }
    if limits.expired() || limits.remaining.evaluations == 0 || limits.remaining.hessian_calls == 0
    {
        return Err(DeclaredError::Budget(
            r.optimizer_outcome.clone().map(Box::new),
        ));
    }
    // Publication spends budget, but the corrector already counted this point.
    limits.charge_publications(1);
    let p = Point::new(c, p.at.point.clone(), p.options())?;
    retain(c, &p, r);
    r.converged = correct && r.requested_tolerance_met;
    r.converged_to_floor = correct
        && !r.converged
        && r.floor.is_finite()
        && r.residual_norm <= policy::FLOOR_MARGIN.value * r.floor;
    if r.topology_event != TopologyEvent::None {
        return Err(refusal(r.topology_event));
    }
    if !correct && r.requested_tolerance_met && !c.topology().titrants.is_empty() {
        // Even an optimizer stop at a zero residual must explain a
        // nonunique dose. Do not turn a stop into an accepted endpoint.
        certify(c, &p, r)?;
    }
    if !(r.converged
        || r.converged_to_floor
            && r.optimizer_outcome
                .as_ref()
                .is_some_and(|o| o.status == Status::SolveSucceeded))
    {
        return Err(match &r.optimizer_outcome {
            Some(o)
                if o.stop == Some(Stop::WorkLimit)
                    || matches!(
                        o.status,
                        Status::MaximumIterationsExceeded
                            | Status::MaximumCpuTimeExceeded
                            | Status::MaximumWallTimeExceeded
                    ) =>
            {
                DeclaredError::Budget(Some(Box::new(o.clone())))
            }
            Some(o) => DeclaredError::NumericalStop(Box::new(o.clone())),
            None => refusal(("defining residual", r.residual_norm)),
        });
    }
    if !c.solids().is_empty() {
        let mut system =
            solids::admit_solids(c, solids::SolidRequest::PureEquilibrium).map_err(refusal)?;
        if c.path.is_some() || !c.topology().titrants.is_empty() {
            system.feed_total = p.at.feed_total;
        }
        system.update(&p.at)?;
        let base = c.layout().primal_size();
        for (i, s) in c.solids().iter().enumerate() {
            let row = system
                .row(
                    i,
                    s.column.map_or(0., |j| p.at.point[j]),
                    p.at.present[i],
                    &p.at.point[base..base + c.rank()],
                )
                .map_err(refusal)?;
            require(
                row.violation <= c.inputs().policy.tolerances.row
                    || (c.path.as_ref().is_some_and(|path| path.provisional)
                        && !p.at.present[i]
                        && row.amount_mol.abs()
                            <= p.at.feed_total * c.inputs().policy.tolerances.row),
                "solid complementarity after selection",
            )?;
        }
    }
    if let Some(x) = rows::prescribed(c, &p.at.point) {
        let tol = c.inputs().policy.tolerances.composition_sum;
        require(
            p.at.phases[0]
                .composition
                .iter()
                .zip(x)
                .all(|(a, b)| (a - b).abs() <= tol),
            "prescribed composition",
        )?;
        for f in &p.at.phases {
            require(
                f.composition
                    .iter()
                    .zip(&c.inputs().species)
                    .map(|(v, s)| v * s.charge as f64)
                    .sum::<f64>()
                    .abs()
                    <= tol,
                "prescribed charge",
            )?
        }
    }
    if c.augmented() || c.path.is_some() {
        let tol = c.inputs().policy.tolerances.row;
        for (i, f) in p.at.phases.iter().enumerate() {
            let charge: f64 = f
                .composition
                .iter()
                .zip(&c.inputs().species)
                .map(|(x, s)| x * f64::from(s.charge))
                .sum();
            if charge.abs() > tol {
                return Err(refusal(("phase charge", i, charge)));
            }
        }
        require(
            c.inputs().prescribed_liquid_composition.is_some()
                || rows::inventory_audit(c, &p.at) <= tol,
            "raw solved inventory balance",
        )?;
        for (i, t) in c.topology().titrants.iter().enumerate() {
            let xi = p.at.point[c.layout().column(Coordinate::Titrant(i)).unwrap()];
            if !(t.lower..=t.upper).contains(&xi) {
                return Err(refusal(("extent outside box", &t.name, xi)));
            }
        }
    }
    if c.path.is_some() {
        limits.evaluate()?;
        if c.condition().is_none() && c.phases().iter().all(|f| f.amount == AmountKind::Free) {
            if limits.remaining.hessian_calls == 0 {
                return Err(DeclaredError::Budget(None));
            }
            limits.charge(Work {
                hessian_calls: 1,
                ..Default::default()
            });
        }
    }
    certify(c, &p, r)?;
    let closed;
    let (physical, point) = if c.topology().titrants.is_empty() {
        (c, &p)
    } else {
        closed = frozen(c, &p.at)?;
        let open_correction = std::mem::take(&mut r.correction);
        let result = certify(&closed.0, &closed.1, r);
        r.correction = open_correction;
        result?;
        (&closed.0, &closed.1)
    };
    if let Err(e) = branches(physical, &point.at, start, r, limits) {
        r.branch_refused = !matches!(e, DeclaredError::Budget(_) | DeclaredError::DriverDefect(_));
        return Err(e);
    }
    if limits.expired() {
        return Err(DeclaredError::Budget(None));
    }
    r.success = true;
    Ok(())
}

/// Evidence for a critical or diffusive spinodal candidate. The augmented
/// evaluator supplies its exact Jacobian and rows in the compiled chart.
#[derive(Clone, Debug)]
pub enum NullMode {
    Critical(crate::critical::CriticalRecord),
    Spinodal(Box<crate::spinodal::SpinodalRecord>),
}
impl NullMode {
    pub fn accepted(&self, density: f64) -> bool {
        match self {
            Self::Critical(r) => r.accepted(),
            Self::Spinodal(r) => r.accepted(density),
        }
    }
}
pub fn admit_null_mode(
    c: &CompiledSystem,
    at: &PhasePoint,
    augmented: &Matrix,
    raw: &[f64],
    search: Option<crate::spinodal::SpinodalSearch>,
) -> Result<NullMode> {
    use crate::{
        critical::{CriticalRecord, HelmholtzModeRecord},
        layout::Condition,
        spinodal::{HelmholtzSpectrum, SpinodalRecord},
    };
    let n = c.layout().unknown_count();
    require(
        augmented.rows() == n
            && augmented.cols() == n
            && raw.len() == n
            && at.point.len() == n
            && at.phases.len() == 1,
        "augmented endpoint dimensions",
    )?;
    let offset = c
        .layout()
        .column(Coordinate::Mode(0))
        .ok_or_else(|| refusal("no null mode"))?;
    let f = &at.phases[0];
    let live;
    let feed = if c.path.is_some() {
        live = at
            .feed
            .iter()
            .map(|x| x / at.feed_total)
            .collect::<Vec<_>>();
        &live[..]
    } else {
        c.feed_composition()
    };
    let spectrum =
        HelmholtzSpectrum::from_hessian(&f.derivative, &f.composition, feed, None, controls())
            .map_err(refusal)?;
    let diagnostics = HelmholtzModeRecord::evaluate(
        &spectrum,
        &at.point[offset..offset + c.rank()],
        augmented,
        controls(),
    )
    .map_err(refusal)?;
    match c.condition() {
        Some(Condition::Critical { .. }) => Ok(NullMode::Critical(CriticalRecord {
            diagnostics,
            cubic: raw[c
                .layout()
                .row_index(RowKind::CriticalCubic, c.rank() + 1)
                .ok_or_else(|| refusal("missing critical cubic"))?],
        })),
        Some(Condition::Spinodal { .. }) => Ok(NullMode::Spinodal(Box::new(SpinodalRecord::new(
            diagnostics,
            search.ok_or_else(|| refusal("missing spinodal bracket"))?,
        )))),
        _ => Err(refusal("expected critical or spinodal declaration")),
    }
}
