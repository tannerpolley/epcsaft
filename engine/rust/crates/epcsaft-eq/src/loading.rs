//! Finite affine-feed bubble search. Only the declared augmented loading
//! cell corrects a crossing. Unexamined gaps preclude a unique selection.
use crate::{
    boundary::{correct, refused},
    compile::CompiledSystem,
    continuation::{declared, rebuild},
    driver::{DriverLimits, EquilibriumResult, StartPoint},
    layout::Coordinate,
    nlp::NlpBackend,
    problem::*,
    sensitivity::*,
};

#[derive(Clone)]
pub struct SaturationSearch {
    pub affine: AffineLoading,
    pub grid: Vec<f64>,
    pub loading_cap: Option<f64>,
}
pub struct LoadingNode {
    pub action: SolvedStateActionBatch,
    pub action_seconds: f64,
    pub estimate_seconds: f64,
    pub prior_start: &'static str,
    pub driver_attempts: usize,
    pub local_estimates: EquilibriumNumericalEstimates,
    pub loading: f64,
    pub state: EquilibriumResult,
    pub mismatch: f64,
    pub slope: f64,
    pub pressure_error: f64,
    pub loading_error: f64,
}
impl LoadingNode {
    fn event(&self) -> bool {
        self.mismatch.abs() <= self.pressure_error
    }
}
pub struct LoadingCandidate {
    pub loading_column: usize,
    pub state: EquilibriumResult,
    pub loading: f64,
    pub radius: Vec<f64>,
    pub admitted: bool,
}
#[derive(Default)]
pub struct LoadingReport {
    pub refused_operation: Option<RefusedOperation>,
    pub rejected_loadings: Vec<f64>,
    pub nodes: Vec<LoadingNode>,
    pub candidates: Vec<LoadingCandidate>,
    pub groups: Vec<Vec<usize>>,
    pub brackets: Vec<[usize; 2]>,
    pub unresolved: Vec<DeclaredError>,
    pub rejected: Vec<EquilibriumResult>,
    pub complete: bool,
    pub accepted: Option<usize>,
}
/// Add one affine column, retaining the legacy bubble loading operation order.
pub fn add_direction<S: epcsaft_core::Scalar>(
    feed: &mut [S],
    extent: S,
    direction: &[f64],
) -> Result<()> {
    require(feed.len() == direction.len(), "affine feed width")?;
    for (n, &d) in feed.iter_mut().zip(direction) {
        *n += extent * S::from_f64(d);
    }
    Ok(())
}

fn cell(c: &CompiledSystem, a: &AffineLoading, q: f64, bounded: bool) -> Result<CompiledSystem> {
    let mut inputs = declared(c).clone();
    inputs.feed.kind = FeedKind::Amounts;
    inputs.feed.solvent.clear();
    inputs.feed.values.clone_from(&a.initial);
    add_direction(&mut inputs.feed.values, q, &a.direction)?;
    inputs.loading = bounded.then(|| AffineLoading {
        seed: q,
        ..a.clone()
    });
    rebuild(c, c.model(), inputs)
}
fn estimate(c: &CompiledSystem, y: &[f64]) -> Result<EquilibriumNumericalEstimates> {
    let e = equilibrium_numerical_estimates(&QualifiedState::new(c, y)).map_err(refused)?;
    require(
        e.coordinates.radius.iter().copied().all(nonnegative),
        "unresolved loading estimate",
    )?;
    Ok(e)
}
fn sample(
    r: &EquilibriumResult,
    a: &AffineLoading,
    loading: f64,
    operation: &mut RefusedOperation,
) -> Result<LoadingNode> {
    let c = &r.compiled;
    let s = QualifiedState::new(c, r.coordinates());
    let pressure = r.state.as_ref().unwrap().pressure;
    let d = SolvedStateActionDirection {
        feed_amounts_mol: a.direction.clone(),
        ..Default::default()
    };
    *operation = RefusedOperation::SearchNodeAction;
    let began = std::time::Instant::now();
    let action = solved_state_actions(
        &s,
        &[SolvedStateObservable::new(
            SolvedStateObservableKind::Pressure,
        )],
        &[d],
    )?;
    let slope = action.results[0]
        .action
        .filter(|v| v.is_finite())
        .ok_or_else(|| refused(("node pressure action", action.results[0].status)))?;
    *operation = RefusedOperation::SearchNodeEstimate;
    let action_seconds = began.elapsed().as_secs_f64();
    let began = std::time::Instant::now();
    let pressure_error = estimate(c, r.coordinates())
        .map_err(|e| refused(("pressure estimate", e)))?
        .coordinates
        .radius[c.layout().column(Coordinate::Pressure).unwrap()];
    let local = cell(
        c,
        &AffineLoading {
            pressure_pa: pressure,
            ..a.clone()
        },
        loading,
        true,
    )?;
    let j = local.layout().column(Coordinate::Loading).unwrap();
    let mut y = r.coordinates().to_vec();
    y.insert(j, loading);
    let local_estimates = estimate(&local, &y).map_err(|e| refused(("loading estimate", e)))?;
    let loading_error = local_estimates.coordinates.radius[j];
    Ok(LoadingNode {
        action,
        action_seconds,
        estimate_seconds: began.elapsed().as_secs_f64(),
        prior_start: "not_supplied",
        driver_attempts: r.work_consumed.attempts,
        local_estimates,
        loading,
        state: r.clone(),
        mismatch: pressure - a.pressure_pa,
        slope,
        pressure_error,
        loading_error,
    })
}
impl LoadingReport {
    fn refuse(&mut self, e: DeclaredError) -> Result<()> {
        if matches!(e, DeclaredError::DriverDefect(_)) {
            return Err(e);
        }
        self.unresolved.push(e);
        Ok(())
    }
    fn crossing(
        &mut self,
        b: &mut dyn NlpBackend,
        c: &CompiledSystem,
        a: &AffineLoading,
        grid: &[f64],
        event: [usize; 2],
        w: &mut DriverLimits,
    ) -> Result<()> {
        let [i, j] = event;
        let start = (i..=j).find(|&k| self.nodes.get(k).is_some_and(LoadingNode::event));
        let seed = start.map_or((grid[i] + grid[j]) / 2., |k| grid[k]);
        let bounds = AffineLoading {
            lower: grid[i],
            upper: grid[j],
            seed,
            ..a.clone()
        };
        let next = cell(c, &bounds, seed, true)?;
        let k = next.layout().column(Coordinate::Loading).unwrap();
        let mut y = self.nodes[start.unwrap_or(i)].state.coordinates().to_vec();
        y.insert(k, seed);
        let result = correct(b, &next, &StartPoint::coordinates(y), w)?;
        if !result.success {
            let e = result
                .failure
                .clone()
                .unwrap_or_else(|| refused("loading candidate solve"));
            self.rejected_loadings.push(seed);
            self.rejected.push(result);
            return Err(e);
        }
        let loading = result.coordinates()[k];
        let residual = result
            .residual_norm
            .max((result.state.as_ref().unwrap().pressure / a.pressure_pa - 1.).abs());
        let estimate = estimate(&next, result.coordinates()).map(|e| e.coordinates.radius);
        let admitted = estimate.is_ok()
            && (bounds.lower..=bounds.upper).contains(&loading)
            && residual <= next.inputs().policy.tolerances.row;
        let idx = self.candidates.len();
        self.candidates.push(LoadingCandidate {
            loading_column: k,
            state: result,
            loading,
            radius: estimate.clone().unwrap_or_default(),
            admitted,
        });
        if estimate.is_err() {
            self.refused_operation
                .get_or_insert(RefusedOperation::SearchCandidateEstimate);
        }
        estimate?;
        if !admitted {
            self.refused_operation
                .get_or_insert(RefusedOperation::SearchCandidateAdmission);
        }
        require(admitted, "candidate outside bracket or pressure tolerance")?;
        let current = &self.candidates[idx];
        let mut group = None;
        for (g, members) in self.groups.iter().enumerate() {
            let count = members
                .iter()
                .filter(|&&i| {
                    let other = &self.candidates[i];
                    current
                        .state
                        .coordinates()
                        .iter()
                        .zip(other.state.coordinates())
                        .zip(current.radius.iter().zip(&other.radius))
                        .all(|((x, y), (u, v))| (x - y).abs() <= u + v)
                })
                .count();
            if count > 0 {
                require(
                    count == members.len() && group.is_none(),
                    "ambiguous root comparison",
                )?;
                group = Some(g)
            }
        }
        if let Some(g) = group {
            self.groups[g].push(idx)
        } else {
            self.groups.push(vec![idx])
        }
        Ok(())
    }
}
pub fn search_loading(
    b: &mut dyn NlpBackend,
    c: &CompiledSystem,
    search: &SaturationSearch,
    w: &mut DriverLimits,
) -> Result<LoadingReport> {
    let a = &search.affine;
    let grid = &search.grid;
    require(
        grid.len() >= 2
            && grid[0] == a.lower
            && grid.last() == Some(&a.upper)
            && grid.iter().copied().all(positive)
            && grid.windows(2).all(|p| p[0] < p[1])
            && search
                .loading_cap
                .is_none_or(|v| (a.lower..=a.upper).contains(&v)),
        "loading grid must span declared positive bounds",
    )?;
    require(
        c.inputs().loading.as_ref().is_none_or(|l| l == a),
        "loading declaration differs",
    )?;
    cell(c, a, a.seed, true)?;
    let mut out = LoadingReport::default();
    for (i, &q) in grid.iter().enumerate() {
        let mut operation = RefusedOperation::SearchNodeSolve;
        let result = (|| {
            let next = cell(c, a, q, false)?;
            // Continue with primal coordinates only. Multipliers from a
            // different loading do not belong to this node.
            let start = if let Some(last) = out.nodes.last() {
                let mut y = last.state.coordinates().to_vec();
                y[next.layout().primal_size()..].fill(0.);
                StartPoint::coordinates(y)
            } else {
                // Let the declared driver initialize the present phases,
                // including reactive speciation, on the shared ledger.
                StartPoint::default()
            };
            let attempts = w.consumed.attempts;
            let mut prior_start = if i == 0 {
                "not_supplied"
            } else {
                "continuation"
            };
            let mut r = correct(b, &next, &start, w)?;
            if !r.success && search.loading_cap.is_some() && i > 0 && !w.expired() {
                prior_start = "cold_after_refused_continuation";
                out.rejected_loadings.push(q);
                out.rejected.push(r);
                r = crate::driver::try_solve_compiled(&next, &StartPoint::default(), b, w)?;
            }
            let node = if r.success {
                sample(&r, a, q, &mut operation).map(|mut n| {
                    n.prior_start = prior_start;
                    n.driver_attempts = w.consumed.attempts - attempts;
                    n
                })
            } else {
                Err(r.failure.clone().unwrap_or_else(|| refused("node solve")))
            };
            if node.is_err() {
                out.rejected_loadings.push(q);
                out.rejected.push(r)
            }
            node
        })();
        let node = match result {
            Ok(n) => n,
            Err(e) => {
                out.refused_operation.get_or_insert(operation);
                out.refuse(e)?;
                return Ok(out);
            }
        };
        let previous = out.nodes.last();
        if node.event() {
            out.brackets
                .push([i.saturating_sub(1), (i + 1).min(grid.len() - 1)])
        } else if let Some(left) = previous
            && !left.event()
            && left.mismatch.signum() != node.mismatch.signum()
        {
            out.brackets.push([i - 1, i])
        }
        let reversal = previous.is_some_and(|left| {
            let delta = node.mismatch - left.mismatch;
            let possible = left.mismatch < 0.
                && node.mismatch < 0.
                && left.slope > 0.
                && node.slope < 0.
                && -left.mismatch / left.slope + node.mismatch / node.slope <= q - left.loading;
            (search.loading_cap.is_none()
                || possible
                || node.event()
                || left.event()
                || left.mismatch.signum() != node.mismatch.signum())
                && (left.slope.signum() != node.slope.signum()
                    || delta.abs() > left.pressure_error + node.pressure_error
                        && delta.signum() != node.slope.signum())
        });
        if reversal || node.slope == 0. {
            out.unresolved.push(refused("unresolved_slope_reversal"))
        }
        out.nodes.push(node);
        if search
            .loading_cap
            .is_some_and(|cap| q >= cap || !out.brackets.is_empty())
        {
            break;
        }
    }
    out.complete = true;
    for event in out.brackets.clone() {
        if let Err(e) = out.crossing(b, c, a, grid, event, w) {
            out.refused_operation
                .get_or_insert(RefusedOperation::SearchCandidateSolve);
            out.refuse(e)?;
            out.complete = false
        }
    }
    if out.groups.len() > 1 {
        out.unresolved.push(refused("multiple roots"))
    }
    if out.groups.is_empty() && search.loading_cap.is_none() {
        out.unresolved.push(refused("no resolved root"))
    }
    if out.complete && out.unresolved.is_empty() && out.groups.len() == 1 {
        out.accepted = Some(out.groups[0][0])
    }
    Ok(out)
}
