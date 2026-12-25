use super::{Result, SolidError, SolidRow, SolidSystem, TieGroup};
use crate::{
    boundary_event::{
        BoundaryActionResult, BoundaryError, BoundaryEvent, BoundaryLinearization,
        solid_boundary_actions,
    },
    inventory::frozen_assemblage,
    math::{MathError, Matrix, SimplexControls},
    problem::nonnegative,
    sensitivity::{EquilibratedFactor, SensitivityPolicy, linear_error},
    solid_lcp::LcpControls,
    stoichiometry::dot,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SolidStatus {
    Pinned,
    Absent,
    Present,
    Weak,
    Tied,
}

#[derive(Debug, Clone, Copy)]
pub struct WeakSolid {
    pub solid: usize,
    pub affinity: f64,
    pub margin: f64,
}

#[derive(Debug, Clone)]
pub struct SolidCandidate {
    pub rows: Vec<SolidRow>,
    pub status: Vec<SolidStatus>,
    /// In mol for present amounts, natural-log units for absent affinities.
    pub margins: Vec<f64>,
    pub weak: Vec<WeakSolid>,
    pub ties: Vec<TieGroup>,
}
impl SolidCandidate {
    pub fn nonunique_split(&self) -> bool {
        !self.ties.is_empty()
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SolidDecision {
    Repolish,
    Classified,
}

/// Gibbs change divided by RT in mol, and its absolute error.
#[derive(Debug, Clone, Copy)]
pub struct GibbsChange {
    pub change: f64,
    pub error: f64,
}

/// Physical defining equations, including the current classified solid rows.
pub struct DefiningRows<'a> {
    pub jacobian: &'a Matrix,
    pub physical_scale: &'a [f64],
    pub residual: &'a [f64],
    pub row_floor: &'a [f64],
    pub policy: SensitivityPolicy,
}

pub struct SolidPoint<'a> {
    /// Infinity norm after the driver's classified row scaling. Infeasible
    /// provisional supports cannot serve as a reference for a Gibbs decrease.
    pub classified_residual_norm: f64,
    pub amounts_mol: &'a [f64],
    pub lambda: &'a [f64],
    /// Direct source and arithmetic radii before implicit projection.
    pub affinity_errors: &'a [f64],
    pub defining: DefiningRows<'a>,
    /// Phase-by-species amounts, needed only for an addition.
    pub available_mol: Option<&'a Matrix>,
    /// Qualified fluid motion integral relative to the pre-addition plane,
    /// including inventory repair and quadrature errors. Never subtract
    /// extensive endpoint objectives near onset.
    pub fluid_change: Option<GibbsChange>,
}

pub struct SolidActiveSetState<'a> {
    system: SolidSystem<'a>,
    controls: SimplexControls,
    present: Vec<bool>,
    seed: Vec<f64>,
    visited: Vec<Vec<bool>>,
    last: Option<SolidCandidate>,
    baseline: Option<SolidCandidate>,
    baseline_round: Option<usize>,
    classified: bool,
}

fn indices(support: &[bool]) -> Vec<usize> {
    (0..support.len()).filter(|&s| support[s]).collect()
}

impl<'a> SolidSystem<'a> {
    pub fn initialize(
        self,
        amounts: &[f64],
        lower: &[f64],
        errors: &[f64],
        controls: SimplexControls,
    ) -> Result<SolidActiveSetState<'a>> {
        let count = self.gibbs.len();
        if amounts.len() != count
            || (!lower.is_empty() && lower.len() != count)
            || errors.len() != count
            || amounts.iter().any(|x| !x.is_finite())
            || lower.iter().chain(errors).any(|&x| !nonnegative(x))
        {
            return Err(SolidError::Invalid("invalid solid initialization"));
        }
        let mut seed = amounts.to_vec();
        for (s, n) in seed.iter_mut().enumerate() {
            if self.compiled.solids()[s].column.is_none()
                || *n / self.feed_total <= lower.get(s).copied().unwrap_or_default()
            {
                *n = 0.0;
            }
        }
        let selected: Vec<_> = (0..count).filter(|&s| seed[s] > 0.0).collect();
        self.reduce_face(&selected, &mut seed, errors, controls)?;
        let present = seed.iter().map(|n| *n > 0.0).collect();
        Ok(SolidActiveSetState {
            system: self,
            controls,
            present,
            seed,
            visited: vec![],
            last: None,
            baseline: None,
            baseline_round: None,
            classified: false,
        })
    }
}

impl SolidActiveSetState<'_> {
    pub(crate) fn update(&mut self, at: &crate::rows::PhasePoint) -> crate::problem::Result<()> {
        self.system.update(at)
    }
    pub(crate) fn set_feed_total(&mut self, total: f64) {
        self.system.feed_total = total;
    }
    pub fn system(&self) -> &SolidSystem<'_> {
        &self.system
    }
    pub fn present(&self) -> &[bool] {
        &self.present
    }
    pub fn seed_mol(&self) -> &[f64] {
        &self.seed
    }
    pub fn rounds(&self) -> usize {
        self.visited.len()
    }
    /// Retained even on a cycle, a work limit or an unresolved gain.
    pub fn candidate(&self) -> Option<&SolidCandidate> {
        self.last.as_ref()
    }
    pub fn addition_baseline(&self) -> Option<&SolidCandidate> {
        self.baseline.as_ref()
    }
    pub fn baseline_round(&self) -> Option<usize> {
        self.baseline_round
    }

    pub fn classification_margins(&self, d: &DefiningRows<'_>, errors: &[f64]) -> Result<Vec<f64>> {
        let c = self.system.compiled;
        let n = c.layout().unknown_count();
        if errors.len() != self.present.len() || errors.iter().any(|&x| !nonnegative(x)) {
            return Err(SolidError::Invalid("invalid affinity errors"));
        }
        let start = c.layout().primal_size();
        let gradients = Matrix::from_fn(self.present.len(), n, |s, j| {
            let solid = &c.solids()[s];
            match solid.column {
                None => 0.0,
                Some(i) if self.present[s] => f64::from(i == j),
                Some(_) if c.layout().columns()[j] == crate::layout::Coordinate::Temperature => {
                    -self.system.slopes[s]
                }
                Some(_) if (start..start + c.rank()).contains(&j) => solid.balance[j - start],
                _ => 0.0,
            }
        });
        let mut radius = linear_error(
            d.jacobian,
            d.physical_scale,
            d.residual,
            d.row_floor,
            &gradients,
            d.policy,
        )?
        .radius;
        for (s, r) in radius.iter_mut().enumerate() {
            if !self.present[s] && c.solids()[s].column.is_some() {
                *r += errors[s]
            }
            if !nonnegative(*r) {
                return Err(MathError::NonFinite.into());
            }
        }
        Ok(radius)
    }

    fn repolish(&mut self, seed: Vec<f64>, present: Vec<bool>) -> Result<SolidDecision> {
        if self.visited.contains(&present) {
            return Err(SolidError::RepeatedSupport);
        }
        if self.rounds() > self.present.len() {
            return Err(SolidError::RoundLimit);
        }
        self.seed = seed;
        self.present = present;
        Ok(SolidDecision::Repolish)
    }

    /// One corrector result per call. On Repolish use present() and seed_mol()
    /// for the next defining system, retaining the current fluid coordinates.
    pub fn classify(&mut self, point: SolidPoint<'_>) -> Result<SolidDecision> {
        let c = self.system.compiled;
        let count = self.present.len();
        let tol = c.inputs().policy.tolerances.row;
        if !nonnegative(point.classified_residual_norm)
            || point.amounts_mol.len() != count
            || point.affinity_errors.len() != count
            || point.affinity_errors.iter().any(|&x| !nonnegative(x))
        {
            return Err(SolidError::Invalid("invalid solid point"));
        }
        let rows = (0..count)
            .map(|s| {
                self.system
                    .row(s, point.amounts_mol[s], self.present[s], point.lambda)
            })
            .collect::<Result<Vec<_>>>()?;
        let status = c
            .solids()
            .iter()
            .enumerate()
            .map(|(s, solid)| {
                if solid.column.is_none() {
                    SolidStatus::Pinned
                } else if self.present[s] {
                    SolidStatus::Present
                } else {
                    SolidStatus::Absent
                }
            })
            .collect();
        self.classified = false;
        self.last = Some(SolidCandidate {
            rows,
            status,
            margins: vec![0.0; count],
            weak: vec![],
            ties: vec![],
        });
        if self.visited.contains(&self.present) {
            return Err(SolidError::RepeatedSupport);
        }
        self.visited.push(self.present.clone());
        let present = indices(&self.present);
        let rows = &self.last.as_ref().unwrap().rows;
        let near = tol.max(f64::EPSILON.sqrt());
        let project = rows.iter().enumerate().any(|(s, r)| {
            c.solids()[s].column.is_some()
                && if self.present[s] {
                    r.amount_mol <= tol * self.system.feed_total
                } else {
                    r.affinity >= -near
                }
        });
        if project && present.iter().all(|&s| rows[s].amount_mol > 0.0) {
            let margins = self.classification_margins(&point.defining, point.affinity_errors)?;
            self.last.as_mut().unwrap().margins = margins;
        }
        let at = self.last.as_mut().unwrap();
        let mut seed = point.amounts_mol.to_vec();
        let mut support = self.present.clone();
        for &s in &present {
            if seed[s] <= at.margins[s] {
                support[s] = false;
                seed[s] = 0.0
            }
        }
        if support != self.present {
            return self.repolish(seed, support);
        }
        let feasible = point.classified_residual_norm <= tol;
        if feasible && let Some(base) = &self.baseline {
            verify_decrease(
                base,
                at,
                point.fluid_change,
                c.inputs().specification.temperature.is_free(),
            )?;
            self.baseline = None;
            self.baseline_round = None;
        }
        let mut entrants = vec![];
        let mut exchange = vec![];
        for s in 0..count {
            let si = at.rows[s].affinity;
            let margin = at.margins[s];
            if self.present[s] || c.inputs().solids[s].cage.is_some() {
                continue;
            }
            let pinned = at.status[s] == SolidStatus::Pinned;
            if !pinned && si > tol {
                if si <= margin {
                    return Err(SolidError::UnresolvedAffinity(s));
                }
                entrants.push(s);
                continue;
            }
            if (pinned && si.abs() > tol) || (!pinned && si < -margin) {
                continue;
            }
            if !pinned && let Some(tie) = self.system.dependency(s, &present, self.controls)? {
                if si.abs() <= margin
                    && tie.consistent(&self.system.gibbs, point.affinity_errors)?
                {
                    if tie.tied_with.len() == 1 && tie.weights[0] > 0.0 && s < tie.tied_with[0] {
                        exchange.push(s)
                    }
                    at.status[s] = SolidStatus::Tied;
                    at.ties.push(tie);
                    continue;
                } else if si > margin {
                    exchange.push(s);
                    continue;
                }
            }
            if !pinned {
                at.status[s] = SolidStatus::Weak
            }
            at.weak.push(WeakSolid {
                solid: s,
                affinity: si,
                margin,
            });
        }
        if !exchange.is_empty() {
            exchange.extend(present);
            exchange.sort_unstable();
            for &s in &exchange {
                if !self.present[s] {
                    seed[s] = 0.0
                }
            }
            self.system
                .reduce_face(&exchange, &mut seed, point.affinity_errors, self.controls)?;
            for s in exchange {
                support[s] = seed[s] > 0.0
            }
            return self.repolish(seed, support);
        }
        if entrants.is_empty() {
            for (s, row) in at.rows.iter().enumerate() {
                if row.violation > tol {
                    return Err(SolidError::ViolatedRow(s));
                }
            }
            // Snap only after verifying the original residuals. A strict
            // absentee keeps its negative affinity, a redundant copy has SI=0.
            for (s, row) in at.rows.iter_mut().enumerate() {
                if !self.present[s] && row.amount_mol != 0.0 {
                    *row = self.system.row(s, 0.0, false, point.lambda)?;
                }
                if at.status[s] == SolidStatus::Tied {
                    row.affinity = 0.0;
                    row.violation = 0.0;
                }
            }
            self.classified = true;
            return Ok(SolidDecision::Classified);
        }
        let available = point
            .available_mol
            .ok_or(SolidError::Invalid("missing donor inventory"))?;
        seed = self
            .system
            .donor_vertex(at, &present, &entrants, available, self.controls)?;
        let gain = entrants
            .iter()
            .map(|&s| seed[s] * at.rows[s].affinity)
            .sum::<f64>();
        let error = entrants
            .iter()
            .map(|&s| seed[s] * at.margins[s])
            .sum::<f64>();
        if !gain.is_finite() || !error.is_finite() || gain <= error {
            return Err(SolidError::UnresolvedAddition { gain, error });
        }
        let selected: Vec<_> = (0..count).filter(|&s| seed[s] > 0.0).collect();
        self.system
            .reduce_face(&selected, &mut seed, point.affinity_errors, self.controls)?;
        for s in 0..count {
            support[s] = seed[s] > 0.0;
            if !self.present[s] {
                seed[s] = 0.0
            }
        }
        if feasible {
            self.baseline = Some(at.clone());
            self.baseline_round = Some(self.rounds());
        }
        self.repolish(seed, support)
    }
}

fn verify_decrease(
    base: &SolidCandidate,
    at: &SolidCandidate,
    fluid: Option<GibbsChange>,
    caloric: bool,
) -> Result<()> {
    let mut delta = fluid.ok_or(SolidError::MissingFluidChange)?;
    if !nonnegative(delta.error) {
        return Err(SolidError::UnresolvedDecrease(delta));
    }
    // The caloric comparison already includes the entire system.
    if !caloric {
        for (s, (a, b)) in base.rows.iter().zip(&at.rows).enumerate() {
            let dn = b.amount_mol - a.amount_mol;
            delta.change -= dn * a.affinity;
            delta.error += dn.abs()
                * if base.status[s] == SolidStatus::Present {
                    a.affinity.abs()
                } else {
                    base.margins[s]
                };
        }
    }
    if !delta.change.is_finite() || !delta.error.is_finite() || delta.change >= -delta.error {
        return Err(SolidError::UnresolvedDecrease(delta));
    }
    Ok(())
}

impl SolidSystem<'_> {
    // A single conserving LP shares each withdrawal among all entrants.
    // The variable order sets the lexicographic priority for retained phases,
    // retained crystals, new crystals, then individual component withdrawals.
    fn donor_vertex(
        &self,
        at: &SolidCandidate,
        present: &[usize],
        entrants: &[usize],
        available: &Matrix,
        controls: SimplexControls,
    ) -> Result<Vec<f64>> {
        let c = self.compiled;
        let phases = c.phases().len();
        let ns = c.inputs().species.len();
        if available.rows() != phases || available.cols() != ns {
            return Err(MathError::Dimension.into());
        }
        let mut cells = vec![];
        for (p, phase) in c.phases().iter().enumerate() {
            for i in 0..ns {
                let n = available[(p, i)];
                if !nonnegative(n) || (n > 0.0 && !phase.support.contains(&i)) {
                    return Err(SolidError::Invalid("invalid donor cell"));
                }
            }
            if available.row(p).iter().any(|n| *n > 0.0) {
                cells.extend(phase.support.iter().map(|&i| (p, i)));
            }
        }
        let entering = phases + present.len();
        let withdraw = entering + entrants.len();
        let keep = withdraw + cells.len();
        let leaving = keep + cells.len();
        let total = c.rank() + phases;
        let capacity = total + phases;
        let mut rhs = vec![0.0; capacity + cells.len() + present.len()];
        let mut cost = vec![0.0; leaving + present.len()];
        let mut a = Matrix::from_fn(rhs.len(), cost.len(), |_, _| 0.0);
        for p in 0..phases {
            a[(total + p, p)] = 1.0;
            rhs[total + p] = available.row(p).iter().sum::<f64>() / self.feed_total;
        }
        for (j, &(p, i)) in cells.iter().enumerate() {
            rhs[capacity + j] = available[(p, i)] / self.feed_total;
            a[(capacity + j, withdraw + j)] = 1.0;
            a[(capacity + j, keep + j)] = 1.0;
            a[(total + p, withdraw + j)] = 1.0;
            a[(c.rank() + p, withdraw + j)] = c.inputs().species[i].charge.into();
            for k in 0..c.rank() {
                a[(k, withdraw + j)] = c.b()[(k, i)]
            }
        }
        for (j, &s) in present.iter().enumerate() {
            let row = capacity + cells.len() + j;
            rhs[row] = at.rows[s].amount_mol / self.feed_total;
            a[(row, phases + j)] = 1.0;
            a[(row, leaving + j)] = 1.0;
            for k in 0..c.rank() {
                a[(k, leaving + j)] = c.solids()[s].balance[k]
            }
        }
        for (j, &s) in entrants.iter().enumerate() {
            cost[entering + j] = -at.rows[s].affinity;
            for k in 0..c.rank() {
                a[(k, entering + j)] = -c.solids()[s].balance[k]
            }
        }
        let vertex = frozen_assemblage(&rhs, &a, &cost, controls)?;
        let mut seed = vec![0.0; c.solids().len()];
        for (j, &s) in present.iter().chain(entrants).enumerate() {
            seed[s] = vertex.amounts_mol[phases + j] * self.feed_total;
        }
        Ok(seed)
    }
}

impl SolidActiveSetState<'_> {
    /// Rows use freed weak amounts in feed fractions and the dual -affinity.
    /// Reuse the defining sensitivity factor for the forcing and every column.
    /// The boundary owner enumerates both oriented LCPs and their families.
    pub fn boundary_actions(
        &self,
        listed: &[usize],
        qualified_parent: bool,
        coincident_fluid_event: bool,
        rows: BoundaryLinearization<'_>,
        policy: SensitivityPolicy,
        controls: LcpControls,
    ) -> Result<BoundaryActionResult> {
        let at = self
            .last
            .as_ref()
            .filter(|_| self.classified && qualified_parent)
            .ok_or(SolidError::Boundary(BoundaryError::UnqualifiedParent))?;
        let tol = self.system.compiled.inputs().policy.tolerances.row;
        let weak: Vec<_> = at.weak.iter().map(|w| w.solid).collect();
        if coincident_fluid_event
            || weak.iter().any(|s| !listed.contains(s))
            || at.rows.iter().enumerate().any(|(s, r)| {
                !self.present[s]
                    && self.system.compiled.inputs().solids[s].cage.is_none()
                    && r.affinity >= -tol
                    && !weak.contains(&s)
            })
        {
            return Err(SolidError::Boundary(BoundaryError::SimultaneousEvents));
        }
        if weak
            .iter()
            .any(|&s| at.rows[s].amount_mol != 0.0 || at.rows[s].affinity.abs() > tol)
        {
            return Err(SolidError::Boundary(BoundaryError::InvalidWeakList));
        }
        if listed.is_empty() || weak != listed {
            return Err(SolidError::Boundary(BoundaryError::InvalidWeakList));
        }
        let n = listed.len();
        let p = rows.f_q_v.len();
        let shape = |m: &Matrix| (m.rows(), m.cols());
        if shape(rows.jacobian) != (p, p)
            || shape(rows.f_u) != (p, n)
            || shape(rows.d_w) != (n, p)
            || shape(rows.d_u) != (n, n)
            || rows.d_q_v.len() != n
        {
            return Err(MathError::Dimension.into());
        }
        let factor = EquilibratedFactor::new(rows.jacobian, policy)?;
        let response = |rhs: &[f64]| {
            factor
                .solve(&rhs.iter().map(|x| -x).collect::<Vec<_>>())
                .map(|x| x.value)
        };
        let fixed = response(rows.f_q_v)?;
        let columns = (0..n)
            .map(|j| response(&rows.f_u.column(j)))
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let h: Vec<_> = (0..n)
            .map(|i| rows.d_q_v[i] + dot(rows.d_w.row(i), &fixed))
            .collect();
        let m = Matrix::from_fn(n, n, |i, j| {
            rows.d_u[(i, j)] + dot(rows.d_w.row(i), &columns[j])
        });
        // The chart is already reduced, so there are no remaining regular rows.
        let mut result = solid_boundary_actions(
            BoundaryEvent {
                fixed_tp: true,
                qualified_parent,
                coincident_fluid_event,
                weak_solids: &weak,
                listed_solids: listed,
            },
            BoundaryLinearization {
                jacobian: &Matrix::identity(0),
                f_q_v: &[],
                f_u: &Matrix::from_fn(0, n, |_, _| 0.0),
                d_q_v: &h,
                d_w: &Matrix::from_fn(n, 0, |_, _| 0.0),
                d_u: &m,
            },
            controls,
        )
        .map_err(SolidError::Boundary)?;
        let tangents = Matrix::from_fn(p, n, |i, j| columns[j][i]);
        for side in [&mut result.before, &mut result.after] {
            for (w, branch) in side.regular_slopes.iter_mut().zip(&side.incident.branches) {
                for (i, x) in fixed.iter().enumerate() {
                    let value = x + dot(tangents.row(i), &branch.amount_slopes);
                    if !value.is_finite() {
                        return Err(MathError::NonFinite.into());
                    }
                    w.push(value);
                }
            }
        }
        Ok(result)
    }
}
