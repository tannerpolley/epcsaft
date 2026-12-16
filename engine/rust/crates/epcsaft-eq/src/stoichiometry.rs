//! Reaction rows ν (products positive), amounts n in mol, conserved totals B n.
//! The rank-reduced representation retains every declared reaction through
//! ν = D ν_ind, so its independent extents are Dᵀ ξ.
use crate::math::{FullPivLU, LuControls, MathError, Matrix};

#[derive(Clone, Copy, Debug)]
pub struct StoichiometryControls {
    pub lu: LuControls,
    /// Relative to max(1, ||ν||₁) for a reaction, or total mol for a feed.
    pub charge_tolerance: f64,
    /// Remove roundoff in the echelon basis before checking B νᵀ.
    pub zero_tolerance: f64,
}

#[derive(Debug, PartialEq)]
pub enum StoichiometryError {
    Math(MathError),
    ChargedReaction(usize),
    ChargedFeed,
    ChargedState,
    NegativeAmount(usize),
    BalanceViolation(usize),
}

impl From<MathError> for StoichiometryError {
    fn from(value: MathError) -> Self {
        Self::Math(value)
    }
}

// Accumulate the product residual and an error-free expansion of the sum.
// In particular, a trace charge between two opposite major charges survives.
pub(crate) fn dot(a: &[f64], b: &[f64]) -> f64 {
    debug_assert_eq!(a.len(), b.len());
    let mut parts = Vec::<f64>::new();
    for (&u, &v) in a.iter().zip(b) {
        let p = u * v;
        for mut term in [u.mul_add(v, -p), p] {
            let mut count = 0;
            for j in 0..parts.len() {
                let value = parts[j];
                let sum = term + value;
                let recovered = sum - term;
                let error = (term - (sum - recovered)) + (value - recovered);
                if error != 0.0 {
                    parts[count] = error;
                    count += 1;
                }
                term = sum;
            }
            parts.truncate(count);
            if term != 0.0 {
                parts.push(term);
            }
        }
    }
    parts.iter().sum()
}

pub(crate) fn product(a: &Matrix, x: &[f64]) -> Vec<f64> {
    (0..a.rows()).map(|i| dot(a.row(i), x)).collect()
}

#[derive(Debug)]
pub struct Stoichiometry {
    independent: Matrix,
    expansion: Matrix,
    balances: Matrix,
    charges: Vec<f64>,
    controls: StoichiometryControls,
}

impl Stoichiometry {
    /// Each row is a declared reaction. A nonreacting system has zero rows
    /// and one identity balance per species.
    pub fn new(
        reactions: &Matrix,
        charges: &[i32],
        controls: StoichiometryControls,
    ) -> Result<Self, StoichiometryError> {
        if reactions.cols() != charges.len() || charges.is_empty() {
            return Err(MathError::Dimension.into());
        }
        if ![controls.charge_tolerance, controls.zero_tolerance]
            .iter()
            .all(|&v| (0.0..1.0).contains(&v))
        {
            return Err(MathError::InvalidInput.into());
        }
        let charges: Vec<_> = charges.iter().map(|&z| f64::from(z)).collect();
        let factor = FullPivLU::factor(&reactions.transpose(), controls.lu)?;
        for i in 0..reactions.rows() {
            let row = reactions.row(i);
            let scale = row.iter().map(|v| v.abs()).sum::<f64>().max(1.0);
            let defect = dot(row, &charges);
            if !scale.is_finite() || !defect.is_finite() {
                return Err(MathError::NonFinite.into());
            }
            if defect.abs() > controls.charge_tolerance * scale {
                return Err(StoichiometryError::ChargedReaction(i));
            }
        }
        let columns = factor.image();
        let rank = factor.rank();
        let basis = FullPivLU::factor(&columns, controls.lu)?;
        if basis.rank() != rank {
            return Err(MathError::Singular.into());
        }
        let mut coefficients = Vec::new();
        for i in 0..reactions.rows() {
            // solve checks every species of the original reaction, including
            // the nonpivot species, before a dependent direction is removed.
            coefficients.extend(basis.solve(reactions.row(i))?);
        }
        let expansion = Matrix::new(reactions.rows(), rank, coefficients)?;
        let balances = balance_basis(reactions, rank, controls)?;
        Ok(Self {
            independent: columns.transpose(),
            expansion,
            balances,
            charges,
            controls,
        })
    }

    pub fn independent(&self) -> &Matrix {
        &self.independent
    }
    pub fn expansion(&self) -> &Matrix {
        &self.expansion
    }
    pub fn balances(&self) -> &Matrix {
        &self.balances
    }

    /// Check declared element or group rows against every independent reaction.
    pub fn verify_groups(&self, groups: &Matrix) -> Result<(), StoichiometryError> {
        check_rows(
            groups,
            &self.independent,
            self.controls.lu.residual_tolerance,
        )
    }

    /// The compiler may drop this row only for a reactive system without
    /// solids, with exact feed neutrality and no unpinned ionic support.
    pub fn redundant_charge_row(&self, feed: &[f64]) -> Result<Option<usize>, StoichiometryError> {
        self.feed_balances(feed)?;
        if self.independent.rows() == 0
            || self.charges.iter().all(|&z| z == 0.0)
            || dot(feed, &self.charges) != 0.0
        {
            return Ok(None);
        }
        let factor = FullPivLU::factor(&self.balances.transpose(), self.controls.lu)?;
        let weights = match factor.solve(&self.charges) {
            Ok(w) => w,
            Err(MathError::Residual) => return Ok(None),
            Err(e) => return Err(e.into()),
        };
        Ok((0..weights.len()).reduce(|a, b| {
            if weights[b].abs() > weights[a].abs() {
                b
            } else {
                a
            }
        }))
    }

    pub fn feed_balances(&self, feed: &[f64]) -> Result<Vec<f64>, StoichiometryError> {
        self.check_amounts(feed)?;
        let total = feed.iter().sum::<f64>();
        if !total.is_finite() || total <= 0.0 {
            return Err(MathError::InvalidInput.into());
        }
        let charge = dot(feed, &self.charges);
        if !charge.is_finite() || charge.abs() > self.controls.charge_tolerance * total {
            return Err(StoichiometryError::ChargedFeed);
        }
        let b = product(&self.balances, feed);
        if b.iter().any(|v| !v.is_finite()) {
            return Err(MathError::NonFinite.into());
        }
        Ok(b)
    }

    fn check_amounts(&self, n: &[f64]) -> Result<(), StoichiometryError> {
        if n.len() != self.charges.len() {
            return Err(MathError::Dimension.into());
        }
        if n.iter().any(|v| !v.is_finite()) {
            return Err(MathError::NonFinite.into());
        }
        if let Some(i) = n.iter().position(|&v| v < 0.0) {
            return Err(StoichiometryError::NegativeAmount(i));
        }
        Ok(())
    }

    pub fn verify_conservation(
        &self,
        feed: &[f64],
        state: &[f64],
    ) -> Result<(), StoichiometryError> {
        let b = self.feed_balances(feed)?;
        self.check_amounts(state)?;
        let scale = feed.iter().sum::<f64>();
        let charge = dot(state, &self.charges);
        if !charge.is_finite() || charge.abs() > self.controls.charge_tolerance * scale {
            return Err(StoichiometryError::ChargedState);
        }
        for (i, rhs) in b.into_iter().enumerate() {
            let error = dot(self.balances.row(i), state) - rhs;
            if !error.is_finite()
                || error.abs() > self.controls.lu.residual_tolerance * scale.max(rhs.abs())
            {
                return Err(StoichiometryError::BalanceViolation(i));
            }
        }
        Ok(())
    }

    /// Apply extents in original declaration order, including dependent rows.
    pub fn amounts(&self, feed: &[f64], extents: &[f64]) -> Result<Vec<f64>, StoichiometryError> {
        if extents.len() != self.expansion.rows() || feed.len() != self.charges.len() {
            return Err(MathError::Dimension.into());
        }
        if extents.iter().any(|v| !v.is_finite()) {
            return Err(MathError::NonFinite.into());
        }
        let reduced = product(&self.expansion.transpose(), extents);
        let change = product(&self.independent.transpose(), &reduced);
        let n: Vec<_> = feed.iter().zip(change).map(|(a, b)| a + b).collect();
        self.verify_conservation(feed, &n)?;
        Ok(n)
    }
}

fn check_rows(rows: &Matrix, reactions: &Matrix, tol: f64) -> Result<(), StoichiometryError> {
    if rows.cols() != reactions.cols() {
        return Err(MathError::Dimension.into());
    }
    for i in 0..rows.rows() {
        if rows.row(i).iter().any(|x| !x.is_finite()) {
            return Err(MathError::NonFinite.into());
        }
        for j in 0..reactions.rows() {
            let defect = dot(rows.row(i), reactions.row(j));
            let scale = rows
                .row(i)
                .iter()
                .zip(reactions.row(j))
                .map(|(a, b)| (a * b).abs())
                .sum::<f64>();
            if !defect.is_finite() || defect.abs() > tol * scale.max(1.0) {
                return Err(StoichiometryError::BalanceViolation(i));
            }
        }
    }
    Ok(())
}

// Match the native moiety order: shared carriers first, ties by species
// index. A species can pivot only if the rest still span the reactions.
fn balance_basis(
    nu: &Matrix,
    rank: usize,
    controls: StoichiometryControls,
) -> Result<Matrix, StoichiometryError> {
    let n = nu.cols();
    if rank == 0 {
        return Ok(Matrix::identity(n));
    }
    let mut order: Vec<_> = (0..n).collect();
    order.sort_by_cached_key(|&j| {
        std::cmp::Reverse((0..nu.rows()).filter(|&i| nu[(i, j)] != 0.0).count())
    });
    let mut rest: Vec<_> = (0..n).collect();
    let mut pivots = Vec::new();
    for j in order {
        rest.retain(|&k| k != j);
        let sub = Matrix::from_fn(nu.rows(), rest.len(), |i, k| nu[(i, rest[k])]);
        if FullPivLU::factor(&sub, controls.lu)?.rank() == rank {
            pivots.push(j);
        } else {
            rest.push(j);
        }
    }
    let kernel = FullPivLU::factor(nu, controls.lu)?.kernel()?;
    if pivots.len() != n - rank || kernel.cols() != pivots.len() {
        return Err(MathError::Singular.into());
    }
    let block = Matrix::from_fn(pivots.len(), pivots.len(), |i, j| kernel[(pivots[i], j)]);
    let lu = FullPivLU::factor(&block, controls.lu)?;
    if lu.rank() != pivots.len() {
        return Err(MathError::Singular.into());
    }
    let mut rows = Matrix::from_fn(pivots.len(), n, |i, j| f64::from(pivots[i] == j));
    for j in rest {
        for (i, x) in lu.solve_transpose(kernel.row(j))?.into_iter().enumerate() {
            if x.abs() > controls.zero_tolerance {
                rows[(i, j)] = x;
            }
        }
    }
    check_rows(&rows, nu, controls.lu.residual_tolerance)?;
    Ok(rows)
}
