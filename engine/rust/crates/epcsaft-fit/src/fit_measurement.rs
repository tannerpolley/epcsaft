//! Declared Gaussian measurement errors and shared input actions (ALG-FIT).
use crate::{
    Error, finite,
    linear::{Matrix, cholesky, triangular_solve},
};
use std::collections::HashSet;

// Engine numerical_policy.hpp, applied in mole fractions and mol/kg respectively.
const COMPOSITION_SUM_TOLERANCE: f64 = 1e-12;
const OSMOTIC_MOLALITY_FLOOR: f64 = 1e-8;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum MeasuredInputKind {
    Temperature,
    Pressure,
    MoleFraction,
    Molality,
}
use MeasuredInputKind::*;

#[derive(Debug, Clone)]
pub struct MeasuredInput {
    pub kind: MeasuredInputKind,
    pub species: usize,
    pub sigma: f64,
    pub lower: f64,
    pub upper: f64,
    pub unit: String,
}

#[derive(Debug, Clone, Default)]
pub struct MeasurementGroup {
    pub rows: Vec<usize>,
    pub inputs: Vec<MeasuredInput>,
    pub dependent_species: Vec<usize>,
    pub feed_total_mol: f64,
}

#[derive(Debug, Clone, Default)]
pub struct MeasurementUncertainty {
    pub groups: Vec<MeasurementGroup>,
    pub output_sigma: Vec<f64>,
    pub covariance: Option<Matrix>,
    pub correlation: Option<Matrix>,
}

/// Projection of the observation owner's admission rules onto the chart.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeasurementKind {
    Equilibrium,
    PressureClosed,
    Electrolyte,
    OsmoticCoefficient,
    LogEquilibriumConstant,
    FixedDirect,
    Stability,
    Addition,
    /// Includes countercurrent, critical, envelope, reference and enthalpy exclusions.
    Unsupported,
}
use MeasurementKind::*;

#[derive(Debug, Clone, PartialEq)]
pub struct MeasurementObservationMeta {
    pub kind: MeasurementKind,
    pub difference: bool,
    pub weight: f64,
    /// Identity of remaining state declarations, including branch, salt or source law.
    /// Equal keys never create group membership.
    pub state_key: String,
    /// None denotes a free or absent intensive.
    pub temperature: Option<f64>,
    pub pressure: Option<f64>,
    pub molality: Option<f64>,
    /// Mole fractions for direct observations, resolved amounts (mol) for equilibrium.
    pub composition: Vec<f64>,
    pub charges: Vec<i32>,
    pub source_temperature_bounds: Option<(f64, f64)>,
}

impl MeasurementObservationMeta {
    fn ionic(&self) -> bool {
        matches!(self.kind, Electrolyte | OsmoticCoefficient)
    }
    fn objective(&self) -> bool {
        self.kind != Stability && self.weight > 0.0
    }
    fn same_state(&self, other: &Self) -> bool {
        (self.kind == other.kind
            || (self.ionic() && other.ionic() && self.molality.is_some_and(|m| m > 0.0)))
            && self.state_key == other.state_key
            && self.temperature == other.temperature
            && self.pressure == other.pressure
            && self.molality == other.molality
            && self.composition == other.composition
            && self.charges == other.charges
            && self.source_temperature_bounds == other.source_temperature_bounds
    }
}

#[derive(Debug, Clone)]
pub struct InputColumn {
    pub group: usize,
    pub input: usize,
    pub kind: MeasuredInputKind,
    pub origin: f64,
    pub sigma: f64,
    /// Bounds on the standardized correction.
    pub lower: f64,
    pub upper: f64,
    /// Per unit mole fraction. Includes the fixed amount total for equilibrium.
    pub feed_direction: Vec<f64>,
}

#[derive(Debug)]
pub struct InputReconciliation {
    pub values: Vec<f64>,
    pub corrections: Vec<f64>,
    pub penalties: Vec<f64>,
    pub residuals: Vec<f64>,
    pub jacobian: Option<Matrix>,
    /// Observation count denotes an ungrouped row, as in the native chart.
    pub row_groups: Vec<usize>,
    pub column_groups: Vec<usize>,
    pub column_inputs: Vec<usize>,
    pub output_cost: f64,
    pub input_cost: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeasurementChartError {
    Minimax,
    OutputSigma,
    RelativeWeight,
    ResidualForm,
    EmptyGroup,
    RowIndex,
    OverlappingGroups,
    UnsupportedObservation,
    ConflictingState,
    DuplicateInput,
    InputSigma,
    Unit,
    Bounds,
    UnsupportedInput,
    SourceInterval,
    MolalityDomain,
    FeedTotal,
    ChargeBalance,
    Support,
    DependentSpecies,
    SingularClosure,
    FeedBox,
    BothMatrices,
    Diagonal,
    NonFinitePenalty,
    NonFiniteWhitenedOperands,
    NonFiniteWhitenedCost,
    Numerical(Error),
}
use MeasurementChartError as Refusal;
impl From<Error> for MeasurementChartError {
    fn from(e: Error) -> Self {
        Self::Numerical(e)
    }
}
type ChartResult<T> = Result<T, MeasurementChartError>;

/// Normalize a declared covariance by the supplied physical standard deviations.
/// The diagonal is checked against the declaration, never inferred from the matrix.
pub fn factor_measurement_errors(
    deviations: &[f64],
    covariance: Option<&Matrix>,
    correlation: Option<&Matrix>,
) -> ChartResult<Option<Matrix>> {
    let matrix = match (covariance, correlation) {
        (Some(_), Some(_)) => return Err(Refusal::BothMatrices),
        (None, None) => return Ok(None),
        (Some(m), _) | (_, Some(m)) => m,
    };
    let n = deviations.len();
    if matrix.rows() != n || matrix.cols() != n {
        return Err(Error::Shape.into());
    }
    finite(matrix.values())?;
    finite(deviations)?;
    if deviations.iter().any(|&v| v <= 0.0) {
        return Err(Error::InvalidInput.into());
    }
    let mut r = Matrix::from_fn(n, n, |i, j| {
        if covariance.is_some() {
            matrix[(i, j)] / (deviations[i] * deviations[j])
        } else {
            matrix[(i, j)]
        }
    });
    finite(r.values())?;
    let allowance = 64.0 * n as f64 * f64::EPSILON;
    if (0..n).any(|i| (r[(i, i)] - 1.0).abs() > allowance) {
        return Err(Refusal::Diagonal);
    }
    for i in 0..n {
        for j in 0..i {
            if (r[(i, j)] - r[(j, i)]).abs() > allowance {
                return Err(Error::NotSymmetric.into());
            }
            // LLT reads the admitted lower triangle. The dense kernel requires exact symmetry.
            r[(j, i)] = r[(i, j)];
        }
    }
    Ok(Some(cholesky(&r)?))
}

/// Normalization and electroneutrality determine the dependent increments.
fn feed_direction(
    x: &[f64],
    charges: &[i32],
    independent: usize,
    dependent: &[usize],
) -> ChartResult<Vec<f64>> {
    if independent >= x.len() || x[independent] <= 0.0 || dependent.contains(&independent) {
        return Err(Refusal::Support);
    }
    let mut dx = vec![0.0; x.len()];
    dx[independent] = 1.0;
    let z = |i: usize| f64::from(charges[i]);
    match *dependent {
        [d] if charges[d] == 0 && charges[independent] == 0 => dx[d] = -1.0,
        [d, e] if charges[d] != charges[e] => {
            dx[d] = (z(e) - z(independent)) / (z(d) - z(e));
            dx[e] = -1.0 - dx[d];
        }
        _ => return Err(Refusal::SingularClosure),
    }
    Ok(dx)
}

impl MeasurementGroup {
    fn feed(&self, anchor: &MeasurementObservationMeta) -> ChartResult<(Vec<f64>, f64)> {
        let dependent = &self.dependent_species;
        if !self.inputs.iter().any(|v| v.kind == MoleFraction) {
            if !dependent.is_empty() {
                return Err(Refusal::DependentSpecies);
            }
            return Ok((Vec::new(), 1.0));
        }
        if !matches!(anchor.kind, PressureClosed | Equilibrium) {
            return Err(Refusal::UnsupportedInput);
        }
        let mut x = anchor.composition.clone();
        if x.len() != anchor.charges.len() || x.iter().any(|v| !v.is_finite() || *v < 0.0) {
            return Err(Refusal::Support);
        }
        let mut total = x.iter().sum::<f64>();
        if anchor.kind == PressureClosed {
            if (total - 1.0).abs() > COMPOSITION_SUM_TOLERANCE {
                return Err(Refusal::FeedTotal);
            }
            total = 1.0;
        } else if !total.is_finite()
            || total <= 0.0
            || !self.feed_total_mol.is_finite()
            || self.feed_total_mol <= 0.0
            || (total - self.feed_total_mol).abs() > COMPOSITION_SUM_TOLERANCE * total
        {
            return Err(Refusal::FeedTotal);
        }
        for v in &mut x {
            *v /= total;
        }
        let charge: f64 = x
            .iter()
            .zip(&anchor.charges)
            .map(|(v, &z)| v * f64::from(z))
            .sum();
        if charge.abs() > COMPOSITION_SUM_TOLERANCE {
            return Err(Refusal::ChargeBalance);
        }
        if !matches!(dependent.len(), 1 | 2)
            || (dependent.len() == 2 && dependent[0] == dependent[1])
        {
            return Err(Refusal::DependentSpecies);
        }
        if dependent.iter().any(|&i| i >= x.len() || x[i] <= 0.0) {
            return Err(Refusal::Support);
        }
        Ok((x, total))
    }

    fn append_columns(
        &self,
        observations: &[MeasurementObservationMeta],
        g: usize,
        columns: &mut Vec<InputColumn>,
    ) -> ChartResult<()> {
        let anchor = &observations[self.rows[0]];
        let objective = self.rows.iter().any(|&i| observations[i].objective());
        let osmotic = self
            .rows
            .iter()
            .any(|&i| observations[i].kind == OsmoticCoefficient);
        let (x, total) = self.feed(anchor)?;
        let mut minimum = x.clone();
        let mut maximum = x.clone();
        let mut targets = HashSet::new();
        for (j, input) in self.inputs.iter().enumerate() {
            let MeasuredInput {
                kind,
                species,
                sigma,
                lower,
                upper,
                ..
            } = *input;
            if !sigma.is_finite() || sigma < 0.0 {
                return Err(Refusal::InputSigma);
            }
            if !lower.is_finite()
                || !upper.is_finite()
                || lower > upper
                || (sigma > 0.0 && lower == upper)
            {
                return Err(Refusal::Bounds);
            }
            if !targets.insert((kind, if kind == MoleFraction { species } else { 0 })) {
                return Err(Refusal::DuplicateInput);
            }
            let unit = match kind {
                Temperature => "K",
                Pressure => "Pa",
                MoleFraction => "mol/mol",
                Molality => "mol/kg",
            };
            if input.unit != unit {
                return Err(Refusal::Unit);
            }
            if (anchor.kind == LogEquilibriumConstant && kind != Temperature)
                || (anchor.ionic()
                    && (anchor.composition.iter().filter(|&&v| v == 1.0).count() != 1
                        || anchor.composition.iter().any(|&v| v != 0.0 && v != 1.0)))
            {
                return Err(Refusal::UnsupportedInput);
            }
            let mut dx = Vec::new();
            let origin = match kind {
                Temperature | Pressure => {
                    if lower <= 0.0 {
                        return Err(Refusal::Bounds);
                    }
                    if kind == Temperature
                        && anchor.kind == LogEquilibriumConstant
                        && anchor
                            .source_temperature_bounds
                            .is_some_and(|(lo, hi)| !(lower >= lo && upper <= hi))
                    {
                        return Err(Refusal::SourceInterval);
                    }
                    if kind == Temperature {
                        anchor.temperature
                    } else {
                        anchor.pressure
                    }
                }
                Molality => {
                    if !anchor.ionic() {
                        return Err(Refusal::UnsupportedInput);
                    }
                    if lower < if osmotic { OSMOTIC_MOLALITY_FLOOR } else { 0.0 } {
                        return Err(Refusal::MolalityDomain);
                    }
                    anchor.molality
                }
                MoleFraction => {
                    dx = feed_direction(&x, &anchor.charges, species, &self.dependent_species)?;
                    Some(x[species])
                }
            }
            .ok_or(Refusal::UnsupportedInput)?;
            if !origin.is_finite() || origin < lower || origin > upper {
                return Err(Refusal::Bounds);
            }
            // Accumulate extrema over the entire Cartesian box in fractions before scaling.
            for (i, v) in dx.iter_mut().enumerate() {
                let a = *v * (lower - origin);
                let b = *v * (upper - origin);
                minimum[i] += a.min(b);
                maximum[i] += a.max(b);
                *v *= total;
            }
            if objective && sigma > 0.0 {
                let (lower, upper) = ((lower - origin) / sigma, (upper - origin) / sigma);
                finite(&[lower, upper])?;
                finite(&dx)?;
                columns.push(InputColumn {
                    group: g,
                    input: j,
                    kind,
                    origin,
                    sigma,
                    lower,
                    upper,
                    feed_direction: dx,
                });
            }
        }
        if minimum.iter().any(|&v| v < -COMPOSITION_SUM_TOLERANCE)
            || maximum.iter().any(|&v| v > 1.0 + COMPOSITION_SUM_TOLERANCE)
        {
            return Err(Refusal::FeedBox);
        }
        Ok(())
    }
}

#[derive(Debug)]
pub struct MeasurementChart<'a> {
    parameters: usize,
    observations: &'a [MeasurementObservationMeta],
    uncertainty: &'a MeasurementUncertainty,
    membership: Vec<usize>,
    rows: Vec<usize>,
    columns: Vec<InputColumn>,
    factor: Option<Matrix>,
}

impl<'a> MeasurementChart<'a> {
    pub fn new(
        parameters: usize,
        observations: &'a [MeasurementObservationMeta],
        uncertainty: &'a MeasurementUncertainty,
        minimax: bool,
    ) -> ChartResult<Self> {
        if minimax {
            return Err(Refusal::Minimax);
        }
        let n = observations.len();
        if uncertainty.output_sigma.len() != n {
            return Err(Refusal::OutputSigma);
        }
        let mut rows = Vec::new();
        let mut deviations = Vec::new();
        for (i, row) in observations.iter().enumerate() {
            if row.kind == Stability {
                continue;
            }
            if row.weight != 0.0 && row.weight != 1.0 {
                return Err(Refusal::RelativeWeight);
            }
            if !row.difference {
                return Err(Refusal::ResidualForm);
            }
            if row.objective() {
                let sigma = uncertainty.output_sigma[i];
                if !sigma.is_finite() || sigma <= 0.0 {
                    return Err(Refusal::OutputSigma);
                }
                rows.push(i);
                deviations.push(sigma);
            }
        }
        let mut membership = vec![n; n];
        let mut columns = Vec::new();
        for (g, group) in uncertainty.groups.iter().enumerate() {
            let first = *group.rows.first().ok_or(Refusal::EmptyGroup)?;
            let anchor = observations.get(first).ok_or(Refusal::RowIndex)?;
            if anchor.kind == FixedDirect && !group.inputs.is_empty() {
                return Err(Refusal::UnsupportedInput);
            }
            for &i in &group.rows {
                let row = observations.get(i).ok_or(Refusal::RowIndex)?;
                if membership[i] != n {
                    return Err(Refusal::OverlappingGroups);
                }
                membership[i] = g;
                if matches!(row.kind, Stability | Addition | Unsupported) {
                    return Err(Refusal::UnsupportedObservation);
                }
                if !anchor.same_state(row) {
                    return Err(Refusal::ConflictingState);
                }
            }
            group.append_columns(observations, g, &mut columns)?;
        }
        rows.extend(n..n + columns.len());
        deviations.extend(columns.iter().map(|c| c.sigma));
        let factor = factor_measurement_errors(
            &deviations,
            uncertainty.covariance.as_ref(),
            uncertainty.correlation.as_ref(),
        )?;
        Ok(Self {
            parameters,
            observations,
            uncertainty,
            membership,
            rows,
            columns,
            factor,
        })
    }

    pub fn columns(&self) -> &[InputColumn] {
        &self.columns
    }
    pub fn width(&self) -> usize {
        self.columns.len()
    }
    pub fn membership(&self) -> &[usize] {
        &self.membership
    }
    pub fn rows(&self) -> &[usize] {
        &self.rows
    }
    pub fn factor(&self) -> Option<&Matrix> {
        self.factor.as_ref()
    }

    /// Append standardized input bounds to the model parameter bounds.
    pub fn bounds(&self, lower: &mut Vec<f64>, upper: &mut Vec<f64>) -> ChartResult<()> {
        if lower.len() != self.parameters || upper.len() != self.parameters {
            return Err(Error::Shape.into());
        }
        lower.extend(self.columns.iter().map(|c| c.lower));
        upper.extend(self.columns.iter().map(|c| c.upper));
        Ok(())
    }

    fn corrections<'p>(&self, point: &'p [f64]) -> ChartResult<&'p [f64]> {
        if point.len() != self.parameters + self.width() {
            return Err(Error::Shape.into());
        }
        finite(point)?;
        let u = &point[self.parameters..];
        if self
            .columns
            .iter()
            .zip(u)
            .any(|(c, &v)| v < c.lower || v > c.upper)
        {
            return Err(Refusal::Bounds);
        }
        Ok(u)
    }

    /// Always rebuild from measured states, even when a preceding trial failed.
    pub fn apply(&self, point: &[f64]) -> ChartResult<Vec<MeasurementObservationMeta>> {
        let u = self.corrections(point)?;
        let mut out = self.observations.to_vec();
        for (c, &v) in self.columns.iter().zip(u) {
            let change = c.sigma * v;
            let value = Some(c.origin + change);
            for &i in &self.uncertainty.groups[c.group].rows {
                let row = &mut out[i];
                match c.kind {
                    Temperature => row.temperature = value,
                    Pressure => row.pressure = value,
                    Molality => row.molality = value,
                    MoleFraction => {
                        for (x, dx) in row.composition.iter_mut().zip(&c.feed_direction) {
                            *x += dx * change;
                        }
                        finite(&row.composition)?;
                    }
                }
            }
        }
        Ok(out)
    }

    /// Gather objective rows, solve L z = e, and scatter into the original row order.
    /// Excluded rows do not participate in the solve.
    pub fn whiten(
        &self,
        residuals: &mut [f64],
        mut jacobian: Option<&mut Matrix>,
    ) -> crate::Result<()> {
        if residuals.len() != self.observations.len() + self.width()
            || jacobian.as_ref().is_some_and(|j| {
                j.rows() != residuals.len() || j.cols() != self.parameters + self.width()
            })
        {
            return Err(Error::Shape);
        }
        finite(residuals)?;
        if let Some(j) = &jacobian {
            finite(j.values())?;
        }
        let Some(l) = &self.factor else {
            return Ok(());
        };
        let mut rhs: Vec<_> = self.rows.iter().map(|&i| residuals[i]).collect();
        for (&i, v) in self.rows.iter().zip(triangular_solve(l, &rhs, false)?) {
            residuals[i] = v;
        }
        if let Some(j) = &mut jacobian {
            for c in 0..j.cols() {
                for (v, &i) in rhs.iter_mut().zip(&self.rows) {
                    *v = j[(i, c)];
                }
                for (&i, v) in self.rows.iter().zip(triangular_solve(l, &rhs, false)?) {
                    j[(i, c)] = v;
                }
            }
        }
        Ok(())
    }

    /// Differences and their actions are in physical output units. Jacobian columns
    /// are model optimizer actions, then actions per physical input unit along each
    /// column's direction. Only members of the column's group receive that action.
    /// Stability has a separate cost and is excluded here.
    pub fn reconcile(
        &self,
        point: &[f64],
        differences: &[f64],
        actions: Option<&Matrix>,
    ) -> ChartResult<InputReconciliation> {
        let u = self.corrections(point)?;
        let n = self.observations.len();
        if differences.len() != n
            || actions.is_some_and(|a| a.rows() != n || a.cols() != point.len())
        {
            return Err(Error::Shape.into());
        }
        let mut residuals = vec![0.0; n];
        residuals.extend_from_slice(u);
        let mut jacobian = actions.map(|_| Matrix::zeros(residuals.len(), point.len()));
        for &i in &self.rows[..self.rows.len() - self.width()] {
            let sigma = self.uncertainty.output_sigma[i];
            residuals[i] = differences[i] / sigma;
            if let (Some(a), Some(j)) = (actions, &mut jacobian) {
                for c in 0..self.parameters {
                    j[(i, c)] = a[(i, c)] / sigma;
                }
                for (k, col) in self.columns.iter().enumerate() {
                    if self.membership[i] == col.group {
                        let c = self.parameters + k;
                        j[(i, c)] = a[(i, c)] * col.sigma / sigma;
                    }
                }
            }
        }
        if let Some(j) = &mut jacobian {
            for k in 0..self.width() {
                j[(n + k, self.parameters + k)] = 1.0;
            }
        }
        if !u.iter().map(|v| 0.5 * v * v).sum::<f64>().is_finite() {
            return Err(Refusal::NonFinitePenalty);
        }
        self.whiten(&mut residuals, jacobian.as_mut())
            .map_err(|e| {
                if self.factor.is_some() && e == Error::NonFinite {
                    Refusal::NonFiniteWhitenedOperands
                } else {
                    e.into()
                }
            })?;
        let penalties: Vec<_> = residuals[n..].iter().map(|v| v * v).collect();
        let output_cost = 0.5 * residuals[..n].iter().map(|v| v * v).sum::<f64>();
        let input_cost = 0.5 * penalties.iter().sum::<f64>();
        if !(output_cost + input_cost).is_finite() {
            return Err(if self.factor.is_some() {
                Refusal::NonFiniteWhitenedCost
            } else {
                Error::NonFinite.into()
            });
        }
        let column_groups: Vec<_> = self.columns.iter().map(|c| c.group).collect();
        let mut row_groups = self.membership.clone();
        row_groups.extend_from_slice(&column_groups);
        Ok(InputReconciliation {
            values: self
                .columns
                .iter()
                .zip(u)
                .map(|(c, v)| c.origin + c.sigma * v)
                .collect(),
            corrections: u.to_vec(),
            penalties,
            residuals,
            jacobian,
            row_groups,
            column_groups,
            column_inputs: self.columns.iter().map(|c| c.input).collect(),
            output_cost,
            input_cost,
        })
    }
}
