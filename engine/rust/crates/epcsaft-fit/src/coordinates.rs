//! Affine charts over admitted EOS slots and source-basis reaction laws.
//! Physical rows are sparse EOS targets, dense EOS targets, then reactions.
use crate::{
    Error, Result, covariance, finite,
    linear::{Matrix, least_squares},
};
use std::collections::{BTreeMap, BTreeSet};

/// Source ln K = a + b/T + c ln(T/Tref) + d T + e/T² + f T².
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ReactionLogPolynomial {
    pub a: f64,
    pub b: f64,
    pub c: f64,
    pub d: f64,
    pub reference_temperature: f64,
    pub temperature_min: f64,
    pub temperature_max: f64, // K
    pub standard_state_id: String,
    pub e: f64,
    pub f: f64,
}
impl ReactionLogPolynomial {
    pub fn source_coefficients(&self) -> [f64; 4] {
        [self.a, self.b, self.c, self.d]
    }
    /// Import the native (constant, reciprocal, logarithm, linear) coefficients
    /// without changing the source basis, validity interval or higher terms.
    pub fn set_source_coefficients(&mut self, coefficients: [f64; 4]) {
        [self.a, self.b, self.c, self.d] = coefficients;
    }

    fn check_target(&self, target: &ReactionCoordinate) -> Result<()> {
        finite(&[self.a, self.b, self.c, self.d, self.e, self.f])?;
        if target.coefficient == ReactionCoefficient::EnthalpyShift
            && !(self.temperature_min..=self.temperature_max).contains(&target.pivot_temperature)
        {
            return Err(Error::InvalidInput);
        }
        Ok(())
    }
}
pub type CalibrationLaws = BTreeMap<String, ReactionLogPolynomial>;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
pub enum ReactionCoefficient {
    #[default]
    A,
    B,
    /// Native source C multiplies ln(T/Tref).
    C,
    /// Native source D multiplies T.
    D,
    EnthalpyShift,
    LogShift,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct ReactionCoordinate {
    pub name: String,
    pub coefficient: ReactionCoefficient,
    /// K, required for an enthalpy shift in J/mol.
    pub pivot_temperature: f64,
    pub log_shifts: BTreeMap<String, f64>,
}
impl ReactionCoordinate {
    pub fn shift(&self) -> bool {
        matches!(
            self.coefficient,
            ReactionCoefficient::EnthalpyShift | ReactionCoefficient::LogShift
        )
    }
    pub fn multiplier(&self, reaction: &str) -> f64 {
        if self.coefficient == ReactionCoefficient::LogShift {
            self.log_shifts.get(reaction).copied().unwrap_or(0.)
        } else {
            f64::from(self.name == reaction)
        }
    }
    fn destinations(&self) -> impl Iterator<Item = (&str, f64)> {
        let log = self.coefficient == ReactionCoefficient::LogShift;
        (!log)
            .then_some((self.name.as_str(), 1.))
            .into_iter()
            .chain(
                self.log_shifts
                    .iter()
                    .map(|(name, &weight)| (name.as_str(), weight)),
            )
    }
}

/// Coefficient direction in source order (1, 1/T, ln(T/Tref), T).
/// Invalid enthalpy pivots are refused at chart admission.
pub fn reaction_direction(target: &ReactionCoordinate) -> [f64; 4] {
    use ReactionCoefficient::*;
    match target.coefficient {
        A | LogShift => [1., 0., 0., 0.],
        B => [0., 1., 0., 0.],
        C => [0., 0., 1., 0.],
        D => [0., 0., 0., 1.],
        EnthalpyShift => {
            // SI defining constants, as in core/physical_constants.hpp.
            const R: f64 = 6.02214076e23 * 1.380649e-23;
            [1. / (R * target.pivot_temperature), -1. / R, 0., 0.]
        }
    }
}

/// Coefficients of -log10 K = A/T + B + C T; refuses nonzero c, e or f.
pub fn reaction_log10_reciprocal(law: &ReactionLogPolynomial) -> Result<[f64; 3]> {
    finite(&[law.a, law.b, law.c, law.d, law.e, law.f])?;
    if law.c != 0. || law.e != 0. || law.f != 0. {
        return Err(Error::InvalidInput);
    }
    Ok([law.b, law.a, law.d].map(|x| -x / std::f64::consts::LN_10))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum ParameterFamily {
    SegmentCount,
    SigmaConstant,
    DispersionEnergyOverK,
    Kij,
    Lij,
    AssociationEnergyOverK,
    AssociationVolume,
    BornDiameter,
    DebyeHuckelDiameter,
    PackingDiameter,
    IonSuppressionCoefficient,
    BornCDielectric,
    IonicRegionRelativePermittivity,
    /// K, slope multiplying (1/T - 1/Tref).
    KijReciprocalTemperatureSlope,
    DielectricVolume,
    DielectricTemperature,
    CationPairMixing,
    CationTripleMixing,
    TemperatureLawCoefficient,
    PathwayWeight,
    MsaDiameter,
    DipoleMoment,
    QuadrupoleMoment,
    SigmaTermAmplitude,
    PermittivityTermCoefficient,
    ContactDistance,
    KijQQ,
    KijMuQ,
}
impl ParameterFamily {
    fn moment(self) -> bool {
        matches!(self, Self::DipoleMoment | Self::QuadrupoleMoment)
    }
    fn pair(self) -> bool {
        use ParameterFamily::*;
        matches!(
            self,
            Kij | Lij
                | KijReciprocalTemperatureSlope
                | AssociationEnergyOverK
                | AssociationVolume
                | ContactDistance
                | KijQQ
                | KijMuQ
        )
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ActiveParameter {
    pub family: ParameterFamily,
    pub indices: Vec<usize>,
}
/// Component and term arrays, scalars at zero, square pair arrays in row-major order.
pub type ParameterMap = BTreeMap<ParameterFamily, Vec<f64>>;
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ParameterValues {
    pub values: ParameterMap,
    pub temperature_law_term_law: Vec<usize>,
    pub temperature_law_term_power: Vec<i32>,
    pub temperature_law_reference_k: Vec<f64>,
}
impl ParameterValues {
    fn slots(&self, target: &CoordinateTarget) -> Result<&[f64]> {
        let values = self.values.get(&target.family).ok_or(Error::InvalidInput)?;
        if target.indices.is_empty() || target.indices.iter().any(|&i| i >= values.len()) {
            return Err(Error::Shape);
        }
        if target.family.pair() {
            let n = values.len().isqrt();
            let first = target.indices[0];
            let (row, column) = (first / n, first % n);
            let valid = if row == column {
                target.indices.len() == 1
                    && matches!(
                        target.family,
                        ParameterFamily::AssociationEnergyOverK
                            | ParameterFamily::AssociationVolume
                    )
            } else {
                row < column && target.indices.as_slice() == [first, column * n + row]
            };
            if n * n != values.len() || !valid {
                return Err(Error::Shape);
            }
        }
        Ok(values)
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct CoordinateTarget {
    pub family: ParameterFamily,
    /// Flattened slots including both entries of each reciprocal pair.
    pub indices: Vec<usize>,
    pub coefficient: f64,
}
impl CoordinateTarget {
    pub fn new(family: ParameterFamily, indices: Vec<usize>) -> Self {
        Self {
            family,
            indices,
            coefficient: 1.,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AffineScale {
    pub origin: f64,
    pub scale: f64,
}
impl AffineScale {
    pub fn encode(self, value: f64) -> f64 {
        (value - self.origin) / self.scale
    }
    pub fn decode(self, coordinate: f64) -> f64 {
        self.origin + self.scale * coordinate
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct Coordinate {
    pub targets: Vec<CoordinateTarget>,
    pub origin: f64,
    pub scale: f64,
    /// Inclusive bounds in base-value units. The default infinities mark
    /// unspecified endpoints. Supply finite endpoints before chart admission.
    pub lower: f64,
    pub upper: f64,
    pub reaction: Option<ReactionCoordinate>,
}
impl Default for Coordinate {
    fn default() -> Self {
        Self {
            targets: vec![],
            origin: 0.,
            scale: 1.,
            lower: f64::NEG_INFINITY,
            upper: f64::INFINITY,
            reaction: None,
        }
    }
}
impl Coordinate {
    pub fn affine(&self) -> AffineScale {
        AffineScale {
            origin: self.origin,
            scale: self.scale,
        }
    }
    fn value(&self, u: f64) -> f64 {
        self.affine().decode(u).clamp(self.lower, self.upper)
    }
}
#[derive(Clone, Debug, Default, PartialEq)]
pub struct DenseAffineBlock {
    pub targets: Vec<CoordinateTarget>,
    pub offset: Vec<f64>,
    /// Row major, columns are targetless non-reaction coordinates in declaration order.
    pub matrix: Vec<f64>,
}
#[derive(Clone, Debug, Default, PartialEq)]
pub struct CoordinateSet {
    pub coordinates: Vec<Coordinate>,
    pub dense: Option<DenseAffineBlock>,
}

/// Convert selected T0..T3 Chebyshev terms and x^4 center/T to the
/// reference-temperature polynomial and reciprocal slope (Eq. 3.24).
pub fn chebyshev_reciprocal_map(
    parameters: &ParameterValues,
    targets: Vec<CoordinateTarget>,
    center: f64,
    half_width: f64,
    reference: f64,
    terms: &[usize],
) -> Result<DenseAffineBlock> {
    if targets.len() != 5 || terms.is_empty() || terms.len() > 5 {
        return Err(Error::Shape);
    }
    finite(&[center, half_width, reference])?;
    if center <= 0. || half_width <= 0. || reference <= 0. {
        return Err(Error::InvalidInput);
    }
    let mut law = None;
    for (target, power) in targets.iter().zip([0, 1, 2, 3, -1]) {
        let &[i] = target.indices.as_slice() else {
            return Err(Error::Shape);
        };
        let &id = parameters
            .temperature_law_term_law
            .get(i)
            .ok_or(Error::Shape)?;
        if target.family != ParameterFamily::TemperatureLawCoefficient
            || target.coefficient != 1.
            || parameters.temperature_law_term_power.get(i) != Some(&power)
            || law.replace(id).is_some_and(|prev| id != prev)
        {
            return Err(Error::InvalidInput);
        }
    }
    let &stored = parameters
        .temperature_law_reference_k
        .get(law.ok_or(Error::Shape)?)
        .ok_or(Error::Shape)?;
    finite(&[stored])?;
    const TEMPERATURE_REFERENCE_TOLERANCE: f64 = 1e-12;
    if (stored - reference).abs() > TEMPERATURE_REFERENCE_TOLERANCE * reference.max(1.) {
        return Err(Error::InvalidInput);
    }
    let mut matrix = vec![0.; 5 * terms.len()];
    let t = center;
    let d = reference - t;
    let w = half_width;
    for (j, &term) in terms.iter().enumerate() {
        if term >= 5 || terms[..j].contains(&term) {
            return Err(Error::InvalidInput);
        }
        // Keep the reciprocal column's constant as d^4 t/(w^4 reference)
        // to avoid cancellation near the reference temperature.
        let a = match term {
            0 => [1., 0., 0., 0., 0.],
            1 => [d / w, 1. / w, 0., 0., 0.],
            2 => [
                2. * (d / w).powi(2) - 1.,
                4. * d / w.powi(2),
                2. / w.powi(2),
                0.,
                0.,
            ],
            3 => [
                4. * (d / w).powi(3) - 3. * d / w,
                (12. * (d / w).powi(2) - 3.) / w,
                12. * d / w.powi(3),
                4. / w.powi(3),
                0.,
            ],
            _ => {
                let r = t / w.powi(4);
                [
                    r * d.powi(4) / reference,
                    r * (t * t + d * (-2. * t + 3. * d)),
                    r * (3. * d - t),
                    r,
                    r * t.powi(4),
                ]
            }
        };
        finite(&a)?;
        for (i, value) in a.into_iter().enumerate() {
            matrix[i * terms.len() + j] = value
        }
    }
    Ok(DenseAffineBlock {
        targets,
        offset: vec![0.; 5],
        matrix,
    })
}

pub fn validate(
    set: &CoordinateSet,
    parameters: &ParameterValues,
    laws: &CalibrationLaws,
) -> Result<()> {
    set.start(parameters, laws).map(|_| ())
}

impl CoordinateSet {
    fn sparse(&self) -> impl Iterator<Item = (usize, &CoordinateTarget)> {
        self.coordinates
            .iter()
            .enumerate()
            .flat_map(|(j, c)| c.targets.iter().map(move |t| (j, t)))
    }
    fn reactions(&self) -> impl Iterator<Item = (usize, &ReactionCoordinate)> {
        self.coordinates
            .iter()
            .enumerate()
            .filter_map(|(j, c)| c.reaction.as_ref().map(|r| (j, r)))
    }
    fn targets(&self) -> impl Iterator<Item = &CoordinateTarget> {
        self.sparse()
            .map(|(_, t)| t)
            .chain(self.dense.iter().flat_map(|b| &b.targets))
    }
    pub fn physical_count(&self) -> usize {
        self.targets().count() + self.reactions().count()
    }
    pub fn active_parameters(&self) -> Vec<ActiveParameter> {
        self.targets()
            .map(|t| ActiveParameter {
                family: t.family,
                indices: t.indices.clone(),
            })
            .collect()
    }
    pub fn tie(&self) -> Result<Vec<usize>> {
        if self.dense.is_some() {
            return Err(Error::InvalidInput);
        }
        Ok(self
            .sparse()
            .map(|(j, _)| j)
            .chain(self.reactions().map(|(j, _)| j))
            .collect())
    }
    /// Encoded optimizer box. Admission checks the declaration before use.
    pub fn optimizer_bounds(&self) -> (Vec<f64>, Vec<f64>) {
        self.coordinates
            .iter()
            .map(|c| (c.affine().encode(c.lower), c.affine().encode(c.upper)))
            .unzip()
    }
    fn in_box(&self, u: &[f64]) -> bool {
        u.len() == self.coordinates.len()
            && self.coordinates.iter().zip(u).all(|(c, &x)| {
                x.is_finite() && x >= c.affine().encode(c.lower) && x <= c.affine().encode(c.upper)
            })
    }
    pub fn within_bounds(&self, optimizer: &[f64]) -> bool {
        self.check(None).is_ok() && self.in_box(optimizer)
    }

    // A single admission path for chart structure, rank and (when supplied) dense starts.
    fn check(&self, start: Option<(&ParameterValues, &mut [f64])>) -> Result<Vec<usize>> {
        if self.coordinates.is_empty() {
            return Err(Error::InvalidInput);
        }
        let mut columns = vec![];
        for (j, c) in self.coordinates.iter().enumerate() {
            finite(&[c.origin, c.scale])?;
            if c.scale <= 0.
                || c.lower.is_nan()
                || c.upper.is_nan()
                || c.lower > c.upper
                || c.reaction.is_some() && !c.targets.is_empty()
            {
                return Err(Error::InvalidInput);
            }
            if c.targets.is_empty() && c.reaction.is_none() {
                columns.push(j)
            }
            for t in &c.targets {
                let k = t.coefficient;
                finite(&[k, k * c.scale])?;
                let bound = k * if k > 0. { c.lower } else { c.upper };
                if k == 0. || t.family.moment() && (bound.is_nan() || bound <= 0.) {
                    return Err(Error::InvalidInput);
                }
            }
        }
        let mut seen = BTreeSet::new();
        for t in self.targets() {
            if t.indices.is_empty() || t.indices.iter().any(|&i| !seen.insert((t.family, i))) {
                return Err(Error::InvalidInput);
            }
        }
        let mut names = BTreeSet::new();
        for (_, r) in self.reactions() {
            if r.coefficient == ReactionCoefficient::LogShift {
                if !r.name.is_empty() || r.log_shifts.len() < 2 {
                    return Err(Error::InvalidInput);
                }
            } else if !r.log_shifts.is_empty() {
                return Err(Error::InvalidInput);
            }
            if r.coefficient == ReactionCoefficient::EnthalpyShift
                && !(r.pivot_temperature.is_finite() && r.pivot_temperature > 0.)
            {
                return Err(Error::InvalidInput);
            }
            for (name, k) in r.destinations() {
                if name.is_empty()
                    || !k.is_finite()
                    || k == 0.
                    || !names.insert((name, r.coefficient))
                {
                    return Err(Error::InvalidInput);
                }
            }
        }
        if let Some(block) = &self.dense {
            block.check(&self.coordinates, &columns, start)?
        } else if !columns.is_empty() {
            return Err(Error::Shape);
        }
        Ok(columns)
    }

    /// Resolve a point from immutable EOS values and already admitted named laws.
    pub fn start(&self, parameters: &ParameterValues, laws: &CalibrationLaws) -> Result<Vec<f64>> {
        let mut point = vec![0.; self.coordinates.len()];
        self.check(Some((parameters, &mut point)))?;
        for (j, c) in self.coordinates.iter().enumerate() {
            let q = if let Some(r) = &c.reaction {
                for (name, _) in r.destinations() {
                    laws.get(name).ok_or(Error::InvalidInput)?.check_target(r)?;
                }
                if r.shift() {
                    if c.lower == c.upper { c.lower } else { 0. }
                } else {
                    laws[&r.name].source_coefficients()[r.coefficient as usize]
                }
            } else if let Some(initial) = c.targets.first() {
                let stored = parameters.slots(initial)?[initial.indices[0]];
                let q = if c.lower == c.upper && stored == initial.coefficient * c.lower {
                    c.lower
                } else {
                    stored / initial.coefficient
                };
                let identity = c.targets.iter().all(|t| t.coefficient == 1.);
                for t in &c.targets {
                    let mapped = t.coefficient * q;
                    let values = parameters.slots(t)?;
                    for &i in &t.indices {
                        let y = values[i];
                        finite(&[mapped, y])?;
                        let allowance = if identity {
                            0.
                        } else {
                            8. * f64::EPSILON * y.abs().max(mapped.abs())
                        };
                        if (y - mapped).abs() > allowance {
                            return Err(Error::InvalidInput);
                        }
                    }
                }
                q
            } else {
                continue;
            };
            point[j] = c.affine().encode(q);
        }
        if !self.in_box(&point) {
            return Err(Error::InvalidInput);
        }
        Ok(point)
    }

    pub fn physical(&self, optimizer: &[f64]) -> Result<Vec<f64>> {
        let columns = self.check(None)?;
        if optimizer.len() != self.coordinates.len() {
            return Err(Error::Shape);
        }
        if !self.in_box(optimizer) {
            return Err(Error::InvalidInput);
        }
        let q = |j: usize| self.coordinates[j].value(optimizer[j]);
        let mut out = Vec::with_capacity(self.physical_count());
        out.extend(self.sparse().map(|(j, t)| t.coefficient * q(j)));
        if let Some(b) = &self.dense {
            for (&offset, row) in b.offset.iter().zip(b.matrix.chunks_exact(columns.len())) {
                out.push(
                    row.iter()
                        .zip(&columns)
                        .fold(offset, |v, (&a, &j)| v + a * q(j)),
                );
            }
        }
        out.extend(self.reactions().map(|(j, _)| q(j)));
        finite(&out)?;
        Ok(out)
    }

    /// Exact d(physical)/d(optimizer) in physical row order, including shifts.
    pub fn jacobian(&self) -> Result<Matrix> {
        let columns = self.check(None)?;
        let mut map = Matrix::zeros(self.physical_count(), self.coordinates.len());
        let mut row = 0;
        for (j, t) in self.sparse() {
            map[(row, j)] = t.coefficient * self.coordinates[j].scale;
            row += 1;
        }
        if let Some(b) = &self.dense {
            for a in b.matrix.chunks_exact(columns.len()) {
                for (&k, &j) in a.iter().zip(&columns) {
                    map[(row, j)] = k * self.coordinates[j].scale
                }
                row += 1;
            }
        }
        for (j, _) in self.reactions() {
            map[(row, j)] = self.coordinates[j].scale;
            row += 1;
        }
        Ok(map)
    }
    pub fn optimizer_gradient(&self, physical: &[f64]) -> Result<Vec<f64>> {
        self.jacobian()?.transpose().apply(physical)
    }
    pub fn physical_covariance(&self, optimizer: &Matrix) -> Result<Matrix> {
        covariance::propagate(optimizer, &self.jacobian()?)
    }

    pub fn apply_parameters(
        &self,
        baseline: &ParameterValues,
        optimizer: &[f64],
    ) -> Result<ParameterValues> {
        let mut out = baseline.clone();
        for (t, value) in self.targets().zip(self.physical(optimizer)?) {
            baseline.slots(t)?;
            let slots = out.values.get_mut(&t.family).ok_or(Error::InvalidInput)?;
            for &i in &t.indices {
                slots[i] = value
            }
        }
        Ok(out)
    }

    /// Absolute source coefficients precede additive shifts, regardless of order.
    pub fn apply_reaction_laws(
        &self,
        baseline: &CalibrationLaws,
        optimizer: &[f64],
    ) -> Result<CalibrationLaws> {
        self.check(None)?;
        if !self.in_box(optimizer) {
            return Err(Error::InvalidInput);
        }
        let mut out = baseline.clone();
        for shift in [false, true] {
            for (j, r) in self.reactions().filter(|(_, r)| r.shift() == shift) {
                let value = self.coordinates[j].value(optimizer[j]);
                let direction = reaction_direction(r);
                for (name, multiplier) in r.destinations() {
                    let law = out.get_mut(name).ok_or(Error::InvalidInput)?;
                    law.check_target(r)?;
                    if shift {
                        let delta = value * multiplier;
                        if delta != 0. {
                            law.a += delta * direction[0];
                            law.b += delta * direction[1];
                        }
                    } else {
                        let mut coefficients = law.source_coefficients();
                        coefficients[r.coefficient as usize] = value;
                        law.set_source_coefficients(coefficients);
                    }
                    finite(&law.source_coefficients())?;
                }
            }
        }
        Ok(out)
    }
}

impl DenseAffineBlock {
    fn check(
        &self,
        coordinates: &[Coordinate],
        columns: &[usize],
        start: Option<(&ParameterValues, &mut [f64])>,
    ) -> Result<()> {
        let (m, n) = (self.targets.len(), columns.len());
        if n == 0 || m < n || self.offset.len() != m || m.checked_mul(n) != Some(self.matrix.len())
        {
            return Err(Error::Shape);
        }
        finite(&self.offset)?;
        let mut normalized = Matrix::zeros(m, n);
        let mut norms = vec![0.; m];
        let mut rhs = vec![0.; m];
        let mut stored = vec![0.; m];
        for (i, row) in self.matrix.chunks_exact(n).enumerate() {
            let target = &self.targets[i];
            if target.coefficient != 1. {
                return Err(Error::InvalidInput);
            }
            let mut minimum = self.offset[i];
            let norm = row.iter().fold(0_f64, |v, a| v.max(a.abs()));
            norms[i] = norm;
            for (j, (&a, &column)) in row.iter().zip(columns).enumerate() {
                let c = &coordinates[column];
                finite(&[a, a * c.scale])?;
                if a != 0. {
                    minimum += a * if a > 0. { c.lower } else { c.upper };
                }
                if norm > 0. {
                    normalized[(i, j)] = a / norm
                }
            }
            if target.family.moment() && (minimum.is_nan() || minimum <= 0.) {
                return Err(Error::InvalidInput);
            }
            if let Some((parameters, _)) = &start {
                let values = parameters.slots(target)?;
                stored[i] = values[target.indices[0]];
                if target.indices.iter().any(|&k| values[k] != stored[i]) {
                    return Err(Error::InvalidInput);
                }
                rhs[i] = stored[i] - self.offset[i];
                if norm > 0. {
                    rhs[i] /= norm
                }
            }
        }
        // Column-pivoted Householder QR, Eigen's default diagonal-size cutoff.
        let solve = least_squares(&normalized, &rhs, n as f64 * f64::EPSILON)?;
        if solve.rank != n {
            return Err(Error::Singular);
        }
        let Some((_, point)) = start else {
            return Ok(());
        };
        let mut base = solve.solution;
        finite(&base)?;
        for (&j, q) in columns.iter().zip(&mut base) {
            let c = &coordinates[j];
            point[j] = c.affine().encode(q.clamp(c.lower, c.upper));
            *q = c.value(point[j]);
        }
        let coupled = self.component_norms(&rhs, n);
        for (i, row) in self.matrix.chunks_exact(n).enumerate() {
            let mut value = self.offset[i];
            let mut magnitude = value.abs() + stored[i].abs();
            for (&a, &x) in row.iter().zip(&base) {
                value += a * x;
                magnitude += (a * x).abs();
            }
            // Native componentwise reconstruction allowance, including QR error on zero rows.
            let allowance = 64. * m as f64 * f64::EPSILON * (magnitude + norms[i] * coupled[i]);
            finite(&[value, allowance])?;
            if (value - stored[i]).abs() > allowance {
                return Err(Error::InvalidInput);
            }
        }
        Ok(())
    }

    // Connected rows share QR roundoff only through nonzero columns.
    fn component_norms(&self, rhs: &[f64], n: usize) -> Vec<f64> {
        let mut seen = vec![false; rhs.len()];
        let mut visited = vec![false; n];
        let mut norms = vec![0.; rhs.len()];
        for seed in 0..rhs.len() {
            if seen[seed] {
                continue;
            }
            seen[seed] = true;
            let mut rows = vec![seed];
            let mut head = 0;
            let mut square = 0.;
            while head < rows.len() {
                let i = rows[head];
                head += 1;
                square += rhs[i] * rhs[i];
                for (j, done) in visited.iter_mut().enumerate() {
                    if *done || self.matrix[i * n + j] == 0. {
                        continue;
                    }
                    *done = true;
                    for (k, found) in seen.iter_mut().enumerate() {
                        if !*found && self.matrix[k * n + j] != 0. {
                            *found = true;
                            rows.push(k)
                        }
                    }
                }
            }
            for i in rows {
                norms[i] = square.sqrt()
            }
        }
        norms
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ParameterFamily::*;

    fn bounds() -> Coordinate {
        Coordinate {
            lower: -1000.,
            upper: 1000.,
            ..Default::default()
        }
    }
    fn slot(family: ParameterFamily, index: usize) -> CoordinateTarget {
        CoordinateTarget::new(family, vec![index])
    }
    fn reaction(r: ReactionCoordinate) -> Coordinate {
        Coordinate {
            reaction: Some(r),
            ..bounds()
        }
    }
    fn parameters(p: ParameterMap) -> ParameterValues {
        ParameterValues {
            values: p,
            ..Default::default()
        }
    }
    fn sparse() -> Coordinate {
        Coordinate {
            targets: vec![
                CoordinateTarget::new(Kij, vec![1, 2]),
                CoordinateTarget {
                    coefficient: -2.,
                    ..slot(SigmaConstant, 0)
                },
            ],
            origin: -1.,
            scale: 0.5,
            lower: -4.,
            upper: 0.,
            ..bounds()
        }
    }

    #[test]
    fn proportional_ties_preserve_mirrors_and_baseline() {
        let set = CoordinateSet {
            coordinates: vec![sparse()],
            dense: None,
        };
        let mut p = parameters(BTreeMap::from([
            (Kij, vec![0., -2., -2., 0.]),
            (SigmaConstant, vec![4., 8.]),
        ]));
        let laws = CalibrationLaws::new();
        assert_eq!(set.tie().unwrap(), [0, 0]);
        assert_eq!(set.optimizer_bounds(), (vec![-6.], vec![2.]));
        assert!(set.within_bounds(&[-6.]) && set.within_bounds(&[2.]));
        assert!(!set.within_bounds(&[2.01]) && !set.within_bounds(&[f64::NAN]));
        assert_eq!(set.start(&p, &laws).unwrap(), [-2.]);
        let changed = set.apply_parameters(&p, &[1.]).unwrap();
        assert_eq!(changed.values[&Kij], [0., -0.5, -0.5, 0.]);
        assert_eq!(changed.values[&SigmaConstant], [1., 8.]);
        assert_eq!(p.values[&Kij], [0., -2., -2., 0.]);
        p.values.get_mut(&Kij).unwrap()[2] = -1.;
        assert!(validate(&set, &p, &laws).is_err());
        p.values.get_mut(&Kij).unwrap()[2] = -2.;
        p.values.get_mut(&SigmaConstant).unwrap()[0] = 5.;
        assert!(validate(&set, &p, &laws).is_err());
    }

    #[test]
    fn rejects_invalid_boxes_signs_and_duplicate_slots() {
        let mut set = CoordinateSet {
            coordinates: vec![sparse(), sparse()],
            dense: None,
        };
        assert!(set.jacobian().is_err());
        set.coordinates.pop();
        for (lower, upper) in [(0., -1.), (0., f64::NAN), (f64::NAN, 1.)] {
            set.coordinates[0] = Coordinate {
                lower,
                upper,
                ..sparse()
            };
            assert!(set.jacobian().is_err());
        }
        for (lower, upper) in [
            (f64::NEG_INFINITY, 2.),
            (0., f64::INFINITY),
            (f64::NEG_INFINITY, f64::INFINITY),
        ] {
            set.coordinates[0] = Coordinate {
                lower,
                upper,
                ..sparse()
            };
            assert!(set.jacobian().is_ok());
            assert!(set.within_bounds(&[4.]));
        }
        let dense_zero_unbounded = CoordinateSet {
            coordinates: vec![
                Coordinate {
                    lower: 0.5,
                    upper: 2.,
                    ..Default::default()
                },
                Coordinate::default(),
            ],
            dense: Some(DenseAffineBlock {
                targets: vec![
                    CoordinateTarget {
                        family: DipoleMoment,
                        indices: vec![0],
                        coefficient: 1.,
                    },
                    CoordinateTarget {
                        family: Kij,
                        indices: vec![1],
                        coefficient: 1.,
                    },
                ],
                offset: vec![0., 0.],
                matrix: vec![1., 0., 0., 1.],
            }),
        };
        assert!(dense_zero_unbounded.jacobian().is_ok());
        assert!(dense_zero_unbounded.within_bounds(&[1., 0.]));
        set.coordinates[0] = Coordinate {
            scale: -1.,
            ..sparse()
        };
        assert!(set.jacobian().is_err());
        set.coordinates[0] = sparse();
        set.coordinates[0].targets[1].family = DipoleMoment;
        assert!(set.jacobian().is_err());
        set.coordinates[0].upper = -0.25;
        assert!(set.jacobian().is_ok());
        set.coordinates[0].targets[1].coefficient = 0.;
        assert!(set.jacobian().is_err());
    }

    fn dense() -> CoordinateSet {
        CoordinateSet {
            coordinates: vec![
                Coordinate {
                    origin: 1.,
                    scale: 2.,
                    ..bounds()
                },
                Coordinate {
                    origin: 2.,
                    scale: 0.5,
                    ..bounds()
                },
            ],
            dense: Some(DenseAffineBlock {
                targets: (0..3).map(|i| slot(TemperatureLawCoefficient, i)).collect(),
                offset: vec![10., -2., 3.],
                matrix: vec![1., 2., 0., -1., 2., 0.],
            }),
        }
    }

    #[test]
    fn equilibrated_qr_checks_rank_reconstruction_bounds_and_overlap() {
        let laws = CalibrationLaws::new();
        let mut set = dense();
        let p = parameters(BTreeMap::from([(
            TemperatureLawCoefficient,
            vec![15., -3., 9.],
        )]));
        let expected = [1., -2.];
        for (v, x) in set.start(&p, &laws).unwrap().into_iter().zip(expected) {
            assert!((v - x).abs() <= 1e-12)
        }
        assert_eq!(set.apply_parameters(&p, &expected).unwrap(), p);
        assert!(set.tie().is_err());
        let bad = parameters(BTreeMap::from([(
            TemperatureLawCoefficient,
            vec![15., -3., 9.1],
        )]));
        assert!(set.start(&bad, &laws).is_err());
        set.coordinates[0].upper = 2.;
        assert!(set.start(&p, &laws).is_err());
        set.coordinates[0].lower = 3.;
        set.coordinates[0].upper = 3.;
        assert_eq!(set.start(&p, &laws).unwrap()[0], 1.);
        set.dense.as_mut().unwrap().matrix = vec![1., 2., 2., 4., 3., 6.];
        assert_eq!(set.start(&p, &laws), Err(Error::Singular));
        let mut set = dense();
        set.coordinates.push(Coordinate {
            targets: vec![slot(TemperatureLawCoefficient, 1)],
            ..bounds()
        });
        assert!(set.jacobian().is_err());
    }

    #[test]
    fn independent_dense_units_and_fixed_rows_do_not_share_allowances() {
        let mut set = dense();
        let block = set.dense.as_mut().unwrap();
        block.matrix = vec![1e20, 0., 0., 1e-20, 0., 0.];
        block.offset = vec![0.; 3];
        let mut p = parameters(BTreeMap::from([(
            TemperatureLawCoefficient,
            vec![3e20, 1e-20, 0.],
        )]));
        let laws = CalibrationLaws::new();
        assert_eq!(set.start(&p, &laws).unwrap(), [1., -2.]);
        p.values.get_mut(&TemperatureLawCoefficient).unwrap()[2] = 1e-30;
        assert!(set.start(&p, &laws).is_err());
        set.dense.as_mut().unwrap().targets[0].family = QuadrupoleMoment;
        assert!(set.jacobian().is_err());
    }

    #[test]
    fn mixed_row_order_exact_actions_and_covariance() {
        let mut set = dense();
        set.coordinates.insert(
            0,
            reaction(ReactionCoordinate {
                name: "R".into(),
                ..Default::default()
            }),
        );
        set.coordinates.insert(2, sparse());
        let u = [1., 1., -2., -2.];
        assert_eq!(set.physical(&u).unwrap(), [-2., 4., 15., -3., 9., 1.]);
        assert_eq!(
            set.active_parameters()
                .iter()
                .map(|a| a.family)
                .collect::<Vec<_>>(),
            [
                Kij,
                SigmaConstant,
                TemperatureLawCoefficient,
                TemperatureLawCoefficient,
                TemperatureLawCoefficient
            ]
        );
        let m = set.jacobian().unwrap();
        assert_eq!(
            m.values(),
            &[
                0., 0., 0.5, 0., 0., 0., -1., 0., 0., 2., 0., 1., 0., 0., 0., -0.5, 0., 4., 0., 0.,
                1., 0., 0., 0.
            ]
        );
        // Binary steps give exact differences on this affine dyadic chart.
        let h = 1. / 1024.;
        for j in 0..4 {
            let mut plus = u;
            let mut minus = u;
            plus[j] += h;
            minus[j] -= h;
            for (i, (a, b)) in set
                .physical(&plus)
                .unwrap()
                .into_iter()
                .zip(set.physical(&minus).unwrap())
                .enumerate()
            {
                assert!(((a - b) / (2. * h) - m[(i, j)]).abs() <= 1e-12);
            }
        }
        assert_eq!(
            set.optimizer_gradient(&[1., 2., 3., 4., 5., 6.]).unwrap(),
            [6., 26., -1.5, 1.]
        );
        let cov = set.physical_covariance(&Matrix::identity(4)).unwrap();
        assert_eq!(
            (
                cov[(0, 1)],
                cov[(2, 2)],
                cov[(2, 4)],
                cov[(3, 2)],
                cov[(5, 5)]
            ),
            (-0.5, 5., 8., -0.5, 1.)
        );
    }

    #[test]
    fn reciprocal_chebyshev_columns_preserve_the_temperature_law() {
        let mut p = ParameterValues {
            temperature_law_term_law: vec![0; 5],
            temperature_law_term_power: vec![0, 1, 2, 3, -1],
            temperature_law_reference_k: vec![300.],
            ..Default::default()
        };
        let targets = (0..5)
            .map(|i| slot(TemperatureLawCoefficient, i))
            .collect::<Vec<_>>();
        let chart = |p: &ParameterValues, terms: &[usize]| {
            chebyshev_reciprocal_map(p, targets.clone(), 320., 80., 300., terms)
        };
        let terms = [4, 2, 1, 0, 3];
        let b = chart(&p, &terms).unwrap();
        for t in [240_f64, 280., 300., 320., 360., 400.] {
            let x = (t - 320.) / 80.;
            let expected = [
                1.,
                x,
                2. * x * x - 1.,
                4. * x.powi(3) - 3. * x,
                x.powi(4) * 320. / t,
            ];
            for (j, &term) in terms.iter().enumerate() {
                let a = |i: usize| b.matrix[i * 5 + j];
                let dt = t - 300.;
                let value =
                    a(0) + dt * (a(1) + dt * (a(2) + dt * a(3))) + a(4) * (1. / t - 1. / 300.);
                assert!((value - expected[term]).abs() <= 1e-12);
            }
        }
        assert!(chart(&p, &[0, 0]).is_err());
        p.temperature_law_term_power.swap(2, 3);
        assert!(chart(&p, &terms).is_err());
    }

    #[test]
    fn source_reciprocal_conversion_and_unsupported_terms() {
        let l = std::f64::consts::LN_10;
        let mut law = ReactionLogPolynomial {
            a: 2. * l,
            b: -100. * l,
            d: -0.25 * l,
            ..Default::default()
        };
        assert_eq!(reaction_log10_reciprocal(&law).unwrap(), [100., -2., 0.25]);
        law.c = 1.;
        assert!(reaction_log10_reciprocal(&law).is_err());
        law.c = 0.;
        law.e = 1.;
        assert!(reaction_log10_reciprocal(&law).is_err());
    }

    #[test]
    fn absolute_laws_then_source_shifts_and_pivot_identity() {
        use ReactionCoefficient::*;
        let law = ReactionLogPolynomial {
            a: 1.,
            b: 300.,
            c: -3.,
            d: 0.02,
            reference_temperature: 298.,
            temperature_min: 250.,
            temperature_max: 400.,
            standard_state_id: "source".into(),
            ..Default::default()
        };
        let laws = CalibrationLaws::from([("r".into(), law.clone()), ("s".into(), law.clone())]);
        let named = |coefficient| ReactionCoordinate {
            name: "r".into(),
            coefficient,
            pivot_temperature: 300.,
            ..Default::default()
        };
        let log = ReactionCoordinate {
            coefficient: LogShift,
            log_shifts: BTreeMap::from([("r".into(), 2.), ("s".into(), -0.5)]),
            ..Default::default()
        };
        assert_eq!(
            (
                log.multiplier("s"),
                log.multiplier("other"),
                named(B).multiplier("r")
            ),
            (-0.5, 0., 1.)
        );
        let mut set = CoordinateSet {
            coordinates: vec![
                reaction(log),
                reaction(named(EnthalpyShift)),
                reaction(named(A)),
                reaction(named(B)),
                reaction(named(C)),
                reaction(named(D)),
            ],
            dense: None,
        };
        assert_eq!(set.tie().unwrap(), [0, 1, 2, 3, 4, 5]);
        assert_eq!(
            set.start(&ParameterValues::default(), &laws).unwrap(),
            [0., 0., 1., 300., -3., 0.02]
        );
        for (j, k) in [A, B, C, D].into_iter().enumerate() {
            let mut expected = [0.; 4];
            expected[j] = 1.;
            assert_eq!(reaction_direction(&named(k)), expected);
        }
        let shift = reaction_direction(&named(EnthalpyShift));
        assert!((shift[0] + shift[1] / 300.).abs() < 1e-12);
        assert!((-8.31446261815324 * shift[1] - 1.).abs() < 1e-12);
        let result = set
            .apply_reaction_laws(&laws, &[2., 800., 5., 200., 4., 0.01])
            .unwrap();
        let r = &result["r"];
        assert!((r.a + r.b / 300. - (9. + 200. / 300.)).abs() < 1e-12);
        assert!((r.b - (200. - 800. / 8.31446261815324)).abs() < 1e-12);
        assert_eq!(
            (r.c, r.d, r.standard_state_id.as_str()),
            (4., 0.01, "source")
        );
        assert_eq!(result["s"].a, 0.);
        assert_eq!(laws["r"], law);
        set.coordinates[1]
            .reaction
            .as_mut()
            .unwrap()
            .pivot_temperature = 401.;
        assert!(set.start(&ParameterValues::default(), &laws).is_err());
        set.coordinates[1] = reaction(named(A));
        assert!(set.start(&ParameterValues::default(), &laws).is_err());
    }
}
