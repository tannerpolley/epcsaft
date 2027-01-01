//! Implicit Taylor actions. All state lanes and projections are coefficients
//! until the signed sum restores the physical mixed derivative.
use super::{
    EquilibratedFactor, LinearError, Sum, admission::*, caloric::SolvedStateCaloricCenter,
    linear_error, norm, projection::Projection,
};
use crate::{
    compile::CompiledSystem,
    critical::{ModeKind, ModePath, Series},
    layout::{Condition, Coordinate, RowKind},
    math::Matrix,
    problem::{
        self, ReactionLaw, SolvedStateActionStatus as Status, SolvedStateObservableKind as Kind,
        TargetKind, TargetValue, require,
    },
    rows::{self, PhasePoint, RowSeries},
};
use epcsaft_core::{
    Scalar, numerical_policy as policy, physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_props::actions::PropertyObservable;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SolvedStateObservable {
    pub kind: Kind,
    /// Phase ordinal, solid ordinal, or titrant ordinal for amount and condition reads.
    /// PotentialDifference is phase minus the reference phase in component.
    pub phase: usize,
    pub component: usize,
    pub site: Option<usize>,
    pub property: Option<PropertyObservable>,
}
impl SolvedStateObservable {
    pub fn new(kind: Kind) -> Self {
        Self {
            kind,
            phase: 0,
            component: 0,
            site: None,
            property: None,
        }
    }
    pub(super) fn validate(self, c: &CompiledSystem) -> problem::Result<()> {
        use Kind::*;
        let solid = matches!(
            self.kind,
            SolidAmount | SolidSaturationIndex | SolidEnthalpy
        );
        let system = matches!(
            self.kind,
            Temperature
                | Pressure
                | SpeciesStandardMinusPlane
                | SystemEnthalpy
                | SystemEntropy
                | SystemVolume
                | SystemInternalEnergy
                | Loading
                | EquilibriumIsobaricHeatCapacity
        );
        let component = matches!(
            self.kind,
            SpeciesStandardMinusPlane
                | PhaseMoleFraction
                | PhaseComponentAmount
                | PhaseResidualChemicalPotentialOverRt
                | PhaseLogActivity
                | PhaseLogFugacityCoefficient
        ) || self.property == Some(PropertyObservable::LogFugacityCoefficient);
        require(
            (if matches!(self.kind, TitrantAmount | ConditionValue) {
                self.phase < c.topology().titrants.len()
            } else if matches!(
                self.kind,
                PressureOffset | ConfinedCharge | PotentialDifference
            ) {
                self.phase < c.compartment_slots.len()
            } else if solid {
                self.phase < c.solids().len()
            } else if system {
                self.phase == 0
            } else {
                self.phase < c.phases().len()
            }) && (if self.kind == PotentialDifference {
                self.component < c.phases().len() && self.component != self.phase
            } else if component {
                self.component < c.inputs().species.len()
            } else {
                self.component == 0
            }) && (self.kind == PhaseProperty) == self.property.is_some()
                && (self.kind == AssociationSiteFraction) == self.site.is_some()
                && self.site.is_none_or(|i| {
                    c.model()
                        .helmholtz()
                        .is_some_and(|m| i < m.parameters().site_count())
                })
                && (self.kind != Loading || c.inputs().loading.is_some()),
            "invalid solved-state selector",
        )
    }
}
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SolvedStateActionDirection {
    pub temperature_k: f64,
    pub pressure_pa: f64,
    /// Empty vectors denote zero in the corresponding block.
    pub feed_amounts_mol: Vec<f64>,
    pub active_parameters: Vec<f64>,
    pub reaction_coefficients: Vec<[f64; 4]>,
    pub solid_log_k: Vec<f64>,
    /// Each direction uses the basis of its declared target.
    pub targets: Vec<(TargetKind, TargetValue)>,
    pub condition_targets: Vec<f64>,
    /// Compact blocks in fixed and free phase order, respectively.
    pub pressure_offsets_pa: Vec<f64>,
    pub phase_volumes_m3: Vec<f64>,
}
impl SolvedStateActionDirection {
    pub(super) fn control(&self, c: &CompiledSystem) -> problem::Result<Vec<f64>> {
        let a = c.inputs();
        let n = a.species.len();
        let w = rows::control_width(c);
        require(
            !a.specification.temperature.is_free() || self.temperature_k == 0.,
            "free temperature is a solved output, not an external control",
        )?;
        require(
            !a.specification.pressure.is_free() || self.pressure_pa == 0.,
            "free pressure is a solved output, not an external control",
        )?;
        let mut v = vec![0.; rows::extended_control_width(c)];
        v[0] = self.temperature_k;
        v[1] = self.pressure_pa;
        let mut copy = |i: usize, len: usize, x: &[f64]| {
            if !x.is_empty() {
                require(x.len() == len, "direction block width")?;
                v[i..i + len].copy_from_slice(x);
            }
            Ok(()) as problem::Result<()>
        };
        copy(2, n, &self.feed_amounts_mol)?;
        copy(2 + n, w - 2 - n, &self.active_parameters)?;
        copy(
            w,
            4 * a.reactions.len(),
            self.reaction_coefficients.as_flattened(),
        )?;
        copy(
            w + 4 * a.reactions.len(),
            c.solids().len(),
            &self.solid_log_k,
        )?;
        let start = rows::series::extension_start(c);
        let k = c.topology().titrants.len();
        let free = c.topology().rigid_count();
        let fixed = c.compartment_slots.len() - free;
        copy(start, k, &self.condition_targets)?;
        copy(start + k, fixed, &self.pressure_offsets_pa)?;
        copy(start + k + fixed, free, &self.phase_volumes_m3)?;
        require(
            a.standard_gibbs_j_per_mol.is_empty()
                || norm(self.reaction_coefficients.as_flattened()) == 0.,
            "independent source direction conflicts with standard values",
        )?;
        for (i, &(k, value)) in self.targets.iter().enumerate() {
            require(
                !self.targets[..i].iter().any(|r| r.0 == k)
                    && a.specification.targets.iter().any(|r| r.0 == k)
                    && matches!(value, TargetValue::Molar(_))
                        == c.molar_targets().iter().any(|r| r.0 == k),
                "target direction basis",
            )?;
            v[rows::target_control(c, k)] = match value {
                TargetValue::Extensive(v) | TargetValue::Molar(v) => v,
            };
        }
        require(
            v.iter().all(|x| x.is_finite()),
            "nonfinite action direction",
        )?;
        Ok(v)
    }
}
#[derive(Clone, Debug)]
pub struct SolvedStateActionValue {
    pub observable: SolvedStateObservable,
    pub value: Option<f64>,
    pub action: Option<f64>,
    pub status: Status,
    pub diagnostic_message: Option<&'static str>,
}
#[derive(Clone, Debug)]
pub struct SolvedStateActionBatch {
    pub order: usize,
    pub results: Vec<SolvedStateActionValue>,
    pub maximum_backward_error: f64,
    pub rank: Option<usize>,
    pub condition: Option<f64>,
    pub used_adjoint: bool,
    pub maximum_energy_order: usize,
    pub linear_solves: usize,
}
impl SolvedStateActionBatch {
    pub fn refused(os: &[SolvedStateObservable], order: usize, status: Status) -> Self {
        Self {
            order,
            results: os
                .iter()
                .map(|&observable| SolvedStateActionValue {
                    observable,
                    diagnostic_message: None,
                    value: None,
                    action: None,
                    status,
                })
                .collect(),
            maximum_backward_error: 0.,
            rank: None,
            condition: None,
            used_adjoint: false,
            maximum_energy_order: 0,
            linear_solves: 0,
        }
    }
}
#[derive(Clone)]
struct Tangent {
    state: Vec<f64>,
    bound: f64,
    error: f64,
}

/// The ordinary rows and mode conditions have separate native owners.
/// A free T or P becomes a control of the ordinary block at the same point.
/// Reinsert its quadratic lane through the first variation before evaluating
/// the physical mode path. This keeps the packing and EOS maps single-owned.
struct ModeBlock {
    kind: ModeKind,
    regular: CompiledSystem,
    at: PhasePoint,
    columns: Vec<usize>,
    modes: Vec<usize>,
    intensives: [Option<usize>; 2],
}
impl ModeBlock {
    fn new(c: &CompiledSystem, at: &PhasePoint) -> Admitted<Option<Self>> {
        // A locus has live feed levers and may have a section or spectator.
        // Its row kernel owns the entire mode block in compiled row order.
        if c.path
            .as_ref()
            .is_some_and(|path| path.composition_floor.is_some())
        {
            return Ok(None);
        }
        let kind = match c.condition() {
            Some(Condition::Critical { .. }) => ModeKind::Critical,
            Some(Condition::Spinodal { .. }) => ModeKind::Spinodal,
            _ => return Ok(None),
        };
        let mut a = c.inputs().clone();
        a.specification.temperature = problem::Intensive::Fixed(at.temperature);
        a.specification.pressure = problem::Intensive::Fixed(at.pressure);
        let declaration =
            crate::declared::DeclaredProblem::new(c.topology().clone(), a).map_err(row_status)?;
        let regular =
            crate::compile::compile_declared(c.model(), &declaration).map_err(row_status)?;
        let index = |co| c.layout().column(co).ok_or(Status::RankDeficient);
        let columns = regular
            .layout()
            .columns()
            .iter()
            .copied()
            .map(index)
            .collect::<Admitted<Vec<_>>>()?;
        let modes = (0..c.rank())
            .map(|i| index(Coordinate::Mode(i)))
            .collect::<Admitted<Vec<_>>>()?;
        let intensives =
            [Coordinate::Temperature, Coordinate::Pressure].map(|co| c.layout().column(co));
        let mut at = at.clone();
        at.point = columns.iter().map(|&i| at.point[i]).collect();
        at.clamped.truncate(regular.layout().rows().len());
        Ok(Some(Self {
            kind,
            regular,
            at,
            columns,
            modes,
            intensives,
        }))
    }
    fn series(&self, state: &[Vec<f64>], control: &[f64]) -> Admitted<RowSeries> {
        let order = state.len() - 1;
        if order > 2 {
            return Err(Status::EnergyOrderUnavailable);
        }
        let c = &self.regular;
        let reduced = state
            .iter()
            .map(|y| self.columns.iter().map(|&i| y[i]).collect())
            .collect::<Vec<Vec<f64>>>();
        let block = |y: &[Vec<f64>], mut d: Vec<f64>, k: usize| {
            if let Some(lane) = state.get(k) {
                for (j, index) in self.intensives.iter().enumerate() {
                    if let Some(i) = index {
                        d[j] = lane[*i];
                    }
                }
            }
            let mut r = rows::evaluate_row_series(c, &self.at, y, &d).map_err(row_status)?;
            if let Some((_, e)) = r.unavailable.take() {
                return Err(row_status(e));
            }
            Ok(r)
        };
        let mut r = block(&reduced, control.to_vec(), 1)?;
        if order == 2 && self.intensives.iter().flatten().any(|&i| state[2][i] != 0.) {
            let extra = block(
                &[self.at.point.clone(), vec![0.; self.columns.len()]],
                vec![0.; control.len()],
                2,
            )?;
            let add = |target: &mut [f64], source: &[f64]| {
                for (v, x) in target.iter_mut().zip(source) {
                    *v += x;
                }
            };
            add(&mut r.rows[2], &extra.rows[1]);
            add(&mut r.plane[2], &extra.plane[1]);
            add(&mut r.phase[2][0], &extra.phase[1][0]);
            r.temperature[2] += extra.temperature[1];
            r.pressure[2] += extra.pressure[1];
        }
        let n = c.n_feed().len();
        let phase = |i: usize| {
            Series::from_coefficients(std::array::from_fn(|k| {
                r.phase.get(k).map_or(0., |p| p[0][i])
            }))
        };
        let feed: Vec<_> = c
            .n_feed()
            .iter()
            .enumerate()
            .map(|(i, &x)| Series::seed(x, control[i + 2]))
            .collect();
        let total = feed.iter().fold(Series::ZERO, |s, &x| s + x);
        let path = ModePath {
            temperature: phase(0),
            volume: phase(1),
            x: (2..2 + n).map(phase).collect(),
            mode: self
                .modes
                .iter()
                .map(|&i| {
                    Series::from_coefficients(std::array::from_fn(|k| {
                        state.get(k).map_or(0., |y| y[i])
                    }))
                })
                .collect(),
            feed: feed.into_iter().map(|x| x / total).collect(),
            parameters: control[2 + n..rows::control_width(c)]
                .iter()
                .map(|&v| Series::seed(0., v))
                .collect(),
        };
        let modes = path
            .series_at(
                c.model().helmholtz().ok_or(Status::DensityUnavailable)?,
                self.kind,
                order,
                &self.at.phases[0].derivative,
            )
            .map_err(|_| Status::EnergyOrderUnavailable)?;
        if modes.status != Status::Available {
            return Err(modes.status);
        }
        for (row, extra) in r.rows.iter_mut().zip(modes.coefficients) {
            row.extend(extra);
        }
        Ok(r)
    }
    fn linearization(&self, at: &PhasePoint) -> Admitted<(Vec<f64>, Matrix)> {
        let n = at.point.len();
        let control = vec![0.; rows::extended_control_width(&self.regular)];
        let residual = self
            .series(std::slice::from_ref(&at.point), &control)?
            .rows
            .remove(0);
        let mut lanes = [at.point.clone(), vec![0.; n]];
        let mut j = Matrix::identity(n);
        for k in 0..n {
            lanes[1][k] = 1.;
            let path = self.series(&lanes, &control)?;
            for i in 0..n {
                j[(i, k)] = path.rows[1][i];
            }
            lanes[1][k] = 0.;
        }
        Ok((residual, j))
    }
}

pub(super) struct Center<'a> {
    pub state: QualifiedState<'a>,
    pub at: PhasePoint,
    pub jacobian: Matrix,
    central: Vec<SolvedStateActionValue>,
    mode: Option<ModeBlock>,
    pub factor: EquilibratedFactor,
    first: Vec<(Vec<f64>, Tangent)>,
    pub(super) linear_solves: usize,
    pub(super) maximum_energy_order: usize,
    pub reverse: std::cell::OnceCell<Option<Vec<Option<f64>>>>,
    pub thermal: Option<SolvedStateActionValue>,
    pub shadow: Option<(usize, usize)>,
}
pub(super) struct Path {
    pub rows: RowSeries,
    pub state: Vec<Vec<f64>>,
    pub error: f64,
}
impl<'a> Center<'a> {
    pub fn new(s: &QualifiedState<'a>) -> Admitted<Self> {
        Self::limit(s, None, false)
    }
    pub fn limit(s: &QualifiedState<'a>, phase: Option<usize>, shadow: bool) -> Admitted<Self> {
        Self::build(s, phase, shadow, false)
    }
    pub fn solid_limit(s: &QualifiedState<'a>) -> Admitted<Self> {
        Self::build(s, None, false, true)
    }
    fn build(
        s: &QualifiedState<'a>,
        phase: Option<usize>,
        shadow: bool,
        weak: bool,
    ) -> Admitted<Self> {
        let c = s.system;
        let at = s.point_data().map_err(row_status)?;
        let mode = ModeBlock::new(c, &at)?;
        let n = at.point.len();
        let mut jacobian = if let Some(block) = &mode {
            let (residual, j) = block.linearization(&at)?;
            s.gate(&at, &residual, phase, weak)?;
            j
        } else {
            let residual = rows::evaluate_at(c, &at).map_err(row_status)?.values;
            s.gate(&at, &residual, phase, weak)?;
            Matrix::new(n, n, rows::jacobian_at(c, &at, false).map_err(row_status)?)
                .map_err(|_| Status::RankDeficient)?
        };
        let shadow = if let Some(p) = phase.filter(|_| shadow) {
            let col = c.layout().phases()[p]
                .amount
                .ok_or(Status::CentralSolveUnavailable)?;
            for (i, r) in c.layout().rows().iter().enumerate() {
                jacobian[(i, col)] = if r.kind == RowKind::Chemical && r.phase == p {
                    -1.
                } else {
                    0.
                };
            }
            Some((p, col))
        } else {
            None
        };
        if !c.topology().titrants.is_empty() {
            let response = closed_response(c, &at, &jacobian)?;
            if response.rank < response.matrix.cols() {
                return Err(Status::RankDeficient);
            }
        }
        let factor = factor(c, &at, &jacobian)?;
        Ok(Self {
            state: s.clone(),
            mode,
            at,
            jacobian,
            factor,
            first: vec![],
            linear_solves: 0,
            maximum_energy_order: 0,
            central: vec![],
            reverse: Default::default(),
            thermal: None,
            shadow,
        })
    }
    pub fn magnitude(&self, d: &[f64]) -> f64 {
        let c = self.state.system;
        let t = self.at.temperature;
        let mut scale = vec![1.; d.len()];
        scale[0] = t.max(1.);
        scale[1] = self.at.pressure.max(1.);
        for (i, x) in c.n_feed().iter().enumerate() {
            scale[i + 2] = x.abs().max(1.);
        }
        for i in 0..c.inputs().reactions.len() {
            let j = rows::control_width(c) + 4 * i;
            scale[j + 1] = t;
            scale[j + 3] = 1. / t;
        }
        for &(kind, value) in &c.inputs().specification.targets {
            let basis = if c.molar_targets().iter().any(|r| r.0 == kind) {
                1.
            } else {
                c.feed_total()
            };
            scale[rows::target_control(c, kind)] = match kind {
                TargetKind::Volume => match value {
                    TargetValue::Molar(x) | TargetValue::Extensive(x) => x * basis / c.feed_total(),
                },
                TargetKind::Entropy => R * basis,
                _ => R * t * basis,
            };
        }
        let extension = rows::series::extension_start(c);
        for (i, k) in c.topology().titrants.iter().enumerate() {
            scale[extension + i] = k.condition.target().abs().max(1.);
        }
        for (p, s) in c.topology().compartments.iter().enumerate() {
            scale[extension + c.compartment_slots[p]] = match s.offset {
                crate::declared::PressureOffset::Fixed(v) => c.seed_pressure() + v,
                crate::declared::PressureOffset::Free { volume_m3, .. } => volume_m3,
            };
        }
        d.iter()
            .zip(scale)
            .map(|(v, s)| v.abs() / s)
            .fold(0., f64::max)
    }
    pub fn series(&self, state: &[Vec<f64>], d: &[f64]) -> Admitted<RowSeries> {
        let c = self.state.system;
        if let Some(block) = &self.mode {
            return block.series(state, d);
        }
        let mut path = if let Some((p, j)) = self.shadow {
            let mut regular = state.to_vec();
            for lane in &mut regular[1..] {
                lane[j] = 0.;
            }
            let mut path =
                rows::evaluate_row_series(c, &self.at, &regular, d).map_err(row_status)?;
            for (r, row) in c.layout().rows().iter().enumerate() {
                if row.kind == RowKind::Chemical && row.phase == p {
                    for (lane, x) in path.rows.iter_mut().zip(state).skip(1) {
                        lane[r] -= x[j];
                    }
                }
            }
            path
        } else {
            rows::series::row_series(c, &self.at, state, d, true).map_err(row_status)?
        };
        if let Some((_, e)) = path.unavailable.take() {
            return Err(row_status(e));
        }
        Ok(path)
    }
    pub fn follow(&mut self, d: &[f64], order: usize) -> Admitted<Path> {
        let c = self.state.system;
        let depth = if self.state.ties.is_empty() {
            order
        } else {
            order.max(2)
        };
        let mut state = vec![self.at.point.clone()];
        let mut lanes = vec![];
        let info = self.factor.diagnostics();
        for k in 1..=depth {
            if k == 1
                && let Some((_, t)) = self.first.iter().find(|(x, _)| x == d)
            {
                state.push(t.state.clone());
                lanes.push(t.clone());
                continue;
            }
            state.push(vec![0.; self.at.point.len()]);
            let partial = self.series(&state, d)?;
            self.linear_solves += 1;
            let mut x = self
                .factor
                .tangent(&partial.rows[k])
                .map_err(solve_status)?;
            let rhs = partial.rows[k]
                .iter()
                .zip(&info.row)
                .map(|(x, s)| (x * s).abs())
                .fold(0., f64::max);
            let size = x
                .value
                .iter()
                .zip(&info.column)
                .map(|(x, s)| (x / s).abs())
                .fold(0., f64::max);
            let bound = info.matrix_norm * size + rhs;
            if !bound.is_finite() {
                return Err(Status::NonfiniteJacobian);
            }
            for (r, row) in c.layout().rows().iter().enumerate() {
                // A columnless saturated solid keeps its affinity equation.
                if row.kind == RowKind::SolidAffinity
                    && !self.at.present[row.index]
                    && let Some(j) = c.solids()[row.index].column
                {
                    if (x.value[j] * info.row[r]).abs()
                        > policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value * bound
                    {
                        return Err(Status::LinearSolveResidual);
                    }
                    x.value[j] = 0.;
                }
            }
            state[k] = x.value.clone();
            lanes.push(Tangent {
                state: x.value,
                bound,
                error: x.diagnostics.backward_error,
            });
        }
        let rows = self.series(&state, d)?;
        if depth >= 2
            && c.model().helmholtz().is_some()
            && rows.phase[1]
                .iter()
                .any(|phase| norm(&phase[..phase.len() - 2]) > 0.)
        {
            self.maximum_energy_order = self.maximum_energy_order.max(depth + 1);
        }
        if norm(&rows.temperature[1..]) > 0. {
            if c.inputs()
                .specification
                .targets
                .iter()
                .any(|r| r.0 != TargetKind::Volume)
                && let Some(record) = c.model().helmholtz().and_then(|m| m.thermochemistry())
                && c.phases().iter().flat_map(|p| &p.support).any(|&i| {
                    epcsaft_props::ideal::interval(
                        &record.component_intervals[i],
                        self.at.temperature,
                    )
                    .is_some_and(|r| {
                        r.lower == self.at.temperature || r.upper == self.at.temperature
                    })
                })
            {
                return Err(Status::ThermalBoundary);
            }
            for law in &c.inputs().reactions {
                if let ReactionLaw::Correlation(p) = &law.law
                    && (self.at.temperature == p.temperature_min
                        || self.at.temperature == p.temperature_max)
                {
                    return Err(Status::ThermalBoundary);
                }
            }
        }
        let mut error = 0_f64;
        for (k, t) in (1..=depth).zip(&mut lanes) {
            let limit = policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value * t.bound;
            if self
                .state
                .ties
                .iter()
                .any(|tie| rows.solid_affinity[k][tie.solid].abs() > limit)
            {
                return Err(Status::PhaseBoundaryNotDifferentiable);
            }
            let defect = rows.rows[k]
                .iter()
                .zip(&info.row)
                .map(|(r, s)| (r * s).abs())
                .fold(0., f64::max);
            if defect > limit {
                return Err(Status::LinearSolveResidual);
            }
            if defect > 0. {
                t.error = t.error.max(defect / t.bound);
            }
            error = error.max(t.error);
        }
        if c.inputs().saturated() {
            // A rounded zero residual still warrants a dimension-sized rounding allowance.
            let eta = error.max(info.row.len() as f64 * f64::EPSILON);
            let condition = info.condition.ok_or(Status::RankDeficient)?;
            let forward_bound = 2. * condition * eta;
            if forward_bound > policy::EQUILIBRIUM_ACTION_FORWARD_ERROR.value {
                return Err(Status::IllConditioned);
            }
        }
        if !self.first.iter().any(|(x, _)| x == d) {
            self.first.push((d.to_vec(), lanes.remove(0)))
        }
        Ok(Path { rows, state, error })
    }
    // The ordinary and thermal reads have already followed these normalized
    // controls and checked the scaled row defects. Reuse that verified tangent.
    pub(super) fn verified_tangent(&self, d: &[f64]) -> Option<(&[f64], f64, f64)> {
        let scale = self.magnitude(d);
        if scale == 0. {
            return None;
        }
        let (_, t) = self
            .first
            .iter()
            .rev()
            .find(|(unit, _)| unit.iter().zip(d).all(|(&v, &x)| v == x / scale))?;
        Some((&t.state, scale, t.error))
    }
    pub fn first_amount(&self, d: &[f64], column: usize) -> Admitted<f64> {
        let c = self.state.system;
        // On a single, mole-conserving fluid chart the balance fixes dn
        // exactly. A roundoff-sized thermal tangent must not move a trace.
        if c.phases().len() == 1
            && c.solids().is_empty()
            && c.conserves_total_moles()
            && c.topology().titrants.is_empty()
            && c.layout().phases()[0].amount == Some(column)
            && c.inputs().loading.is_none()
        {
            return Ok(d[2..2 + c.n_feed().len()].iter().sum());
        }
        let state = [self.at.point.clone(), vec![0.; self.at.point.len()]];
        let partial = self.series(&state, d)?;
        Ok(self
            .factor
            .tangent(&partial.rows[1])
            .map_err(solve_status)?
            .value[column])
    }
    pub fn evaluate(
        &mut self,
        os: &[SolvedStateObservable],
        ds: &[Vec<f64>],
    ) -> SolvedStateActionBatch {
        self.linear_solves = 0;
        self.maximum_energy_order = 0;
        self.evaluate_nested(os, ds)
    }

    // Caloric actions share the outer batch's factor, tangents and work counters.
    pub(super) fn evaluate_nested(
        &mut self,
        os: &[SolvedStateObservable],
        ds: &[Vec<f64>],
    ) -> SolvedStateActionBatch {
        let order = ds.len();
        let c = self.state.system;
        let mut batch = SolvedStateActionBatch::refused(os, order, Status::Available);
        let info = self.factor.diagnostics();
        batch.rank = Some(info.rank);
        batch.condition = info.condition;
        // Only zero-order reads are common across controls. Directional
        // support, interval and reference availability are checked anew.
        if os
            .iter()
            .any(|o| !self.central.iter().any(|r| r.observable == *o))
        {
            let origin = match self.series(
                std::slice::from_ref(&self.at.point),
                &vec![0.; rows::extended_control_width(c)],
            ) {
                Ok(x) => x,
                Err(e) => return SolvedStateActionBatch::refused(os, order, e),
            };
            for &observable in os {
                if self.central.iter().any(|r| r.observable == observable) {
                    continue;
                }
                let mut item = SolvedStateActionValue {
                    observable,
                    diagnostic_message: None,
                    value: None,
                    action: None,
                    status: Status::Available,
                };
                if observable.kind != Kind::EquilibriumIsobaricHeatCapacity {
                    let p = Projection::from_center(
                        self,
                        &origin,
                        &[],
                        std::slice::from_ref(&self.at.point),
                        0,
                    );
                    match p.get(observable) {
                        Ok(x) => item.value = Some(x.coefficients()[0]),
                        Err(e) => {
                            item.status = e;
                            item.diagnostic_message = p.detail.get();
                        }
                    }
                }
                self.central.push(item);
            }
        }
        for item in &mut batch.results {
            if let Some(record) = self
                .central
                .iter()
                .find(|r| r.observable == item.observable)
            {
                item.clone_from(record);
            }
        }
        let gate = admit(c, &self.at, ds);
        if gate.is_ok() && order == 3 {
            for item in &mut batch.results {
                if item.status == Status::Available
                    && self.state.needs_fifth_order(item.observable, ds)
                {
                    item.status = Status::EnergyOrderUnavailable;
                    item.diagnostic_message =
                        Some("frozen heat capacity needs a fifth-order Gibbs reference");
                }
            }
        }
        let sizes: Vec<_> = ds.iter().map(|d| self.magnitude(d)).collect();
        let magnitude = sizes.iter().product::<f64>();
        let paths = 1usize << (order - 1);
        let mut sum = vec![Sum::default(); os.len()];
        let mut failure = gate.err();
        // A solid amount is itself a state coordinate. Solve its mixed
        // variation directly, avoiding subtraction of large pure curvatures.
        if failure.is_none()
            && order == 2
            && magnitude != 0.
            && self.mode.is_none()
            && self.shadow.is_none()
            && self.state.ties.is_empty()
            && c.conserved_traces().is_empty()
            && os
                .iter()
                .all(|o| o.kind == Kind::SolidAmount && c.solids()[o.phase].column.is_some())
        {
            let result = (|| {
                let a = self.follow(&ds[0], 1)?;
                let b = self.follow(&ds[1], 1)?;
                let partial = rows::mixed_forcing(c, &self.at, [&a.state[1], &b.state[1]], ds)
                    .map_err(row_status)?;
                if c.model().helmholtz().is_some() {
                    self.maximum_energy_order = self.maximum_energy_order.max(3);
                }
                self.linear_solves += 1;
                let mixed = self.factor.tangent(&partial).map_err(solve_status)?;
                batch.maximum_backward_error =
                    a.error.max(b.error).max(mixed.diagnostics.backward_error);
                Ok::<_, Status>(mixed.value)
            })();
            for item in &mut batch.results {
                if item.status == Status::Available {
                    match &result {
                        Ok(x) => {
                            item.action = Some(if self.at.present[item.observable.phase] {
                                x[c.solids()[item.observable.phase].column.unwrap()]
                            } else {
                                0.
                            })
                        }
                        Err(e) => item.status = *e,
                    }
                }
            }
            batch.linear_solves = self.linear_solves;
            batch.maximum_energy_order = self.maximum_energy_order;
            return batch;
        }
        if failure.is_none() && magnitude != 0. {
            for mask in 0..paths {
                let mut d = vec![0.; ds[0].len()];
                let mut weight = 1.;
                for (i, (v, m)) in ds.iter().zip(&sizes).enumerate() {
                    let sign = if i != 0 && mask & (1 << (i - 1)) != 0 {
                        -1.
                    } else {
                        1.
                    };
                    weight *= sign;
                    for (dst, x) in d.iter_mut().zip(v) {
                        *dst += sign * x / m;
                    }
                }
                let path = match self.follow(&d, order) {
                    Ok(x) => x,
                    Err(e) => {
                        failure = Some(e);
                        break;
                    }
                };
                batch.maximum_backward_error = batch.maximum_backward_error.max(path.error);
                let p = Projection::from_center(self, &path.rows, &d, &path.state, order);
                for (item, s) in batch.results.iter_mut().zip(&mut sum) {
                    if item.status != Status::Available
                        || item.observable.kind == Kind::EquilibriumIsobaricHeatCapacity
                    {
                        continue;
                    }
                    match p.action(item.observable, ds) {
                        Ok(v) => s.add_product(weight, v.coefficients()[order]),
                        Err(e) => item.status = e,
                    }
                }
            }
        }
        for (item, s) in batch.results.iter_mut().zip(sum) {
            if item.status != Status::Available {
                continue;
            }
            // An unreactive trace with a single carrier equals its feed exactly.
            // Differentiating n*x after normalization loses this affine identity.
            let o = item.observable;
            if failure.is_none()
                && o.kind == Kind::PhaseComponentAmount
                && c.conserved_traces().contains(&(o.component, o.phase))
            {
                item.action = Some(if order == 1 {
                    ds[0][2 + o.component]
                } else {
                    0.
                });
                continue;
            }
            // Driven intensives have known actions even when the implicit path is unavailable.
            let spec = &c.inputs().specification;
            let driven = match item.observable.kind {
                Kind::Temperature if !spec.temperature.is_free() => Some(0),
                Kind::Pressure if !spec.pressure.is_free() => Some(1),
                _ => None,
            };
            if let Some(j) = driven {
                item.action = Some(if order == 1 { ds[0][j] } else { 0. });
                continue;
            }
            if let Some(e) = failure {
                if item.observable.kind == Kind::EquilibriumIsobaricHeatCapacity && order == 1 {
                    // The thermal tangent is independent of the refused source direction.
                    item.value = self.cp(&vec![0.; ds[0].len()]).0.value;
                }
                item.status = e;
                continue;
            }
            if order != 1
                && matches!(
                    item.observable.kind,
                    Kind::PhaseBulkRelativePermittivity | Kind::AssociationSiteFraction
                )
            {
                item.status = Status::EnergyOrderUnavailable;
                continue;
            }
            if item.observable.kind == Kind::EquilibriumIsobaricHeatCapacity {
                let start = rows::control_width(c) + 4 * c.inputs().reactions.len();
                if ds
                    .iter()
                    .any(|d| norm(&d[start..start + c.solids().len()]) > 0.)
                {
                    item.status = Status::ReferenceUnavailable;
                    continue;
                }
                if order != 1 {
                    item.status = Status::EnergyOrderUnavailable;
                    continue;
                }
                let (v, adjoint) = self.cp(&ds[0]);
                *item = v;
                batch.used_adjoint = adjoint;
                continue;
            }
            match s.value().map(|x| x * magnitude / paths as f64) {
                Ok(v) if v.is_finite() => item.action = Some(v),
                _ => item.status = Status::Nonfinite,
            }
        }
        batch.linear_solves = self.linear_solves;
        batch.maximum_energy_order = self.maximum_energy_order;
        batch
    }
}
fn validate_observable(s: &QualifiedState<'_>, o: SolvedStateObservable) -> problem::Result<()> {
    o.validate(s.system)?;
    if matches!(
        o.kind,
        Kind::PhaseLogActivity
            | Kind::PhaseLogFugacityCoefficient
            | Kind::PhaseResidualChemicalPotentialOverRt
    ) {
        require(
            s.system.phases()[o.phase].support.contains(&o.component),
            "species outside phase support",
        )?;
    }
    Ok(())
}
pub(super) fn validate(
    s: &QualifiedState<'_>,
    os: &[SolvedStateObservable],
    ds: &[SolvedStateActionDirection],
) -> problem::Result<Vec<Vec<f64>>> {
    require(!os.is_empty(), "no solved-state observables")?;
    let c = s.system;
    let a = c.inputs();
    if a.saturated() {
        let spec = &a.specification;
        require(
            a.solids.len() == 1
                && a.solids[0].cage.is_none()
                && c.phases().len() == 1
                && spec.temperature.is_free() != spec.pressure.is_free()
                && spec.targets.is_empty()
                && c.path.is_none()
                && c.condition().is_none()
                && a.reactions.is_empty()
                && c.topology().titrants.is_empty()
                && c.topology().compartments.is_empty()
                && a.loading.is_none()
                && ds.iter().all(|d| {
                    d.active_parameters
                        .iter()
                        .chain(&d.solid_log_k)
                        .all(|&x| x == 0.)
                }),
            SATURATED_UNAVAILABLE,
        )?;
    }
    validate_request(s, os, ds)
}
const SATURATED_UNAVAILABLE: &str = "solved-state actions unavailable on saturated solid cells";
pub(super) fn validate_boundary(
    s: &QualifiedState<'_>,
    os: &[SolvedStateObservable],
    ds: &[SolvedStateActionDirection],
) -> problem::Result<Vec<Vec<f64>>> {
    require(!s.system.inputs().saturated(), SATURATED_UNAVAILABLE)?;
    validate_request(s, os, ds)
}
fn validate_request(
    s: &QualifiedState<'_>,
    os: &[SolvedStateObservable],
    ds: &[SolvedStateActionDirection],
) -> problem::Result<Vec<Vec<f64>>> {
    s.validate()?;
    require(!ds.is_empty(), "solved-state action order")?;
    for (i, &o) in os.iter().enumerate() {
        validate_observable(s, o)?;
        require(!os[..i].contains(&o), "duplicate solved-state selector")?;
    }
    ds.iter().map(|d| d.control(s.system)).collect()
}
fn caloric_observable(o: SolvedStateObservable) -> bool {
    matches!(
        o.kind,
        Kind::SystemEnthalpy
            | Kind::SystemEntropy
            | Kind::SystemInternalEnergy
            | Kind::PhaseEnthalpy
            | Kind::SolidEnthalpy
            | Kind::EquilibriumIsobaricHeatCapacity
    ) || matches!(
        o.property,
        Some(
            PropertyObservable::IdealEnthalpy
                | PropertyObservable::ResidualEnthalpy
                | PropertyObservable::TotalEnthalpy
                | PropertyObservable::IdealEntropy
                | PropertyObservable::ResidualEntropy
                | PropertyObservable::TotalEntropy
                | PropertyObservable::IdealInternalEnergy
                | PropertyObservable::ResidualInternalEnergy
                | PropertyObservable::TotalInternalEnergy
                | PropertyObservable::IdealIsobaricHeatCapacity
                | PropertyObservable::TotalIsobaricHeatCapacity
                | PropertyObservable::IdealIsochoricHeatCapacity
                | PropertyObservable::TotalIsochoricHeatCapacity
        )
    )
}
/// Zero-order observable read without sensitivity factorization or weak-solid derivative rejection.
pub fn solved_state_observable_value(
    s: &QualifiedState<'_>,
    observable: SolvedStateObservable,
) -> problem::Result<SolvedStateActionValue> {
    s.validate()?;
    validate_observable(s, observable)?;
    let refused = |status| {
        Ok(SolvedStateActionValue {
            observable,
            diagnostic_message: None,
            value: None,
            action: None,
            status,
        })
    };
    let c = s.system;
    if (caloric_observable(observable) && observable.kind != Kind::SolidEnthalpy)
        || observable.kind == Kind::EquilibriumIsobaricHeatCapacity
    {
        if c.model()
            .helmholtz()
            .is_some_and(|m| m.parameters().fixed.ideal_gas)
        {
            return refused(Status::EnergyOrderUnavailable);
        }
        if c.inputs()
            .reactions
            .iter()
            .any(|r| matches!(r.law, ReactionLaw::SpeciesThermochemistry))
        {
            return refused(Status::ReferenceUnavailable);
        }
    }
    if observable.kind == Kind::EquilibriumIsobaricHeatCapacity {
        return refused(Status::EnergyOrderUnavailable);
    }
    let at = match s.point_data() {
        Ok(at) => at,
        Err(e) => return refused(row_status(e)),
    };
    let control = vec![0.; rows::extended_control_width(c)];
    let origin = match ModeBlock::new(c, &at) {
        Ok(Some(block)) => match block.series(std::slice::from_ref(&at.point), &control) {
            Ok(r) => r,
            Err(status) => return refused(status),
        },
        Ok(None) => {
            let mut r = match rows::evaluate_row_series(
                c,
                &at,
                std::slice::from_ref(&at.point),
                &control,
            ) {
                Ok(r) => r,
                Err(e) => return refused(row_status(e)),
            };
            if let Some((_, e)) = r.unavailable.take() {
                return refused(row_status(e));
            }
            r
        }
        Err(status) => return refused(status),
    };
    let p = Projection {
        detail: Default::default(),
        qualified: s,
        at: &at,
        center: None,
        rows: &origin,
        control: &[],
        state: std::slice::from_ref(&at.point),
        order: 0,
    };
    match p.get(observable) {
        Ok(x) => Ok(SolvedStateActionValue {
            observable,
            diagnostic_message: None,
            value: Some(x.coefficients()[0]),
            action: None,
            status: Status::Available,
        }),
        Err(status) => {
            let mut item = refused(status)?;
            item.diagnostic_message = p.detail.get();
            Ok(item)
        }
    }
}
/// Use the driver's explicit weak set for classified solids. A strictly
/// negative affinity outside its propagated error can be smaller than the
/// row tolerance. Reapplying that tolerance would discard a resolved face.
pub fn classified_solid_actions(
    result: &crate::driver::EquilibriumResult,
    os: &[SolvedStateObservable],
    ds: &[SolvedStateActionDirection],
    independent: bool,
) -> problem::Result<Vec<SolvedStateActionBatch>> {
    let state = result.action_state();
    require(independent || ds.len() <= 3, "action order exceeds three")?;
    let controls = validate(&state, os, ds)?;
    let face = result
        .solid_candidate
        .as_ref()
        .ok_or_else(|| problem::DeclaredError::InvalidInput("unclassified solids".into()))?;
    let resolved = face.status.iter().enumerate().all(|(i, status)| {
        use crate::solids::SolidStatus::*;
        match status {
            Pinned | Tied => true,
            Present => face.rows[i].amount_mol > face.margins[i],
            Absent => face.rows[i].affinity < -face.margins[i],
            Weak => false,
        }
    });
    let mut center = if resolved {
        Center::solid_limit(&state)
    } else {
        Err(Status::PhaseBoundaryNotDifferentiable)
    };
    let width = if independent { 1 } else { controls.len() };
    Ok(controls
        .chunks(width)
        .map(|d| match &mut center {
            Ok(center) => center.evaluate(os, d),
            Err(status) => SolvedStateActionBatch::refused(os, width, *status),
        })
        .collect())
}
/// One mixed derivative, in physical units, for each requested row.
pub fn solved_state_actions(
    s: &QualifiedState<'_>,
    os: &[SolvedStateObservable],
    ds: &[SolvedStateActionDirection],
) -> problem::Result<SolvedStateActionBatch> {
    require(ds.len() <= 3, "action order exceeds three")?;
    let controls = validate(s, os, ds)?;
    Ok(match Center::new(s) {
        Ok(mut center) => center.evaluate(os, &controls),
        Err(e) => SolvedStateActionBatch::refused(os, ds.len(), e),
    })
}
/// Independent first derivatives, in supplied direction order.
pub fn solved_state_first_actions<'a>(
    s: &QualifiedState<'a>,
    os: &[SolvedStateObservable],
    ds: &[SolvedStateActionDirection],
    cache: &mut SolvedStateCaloricCenter<'a>,
) -> problem::Result<Vec<SolvedStateActionBatch>> {
    let controls = validate(s, os, ds)?;
    cache.evaluate(s, os, &controls)
}

#[derive(Debug)]
pub struct EquilibriumNumericalEstimates {
    pub residual: Vec<f64>,
    pub row_floor: Vec<f64>,
    pub physical_scale: Vec<f64>,
    pub jacobian: Matrix,
    pub coordinates: LinearError,
    // A left scaling used only by the solve. Export canonical rows above.
    pressure_scale: Vec<f64>,
    /// The defining residual was evaluated in wider arithmetic before export.
    pub wider_residual_available: bool,
}
pub fn equilibrium_numerical_estimates(
    s: &QualifiedState<'_>,
) -> Admitted<EquilibriumNumericalEstimates> {
    let c = s.system;
    let n = s.point.len();
    // A pinned neutral bubble requires no clamp or mode probes. Avoid
    // inverting the unscaled Jacobian before the physical error solve.
    let bubble = crate::driver::newton_eligible(c)
        && c.inputs().specification.pressure.is_free()
        && c.n_feed().len() > 1
        && s.clamped_rows.is_empty();
    let (at, def, jacobian) = if bubble {
        let at = s.point_data().map_err(row_status)?;
        let def = rows::evaluate_at(c, &at).map_err(row_status)?.values;
        s.gate(&at, &def, None, false)?;
        let j = Matrix::new(n, n, rows::jacobian_at(c, &at, false).map_err(row_status)?)
            .map_err(|_| Status::RankDeficient)?;
        (at, def, j)
    } else {
        let center = Center::new(s)?;
        let def = center
            .series(
                std::slice::from_ref(&center.at.point),
                &vec![0.; rows::extended_control_width(c)],
            )?
            .rows
            .remove(0);
        (center.at, def, center.jacobian)
    };
    // Isothermal replay lets the row owner compare the phase gradient in
    // wider arithmetic, including the implicit association error.
    let floor_point = rows::prepare_point(
        c,
        s.point,
        rows::PrepareOptions {
            clamped_rows: s.clamped_rows.clone(),
            solid_present: Some(s.active_solids.clone()),
            ..Default::default()
        },
    )
    .map_err(row_status)?;
    let wide = rows::pure_residual(c, &floor_point).map_err(row_status)?;
    let wider_residual_available = wide.is_some();
    let residual = match wide {
        Some(rows) => rows,
        None => def,
    };
    let u = rows::row_uncertainty_at(c, &floor_point).map_err(row_status)?;
    let physical_scale = scales(c, &at);
    let mut row_floor = vec![0.; n];
    let j = (0..n)
        .flat_map(|i| jacobian.row(i).iter().copied())
        .collect::<Vec<_>>();
    epcsaft_core::linear_error::canonical_row_floor(
        &j,
        &physical_scale,
        &u.terms,
        &u.inner,
        &mut row_floor,
    )
    .map_err(|_| Status::IllConditioned)?;
    let mut pressure_scale = vec![];
    let identity = Matrix::identity(n);
    let coordinates = match linear_error(
        &jacobian,
        &physical_scale,
        &residual,
        &row_floor,
        &identity,
        policy_for(n),
    )
    .map_err(solve_status)
    {
        Err(Status::LinearSolveResidual) if bubble => {
            // Near coalescence, a unit inverse column can lose the backward
            // test in ideal-pressure units. Change the row units to relative
            // pressure and retry with the identical rank and residual tests.
            pressure_scale = relative_pressure_scale(c, &at);
            projected_error(
                &jacobian,
                &physical_scale,
                &residual,
                &row_floor,
                &identity,
                &pressure_scale,
            )?
        }
        other => other?,
    };
    Ok(EquilibriumNumericalEstimates {
        residual,
        row_floor,
        physical_scale,
        jacobian,
        coordinates,
        pressure_scale,
        wider_residual_available,
    })
}
pub(crate) fn relative_pressure_scale(c: &CompiledSystem, at: &PhasePoint) -> Vec<f64> {
    c.layout()
        .rows()
        .iter()
        .map(|row| {
            if row.kind == RowKind::Pressure {
                R * at.temperature / (at.phases[row.phase].volume * at.phases[row.phase].pressure)
            } else {
                1.
            }
        })
        .collect()
}
pub(crate) fn projected_error(
    j: &Matrix,
    h: &[f64],
    r: &[f64],
    floor: &[f64],
    g: &Matrix,
    scale: &[f64],
) -> Admitted<LinearError> {
    let n = r.len();
    if scale.is_empty() {
        return linear_error(j, h, r, floor, g, policy_for(n)).map_err(solve_status);
    }
    let a = Matrix::from_fn(n, n, |i, k| j[(i, k)] * scale[i]);
    let res = super::factor::scale(r, scale).map_err(solve_status)?;
    let floors = super::factor::scale(floor, scale).map_err(solve_status)?;
    linear_error(&a, h, &res, &floors, g, policy_for(n)).map_err(solve_status)
}
pub fn project_numerical_estimate(
    e: &EquilibriumNumericalEstimates,
    gradients: &Matrix,
) -> Admitted<LinearError> {
    projected_error(
        &e.jacobian,
        &e.physical_scale,
        &e.residual,
        &e.row_floor,
        gradients,
        &e.pressure_scale,
    )
}
