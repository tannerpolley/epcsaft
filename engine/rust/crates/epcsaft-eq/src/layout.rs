//! Coordinate and defining-row order from equilibrium/request_compile.cpp.
//! Only single-state critical conditions can accompany a fitting declaration.
use crate::declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology, validate_common};
use crate::feed::{check_composition, neutral};
use crate::problem::{
    AmountKind, DeclaredError, EquilibriumPolicy, FeedKind, ModelKind, PhaseKind, PhaseSpec,
    ReactionLaw, Result, TargetKind, TargetValue, nonnegative, positive, require,
};
use std::ops::Range;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EnvelopeCoordinate {
    LogTemperature,
    LogPressure,
    LogK(usize),
}

#[derive(Clone, Debug, PartialEq)]
pub enum Condition {
    Critical {
        density_guess: f64,
        mode_guess: Vec<f64>,
    },
    Spinodal {
        density_guess: f64,
        mode_guess: Vec<f64>,
        density_nodes: Vec<f64>,
    },
    Envelope {
        coordinate: EnvelopeCoordinate,
        target: f64,
    },
    Azeotrope,
}

/// Supplied by the balance compiler after inventory restrictions and charge reduction.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BalanceShape {
    pub rank: usize,
    pub conserves_total_moles: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Coordinate {
    LogMoleFraction { phase: usize, species: usize },
    LogRelativeAmount(usize),
    Amount(usize),
    LogPacking(usize),
    LogDensity(usize),
    SolidAmount(usize),
    Mode(usize),
    Lever(usize),
    Loading,
    Temperature,
    Pressure,
    Titrant(usize),
    PressureOffset(usize),
    MoietyDual(usize),
    ChargeDual(usize),
}

impl Coordinate {
    fn logarithmic(self) -> bool {
        matches!(
            self,
            Self::LogMoleFraction { .. }
                | Self::LogRelativeAmount(_)
                | Self::LogPacking(_)
                | Self::LogDensity(_)
        )
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PhaseBlock {
    pub composition: Range<usize>,
    pub amount: Option<usize>,
    pub volume: Option<usize>,
    pub charge_dual: Option<usize>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RowKind {
    Chemical,
    Pressure,
    Moiety,
    Electro,
    Normalization,
    PrescribedComposition,
    Enthalpy,
    Entropy,
    InternalEnergy,
    Volume,
    ReactionMassAction,
    CriticalMode,
    CriticalNormalization,
    CriticalCubic,
    SpinodalMode,
    SpinodalNormalization,
    EnvelopeCondition,
    AzeotropeCondition,
    SolidAffinity,
    ReactionMolarity,
    SaturationPressure,
    Fugacity,
    PartialPressure,
    WaterActivity,
    PH,
    Redox,
    LoadingRatio,
    PhaseVolume,
}

impl RowKind {
    pub fn stationarity(self) -> bool {
        matches!(self, Self::Chemical | Self::Pressure | Self::SolidAffinity)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Row {
    pub kind: RowKind,
    pub phase: usize,
    pub index: usize,
}

#[derive(Clone, Debug)]
pub struct Layout {
    columns: Vec<Coordinate>,
    rows: Vec<Row>,
    phases: Vec<PhaseBlock>,
    mode: Range<usize>,
    ties: Range<usize>,
    section: Option<usize>,
    amount_rank: usize,
    primal_size: usize,
    feasibility: bool,
    prescribed_pressure: Option<usize>,
    policy: EquilibriumPolicy,
}

impl Layout {
    pub fn new(problem: &DeclaredProblem, balance: BalanceShape) -> Result<Self> {
        Self::build(
            problem.topology(),
            problem.inputs(),
            balance,
            problem.topology().critical.as_ref(),
            None,
        )
    }

    pub fn special(
        topology: &DeclaredTopology,
        inputs: &DeclaredInputs,
        condition: &Condition,
    ) -> Result<Self> {
        let (composition, _) = validate_common(topology, inputs)?;
        validate_specification(topology, inputs, &composition, Some(condition))?;
        let balance = BalanceShape {
            rank: topology.phases()[0].support.len(),
            conserves_total_moles: true,
        };
        Self::build(topology, inputs, balance, Some(condition), None)
    }

    pub fn columns(&self) -> &[Coordinate] {
        &self.columns
    }
    pub fn column(&self, coordinate: Coordinate) -> Option<usize> {
        self.columns.iter().position(|c| *c == coordinate)
    }
    /// Pack the full defining point from natural values in support order.
    /// For an ideal solution the supplied relative amounts are n_i/N_feed.
    pub fn pack(&self, mut value: impl FnMut(Coordinate) -> f64) -> Result<Vec<f64>> {
        self.columns
            .iter()
            .map(|&c| {
                let v = value(c);
                self.check_value(c, v)?;
                Ok(if c.logarithmic() { v.ln() } else { v })
            })
            .collect()
    }

    /// Invert the coordinate map without normalizing independent compositions.
    pub fn unpack(&self, point: &[f64]) -> Result<Vec<f64>> {
        require(
            point.len() == self.unknown_count(),
            "defining point width mismatch",
        )?;
        self.columns
            .iter()
            .zip(point)
            .map(|(&c, &q)| {
                let v = if c.logarithmic() { q.exp() } else { q };
                self.check_value(c, v)?;
                Ok(v)
            })
            .collect()
    }

    fn check_value(&self, c: Coordinate, value: f64) -> Result<()> {
        use Coordinate::*;
        let valid = match c {
            LogPacking(_) => {
                (self.policy.packing_floor..=self.policy.packing_ceiling).contains(&value)
            }
            LogMoleFraction { .. }
            | LogRelativeAmount(_)
            | LogDensity(_)
            | Temperature
            | Pressure => positive(value),
            Amount(_) | SolidAmount(_) => nonnegative(value),
            _ => value.is_finite(),
        };
        require(valid, "invalid natural coordinate")
    }

    pub fn rows(&self) -> &[Row] {
        &self.rows
    }
    pub fn phases(&self) -> &[PhaseBlock] {
        &self.phases
    }
    pub fn primal_size(&self) -> usize {
        self.primal_size
    }
    pub fn unknown_count(&self) -> usize {
        self.columns.len()
    }
    pub fn optimizer_size(&self) -> usize {
        if self.feasibility {
            self.unknown_count()
        } else {
            self.primal_size
        }
    }
    pub fn feasibility(&self) -> bool {
        self.feasibility
    }
    pub fn prescribed_pressure(&self) -> Option<usize> {
        self.prescribed_pressure
    }
    pub fn policy(&self) -> &EquilibriumPolicy {
        &self.policy
    }
    /// Rank available to neutral phase amounts. Charge gauges retain
    /// independent species balances but cannot carry a phase inventory.
    pub fn amount_rank(&self) -> usize {
        self.amount_rank
    }
    pub fn free_amounts(&self) -> impl Iterator<Item = usize> + '_ {
        self.phases.iter().filter_map(|p| p.amount)
    }
    pub fn constraint_rows(&self) -> impl Iterator<Item = usize> + '_ {
        self.rows
            .iter()
            .enumerate()
            .filter_map(|(i, r)| (self.feasibility || !r.kind.stationarity()).then_some(i))
    }

    pub(crate) fn build(
        topology: &DeclaredTopology,
        a: &DeclaredInputs,
        balance: BalanceShape,
        condition: Option<&Condition>,
        gauges: Option<&crate::declared::membrane::ChargeGauges>,
    ) -> Result<Self> {
        use Coordinate as C;
        use RowKind as R;
        let phases = topology.phases();
        let prescribed = a.prescribed_liquid_composition.is_some();
        let ideal = a.model.is_ideal_solution();
        let spec = &a.specification;
        let rank = balance.rank;
        let rigid = topology.rigid_count();
        let free = phases
            .iter()
            .filter(|p| p.amount == AmountKind::Free)
            .count();
        require(
            rank > 0
                && rank <= a.species.len()
                && (prescribed || free <= rank + spec.targets.len() + rigid),
            "invalid balance rank or excess free phases",
        )?;
        if ideal {
            require(
                rank + a.reactions.len() == phases[0].support.len(),
                "ideal balance and reaction count mismatch",
            )?;
        }
        if prescribed {
            require(
                rank == phases[0].support.len(),
                "prescribed support rank mismatch",
            )?;
        }
        if balance.conserves_total_moles {
            validate_pin_sum(phases, a.policy.tolerances.composition_sum)?;
        } else {
            require(
                !a.reactions.is_empty()
                    && !spec
                        .targets
                        .iter()
                        .any(|(_, v)| matches!(v, TargetValue::Molar(_))),
                "molar targets require a declaration that conserves total moles",
            )?;
        }
        let feasibility = ideal
            || rigid > 0
            || !topology.titrants.is_empty()
            || prescribed
            || free != phases.len()
            || !spec.targets.is_empty()
            || condition.is_some();
        let mut columns = Vec::new();
        let mut blocks = Vec::new();
        let mut rows = Vec::new();
        let mut add = |kind, phase, index| rows.push(Row { kind, phase, index });
        let mut charged = Vec::new();
        let mut omitted = false;
        for (phase, p) in phases.iter().enumerate() {
            let begin = columns.len();
            for &species in &p.support {
                if ideal {
                    columns.push(C::LogRelativeAmount(species));
                } else {
                    columns.push(C::LogMoleFraction { phase, species });
                    add(R::Chemical, phase, species);
                }
            }
            let composition = begin..columns.len();
            let amount = (!ideal && !prescribed && p.amount == AmountKind::Free).then(|| {
                columns.push(C::Amount(phase));
                columns.len() - 1
            });
            let volume = (!ideal).then(|| {
                columns.push(if a.model == ModelKind::IdealGas {
                    C::LogDensity(phase)
                } else {
                    C::LogPacking(phase)
                });
                add(R::Pressure, phase, 0);
                columns.len() - 1
            });
            blocks.push(PhaseBlock {
                composition,
                amount,
                volume,
                charge_dual: None,
            });
            if !ideal && p.support.iter().any(|&i| a.species[i].charge != 0) {
                if let Some(g) = gauges {
                    if g.independent.contains(&phase) {
                        charged.push(phase);
                    }
                } else if !omitted && p.amount != AmountKind::Pinned(0.0) {
                    require(
                        p.kind != PhaseKind::Vapor,
                        "cannot omit a charged vapor balance",
                    )?;
                    omitted = true;
                } else {
                    charged.push(phase);
                }
            }
        }
        if ideal {
            let kind = if a.model == ModelKind::IdealMolarity {
                R::ReactionMolarity
            } else {
                R::ReactionMassAction
            };
            for i in 0..a.reactions.len() {
                add(kind, 0, i);
            }
        }
        for &phase in &charged {
            add(R::Electro, phase, 0);
        }
        if prescribed {
            add(R::Normalization, 1, 0);
            for i in 0..rank {
                add(R::PrescribedComposition, 0, i);
            }
        } else {
            let first = if matches!(condition, Some(Condition::Azeotrope)) {
                rank - 1
            } else {
                0
            };
            for i in first..rank {
                add(R::Moiety, 0, i);
            }
            if !ideal {
                for phase in 0..phases.len() {
                    add(R::Normalization, phase, 0);
                }
            }
        }
        for (i, s) in a.solids.iter().enumerate() {
            if s.amount == AmountKind::Free {
                columns.push(C::SolidAmount(i));
                add(R::SolidAffinity, 0, i);
            }
        }
        for &(kind, _) in &spec.targets {
            add(
                match kind {
                    TargetKind::Volume => R::Volume,
                    TargetKind::Enthalpy => R::Enthalpy,
                    TargetKind::Entropy => R::Entropy,
                    TargetKind::InternalEnergy => R::InternalEnergy,
                },
                0,
                0,
            );
        }
        match condition {
            Some(Condition::Critical { .. } | Condition::Spinodal { .. }) => {
                let critical = matches!(condition, Some(Condition::Critical { .. }));
                for i in 0..rank {
                    columns.push(C::Mode(i));
                    add(
                        if critical {
                            R::CriticalMode
                        } else {
                            R::SpinodalMode
                        },
                        0,
                        i,
                    );
                }
                add(
                    if critical {
                        R::CriticalNormalization
                    } else {
                        R::SpinodalNormalization
                    },
                    0,
                    rank,
                );
                if critical {
                    add(R::CriticalCubic, 0, rank + 1);
                }
            }
            Some(Condition::Envelope { .. }) => add(R::EnvelopeCondition, 0, 0),
            Some(Condition::Azeotrope) => add(R::AzeotropeCondition, 0, 0),
            None => {}
        }
        if a.loading.is_some() {
            columns.push(C::Loading);
            add(R::SaturationPressure, 0, 0);
        }
        if spec.temperature.is_free() {
            columns.push(C::Temperature);
        }
        if spec.pressure.is_free() {
            columns.push(C::Pressure);
        }
        for (i, t) in topology.titrants.iter().enumerate() {
            use crate::open::OpenCondition::*;
            columns.push(C::Titrant(i));
            add(
                match t.condition {
                    Fugacity { .. } => R::Fugacity,
                    PartialPressure { .. } => R::PartialPressure,
                    WaterActivity { .. } => R::WaterActivity,
                    PH { .. } => R::PH,
                    Redox { .. } => R::Redox,
                    LoadingRatio { .. } => R::LoadingRatio,
                },
                t.phase,
                i,
            );
        }
        for (p, s) in topology.compartments.iter().enumerate() {
            if matches!(
                s.offset,
                crate::declared::membrane::PressureOffset::Free { .. }
            ) {
                columns.push(C::PressureOffset(p));
                add(R::PhaseVolume, p, p);
            }
        }
        let gauges = if ideal {
            0
        } else {
            phases
                .iter()
                .filter(|p| p.support.iter().any(|&i| a.species[i].charge != 0))
                .count()
                - charged.len()
        };
        let amount_rank = rank.saturating_sub(gauges);
        let primal_size = columns.len();
        if !ideal {
            columns.extend((0..rank).map(C::MoietyDual));
            for phase in charged {
                blocks[phase].charge_dual = Some(columns.len());
                columns.push(C::ChargeDual(phase));
            }
        }
        let first = rows
            .iter()
            .position(|r| matches!(r.kind, R::CriticalMode | R::SpinodalMode))
            .unwrap_or(0);
        let count = rows
            .iter()
            .filter(|r| {
                matches!(
                    r.kind,
                    R::CriticalMode
                        | R::SpinodalMode
                        | R::CriticalNormalization
                        | R::SpinodalNormalization
                        | R::CriticalCubic
                )
            })
            .count();
        Ok(Self {
            mode: first..first + count,
            ties: 0..0,
            section: None,
            columns,
            rows,
            phases: blocks,
            amount_rank,
            primal_size,
            feasibility,
            prescribed_pressure: prescribed.then_some(primal_size - 1),
            policy: a.policy,
        })
    }
}

fn validate_pin_sum(phases: &[PhaseSpec], tolerance: f64) -> Result<()> {
    let mut sum = 0.0;
    let mut all = true;
    for p in phases {
        match p.amount {
            AmountKind::Pinned(x) => sum += x,
            AmountKind::Free => all = false,
        }
    }
    require(
        sum - 1.0 <= tolerance && (!all || (sum - 1.0).abs() <= tolerance),
        "inconsistent pinned fractions",
    )
}

pub(crate) fn validate_specification(
    topology: &DeclaredTopology,
    a: &DeclaredInputs,
    composition: &[f64],
    condition: Option<&Condition>,
) -> Result<()> {
    let phases = topology.phases();
    let spec = &a.specification;
    let t = spec.temperature.is_free();
    let p = spec.pressure.is_free();
    let count = usize::from(t) + usize::from(p);
    let pins = phases
        .iter()
        .filter(|x| x.amount != AmountKind::Free)
        .count();
    let targets = spec.targets.len();
    let reacting = !a.reactions.is_empty();
    let neutral_fluid =
        !reacting && a.source_reference.is_none() && a.species.iter().all(|s| s.charge == 0);
    if let Some(x) = &a.prescribed_liquid_composition {
        require(
            condition.is_none()
                && !t
                && p
                && targets == 0
                && !reacting
                && a.solids.is_empty()
                && a.source_reference.is_none()
                && a.loading.is_none()
                && a.model == ModelKind::Helmholtz
                && a.feed.values.is_empty()
                && a.feed.solvent.is_empty()
                && pins == 0,
            "incompatible prescribed liquid specification",
        )?;
        return validate_prescribed(phases, a, x);
    }
    if !reacting {
        validate_pin_sum(phases, a.policy.tolerances.composition_sum)?;
    }
    let pair = spec.flash_pair();
    require(
        a.model != ModelKind::IdealGas || pair || (count == 0 && targets == 0),
        "ideal-gas equilibrium requires fixed T/P or an admitted neutral flash pair",
    )?;
    if targets != 0 {
        use TargetKind::*;
        let has = |k| spec.targets.iter().any(|(kind, _)| *kind == k);
        require(
            !(t && p && has(InternalEnergy)) || has(Volume),
            "UV requires a Volume target in addition to InternalEnergy",
        )?;
        require(
            pins == 0 && spec.pair().is_some() && condition.is_none() && a.loading.is_none(),
            &format!(
                "unsupported flash specification: incompatible targets {:?} with temperature {:?}, pressure {:?}, {pins} pins",
                spec.targets, spec.temperature, spec.pressure
            ),
        )?;
        require(
            !pair || neutral_fluid,
            "new caloric pairs require declared neutral nonreacting free phases",
        )?;
        require(
            !pair || (spec.temperature.seed().is_some() && spec.pressure.seed().is_some()),
            "flash specification requires an explicit guess for each free temperature or pressure",
        )?;
        if (has(Volume) || has(InternalEnergy))
            && let Some(r) = a.reactions.iter().find(|r| {
                r.reference
                    .is_some_and(|d| d.reference_pressure_pa.is_none())
            })
        {
            return Err(DeclaredError::InvalidInput(format!(
                "reaction {}: V/U requires a fixed-source standard, not a system-pressure standard",
                r.name
            )));
        }
    }
    let extra = match condition {
        Some(Condition::Critical { .. }) => 2,
        Some(Condition::Spinodal { .. } | Condition::Envelope { .. }) => 1,
        _ => 0,
    };
    if count < pins {
        let phase = phases
            .iter()
            .find(|x| x.amount != AmountKind::Free)
            .unwrap();
        return Err(DeclaredError::InvalidInput(format!(
            "pinned phase {} requires a free T or P",
            phase.name
        )));
    }
    require(
        count == pins + targets + extra,
        "free temperature or pressure requires a pinned phase amount",
    )?;
    require(
        phases.len() - pins <= a.species.len() + targets + topology.rigid_count(),
        &format!(
            "phase count exceeds balance rank for phase {}; pin a phase or free T or P",
            phases.last().unwrap().name
        ),
    )?;
    if let Some(c) = condition {
        require(
            a.model == ModelKind::Helmholtz && neutral_fluid && targets == 0 && a.loading.is_none(),
            "incompatible special condition",
        )?;
        return validate_condition(phases, a, composition, c);
    }
    if a.model.is_ideal_solution() {
        require(
            phases.len() == 1
                && phases[0].kind == PhaseKind::Liquid
                && count == 0
                && phases[0].packing_guess.is_none()
                && phases[0].composition_guess.iter().copied().all(positive)
                && a.solids.is_empty()
                && a.source_reference.is_none()
                && a.standard_gibbs_j_per_mol.is_empty()
                && a.reactions.iter().all(|r| {
                    r.reference.is_none()
                        && matches!(
                            r.law,
                            ReactionLaw::EquilibriumConstant(_) | ReactionLaw::Correlation(_)
                        )
                        && neutral(&a.species, &r.stoichiometry)
                })
                && (a.feed.kind == FeedKind::Amounts
                    || (a.model == ModelKind::IdealMoleFraction
                        && a.feed.kind == FeedKind::MoleFractions))
                && neutral(&a.species, &a.feed.values),
            "incompatible ideal solution specification",
        )?;
    }
    if a.model == ModelKind::IdealGas {
        require(
            phases.len() == 1
                && phases[0].kind == PhaseKind::Vapor
                && phases[0].packing_guess.is_none()
                && a.solids.is_empty()
                && a.source_reference.is_none()
                && (!reacting || count == 0)
                && pins == 0,
            "incompatible ideal gas specification",
        )?;
    }
    if let Some(l) = &a.loading {
        require(
            !t && p
                && pins == 1
                && phases.len() == 2
                && phases
                    .iter()
                    .any(|s| s.kind == PhaseKind::Liquid && s.amount == AmountKind::Free)
                && phases
                    .iter()
                    .any(|s| s.kind == PhaseKind::Vapor && s.amount == AmountKind::Pinned(0.0))
                && a.feed.kind == FeedKind::Amounts,
            "loading requires a free liquid and incipient vapor at fixed temperature",
        )?;
        require(
            positive(l.lower)
                && positive(l.upper)
                && l.upper > l.lower
                && (l.lower..=l.upper).contains(&l.seed)
                && positive(l.pressure_pa),
            "invalid loading bounds, seed or pressure",
        )?;
        let n = a.species.len();
        require(
            l.initial.len() == n
                && l.direction.len() == n
                && (0..n).all(|i| {
                    nonnegative(l.initial[i])
                        && nonnegative(l.direction[i])
                        && a.feed.values[i] == l.initial[i] + l.seed * l.direction[i]
                })
                && positive(l.direction.iter().sum())
                && neutral(&a.species, &l.direction),
            "invalid loading increment or feed seed",
        )?;
    }
    Ok(())
}

fn validate_prescribed(phases: &[PhaseSpec], a: &DeclaredInputs, x: &[f64]) -> Result<()> {
    let support: Vec<_> = (0..x.len()).filter(|&i| x[i] > 0.0).collect();
    require(
        phases.len() == 2
            && phases.iter().all(|s| {
                s.kind == PhaseKind::Liquid && s.support == support && s.packing_guess.is_none()
            })
            && support.iter().any(|&i| a.species[i].charge > 0),
        "prescribed liquids require common ionic support",
    )?;
    let guess = &phases[1].composition_guess;
    let mut full = vec![0.0; x.len()];
    if guess.len() == x.len() {
        full.copy_from_slice(guess);
    } else {
        require(guess.len() == support.len(), "missing conjugate guess")?;
        for (&i, &v) in support.iter().zip(guess) {
            full[i] = v;
        }
    }
    require(
        full.iter().zip(x).all(|(&v, &w)| (v > 0.0) == (w > 0.0)),
        "conjugate support mismatch",
    )?;
    check_composition(&a.species, &full, a.policy.tolerances.composition_sum)
}

fn validate_condition(
    phases: &[PhaseSpec],
    a: &DeclaredInputs,
    composition: &[f64],
    c: &Condition,
) -> Result<()> {
    let n = a.species.len();
    let t = a.specification.temperature.is_free();
    let p = a.specification.pressure.is_free();
    let support = &phases[0].support;
    let incipient = phases.len() == 2
        && phases[1].support == *support
        && phases.iter().any(|s| s.amount == AmountKind::Pinned(0.0))
        && phases.iter().any(|s| s.amount == AmountKind::Free);
    match c {
        Condition::Critical {
            density_guess,
            mode_guess,
        }
        | Condition::Spinodal {
            density_guess,
            mode_guess,
            ..
        } => {
            require(
                p && t == matches!(c, Condition::Critical { .. })
                    && phases.len() == 1
                    && support.len() == n
                    && composition.iter().copied().all(positive)
                    && positive(*density_guess)
                    && (mode_guess.is_empty()
                        || (mode_guess.len() == n && mode_guess.iter().all(|v| v.is_finite()))),
                "invalid mode condition",
            )?;
            if let Condition::Spinodal { density_nodes, .. } = c {
                require(
                    n >= 2
                        && density_nodes.len() >= 2
                        && density_nodes.iter().copied().all(positive)
                        && density_nodes.windows(2).all(|w| w[0] < w[1]),
                    "invalid spinodal density scan",
                )?;
            }
            Ok(())
        }
        Condition::Envelope { coordinate, target } => require(
            incipient
                && t
                && p
                && target.is_finite()
                && !matches!(coordinate,EnvelopeCoordinate::LogK(i) if !support.contains(i)),
            "invalid envelope",
        ),
        Condition::Azeotrope => require(
            incipient
                && n == 2
                && support.len() == n
                && phases[0].kind != phases[1].kind
                && composition.iter().copied().all(positive),
            "invalid binary azeotrope",
        ),
    }
}

impl Layout {
    pub fn mode_rows(&self) -> Range<usize> {
        self.mode.clone()
    }
    pub fn section_row(&self) -> Option<usize> {
        self.section
    }
    pub fn tie_rows(&self) -> Range<usize> {
        self.ties.clone()
    }
    pub fn row_index(&self, kind: RowKind, index: usize) -> Option<usize> {
        self.rows
            .iter()
            .position(|r| r.kind == kind && r.index == index)
    }
    /// Extend an already admitted physical declaration. Its pin, balance
    /// and mode equations remain in their original order.
    pub(crate) fn extend_path(&mut self, released: &[Coordinate], ties: usize) -> Result<()> {
        require(
            released.len() == ties + 1,
            "path requires one independent section",
        )?;
        for &col in released {
            require(self.column(col).is_none(), "duplicate path coordinate")?;
            if let Coordinate::Amount(i) = col {
                self.phases[i].amount = Some(self.primal_size);
            }
            self.columns.insert(self.primal_size, col);
            self.primal_size += 1;
        }
        for p in &mut self.phases {
            if let Some(j) = &mut p.charge_dual {
                *j += released.len();
            }
        }
        // Keep the public RowKind name for local continuation equations.
        // The dedicated indices distinguish ties from the free section.
        self.ties = self.rows.len()..self.rows.len() + ties;
        self.section = Some(self.ties.end);
        for index in 0..ties {
            self.rows.push(Row {
                kind: RowKind::EnvelopeCondition,
                phase: 0,
                index,
            });
        }
        self.rows.push(Row {
            kind: RowKind::EnvelopeCondition,
            phase: 0,
            index: ties,
        });
        self.feasibility = true;
        require(self.unknown_count() == self.rows.len(), "non-square path")
    }
}
