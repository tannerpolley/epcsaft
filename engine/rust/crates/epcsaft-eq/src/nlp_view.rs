//! Equilibrium adapter. Pounce sees x, the physical state is y = C x.
//! Only the backend applies the objective scale. Persisted multipliers are
//! per feed mole, independent of the starting chart.
use crate::{
    compile::CompiledSystem,
    layout::{Condition, Coordinate},
    nlp::*,
    problem::{DeclaredError, Result, positive, require},
    rows::*,
};
use epcsaft_core::numerical_policy as policy;
use std::time::Instant;

#[derive(Default, Debug)]
pub struct Work {
    pub evaluations: [usize; 5],
    pub prepared_points: usize,
    pub iterations: usize,
    pub last_mode: Option<Mode>,
    pub rejected: Vec<Rejection>,
    pub stop: Option<Stop>,
}
#[derive(Default)]
struct Cache {
    x: Vec<f64>,
    point: Option<PhasePoint>,
    rows: Option<PointEvaluation>,
    objective: Option<Vec<f64>>,
    constraints: Option<(Vec<f64>, Vec<f64>)>,
}
pub struct EquilibriumNlpView {
    system: CompiledSystem,
    chart: Vec<f64>,
    layout: Layout,
    indices: Vec<usize>,
    cache: Cache,
    pub work: Work,
    pub(crate) contract_phases: bool,
    started: Instant,
}
fn defect(message: &str) -> DriverDefect {
    DriverDefect {
        cause: Cause::Callback(message.into()),
        evidence: Box::default(),
    }
}
fn physical_bounds(c: &CompiledSystem) -> Vec<(f64, f64)> {
    let l = c.layout();
    let inf = f64::INFINITY;
    l.columns()[..l.optimizer_size()]
        .iter()
        .map(|col| match *col {
            Coordinate::LogRelativeAmount(i) => {
                // A nonparticipating species is fixed exactly by its material
                // balance. Duplicating that equality as an active upper bound
                // leaves no strictly interior feasible point for the barrier.
                let upper = if c
                    .inputs()
                    .reactions
                    .iter()
                    .all(|r| r.stoichiometry[i] == 0.)
                {
                    inf
                } else {
                    c.inventory_upper_bounds()[i].ln()
                };
                (f64::MIN_POSITIVE.ln(), upper)
            }
            Coordinate::LogMoleFraction { phase, species: i } => {
                let lower = if l.feasibility() {
                    f64::MIN_POSITIVE
                } else if c.reaction_relaxed_split() && c.inputs().species[i].charge != 0 {
                    policy::EQUILIBRIUM_BOX_FLOOR.value
                } else {
                    (policy::EQUILIBRIUM_BOX_INVENTORY_FRACTION.value
                        * c.inventory_upper_bounds()[i])
                        .clamp(
                            policy::EQUILIBRIUM_BOX_FLOOR.value,
                            policy::EQUILIBRIUM_COMPOSITION_BOX.value,
                        )
                };
                (
                    lower.ln(),
                    if c.phases()[phase].support.len() == 1 {
                        inf
                    } else {
                        0.
                    },
                )
            }
            Coordinate::Amount(_) | Coordinate::SolidAmount(_) => (0., inf),
            Coordinate::LogCageFraction(i, m, slot) => {
                let empty_only = slot == 0 && !l.columns().iter().any(|&v|
                    matches!(v, Coordinate::LogCageFraction(s, k, j) if s == i && k == m && j > 0));
                (f64::MIN_POSITIVE.ln(), if empty_only { inf } else { 0. })
            }
            Coordinate::LogPacking(_) if c.phases().len() > 1 || l.feasibility() => (
                policy::PACKING_FRACTION_BOX_FLOOR
                    .value
                    .max(l.policy().packing_floor)
                    .ln(),
                policy::PACKING_FRACTION_CEILING
                    .value
                    .min(l.policy().packing_ceiling)
                    .ln(),
            ),
            Coordinate::Temperature => c
                .inputs()
                .cage_onset()
                .map_or((f64::EPSILON, inf), |s| s.cage_temperature_bounds()),
            Coordinate::Pressure => (f64::EPSILON, inf),
            Coordinate::Lever(i) => {
                let [lo, hi] = c.path.as_ref().unwrap().levers[i].bounds;
                (lo, hi)
            }
            Coordinate::Titrant(i) => {
                let t = &c.topology().titrants[i];
                (t.lower, t.upper)
            }
            Coordinate::PressureOffset(_) => (-c.seed_pressure(), inf),
            Coordinate::Loading => {
                let a = c.inputs().loading.as_ref().unwrap();
                (a.lower, a.upper)
            }
            _ => (-inf, inf),
        })
        .collect()
}
impl EquilibriumNlpView {
    pub fn new(c: &CompiledSystem, start: &[f64], physical_amounts: bool) -> Result<Self> {
        let l = c.layout();
        let n = l.optimizer_size();
        let indices = l.constraint_rows().collect::<Vec<_>>();
        let m = indices.len();
        let layout = Layout {
            purpose: Purpose::Equilibrium,
            curvature: Curvature::Exact,
            x_bounds: vec![],
            g_bounds: vec![(0., 0.); m],
            jac: (0..m).flat_map(|i| (0..n).map(move |j| (i, j))).collect(),
            hess: (0..n).flat_map(|i| (0..=i).map(move |j| (i, j))).collect(),
            free_amounts: l.free_amounts().collect(),
        };
        let mut view = Self {
            system: c.clone(),
            chart: vec![1.; n],
            layout,
            indices,
            cache: Cache::default(),
            work: Work::default(),
            contract_phases: true,
            started: Instant::now(),
        };
        view.reset_chart(start, physical_amounts)?;
        Ok(view)
    }
    pub fn reset_chart(&mut self, start: &[f64], physical_amounts: bool) -> Result<()> {
        let c = &self.system;
        let n = self.chart.len();
        require(
            (start.len() == n || start.len() == c.layout().unknown_count())
                && start.iter().all(|v| v.is_finite()),
            "invalid equilibrium start",
        )?;
        let mut chart = vec![1.; n];
        if let Some(j) = c.layout().prescribed_pressure() {
            chart[j] = start[j];
        }
        if c.augmented() || c.path.is_some() {
            for (s, &col) in chart.iter_mut().zip(c.layout().columns()) {
                *s = c.chart_scale(col);
            }
        } else if !physical_amounts && !c.layout().feasibility() {
            for &j in &self.layout.free_amounts {
                chart[j] = start[j].max(policy::PHASE_DISAPPEARANCE_AMOUNT.value * c.feed_total());
            }
        }
        require(
            chart.iter().copied().all(positive),
            "invalid equilibrium chart",
        )?;
        self.layout.x_bounds = physical_bounds(c)
            .into_iter()
            .zip(&chart)
            .map(|((l, u), s)| (l / s, u / s))
            .collect();
        self.chart = chart;
        self.cache = Cache::default();
        Ok(())
    }
    pub(crate) fn restrict_packing(&mut self, phase: usize, lower: f64) -> Result<usize> {
        let i = self
            .system
            .layout()
            .column(Coordinate::LogPacking(phase))
            .ok_or_else(|| DeclaredError::InvalidInput("missing packing coordinate".into()))?;
        let bound = &mut self.layout.x_bounds[i];
        bound.0 = bound.0.max(lower / self.chart[i]);
        require(bound.0 <= bound.1, "condensed packing bound outside domain")?;
        Ok(i)
    }
    pub fn chart(&self) -> &[f64] {
        &self.chart
    }
    pub fn constraint_rows(&self) -> &[usize] {
        &self.indices
    }
    pub fn last_prepared(&self) -> Option<&PhasePoint> {
        self.cache.point.as_ref()
    }
    pub fn last_rows(&self) -> Option<&PointEvaluation> {
        self.cache.rows.as_ref()
    }
    pub fn physical_bounds(&self) -> Vec<(f64, f64)> {
        physical_bounds(&self.system)
    }
    pub fn options(&self) -> Options {
        let c = &self.system;
        let a = c.inputs();
        let l = &a.limits;
        let feasibility = c.layout().feasibility();
        let cap = l
            .attempt_iterations
            .unwrap_or(policy::EQUILIBRIUM_MAX_ITERATIONS.value as usize)
            .min(l.iterations.unwrap_or(usize::MAX));
        Options {
            tol: a.policy.tolerances.row
                * if feasibility {
                    1.
                } else {
                    policy::EQUILIBRIUM_INNER_TOLERANCE_FACTOR.value
                },
            max_iter: i32::try_from(cap).unwrap_or(i32::MAX),
            seconds: l
                .seconds
                .into_iter()
                .chain(l.attempt_seconds)
                .reduce(f64::min),
            objective_factor: 1. / c.feed_total(),
            feasibility,
            free_pressure: a.specification.pressure.is_free(),
            nonreacting_multiphase: a.reactions.is_empty() && c.phases().len() > 1,
            positive_liquid_restart: false,
            start_with_resto: false,
            bound_push: None,
        }
    }
    pub fn physical_point(&self, x: &[f64]) -> Result<Vec<f64>> {
        require(x.len() == self.chart.len(), "solver coordinate count")?;
        Ok(x.iter().zip(&self.chart).map(|(v, s)| v * s).collect())
    }
    fn transform_dual(&self, d: &Dual, persist: bool) -> Result<Dual> {
        let n = self.chart.len();
        require(
            d.lambda.len() == self.indices.len() && d.z_l.len() == n && d.z_u.len() == n,
            "equilibrium dual width",
        )?;
        let feed = self.system.feed_total();
        let scale = |v: f64, f: f64| if persist { v * f } else { v / f };
        let bounds = |z: &[f64]| {
            z.iter()
                .enumerate()
                .map(|(j, &v)| {
                    let unit = if self.layout.free_amounts.contains(&j) {
                        feed
                    } else {
                        1.
                    };
                    scale(v, unit / feed / self.chart[j])
                })
                .collect::<Vec<_>>()
        };
        let result = Dual {
            lambda: d.lambda.iter().map(|&v| scale(v, 1. / feed)).collect(),
            z_l: bounds(&d.z_l),
            z_u: bounds(&d.z_u),
        };
        require(
            result
                .lambda
                .iter()
                .chain(&result.z_l)
                .chain(&result.z_u)
                .all(|v| v.is_finite()),
            "nonfinite dual transform",
        )?;
        Ok(result)
    }
    pub fn persisted_dual(&self, d: &Dual) -> Result<Dual> {
        self.transform_dual(d, true)
    }
    pub fn start(&self, y: &[f64], warm: Option<&Dual>) -> Result<Start> {
        require(
            y.len() == self.chart.len() || y.len() == self.system.layout().unknown_count(),
            "start width",
        )?;
        let x = y.iter().zip(&self.chart).map(|(v, s)| v / s).collect();
        Ok(Start {
            x,
            warm: warm.map(|d| self.transform_dual(d, false)).transpose()?,
        })
    }
    fn callback<T>(
        &mut self,
        op: Operation,
        x: &[f64],
        compute: impl FnOnce(&mut Self) -> Result<T>,
    ) -> Trial<T> {
        self.work.evaluations[op as usize] += 1;
        if x.len() != self.chart.len() {
            return Err(defect("solver coordinate count"));
        }
        if self.cache.x != x {
            self.cache = Cache {
                x: x.to_vec(),
                ..Cache::default()
            };
        }
        match compute(self) {
            Ok(v) => Ok(TrialOutcome::Accept(v)),
            Err(DeclaredError::DriverDefect(e)) => Err(e),
            Err(e) => {
                let reason = format!("{e:?}");
                self.work.rejected.push(Rejection {
                    operation: op,
                    x: x.to_vec(),
                    iter: self.work.last_mode.map(|_| self.work.iterations as i32),
                    mode: self.work.last_mode,
                    reason: reason.clone(),
                });
                Ok(TrialOutcome::RejectBacktrack(reason))
            }
        }
    }
    fn prepare(&mut self, second: bool) -> Result<()> {
        if let Some(at) = &mut self.cache.point {
            if second {
                at.complete_hessian(&self.system)?;
            }
        } else {
            let y = self.physical_point(&self.cache.x)?;
            self.work.prepared_points += 1;
            self.cache.point = Some(prepare_point(
                &self.system,
                &y,
                PrepareOptions {
                    gradient_only: !second
                        && !matches!(
                            self.system.condition(),
                            Some(Condition::Critical { .. } | Condition::Spinodal { .. })
                        ),
                    ..Default::default()
                },
            )?);
        }
        Ok(())
    }
    fn evaluated(&mut self) -> Result<&PointEvaluation> {
        self.prepare(false)?;
        if self.cache.rows.is_none() {
            self.cache.rows = Some(evaluate_at(
                &self.system,
                self.cache.point.as_ref().unwrap(),
            )?);
        }
        Ok(self.cache.rows.as_ref().unwrap())
    }
}
impl NlpProblem for EquilibriumNlpView {
    fn layout(&self) -> Layout {
        self.layout.clone()
    }
    fn f(&mut self, x: &[f64]) -> Trial<f64> {
        self.callback(Operation::F, x, |v| {
            if v.system.layout().feasibility() {
                Ok(0.)
            } else {
                Ok(v.evaluated()?.objective)
            }
        })
    }
    fn grad_f(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
        if out.len() != self.chart.len() {
            return Err(defect("objective gradient width"));
        }
        self.callback(Operation::GradF, x, |v| {
            if v.system.layout().feasibility() {
                out.fill(0.);
                return Ok(());
            }
            v.prepare(!crate::rows::gibbs_blocks(&v.system))?;
            let grad = objective_gradient_at(&v.system, v.cache.point.as_ref().unwrap())?;
            for ((a, g), s) in out.iter_mut().zip(grad).zip(&v.chart) {
                *a = g * s;
            }
            Ok(())
        })
    }
    fn g(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
        if out.len() != self.indices.len() {
            return Err(defect("constraint count"));
        }
        // Keep the established public trace name across solver backends.
        self.callback(Operation::G, x, |v| {
            epcsaft_props::workspace::with_callback_span("ipopt_eval_g", || {
                v.evaluated()?;
                let rows = &v.cache.rows.as_ref().unwrap().values;
                for (a, &i) in out.iter_mut().zip(&v.indices) {
                    *a = rows[i];
                }
                epcsaft_props::workspace::trace_diagnostic("row_values", rows);
                Ok(())
            })
        })
    }
    fn jac_g(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
        if out.len() != self.layout.jac.len() {
            return Err(defect("Jacobian size"));
        }
        self.callback(Operation::JacG, x, |v| {
            v.prepare(true)?;
            let jac = jacobian_at(&v.system, v.cache.point.as_ref().unwrap(), true)?;
            for ((a, g), s) in out.iter_mut().zip(jac).zip(v.chart.iter().cycle()) {
                *a = g * s;
            }
            Ok(())
        })
    }
    fn h(&mut self, x: &[f64], obj_factor: f64, lambda: &[f64], out: &mut [f64]) -> Trial {
        if out.len() != self.layout.hess.len()
            || lambda.len() != self.indices.len()
            || !obj_factor.is_finite()
            || !lambda.iter().all(|v| v.is_finite())
        {
            return Err(defect("Hessian size or weights"));
        }
        self.callback(Operation::H, x, |v| {
            v.prepare(true)?;
            let at = v.cache.point.as_ref().unwrap();
            if v.cache.objective.is_none() {
                v.cache.objective = Some(objective_hessian_at(&v.system, at)?);
            }
            if v.cache
                .constraints
                .as_ref()
                .is_none_or(|(w, _)| w != lambda)
            {
                v.cache.constraints = Some((
                    lambda.to_vec(),
                    constraint_curvature(&v.system, at, lambda, v.contract_phases)?,
                ));
            }
            let f = v.cache.objective.as_ref().unwrap();
            let g = &v.cache.constraints.as_ref().unwrap().1;
            for (a, &(i, j)) in out.iter_mut().zip(&v.layout.hess) {
                let k = i * x.len() + j;
                *a = v.chart[i] * (obj_factor * f[k] + g[k]) * v.chart[j];
            }
            Ok(())
        })
    }
    fn check_work(&mut self) -> std::result::Result<Option<Stop>, DriverDefect> {
        let l = &self.system.inputs().limits;
        if l.seconds
            .into_iter()
            .chain(l.attempt_seconds)
            .any(|cap| self.started.elapsed().as_secs_f64() >= cap)
        {
            self.work.stop.get_or_insert(Stop::WorkLimit);
        }
        Ok(self.work.stop)
    }
    fn observe(
        &mut self,
        it: IterationObservation<'_>,
    ) -> std::result::Result<Option<Stop>, DriverDefect> {
        self.work.iterations =
            usize::try_from(it.iter).map_err(|_| defect("negative iteration"))?;
        self.work.last_mode = Some(it.mode);
        let l = &self.system.inputs().limits;
        if l.iterations
            .into_iter()
            .chain(l.attempt_iterations)
            .any(|cap| self.work.iterations >= cap)
        {
            self.work.stop.get_or_insert(Stop::WorkLimit);
        }
        self.check_work()
    }
}
