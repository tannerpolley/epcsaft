use super::*;
use epcsaft_core::convergence::Convergence;
use epcsaft_props::density::{DensityBranch, DensityError, DensityRequest};
use nlp::{NlpProblem, Trial};
use std::{cell::RefCell, rc::Rc};

pub(super) fn branch(kind: PhaseKind) -> DensityBranch {
    match kind {
        PhaseKind::Vapor => DensityBranch::Vapor,
        PhaseKind::Liquid => DensityBranch::Liquid,
    }
}
/// Lift declared guesses to the physical chart. Unspecified densities come
/// from the property owner's branch search at the seed T and P.
pub fn cold_start(c: &CompiledSystem) -> Result<Vec<f64>> {
    seed_from(c, None, &mut None)
}
// For a reactive liquid/vapor split the feed alone puts every product
// on the logarithmic lower bound. As in phase_start, use fugacity ratios
// for the feed components and an interior seed for other participants.
fn reactive_split_seed(
    c: &CompiledSystem,
    first: &mut Option<Convergence>,
) -> Result<Option<Vec<f64>>> {
    let [a, b] = c.phases() else { return Ok(None) };
    if a.kind == b.kind
        || a.amount != AmountKind::Free
        || b.amount != AmountKind::Free
        || !a.composition_guess.is_empty()
        || !b.composition_guess.is_empty()
        || c.inputs().reactions.is_empty()
        || c.inputs().specification.pressure.is_free()
        || c.inputs().specification.temperature.is_free()
    {
        return Ok(None);
    }
    // The speciated-parent split below starts from the original feed,
    // as in phase_start. Do not pre-partition it by feed fugacity ratios.
    let (liquid, vapor) = if a.kind == PhaseKind::Liquid {
        (a, b)
    } else {
        (b, a)
    };
    if !c.layout().feasibility() && vapor.support.iter().all(|i| liquid.support.contains(i)) {
        return Ok(None);
    }
    let Some(m) = c.model().helmholtz() else {
        return Ok(None);
    };
    let state = |branch| {
        m.state_at_pressure(
            c.seed_temperature(),
            c.seed_pressure(),
            c.feed_composition(),
            branch,
            None,
            false,
            false,
            Default::default(),
        )
        .map_err(refusal)
    };
    let l = state(DensityBranch::Liquid)?;
    let v = state(DensityBranch::Vapor)?;
    *first = l
        .first_numerical_failure
        .clone()
        .or_else(|| v.first_numerical_failure.clone());
    let phi = |s: &epcsaft_props::State, i: usize| {
        s.log_fugacity_coefficient
            .as_ref()
            .and_then(|a| a[i])
            .ok_or_else(|| refusal("missing feed fugacity"))
    };
    let mut k = vec![1.; c.n_feed().len()];
    for (i, &z) in c.feed_composition().iter().enumerate() {
        if z > 0. {
            let gas = if v.stable_root_count.unwrap_or_default() > 1 {
                phi(&v, i)?
            } else {
                0.
            };
            k[i] = (phi(&l, i)? - gas).exp();
        }
    }
    Ok(Some(k))
}
fn retain_density_failure(first: &mut Option<Convergence>, e: &DensityError) {
    if first.is_none() {
        *first = match e {
            DensityError::Structure(s) => s.first_numerical_failure.clone(),
            DensityError::DensityUnavailable(epcsaft_core::Failure::Convergence(record)) => {
                Some(*record.clone())
            }
            _ => None,
        };
    }
}

// One bubble-pressure correction after solving the present liquid.
// A single dense vapor root must first be moved onto the vapor side.
fn bubble_seed(
    c: &CompiledSystem,
    x: &mut [Vec<f64>],
    v: usize,
    first: &mut Option<Convergence>,
    limits: Option<&DriverLimits>,
) -> Result<f64> {
    use epcsaft_props::density::DensitySide;
    let Some(m) = c.model().helmholtz() else {
        return Ok(c.seed_pressure());
    };
    let mut pressure = c.seed_pressure();
    let mut state = |p, phase: usize| {
        if limits.is_some_and(DriverLimits::expired) {
            return Err(DeclaredError::Budget(None));
        }
        let s = m
            .state_at_pressure(
                c.seed_temperature(),
                p,
                &x[phase],
                branch(c.phases()[phase].kind),
                None,
                false,
                false,
                Default::default(),
            )
            .inspect_err(|e| retain_density_failure(first, e))
            .map_err(refusal)?;
        if first.is_none() {
            *first = s.first_numerical_failure.clone();
        }
        Ok(s)
    };
    let mut reduced = false;
    let trial = (|| -> Result<_> {
        let mut gas = state(pressure, v)?;
        if gas.stable_root_count == Some(1) && gas.density_side() == DensitySide::Liquid {
            reduced = true;
            for _ in 0..policy::EQUILIBRIUM_START_PRESSURE_PASSES.value as usize {
                if gas.density_side() != DensitySide::Liquid {
                    break;
                }
                pressure *= 0.5;
                gas = state(pressure, v)?;
            }
            if gas.density_side() != DensitySide::Vapor {
                return Err(refusal(
                    "dense vapor start: no vapor side at reduced pressure",
                ));
            }
        }
        let liquid = state(pressure, 1 - v)?;
        let mut next = vec![0.; x[v].len()];
        let mut sum = 0.;
        for &i in &c.phases()[v].support {
            let phi = |s: &epcsaft_props::State| {
                s.log_fugacity_coefficient
                    .as_ref()
                    .and_then(|f| f[i])
                    .ok_or_else(|| refusal("missing bubble fugacity"))
            };
            next[i] = x[1 - v][i] * (phi(&liquid)? - phi(&gas)?).exp();
            sum += next[i];
        }
        Ok((next, sum))
    })();
    match trial {
        Ok((mut next, sum)) if positive(pressure * sum) => {
            let support = &c.phases()[v].support;
            for &i in support {
                next[i] = if next[i] > 0. {
                    next[i] / sum
                } else {
                    1. / support.len() as f64
                };
            }
            let total = support.iter().map(|&i| next[i]).sum::<f64>();
            for &i in support {
                next[i] /= total;
            }
            x[v] = next;
            Ok(pressure * sum)
        }
        Err(e) if reduced || matches!(e, DeclaredError::Budget(_)) => Err(e),
        _ => Ok(c.seed_pressure()),
    }
}

pub(super) fn seed_from(
    c: &CompiledSystem,
    present: Option<&PhasePoint>,
    first: &mut Option<Convergence>,
) -> Result<Vec<f64>> {
    seed_with_limits(c, present, first, None)
}
pub(super) fn seed_with_limits(
    c: &CompiledSystem,
    present: Option<&PhasePoint>,
    first: &mut Option<Convergence>,
    limits: Option<&DriverLimits>,
) -> Result<Vec<f64>> {
    let mut y = c.generic_point()?;
    if c.inputs().model.is_ideal_solution() {
        return Ok(y);
    }
    let free = c.layout().free_amounts().count();
    let pinned = c
        .phases()
        .iter()
        .map(|p| match p.amount {
            AmountKind::Saturated => unreachable!("validated fluid"),
            AmountKind::Free => 0.,
            AmountKind::Pinned(x) => x,
        })
        .sum::<f64>();
    let ratios = if c.topology().compartments.is_empty() {
        reactive_split_seed(c, first)?
    } else {
        None
    };
    let declared_pair = present.is_none()
        && !c.inputs().reactions.is_empty()
        && (!c.layout().feasibility() || !c.inputs().specification.targets.is_empty())
        && matches!(c.phases(), [a, b] if a.kind != b.kind)
        && c.phases()
            .iter()
            .all(|p| p.amount == AmountKind::Free && !p.composition_guess.is_empty());
    let mut compositions = Vec::new();
    let mut source_index = 0;
    for (p, (spec, b)) in c.phases().iter().zip(c.layout().phases()).enumerate() {
        let incipient = spec.amount == AmountKind::Pinned(0.);
        let source =
            present.and_then(|state| state.phases.get(if incipient { 0 } else { source_index }));
        source_index += usize::from(!incipient);
        let mut x = vec![0.; c.inputs().species.len()];
        let split = ratios.as_ref().map(|ratios| {
            let mut w = c
                .feed_composition()
                .iter()
                .zip(ratios)
                .map(|(z, k)| {
                    if spec.kind == PhaseKind::Liquid {
                        z / k
                    } else {
                        z * k
                    }
                })
                .collect::<Vec<_>>();
            let total = w.iter().sum::<f64>();
            for v in &mut w {
                *v /= total;
            }
            w
        });
        for (k, &i) in spec.support.iter().enumerate() {
            let guess = if p == 0 && c.inputs().prescribed_liquid_composition.is_some() {
                c.inputs().prescribed_liquid_composition.as_ref().unwrap()[i]
            } else if let Some(f) = source
                && (!incipient || spec.composition_guess.is_empty())
            {
                f.composition[i]
            } else if let Some(w) = &split {
                if w[i] > 0. {
                    w[i]
                } else {
                    1. / spec.support.len() as f64
                }
            } else if !spec.composition_guess.is_empty() {
                spec.composition_guess[k]
            } else {
                c.feed_composition().get(i).copied().unwrap_or_default()
            };
            // The first ideal-speciation sweep starts from the same
            // floored fractions for density and chemical potentials.
            x[i] = if c.phases().len() == 1
                && !c.inputs().reactions.is_empty()
                && b.amount.is_some()
            {
                guess.max(policy::EQUILIBRIUM_COMPOSITION_BOX.value)
            } else if guess > 0. {
                guess
            } else {
                policy::EQUILIBRIUM_COMPOSITION_BOX.value
            };
        }
        // The declared reactive pair starts each phase at the feed amount.
        // Lift traces into the interior without exceeding trace inventories.
        let trace = policy::EQUILIBRIUM_TRACE_MOIETY_FRACTION.value;
        if declared_pair {
            for &i in &spec.support {
                x[i] = x[i].max(trace);
            }
        }
        let sum = x.iter().sum::<f64>();
        let mut clipped = 0.;
        let mut recipients = 0.;
        for &i in &spec.support {
            x[i] /= sum;
            if !declared_pair {
                continue;
            }
            let cap = c.inventory_upper_bounds()[i];
            if cap > 0. && cap < trace {
                clipped += x[i] - x[i].min(cap);
                x[i] = x[i].min(cap);
            } else {
                recipients += x[i];
            }
        }
        for (j, &i) in b.composition.clone().zip(&spec.support) {
            if clipped > 0. && recipients > 0. && c.inventory_upper_bounds()[i] >= trace {
                x[i] *= 1. + clipped / recipients;
            }
            y[j] = x[i].ln()
        }
        if let Some(j) = b.amount {
            y[j] = if declared_pair || split.is_some() || supplied_liquid_split(c) {
                c.feed_total()
            } else {
                c.feed_total() * (1. - pinned) / free as f64
            }
        }
        compositions.push(x);
    }
    if let Some(beta) = declared_liquid_fraction(c, present, &compositions) {
        let feed = c.feed_total();
        let b0 = c.layout().phases()[0].amount.unwrap();
        let b1 = c.layout().phases()[1].amount.unwrap();
        y[b0] = feed * (1.0 - beta);
        y[b1] = feed * beta;
    }
    let mut pressure = c.seed_pressure();
    if present.is_some()
        && let [a, b] = c.phases()
        && a.kind != b.kind
        && c.inputs().specification.pressure.is_free()
        && !c.inputs().specification.temperature.is_free()
        && let Some(j) = c.layout().column(Coordinate::Pressure)
    {
        let v = usize::from(b.kind == PhaseKind::Vapor);
        if c.phases()[v].amount == AmountKind::Pinned(0.) {
            pressure = bubble_seed(c, &mut compositions, v, first, limits)?;
            y[j] = pressure;
            for (i, &k) in c.layout().phases()[v]
                .composition
                .clone()
                .zip(&c.phases()[v].support)
            {
                y[i] = compositions[v][k].ln();
            }
        }
    }
    for (p, ((spec, b), x)) in c
        .phases()
        .iter()
        .zip(c.layout().phases())
        .zip(compositions)
        .enumerate()
    {
        if let Some(j) = b.volume
            && let Some(m) = c.model().helmholtz()
            && !m.parameters().fixed.ideal_gas
        {
            let eta = if let Some(guess) = spec.packing_guess {
                guess
            } else {
                let root = m
                    .density_root(
                        c.seed_temperature(),
                        if c.augmented() {
                            c.phase_seed_pressure(p)
                        } else {
                            pressure
                        },
                        &x,
                        DensityRequest {
                            branch: branch(spec.kind),
                            ..Default::default()
                        },
                    )
                    .inspect_err(|e| retain_density_failure(first, e))
                    .map_err(|e| {
                        let stage = if present.is_none()
                            && spec.composition_guess.is_empty()
                            && (p != 0 || c.inputs().prescribed_liquid_composition.is_none())
                            && ratios.is_none()
                        {
                            "parent feed"
                        } else {
                            "initial seed"
                        };
                        crate::boundary::seed_density_refusal(stage, spec, e)
                    })?;
                if first.is_none() {
                    *first = root.first_numerical_failure;
                }
                root.molar_density
                    * m.packing_fraction_coefficient(c.seed_temperature(), &x)
                        .map_err(refusal)?
            };
            y[j] = eta.ln();
        }
    }
    if present.is_none() && c.topology().compartments.is_empty() {
        crate::boundary::reacting_split(c, &mut y, first)?;
    }
    Ok(y)
}
fn eligible_declared_liquid_pair(c: &CompiledSystem, present: Option<&PhasePoint>) -> bool {
    let [first, second] = c.phases() else {
        return false;
    };
    let a = c.inputs();
    present.is_none()
        && c.problem().is_some()
        && c.path.is_none()
        && c.condition().is_none()
        && !c.layout().feasibility()
        && !c.augmented()
        && c.phases().iter().all(|p| {
            p.kind == PhaseKind::Liquid
                && p.amount == AmountKind::Free
                && !p.composition_guess.is_empty()
        })
        && a.reactions.is_empty()
        && a.species.iter().all(|s| s.charge == 0)
        && !a.specification.temperature.is_free()
        && !a.specification.pressure.is_free()
        && a.specification.targets.is_empty()
        && c.solids().is_empty()
        && a.loading.is_none()
        && a.source_reference.is_none()
        && a.prescribed_liquid_composition.is_none()
        && c.feed_composition()
            .iter()
            .enumerate()
            .all(|(i, &z)| (z > 0.) == (first.support.contains(&i) || second.support.contains(&i)))
}

// Maximize the feed-weighted log likelihood along the declared tie segment.
// The ratio-free derivative also covers species absent from one phase.
fn declared_liquid_fraction(
    c: &CompiledSystem,
    present: Option<&PhasePoint>,
    compositions: &[Vec<f64>],
) -> Option<f64> {
    if !eligible_declared_liquid_pair(c, present) {
        return None;
    }
    let z = c.feed_composition();
    let (x1, x2) = (&compositions[0], &compositions[1]);
    // Every positive-feed species must have positive seed weight in at least one phase.
    if z.iter()
        .enumerate()
        .any(|(i, &zi)| zi > 0.0 && !(x1[i] > 0.0 || x2[i] > 0.0))
    {
        return None;
    }
    let g = (z.len() + 4) as f64 * f64::EPSILON; // summation roundoff guard
    let eval = |b: f64| -> Option<(f64, f64)> {
        let mut f = 0.0;
        let mut u = 0.0;
        for (i, &zi) in z.iter().enumerate() {
            if zi <= 0.0 {
                continue;
            }
            let m = (1.0 - b) * x1[i] + b * x2[i];
            if m == 0.0 {
                // Only reachable at b == 0 (x1[i] == 0, x2[i] > 0 => +inf)
                // or b == 1 (x2[i] == 0, x1[i] > 0 => -inf), or underflow.
                return if b == 0.0 {
                    Some((f64::INFINITY, 0.0))
                } else if b == 1.0 {
                    Some((f64::NEG_INFINITY, 0.0))
                } else {
                    None
                };
            }
            f += zi * (x2[i] - x1[i]) / m;
            u += zi * (x1[i] + x2[i]) / m;
        }
        Some((f, u))
    };
    let (f0, u0) = eval(0.0)?;
    let (f1, u1) = eval(1.0)?;
    // Strictly interior sign change above summation roundoff; also rejects NaN and non-pole overflow.
    if !(f0 > g * u0 && f1 < -g * u1) {
        return None;
    }
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    for _ in 0..f64::MANTISSA_DIGITS {
        let mid = 0.5 * (lo + hi);
        let (f, _) = eval(mid)?;
        if !f.is_finite() {
            return None;
        }
        if f == 0.0 {
            lo = mid;
            hi = mid;
            break;
        } else if f > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let beta = 0.5 * (lo + hi);
    let cutoff = c.inputs().policy.phase_disappearance_amount;
    (beta.min(1.0 - beta) > cutoff).then_some(beta)
}

pub(super) fn supplied_liquid_split(c: &CompiledSystem) -> bool {
    let a = c.inputs();
    let [first, second] = c.phases() else {
        return false;
    };
    c.problem().is_some()
        && !c.layout().feasibility()
        && c.layout().unknown_count() == c.layout().rows().len()
        && a.species.iter().any(|s| s.charge != 0)
        && a.reactions.is_empty()
        && !a.specification.temperature.is_free()
        && !a.specification.pressure.is_free()
        && a.specification.targets.is_empty()
        && a.source_reference.is_none()
        && a.prescribed_liquid_composition.is_none()
        && a.loading.is_none()
        && c.solids().is_empty()
        && first.support == second.support
        && c.phases().iter().all(|p| {
            p.kind == PhaseKind::Liquid
                && p.amount == AmountKind::Free
                && !p.composition_guess.is_empty()
        })
        && c.n_feed()
            .iter()
            .enumerate()
            .all(|(i, x)| (*x > 0.) == first.support.contains(&i))
}
pub fn newton_eligible(c: &CompiledSystem) -> bool {
    eligible(c, false)
}
pub(super) fn eligible(c: &CompiledSystem, discovery: bool) -> bool {
    let (a, b) = match c.phases() {
        [a, b] => (a, b),
        [a] if discovery && !c.layout().feasibility() => (a, a),
        _ => return false,
    };
    let s = &c.inputs().specification;
    if c.path.is_some()
        || c.condition().is_some()
        || c.model().helmholtz().is_none()
        || !c.inputs().reactions.is_empty()
        || !c.solids().is_empty()
        || !s.targets.is_empty()
        || c.inputs().species.iter().any(|s| s.charge != 0)
        || c.layout().unknown_count() != c.layout().rows().len()
    {
        return false;
    }
    use AmountKind::*;
    if c.layout().feasibility() {
        return a.kind != b.kind
            && s.temperature.is_free() != s.pressure.is_free()
            && matches!(
                (a.amount, b.amount),
                (Free, Pinned(0.)) | (Pinned(0.), Free)
            );
    }
    !s.temperature.is_free()
        && !s.pressure.is_free()
        && c.inputs().source_reference.is_none()
        && a.amount == Free
        && b.amount == Free
        && a.support == b.support
        && (c.phases().len() == 1
            || (a.support.len() >= 2 && (a.kind != PhaseKind::Vapor || b.kind != PhaseKind::Vapor)))
        && c.n_feed()
            .iter()
            .enumerate()
            .all(|(i, x)| (*x > 0.) == a.support.contains(&i))
}
pub(super) fn multipliers(c: &CompiledSystem, point: &mut Vec<f64>) -> Result<()> {
    let l = c.layout();
    let n = l.primal_size();
    if point.len() != n || l.unknown_count() == n {
        return Ok(());
    }
    point.resize(l.unknown_count(), 0.);
    let at = rows::prepare_point(c, point, Default::default())?;
    let values = rows::evaluate_at(c, &at)?.values;
    let mut rhs = vec![];
    let mut a = vec![];
    for (r, row) in l.rows().iter().enumerate() {
        if row.kind != RowKind::Chemical {
            continue;
        }
        let p = row.phase;
        let i = row.index;
        let f = &at.phases[p];
        let w = f.amount * f.composition[i] / at.feed_total;
        rhs.push(w * values[r]);
        for j in n..point.len() {
            let coefficient = if j < n + c.rank() {
                c.b()[(j - n, i)]
            } else if l.phases()[p].charge_dual == Some(j) {
                c.inputs().species[i].charge as f64
            } else {
                0.
            };
            a.push(w * coefficient)
        }
    }
    let a = Matrix::new(rhs.len(), point.len() - n, a).map_err(refusal)?;
    let fit = PivotedQr::factor(&a, lu_controls(&a))
        .and_then(|qr| qr.minimum_norm(&rhs))
        .map_err(refusal)?;
    point[n..].copy_from_slice(&fit);
    Ok(())
}

// Limit the actual callbacks, including line searches and restoration. The
// backend checks work before every evaluation, even between observations.
struct BoundedView {
    view: EquilibriumNlpView,
    first: Option<Convergence>,
    cap: Work,
    deadline: Option<Instant>,
}
impl NlpProblem for BoundedView {
    fn layout(&self) -> nlp::Layout {
        self.view.layout()
    }
    fn f(&mut self, x: &[f64]) -> Trial<f64> {
        self.view.f(x)
    }
    fn grad_f(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
        self.view.grad_f(x, out)
    }
    fn g(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
        self.view.g(x, out)
    }
    fn jac_g(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
        self.view.jac_g(x, out)
    }
    fn h(&mut self, x: &[f64], factor: f64, lambda: &[f64], out: &mut [f64]) -> Trial {
        self.view.h(x, factor, lambda, out)
    }
    fn check_work(&mut self) -> std::result::Result<Option<Stop>, nlp::DriverDefect> {
        if self.first.is_none()
            && let Some(at) = self.view.last_prepared()
        {
            self.first = at
                .phases
                .iter()
                .find_map(|p| p.derivative.first_numerical_failure.clone());
        }
        let w = &self.view.work;
        if w.evaluations[0] >= self.cap.evaluations
            || w.evaluations[4] >= self.cap.hessian_calls
            || self.deadline.is_some_and(|d| Instant::now() >= d)
        {
            return Ok(Some(Stop::WorkLimit));
        }
        self.view.check_work()
    }
    fn observe(
        &mut self,
        it: nlp::IterationObservation<'_>,
    ) -> std::result::Result<Option<Stop>, nlp::DriverDefect> {
        self.view.observe(it)
    }
}
pub(super) fn correct(status: Status) -> bool {
    use Status::*;
    matches!(
        status,
        SolveSucceeded
            | SolvedToAcceptableLevel
            | SearchDirectionBecomesTooSmall
            | FeasiblePointFound
            | RestorationFailed
            | MaximumIterationsExceeded
            | MaximumCpuTimeExceeded
            | MaximumWallTimeExceeded
    )
}

// Pounce 0.20's cold bound push and relative distance from a bound.
const COLD_PUSH: f64 = 1e-2;

fn seed_push(c: &CompiledSystem, seed: &[f64], tol: f64, default: f64) -> Option<f64> {
    let eligible = c
        .path
        .as_ref()
        .is_some_and(|p| p.composition_floor.is_some())
        || matches!(
            c.condition(),
            Some(crate::layout::Condition::Critical { .. })
        );
    if !eligible {
        return None;
    }
    let smallest = c
        .layout()
        .columns()
        .iter()
        .zip(seed)
        .filter(|(col, _)| matches!(col, Coordinate::LogMoleFraction { .. }))
        .map(|(_, y)| y.exp())
        .fold(f64::INFINITY, f64::min);
    Some(default.min(tol.max(COLD_PUSH * smallest)))
}

pub(super) fn run(
    c: &CompiledSystem,
    seed: &[f64],
    start: &StartPoint,
    kind: AttemptKind,
    backend: &mut dyn NlpBackend,
    limits: &mut DriverLimits,
) -> Result<EquilibriumResult> {
    let before = limits.consumed;
    // A feasibility chart needs the S6 face before Pounce evaluates its
    // first constraint. Preserve the face of a closed or warm seed.
    let mut seeded;
    let c = if c.path.is_none() && c.layout().feasibility() && !c.solids().is_empty() {
        seeded = c.clone();
        seeded.seed_solid_face(seed);
        &seeded
    } else {
        c
    };
    let remaining = limits.remaining.iterations;
    let deadline = limits.deadline;
    if let Some(local) = c
        .inputs()
        .limits
        .attempt_seconds
        .and_then(|t| Duration::try_from_secs_f64(t).ok())
        .and_then(|t| Instant::now().checked_add(t))
    {
        limits.deadline = Some(deadline.map_or(local, |end| end.min(local)));
    }
    limits.charge(Work {
        attempts: 1,
        ..Default::default()
    });
    let mut result = EquilibriumResult::empty(c);
    result.raw_point = seed.to_vec();
    let outcome = (|| {
        let mut view = EquilibriumNlpView::new(c, seed, kind == AttemptKind::PhysicalAmounts)?;
        // Coordinate correctors follow a supplied branch. Preserve the labelled
        // summation used by the continuation and saturation searches.
        view.contract_phases = start.origin != SolveOrigin::Coordinate;
        let mut bounds = view.physical_bounds();
        for &(phase, lower) in &start.log_packing_lower_bounds {
            let col = view.restrict_packing(phase, lower)?;
            bounds[col].0 = bounds[col].0.max(lower);
        }
        let newton = kind == AttemptKind::Newton;
        let mut can_correct = true;
        if !newton {
            let warm = start.warm.as_ref().filter(|_| kind == AttemptKind::Warm);
            let initial = view.start(seed, warm)?;
            let mut options = view.options();
            options.positive_liquid_restart =
                start.positive_liquid_restart && kind != AttemptKind::PhysicalAmounts;
            if let Some(cap) = limits.attempt_iterations {
                let requested = c
                    .inputs()
                    .limits
                    .attempt_iterations
                    .map_or(cap, |n| n.min(cap));
                options.max_iter = i32::try_from(requested).unwrap_or(i32::MAX);
            }
            options.max_iter = options
                .max_iter
                .min(i32::try_from(limits.remaining.iterations).unwrap_or(i32::MAX));
            if kind == AttemptKind::LiquidSplit {
                options.max_iter = options.max_iter.min(3);
            }
            if let Some(deadline) = limits.deadline {
                let seconds = deadline
                    .saturating_duration_since(Instant::now())
                    .as_secs_f64();
                if seconds <= 0. {
                    return Err(DeclaredError::Budget(None));
                }
                options.seconds = Some(options.seconds.map_or(seconds, |s| s.min(seconds)));
            }
            let default = if warm.is_some() {
                policy::EQUILIBRIUM_WARM_PUSH.value
            } else {
                COLD_PUSH
            };
            options.bound_push = seed_push(c, seed, options.tol, default);
            result.solver_settings = Some(SolverSettings {
                options: options.clone(),
                bound_push: options.bound_push.unwrap_or(default),
                warm_mu: warm.map(|_| policy::EQUILIBRIUM_WARM_MU.value),
            });
            let cell = Rc::new(RefCell::new(BoundedView {
                view,
                first: None,
                cap: limits.remaining,
                deadline: limits.deadline,
            }));
            let solved = backend.solve(cell.clone(), &initial, &options);
            let ev = match &solved {
                Ok(out) => &out.evidence,
                Err(e) => &e.evidence,
            };
            let current = cell.borrow();
            result.first_numerical_failure = current.first.clone();
            let v = &current.view;
            limits.charge(Work {
                iterations: v
                    .work
                    .iterations
                    .max(ev.iterations.last().map_or(0, |i| i.iter.max(0) as usize)),
                evaluations: ev.evals[0].max(v.work.evaluations[0]),
                hessian_calls: ev.evals[4].max(v.work.evaluations[4]),
                attempts: 0,
            });
            let out = solved.map_err(|e| {
                DeclaredError::DriverDefect(limits.first_defect.get_or_insert(e).clone())
            })?;
            // An iteration cap can stop the callback before the solver
            // reports MaximumIterationsExceeded. The endpoint may still
            // pass the same physical corrector and admission checks.
            let iteration_cap = out.stop == Some(Stop::WorkLimit)
                && out.status == Status::UserRequestedStop
                && v.work.iterations
                    == result.solver_settings.as_ref().unwrap().options.max_iter as usize;
            // An initial S10 feasibility chart can hold solids absent. A
            // positive affinity can require another S6 face even if the
            // absent-face targets cannot be reached within the dose box.
            let provisional_face = c.layout().feasibility()
                && !c.solids().is_empty()
                && out.status == Status::InfeasibleProblemDetected;
            can_correct =
                ((correct(out.status) || provisional_face) && out.stop.is_none()) || iteration_cap;
            if let (Some(at), Some(rows)) = (v.last_prepared(), v.last_rows()) {
                result.raw_residuals = rows.values.clone();
                result.numerical_residuals = rows::numerical_rows(c, at, &rows.values, 1);
                result.classified_residuals = rows::classified_residuals(c, at, &rows.values);
                result.residual_norm = norm(&result.classified_residuals);
                result.floor = rows.floor;
                result.objective = rows.objective;
            }
            result.optimizer_outcome = Some(out);
            if let Some(end) = &result.optimizer_outcome.as_ref().unwrap().evidence.endpoint {
                if end.x.len() != c.layout().optimizer_size()
                    || end.dual.z_l.len() != end.x.len()
                    || end.dual.z_u.len() != end.x.len()
                    || end.dual.lambda.len() != v.constraint_rows().len()
                {
                    let defect = nlp::DriverDefect {
                        cause: nlp::Cause::Callback("equilibrium endpoint dimensions".into()),
                        evidence: Box::new(
                            result.optimizer_outcome.as_ref().unwrap().evidence.clone(),
                        ),
                    };
                    return Err(DeclaredError::DriverDefect(
                        limits.first_defect.get_or_insert(defect).clone(),
                    ));
                }
                result.raw_point = v.physical_point(&end.x)?;
                result.dual = Some(v.persisted_dual(&end.dual)?);
            } else {
                can_correct = false;
                if let Some(last) = v.last_prepared() {
                    result.raw_point = last.point.clone()
                }
            }
        }
        if limits.expired()
            || limits.remaining.evaluations == 0
            || limits.remaining.hessian_calls == 0
        {
            return Err(DeclaredError::Budget(
                result.optimizer_outcome.clone().map(Box::new),
            ));
        }
        let mut full = result.raw_point.clone();
        if !c.layout().feasibility() {
            full.truncate(c.layout().primal_size());
            multipliers(c, &mut full)?;
        }
        let event = check_topology(c, &full)?;
        result.topology_event = event;
        if c.augmented()
            && let TopologyEvent::PhaseDisappearance(i) = event
        {
            let at = rows::prepare_point(c, &full, Default::default())?;
            let f = &at.phases[i];
            result.vanished_phase = Some((i, f.amount, f.composition.clone()));
            result.state = Some(at);
            return Err(refusal(event));
        }
        if newton && event != TopologyEvent::None {
            return Err(refusal(event));
        }
        let spec = &c.inputs().specification;
        let vanished = !c.inputs().reactions.is_empty()
            && c.phases().len() > 1
            && !spec.temperature.is_free()
            && !spec.pressure.is_free()
            && matches!(event, TopologyEvent::PhaseDisappearance(_));
        limits.evaluate()?;
        let mut point = polish::Point::new(c, full, PrepareOptions::default())?;
        if can_correct && !vanished {
            let corrected = polish::correct(
                c,
                &mut point,
                kind,
                start.trial,
                &bounds,
                &mut result,
                limits,
            );
            if let Err(error) = corrected {
                endpoint::retain(c, &point, &mut result);
                if matches!(error, DeclaredError::Budget(_)) && newton {
                    // An interrupted Newton step has no endpoint residual.
                    // Retain the intermediate rows for diagnostics.
                    result.residual_norm = f64::NAN;
                }
                return Err(error);
            }
        }
        let qualified = endpoint::qualify(c, point, start, can_correct, limits, &mut result);
        if !result.success
            && kind == AttemptKind::Warm
            && result
                .optimizer_outcome
                .as_ref()
                .is_some_and(|o| o.status == Status::MaximumIterationsExceeded)
            && !spec.temperature.is_free()
            && !spec.pressure.is_free()
            && let Some(at) = &result.state
        {
            for (i, f) in at.phases.iter().enumerate() {
                if crate::stability::reservoir_applicable(c, i)
                    && f.amount <= c.feed_total() * result.residual_norm
                {
                    result.vanished_phase = Some((i, f.amount, f.composition.clone()));
                }
            }
        }
        qualified
    })();
    let timed_out = limits.expired();
    if result.state.is_none()
        && (timed_out
            || result
                .optimizer_outcome
                .as_ref()
                .is_some_and(|o| o.stop == Some(Stop::WorkLimit) && o.evidence.endpoint.is_none()))
    {
        result.residual_norm = f64::NAN;
    }
    limits.deadline = deadline;
    if let Err(error) = outcome {
        if matches!(error, DeclaredError::DriverDefect(_)) {
            return Err(error);
        }
        result.first_failure = Some(error.clone());
        result.failure = Some(error)
    }
    result.work_consumed = limits.consumed.since(before);
    let status = result.optimizer_outcome.as_ref().map(|o| o.status);
    let cap = result
        .solver_settings
        .as_ref()
        .map(|s| s.options.max_iter as usize);
    let limit = if timed_out
        || matches!(
            status,
            Some(Status::MaximumCpuTimeExceeded | Status::MaximumWallTimeExceeded)
        ) {
        WorkLimit::Deadline
    } else if limits.remaining.evaluations == 0 {
        WorkLimit::Evaluations
    } else if limits.remaining.hessian_calls == 0 {
        WorkLimit::HessianCalls
    } else if status == Some(Status::MaximumIterationsExceeded)
        || result
            .optimizer_outcome
            .as_ref()
            .is_some_and(|o| o.stop == Some(Stop::WorkLimit))
        || (kind == AttemptKind::Newton && matches!(result.failure, Some(DeclaredError::Budget(_))))
    {
        if cap == Some(remaining) || limits.remaining.iterations == 0 {
            WorkLimit::Iterations
        } else {
            WorkLimit::AttemptIterations
        }
    } else {
        WorkLimit::None
    };
    result.attempts.push(Attempt {
        limit,
        solver_settings: result.solver_settings.clone(),
        kind,
        origin: start.origin,
        work: result.work_consumed,
        status,
        topology_event: result.topology_event,
        residual_norm: result.residual_norm,
        failure: result.failure.clone(),
    });
    Ok(result)
}

#[cfg(test)]
mod liquid_seeds {
    use super::*;
    use crate::compile::{CompiledModel, compile_declared};
    use AmountKind::Free;
    use PhaseKind::{Liquid, Vapor};
    use epcsaft_props::HelmholtzModel;

    #[allow(dead_code)]
    mod gibbs {
        include!("../../tests/common/gibbs.rs");
    }

    fn liquid(name: &str, x: &[f64]) -> PhaseSpec {
        let support = (0..x.len()).filter(|&i| x[i] > 0.).collect::<Vec<_>>();
        let mut p = gibbs::phase(Liquid, Free, &support);
        p.name = name.into();
        p.composition_guess = support.iter().map(|&i| x[i]).collect();
        p.packing_guess = Some(0.25);
        p
    }

    fn pair(z: &[f64], x: &[f64], y: &[f64]) -> CompiledSystem {
        let m = gibbs::model(&vec![0; z.len()]);
        let top = DeclaredTopology::new(liquid("a", x), vec![liquid("b", y)]).unwrap();
        gibbs::compile(&m, top, gibbs::inputs(&m, z.to_vec()))
    }
    fn amounts(c: &CompiledSystem) -> [f64; 2] {
        let seed = cold_start(c).unwrap();
        [0, 1].map(|p| seed[c.layout().phases()[p].amount.unwrap()])
    }
    fn binary(x: f64) -> [f64; 2] {
        [1. - x, x]
    }

    #[test]
    fn push_uses_the_smallest_fraction_across_phases_and_respects_both_limits() {
        use crate::{DiagramSeed, FixedSection, PhaseSeed, coexistence_cell};
        let m = gibbs::model(&[0, 0, 0]);
        let seed = DiagramSeed {
            temperature: 280.,
            pressure: 1e5,
            phases: vec![
                PhaseSeed {
                    kind: Liquid,
                    composition: vec![0.5, 0.49999, 1e-5],
                    density: 10000.,
                },
                PhaseSeed {
                    kind: Vapor,
                    composition: vec![0.6, 1e-6, 0.399999],
                    density: 40.,
                },
            ],
        };
        let c = coexistence_cell(
            &m,
            &seed,
            FixedSection::Both(280., 1e5),
            1e-5,
            Some(Coordinate::Lever(0)),
        )
        .unwrap();
        let mut y = c.generic_point().unwrap();
        for (phase, f) in c.layout().phases().iter().enumerate() {
            for (j, x) in f.composition.clone().zip(&seed.phases[phase].composition) {
                y[j] = x.ln();
            }
        }
        for default in [COLD_PUSH, policy::EQUILIBRIUM_WARM_PUSH.value] {
            let k = seed_push(&c, &y, 1e-10, default).unwrap();
            assert!((k / 1e-8 - 1.).abs() < 8. * f64::EPSILON);
            assert_eq!(seed_push(&c, &y, 1e-7, default), Some(1e-7));
            assert_eq!(seed_push(&c, &y, 1., default), Some(default));
        }
    }

    #[test]
    fn pure_critical_keeps_defaults_and_ordinary_split_has_no_override() {
        let m = gibbs::model(&[0]);
        let c = crate::pure_saturation::critical_system(&m, 190., 4e6, 9000.).unwrap();
        let y = c.generic_point().unwrap();
        for default in [COLD_PUSH, policy::EQUILIBRIUM_WARM_PUSH.value] {
            assert_eq!(seed_push(&c, &y, 1e-10, default), Some(default));
        }
        let ordinary = pair(&binary(0.25), &binary(1e-6), &binary(0.5));
        assert_eq!(
            seed_push(&ordinary, &cold_start(&ordinary).unwrap(), 1e-10, COLD_PUSH),
            None
        );
    }

    #[test]
    fn binary_lever_including_excluded_support() {
        for m in [100., 1000., 10000.] {
            let rich = 0.6 / m / (0.6 / m + 0.4 / 3.0576);
            for z in [1e-5, 1. / (1. + m)] {
                for lean in [1e-8, 0.] {
                    let beta = amounts(&pair(&binary(z), &binary(lean), &binary(rich)))[1];
                    let lever = (z - lean) / (rich - lean);
                    let bound = 4. * f64::EPSILON * (1. + beta / (rich - lean).abs());
                    println!(
                        "beta={beta} lever_error_ratio={}",
                        (beta - lever).abs() / bound
                    );
                    assert!((beta - lever).abs() <= bound);
                }
            }
        }
    }

    #[test]
    fn off_segment_trace_inventory_and_symmetries() {
        let x = [0.6, 0.4 - 1e-8, 1e-8];
        let y = [0.5, 0.46, 0.04];
        let z = [0.56 - 1e-5, 0.44, 1e-5];
        let beta = amounts(&pair(&z, &x, &y))[1];
        let inventory = ((1. - beta) * x[2] + beta * y[2]) / z[2];
        println!("trace inventory ratio={inventory}");
        assert!(inventory < 2.);
        let permute = |a: [f64; 3]| [a[2], a[0], a[1]];
        let roundoff = 4. * f64::EPSILON;
        assert!((amounts(&pair(&z, &y, &x))[1] - (1. - beta)).abs() <= roundoff);
        assert!(
            (amounts(&pair(&permute(z), &permute(x), &permute(y)))[1] - beta).abs() <= roundoff
        );
        let disjoint = pair(&[0.6, 0.1, 0.3], &[1., 0., 0.], &[0., 0.25, 0.75]);
        assert!((amounts(&disjoint)[1] - 0.4).abs() <= roundoff);
    }

    #[test]
    fn no_resolved_interior_split_keeps_equal_amounts() {
        for (x, y, z) in [
            (0.25, 0.25, 0.25),
            (0.25, 0.25_f64.next_up(), 0.25),
            (0.25, 0.75, 0.25),
            (0.25, 0.75, 0.875),
            (1e-8, 0.75, 1e-12),
            (0., 0.75, 1e-9),
        ] {
            assert_eq!(amounts(&pair(&binary(z), &binary(x), &binary(y))), [0.5; 2]);
        }
    }

    #[test]
    fn only_amounts_scale_with_feed() {
        let seed = |n: f64| {
            let m = gibbs::model(&[0, 0]);
            let mut a = gibbs::inputs(&m, vec![0.625 * n, 0.375 * n]);
            a.specification.temperature = Intensive::Fixed(150.);
            let mut left = liquid("a", &binary(0.25));
            let mut right = liquid("b", &binary(0.75));
            left.packing_guess = None;
            right.packing_guess = None;
            let c = gibbs::compile(&m, DeclaredTopology::new(left, vec![right]).unwrap(), a);
            let mut y = cold_start(&c).unwrap();
            for j in c.layout().free_amounts() {
                y[j] /= n;
            }
            y.into_iter().map(f64::to_bits).collect::<Vec<_>>()
        };
        assert_eq!(seed(1.), seed(1024.));
    }

    // With exact binary fractions and prescribed packing, all coordinates
    // outside the phase blocks should retain the compiled generic values.
    fn check_default(c: CompiledSystem, amount: f64) {
        let mut base = c.generic_point().unwrap();
        for (p, b) in c.phases().iter().zip(c.layout().phases()) {
            if let Some(j) = b.amount {
                base[j] = amount;
            }
            base[b.volume.unwrap()] = p.packing_guess.unwrap().ln();
            let x = if p.composition_guess.is_empty() {
                c.feed_composition()
            } else {
                &p.composition_guess
            };
            for (j, v) in b.composition.clone().zip(x) {
                base[j] = v.ln();
            }
        }
        let seed = cold_start(&c).unwrap();
        assert_eq!(
            seed.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            base.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
        );
    }

    #[test]
    fn other_phase_and_inventory_owners_keep_their_seeds() {
        let m = gibbs::model(&[0, 0, 0]);
        let a = gibbs::inputs(&m, vec![0.5, 0.375, 0.125]);
        let first = liquid("a", &[0.625, 0.25, 0.125]);
        let second = liquid("b", &[0.125, 0.75, 0.125]);
        let top = |rest| DeclaredTopology::new(first.clone(), rest).unwrap();
        let two = top(vec![second.clone()]);
        let mut v = second.clone();
        v.kind = Vapor;
        check_default(gibbs::compile(&m, top(vec![v]), a.clone()), 0.5);
        let mut single = second.clone();
        single.composition_guess.clear();
        check_default(gibbs::compile(&m, top(vec![single]), a.clone()), 0.5);
        check_default(
            gibbs::compile(
                &m,
                top(vec![second.clone(), liquid("c", &[0.25, 0.25, 0.5])]),
                a.clone(),
            ),
            1. / 3.,
        );
        let mut pin = second;
        pin.amount = AmountKind::Pinned(0.25);
        let mut free = a.clone();
        free.specification.temperature = Intensive::Free(Some(280.));
        check_default(gibbs::compile(&m, top(vec![pin]), free), 0.75);
        let mut reacting = a.clone();
        reacting.reactions.push(gibbs::reaction(&[-1., 1., 0.], 2.));
        check_default(gibbs::compile(&m, two.clone(), reacting), 0.5);
        let c = gibbs::compile(&m, two.clone(), a.clone());
        check_default(
            crate::continuation::release_intensive(&c, Coordinate::Temperature).unwrap(),
            0.5,
        );
        let dose = Titrant {
            name: "dose".into(),
            direction: vec![0., 1., 0.],
            lower: 0.,
            upper: 0.2,
            seed: 0.03,
            phase: 0,
            condition: OpenCondition::Fugacity {
                species: 1,
                target_pa: 1e5,
            },
        };
        for problem in [
            DeclaredProblem::with_titrants(two.clone(), a.clone(), vec![dose]),
            DeclaredProblem::with_compartments(two, a, vec![CompartmentSpec::default(); 2]),
        ] {
            let augmented = compile_declared(c.model(), &problem.unwrap()).unwrap();
            let half = augmented.feed_total() / 2.;
            check_default(augmented, half);
        }
    }

    #[test]
    fn electrolyte_and_solid_defaults() {
        let m = gibbs::model(&[0, 1, -1]);
        let mut a = gibbs::inputs(&m, vec![0.75, 0.125, 0.125]);
        let top = DeclaredTopology::new(
            liquid("a", &[0.875, 0.0625, 0.0625]),
            vec![liquid("b", &[0.5, 0.25, 0.25])],
        )
        .unwrap();
        let charged = gibbs::compile(&m, top.clone(), a.clone());
        assert!(supplied_liquid_split(&charged));
        check_default(charged, 1.);
        a.source_reference = Some(NeutralReference {
            solvent_index: Some(0),
            solute_molality_ratios: vec![0., 1., 1.],
            standard_molality_mol_per_kg: 1.,
            species_reference: vec![],
        });
        let mut dissolution = gibbs::reaction(&[0., 1., 1.], 0.01);
        dissolution.reference = Some(ReactionReference {
            reference_pressure_pa: Some(5e6),
            source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
        });
        a.solids.push(SolidSpec {
            cage: None,
            dissolution,
            amount: Free,
            molar_volume_m3_per_mol: 2.7e-5,
            pressure_min_pa: Some(1e5),
            pressure_max_pa: Some(6e6),
        });
        check_default(gibbs::compile(&m, top, a), 0.5);
    }

    #[test]
    fn ordered_user_amounts_override_the_lever() {
        // Read the initial physical material balances before Pounce moves.
        #[derive(Default)]
        struct Observe(Vec<f64>);
        impl NlpBackend for Observe {
            fn solve(
                &mut self,
                p: Rc<RefCell<dyn NlpProblem>>,
                s: &nlp::Start,
                o: &nlp::Options,
            ) -> std::result::Result<SolveOutcome, nlp::DriverDefect> {
                self.0.resize(p.borrow().layout().g_bounds.len(), 0.);
                assert!(matches!(
                    p.borrow_mut().g(&s.x, &mut self.0)?,
                    nlp::TrialOutcome::Accept(())
                ));
                PounceBackend.solve(p, s, o)
            }
        }
        let c = pair(&binary(0.375), &binary(0.125), &binary(0.875));
        for (amounts, error) in [(vec![], 0.), (vec![0.25, 0.75], 0.25)] {
            let start = EquilibriumStart {
                compositions: vec![binary(0.25).to_vec(), binary(0.75).to_vec()],
                amounts,
                ..Default::default()
            };
            let mut obs = Observe::default();
            solve_equilibrium_starts(&mut obs, &c, &[start], &c.inputs().limits).unwrap();
            let balances = c
                .layout()
                .constraint_rows()
                .zip(obs.0)
                .filter(|(i, _)| c.layout().rows()[*i].kind == RowKind::Moiety)
                .map(|(_, v)| v.abs())
                .collect::<Vec<_>>();
            assert_eq!(balances.len(), 2);
            assert!(
                balances
                    .iter()
                    .all(|v| (v - error).abs() <= 4. * f64::EPSILON),
                "{balances:?}"
            );
        }
    }
}
