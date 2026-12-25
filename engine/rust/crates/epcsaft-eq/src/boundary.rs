//! Physical seeds and admission of declared branches.
use crate::{
    compile::{CompiledSystem, lu_controls},
    driver::{self, DriverLimits, EquilibriumResult, StartPoint},
    layout::{Condition, Coordinate},
    math::{FullPivLU, JacobiControls, Matrix},
    nlp::NlpBackend,
    problem::*,
    rows,
    spinodal::*,
};
use epcsaft_core::numerical_policy as p;
use epcsaft_props::{
    DerivativeOrder, HelmholtzModel,
    density::{DensityBranch, superancillary_starts},
};

pub(crate) fn refused(e: impl std::fmt::Debug) -> DeclaredError {
    DeclaredError::RefusedOperation {
        operation: RefusedOperation::SolvedStateAction,
        detail: format!("{e:?}"),
    }
}
pub(crate) fn densities(at: &rows::PhasePoint) -> Vec<f64> {
    at.phases
        .iter()
        .map(|f| f.composition.iter().sum::<f64>() / f.volume)
        .collect()
}

fn controls() -> JacobiControls {
    JacobiControls {
        tolerance: f64::EPSILON,
        max_sweeps: p::EQUILIBRIUM_MAX_ITERATIONS.value as usize,
    }
}
pub(crate) fn scan(
    c: &CompiledSystem,
    carried: Option<(&SpinodalSearch, f64)>,
) -> Result<Option<SpinodalSearch>> {
    let Some(condition @ Condition::Spinodal { .. }) = c.condition() else {
        return Ok(None);
    };
    scan_spinodal_brackets(
        c.model().helmholtz().unwrap(),
        c.seed_temperature(),
        c.feed_composition(),
        condition.try_into().map_err(refused)?,
        carried,
        controls(),
    )
    .map(Some)
    .map_err(refused)
}
fn mode_start(c: &CompiledSystem, rho: f64, guess: &[f64]) -> Result<Vec<f64>> {
    let m = c.model().helmholtz().unwrap();
    let t = c.seed_temperature();
    let x = c.feed_composition();
    let search = scan(c, None)?;
    let rho = match &search {
        Some(s) => s.seed.ok_or_else(|| refused("unbracketed spinodal"))?,
        None => rho,
    };
    let h = m
        .evaluate(t, 1. / rho, x, DerivativeOrder::Hessian)
        .map_err(refused)?;
    let u = if !guess.is_empty() && search.is_none() {
        let length = guess.iter().copied().fold(0., f64::hypot);
        require(positive(length), "zero critical mode")?;
        guess.iter().map(|x| x / length).collect()
    } else {
        HelmholtzSpectrum::from_hessian(&h, x, x, (!guess.is_empty()).then_some(guess), controls())
            .map_err(refused)?
            .mode
    };
    let eta = m.packing_fraction_coefficient(t, x).map_err(refused)? * rho;
    let pressure = m
        .state_pressure(t, rho, x)
        .filter(|v| positive(*v))
        .unwrap_or(c.seed_pressure());
    c.layout().pack(|col| match col {
        Coordinate::LogMoleFraction { phase: 0, species } => x[species],
        Coordinate::LogMoleFraction { phase, species } => {
            c.phases()[phase].composition_guess[species]
        }
        Coordinate::Amount(_) => c.feed_total(),
        Coordinate::LogPacking(0) => eta,
        Coordinate::LogPacking(i) => c.phases()[i].packing_guess.unwrap_or(eta),
        Coordinate::Mode(i) => u[i],
        Coordinate::Temperature => t,
        Coordinate::Pressure => pressure,
        _ => 0.,
    })
}
/// Null-mode endpoints use the augmented rank and spectrum in place of an
/// ordinary stable-density root (the pure critical slope vanishes).
pub(crate) fn correct(
    b: &mut dyn NlpBackend,
    c: &CompiledSystem,
    start: &StartPoint,
    w: &mut DriverLimits,
) -> Result<EquilibriumResult> {
    correct_scanned(b, c, start, w, scan(c, None)?)
}
pub(crate) fn correct_scanned(
    b: &mut dyn NlpBackend,
    c: &CompiledSystem,
    start: &StartPoint,
    w: &mut DriverLimits,
    search: Option<SpinodalSearch>,
) -> Result<EquilibriumResult> {
    let mut r = driver::continue_compiled(c, start, b, w)?;
    if c.layout().column(Coordinate::Mode(0)).is_some()
        && r.success
        && r.topology_event == driver::TopologyEvent::None
        && !matches!(r.failure, Some(DeclaredError::Budget(_)))
    {
        let at = r
            .state
            .as_ref()
            .ok_or_else(|| refused("missing mode endpoint"))?;
        let n = at.point.len();
        let j = Matrix::new(n, n, rows::jacobian_at(c, at, false)?).map_err(refused)?;
        let evidence = driver::admit_null_mode(c, at, &j, &r.raw_residuals, search)?;
        r.success = evidence.accepted(densities(at)[0]);
        r.failure = (!r.success).then(|| refused(&evidence));
        r.null_mode = Some(evidence);
        if r.success && c.rank() > 1 {
            let j = c.layout().column(Coordinate::Mode(0)).unwrap();
            let previous = (!start.anchors.is_empty()).then(|| &start.coordinates[j..j + c.rank()]);
            driver::orient_result(&mut r, previous)?;
        }
    }
    Ok(r)
}
/// Log-amount ideal balance solve with frozen nonideal chemical terms.
pub fn ideal_speciation(
    b: &Matrix,
    balance: &[f64],
    standard: &[f64],
    amounts: &[f64],
) -> Result<Vec<f64>> {
    let r = b.rows();
    let m = b.cols();
    require(
        balance.len() == r
            && standard.len() == m
            && amounts.len() == m
            && amounts.iter().copied().all(positive),
        "ideal speciation dimensions",
    )?;
    let trace = -p::EQUILIBRIUM_COMPOSITION_BOX.value.ln();
    let mut ln: Vec<_> = amounts.iter().map(|x| x.ln()).collect();
    let mut total = amounts.iter().sum::<f64>().ln();
    for _ in 0..100 {
        let mut rhs = balance.to_vec();
        rhs.push(total.exp());
        let mut a = Matrix::from_fn(r + 1, r + 1, |_, _| 0.);
        a[(r, r)] = -rhs[r];
        let mut g = vec![0.; m];
        for j in 0..m {
            let n = ln[j].exp();
            g[j] = standard[j] + ln[j] - total;
            for k in 0..=r {
                let a_k = if k == r { 1. } else { b[(k, j)] };
                let w = a_k * n;
                for i in 0..r {
                    a[(k, i)] += a_k * b[(i, j)] * n
                }
                a[(k, r)] += w;
                rhs[k] += w * (g[j] - 1.);
            }
        }
        let x = FullPivLU::factor(&a, lu_controls(&a))
            .and_then(|lu| lu.solve(&rhs))
            .map_err(refused)?;
        let mut change = x[r].abs();
        let mut major = 5. * change;
        let mut control = 1_f64;
        for j in 0..m {
            let d = (0..r).fold(x[r] - g[j], |d, i| d + b[(i, j)] * x[i]);
            change = change.max(d.abs());
            if ln[j] - total > -trace {
                major = major.max(d.abs())
            } else if d > x[r].max(0.) {
                control = control.min((total - ln[j] - trace / 2.) / (d - x[r]))
            }
            g[j] = d;
        }
        if change <= p::EQUILIBRIUM_START_SPECIATION_STEP.value {
            return Ok(ln.iter().map(|v| v.exp()).collect());
        }
        control = control.min(2. / major.max(2.)).max(0.);
        for (v, d) in ln.iter_mut().zip(g) {
            *v += control * d
        }
        total += control * x[r];
    }
    Err(refused("ideal speciation iteration budget"))
}

fn log_phi(s: &epcsaft_props::State, i: usize) -> Result<f64> {
    s.log_fugacity_coefficient
        .as_ref()
        .and_then(|x| x[i])
        .filter(|x| x.is_finite())
        .ok_or_else(|| refused("missing phase fugacity"))
}

/// Incipient composition from the donor phase, or a Rachford-Rice
/// split when both phase amounts are free.
fn retain_density_failure(
    first: &mut Option<epcsaft_core::convergence::Convergence>,
    e: &epcsaft_props::density::DensityError,
) {
    if first.is_none() {
        *first = match e {
            epcsaft_props::density::DensityError::Structure(s) => s.first_numerical_failure.clone(),
            epcsaft_props::density::DensityError::DensityUnavailable(
                epcsaft_core::Failure::Convergence(record),
            ) => Some(*record.clone()),
            _ => None,
        };
    }
}
fn loop_pressure(m: &HelmholtzModel, t: f64, x: &[f64], gas: &epcsaft_props::State) -> Option<f64> {
    if gas.stable_root_count.unwrap_or(0) >= 2 {
        return None;
    }
    let rho = gas.density_loop.negative_slope_density?;
    m.state_pressure(t, rho, x).filter(|v| positive(*v))
}

pub(crate) fn feed_partition(
    c: &CompiledSystem,
    y: &mut [f64],
    first: &mut Option<epcsaft_core::convergence::Convergence>,
) -> Result<()> {
    let m = c.model().helmholtz().unwrap();
    let z = c.feed_composition();
    let t = c.seed_temperature();
    let mut p = c.seed_pressure();
    let mut state = |x: &[f64], branch, i: usize, stage: &str| {
        let s = m
            .state_at_pressure(
                t,
                c.seed_pressure(),
                x,
                branch,
                None,
                false,
                false,
                Default::default(),
            )
            .inspect_err(|e| retain_density_failure(first, e))
            .map_err(|e| seed_density_refusal(stage, &c.phases()[i], e))?;
        if first.is_none() {
            *first = s.first_numerical_failure.clone();
        }
        Ok(s)
    };
    let v = usize::from(c.phases()[1].kind == PhaseKind::Vapor);
    let gas = state(z, DensityBranch::Vapor, v, "parent feed")?;
    let pure = z.len() == 1;
    if pure {
        p = loop_pressure(m, t, z, &gas).unwrap_or(p);
        y[c.layout().column(Coordinate::Pressure).unwrap()] = p;
        return partition_densities(c, y, p, first);
    }
    let l = state(z, DensityBranch::Liquid, 1 - v, "parent feed")?;
    let ln_k = (0..z.len())
        .map(|i| {
            if z[i] == 0. {
                return Ok(0.);
            }
            Ok(log_phi(&l, i)?
                - if gas.stable_root_count.unwrap_or(0) > 1 {
                    log_phi(&gas, i)?
                } else {
                    0.
                })
        })
        .collect::<Result<Vec<_>>>()?;
    // Only a liquid-side donor keeps the feed composition. The vapor
    // donor of a dew calculation also receives its partition estimate.
    let keep_liquid = c.inputs().reactions.is_empty()
        && c.phases()[v].amount == AmountKind::Pinned(0.)
        && l.density_side() == epcsaft_props::density::DensitySide::Liquid;
    seed_partition(c, y, z, &ln_k, c.feed_total(), Some(keep_liquid))?;
    if let Some(j) = c.layout().column(Coordinate::Pressure) {
        if c.phases()[v].amount == AmountKind::Pinned(0.) {
            let x = partition_composition(c, y, v);
            let vapor = state(&x, DensityBranch::Vapor, v, "partitioned phase seed")?;
            // The one-pass pressure update uses the partitioned donor, which
            // differs from the feed when the feed root was not liquid-side.
            let donor = partition_composition(c, y, 1 - v);
            let liquid = state(
                &donor,
                DensityBranch::Liquid,
                1 - v,
                "partitioned phase seed",
            )?;
            let support = &c.phases()[1 - v].support;
            let ratios = support
                .iter()
                .map(|&i| Ok(log_phi(&liquid, i)? - log_phi(&vapor, i)?))
                .collect::<Result<Vec<_>>>()?;
            let logs = &y[c.layout().phases()[1 - v].composition.clone()];
            let next = bubble_pressure(p, &donor, support, logs, &ratios)?;
            if positive(next) {
                p = next;
            }
        }
        y[j] = p;
    }
    partition_densities(c, y, p, first)
}

// Keep the shift separate until after subtraction, even when the log
// weights dwarf the correction from normalization.
fn log_scale(w: &[f64]) -> Result<(f64, f64)> {
    let m = w.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let sum = w.iter().map(|u| (u - m).exp()).sum::<f64>();
    require(positive(sum), "invalid split seed")?;
    Ok((m, sum.ln()))
}

fn normalize_logs(w: &mut [f64]) -> Result<f64> {
    let (m, h) = log_scale(w)?;
    for u in w {
        *u = (*u - m) - h;
    }
    Ok(m + h)
}

fn bubble_pressure(
    p: f64,
    donor: &[f64],
    support: &[usize],
    logs: &[f64],
    ratios: &[f64],
) -> Result<f64> {
    let mut sum = 0.;
    for (&i, &r) in support.iter().zip(ratios) {
        let term = donor[i] * r.exp();
        sum += term;
        if !term.is_normal() || !sum.is_finite() {
            let w = logs
                .iter()
                .zip(ratios)
                .map(|(x, r)| x + r)
                .collect::<Vec<_>>();
            let (m, h) = log_scale(&w)?;
            return Ok((p.ln() + (m + h)).exp());
        }
    }
    Ok(p * sum)
}

struct Incipient {
    x: Vec<f64>,
    logs: Vec<f64>,
    ln_sum: f64,
    extreme: bool,
}

impl Incipient {
    fn pressure_step(&self, p: f64, sign: f64, dz: f64) -> (f64, f64) {
        let delta = sign * self.ln_sum / dz;
        let next = if self.extreme {
            (p.ln() + delta).exp()
        } else {
            p * delta.exp()
        };
        (next, delta)
    }
}

// The vapor substitution and pressure iteration share the same signed
// donor weights. Keep both representations from the current pass.
fn incipient(
    donor: &[f64],
    ln_donor: &[f64],
    support: &[usize],
    ln_k: &[f64],
    sign: f64,
) -> Result<Incipient> {
    let mut x = vec![0.; donor.len()];
    let mut logs = vec![f64::NEG_INFINITY; donor.len()];
    let mut sum = 0.;
    for &i in support {
        x[i] = donor[i] * (sign * ln_k[i]).exp();
        sum += x[i];
    }
    let extreme = !sum.is_normal()
        || support
            .iter()
            .any(|&i| !x[i].is_normal() || !(x[i] / sum).is_normal());
    let ln_sum = if extreme {
        for &i in support {
            logs[i] = ln_donor[i] + sign * ln_k[i];
        }
        let lse = normalize_logs(&mut logs)?;
        for &i in support {
            x[i] = logs[i].exp();
        }
        lse
    } else {
        for &i in support {
            x[i] /= sum;
            logs[i] = x[i].ln();
        }
        sum.ln()
    };
    Ok(Incipient {
        x,
        logs,
        ln_sum,
        extreme,
    })
}

fn vapor_fraction(z: &[f64], ln_k: &[f64], k: &[f64]) -> Option<f64> {
    let active = || (0..z.len()).filter(|&i| z[i] > 0.);
    let confined = |i: usize| ln_k[i] == f64::NEG_INFINITY;
    let linear = |b: f64| {
        active()
            .filter(|&i| b != 1. || !confined(i))
            .map(|i| z[i] * (k[i] - 1.) / (1. - b + b * k[i]))
            .sum::<f64>()
    };
    let trapped = active().any(confined);
    let mut log = active().any(|i| !confined(i) && !k[i].is_normal());
    if !log {
        let (f0, f1) = (linear(0.), linear(1.));
        log = !f0.is_finite() || !f1.is_finite();
        if !(log || f0 > 0. && (trapped || f1 < 0.)) {
            return None;
        }
    }
    if log {
        let ln_z = z.iter().sum::<f64>().ln();
        let endpoint = |sign: f64| {
            let w = active()
                .map(|i| z[i].ln() + sign * ln_k[i])
                .collect::<Vec<_>>();
            log_scale(&w).is_ok_and(|(m, h)| m + h > ln_z)
        };
        if !(endpoint(1.) && (trapped || endpoint(-1.))) {
            return None;
        }
    }
    let (mut lo, mut hi) = (0., 1.);
    for _ in 0..f64::MANTISSA_DIGITS {
        let b = (lo + hi) / 2.;
        let mut f = if log { 0. } else { linear(b) };
        log |= !f.is_finite();
        if log {
            f = active()
                .map(|i| {
                    let a = ln_k[i];
                    if a >= 0. {
                        z[i] * -(-a).exp_m1() / (b + (1. - b) * (-a).exp())
                    } else {
                        z[i] * a.exp_m1() / (1. - b + b * a.exp())
                    }
                })
                .sum();
        }
        if f > 0. { lo = b } else { hi = b }
    }
    Some((lo + hi) / 2.)
}

fn phase_logs(
    z: &[f64],
    ln_k: &[f64],
    k: &[f64],
    support: &[usize],
    split: Option<f64>,
    vapor: bool,
    reactive: bool,
) -> Result<Vec<f64>> {
    let mut x = z
        .iter()
        .zip(k)
        .map(|(&z, &k)| {
            if z == 0. {
                0.
            } else {
                match split {
                    Some(beta) => z * if vapor { k } else { 1. } / (1. - beta + beta * k),
                    None if vapor => z * k,
                    None => z / k,
                }
            }
        })
        .collect::<Vec<_>>();
    let sum = x.iter().sum::<f64>();
    let normal = |u: f64| u.is_normal() && u > 0.;
    let products = split.is_none() && reactive;
    if normal(sum)
        && (0..z.len()).all(|i| {
            z[i] == 0.
                || ((k[i].is_normal() || ln_k[i] == f64::NEG_INFINITY)
                    && (normal(x[i]) || (vapor && ln_k[i] == f64::NEG_INFINITY)))
        })
    {
        for u in &mut x {
            *u /= sum;
        }
        if support
            .iter()
            .all(|&i| normal(x[i]) || (products && z[i] == 0.))
        {
            if products {
                let mut sum = 0.;
                for &i in support {
                    if z[i] == 0. {
                        x[i] = 1. / support.len() as f64;
                    }
                    sum += x[i];
                }
                for &i in support {
                    x[i] /= sum;
                }
            }
            if support.iter().all(|&i| normal(x[i])) {
                return Ok(support.iter().map(|&i| x[i].ln()).collect());
            }
        }
    }
    let weight = |i: usize| {
        let a = ln_k[i];
        let lz = z[i].ln();
        match split {
            None => {
                if vapor {
                    lz + a
                } else {
                    lz - a
                }
            }
            Some(b) if a >= 0. => {
                let v = lz - (b + (1. - b) * (-a).exp()).ln();
                if vapor { v } else { v - a }
            }
            Some(b) => {
                let l = lz - (1. - b + b * a.exp()).ln();
                if vapor { l + a } else { l }
            }
        }
    };
    // Products enter after the full-feed normalization, before restricting
    // the second normalization to this phase's support.
    let mut w = if products {
        let all = (0..z.len())
            .filter(|&i| z[i] > 0.)
            .map(weight)
            .collect::<Vec<_>>();
        let (m, h) = log_scale(&all)?;
        support
            .iter()
            .map(|&i| {
                if z[i] == 0. {
                    -(support.len() as f64).ln()
                } else {
                    (weight(i) - m) - h
                }
            })
            .collect::<Vec<_>>()
    } else {
        support.iter().copied().map(weight).collect()
    };
    normalize_logs(&mut w)?;
    Ok(w)
}

fn seed_partition(
    c: &CompiledSystem,
    y: &mut [f64],
    z: &[f64],
    ln_k: &[f64],
    total: f64,
    feed: Option<bool>,
) -> Result<bool> {
    let v = usize::from(c.phases()[1].kind == PhaseKind::Vapor);
    let k = ln_k.iter().map(|a| a.exp()).collect::<Vec<_>>();
    let split = if (feed.is_none() || c.inputs().reactions.is_empty())
        && c.phases().iter().all(|s| s.amount == AmountKind::Free)
        && (feed.is_none() || c.removed_species().is_empty())
    {
        vapor_fraction(z, ln_k, &k).filter(|beta| {
            beta.min(1. - beta)
                > c.inputs().policy.phase_disappearance_amount * c.feed_total() / total
        })
    } else {
        None
    };
    if feed.is_none() && split.is_none() {
        return Ok(false);
    }
    for (i, block) in c.layout().phases().iter().enumerate() {
        if split.is_none()
            && i != v
            && feed == Some(true)
            && c.phases()[i].amount == AmountKind::Free
        {
            continue;
        }
        let logs = phase_logs(
            z,
            ln_k,
            &k,
            &c.phases()[i].support,
            split,
            i == v,
            !c.inputs().reactions.is_empty(),
        )?;
        y[block.composition.clone()].copy_from_slice(&logs);
        if let Some(j) = block.amount {
            y[j] = total * split.map_or(1., |beta| if i == v { beta } else { 1. - beta })
        }
    }
    Ok(true)
}

fn partition_composition(c: &CompiledSystem, y: &[f64], i: usize) -> Vec<f64> {
    let mut x = vec![0.; c.n_feed().len()];
    let block = &c.layout().phases()[i];
    for (j, &k) in block.composition.clone().zip(&c.phases()[i].support) {
        x[k] = y[j].exp();
    }
    x
}

pub(crate) fn seed_density_refusal(
    stage: &str,
    phase: &PhaseSpec,
    e: impl std::fmt::Debug,
) -> DeclaredError {
    DeclaredError::RefusedOperation {
        operation: RefusedOperation::SolvedStateAction,
        detail: format!("{stage} ({:?} phase {:?}): {e:?}", phase.kind, phase.name),
    }
}

fn partition_densities(
    c: &CompiledSystem,
    y: &mut [f64],
    p: f64,
    first: &mut Option<epcsaft_core::convergence::Convergence>,
) -> Result<()> {
    let m = c.model().helmholtz().unwrap();
    let t = c.seed_temperature();
    for (i, block) in c.layout().phases().iter().enumerate() {
        let x = partition_composition(c, y, i);
        let branch = if c.phases()[i].kind == PhaseKind::Vapor {
            DensityBranch::Vapor
        } else {
            DensityBranch::Liquid
        };
        let root = m
            .density_root(
                t,
                p,
                &x,
                DensityRequest {
                    branch,
                    ..Default::default()
                },
            )
            .inspect_err(|e| retain_density_failure(first, e))
            .map_err(|e| seed_density_refusal("partitioned phase seed", &c.phases()[i], e))?;
        if first.is_none() {
            *first = root.first_numerical_failure;
        }
        y[block.volume.unwrap()] =
            (root.molar_density * m.packing_fraction_coefficient(t, &x).map_err(refused)?).ln();
    }
    Ok(())
}
fn speciate_phase(
    c: &CompiledSystem,
    y: &mut [f64],
    phase: usize,
    first: &mut Option<epcsaft_core::convergence::Convergence>,
) -> Result<Option<(f64, Vec<f64>)>> {
    let m = c.model().helmholtz().unwrap();
    let layout = c.layout();
    let t = c.seed_temperature();
    let pressure = c.phase_seed_pressure(phase);
    let mut result = None;
    let block = &layout.phases()[phase];
    let support = &c.phases()[phase].support;
    let b = Matrix::from_fn(c.rank(), support.len(), |i, k| c.b()[(i, support[k])]);
    let guesses = &c.phases()[phase].composition_guess;
    let mut n = support
        .iter()
        .enumerate()
        .map(|(j, &i)| {
            c.feed_total()
                * guesses
                    .get(j)
                    .copied()
                    .unwrap_or(c.feed_composition()[i])
                    .max(p::EQUILIBRIUM_COMPOSITION_BOX.value)
        })
        .collect::<Vec<_>>();
    for sweep in 0..2 {
        let at = rows::prepare_point(c, y, Default::default())?;
        let terms = support
            .iter()
            .map(|&i| rows::chemical_row(c, &at, phase, i, 1.))
            .collect::<Result<Vec<_>>>()?;
        let Ok(next) = ideal_speciation(&b, c.balance(), &terms, &n) else {
            break;
        };
        n = next;
        let total = n.iter().sum::<f64>();
        let mut x = vec![0.; c.n_feed().len()];
        if let Some(j) = block.amount {
            y[j] = total
        }
        for ((j, &i), &amount) in block.composition.clone().zip(support).zip(&n) {
            x[i] = amount / total;
            y[j] = x[i].ln()
        }

        let branch = if c.phases()[phase].kind == PhaseKind::Liquid {
            DensityBranch::Liquid
        } else {
            DensityBranch::Vapor
        };
        // The next sweep reuses the preceding density only as a local
        // anchor. Preserve a refused anchor before the cold branch search.
        let anchor = 1. / at.phases[phase].volume;
        let rho = if sweep == 0 {
            let solve = |start| {
                m.density_root(
                    t,
                    pressure,
                    &x,
                    DensityRequest {
                        branch,
                        start,
                        ..Default::default()
                    },
                )
            };
            let root = solve(DensityStart::Anchor(anchor))
                .or_else(|e| {
                    retain_density_failure(first, &e);
                    solve(DensityStart::Automatic)
                })
                .map_err(refused)?;
            if first.is_none() {
                *first = root.first_numerical_failure;
            }
            root.molar_density
        } else {
            // Publish the density of the final sweep with the updated composition.
            anchor
        };
        let k = m.packing_fraction_coefficient(t, &x).map_err(refused)?;
        y[block.volume.unwrap()] = (rho * k).ln();
        result = Some((total, x));
    }
    Ok(result)
}

// The reacting flash starts from the speciated liquid parent. Nonvolatile
// species have K = 0 and remain in the liquid inventory.
pub(crate) fn reacting_split(
    c: &CompiledSystem,
    y: &mut [f64],
    first: &mut Option<epcsaft_core::convergence::Convergence>,
) -> Result<()> {
    let a = c.inputs();
    if a.reactions.is_empty()
        || c.phases().len() != 2
        || c.phases()[0].kind == c.phases()[1].kind
        || a.specification.temperature.is_free()
        || a.specification.pressure.is_free()
        || c.layout().feasibility()
        || c.phases()
            .iter()
            .any(|p| p.amount != AmountKind::Free || !p.composition_guess.is_empty())
    {
        return Ok(());
    }
    let Some(m) = c.model().helmholtz() else {
        return Ok(());
    };
    let v = usize::from(c.phases()[1].kind == PhaseKind::Vapor);
    let support = &c.phases()[v].support;
    if !support
        .iter()
        .all(|i| c.phases()[1 - v].support.contains(i))
    {
        return Ok(());
    }
    let mut trial = y.to_vec();
    let Some((total, x)) = speciate_phase(c, &mut trial, 1 - v, first)? else {
        return feed_partition(c, y, first);
    };
    let state = |x: &[f64], branch| {
        m.state_at_pressure(
            c.seed_temperature(),
            c.seed_pressure(),
            x,
            branch,
            None,
            false,
            false,
            Default::default(),
        )
        .map_err(refused)
    };
    let liquid = state(&x, DensityBranch::Liquid)?;

    let ln_x = x.iter().map(|u| u.ln()).collect::<Vec<_>>();
    let mut ln_k = vec![f64::NEG_INFINITY; x.len()];
    for &i in support {
        ln_k[i] = if x[i] == 0. { 0. } else { log_phi(&liquid, i)? };
    }
    for _ in 0..2 {
        let gas = incipient(&x, &ln_x, support, &ln_k, 1.)?;
        let vapor = state(&gas.x, DensityBranch::Vapor)?;
        for &i in support {
            if x[i] > 0. {
                let previous = log_phi(&vapor, i)?;
                ln_k[i] = log_phi(&liquid, i)? - previous;
            }
        }
    }
    if !seed_partition(c, y, &x, &ln_k, total, None)? {
        return feed_partition(c, y, first);
    }
    partition_densities(c, y, c.seed_pressure(), first)
}

pub(crate) fn can_partition_boundary(c: &CompiledSystem) -> bool {
    c.phases()
        .iter()
        .all(|f| f.composition_guess.is_empty() && f.support.len() == c.n_feed().len())
        && c.feed_composition().iter().copied().all(positive)
        && driver::newton_eligible(c)
}

pub fn boundary_start(c: &CompiledSystem) -> Result<StartPoint> {
    require(
        !c.augmented(),
        "boundary paths exclude titrants and compartments",
    )?;
    boundary_start_with_failure(c, &mut None)
}
pub(crate) fn boundary_start_with_failure(
    c: &CompiledSystem,
    first: &mut Option<epcsaft_core::convergence::Convergence>,
) -> Result<StartPoint> {
    if let Some(
        Condition::Critical {
            density_guess,
            mode_guess,
        }
        | Condition::Spinodal {
            density_guess,
            mode_guess,
            ..
        },
    ) = c.condition()
    {
        return Ok(StartPoint::coordinates(mode_start(
            c,
            *density_guess,
            mode_guess,
        )?));
    }
    let mut y = driver::cold_start(c)?;
    let Some(m) = c.model().helmholtz() else {
        return Ok(StartPoint::coordinates(y));
    };
    let t = c.seed_temperature();
    let mut pressure = c.seed_pressure();
    let layout = c.layout();
    let a = c.inputs();
    if c.phases().len() == 1 && !a.reactions.is_empty() && !a.model.is_ideal_solution() {
        speciate_phase(c, &mut y, 0, first)?;
    }
    if a.specification.pair().is_some_and(FlashPair::isochoric)
        && let Some((TargetKind::Volume, TargetValue::Extensive(volume))) =
            a.specification.targets.first()
        && c.phases().len() == 1
    {
        let rho = c.feed_total() / volume;
        y[layout.phases()[0].volume.unwrap()] = (rho
            * m.packing_fraction_coefficient(t, c.feed_composition())
                .map_err(refused)?)
        .ln();
        if let Some(j) = layout.column(Coordinate::Pressure)
            && let Some(v) = m
                .state_pressure(t, rho, c.feed_composition())
                .filter(|v| positive(*v))
        {
            y[j] = v
        }
    }
    if c.topology().compartments.is_empty()
        && !a.specification.pressure.is_free()
        && c.phases().len() == 2
        && c.phases()[0].kind != c.phases()[1].kind
        && c.n_feed().len() > 1
        && c.phases().iter().all(|f| {
            f.composition_guess.is_empty()
                && c.feed_composition()
                    .iter()
                    .enumerate()
                    .all(|(i, &z)| (z > 0.) == f.support.contains(&i))
        })
        && (a.reactions.is_empty() || a.specification.temperature.is_free())
        && a.species.iter().all(|s| s.charge == 0)
    {
        feed_partition(c, &mut y, first)?;
    }
    let Some(pin) = c
        .phases()
        .iter()
        .position(|f| f.amount == AmountKind::Pinned(0.))
    else {
        return Ok(StartPoint::coordinates(y));
    };
    if c.phases().len() != 2
        || c.phases()[0].kind == c.phases()[1].kind
        || !a.specification.pressure.is_free()
        || a.specification.temperature.is_free()
        || !a.reactions.is_empty()
    {
        return Ok(StartPoint::coordinates(y));
    }
    let v = usize::from(c.phases()[1].kind == PhaseKind::Vapor);
    let l = 1 - v;
    let pcol = layout.column(Coordinate::Pressure).unwrap();
    // A supplied pressure or an associating fluid uses a single
    // fugacity estimate. Iterating pressure on a one-root branch can
    // collapse the two declared phases onto the same density.
    let pure = c.n_feed().len() == 1;
    let iterate = m.parameters().fixed.site_component.is_empty()
        && (pure || a.specification.pressure.seed().is_none());
    if !iterate && can_partition_boundary(c) {
        feed_partition(c, &mut y, first)?;
        return Ok(StartPoint {
            coordinates: y,
            ..Default::default()
        });
    }
    if let Some(rho) = superancillary_starts(m.parameters(), t) {
        let k = m.packing_fraction_coefficient(t, &[1.]).map_err(refused)?;
        for (j, r) in [l, v].into_iter().zip(rho) {
            y[layout.phases()[j].volume.unwrap()] = (k * r).ln()
        }
        y[pcol] = m
            .pure_isothermal(t, 1. / rho[1], 1.)
            .map_err(refused)?
            .pressure;
        return Ok(StartPoint::coordinates(y));
    }
    if c.n_feed().is_empty() || c.phases()[0].support != c.phases()[1].support {
        return Ok(StartPoint::coordinates(y));
    }
    if pure {
        // The declared pressure may have only one stable density. Start
        // the pressure iteration inside the loop when it was located.
        feed_partition(c, &mut y, first)?;
        pressure = y[pcol];
    }
    let mut x = [c.feed_composition().to_vec(), c.feed_composition().to_vec()];
    let mut phase = |x: &[f64], branch, p| {
        let s = m
            .state_at_pressure(t, p, x, branch, None, false, false, Default::default())
            .inspect_err(|e| retain_density_failure(first, e))
            .map_err(refused)?;
        if first.is_none() {
            *first = s.first_numerical_failure.clone();
        }
        Ok(s)
    };
    let ln_donor = x[1 - pin].iter().map(|u| u.ln()).collect::<Vec<_>>();
    let mixture_loop = !pure && iterate && can_partition_boundary(c);
    for pass in 0..p::EQUILIBRIUM_START_PRESSURE_PASSES.value as usize {
        let mut gas = phase(&x[v], DensityBranch::Vapor, pressure)?;
        // With one vapor-side feed root both branches can start at the
        // same density (Z_V - Z_L = 0). As in phase_start, move an unseeded
        // pressure iteration inside the observed loop before taking a step.
        if pass == 0
            && mixture_loop
            && gas.density_side() != epcsaft_props::density::DensitySide::Liquid
            && let Some(p) = loop_pressure(m, t, &x[v], &gas)
        {
            pressure = p;
            gas = phase(&x[v], DensityBranch::Vapor, pressure)?;
        }
        let liquid = phase(&x[l], DensityBranch::Liquid, pressure)?;
        let ideal = gas.stable_root_count == Some(1)
            && gas.density_side() == epcsaft_props::density::DensitySide::Liquid;
        let dz = if ideal {
            1.
        } else {
            gas.compressibility_factor
        } - liquid.compressibility_factor;
        if !positive(dz) {
            break;
        }
        let sign = if pin == v { 1. } else { -1. };
        let support = &c.phases()[pin].support;
        let mut ln_k = vec![0.; x[pin].len()];
        for &i in support {
            if x[1 - pin][i] > 0. {
                ln_k[i] = log_phi(&liquid, i)? - if ideal { 0. } else { log_phi(&gas, i)? };
            }
        }
        let next = incipient(&x[1 - pin], &ln_donor, support, &ln_k, sign)?;
        let (p_next, delta) = next.pressure_step(pressure, sign, dz);
        let mut change = delta.abs();
        for (z, old) in next.x.iter().zip(&x[pin]) {
            change = change.max((z - old).abs());
        }
        pressure = p_next;
        if !positive(pressure) {
            break;
        }
        x[pin] = next.x;
        // Do not publish an intermediate pressure if the mixture loop
        // runs out of passes. Both composition and log pressure must settle.
        let settled = change < p::EQUILIBRIUM_START_PRESSURE_STEP.value;
        if ideal || (mixture_loop && !settled) {
            continue;
        }
        for (i, s) in [(v, &gas), (l, &liquid)] {
            let block = &layout.phases()[i];
            for (j, &k) in block.composition.clone().zip(&c.phases()[i].support) {
                y[j] = if i == pin { next.logs[k] } else { ln_donor[k] }
            }
            if !mixture_loop {
                y[block.volume.unwrap()] = (s.molar_density
                    * m.packing_fraction_coefficient(t, &x[i]).map_err(refused)?)
                .ln();
            }
        }
        y[pcol] = pressure;
        if mixture_loop || (pure && settled) {
            // The fugacity pass used the previous pressure and incipient
            // composition. Close both densities at the settled seed.
            partition_densities(c, &mut y, pressure, first)?;
            break;
        }
        if settled {
            break;
        }
    }
    Ok(StartPoint::coordinates(y))
}

use crate::{
    continuation::{compatible, declared, predict, rebuild, solve_linear, swapped, tangent},
    driver::{TopologyEvent, Work},
};
use epcsaft_props::density::{DensityRequest, DensityStart};
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BranchEndCondition {
    LoadingFold,
    VaporMechanicalLimit,
    VaporKindRefused,
}
pub struct BubbleBranchEnd {
    pub condition: BranchEndCondition,
    pub bracket: [f64; 2],
    pub feed: Vec<f64>,
    pub pressure: f64,
}
pub struct FeedIncrement {
    pub result: EquilibriumResult,
    pub branch_end: Option<BubbleBranchEnd>,
    pub branch_failure: Option<DeclaredError>,
}

/// Reconstruct roots from the supplied coordinates, including the side witness
/// used at the end of a vapor-incipient branch.
pub fn density_branches_at(
    c: &CompiledSystem,
    at: &rows::PhasePoint,
    anchors: &[f64],
) -> Result<Option<BranchEndCondition>> {
    let m = c
        .model()
        .helmholtz()
        .ok_or_else(|| refused("density EOS required"))?;
    require(
        (anchors.is_empty() || anchors.len() == c.phases().len())
            && at.phases.len() == c.phases().len(),
        "density anchor layout",
    )?;
    let window = p::DENSITY_ANCHOR_LOG_WINDOW.value;
    let rho = densities(at);
    for kind in [PhaseKind::Liquid, PhaseKind::Vapor] {
        for (i, spec) in c
            .phases()
            .iter()
            .enumerate()
            .filter(|(_, f)| f.kind == kind)
        {
            let f = &at.phases[i];
            let sum = f.composition.iter().sum::<f64>();
            let x = f.composition.iter().map(|v| v / sum).collect::<Vec<_>>();
            let branch = match spec.kind {
                PhaseKind::Liquid => DensityBranch::Liquid,
                PhaseKind::Vapor => DensityBranch::Vapor,
            };
            if kind == PhaseKind::Liquid {
                require(
                    c.phases()
                        .iter()
                        .zip(&at.phases)
                        .all(|(p, g)| p.kind != PhaseKind::Vapor || f.eta > g.eta),
                    "inverted packing order",
                )?
            }
            let slope = m
                .state(at.temperature, rho[i], &x, false, Default::default())
                .map_err(refused)?
                .pressure_density_derivative;
            if kind == PhaseKind::Vapor && slope.is_finite() && slope <= 0. {
                return Ok(Some(BranchEndCondition::VaporMechanicalLimit));
            }
            require(positive(slope), "unstable mechanical branch")?;
            let root = m
                .density_root(
                    at.temperature,
                    f.pressure,
                    &x,
                    DensityRequest {
                        branch,
                        start: anchors
                            .get(i)
                            .copied()
                            .map_or(DensityStart::Automatic, DensityStart::Anchor),
                        ..Default::default()
                    },
                )
                .map_err(refused)?;
            if anchors.is_empty()
                && let Some(reason) = root.density_loop.density_reference_refusal(
                    root.branch,
                    root.molar_density,
                    branch,
                )
            {
                if kind == PhaseKind::Vapor && root.density_loop.outer(branch).is_some() {
                    return Ok(Some(BranchEndCondition::VaporKindRefused));
                }
                return Err(refused(reason));
            }
            let anchor = anchors.get(i).copied().unwrap_or(root.molar_density);
            require(
                root.convergence
                    .criterion
                    .is_some_and(|t| root.convergence.residual <= t.value)
                    && (rho[i] / anchor).ln().abs() <= window
                    && (root.molar_density / anchor).ln().abs() <= window,
                "density outside branch window",
            )?
        }
    }
    Ok(None)
}

struct Sample {
    at: rows::PhasePoint,
    motion: Vec<f64>,
    lambda: f64,
    witness: Option<BranchEndCondition>,
}
fn branch_sample(
    c: &CompiledSystem,
    mut y: Vec<f64>,
    v: usize,
    lambda: f64,
    initial: bool,
    w: &mut DriverLimits,
) -> Result<Sample> {
    let n = y.len();
    let block = &c.layout().phases()[v];
    let last = n - 1;
    let evaluate = |y: &[f64], w: &mut DriverLimits| -> Result<_> {
        if w.exhausted() {
            return Err(DeclaredError::Budget(None));
        }
        w.charge(Work {
            evaluations: 1,
            ..Default::default()
        });
        let at = rows::prepare_point(c, y, Default::default())?;
        let mut residual = rows::evaluate_at(c, &at)?.values;
        residual[last] = -at.phases[v].volume.ln() - lambda;
        Ok((at, residual))
    };
    let norm = |x: &[f64]| x.iter().map(|v| v.abs()).fold(0., f64::max);
    let (mut at, mut f) = evaluate(&y, w)?;
    let predicted = densities(&at);
    loop {
        let error = norm(&f);
        let done = error.max(norm(&rows::classified_residuals(c, &at, &f)))
            <= c.inputs().policy.tolerances.row;
        require(done || !initial, "unqualified branch seed")?;
        let mut j = rows::jacobian_at(c, &at, false)?;
        let row = &mut j[last * n..];
        row.fill(0.);
        row[block.volume.unwrap()] = 1.;
        for k in block.composition.clone() {
            let mut basis = vec![0.; n];
            basis[k] = 1.;
            let s = rows::evaluate_row_series(
                c,
                &at,
                &[y.clone(), basis],
                &vec![0.; rows::control_width(c)],
            )?;
            if let Some((_, e)) = s.unavailable {
                return Err(e);
            }
            row[k] = -s.phase[1][v][1] / at.phases[v].volume;
        }
        let mut rhs = f.iter().map(|v| -v).collect::<Vec<_>>();
        if done {
            rhs.fill(0.);
            rhs[last] = 1.
        }
        let motion = solve_linear(j, &rhs)?;
        if done {
            require(
                driver::check_topology(c, &y)? == TopologyEvent::None
                    && densities(&at).iter().zip(&predicted).all(|(r, pred)| {
                        (r / pred).ln().abs() <= p::DENSITY_ANCHOR_LOG_WINDOW.value
                    }),
                "branch topology or density changed",
            )?;
            let witness = if initial {
                None
            } else {
                density_branches_at(c, &at, &[])?
            };
            return Ok(Sample {
                at,
                motion,
                lambda,
                witness,
            });
        }
        w.charge(Work {
            iterations: 1,
            ..Default::default()
        });
        let mut accepted = false;
        for damping in [1., 0.5, 0.25, 0.125] {
            let trial = predict(&at, &motion, damping, vec![]).coordinates;
            if let Ok((next, residual)) = evaluate(&trial, w)
                && norm(&residual) < error
            {
                at = next;
                y = trial;
                f = residual;
                accepted = true;
                break;
            }
        }
        require(accepted, "vapor density correction did not contract")?
    }
}
fn classify_end(
    source: &CompiledSystem,
    target: &CompiledSystem,
    at: &rows::PhasePoint,
    i: usize,
    v: usize,
    w: &mut DriverLimits,
) -> Result<Option<BubbleBranchEnd>> {
    let (lo, hi) = (source.n_feed()[i], target.n_feed()[i]);
    if !positive(lo) {
        return Ok(None);
    }
    let mut a = declared(source).clone();
    a.feed.kind = FeedKind::Amounts;
    a.feed.values = source.n_feed().to_vec();
    a.feed.solvent.clear();
    let mut initial = a.feed.values.clone();
    initial[i] = 0.;
    let mut direction = vec![0.; initial.len()];
    direction[i] = 1.;
    a.loading = Some(AffineLoading {
        initial,
        direction,
        lower: lo,
        upper: hi,
        seed: lo,
        pressure_pa: at.pressure,
    });
    let c = rebuild(source, source.model(), a)?;
    let j = c.layout().column(Coordinate::Loading).unwrap();
    let mut y = at.point.clone();
    y.insert(j, lo);
    let mut left = branch_sample(&c, y, v, densities(at)[v].ln(), true, w)?;
    if left.motion[j] == 0. {
        return Ok(None);
    }
    let sign = left.motion[j].signum();
    let resolution = p::DENSITY_ANCHOR_LOG_WINDOW.value / 4.;
    let mut upper = None;
    while !w.exhausted() {
        let delta = upper.map_or(sign * 0.05, |u: f64| (u - left.lambda) / 2.);
        let lambda = left.lambda + delta;
        if lambda == left.lambda || upper == Some(lambda) {
            return Ok(None);
        }
        let mut y = predict(&left.at, &left.motion, delta, vec![]).coordinates;
        y[j] = y[j].clamp(lo, hi);
        match branch_sample(&c, y, v, lambda, false, w) {
            Ok(right) if right.at.point[j] < hi && !swapped(&left.at, &right.at) => {
                let directed = sign * right.motion[j];
                let admitted = right.witness.is_none();
                if admitted && directed > 0. {
                    left = right;
                    continue;
                }
                if delta.abs() <= resolution
                    && ((admitted && directed < 0.) || (!admitted && directed > 0.))
                {
                    let bracket = [left.at.point[j], right.at.point[j]];
                    let estimate = if admitted && bracket[1] > bracket[0] {
                        &right
                    } else {
                        &left
                    };
                    let variation = delta.abs() * (left.motion[j].abs() + right.motion[j].abs());
                    if admitted && estimate.at.point[j] + variation >= hi {
                        return Ok(None);
                    }
                    return Ok(Some(BubbleBranchEnd {
                        condition: right.witness.unwrap_or(BranchEndCondition::LoadingFold),
                        bracket,
                        feed: estimate.at.feed.clone(),
                        pressure: estimate.at.pressure,
                    }));
                }
            }
            Err(e @ DeclaredError::Budget(_)) => return Err(e),
            Err(e) if delta.abs() <= resolution => return Err(e),
            _ if delta.abs() <= resolution => return Ok(None),
            _ => {}
        }
        upper = Some(lambda)
    }
    Err(DeclaredError::Budget(None))
}
pub fn solve_from_feed_increment(
    b: &mut dyn NlpBackend,
    target: &CompiledSystem,
    seed: &EquilibriumResult,
    w: &mut DriverLimits,
) -> Result<FeedIncrement> {
    let source = &seed.compiled;
    require(
        !source.augmented() && !target.augmented(),
        "feed increment excludes open or compartment declarations",
    )?;
    let mut a = declared(source).clone();
    a.feed = declared(target).feed.clone();
    require(
        seed.success
            && seed.clamped_species.is_empty()
            && compatible(source, target)
            && &a == declared(target)
            && a.loading.is_none()
            && source.phases().len() == 2
            && !a.specification.temperature.is_free()
            && a.specification.pressure.is_free()
            && source
                .model()
                .helmholtz()
                .zip(target.model().helmholtz())
                .is_some_and(|(m, n)| {
                    m.parameters() == n.parameters()
                        && m.active_parameters() == n.active_parameters()
                }),
        "feed increment requires the same bubble declaration",
    )?;
    let v = source
        .phases()
        .iter()
        .position(|f| f.kind == PhaseKind::Vapor && f.amount == AmountKind::Pinned(0.))
        .ok_or_else(|| refused("incipient vapor required"))?;
    let mut changes = source
        .n_feed()
        .iter()
        .zip(target.n_feed())
        .enumerate()
        .filter(|(_, (x, y))| x != y);
    let Some((i, (x, y))) = changes.next() else {
        return Err(refused("missing feed increment"));
    };
    require(
        changes.next().is_none() && y > x && a.species[i].charge == 0,
        "one positive neutral increment required",
    )?;
    let at = rows::prepare_point(source, seed.coordinates(), Default::default())?;
    require(
        rows::classified_residual_norm(source, &at.point)? <= a.policy.tolerances.row
            && driver::check_topology(source, &at.point)? == TopologyEvent::None
            && density_branches_at(source, &at, &[])?.is_none(),
        "source branch refused",
    )?;
    let mut d = vec![0.; rows::control_width(source)];
    d[i + 2] = y - x;
    let motion = tangent(source, &at, &d, &[])?;
    let result = correct(b, target, &predict(&at, &motion, 1., vec![]), w)?;
    let mut out = FeedIncrement {
        result,
        branch_end: None,
        branch_failure: None,
    };
    if !out.result.success && out.result.topology_event == TopologyEvent::None {
        match classify_end(source, target, &at, i, v, w) {
            Ok(end) => out.branch_end = end,
            Err(e @ DeclaredError::DriverDefect(_)) => return Err(e),
            Err(e) => out.branch_failure = Some(e),
        }
    }
    Ok(out)
}

/// Use a TP auxiliary solve or a pure coexistence cell to seed PH, PS and
/// volume flashes. The auxiliary iteration allowance is part of the caller's.
pub fn caloric_start(
    b: &mut dyn NlpBackend,
    c: &CompiledSystem,
    w: &mut DriverLimits,
) -> Result<StartPoint> {
    use crate::{
        compile::compile_declared,
        declared::{DeclaredProblem, DeclaredTopology},
    };
    use epcsaft_props::PropertyObservable as O;
    let targets = &c.inputs().specification.targets;
    let Some(&(kind, value)) = targets
        .iter()
        .find(|(k, _)| *k == TargetKind::Volume)
        .or(targets.first())
    else {
        return boundary_start(c);
    };
    let target = value.extensive(c.feed_total())?;
    if kind == TargetKind::Volume && c.phases().len() == 1 {
        return boundary_start(c);
    }
    let m = c
        .model()
        .helmholtz()
        .ok_or_else(|| refused("caloric start requires EOS"))?;
    let pure = c.n_feed().len() == 1 && c.phases().len() == 2;
    if !pure && c.phases().len() > c.rank() {
        return boundary_start(c);
    }
    let mut a = declared(c).clone();
    let mut phases = c.phases().to_vec();
    a.specification.targets.clear();
    if pure {
        phases[1].amount = AmountKind::Pinned(0.);
        if a.specification.pressure.is_free() {
            a.specification.temperature = Intensive::Fixed(c.seed_temperature())
        }
    } else {
        a.specification.temperature = Intensive::Fixed(c.seed_temperature());
        a.specification.pressure = Intensive::Fixed(c.seed_pressure())
    }
    let topology = DeclaredTopology::new(phases.remove(0), phases)?;
    let aux = compile_declared(
        c.model(),
        &DeclaredProblem::new(topology, a)?.with_solid_calorics(c.solid_calorics().to_vec())?,
    )?;
    let start = boundary_start(&aux)?;
    let before = w.consumed.iterations;
    let remaining = w.remaining.iterations;
    w.remaining.iterations = remaining.min(p::EQUILIBRIUM_CALORIC_SEED_ITERATIONS.value as usize);
    let result = correct(b, &aux, &start, w);
    w.remaining.iterations = remaining.saturating_sub(w.consumed.iterations - before);
    let r = result?;
    if !r.success {
        // A failed auxiliary TP split is not a refusal of the caloric
        // declaration. Let the original free-temperature cell start from
        // its own phase guesses, as for an unavailable volume seed.
        if c.inputs().specification.flash_pair() || kind == TargetKind::Volume || !pure {
            return boundary_start(c);
        }
        return Err(r.failure.unwrap_or_else(|| refused("caloric source")));
    }
    let at = r.state.as_ref().unwrap();
    let mut y = c.generic_point()?;
    for (j, &col) in c.layout().columns().iter().enumerate() {
        if let Some(i) = aux.layout().column(col) {
            y[j] = at.point[i]
        } else if col == Coordinate::Pressure {
            y[j] = at.pressure
        } else if col == Coordinate::Temperature {
            y[j] = at.temperature
        }
    }
    let mut values = vec![];
    if !c.solids().is_empty() {
        return Ok(StartPoint::coordinates(y));
    }
    let mut capacity = 0.;
    let mut total = 0.;
    for (phase, f) in at.phases.iter().enumerate() {
        let value = if kind == TargetKind::Volume {
            f.volume
        } else {
            let state = m
                .state(
                    at.temperature,
                    f.molar_density(),
                    &f.normalized_composition()?,
                    true,
                    Default::default(),
                )
                .map_err(refused)?;
            let obs = match kind {
                TargetKind::Entropy => O::TotalEntropy,
                TargetKind::Enthalpy => O::TotalEnthalpy,
                _ => O::TotalInternalEnergy,
            };
            if (!c.reference_diagnostics().is_empty() || !c.inputs().reactions.is_empty())
                && matches!(kind, TargetKind::Enthalpy | TargetKind::Entropy)
            {
                let [h, s, cp, ..] = rows::targets::ideal_calorics(
                    c,
                    &y,
                    &vec![0.; rows::extended_control_width(c)],
                    phase,
                    &at.present,
                    &[],
                    epcsaft_props::actions::PropertyObservable::TotalIsobaricHeatCapacity,
                )?;
                capacity += f.amount
                    * (cp
                        + state
                            .caloric(O::ResidualIsobaricHeatCapacity)
                            .unwrap_or(f64::NAN));
                let (ideal, residual) = if kind == TargetKind::Enthalpy {
                    (h, O::ResidualEnthalpy)
                } else {
                    (s, O::ResidualEntropy)
                };
                ideal
                    + state
                        .caloric(residual)
                        .ok_or_else(|| refused("missing residual caloric value"))?
            } else {
                capacity += f.amount
                    * state
                        .caloric(O::TotalIsobaricHeatCapacity)
                        .unwrap_or(f64::NAN);
                state
                    .caloric(obs)
                    .ok_or_else(|| refused("missing caloric value"))?
            }
        };
        values.push(value);
        total += f.amount * value;
    }
    if pure {
        let split = (target / c.feed_total() - values[0]) / (values[1] - values[0]);
        if !(split > 0. && split < 1.) {
            return Err(DeclaredError::InvalidInput(
                if kind == TargetKind::Volume {
                    "volume target outside declared coexistence interval"
                } else {
                    "caloric target outside declared coexistence interval"
                }
                .into(),
            ));
        }
        for (block, fraction) in c.layout().phases().iter().zip([1. - split, split]) {
            if let Some(i) = block.amount {
                y[i] = c.feed_total() * fraction
            }
        }
    } else if !c.inputs().specification.flash_pair()
        && positive(capacity)
        && matches!(kind, TargetKind::Enthalpy | TargetKind::Entropy)
    {
        let delta = (target - total) / capacity;
        let t = if kind == TargetKind::Entropy {
            at.temperature * delta.exp()
        } else {
            at.temperature + delta
        };
        if positive(t)
            && let Some(j) = c.layout().column(Coordinate::Temperature)
            && (if !c.reference_diagnostics().is_empty() || !c.inputs().reactions.is_empty() {
                let mut proposed = y.clone();
                proposed[j] = t;
                rows::targets::ideal_calorics(
                    c,
                    &proposed,
                    &vec![0.; rows::extended_control_width(c)],
                    0,
                    &at.present,
                    &[],
                    epcsaft_props::actions::PropertyObservable::TotalIsobaricHeatCapacity,
                )
                .is_ok()
            } else {
                m.thermochemistry().is_some_and(|record| {
                    c.phases().iter().flat_map(|f| &f.support).all(|&i| {
                        epcsaft_props::ideal::interval(&record.component_intervals[i], t).is_some()
                    })
                })
            })
        {
            y[j] = t
        }
    }
    Ok(StartPoint::coordinates(y))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        compile::{CompiledModel, compile_declared},
        declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology},
        problem::{
            AmountKind::Free,
            PhaseKind::{Liquid, Vapor},
        },
    };
    #[allow(dead_code)]
    mod gibbs {
        include!("../tests/common/gibbs.rs");
    }

    #[test]
    fn unsplit_extremes_in_either_phase_order() {
        let m = gibbs::model(&[0, 0]);
        let z = [0.5, 0.5];
        for kinds in [[Liquid, Vapor], [Vapor, Liquid]] {
            let phase = |kind| gibbs::phase(kind, Free, &[0, 1]);
            let topology = DeclaredTopology::new(phase(kinds[0]), vec![phase(kinds[1])]).unwrap();
            let c = gibbs::compile(&m, topology, gibbs::inputs(&m, z.to_vec()));
            for a in [[-5637.49, -17322.08], [5000., 15000.]] {
                let mut y = vec![0.; c.layout().columns().len()];
                seed_partition(&c, &mut y, &z, &a, 1., Some(false)).unwrap();
                for (i, block) in c.layout().phases().iter().enumerate() {
                    let logs = &y[block.composition.clone()];
                    let sign = if kinds[i] == Vapor { 1. } else { -1. };
                    assert!(logs.iter().all(|x| x.is_finite()));
                    assert_eq!(logs[0].max(logs[1]), 0.);
                    // Reference the unnormalized log weights. Adding ln(1/2)
                    // rounds at different binary exponents for the two species.
                    let w = a.map(|ratio| sign * ratio - std::f64::consts::LN_2);
                    assert_eq!(logs[0] - logs[1], w[0] - w[1]);
                }
            }
        }
    }

    #[test]
    fn pinned_vapor_keeps_liquid_donor() {
        let m = gibbs::model(&[0, 0]);
        let mut a = gibbs::inputs(&m, vec![0.5, 0.5]);
        a.specification.pressure = Intensive::Free(Some(1e5));
        let c = gibbs::compile(&m, gibbs::vle(2, AmountKind::Pinned(0.)), a);
        let mut y = vec![0.5_f64.ln(); c.layout().columns().len()];
        seed_partition(&c, &mut y, &[0.5, 0.5], &[-1000., -2000.], 1., Some(true)).unwrap();
        assert_eq!(partition_composition(&c, &y, 0), [0.5, 0.5]);
        assert_eq!(partition_composition(&c, &y, 1), [1., 0.]);
    }

    #[test]
    fn mixed_split_ignores_spectator_and_retains_both_traces() {
        let z = [0.5, 0.5, 0.];
        let a = [1000., -1000., f64::NEG_INFINITY];
        let k = a.map(f64::exp);
        let beta = vapor_fraction(&z, &a, &k).unwrap();
        assert!((beta - 0.5).abs() <= 1e-15);
        for vapor in [true, false] {
            let logs = phase_logs(&z, &a, &k, &[0, 1], Some(beta), vapor, false).unwrap();
            assert_eq!(logs[usize::from(vapor)], -1000.);
            assert_eq!(logs[usize::from(!vapor)], 0.);
        }
    }

    #[test]
    fn confined_reacting_split_retains_linear_rounding() {
        let z = [0.5, 0.5];
        let a = [4_f64.ln(), f64::NEG_INFINITY];
        let k = a.map(f64::exp);
        let beta = vapor_fraction(&z, &a, &k).unwrap();
        assert!((beta - 1. / 3.).abs() <= 1e-15);
        let l = phase_logs(&z, &a, &k, &[0, 1], Some(beta), false, true).unwrap();
        let v = phase_logs(&z, &a, &k, &[0], Some(beta), true, true).unwrap();
        assert_eq!(v, [0.]);
        // Original binary64 balance and phase normalization for K=(4,0).
        let (mut lo, mut hi) = (0_f64, 1_f64);
        for _ in 0..f64::MANTISSA_DIGITS {
            let b = (lo + hi) / 2.;
            if 1.5 / (1. - b + b * 4.) - 0.5 / (1. - b) > 0. {
                lo = b;
            } else {
                hi = b;
            }
        }
        let b = (lo + hi) / 2.;
        assert_eq!(beta.to_bits(), b.to_bits());
        let u = [0.5 / (1. - b + b * 4.), 0.5 / (1. - b)];
        for i in 0..2 {
            assert!((l[i].exp() - [0.25, 0.75][i]).abs() <= f64::EPSILON);
            assert_eq!(l[i].to_bits(), (u[i] / (u[0] + u[1])).ln().to_bits());
        }
    }

    #[test]
    fn reactive_product_uses_full_inventory_before_restricting_support() {
        let a = [-1000., -1000., 0.];
        let logs = phase_logs(
            &[0.25, 0.75, 0.],
            &a,
            &a.map(f64::exp),
            &[0, 2],
            None,
            true,
            true,
        )
        .unwrap();
        // Global share 1/4 versus product seed 1/2.
        assert!((logs[0].exp() - 1. / 3.).abs() < 1e-13);
        assert!((logs[1].exp() - 2. / 3.).abs() < 1e-13);
    }

    #[test]
    fn bubble_recovers_underflowed_donor_from_its_coordinate() {
        let p = bubble_pressure(2., &[0., 1.], &[0, 1], &[-1000., 0.], &[1000., 0.]).unwrap();
        assert_eq!(p, 4.);
    }

    #[test]
    fn two_vapor_substitutions_exclude_confined_species() {
        let x = [0.25_f64, 0.5, 0.25];
        for a in [[1000., 2000., 1000.], [-1000., 2000., -1000.]] {
            let gas = incipient(&x, &x.map(f64::ln), &[0, 2], &a, 1.).unwrap();
            assert_eq!(gas.x, [0.5, 0., 0.5]);
        }
    }

    #[test]
    fn bubble_and_dew_refresh_logs_after_extreme_step() {
        let z = [0.5_f64; 2];
        for s in [1., -1.] {
            let pass = |a: [f64; 2]| incipient(&z, &z.map(f64::ln), &[0, 1], &a, s).unwrap();
            let extreme = pass([1000., -1000.]);
            let (p, delta) = extreme.pressure_step(1., s, 1000.);
            assert_eq!(delta, s * (1000. + z[0].ln()) / 1000.);
            assert_eq!(p, delta.exp());
            assert_eq!(extreme.logs[usize::from(s > 0.)], -2000.);
            let ordinary = pass([0., 0.]);
            assert_eq!(ordinary.logs, z.map(f64::ln));
        }
    }
}
