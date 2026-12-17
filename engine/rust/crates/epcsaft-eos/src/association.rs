//! Wertheim association. Densities denoted by r are particle densities in Å⁻³.
//! All derivatives are implicit actions at the accepted binary64 center.
use crate::{
    association_plan::{self, Action, Plan},
    geometry::{self, Geometry, Mode},
    hard_chain::contact_departure,
};
use epcsaft_core::{
    Base, Failure, Parameters, Scalar, WiderFloat,
    convergence::{
        self, ConditioningObservation, Convergence, NumericalRank, ResidualHistory, Stop, WorkLimit,
    },
    implicit::{self, Lanes},
    linear_error::compensated_defect,
    numerical_policy::*,
    parameters::{
        ASSOCIATION_GEOMETRIC_MEAN_EDGE, ASSOCIATION_ION_PAIR_EDGE, AssociationRuleKind as Rule,
        AssociationVolumeScale, FixedParameters, TemperatureLaw,
    },
};
use std::sync::Arc;

pub trait SiteBase: Base {
    fn binary(self) -> Result<f64, Failure>;
}
impl SiteBase for f64 {
    fn binary(self) -> Result<f64, Failure> {
        Ok(self)
    }
}
impl SiteBase for WiderFloat {
    fn binary(self) -> Result<f64, Failure> {
        self.checked_f64()
    }
}

#[derive(Clone, Debug)]
pub struct Edge<S> {
    pub slot: usize,
    h: S,
    second: Option<S>,
    factor: S,
    size: S,
    volume: S,
}

#[derive(Clone, Debug)]
pub struct Products<S> {
    pub q: Vec<S>,
    pub residuals: Vec<S>,
}
impl<S> Default for Products<S> {
    fn default() -> Self {
        Self {
            q: vec![],
            residuals: vec![],
        }
    }
}
#[derive(Default, Clone, Debug)]
pub struct Diagnostics {
    pub record: Convergence,
    pub first: Option<Convergence>,
    pub refinement: Option<Convergence>,
    pub accepted: Option<Action>,
    pub worst: Defect,
    pub available_order: usize,
    pub partial_attempts: usize,
    pub full_attempts: usize,
    pub substitutions: usize,
}
#[derive(Default, Clone, Debug)]
pub struct Defect {
    pub normalized: f64,
    pub scale: f64,
    pub lane: usize,
    pub row: usize,
}

pub struct AssociationWorkspace<S> {
    /// Resolved site tolerance for energy and implicit derivative evaluations.
    pub criterion: Option<Tolerance>,
    pub edges: Vec<Edge<S>>,
    energy: Vec<S>,
    volume: Vec<S>,
    pub delta: Vec<S>,
    pub sites: Vec<S>,
    pub products: Products<S>,
    pub diagnostics: Diagnostics,
    pub jacobian: Option<Factor>,
    spare: Option<Factor>,
    center_x: Vec<f64>,
    center_delta: Vec<f64>,
    residual: Vec<S>,
    permutation: Vec<f64>,
    first_forcing: Vec<f64>,
    forcing_scales: Vec<f64>,
    k: Vec<f64>,
    matrix: Vec<f64>,
    current: Products<f64>,
    trial: Products<f64>,
    history: ResidualHistory,
    iterate: Vec<f64>,
    next: Vec<f64>,
    rhs: Vec<f64>,
    step: Vec<f64>,
}
pub type Work<S> = AssociationWorkspace<S>;
impl<S> Default for Work<S> {
    fn default() -> Self {
        Self {
            criterion: None,
            edges: vec![],
            energy: vec![],
            volume: vec![],
            delta: vec![],
            sites: vec![],
            products: Products::default(),
            diagnostics: Diagnostics::default(),
            jacobian: None,
            spare: None,
            center_x: vec![],
            center_delta: vec![],
            residual: vec![],
            permutation: vec![],
            first_forcing: vec![],
            forcing_scales: vec![],
            k: vec![],
            matrix: vec![],
            current: Products::default(),
            trial: Products::default(),
            history: ResidualHistory::default(),
            iterate: vec![],
            next: vec![],
            rhs: vec![],
            step: vec![],
        }
    }
}
#[derive(Debug)]
pub struct AssociationResult<S> {
    pub sites: Vec<S>,
    pub products: Products<S>,
    pub delta: Vec<S>,
    pub energy: S,
    pub diagnostics: Diagnostics,
}

pub fn edges<S: Scalar>(
    t: S,
    p: &Parameters<S>,
    g: &Geometry<S>,
    work: &mut Work<S>,
) -> Result<(), Failure> {
    let n = p.site_count();
    let f = &p.fixed;
    let rows = geometry::segment_view(p);
    work.edges.clear();
    if n == 0 {
        return Ok(());
    }
    if [
        f.association_active.len(),
        p.association_energy_over_k.len(),
        p.association_volume.len(),
    ]
    .iter()
    .any(|&len| len != n * n)
    {
        return Err(Failure::Shape("association slots"));
    }
    let (e, v) = (&mut work.energy, &mut work.volume);
    e.clone_from(&p.association_energy_over_k);
    v.clone_from(&p.association_volume);
    let half = S::from_f64(0.5);
    let diameter = f.association_volume_scale == AssociationVolumeScale::DiameterCubed;
    for a in 0..n {
        for b in a..n {
            let k = a * n + b;
            for (target, values) in [
                (TemperatureLaw::AssociationEnergyOverK, &mut *e),
                (TemperatureLaw::AssociationVolume, &mut *v),
            ] {
                if let Some(value) = geometry::law_value(target, k, n, &g.laws, p, t)? {
                    values[k] = value;
                    values[b * n + a] = value;
                }
            }
        }
    }
    let domain = |slot: usize| {
        Failure::Domain(format!(
            "association pair ({},{}) at T={:?}",
            slot / n,
            slot % n,
            t.center()
        ))
    };
    for rule in &f.association_thermal_rule {
        let [k, m, a, b] =
            [rule.edge, rule.mirror, rule.first_self, rule.second_self].map(|i| i as usize);
        if k >= n * n || m >= n * n || a >= n * n || (rule.kind != Rule::Induced && b >= n * n) {
            return Err(Failure::Shape("association rule"));
        }
        if rule.kind == Rule::GeometricMeanStrength {
            let self_factor = |s: usize| -> Result<(S, S), Failure> {
                if [e[s], v[s]]
                    .iter()
                    .any(|z| !z.is_finite() || z.center() <= S::Real::ZERO)
                {
                    return Err(domain(s));
                }
                let i = rows.site(s / n);
                let size = if diameter { g.d[i] } else { g.sigma[i] };
                Ok((
                    half * g.d[i],
                    (v[s] * size * size * size * (e[s] / t).expm1()).sqrt(),
                ))
            };
            let (h, l) = self_factor(a)?;
            let (h2, r) = self_factor(b)?;
            for slot in [k, m] {
                work.edges.push(Edge {
                    slot,
                    h,
                    second: Some(h2),
                    factor: l * r,
                    size: S::ONE,
                    volume: S::ONE,
                });
            }
            continue;
        }
        let induced = rule.kind == Rule::Induced;
        let source = if induced {
            rule.volume_source as usize
        } else {
            b
        };
        if source >= v.len() {
            return Err(Failure::Shape("association volume source"));
        }
        let mut energy = half * if induced { e[a] } else { e[a] + e[b] };
        let mut volume = if induced && a == source {
            v[a]
        } else {
            (v[a] * v[source]).sqrt()
        };
        if induced && diameter {
            let (i, j) = (rows.site(k / n), rows.site(k % n));
            let ratio = (g.sigma[i] * g.sigma[j]).sqrt() / (half * (g.sigma[i] + g.sigma[j]));
            volume *= ratio * ratio * ratio;
        }
        for (value, law) in [
            (&mut energy, rule.energy_correction),
            (&mut volume, rule.volume_correction),
        ] {
            if law >= 0 {
                *value *= S::ONE
                    - *g.laws
                        .get(law as usize)
                        .ok_or(Failure::Shape("association correction"))?;
            }
            if !value.is_finite() || value.center() < S::Real::ZERO {
                return Err(domain(k));
            }
        }
        for slot in [k, m] {
            e[slot] = energy;
            v[slot] = volume;
        }
    }
    for (slot, &mask) in f.association_active.iter().enumerate() {
        if mask == 0 || mask == ASSOCIATION_GEOMETRIC_MEAN_EDGE {
            continue;
        }
        let (i, j) = (rows.site(slot / n), rows.site(slot % n));
        let h = g.d[i] * g.d[j] / (g.d[i] + g.d[j]);
        let (factor, size) = if mask == ASSOCIATION_ION_PAIR_EDGE {
            (S::ZERO, S::ZERO)
        } else {
            let size = if diameter {
                half * (g.d[i] + g.d[j])
            } else {
                let mean = if mask == 2 {
                    (g.sigma[i] * g.sigma[j]).sqrt()
                } else {
                    half * (g.sigma[i] + g.sigma[j])
                };
                let correction = if let Some(groups) = &f.groups {
                    S::from_f64(groups.pair(i, j).l)
                } else {
                    geometry::pair_correction(TemperatureLaw::Lij, i, j, t, p, &g.laws)?
                };
                mean * (S::ONE - correction)
            };
            ((e[slot] / t).exp() - S::ONE, size)
        };
        work.edges.push(Edge {
            slot,
            h,
            second: None,
            factor,
            size,
            volume: v[slot],
        });
    }
    Ok(())
}
pub fn delta<S: Scalar>(
    p: &Parameters<S>,
    g: &Geometry<S>,
    edges: &[Edge<S>],
    mut ion_strength: impl FnMut(usize, S) -> Result<S, Failure>,
    out: &mut Vec<S>,
) -> Result<(), Failure> {
    out.clear();
    out.resize(p.site_count().pow(2), S::ZERO);
    let contact = |h| S::ONE + contact_departure(h, g.zeta[2], g.eta);
    for e in edges {
        let c = contact(e.h);
        out[e.slot] = if p.fixed.association_active[e.slot] == ASSOCIATION_ION_PAIR_EDGE {
            ion_strength(e.slot, c)?
        } else if let Some(h) = e.second {
            (c * contact(h)).sqrt() * e.factor
        } else {
            c * e.factor * e.size * e.size * e.size * e.volume
        };
    }
    Ok(())
}
fn weight<S: Scalar>(x: &[S], p: &FixedParameters, a: usize) -> S {
    x[p.site_component[a] as usize] * S::from_f64(p.site_multiplicity[a] as f64)
}
pub fn products<S: Scalar>(
    r: S,
    x: &[S],
    p: &FixedParameters,
    sites: &[S],
    delta: &[S],
    out: &mut Products<S>,
) {
    let n = sites.len();
    out.q.resize(n, S::ZERO);
    out.residuals.resize(n, S::ZERO);
    for (a, &s) in sites.iter().enumerate() {
        let mut bonded = S::ZERO;
        for (b, &y) in sites.iter().enumerate() {
            bonded += weight(x, p, b) * y * delta[a * n + b];
        }
        out.q[a] = bonded * r;
        out.residuals[a] = s * (S::ONE + out.q[a]) - S::ONE;
    }
}
fn beta<S: Scalar>(p: &FixedParameters, a: usize, weights: [S; 2]) -> S {
    match p.site_pathway.get(a) {
        None | Some(0) => S::ONE,
        Some(&k) => weights[k as usize - 1],
    }
}
fn corrected(p: &FixedParameters, a: usize) -> bool {
    p.site_correction.get(a).is_some_and(|&k| k != 0)
}
pub fn energy<S: Scalar>(
    x: &[S],
    p: &FixedParameters,
    sites: &[S],
    products: &Products<S>,
    weights: [S; 2],
) -> S {
    let mut sum = S::ZERO;
    for (a, &y) in sites.iter().enumerate() {
        let (q, f) = (products.q[a], products.residuals[a]);
        let mut term = weight(x, p, a) * (-q.log1p() + y * q * S::from_f64(0.5) + (f.log1p() - f));
        if corrected(p, a) {
            term -= y * term;
        }
        sum += term * beta(p, a, weights);
    }
    sum
}
pub fn site_gradient<S: Scalar>(
    total: S,
    r: S,
    x: &[S],
    p: &FixedParameters,
    sites: &[S],
    delta: &[S],
    weights: [S; 2],
) -> Vec<S> {
    let mut rows = Products::default();
    products(r, x, p, sites, delta, &mut rows);
    let mut grad = vec![S::ZERO; sites.len()];
    for (a, &y) in sites.iter().enumerate() {
        let (q, f) = (rows.q[a], rows.residuals[a]);
        let scale = beta(p, a, weights) * total * weight(x, p, a);
        grad[a] -= scale * f / y;
        if corrected(p, a) {
            grad[a] -= scale * (-q.log1p() + y * q + f.log1p() - S::from_f64(2.) * f);
            for (b, item) in grad.iter_mut().enumerate() {
                *item += scale
                    * y
                    * y
                    * S::from_f64(0.5)
                    * r
                    * weight(x, p, b)
                    * delta[a * sites.len() + b];
            }
        }
    }
    grad
}

#[derive(Default, Debug)]
struct Lu {
    values: Vec<f64>,
    rows: Vec<usize>,
    cols: Vec<usize>,
    rank: usize,
    ratio: f64,
    threshold: f64,
}
impl Lu {
    fn refactor(self, matrix: &[f64], n: usize, full: bool, threshold: f64) -> Self {
        let Self {
            mut values,
            mut rows,
            mut cols,
            ..
        } = self;
        values.clear();
        values.extend_from_slice(matrix);
        rows.clear();
        rows.extend(0..n);
        cols.clone_from(&rows);
        // Eigen's full pivot search breaks ties in column-major order.
        for k in 0..n {
            let (mut i, mut j) = (k, k);
            for col in k..if full { n } else { k + 1 } {
                for row in k..n {
                    if values[row * n + col].abs() > values[i * n + j].abs() {
                        (i, j) = (row, col);
                    }
                }
            }
            if values[i * n + j] == 0. {
                break;
            }
            rows.swap(k, i);
            cols.swap(k, j);
            for a in 0..n {
                values.swap(k * n + a, i * n + a);
            }
            for a in 0..n {
                values.swap(a * n + k, a * n + j);
            }
            for a in k + 1..n {
                values[a * n + k] /= values[k * n + k];
                for b in k + 1..n {
                    values[a * n + b] -= values[a * n + k] * values[k * n + b];
                }
            }
        }
        let pivots = || (0..n).map(|a| values[a * n + a].abs());
        let max = pivots().fold(0., f64::max);
        let min = pivots().fold(f64::INFINITY, f64::min);
        let rank = pivots().filter(|&v| v > threshold * max).count();
        let ratio = if n == 0 { 1. } else { max / min };
        Self {
            values,
            rows,
            cols,
            rank,
            ratio,
            threshold,
        }
    }
    fn admitted(&self) -> bool {
        let n = self.rows.len();
        if n == 0 {
            return true;
        }
        let pivots = || (0..n).map(|a| self.values[a * n + a].abs());
        let max = pivots().fold(0., f64::max);
        self.rank == n
            && max.is_finite()
            && max > 0.
            && pivots().all(|v| v > ASSOCIATION_JACOBIAN_CONDITION.value * max)
    }
    fn solve_into(&self, rhs: &[f64], transpose: bool, out: &mut [f64], y: &mut [f64]) {
        let n = self.rows.len();
        let (src, dst) = if transpose {
            (&self.cols, &self.rows)
        } else {
            (&self.rows, &self.cols)
        };
        let at = |i: usize, j: usize| self.values[if transpose { j * n + i } else { i * n + j }];
        for (v, &a) in y.iter_mut().zip(src) {
            *v = rhs[a];
        }
        for i in 0..n {
            for j in 0..i {
                let delta = at(i, j) * y[j];
                y[i] -= delta;
            }
            if transpose {
                y[i] /= at(i, i);
            }
        }
        for i in (0..n).rev() {
            for j in i + 1..n {
                let delta = at(i, j) * y[j];
                y[i] -= delta;
            }
            if !transpose {
                y[i] /= at(i, i);
            }
        }
        for (i, &a) in dst.iter().enumerate() {
            out[a] = y[i];
        }
    }
}

#[derive(Debug, Default)]
pub struct Factor {
    supported: Lu,
    present: Vec<usize>,
    absent: Vec<usize>,
    coupling: Vec<f64>,
    inverse: Vec<f64>,
    pub amplification: f64,
}
impl Factor {
    pub fn solve(&self, rhs: &[f64]) -> Vec<f64> {
        self.apply(rhs, false)
    }
    pub fn solve_transpose(&self, rhs: &[f64]) -> Vec<f64> {
        self.apply(rhs, true)
    }
    fn apply(&self, rhs: &[f64], transpose: bool) -> Vec<f64> {
        let mut out = vec![0.; rhs.len()];
        self.apply_into(rhs, transpose, &mut out, &mut vec![0.; rhs.len()]);
        out
    }
    fn apply_into(&self, rhs: &[f64], transpose: bool, out: &mut [f64], scratch: &mut [f64]) {
        if self.absent.is_empty() {
            self.supported.solve_into(rhs, transpose, out, scratch);
            return;
        }
        let m = self.present.len();
        let mut stack = [0.; 32];
        let mut large;
        let block = if let Some(slice) = stack.get_mut(..2 * m) {
            slice
        } else {
            large = vec![0.; 2 * m];
            &mut large
        };
        let (b, y) = block.split_at_mut(m);
        for (v, &i) in b.iter_mut().zip(&self.present) {
            *v = rhs[i];
        }
        if transpose {
            for (i, &a) in self.absent.iter().enumerate() {
                out[a] = self.inverse[i] * rhs[a];
                for (j, v) in b.iter_mut().enumerate() {
                    *v -= self.coupling[i * m + j] * out[a];
                }
            }
        }
        self.supported.solve_into(b, transpose, y, scratch);
        for (j, &a) in self.present.iter().enumerate() {
            out[a] = y[j];
        }
        if !transpose {
            for (i, &a) in self.absent.iter().enumerate() {
                let mut v = rhs[a];
                for (j, &z) in y.iter().enumerate() {
                    v -= self.coupling[i * m + j] * z;
                }
                out[a] = self.inverse[i] * v;
            }
        }
    }
}
#[derive(Clone, Copy)]
pub struct Inputs<'a, S> {
    pub t: S,
    pub rho: S,
    pub r: S,
    pub eta: S,
    pub mode: Mode,
    pub x: &'a [S],
    pub p: &'a FixedParameters,
    pub delta: &'a [S],
}
pub type Center<'a> = Inputs<'a, f64>;
impl<'a, S: Scalar> Inputs<'a, S> {
    pub fn new(g: &'a Geometry<S>, p: &'a FixedParameters, delta: &'a [S]) -> Self {
        Self {
            t: g.t,
            rho: g.rho,
            r: g.r,
            eta: g.eta,
            mode: g.mode,
            x: &g.x,
            p,
            delta,
        }
    }
    fn rows(&self, sites: &[S], out: &mut Products<S>) {
        products(self.r, self.x, self.p, sites, self.delta, out)
    }
    fn matrix(&self, sites: &[S], q: &[S], out: &mut Vec<S::Real>) {
        let n = sites.len();
        out.resize(n * n, S::Real::ZERO);
        for (a, &y) in sites.iter().enumerate() {
            for b in 0..n {
                out[a * n + b] = y.center()
                    * self.r.center()
                    * self.x[self.p.site_component[b] as usize].center()
                    * S::Real::from_f64(self.p.site_multiplicity[b] as f64)
                    * self.delta[a * n + b].center();
            }
            out[a * n + a] += S::Real::ONE + q[a].center();
        }
    }
}
impl Center<'_> {
    fn validate(&self) -> Result<(), Failure> {
        let n = self.p.site_component.len();
        if !self.eta.is_finite()
            || self.eta >= CLOSE_PACKING_FRACTION.value
            || !self.rho.is_finite()
            || self.rho < 0.
            || (self.mode == Mode::Physical && self.rho == 0.)
            || !self.t.is_finite()
            || self.t <= 0.
        {
            return Err(Failure::Domain(
                "association state outside fluid domain".into(),
            ));
        }
        if self.delta.len() != n * n
            || self.p.site_multiplicity.len() != n
            || self
                .p
                .site_component
                .iter()
                .any(|&i| i as usize >= self.x.len())
        {
            return Err(Failure::Shape("mass action dimensions"));
        }
        Ok(())
    }
    fn refusal(&self, lu: &Lu, point: &[f64], iteration: usize, residual: f64) -> Convergence {
        let mut rank = NumericalRank {
            basis: "mass_action_site_fractions".into(),
            dimension: point.len(),
            rank: lu.rank,
            threshold: lu.threshold,
            ..Default::default()
        };
        let mut controls = vec![self.t, self.rho];
        controls.extend(self.x);
        convergence::observe_conditioning(
            &mut rank,
            ConditioningObservation {
                operation: "association".into(),
                norm: "pivot".into(),
                method: "rank/pivot".into(),
                cause: "association_pivot_refusal".into(),
                condition: lu.ratio,
                iteration,
                point_kind: "refused_linearization".into(),
                controls,
                ..Default::default()
            },
            point,
        );
        let (stop, mut cause) = if lu.rank < point.len() {
            (
                Stop::Singular,
                String::from("association Jacobian is singular"),
            )
        } else {
            (
                Stop::IllConditioned,
                String::from("association Jacobian is ill-conditioned"),
            )
        };
        if !self.p.site_ids.is_empty() {
            cause.push_str("; declared association sites: ");
            cause.push_str(&self.p.site_ids.join(", "));
        }
        Convergence {
            stop,
            residual,
            iterations: iteration,
            amplification: Some(lu.ratio),
            rank: Some(Arc::new(rank)),
            cause,
            ..Default::default()
        }
    }
}
impl<S> Work<S> {
    pub(crate) fn clear_factor(&mut self) {
        if let Some(factor) = self.jacobian.take() {
            self.spare = Some(factor);
        }
    }
}
pub fn factor<S>(center: &Center<'_>, sites: &[f64], work: &mut Work<S>) -> Result<(), Failure> {
    work.clear_factor();
    center.validate()?;
    let n = sites.len();
    if n != center.p.site_component.len() {
        return Err(Failure::Shape("association factor"));
    }
    center.rows(sites, &mut work.current);
    center.matrix(sites, &work.current.q, &mut work.matrix);
    let j = &work.matrix;
    let mut factor = work.spare.take().unwrap_or_default();
    let full = factor
        .supported
        .refactor(j, n, true, ASSOCIATION_JACOBIAN_RANK.value * n as f64);
    if !full.admitted() {
        let refusal = center.refusal(
            &full,
            sites,
            work.diagnostics.record.iterations,
            norm(&work.current.residuals),
        );
        work.diagnostics
            .first
            .get_or_insert_with(|| refusal.clone());
        return Err(Failure::Convergence(Box::new(refusal)));
    }
    factor.amplification = full.ratio;
    factor.present.clear();
    factor.absent.clear();
    for (a, &owner) in center.p.site_component.iter().enumerate() {
        if center.x[owner as usize] != 0. {
            factor.present.push(a);
        } else {
            factor.absent.push(a);
        }
    }
    let present = &factor.present;
    let block = |rows: &[usize], out: &mut Vec<f64>| {
        out.clear();
        out.extend(
            rows.iter()
                .flat_map(|&a| present.iter().map(move |&b| j[a * n + b])),
        );
    };
    factor.coupling.clear();
    factor.inverse.clear();
    factor.supported = if factor.absent.is_empty() {
        full
    } else {
        block(&factor.absent, &mut factor.coupling);
        factor
            .inverse
            .extend(factor.absent.iter().map(|&a| 1. / j[a * n + a]));
        // The center solve no longer needs the mass-action coefficients.
        block(present, &mut work.k);
        full.refactor(&work.k, present.len(), true, 0.)
    };
    work.jacobian = Some(factor);
    Ok(())
}
fn norm(v: &[f64]) -> f64 {
    v.iter().fold(0., |s, &x| {
        if x.is_finite() {
            s.max(x.abs())
        } else {
            f64::INFINITY
        }
    })
}
fn physical(y: &[f64]) -> bool {
    y.iter()
        .all(|&v| v > SITE_FRACTION_FLOOR.value && v <= SITE_FRACTION_CEILING.value)
}
fn partial_safe(j: &[f64], sites: &[f64]) -> bool {
    let n = sites.len();
    let growth = 2f64.powi(n as i32);
    j.iter().all(|&v| v.is_finite() && v >= 0.)
        && ASSOCIATION_JACOBIAN_CONDITION.value * n as f64 * norm(j) * growth
            < sites.iter().copied().fold(f64::INFINITY, f64::min)
}
fn quadratic(q: &[f64], k: &[f64], out: &mut [f64]) {
    for (a, y) in out.iter_mut().enumerate() {
        let mut partners = q
            .iter()
            .enumerate()
            .filter(|(b, _)| k[a * q.len() + b] > 0.)
            .map(|(_, v)| *v);
        let mut t = partners.next().unwrap_or(q[a]);
        if partners.any(|v| v != t) {
            t = q[a];
        }
        let c = 1. + (q[a] - t);
        let d = c.hypot(2. * t.sqrt());
        *y = if c >= 0. {
            2. / (c + d)
        } else {
            (d - c) / (2. * t)
        };
    }
}
fn newton<S>(
    center: &Center<'_>,
    y: &[f64],
    ordinal: usize,
    full: bool,
    w: &mut Work<S>,
) -> Option<f64> {
    center.matrix(y, &w.current.q, &mut w.matrix);
    if !w.matrix.iter().all(|v| v.is_finite()) {
        return None;
    }
    let n = y.len();
    w.rhs.clear();
    w.rhs.extend(w.current.residuals.iter().map(|v| -v));
    let lu = &mut w.spare.get_or_insert_with(Factor::default).supported;
    w.step.resize(n, 0.);
    w.permutation.resize(n, 0.);
    if !full && partial_safe(&w.matrix, y) {
        w.diagnostics.partial_attempts += 1;
        *lu = std::mem::take(lu).refactor(&w.matrix, n, false, 0.);
        if lu.admitted() {
            lu.solve_into(&w.rhs, false, &mut w.step, &mut w.permutation);
            if y.iter()
                .zip(&w.step)
                .all(|(&x, &d)| d.is_finite() && (x != 1. || x + d <= 1.))
            {
                return Some(lu.ratio);
            }
        }
    }
    w.diagnostics.full_attempts += 1;
    *lu = std::mem::take(lu).refactor(&w.matrix, n, true, f64::EPSILON * n as f64);
    if lu.admitted() {
        lu.solve_into(&w.rhs, false, &mut w.step, &mut w.permutation);
        return Some(lu.ratio);
    }
    let diag = &mut w.diagnostics;
    if diag.record.rank.is_none() {
        let refusal = center.refusal(lu, y, ordinal, norm(&w.rhs));
        diag.record.rank = refusal.rank.clone();
        diag.first.get_or_insert(refusal);
    }
    None
}
fn trial<S>(center: &Center<'_>, w: &mut Work<S>) -> f64 {
    if !physical(&w.next) {
        return f64::INFINITY;
    }
    center.rows(&w.next, &mut w.trial);
    w.diagnostics.record.evaluations += 1;
    norm(&w.trial.residuals)
}
pub fn solve_sites<S: Scalar>(
    center: &Center<'_>,
    plan: &Plan,
    options: &SolverOptions,
    start: Option<&[f64]>,
    pair_start: bool,
    w: &mut Work<S>,
) -> Result<Vec<f64>, Failure> {
    solve_into(center, plan, Some(options), start, pair_start, w)?;
    Ok(w.next.clone())
}

fn solve_into<S: Scalar>(
    center: &Center<'_>,
    plan: &Plan,
    options: Option<&SolverOptions>,
    start: Option<&[f64]>,
    pair_start: bool,
    w: &mut Work<S>,
) -> Result<(), Failure> {
    w.diagnostics = Diagnostics::default();
    w.clear_factor();
    w.sites.clear();
    center.validate()?;
    let n = center.p.site_component.len();
    let tol = match options {
        Some(options) => options
            .resolved(&SolverOptions::default())?
            .criterion(SolverOption::Association),
        None => w.criterion.unwrap_or(ASSOCIATION_RESIDUAL),
    };
    let budget = ASSOCIATION_MAX_ITERATIONS.value as usize;
    w.diagnostics.record.criterion = Some(tol);
    if n == 0 || (center.mode == Mode::Vacuum && center.rho == 0.) {
        w.diagnostics.record.stop = Stop::Converged;
        w.next.clear();
        w.next.resize(n, 1.);
        return Ok(());
    }
    if start.is_some_and(|v| v.len() != n) {
        return Err(Failure::Shape("association seed"));
    }
    w.diagnostics.record.floor = Some(n as f64 * f64::EPSILON);
    w.next.resize(n, 1.);
    w.k.clear();
    w.k.extend(center.delta.iter().enumerate().map(|(i, &d)| {
        let b = i % n;
        center.r
            * center.x[center.p.site_component[b] as usize]
            * center.p.site_multiplicity[b] as f64
            * d
    }));
    if let Some(action) = association_plan::candidate(plan, &w.k, budget, &mut w.next) {
        let residual = trial(center, w);
        if residual <= tol.value {
            let record = &mut w.diagnostics.record;
            record.stop = Stop::Converged;
            record.residual = residual;
            record.iterations = action.iterations;
            w.diagnostics.accepted = Some(action);
            return Ok(());
        }
    }
    let mut y = std::mem::take(&mut w.iterate);
    for full in [false, true] {
        y.clear();
        if let Some(start) = start {
            y.extend_from_slice(start);
        } else {
            y.resize(n, 1.);
        }
        center.rows(&y, &mut w.current);
        w.history.clear();
        w.diagnostics.record.rank = None;
        for iteration in 0..budget {
            let ordinal = iteration + if full { budget } else { 0 };
            w.diagnostics.record.amplification = None;
            let mut residual = f64::INFINITY;
            if iteration == 0
                && ((pair_start && start.is_none())
                    || w.current
                        .q
                        .iter()
                        .any(|&v| v > 1. / ASSOCIATION_JACOBIAN_CONDITION.value))
            {
                quadratic(&w.current.q, &w.k, &mut w.next);
                residual = trial(center, w);
            }
            if !residual.is_finite()
                && let Some(ratio) = newton(center, &y, ordinal, full, w)
            {
                let mut alpha = 1f64;
                for (&x, &d) in y.iter().zip(&w.step) {
                    if d < 0. {
                        alpha = alpha.min(ASSOCIATION_BOUNDARY_FRACTION.value * x / (-d));
                    }
                    if d > 0. && x + d > 1. {
                        alpha = alpha.min((1. - x) / d);
                    }
                }
                if iteration == 0 {
                    w.diagnostics.record.evaluations += 1;
                }
                let current = norm(&w.current.residuals);
                while alpha > f64::EPSILON {
                    for ((v, &x), &d) in w.next.iter_mut().zip(&y).zip(&w.step) {
                        *v = x + alpha * d;
                    }
                    let test = trial(center, w);
                    if test < current {
                        w.diagnostics.record.amplification = Some(ratio);
                        residual = test;
                        break;
                    }
                    alpha *= 0.5;
                }
            }
            if !residual.is_finite() {
                w.diagnostics.substitutions += 1;
                for ((v, &x), &q) in w.next.iter_mut().zip(&y).zip(&w.current.q) {
                    *v = 0.5 * (x + 1. / (1. + q));
                }
                residual = trial(center, w);
            }
            if residual.is_finite() {
                w.history.push(residual)?;
            }
            let record = &mut w.diagnostics.record;
            record.residual = residual;
            record.contraction = w.history.contraction();
            record.iterations = ordinal + 1;
            record.stop = convergence::classify(residual, &tol, None, None, false, None, false);
            match record.stop {
                Stop::Converged => {
                    w.iterate = y;
                    return Ok(());
                }
                Stop::Nonfinite => return Err(Failure::Convergence(Box::new(record.clone()))),
                _ => {}
            }
            std::mem::swap(&mut y, &mut w.next);
            std::mem::swap(&mut w.current, &mut w.trial);
        }
        let record = &mut w.diagnostics.record;
        record.stop = convergence::classify(
            record.residual,
            &tol,
            record.floor,
            record.contraction,
            true,
            record.amplification,
            false,
        );
        if full || record.stop != Stop::ConvergedToFloor {
            record.limit = WorkLimit::Iterations;
            return Err(Failure::Convergence(Box::new(record.clone())));
        }
        w.diagnostics.first.get_or_insert_with(|| record.clone());
    }
    unreachable!()
}

/// Verify the recomputed rows, independently of the linear solver.
pub fn check_action<S: Lanes>(
    lane: usize,
    rows: &[S],
    scale: f64,
    worst: &mut Defect,
) -> Result<(), Failure>
where
    S::Real: SiteBase,
{
    for (row, &value) in rows.iter().enumerate() {
        let normalized = value.get(lane).binary()?.abs() / scale;
        if normalized > worst.normalized || !normalized.is_finite() || worst.scale == 0. {
            *worst = Defect {
                normalized,
                scale,
                lane,
                row,
            };
        }
    }
    if !worst.normalized.is_finite()
        || !scale.is_finite()
        || worst.normalized > ASSOCIATION_ACTION_RESIDUAL.value
    {
        return Err(Failure::Unavailable {
            order: S::degree(lane),
            cause: format!(
                "association_action_residual lane {} row {}: {}",
                worst.lane, worst.row, worst.normalized
            ),
        });
    }
    Ok(())
}

pub fn lift_sites<S: Lanes>(
    inputs: &Inputs<'_, S>,
    accepted: &[f64],
    w: &mut Work<S>,
) -> Result<(), Failure>
where
    S::Real: SiteBase,
{
    w.diagnostics.available_order = 0;
    w.diagnostics.worst = Defect::default();
    w.diagnostics.refinement = None;
    w.sites.clear();
    w.sites.extend(accepted.iter().map(|&v| S::from_f64(v)));
    if accepted.is_empty() {
        w.diagnostics.available_order = S::DEGREE;
        return Ok(());
    }
    if S::Real::EPSILON < S::Real::from_f64(f64::EPSILON) {
        return refine_wider(inputs, false, w);
    }
    if S::DEGREE == 0 {
        return Ok(());
    }
    let factor = w
        .jacobian
        .as_ref()
        .ok_or(Failure::Shape("missing site factor"))?;
    w.residual.resize(accepted.len(), S::ZERO);
    let mut small = [S::Real::ZERO; 16];
    let mut large;
    let rhs = if let Some(slice) = small.get_mut(..accepted.len()) {
        slice
    } else {
        large = vec![S::Real::ZERO; accepted.len()];
        &mut large
    };
    // Each implicit lane keeps its own scale until all rows of that
    // degree have been solved. Full charts can exceed 32 lanes.
    w.forcing_scales.resize(S::COUNT, 1.);
    let scales = std::cell::Cell::from_mut(w.forcing_scales.as_mut_slice()).as_slice_of_cells();
    let rows = &mut w.products;
    let mut b = std::mem::take(&mut w.rhs);
    let mut solution = std::mem::take(&mut w.step);
    solution.resize(accepted.len(), 0.);
    let y = &mut w.permutation;
    y.resize(accepted.len(), 0.);
    let mut ordered = (1..=S::DEGREE)
        .flat_map(|d| (1..S::COUNT).filter(move |&i| S::degree(i) == d))
        .peekable();
    // The core lift solves and checks lanes in increasing degree, then mask.
    let mut solving = ordered.clone();
    let result = implicit::lift_rows(
        &mut w.sites,
        &mut w.residual,
        rhs,
        |sites, out| {
            inputs.rows(sites, rows);
            out.copy_from_slice(&rows.residuals);
            Ok(())
        },
        |rhs| {
            b.clear();
            for &v in rhs.iter() {
                b.push(v.binary()?);
            }
            let lane = solving
                .next()
                .ok_or(Failure::Shape("implicit lane ordering"))?;
            // The first volume forcing is the negative residual derivative
            // at fixed sites used by the stationary pressure error estimate.
            if lane == 1 && S::COUNT == S::DEGREE + 1 {
                w.first_forcing.clone_from(&b);
            }
            scales[lane].set(norm(&b).max(1.));

            if !(lane == 1
                && S::COUNT == S::DEGREE + 1
                && w.diagnostics
                    .accepted
                    .is_some_and(|a| a.symmetric_tangent(&b, &mut solution)))
            {
                factor.apply_into(&b, false, &mut solution, y);
            }

            for (v, &z) in rhs.iter_mut().zip(&solution) {
                *v = S::Real::from_f64(z);
            }
            Ok(())
        },
        |lane, residual| {
            let scale = scales[lane].get();
            check_action(lane, residual, scale, &mut w.diagnostics.worst)?;
            ordered.next();
            if ordered
                .peek()
                .is_none_or(|&i| S::degree(i) > S::degree(lane))
            {
                w.diagnostics.available_order = S::degree(lane);
            }
            Ok(())
        },
        true,
    );
    w.rhs = b;
    w.step = solution;
    result
}

impl Work<epcsaft_core::Taylor<f64, 4>> {
    /// Sensitivity of the volume derivative to the stationary site defect.
    /// The implicit solve has already evaluated the fixed-site forcing.
    pub fn volume_sensitivity(
        &self,
        x: &[epcsaft_core::Taylor<f64, 4>],
        p: &FixedParameters,
    ) -> f64 {
        let factor = self.jacobian.as_ref().expect("accepted site factor");
        let n = self.sites.len();
        let mut stack = [0.; 16];
        let heap;
        let inverse = if n <= stack.len() {
            factor.apply_into(&[1.; 16], false, &mut stack[..n], &mut [0.; 16]);
            &stack[..n]
        } else {
            heap = factor.solve(&vec![1.; n]);
            &heap
        };
        (0..n)
            .map(|i| {
                x[p.site_component[i] as usize].center()
                    * p.site_multiplicity[i] as f64
                    * -self.first_forcing[i]
                    * inverse[i]
                    / self.sites[i].center()
            })
            .sum()
    }
}

pub fn refine_wider<S: Lanes>(
    inputs: &Inputs<'_, S>,
    volume_error: bool,
    w: &mut Work<S>,
) -> Result<(), Failure>
where
    S::Real: SiteBase,
{
    let factor = w
        .jacobian
        .as_ref()
        .ok_or(Failure::Shape("missing site factor"))?;
    let budget = ASSOCIATION_MAX_ITERATIONS.value as usize;
    let tol = Tolerance {
        value: S::Real::EPSILON.binary()?,
        ..ASSOCIATION_RESIDUAL
    };
    let floor = tol.value * w.sites.len() as f64;
    let half = S::Real::from_f64(0.5);
    let mut rows = Products::default();
    let mut jacobian = Vec::new();
    let mut forcing = Vec::new();
    let mut coefficients = Vec::new();
    let mut defect = vec![S::Real::ZERO; w.sites.len()];
    for degree in 0..=S::DEGREE {
        for k in (0..S::COUNT).filter(|&k| S::degree(k) == degree) {
            let mut step = if k == 0 {
                w.diagnostics.record.iterations
            } else {
                0
            };
            if step > budget {
                step -= budget;
            }
            let mut previous = S::Real::INFINITY;
            let mut moved = true;
            let mut forcing_scale = 1.;
            if k != 0 {
                // The kth mass-action row is affine in X_k. Keep its forcing
                // fixed so cancelling products are not rounded anew at each
                // update. Only the preconditioner uses the binary64 factor.
                w.residual.clone_from(&w.sites);
                for site in &mut w.residual {
                    site.set(k, S::Real::ZERO);
                }
                inputs.rows(&w.residual, &mut rows);
                if jacobian.is_empty() {
                    inputs.matrix(&w.sites, &rows.q, &mut jacobian);
                }
                forcing.clear();
                forcing.extend(rows.residuals.iter().map(|v| -v.get(k)));
            }
            loop {
                if k == 0 {
                    inputs.rows(&w.sites, &mut rows);
                    for (d, row) in defect.iter_mut().zip(&rows.residuals) {
                        *d = -row.center();
                    }
                } else {
                    coefficients.clear();
                    coefficients.extend(w.sites.iter().map(|v| v.get(k)));
                    compensated_defect(&jacobian, &coefficients, &forcing, &mut defect)?;
                }
                let mut norm = S::Real::ZERO;
                let mut scale = S::Real::ONE;
                for (&s, &v) in w.sites.iter().zip(&defect) {
                    let abs = v.abs();
                    let ratio = (s.get(k) / s.center()).abs();
                    if !abs.is_finite() || !ratio.is_finite() {
                        return Err(Failure::Arithmetic("nonfinite association defect"));
                    }
                    if abs > norm {
                        norm = abs
                    }
                    if ratio > scale {
                        scale = ratio
                    }
                }
                if k != 0 && step == 0 {
                    forcing_scale = norm.binary()?.max(1.);
                }
                let residual = (norm / scale).binary()?;
                let mut progress = Convergence {
                    residual,
                    criterion: Some(tol),
                    floor: Some(floor),
                    iterations: step,
                    stop: convergence::classify(
                        residual,
                        &tol,
                        None,
                        None,
                        step == budget,
                        None,
                        false,
                    ),
                    ..Default::default()
                };
                let stalled = norm > previous * half;
                if progress.stop == Stop::Converged {
                    progress.cause = "converged".into();
                } else if step == budget || !moved || (volume_error && residual <= floor && stalled)
                {
                    if residual > floor || !stalled {
                        progress.cause = format!(
                            "extended association coefficient {k} did not meet residual floor"
                        );
                        w.diagnostics.refinement = Some(progress.clone());
                        return Err(Failure::Convergence(Box::new(progress)));
                    }
                    progress.stop = Stop::ConvergedToFloor;
                    progress.cause = "stagnated at rounding floor".into();
                } else {
                    previous = norm;
                    let b = defect
                        .iter()
                        .map(|v| v.binary())
                        .collect::<Result<Vec<_>, _>>()?;
                    moved = false;
                    for (s, d) in w.sites.iter_mut().zip(factor.solve(&b)) {
                        let next = s.get(k) + S::Real::from_f64(d);
                        if !next.is_finite()
                            || (k == 0 && (next <= S::Real::ZERO || next > S::Real::ONE))
                        {
                            return Err(Failure::Domain("extended association site domain".into()));
                        }
                        moved |= next != s.get(k);
                        s.set(k, next);
                    }
                    step += 1;
                    continue;
                }
                if k != 0 {
                    inputs.rows(&w.sites, &mut rows);
                    check_action(k, &rows.residuals, forcing_scale, &mut w.diagnostics.worst)?;
                }
                if w.diagnostics.refinement.as_ref().is_none_or(|r| {
                    if r.stop == progress.stop {
                        r.residual < residual
                    } else {
                        progress.stop == Stop::ConvergedToFloor
                    }
                }) {
                    w.diagnostics.refinement = Some(progress);
                }
                break;
            }
        }
        w.diagnostics.available_order = degree;
    }
    Ok(())
}

pub fn evaluate<S: Lanes>(
    g: &Geometry<S>,
    p: &Parameters<S>,
    plan: &Plan,
    pair_strengths: impl FnMut(usize, S) -> Result<S, Failure>,
    work: &mut Work<S>,
) -> Result<AssociationResult<S>, Failure>
where
    S::Real: SiteBase,
{
    let value = evaluate_into(g, p, plan, pair_strengths, work, false)?;
    Ok(AssociationResult {
        sites: work.sites.clone(),
        products: work.products.clone(),
        delta: work.delta.clone(),
        energy: value,
        diagnostics: work.diagnostics.clone(),
    })
}

pub(crate) fn evaluate_into<S: Lanes>(
    g: &Geometry<S>,
    p: &Parameters<S>,
    plan: &Plan,
    pair_strengths: impl FnMut(usize, S) -> Result<S, Failure>,
    work: &mut Work<S>,
    reuse_edges: bool,
) -> Result<S, Failure>
where
    S::Real: SiteBase,
{
    // A rejected edge or callback must not expose a previous state's root.
    work.sites.clear();
    work.products.q.clear();
    work.products.residuals.clear();
    work.diagnostics = Diagnostics::default();
    work.clear_factor();
    // Edge sizes and thermal strengths stay fixed along a volume path.
    // Delta still includes density-dependent contacts and ion screening.
    if !reuse_edges {
        edges(g.t, p, g, work)?;
    }
    delta(p, g, &work.edges, pair_strengths, &mut work.delta)?;
    let mut x = std::mem::take(&mut work.center_x);
    let mut strength = std::mem::take(&mut work.center_delta);
    x.clear();
    strength.clear();
    for value in &g.x {
        x.push(value.center().binary()?);
    }
    for value in &work.delta {
        strength.push(value.center().binary()?);
    }
    let center = Center {
        t: g.t.center().binary()?,
        rho: g.rho.center().binary()?,
        r: g.r.center().binary()?,
        eta: g.eta.center().binary()?,
        mode: g.mode,
        x: &x,
        p: &p.fixed,
        delta: &strength,
    };
    let plan = plan.checked(p);
    solve_into(&center, &plan, None, None, plan.one_partner_per_site, work)?;
    let accepted = std::mem::take(&mut work.next);
    if (S::DEGREE > 0 || S::Real::EPSILON < S::Real::from_f64(f64::EPSILON))
        && let Err(failure) = factor(&center, &accepted, work)
    {
        work.sites.extend(accepted.iter().map(|&s| S::from_f64(s)));
        return Err(failure);
    }
    work.center_x = x;
    work.center_delta = strength;
    let strength = std::mem::take(&mut work.delta);
    let inputs = Inputs::new(g, &p.fixed, &strength);
    let result = lift_sites(&inputs, &accepted, work);
    work.next = accepted;
    work.delta = strength;
    result?;
    // The last implicit residual check has already populated the
    // products at the completed binary64 site jet.
    if S::DEGREE == 0 || S::Real::EPSILON < S::Real::from_f64(f64::EPSILON) {
        products(
            g.r,
            &g.x,
            &p.fixed,
            &work.sites,
            &work.delta,
            &mut work.products,
        );
    }
    if g.pathway_weights.is_none() && p.fixed.site_pathway.iter().any(|&v| v != 0) {
        return Err(Failure::Shape("missing pathway weights"));
    }
    let value = energy(
        &g.x,
        &p.fixed,
        &work.sites,
        &work.products,
        g.pathway_weights.unwrap_or([S::ZERO; 2]),
    );
    if !value.is_finite() {
        return Err(Failure::Arithmetic("nonfinite association energy"));
    }
    Ok(value)
}
