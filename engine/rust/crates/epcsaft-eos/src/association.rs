//! Wertheim association. Densities denoted by r are particle densities in Å⁻³.
//! All derivatives are implicit actions at the accepted binary64 center.
use crate::{
    association_plan::{self, Action, Plan},
    geometry::{self, Geometry, Mode},
    hard_chain::Contact,
};
use epcsaft_core::{
    Base, Failure, Parameters, Scalar, WiderFloat,
    convergence::{
        self, ConditioningObservation, Convergence, NumericalRank, ResidualHistory, Stop, WorkLimit,
    },
    implicit::{self, ChartKind, Lanes},
    linear_error::compensated_defect,
    numerical_policy::*,
    parameters::{
        ASSOCIATION_GEOMETRIC_MEAN_EDGE, ASSOCIATION_ION_PAIR_EDGE, AssociationRuleKind as Rule,
        AssociationVolumeScale, FixedParameters, TemperatureLaw,
    },
};
use std::collections::HashMap;
use std::sync::{Arc, Weak};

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
    fixed_strength: bool,
}

impl<S: Scalar> Edge<S> {
    fn strength(&self, c: &S) -> S {
        *c * self.factor * self.size * self.size * self.size * self.volume
    }
}

impl<S: Lanes> Edge<S> {
    fn contact_strength(&self, c: &S) -> S {
        if self.fixed_strength && c.get(0) > S::Real::ZERO {
            // Apply the scalar factors in the original order. Precombining
            // the cube changes rounding and can overflow before scaling.
            let (factor, size, volume) = (self.factor.get(0), self.size.get(0), self.volume.get(0));
            let mut out = S::ZERO;
            for k in 0..S::COUNT {
                // The constant right operand contributes a final +0.
                out.set(
                    k,
                    c.get(k) * factor * size * size * size * volume + S::Real::ZERO,
                );
            }
            if out.is_finite() {
                return out;
            }
        }
        self.strength(c)
    }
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
    /// Highest solved and checked site order, independent of energy order.
    pub available_order: usize,
    pub reused_center: bool,
    pub reused_tangents: bool,
    /// Normalized transpose residual when the highest site order was eliminated.
    pub adjoint_residual: Option<f64>,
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

/// Opaque snapshot of a successful endpoint. Clones share immutable storage,
/// independent of the public result vectors and subsequent workspace calls.
#[derive(Clone, Debug)]
pub struct AcceptedCenter(Arc<Endpoint>);

#[derive(Debug)]
struct Point {
    owner: Weak<()>,
    t: u64,
    volume: u64,
    amounts: Vec<u64>,
}

#[derive(Debug)]
struct Endpoint {
    point: Point,
    fixed: Arc<FixedParameters>,
    plan: Plan,
    state: [u64; 4],
    mode: Mode,
    x: Vec<f64>,
    delta: Vec<f64>,
    sites: Vec<f64>,
    rows: Products<f64>,
    factor: Factor,
    first: Option<Tangents>,
    diagnostics: Diagnostics,
}

/// A center match alone says nothing about the seeded axes. Compare the
/// complete first-order input of F, including active strength directions.
#[derive(Debug)]
struct Tangents {
    directions: Vec<u64>,
    sites: Vec<f64>,
    scales: Vec<f64>,
}

fn first_directions<'a, S: Lanes>(
    g: &'a Geometry<S>,
    delta: &'a [S],
) -> impl Iterator<Item = u64> + 'a
where
    S::Real: SiteBase,
{
    std::iter::once(&g.r)
        .chain(&g.x)
        .chain(delta)
        .flat_map(|v| {
            (0..S::AXES).map(move |i| {
                v.get(S::first_lane(i))
                    .binary()
                    .expect("binary64 chart")
                    .to_bits()
            })
        })
}

#[derive(Default)]
enum Request {
    #[default]
    Full,
    Capture(Point),
    EnergyOnly(Option<AcceptedCenter>),
}

impl Endpoint {
    fn matches(&self, center: &Center<'_>, plan: Plan, criterion: Tolerance) -> bool {
        let same = |a: &[f64], b: &[f64]| {
            a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
        };
        std::ptr::eq(self.fixed.as_ref(), center.p)
            && self.plan == plan
            && self.diagnostics.record.criterion == Some(criterion)
            && self.mode == center.mode
            && self.state == center.bits()
            && same(&self.x, center.x)
            && same(&self.delta, center.delta)
    }
}

// Thermal rules overwrite only a few site pairs. Both directions share
// one computed value, and subsequent rules see the most recent assignment.
struct Overrides<S> {
    index: Vec<usize>,
    values: Vec<S>,
}
impl<S> Default for Overrides<S> {
    fn default() -> Self {
        Self {
            index: vec![],
            values: vec![],
        }
    }
}
impl<S: Copy> Overrides<S> {
    fn clear(&mut self) {
        self.index.clear();
        self.values.clear();
    }
    fn assign(&mut self, n: usize, a: usize, b: usize, value: S) {
        self.index.resize(n * n, usize::MAX);
        self.index[a] = self.values.len();
        self.index[b] = self.values.len();
        self.values.push(value);
    }
    fn get(&self, source: &[S], slot: usize) -> S {
        match self.index.get(slot) {
            Some(&i) if i != usize::MAX => self.values[i],
            _ => source[slot],
        }
    }
}

pub struct AssociationWorkspace<S> {
    request: Request,
    snapshot: Option<AcceptedCenter>,
    /// Resolved site tolerance for energy and implicit derivative evaluations.
    pub criterion: Option<Tolerance>,
    pub edges: Vec<Edge<S>>,
    contacts: HashMap<(usize, usize), S>,
    energy: Overrides<S>,
    volume: Overrides<S>,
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
            request: Request::Full,
            snapshot: None,
            criterion: None,
            edges: vec![],
            contacts: HashMap::new(),
            energy: Default::default(),
            volume: Default::default(),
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
    edges_into(&t, p, g, work, |_| false)
}
fn edges_into<S: Scalar>(
    t: &S,
    p: &Parameters<S>,
    g: &Geometry<S>,
    work: &mut Work<S>,
    fixed: impl Fn(&S) -> bool,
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
    e.clear();
    v.clear();
    let half = S::from_f64(0.5);
    let isothermal = fixed(t) && t.center().is_finite() && t.center() > S::Real::ZERO;
    let thermal = |energy: &S, geometric: bool| {
        if isothermal && fixed(energy) {
            let u = energy.center() / t.center();
            if u.is_finite() {
                return S::constant(if geometric {
                    u.expm1()
                } else {
                    u.exp() - S::Real::ONE
                });
            }
        }
        let u = *energy / *t;
        if geometric {
            u.expm1()
        } else {
            u.exp() - S::ONE
        }
    };
    let diameter = f.association_volume_scale == AssociationVolumeScale::DiameterCubed;
    if !f.temperature_law_slot.is_empty() {
        for a in 0..n {
            for b in a..n {
                let k = a * n + b;
                for (target, values) in [
                    (TemperatureLaw::AssociationEnergyOverK, &mut *e),
                    (TemperatureLaw::AssociationVolume, &mut *v),
                ] {
                    if let Some(value) = geometry::law_value_ref(target, k, n, &g.laws, p, t)? {
                        values.assign(n, k, b * n + a, value);
                    }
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
                let energy = e.get(&p.association_energy_over_k, s);
                let volume = v.get(&p.association_volume, s);
                if [&energy, &volume]
                    .into_iter()
                    .any(|z| !z.is_finite() || z.center() <= S::Real::ZERO)
                {
                    return Err(domain(s));
                }
                let i = rows.site(s / n);
                let size = if diameter { g.d[i] } else { g.sigma[i] };
                Ok((
                    half * g.d[i],
                    (volume * size * size * size * thermal(&energy, true)).sqrt(),
                ))
            };
            let (h, l) = self_factor(a)?;
            let (h2, r) = self_factor(b)?;
            let factor = l * r;
            for slot in [k, m] {
                work.edges.push(Edge {
                    slot,
                    h,
                    second: Some(h2),
                    factor,
                    size: S::ONE,
                    volume: S::ONE,
                    fixed_strength: false,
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
        if source >= n * n {
            return Err(Failure::Shape("association volume source"));
        }
        let ea = e.get(&p.association_energy_over_k, a);
        let va = v.get(&p.association_volume, a);
        let mut energy = half
            * if induced {
                ea
            } else {
                ea + e.get(&p.association_energy_over_k, b)
            };
        let mut volume = if induced && a == source {
            va
        } else {
            (va * v.get(&p.association_volume, source)).sqrt()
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
        e.assign(n, k, m, energy);
        v.assign(n, k, m, volume);
    }
    for (slot, &mask) in f.association_active.iter().enumerate() {
        if mask == 0 || mask == ASSOCIATION_GEOMETRIC_MEAN_EDGE {
            continue;
        }
        let (i, j) = (rows.site(slot / n), rows.site(slot % n));
        let diameter_ratio = || g.d[i] * g.d[j] / (g.d[i] + g.d[j]);
        let h = if isothermal && fixed(&g.d[i]) && fixed(&g.d[j]) {
            let (a, b) = (g.d[i].center(), g.d[j].center());
            let h = a * b / (a + b);
            if h.is_finite() && (a + b).is_finite() {
                S::constant(h)
            } else {
                diameter_ratio()
            }
        } else {
            diameter_ratio()
        };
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
                    geometry::pair_correction_ref(TemperatureLaw::Lij, i, j, t, p, &g.laws)?
                };
                mean * (S::ONE - correction)
            };
            (
                thermal(&e.get(&p.association_energy_over_k, slot), false),
                size,
            )
        };
        let volume = v.get(&p.association_volume, slot);
        let fixed_strength = isothermal
            && [&factor, &size, &volume]
                .into_iter()
                .all(|v| v.center() > S::Real::ZERO && v.center().is_finite() && fixed(v));
        work.edges.push(Edge {
            slot,
            h,
            second: None,
            factor,
            size,
            volume,
            fixed_strength,
        });
    }
    Ok(())
}
pub fn delta<S: Scalar>(
    p: &Parameters<S>,
    g: &Geometry<S>,
    edges: &[Edge<S>],
    ion_strength: impl FnMut(usize, S) -> Result<S, Failure>,
    out: &mut Vec<S>,
) -> Result<(), Failure> {
    delta_into(p, g, edges, ion_strength, out, None, Edge::strength)
}
fn delta_into<S: Scalar>(
    p: &Parameters<S>,
    g: &Geometry<S>,
    edges: &[Edge<S>],
    mut ion_strength: impl FnMut(usize, S) -> Result<S, Failure>,
    out: &mut Vec<S>,
    mut contacts: Option<&mut HashMap<(usize, usize), S>>,
    strength: impl Fn(&Edge<S>, &S) -> S,
) -> Result<(), Failure> {
    out.clear();
    out.resize(p.site_count().pow(2), S::ZERO);
    let kernel = Contact::new(g.zeta[2], g.eta);
    let contact = |h: &S| S::ONE + kernel.departure(h);
    let rows = geometry::segment_view(p);
    let n = p.site_count();
    for e in edges {
        // Sites on the same ordered segment pair share a diameter and
        // contact, even when their thermal strengths and sizes differ.
        let local;
        let c = if e.second.is_none()
            && let Some(cache) = contacts.as_deref_mut()
        {
            let key = (rows.site(e.slot / n), rows.site(e.slot % n));
            &*cache.entry(key).or_insert_with(|| contact(&e.h))
        } else {
            local = contact(&e.h);
            &local
        };
        out[e.slot] = if p.fixed.association_active[e.slot] == ASSOCIATION_ION_PAIR_EDGE {
            ion_strength(e.slot, *c)?
        } else if let Some(h) = &e.second {
            (*c * contact(h)).sqrt() * e.factor
        } else {
            strength(e, c)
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
    products_with(&r, x, p, sites, delta, out, |a, b| *a * *b)
}
fn products_with<S: Scalar>(
    r: &S,
    x: &[S],
    p: &FixedParameters,
    sites: &[S],
    delta: &[S],
    out: &mut Products<S>,
    multiply: impl Fn(&S, &S) -> S,
) {
    let n = sites.len();
    out.q.resize(n, S::ZERO);
    out.residuals.resize(n, S::ZERO);
    // Residuals are not needed until every bonded sum is complete.
    let weighted = &mut out.residuals;
    for (b, (site, value)) in sites.iter().zip(&mut *weighted).enumerate() {
        *value = multiply(&weight(x, p, b), site);
    }
    // Direct mass-action callers can supply strengths without a topology.
    // An active strength with zero center may still carry derivatives.
    let mask = &p.association_active;
    let masked = mask.len() == n * n;
    for (a, q) in out.q.iter_mut().enumerate() {
        let mut bonded = S::ZERO;
        for (b, y) in weighted.iter().enumerate() {
            let slot = a * n + b;
            if !masked || mask[slot] != 0 {
                bonded += multiply(y, &delta[slot]);
            }
        }
        *q = multiply(&bonded, r);
    }
    for ((f, s), &q) in out.residuals.iter_mut().zip(sites).zip(&out.q) {
        *f = multiply(s, &(S::ONE + q)) - S::ONE;
    }
}
fn beta<S: Scalar>(p: &FixedParameters, a: usize, weights: &[S; 2]) -> S {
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
        sum += term * beta(p, a, &weights);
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
        let scale = beta(p, a, &weights) * total * weight(x, p, a);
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

#[derive(Default, Clone, Debug)]
struct Lu {
    values: Vec<f64>,
    rows: Vec<usize>,
    cols: Vec<usize>,
    rank: usize,
    ratio: f64,
    threshold: f64,
    admitted: bool,
}
impl Lu {
    fn refactor(&mut self, matrix: &[f64], n: usize, full: bool, threshold: f64) {
        // Common site counts let LLVM unroll the pivot and row updates.
        match n {
            2 => self.factor_rows(matrix, 2, full, threshold),
            4 => self.factor_rows(matrix, 4, full, threshold),
            6 => self.factor_rows(matrix, 6, full, threshold),
            8 => self.factor_rows(matrix, 8, full, threshold),
            _ => self.factor_rows(matrix, n, full, threshold),
        }
    }
    #[inline(always)]
    fn factor_rows(&mut self, matrix: &[f64], n: usize, full: bool, threshold: f64) {
        let Self {
            values, rows, cols, ..
        } = self;
        values.clear();
        values.extend_from_slice(matrix);
        rows.clear();
        rows.extend(0..n);
        // The identity column permutation needs no gather or scatter.
        cols.clear();
        // Eigen's full pivot search breaks ties in column-major order.
        for k in 0..n {
            let (mut i, mut j) = (k, k);
            let mut pivot = values[k * n + k].abs();
            for col in k..if full { n } else { k + 1 } {
                for row in k + usize::from(col == k)..n {
                    let candidate = values[row * n + col].abs();
                    if candidate > pivot {
                        pivot = candidate;
                        (i, j) = (row, col);
                    }
                }
            }
            if pivot == 0. {
                break;
            }
            if i != k {
                rows.swap(k, i);
                let (top, bottom) = values.split_at_mut(i * n);
                top[k * n..(k + 1) * n].swap_with_slice(&mut bottom[..n]);
            }
            if j != k {
                if cols.is_empty() {
                    cols.extend(0..n);
                }
                cols.swap(k, j);
                for row in values.chunks_exact_mut(n) {
                    row.swap(k, j);
                }
            }
            let (top, bottom) = values.split_at_mut((k + 1) * n);
            let pivot_row = &top[k * n..];
            for row in bottom.chunks_exact_mut(n) {
                row[k] /= pivot_row[k];
                let factor = row[k];
                for (entry, &u) in row[k + 1..].iter_mut().zip(&pivot_row[k + 1..]) {
                    *entry -= factor * u;
                }
            }
        }
        let pivots = || (0..n).map(|a| values[a * n + a].abs());
        let max = pivots().fold(0., f64::max);
        let min = pivots().fold(f64::INFINITY, f64::min);
        self.rank = pivots().filter(|&v| v > threshold * max).count();
        self.admitted = n == 0
            || (self.rank == n
                && max.is_finite()
                && max > 0.
                && min > ASSOCIATION_JACOBIAN_CONDITION.value * max);
        self.ratio = if n == 0 { 1. } else { max / min };
        self.threshold = threshold;
    }
    fn solve_into(&self, rhs: &[f64], transpose: bool, out: &mut [f64], y: &mut [f64]) {
        let n = self.rows.len();
        if n == 0 {
            return;
        }
        let (src, dst) = if transpose {
            (&self.cols, &self.rows)
        } else {
            (&self.rows, &self.cols)
        };
        let buffer = if dst.is_empty() {
            &mut out[..n]
        } else {
            &mut y[..n]
        };
        if src.is_empty() {
            buffer.copy_from_slice(&rhs[..n]);
        } else {
            for (v, &a) in buffer.iter_mut().zip(src) {
                *v = rhs[a];
            }
        }
        if transpose {
            self.solve_transpose(buffer);
        } else {
            match buffer.len() {
                2 => self.solve_normal(&mut buffer[..2]),
                4 => self.solve_normal(&mut buffer[..4]),
                6 => self.solve_normal(&mut buffer[..6]),
                8 => self.solve_normal(&mut buffer[..8]),
                _ => self.solve_normal(buffer),
            }
        }
        for (&v, &a) in y.iter().zip(dst) {
            out[a] = v;
        }
    }

    #[inline(always)]
    fn solve_normal(&self, y: &mut [f64]) {
        let matrix = &self.values[..y.len() * y.len()];
        let rows = matrix.chunks_exact(y.len()).enumerate();
        for (i, row) in rows.clone() {
            let mut value = y[i];
            for (&l, &x) in row[..i].iter().zip(y.iter()) {
                value -= l * x;
            }
            y[i] = value;
        }
        for (i, row) in rows.rev() {
            let mut value = y[i];
            for (&u, &x) in row[i + 1..].iter().zip(&y[i + 1..]) {
                value -= u * x;
            }
            y[i] = value / row[i];
        }
    }

    fn solve_transpose(&self, y: &mut [f64]) {
        let n = y.len();
        for (i, row) in self.values.chunks_exact(n).enumerate() {
            y[i] /= row[i];
            let value = y[i];
            for (v, &u) in y[i + 1..].iter_mut().zip(&row[i + 1..]) {
                *v -= u * value;
            }
        }
        // Gather Lᵀ in ascending order. Scattering rows backwards would
        // reverse the subtractions and change rounding.
        for i in (0..n).rev() {
            let mut value = y[i];
            let lower = self.values[(i + 1) * n..].chunks_exact(n);
            for (row, &x) in lower.zip(&y[i + 1..]) {
                value -= row[i] * x;
            }
            y[i] = value;
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct Factor {
    data: Arc<FactorData>,
    pub amplification: f64,
}

// A captured center and its workspace share the immutable LU. A later
// factorization can reuse its buffers only after all readers release them.
#[derive(Debug, Default)]
struct FactorData {
    supported: Lu,
    present: Vec<usize>,
    absent: Vec<usize>,
    coupling: Vec<f64>,
    inverse: Vec<f64>,
}
impl Factor {
    fn storage(&mut self) -> &mut FactorData {
        if Arc::get_mut(&mut self.data).is_none() {
            self.data = Arc::default();
        }
        Arc::get_mut(&mut self.data).expect("exclusive factor storage")
    }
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
        let data = &self.data;
        if data.absent.is_empty() {
            data.supported.solve_into(rhs, transpose, out, scratch);
            return;
        }
        let m = data.present.len();
        let mut stack = [0.; 32];
        let mut large;
        let block = if let Some(slice) = stack.get_mut(..2 * m) {
            slice
        } else {
            large = vec![0.; 2 * m];
            &mut large
        };
        let (b, y) = block.split_at_mut(m);
        for (v, &i) in b.iter_mut().zip(&data.present) {
            *v = rhs[i];
        }
        if transpose {
            for (i, &a) in data.absent.iter().enumerate() {
                out[a] = data.inverse[i] * rhs[a];
                for (j, v) in b.iter_mut().enumerate() {
                    *v -= data.coupling[i * m + j] * out[a];
                }
            }
        }
        data.supported.solve_into(b, transpose, y, scratch);
        for (j, &a) in data.present.iter().enumerate() {
            out[a] = y[j];
        }
        if !transpose {
            for (i, &a) in data.absent.iter().enumerate() {
                let mut v = rhs[a];
                for (j, &z) in y.iter().enumerate() {
                    v -= data.coupling[i * m + j] * z;
                }
                out[a] = data.inverse[i] * v;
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
        products_with(&self.r, self.x, self.p, sites, self.delta, out, |a, b| {
            *a * *b
        })
    }
    // With constant sites the first forcing needs no higher products.
    // Retain the ordinary product order, including Taylor's leading zero.
    fn first_rows(&self, sites: &[S], out: &mut Products<S>)
    where
        S: Lanes,
    {
        products_with(&self.r, self.x, self.p, sites, self.delta, out, |a, b| {
            let mut product = S::constant(a.get(0) * b.get(0));
            for k in first_lanes::<S>() {
                let left = a.get(k) * b.get(0);
                let right = a.get(0) * b.get(k);
                product.set(
                    k,
                    if S::COUNT == S::DEGREE + 1 && S::DEGREE > 1 {
                        S::Real::ZERO + right + left
                    } else {
                        left + right
                    },
                );
            }
            product
        });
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
    fn bits(&self) -> [u64; 4] {
        [self.t, self.rho, self.r, self.eta].map(f64::to_bits)
    }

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
    /// Request a snapshot from the next binary64 center, FirstChart or labelled pass.
    /// The first chart still solves and checks all site sensitivities.
    pub fn request_capture(&mut self, owner: Weak<()>, t: f64, volume: f64, amounts: &[f64]) {
        self.snapshot = None;
        self.request = Request::Capture(Point {
            owner,
            t: t.to_bits(),
            volume: volume.to_bits(),
            amounts: amounts.iter().map(|v| v.to_bits()).collect(),
        });
    }

    pub fn accepted_center(&self) -> Option<AcceptedCenter> {
        self.snapshot.clone()
    }

    /// Select the site output for a fresh labelled or Taylor sweep. Always
    /// replace a pending request, even after an early Helmholtz refusal.
    pub fn request_sweep(&mut self, fixed: &FixedParameters, need_site_derivatives: bool) {
        if !need_site_derivatives
            && !fixed.site_component.is_empty()
            && fixed.site_pathway.is_empty()
            && fixed.site_correction.is_empty()
        {
            // No center token, so there is no point identity to match.
            self.request_energy_only(Weak::new(), 0., 0., &[], None);
        } else {
            self.request = Request::Full;
        }
    }

    /// Opt in for one association evaluation. Only the energy is required
    /// through the final order. Mismatches discard reuse, never the evaluation.
    pub fn request_energy_only(
        &mut self,
        owner: Weak<()>,
        t: f64,
        volume: f64,
        amounts: &[f64],
        center: Option<&AcceptedCenter>,
    ) {
        self.snapshot = None;
        let matching = center.filter(|token| {
            let point = &token.0.point;
            point.owner.ptr_eq(&owner)
                && owner.strong_count() != 0
                && point.t == t.to_bits()
                && point.volume == volume.to_bits()
                && point
                    .amounts
                    .iter()
                    .copied()
                    .eq(amounts.iter().map(|v| v.to_bits()))
        });
        self.request = Request::EnergyOnly(matching.cloned());
    }

    pub(crate) fn clear_factor(&mut self) {
        self.snapshot = None;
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
    let data = factor.storage();
    let full = &mut data.supported;
    full.refactor(j, n, true, ASSOCIATION_JACOBIAN_RANK.value * n as f64);
    if !full.admitted {
        let refusal = center.refusal(
            full,
            sites,
            work.diagnostics.record.iterations,
            norm(&work.current.residuals),
        );
        work.diagnostics
            .first
            .get_or_insert_with(|| refusal.clone());
        return Err(Failure::Convergence(Box::new(refusal)));
    }
    let amplification = full.ratio;
    data.present.clear();
    data.absent.clear();
    for (a, &owner) in center.p.site_component.iter().enumerate() {
        if center.x[owner as usize] != 0. {
            data.present.push(a);
        } else {
            data.absent.push(a);
        }
    }
    let present = &data.present;
    let block = |rows: &[usize], out: &mut Vec<f64>| {
        out.clear();
        out.extend(
            rows.iter()
                .flat_map(|&a| present.iter().map(move |&b| j[a * n + b])),
        );
    };
    data.coupling.clear();
    data.inverse.clear();
    if !data.absent.is_empty() {
        block(&data.absent, &mut data.coupling);
        data.inverse
            .extend(data.absent.iter().map(|&a| 1. / j[a * n + a]));
        // The center solve no longer needs the mass-action coefficients.
        block(present, &mut work.k);
        full.refactor(&work.k, present.len(), true, 0.);
    }
    factor.amplification = amplification;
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
        let d = association_plan::discriminant(c, t);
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
    let lu = &mut w
        .spare
        .get_or_insert_with(Factor::default)
        .storage()
        .supported;
    w.step.resize(n, 0.);
    w.permutation.resize(n, 0.);
    if !full && partial_safe(&w.matrix, y) {
        w.diagnostics.partial_attempts += 1;
        lu.refactor(&w.matrix, n, false, 0.);
        if lu.admitted {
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
    lu.refactor(&w.matrix, n, true, f64::EPSILON * n as f64);
    if lu.admitted {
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
    for (row, value) in rows.iter().enumerate() {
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
    let mut first = S::DEGREE >= 2;
    let result = implicit::lift_rows(
        &mut w.sites,
        &mut w.residual,
        rhs,
        |sites, out| {
            if first {
                inputs.first_rows(sites, rows);
                first = false;
            } else {
                inputs.rows(sites, rows);
            }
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

            // FirstChart, StateJet and their one- and two-label references
            // must use the same first tangents, including in mixed pairs.
            // Preserve the existing univariate series and higher labelled lifts.
            if !(S::degree(lane) == 1
                && (S::DEGREE <= 2 || S::COUNT == S::DEGREE + 1)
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
    refine_through(inputs, volume_error, S::DEGREE, w)
}

fn refine_through<S: Lanes>(
    inputs: &Inputs<'_, S>,
    volume_error: bool,
    order: usize,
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
    for degree in 0..=order {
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

// General jets have no physical axes. Taylor series have just lane 1,
// while labelled jets carry first variations at the singleton masks.
fn first_lanes<S: Lanes>() -> impl Iterator<Item = usize> {
    let end = if S::AXES == 0 { S::COUNT } else { S::AXES + 1 };
    (1..end).filter(|&k| S::degree(k) == 1)
}

fn adjoint<S>(w: &mut Work<S>) -> Option<f64> {
    let scale = norm(&w.rhs);
    if scale == 0. {
        w.step.fill(0.);
        return Some(0.);
    }
    let n = w.rhs.len();
    w.jacobian
        .as_ref()?
        .apply_into(&w.rhs, true, &mut w.step, &mut w.permutation);
    // Check against the original endpoint matrix, not its LU.
    for (i, d) in w.permutation.iter_mut().enumerate() {
        *d = w
            .matrix
            .chunks_exact(n)
            .zip(&w.step)
            .fold(w.rhs[i], |r, (row, &lambda)| r - row[i] * lambda);
    }
    let defect = norm(&w.permutation);
    (scale.is_finite() && defect <= ASSOCIATION_ACTION_RESIDUAL.value * scale)
        .then_some(defect / scale)
}

/// Contract the omitted site coefficients with the molar energy adjoint.
/// At a stationary root a first-order site lift suffices through order three.
/// At finite residual F0, Jᵀ λ = -w F0 / X also needs its first variation
/// for a cubic energy. Helmholtz applies the extensive product rule.
fn eliminate<S: Lanes>(
    center: &Center<'_>,
    inputs: &Inputs<'_, S>,
    accepted: &[f64],
    saved: Option<&Endpoint>,
    first: Option<&Tangents>,
    w: &mut Work<S>,
) -> Option<S>
where
    S::Real: SiteBase,
{
    let n = accepted.len();
    // Stay on the checked implicit path outside the regular, positive
    // domain. Use the existing growth bound, never an amount cutoff.
    if !partial_safe(&w.matrix, accepted) || !physical(accepted) {
        return None;
    }
    w.sites.clear();
    w.sites.extend(accepted.iter().map(|&s| S::from_f64(s)));
    if let Some(first) = first {
        for (site, lanes) in w.sites.iter_mut().zip(first.sites.chunks_exact(S::AXES)) {
            for (i, &v) in lanes.iter().enumerate() {
                site.set(S::first_lane(i), S::Real::from_f64(v));
            }
        }
        w.forcing_scales.clone_from(&first.scales);
    }
    w.rhs.resize(n, 0.);
    w.step.resize(n, 0.);
    w.permutation.resize(n, 0.);
    let wider = S::Real::EPSILON < S::Real::from_f64(f64::EPSILON);
    if wider {
        refine_through(inputs, false, usize::from(S::DEGREE >= 2), w).ok()?;
    } else if S::DEGREE >= 2 && first.is_none() {
        let factor = w.jacobian.as_ref()?;
        inputs.first_rows(&w.sites, &mut w.products);
        w.forcing_scales.clear();
        for lane in first_lanes::<S>() {
            for (b, f) in w.rhs.iter_mut().zip(&w.products.residuals) {
                *b = -f.get(lane).binary().ok()?;
            }
            if lane == 1 && S::COUNT == S::DEGREE + 1 {
                w.first_forcing.clone_from(&w.rhs);
            }
            w.forcing_scales.push(norm(&w.rhs).max(1.));
            factor.apply_into(&w.rhs, false, &mut w.step, &mut w.permutation);
            for (site, &v) in w.sites.iter_mut().zip(&w.step) {
                site.set(lane, S::Real::from_f64(v));
            }
        }
    }
    inputs.rows(&w.sites, &mut w.products);
    if S::DEGREE >= 2 && !wider {
        for (axis, lane) in first_lanes::<S>().enumerate() {
            check_action(
                lane,
                &w.products.residuals,
                w.forcing_scales[axis],
                &mut w.diagnostics.worst,
            )
            .ok()?;
        }
        w.diagnostics.available_order = 1;
    }
    let rows = saved.map_or(&w.current, |v| &v.rows);
    for (a, b) in w.rhs.iter_mut().enumerate() {
        *b = if wider {
            (-weight(inputs.x, inputs.p, a).get(0) * w.products.residuals[a].get(0)
                / w.sites[a].get(0))
            .binary()
            .ok()?
        } else {
            -weight(center.x, center.p, a) * rows.residuals[a] / accepted[a]
        };
    }
    let mut error = adjoint(w)?;
    let mut value = energy(inputs.x, inputs.p, &w.sites, &w.products, [S::ONE; 2]);
    let contraction = |lambda: &[f64], rows: &[S], lane| {
        lambda.iter().zip(rows).fold(S::Real::ZERO, |sum, (&l, f)| {
            sum + S::Real::from_f64(l) * f.get(lane)
        })
    };
    let omitted = if S::DEGREE == 1 { 1 } else { 2 };
    for lane in 1..S::COUNT {
        if S::degree(lane) >= omitted {
            value.set(
                lane,
                value.get(lane) - contraction(&w.step, &w.products.residuals, lane),
            );
        }
    }
    if S::DEGREE == 3 && w.step.iter().any(|&v| v != 0.) {
        // Jᵀ λ' = (-w F0 / X - Jᵀ λ)' with λ frozen on the right.
        // F1 vanishes by the checked tangent equation. Only λ' times
        // the degree-two forcing contributes to the remaining cubic lane.
        w.residual.resize(n, S::ZERO);
        for (i, row) in w.residual.iter_mut().enumerate() {
            let weight = weight(inputs.x, inputs.p, i);
            let mut sum = S::ZERO;
            for (j, (&site, &lambda)) in w.sites.iter().zip(&w.step).enumerate() {
                sum += site * S::from_f64(lambda) * inputs.delta[j * n + i];
            }
            *row = -weight * S::constant(w.products.residuals[i].get(0)) / w.sites[i]
                - (S::ONE + w.products.q[i]) * S::from_f64(w.step[i])
                - weight * inputs.r * sum;
        }
        let top = S::COUNT - 1;
        for lane in first_lanes::<S>() {
            for (b, row) in w.rhs.iter_mut().zip(&w.residual) {
                *b = row.get(lane).binary().ok()?;
            }
            error = error.max(adjoint(w)?);
            // Complement of a singleton mask, or degree 3 - 1 for Taylor.
            value.set(
                top,
                value.get(top) - contraction(&w.step, &w.products.residuals, top - lane),
            );
        }
    }
    if !value.is_finite() {
        return None;
    }
    w.diagnostics.reused_tangents = first.is_some();
    w.diagnostics.adjoint_residual = Some(error);
    Some(value)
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
    let request = std::mem::take(&mut work.request);
    // A rejected edge or callback must not expose a previous state's root.
    work.sites.clear();
    work.products.q.clear();
    work.products.residuals.clear();
    work.diagnostics = Diagnostics::default();
    work.clear_factor();
    // Edge sizes and thermal strengths stay fixed along a volume path.
    // Delta still includes density-dependent contacts and ion screening.
    if !reuse_edges {
        edges_into(&g.t, p, g, work, |v| {
            S::COUNT > 1
                && S::Real::EPSILON == S::Real::from_f64(f64::EPSILON)
                && (1..S::COUNT).all(|k| v.get(k).binary().is_ok_and(|d| d.to_bits() == 0))
        })?;
    }
    work.contacts.clear();
    delta_into(
        p,
        g,
        &work.edges,
        pair_strengths,
        &mut work.delta,
        (S::DEGREE >= 2).then_some(&mut work.contacts),
        Edge::contact_strength,
    )?;
    let mut x = std::mem::take(&mut work.center_x);
    let mut strength = std::mem::take(&mut work.center_delta);
    x.clear();
    strength.clear();
    for value in &g.x {
        x.push(value.get(0).binary()?);
    }
    for value in &work.delta {
        strength.push(value.get(0).binary()?);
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
    let binary = S::Real::EPSILON == S::Real::from_f64(f64::EPSILON);
    let capture = binary
        && matches!(
            S::CHART,
            ChartKind::Scalar | ChartKind::FirstChart | ChartKind::GeneralJet
        )
        && matches!(request, Request::Capture(_));
    let reusable = (matches!(request, Request::EnergyOnly(_))
        || (capture && S::CHART == ChartKind::GeneralJet))
        // A volume path reuses only thermal edges. Its density-dependent
        // strengths, center and tangent forcing are rebuilt for every sample.
        && (!reuse_edges || S::CHART == ChartKind::GeneralJet)
        && !strength.is_empty()
        && center.mode == Mode::Physical
        && g.pathway_weights.is_none()
        && plan.stationary(p);
    // Property values and their Jacobians use one- and two-label partials.
    // Each has just one top lane: solve it with the shared LU in the same
    // order as a full lift. An adjoint solve instead changes the rounding of
    // the published value or the Jacobian used to close a phase balance.
    let property_partial =
        matches!(S::LABELS, 1 | 2) && (capture || matches!(request, Request::EnergyOnly(Some(_))));
    let eligible = reusable
        && !property_partial
        && x.iter().all(|&v| v > 0.)
        && ((binary && S::AXES != 0)
            || (S::CHART == ChartKind::GeneralJet && (1..=3).contains(&S::DEGREE)));
    let saved = if reusable
        && binary
        && let Request::EnergyOnly(Some(token)) = &request
        && token.0.matches(
            &center,
            plan,
            work.criterion.unwrap_or(ASSOCIATION_RESIDUAL),
        ) {
        let saved = token.0.as_ref();
        work.jacobian = Some(saved.factor.clone());
        center.matrix(&saved.sites, &saved.rows.q, &mut work.matrix);
        // Diagnostics are public and mutated during the derivative checks.
        work.diagnostics.clone_from(&saved.diagnostics);
        work.diagnostics.reused_center = true;
        Some(saved)
    } else {
        solve_into(&center, &plan, None, None, plan.one_partner_per_site, work)?;
        let accepted = std::mem::take(&mut work.next);
        if (S::DEGREE > 0 || !binary || capture)
            && let Err(failure) = factor(&center, &accepted, work)
        {
            work.sites.extend(accepted.iter().map(|&s| S::from_f64(s)));
            return Err(failure);
        }
        work.next = accepted;
        None
    };
    let first = saved.and_then(|v| v.first.as_ref()).filter(|d| {
        S::DEGREE == 2
            && S::AXES != 0
            && d.scales.len() == S::AXES
            && d.directions
                .iter()
                .copied()
                .eq(first_directions(g, &work.delta))
    });
    let bits = center.bits();
    let next = std::mem::take(&mut work.next);
    let accepted = saved.map_or(next.as_slice(), |v| &v.sites);
    let delta = std::mem::take(&mut work.delta);
    let inputs = Inputs::new(g, &p.fixed, &delta);
    let contracted = if eligible {
        eliminate(&center, &inputs, accepted, saved, first, work)
    } else {
        None
    };
    let result = if contracted.is_none() {
        lift_sites(&inputs, accepted, work)
    } else {
        Ok(())
    };
    work.next = next;
    work.delta = delta;
    work.center_x = x;
    work.center_delta = strength;
    result?;
    if capture && let Request::Capture(point) = request {
        let mut diagnostics = work.diagnostics.clone();
        diagnostics.available_order = 0;
        diagnostics.worst = Defect::default();
        diagnostics.adjoint_residual = None;
        work.snapshot = Some(AcceptedCenter(Arc::new(Endpoint {
            point,
            fixed: p.fixed.clone(),
            plan,
            state: bits,
            mode: g.mode,
            x: work.center_x.clone(),
            delta: work.center_delta.clone(),
            sites: work.next.clone(),
            rows: work.current.clone(),
            factor: work.jacobian.clone().expect("captured endpoint factor"),
            first: (S::AXES != 0 && !work.sites.is_empty()).then(|| Tangents {
                directions: first_directions(g, &work.delta).collect(),
                sites: work
                    .sites
                    .iter()
                    .flat_map(|site| {
                        (0..S::AXES).map(move |i| {
                            site.get(S::first_lane(i)).binary().expect("binary64 chart")
                        })
                    })
                    .collect(),
                scales: work.forcing_scales[1..S::COUNT].to_vec(),
            }),
            diagnostics,
        })));
    }
    if let Some(value) = contracted {
        return Ok(value);
    }
    // The last implicit residual check has already populated the
    // products at the completed binary64 site jet.
    if S::DEGREE == 0 || S::Real::EPSILON < S::Real::from_f64(f64::EPSILON) {
        products_with(
            &g.r,
            &g.x,
            &p.fixed,
            &work.sites,
            &work.delta,
            &mut work.products,
            |a, b| *a * *b,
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

#[cfg(test)]
mod tests {
    use super::*;
    use epcsaft_core::{
        Jet,
        jet::{FirstJet, StateJet},
    };

    // Dense ordinary sites with unequal multiplicities and compositions give
    // a nonsymmetric J even though every declared strength is reciprocal.
    fn mixture<S: Lanes<Real = f64>>(n: usize) -> (Parameters<S>, Geometry<S>, S) {
        let seed = |value: f64, offset: usize| {
            let mut v = S::from_f64(value);
            for axis in 0..S::AXES {
                v.set(
                    S::first_lane(axis),
                    value * ((axis + offset) % 5) as f64 / 10.,
                );
            }
            v
        };
        let p = Parameters {
            fixed: Arc::new(FixedParameters {
                site_component: (0..n as i32).collect(),
                site_multiplicity: (0..n).map(|i| 1 + (i % 2) as i32).collect(),
                association_active: vec![1; n * n],
                charge_number: vec![0; n],
                ..Default::default()
            }),
            segment_count: vec![S::ONE; n],
            sigma_constant: vec![S::from_f64(3.); n],
            dispersion_energy_over_k: vec![S::from_f64(200.); n],
            l_ij: vec![S::ZERO; n * n],
            association_energy_over_k: (0..n * n)
                .map(|k| S::from_f64(1400. + 40. * (k / n + k % n) as f64))
                .collect(),
            association_volume: vec![S::from_f64(0.03); n * n],
            ..Default::default()
        };
        let amounts = (0..n)
            .map(|i| seed((i + 1) as f64 / (n * (n + 1) / 2) as f64, i + 2))
            .collect::<Vec<_>>();
        let total = amounts.iter().copied().fold(S::ZERO, |sum, v| sum + v);
        let x = amounts.iter().map(|&v| v / total).collect::<Vec<_>>();
        let mut g = Geometry::default();
        geometry::prepare(
            seed(300., 0),
            total / seed(1e-4, 1),
            &x,
            &p,
            Mode::Physical,
            &mut g,
        )
        .unwrap();
        (p, g, total)
    }

    fn run<S: Lanes<Real = f64>>(
        p: &Parameters<S>,
        g: &Geometry<S>,
        w: &mut Work<S>,
    ) -> Result<S, Failure> {
        evaluate_into(
            g,
            p,
            &association_plan::classify(&p.fixed, &[]),
            |_, _| unreachable!(),
            w,
            false,
        )
    }

    #[test]
    fn property_jacobian_keeps_full_lift_rounding_across_center_reuse() {
        let (p, mut g, _) = mixture::<Jet<f64, 4>>(2);
        g.t.set(1, 1.);
        g.r.set(2, -g.r.center() / 1e-4);
        let mut w = Work::default();
        let full = run(&p, &g, &mut w).unwrap();
        let owner = Arc::new(());
        let amounts = [1. / 3., 2. / 3.];
        w.request_capture(Arc::downgrade(&owner), 300., 1e-4, &amounts);
        let first = run(&p, &g, &mut w).unwrap();
        let token = w.accepted_center().unwrap();
        w.request_energy_only(Arc::downgrade(&owner), 300., 1e-4, &amounts, Some(&token));
        let reused = run(&p, &g, &mut w).unwrap();
        assert!(w.diagnostics.reused_center);
        assert_eq!(first.mixed(), full.mixed());
        assert_eq!(reused.mixed(), full.mixed());
    }

    fn compare_chart<S: Lanes<Real = f64>>() {
        // A single site with r Delta = 2 gives X = 1/2 and exactly
        // zero residual. Keep every first direction active in r.
        let (mut pure, mut state, _) = mixture::<S>(1);
        pure.association_energy_over_k[0] = S::from_f64(std::f64::consts::LN_2);
        pure.association_volume[0] = S::ONE;
        state.t = S::ONE;
        state.sigma[0] = S::ONE;
        state.eta = S::ZERO;
        state.zeta[2] = S::ZERO;
        state.r = S::from_f64(2.);
        for i in 0..S::AXES {
            state.r.set(S::first_lane(i), 1. / (i + 1) as f64);
        }
        let mut work = Work::default();
        let reference = run(&pure, &state, &mut work).unwrap();
        work.request_energy_only(Weak::new(), 1., 1., &[1.], None);
        let value = run(&pure, &state, &mut work).unwrap();
        assert_eq!(work.sites[0].center(), 0.5);
        assert_eq!(work.diagnostics.record.residual, 0.);
        assert_eq!(work.diagnostics.adjoint_residual, Some(0.));
        for lane in 0..S::COUNT {
            assert!((reference.get(lane) - value.get(lane)).abs() <= 8. * f64::EPSILON);
        }

        let (mut p, g, total) = mixture::<S>(4);
        for k in [1, 4] {
            p.association_energy_over_k[k].set(1, 25.);
        }
        let owner = Arc::new(());
        for tol in [ASSOCIATION_RESIDUAL.value, 0.1] {
            let mut w = Work {
                criterion: Some(Tolerance {
                    value: tol,
                    ..ASSOCIATION_RESIDUAL
                }),
                ..Work::default()
            };
            let full = total * run(&p, &g, &mut w).unwrap();
            let sites = w.sites.clone();
            assert_eq!(w.diagnostics.available_order, S::DEGREE);
            w.request_energy_only(
                Arc::downgrade(&owner),
                300.,
                1e-4,
                &[0.1, 0.2, 0.3, 0.4],
                None,
            );
            let contracted = total * run(&p, &g, &mut w).unwrap();
            assert_eq!(w.diagnostics.available_order, S::DEGREE - 1);
            assert!(w.diagnostics.adjoint_residual.unwrap() <= ASSOCIATION_ACTION_RESIDUAL.value);
            for lane in 0..S::COUNT {
                let (a, b) = (full.get(lane), contracted.get(lane));
                assert!(
                    (a - b).abs() <= 64. * f64::EPSILON * a.abs().max(1.),
                    "lane {lane}: {a} vs {b}"
                );
                if S::degree(lane) < S::DEGREE {
                    for (expected, actual) in sites.iter().zip(&w.sites) {
                        assert_eq!(expected.get(lane), actual.get(lane));
                    }
                }
            }
            if tol == 0.1 {
                // Omitting lambda, using its opposite sign, or solving J
                // instead of J^T must be observable at this accepted defect.
                assert!(w.diagnostics.record.residual > 1e-5);
                let partial = total * energy(&g.x, &p.fixed, &w.sites, &w.products, [S::ONE; 2]);
                let wrong = w.jacobian.as_ref().unwrap().solve(&w.rhs);
                let lane = S::COUNT - 1;
                let error = partial.get(lane) - full.get(lane);
                assert!(error.abs() > 1e-7);
                let normal: f64 = wrong
                    .iter()
                    .zip(&w.products.residuals)
                    .map(|(a, b)| a * b.get(lane))
                    .sum();
                assert!((error - total.center() * normal).abs() > 1e-8);
            }
        }
    }

    #[test]
    fn finite_defect_adjoint_matches_all_packed_site_lifts() {
        compare_chart::<FirstJet<f64, 2>>();
        compare_chart::<FirstJet<f64, 3>>();
        compare_chart::<FirstJet<f64, 4>>();
        compare_chart::<FirstJet<f64, 5>>();
        compare_chart::<FirstJet<f64, 6>>();
        compare_chart::<FirstJet<f64, 7>>();
        compare_chart::<FirstJet<f64, 8>>();
        compare_chart::<FirstJet<f64, 11>>();
        compare_chart::<StateJet<f64, 9>>();
        compare_chart::<StateJet<f64, 10>>();
        compare_chart::<StateJet<f64, 12>>();
        compare_chart::<StateJet<f64, 15>>();
        compare_chart::<StateJet<f64, 21>>();
        compare_chart::<StateJet<f64, 28>>();
        compare_chart::<StateJet<f64, 36>>();
        compare_chart::<StateJet<f64, 66>>();
    }

    #[test]
    fn snapshot_is_private_point_bound_and_independent_of_intervening_calls() {
        let owner = Arc::new(());
        let amounts = [0.1, 0.2, 0.3, 0.4];
        let (p, g, _) = mixture::<FirstJet<f64, 8>>(4);
        let mut first = Work::default();
        first.request_capture(Arc::downgrade(&owner), 300., 1e-4, &amounts);
        run(&p, &g, &mut first).unwrap();
        first.sites.fill(FirstJet::ZERO);
        first.products.residuals.fill(FirstJet::ONE);
        first.jacobian = None;
        first.diagnostics.record.residual = f64::NAN;
        let token = first.accepted_center().unwrap();
        let mut other = g.clone();
        other.t = FirstJet::from_f64(320.);
        run(&p, &other, &mut first).unwrap();
        assert!(first.accepted_center().is_none());
        let (mut q, h, _) = mixture::<StateJet<f64, 36>>(4);
        q.fixed = p.fixed.clone();
        let mut w = Work::default();
        let reference = run(&q, &h, &mut w).unwrap();
        let request = |w: &mut Work<_>, owner: &Arc<()>, v, n: &[f64]| {
            w.request_energy_only(Arc::downgrade(owner), 300., v, n, Some(&token));
        };
        for (id, v, n) in [
            (&Arc::new(()), 1e-4, amounts),
            (&owner, 1e-4_f64.next_up(), amounts),
            (&owner, 1e-4, [0.2, 0.1, 0.3, 0.4]),
        ] {
            request(&mut w, id, v, &n);
            run(&q, &h, &mut w).unwrap();
            assert!(!w.diagnostics.reused_center);
        }
        request(&mut w, &owner, 1e-4, &amounts);
        w.criterion = Some(Tolerance {
            value: 0.1,
            ..ASSOCIATION_RESIDUAL
        });
        run(&q, &h, &mut w).unwrap();
        assert!(!w.diagnostics.reused_center);
        w.criterion = None;
        request(&mut w, &owner, 1e-4, &amounts);
        let mut mismatch = h.clone();
        mismatch.rho.set(0, h.rho.center().next_up());
        run(&q, &mismatch, &mut w).unwrap();
        assert!(!w.diagnostics.reused_center);
        request(&mut w, &owner, 1e-4, &amounts);
        let mut alternate = association_plan::classify(&q.fixed, &[]);
        alternate.sites[0] = 1;
        evaluate_into(&h, &q, &alternate, |_, _| unreachable!(), &mut w, false).unwrap();
        assert!(!w.diagnostics.reused_center);
        request(&mut w, &owner, 1e-4, &amounts);
        let mut changed = q.clone();
        changed.association_volume[0] = StateJet::from_f64(0.04);
        run(&changed, &h, &mut w).unwrap();
        assert!(!w.diagnostics.reused_center);
        request(&mut w, &owner, 1e-4, &amounts);
        let actual = run(&q, &h, &mut w).unwrap();
        assert!(w.diagnostics.reused_center);
        assert!(w.diagnostics.reused_tangents);
        assert!(Arc::ptr_eq(
            &w.jacobian.as_ref().unwrap().data,
            &token.0.factor.data
        ));
        assert!(w.diagnostics.record.residual.is_finite());
        for (a, b) in actual.lanes().iter().zip(reference.lanes()) {
            assert!((a - b).abs() < 1e-12);
        }
        // A different active direction needs fresh tangents at the same root.
        q.association_volume[0].set(2, 0.1);
        request(&mut w, &owner, 1e-4, &amounts);
        let reseeded = run(&q, &h, &mut w).unwrap();
        assert!(w.diagnostics.reused_center);
        assert!(!w.diagnostics.reused_tangents);
        let full = run(&q, &h, &mut w).unwrap();
        for (a, b) in reseeded.lanes().iter().zip(full.lanes()) {
            assert!((a - b).abs() < 1e-12);
        }
        assert_eq!(w.diagnostics.available_order, 2);
        assert!(!w.diagnostics.reused_center);
    }

    #[test]
    fn exceptional_support_and_nonstationary_declarations_keep_complete_lifts() {
        type S = StateJet<f64, 10>;
        let (mut p, mut g, _) = mixture::<S>(2);
        let owner = Arc::new(());
        let mut w = Work::default();
        let mut compare = |p: &Parameters<S>, g: &Geometry<S>, contracted: bool| {
            let reference = run(p, g, &mut w).unwrap();
            let sites = w.sites.clone();
            w.request_energy_only(Arc::downgrade(&owner), 300., 1e-4, &[], None);
            let actual = run(p, g, &mut w).unwrap();
            assert_eq!(w.diagnostics.adjoint_residual.is_some(), contracted);
            assert_eq!(
                w.diagnostics.available_order,
                if contracted { 1 } else { 2 }
            );
            for (a, b) in actual.lanes().iter().zip(reference.lanes()) {
                assert!((a - b).abs() <= 1e-12 * b.abs().max(1.));
            }
            if !contracted {
                for (a, b) in w.sites.iter().zip(sites) {
                    assert_eq!(a.lanes(), b.lanes());
                }
            }
        };
        Arc::make_mut(&mut p.fixed).site_correction = vec![1, 0];
        compare(&p, &g, false);
        Arc::make_mut(&mut p.fixed).site_correction.clear();
        Arc::make_mut(&mut p.fixed).site_pathway = vec![1, 2];
        g.pathway_weights = Some([S::seed(0.4, 0), S::ONE - S::seed(0.4, 0)]);
        compare(&p, &g, false);
        Arc::make_mut(&mut p.fixed).site_pathway.clear();
        g.pathway_weights = None;
        // Identical center strengths, but only one ordered edge is seeded.
        p.association_volume[1].set(1, 1.);
        compare(&p, &g, false);
        p.association_volume[1].set(1, 0.);
        Arc::make_mut(&mut p.fixed).association_active = vec![0, 1, 1, 0];
        p.association_energy_over_k.fill(S::from_f64(3500.));
        for x in [0.9, 0.1, 2f64.powi(-50), 0.] {
            g.x = vec![S::seed(x, 0), S::ONE - S::seed(x, 0)];
            compare(&p, &g, x > 0.);
        }
        // The supported scalar block is regular, the full endpoint is not.
        p.association_volume.fill(S::from_f64(1e18));
        w.request_energy_only(Arc::downgrade(&owner), 300., 1e-4, &[], None);
        let Err(Failure::Convergence(failure)) = run(&p, &g, &mut w) else {
            panic!("expected a singular endpoint")
        };
        assert_eq!(failure.stop, Stop::Singular);
        assert_eq!(failure.rank.unwrap().rank, 1);
        assert_eq!(w.diagnostics.available_order, 0);
        assert!(w.diagnostics.adjoint_residual.is_none());
    }

    #[test]
    fn balanced_charts_use_reduced_arithmetic_on_every_symmetric_axis() {
        fn check<S: Lanes<Real = f64>>() {
            let (mut p, g, _) = mixture::<S>(2);
            let f = Arc::make_mut(&mut p.fixed);
            f.site_component = vec![0, 0, 1, 1];
            f.site_multiplicity = vec![1; 4];
            f.association_active = vec![0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1, 0];
            p.association_energy_over_k = vec![S::from_f64(2100.); 16];
            p.association_volume = vec![S::from_f64(0.04); 16];
            let mut w = Work::default();
            w.request_energy_only(Weak::new(), 300., 1e-4, &[], None);
            run(&p, &g, &mut w).unwrap();
            let action = w.diagnostics.accepted.unwrap();
            assert_eq!(w.diagnostics.available_order, S::DEGREE);
            let sites = w
                .sites
                .iter()
                .map(|s| S::from_f64(s.center()))
                .collect::<Vec<_>>();
            let mut fixed = Products::default();
            Inputs::new(&g, &p.fixed, &w.delta).rows(&sites, &mut fixed);
            let mut distinguish = false;
            for axis in 0..S::AXES {
                let lane = S::first_lane(axis);
                let b = fixed
                    .residuals
                    .iter()
                    .map(|r| -r.get(lane))
                    .collect::<Vec<_>>();
                let mut expected = [0.; 4];
                assert!(action.symmetric_tangent(&b, &mut expected));
                distinguish |= expected.as_slice() != w.jacobian.as_ref().unwrap().solve(&b);
                for (site, value) in w.sites.iter().zip(expected) {
                    assert_eq!(site.get(lane), value);
                }
            }
            assert!(distinguish);
        }
        check::<FirstJet<f64, 4>>();
        check::<StateJet<f64, 10>>();
    }

    #[test]
    fn pivoted_normal_and_transpose_residuals() {
        // Equal largest magnitudes in different columns exercise the
        // column-major tie break. Partial pivoting takes a different path.
        let a = [1., -2., 8., 3., 2., 1., 5., 8., -3.];
        let b = [1., -2., 3.];
        for full in [false, true] {
            let mut lu = Lu::default();
            lu.refactor(&a, 3, full, f64::EPSILON * 3.);
            assert!(lu.admitted);
            assert_eq!(
                (lu.rows[0], lu.cols.first().copied().unwrap_or(0)),
                (2, usize::from(full))
            );
            for transpose in [false, true] {
                let mut y = [0.; 3];
                lu.solve_into(&b, transpose, &mut y, &mut [0.; 3]);
                for i in 0..3 {
                    let mut residual = -b[i];
                    let mut scale = b[i].abs();
                    for j in 0..3 {
                        let term = a[if transpose { 3 * j + i } else { 3 * i + j }] * y[j];
                        residual += term;
                        scale += term.abs();
                    }
                    // Backward error for a three-row elimination and solve.
                    assert!(residual.abs() <= 16. * f64::EPSILON * scale);
                }
            }
        }
        let mut singular = Lu::default();
        singular.refactor(&[1., 2., 2., 4.], 2, true, f64::EPSILON * 2.);
        assert_eq!(singular.rank, 1);
        assert!(!singular.admitted);
    }

    #[test]
    fn transpose_preserves_subtraction_order() {
        // In the first row of Lᵀ, (1 - 1) - tiny retains the last term.
        // A reverse scatter would round 1 - tiny to 1 before cancellation.
        let mut lu = Lu::default();
        lu.refactor(&[1., 0., 0., 0.5, 1., 0., 0.5, 0., 1.], 3, true, 0.);
        let tiny = f64::EPSILON / 8.;
        let rhs = [1., 2., 2. * tiny];
        let mut y = [0.; 3];
        lu.solve_into(&rhs, true, &mut y, &mut [0.; 3]);
        assert_eq!(y, [-tiny, 2., 2. * tiny]);
    }

    fn balanced_lift<S: Lanes<Real = f64>>(z: S) {
        let p = FixedParameters {
            site_component: vec![0, 0, 1, 1],
            site_multiplicity: vec![1; 4],
            charge_number: vec![0; 2],
            association_active: vec![0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1, 0],
            ..Default::default()
        };
        let plan = association_plan::classify(&p, &[]);
        assert_eq!(plan.strategy, association_plan::Strategy::BalancedBinary);
        // Only cross-component strengths vary. Poison the forbidden slots
        // with a tangent so using them or skipping a zero center both fail.
        let mut delta = [z + z; 16];
        for i in [1, 4, 11, 14] {
            delta[i] = S::ZERO;
        }
        for i in [3, 6, 9, 12] {
            delta[i] = z;
        }
        let mut w = Work::default();
        for x in [0., 2f64.powi(-40), 0.5] {
            let center = Center {
                t: 300.,
                rho: 1.,
                r: 1.,
                eta: 0.,
                mode: Mode::Physical,
                x: &[x, 1. - x],
                p: &p,
                delta: &[0.; 16],
            };
            let y = solve_sites(
                &center,
                &plan,
                &SolverOptions::default(),
                None,
                false,
                &mut w,
            )
            .unwrap();
            assert_eq!(w.diagnostics.accepted.unwrap().strategy, plan.strategy);
            factor(&center, &y, &mut w).unwrap();
            assert_eq!(
                w.jacobian.as_ref().unwrap().data.absent.len(),
                if x == 0. { 2 } else { 0 }
            );
            let a = S::from_f64(x);
            let b = S::ONE - a;
            let inputs = Inputs {
                t: S::from_f64(300.),
                rho: S::ONE,
                r: S::ONE,
                eta: S::ZERO,
                mode: Mode::Physical,
                x: &[a, b],
                p: &p,
                delta: &delta,
            };
            lift_sites(&inputs, &y, &mut w).unwrap();
            // u = 1 - b z uv, v = 1 - a z uv. Expanding uv at z=0
            // gives 1 - z + (1 + ab) z² through the required degree.
            let uv = S::ONE - z + (S::ONE + a * b) * z * z;
            for (&site, other) in w.sites.iter().zip([b, b, a, a]) {
                let expected = S::ONE - other * z * uv;
                for lane in 0..S::COUNT {
                    assert_eq!(site.get(lane), expected.get(lane), "x={x}, lane={lane}");
                }
            }
        }
    }

    #[test]
    fn zero_center_bonds_in_absent_trace_and_balanced_lifts() {
        balanced_lift(Jet::<f64, 8>::seed(0., &[1., -0.5, 2.]));
        balanced_lift(StateJet::<f64, 10>::from_lanes([
            0., 1., -0.5, 2., 0., 0., 0., 0., 0., 0.,
        ]));
    }

    #[test]
    fn wider_refines_absent_site_and_tangent() {
        type J = Jet<WiderFloat, 2>;
        let p = FixedParameters {
            site_component: vec![0, 1],
            site_multiplicity: vec![1, 1],
            association_active: vec![0, 1, 1, 0],
            ..Default::default()
        };
        let center = Center {
            t: 300.,
            rho: 1.,
            r: 1.,
            eta: 0.,
            mode: Mode::Physical,
            x: &[0., 1.],
            p: &p,
            delta: &[0., 2., 2., 0.],
        };
        let mut w = Work::default();
        let y = [1. / 3., 1.];
        factor(&center, &y, &mut w).unwrap();
        let d = J::seed(WiderFloat::from_f64(2.), &[WiderFloat::ONE]);
        let inputs = Inputs {
            t: J::from_f64(300.),
            rho: J::ONE,
            r: J::ONE,
            eta: J::ZERO,
            mode: Mode::Physical,
            x: &[J::ZERO, J::ONE],
            p: &p,
            delta: &[J::ZERO, d, d, J::ZERO],
        };
        lift_sites(&inputs, &y, &mut w).unwrap();
        // The supported site is unbonded and X_absent = 1/(1 + d).
        let one = WiderFloat::ONE;
        let third = one / WiderFloat::from_f64(3.);
        assert_eq!(w.sites[0].center(), third);
        assert!((w.sites[0].mixed() + third * third).abs() <= WiderFloat::EPSILON);
        assert_eq!(w.sites[1].lanes(), &[one, WiderFloat::ZERO]);
    }
}
