//! Structural reductions of the mass-action system. Every candidate is
//! checked against the unreduced residual before use.
use epcsaft_core::{
    Parameters, Scalar,
    implicit::Lanes,
    parameters::{ASSOCIATION_ION_PAIR_EDGE, ElectrolyteForm, FixedParameters, TemperatureLaw},
};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Strategy {
    #[default]
    General,
    ReciprocalPair,
    BalancedBinary,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Plan {
    pub strategy: Strategy,
    pub has_edges: bool,
    pub one_partner_per_site: bool,
    pub sites: [usize; 4],
}
impl Default for Plan {
    fn default() -> Self {
        Self {
            strategy: Strategy::General,
            has_edges: false,
            one_partner_per_site: true,
            sites: [0; 4],
        }
    }
}
#[derive(Clone, Copy, Debug)]
pub struct Action {
    pub strategy: Strategy,
    pub sites: [usize; 4],
    pub coefficients: [f64; 4],
    pub iterations: usize,
}

fn signature(p: &FixedParameters, edge: usize) -> [i32; 8] {
    let mut key = [-1; 8];
    let (a, b) = (edge / 4, edge % 4);
    for &[target, index, law] in &p.temperature_law_slot {
        let id = target - TemperatureLaw::AssociationEnergyOverK as i32;
        if (0..=1).contains(&id)
            && index as usize == a.min(b) * 4 + a.max(b)
            && key[id as usize] == -1
        {
            key[id as usize] = law;
        }
    }
    for r in &p.association_thermal_rule {
        if r.edge as usize == edge || r.mirror as usize == edge {
            key = [
                -1,
                -1,
                r.kind as i32,
                r.first_self.min(r.second_self),
                r.first_self.max(r.second_self),
                r.volume_correction,
                r.energy_correction,
                r.volume_source,
            ];
        }
    }
    key
}

/// Classify the fixed topology and law dependencies. The numeric declarations
/// live on Parameters, so complete the equality check with Plan::checked.
pub fn classify(p: &FixedParameters, active_edge: &[bool]) -> Plan {
    let mut plan = Plan::default();
    let n = p.site_component.len();
    let mask = &p.association_active;
    if n == 0 || mask.len() != n * n {
        return plan;
    }
    let mut edges = 0;
    let mut first = 0;
    for (k, &v) in mask.iter().enumerate() {
        if v != 0 {
            if edges == 0 {
                first = k
            }
            edges += 1;
        }
    }
    plan.has_edges = edges != 0;
    plan.one_partner_per_site = mask
        .chunks_exact(n)
        .all(|row| row.iter().filter(|&&v| v != 0).count() == 1);
    let (i, j) = (first / n, first % n);
    if edges == 2 && i != j && mask[j * n + i] != 0 {
        plan.strategy = Strategy::ReciprocalPair;
        plan.sites = [i, j, 0, 0];
    }
    if n != 4
        || edges != 8
        || p.charge_number.len() != 2
        || !p.site_pathway.is_empty()
        || !p.site_correction.is_empty()
    {
        return plan;
    }
    let mut map = [0; 4];
    let mut count = [0; 2];
    for (k, &owner) in p.site_component.iter().enumerate() {
        let c = owner as usize;
        if c >= 2 || count[c] == 2 {
            return plan;
        }
        map[2 * c + count[c]] = k;
        count[c] += 1;
    }
    let [a, ap, b, bp] = map;
    let slot = |i: usize, j: usize| i.min(j) * n + i.max(j);
    let m = &p.site_multiplicity;
    if mask[slot(a, ap)] == 0 || mask[slot(b, bp)] == 0 || m[a] != m[ap] || m[b] != m[bp] {
        return plan;
    }
    if mask[a * n + bp] == 0 {
        map.swap(2, 3)
    }
    let [_, _, j, jp] = map;
    let (left, right) = (slot(a, jp), slot(ap, j));
    if mask[left] == 0
        || mask[left] != mask[right]
        || [left, right]
            .iter()
            .any(|&s| active_edge.get(s) == Some(&true))
        || signature(p, a * n + jp) != signature(p, ap * n + j)
        || signature(p, jp * n + a) != signature(p, j * n + ap)
    {
        return plan;
    }
    plan.strategy = Strategy::BalancedBinary;
    plan.sites = map;
    plan
}

impl Plan {
    /// Prove reciprocity from the declarations, including parameter directions.
    /// Temperature-law lookup is canonical in both orders. Mixing rules must
    /// write their two outputs to reciprocal slots. A matching Delta at one
    /// temperature alone cannot establish any of these properties.
    pub(crate) fn stationary<S: Lanes>(&self, p: &Parameters<S>) -> bool {
        let f = &p.fixed;
        let n = p.site_count();
        if self.strategy == Strategy::BalancedBinary
            || !self.has_edges
            || f.groups.is_some()
            || f.electrolyte_form.is(ElectrolyteForm::SymmetricBiMsa)
            || !p.pathway_weight.is_empty()
            || f.site_pathway
                .iter()
                .chain(&f.site_correction)
                .any(|&k| k != 0)
            || f.association_thermal_rule.iter().any(|rule| {
                let k = rule.edge as usize;
                rule.mirror as usize != (k % n) * n + k / n
            })
        {
            return false;
        }
        let reciprocal = |values: &[S], a, b| {
            values
                .get(a)
                .zip(values.get(b))
                .is_some_and(|(&u, &v): (&S, &S)| {
                    (0..S::COUNT).all(|lane| u.get(lane) == v.get(lane))
                })
        };
        let m = p.segment_count.len();
        for a in 0..n {
            for b in a..n {
                let (ab, ba) = (a * n + b, b * n + a);
                let mask = f.association_active[ab];
                if mask != f.association_active[ba] || !matches!(mask, 0..=3) {
                    return false;
                }
                if mask == 0 || a == b {
                    continue;
                }
                let (i, j) = (f.site_component[a] as usize, f.site_component[b] as usize);
                if !reciprocal(&p.association_energy_over_k, ab, ba)
                    || !reciprocal(&p.association_volume, ab, ba)
                    || (i != j && !reciprocal(&p.l_ij, i * m + j, j * m + i))
                {
                    return false;
                }
            }
        }
        true
    }

    pub fn checked<S: Scalar>(self, p: &Parameters<S>) -> Self {
        if self.strategy != Strategy::BalancedBinary {
            return self;
        }
        let [a, ap, j, jp] = self.sites;
        let slot = |i: usize, j: usize| i.min(j) * 4 + i.max(j);
        let (l, r) = (slot(a, jp), slot(ap, j));
        let equal = |v: &[S]| {
            v.get(l)
                .zip(v.get(r))
                .is_some_and(|(a, b)| a.center() == b.center())
        };
        if p.component_count() == 2
            && equal(&p.association_energy_over_k)
            && equal(&p.association_volume)
            && (p.fixed.association_active[l] != ASSOCIATION_ION_PAIR_EDGE
                || equal(&p.contact_distance_angstrom))
        {
            self
        } else {
            Self {
                strategy: Strategy::General,
                sites: [0; 4],
                ..self
            }
        }
    }
}

pub fn candidate(plan: &Plan, k_matrix: &[f64], budget: usize, out: &mut [f64]) -> Option<Action> {
    let n = out.len();
    let k = |i: usize, j: usize| k_matrix[i * n + j];
    let [mut i, mut ip, j, jp] = plan.sites;
    let strategy = plan.strategy;
    match strategy {
        Strategy::General => return None,
        Strategy::ReciprocalPair => {
            let (mut q, mut t) = (k(i, ip), k(ip, i));
            if q < t {
                std::mem::swap(&mut i, &mut ip);
                std::mem::swap(&mut q, &mut t);
            }
            let c = 1. + (q - t);
            let disc = c.hypot(2. * t.sqrt());
            out.fill(1.);
            out[i] = 1. / (0.5 * c + 0.5 * disc);
            out[ip] = 1. / (1. + t * out[i]);
            return Some(Action {
                strategy,
                sites: [i, ip, 0, 0],
                coefficients: [t, disc, 0., 0.],
                iterations: 0,
            });
        }
        Strategy::BalancedBinary => {}
    }
    let [a, b, c, d] = [k(i, ip), k(i, jp), k(j, ip), k(j, jp)];
    if ![a, b, c, d].iter().all(|v| v.is_finite() && *v >= 0.) {
        return None;
    }
    let root = |s: f64, k: f64| 1. / (0.5 * s + 0.5 * s.hypot(2. * k.sqrt()));
    let (mut lo, mut hi, mut v) = (0., 1., root(1., d));
    for iterations in 0..budget {
        let s = 1. + b * v;
        let u = root(s, a);
        let twice = 2. * (a * u);
        let inv = 1. / (s + twice);
        let h = v * (1. + c * u + d * v) - 1.;
        let slope = 1. + 2. * (d * v) + (c * u) * ((1. + twice) * inv);
        let trial = v - h / slope;
        if h.abs() <= n as f64 * f64::EPSILON || trial == v {
            out[i] = u;
            out[ip] = u;
            out[j] = v;
            out[jp] = v;
            return Some(Action {
                strategy,
                sites: plan.sites,
                coefficients: [inv, u * b, v * c, slope],
                iterations,
            });
        }
        if h < 0. {
            lo = v
        } else {
            hi = v
        }
        v = if lo < trial && trial < hi {
            trial
        } else {
            lo + 0.5 * (hi - lo)
        };
    }
    None
}
impl Action {
    pub fn symmetric_tangent(&self, rhs: &[f64], out: &mut [f64]) -> bool {
        let [i, ip, j, jp] = self.sites;
        if self.strategy != Strategy::BalancedBinary || rhs[i] != rhs[ip] || rhs[j] != rhs[jp] {
            return false;
        }
        let [inv, ub, vc, slope] = self.coefficients;
        let f = rhs[i] * inv;
        let dv = (rhs[j] - vc * f) / slope;
        let du = f - (ub * inv) * dv;
        if !du.is_finite() || !dv.is_finite() {
            return false;
        }
        out[i] = du;
        out[ip] = du;
        out[j] = dv;
        out[jp] = dv;
        true
    }
}
