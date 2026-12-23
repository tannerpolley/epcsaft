//! Bounded stability in partial molar densities. T, P and the parent
//! composition are specified inputs. The solved density is a root *hint*:
//! the pressure equation is enclosed again, independently of driver estimates.
use crate::math::{LuControls, Matrix, cholesky};
use epcsaft_core::{
    Scalar, implicit::Lanes, interval::Interval as I, jet::StateJet,
    numerical_policy::CLOSE_PACKING_FRACTION, physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
pub use epcsaft_eos::helmholtz::enclosure::Unsupported;
use epcsaft_eos::helmholtz::enclosure::{Neutral, unsupported};
use epcsaft_eos::ideal::mechanical_range;
use epcsaft_props::{DerivativeOrder, HelmholtzModel};
use std::collections::VecDeque;
type J = StateJet<I, 10>;

/// Positive molar fractions (normalized on entry) and a density hint in mol/m³.
pub struct CertifiedPhase<'a> {
    pub composition: &'a [f64],
    pub density: f64,
}

/// The first phase defines the nominal plane at T (K), P (Pa). Supply
/// verified absolute half-widths about that plane for a solved state.
pub struct CertifiedParent<'a> {
    pub temperature: f64,
    pub pressure: f64,
    pub phases: Vec<CertifiedPhase<'a>>,
    /// Chemical potentials divided by RT, dimensionless, one per component.
    pub plane_uncertainty_over_rt: Vec<f64>,
    /// Pressure divided by RT, mol/m³.
    pub pressure_uncertainty_over_rt: f64,
}

impl<'a> CertifiedParent<'a> {
    /// A specified composition and pressure, independent of a flash solve.
    pub fn exact(temperature: f64, pressure: f64, composition: &'a [f64], density: f64) -> Self {
        Self {
            temperature,
            pressure,
            phases: vec![CertifiedPhase {
                composition,
                density,
            }],
            plane_uncertainty_over_rt: vec![0.; composition.len()],
            pressure_uncertainty_over_rt: 0.,
        }
    }
}

pub struct CertifiedOptions<'a> {
    pub boxes: usize,
    /// Optional candidate partial densities (mol/m³), e.g. from a grid.
    pub candidates: &'a [Vec<f64>],
}
/// Distances, bounds and allowances are in mol/m³ (energy density / RT).
#[derive(Debug)]
pub enum CertifiedOutcome {
    CertifiedStable {
        lower_bound: f64,
        delta: f64,
        boxes: usize,
    },
    CertifiedUnstable {
        rho: Vec<f64>,
        distance: I,
    },
    NumericalWitness {
        rho: Vec<f64>,
        distance: f64,
        enclosure: I,
        remaining_boxes: usize,
        lower_bound: f64,
    },
    Undecided {
        remaining_boxes: usize,
        lower_bound: f64,
    },
    InvalidInput,
    Unsupported(Unsupported),
}

fn sum(v: impl Iterator<Item = I>) -> I {
    v.fold(I::ZERO, |a, b| a + b)
}
fn dot(a: &[I], b: &[I]) -> I {
    sum(a.iter().zip(b).map(|(&x, &y)| x * y))
}
fn mid(x: I) -> f64 {
    x.lower().midpoint(x.upper())
}
fn diagonal(i: usize, j: usize) -> I {
    if i == j { I::ONE } else { I::ZERO }
}
fn second(a: J, i: usize, j: usize) -> I {
    a.get(J::pair_lane(i, j).unwrap())
}

/// Exact extrema in each coordinate, rounded outward. The global lower
/// bound zero follows from convexity with equality at the reference.
pub fn ideal_distance(rho: &[I], reference: &[I]) -> I {
    if rho.len() != reference.len()
        || rho.iter().any(|r| r.lower() < 0.)
        || reference.iter().any(|r| r.lower() <= 0.)
    {
        return I::WHOLE;
    }
    let value = sum(rho
        .iter()
        .zip(reference)
        .map(|(&t, &s)| mechanical_range(t, s) + s));
    I::new(value.lower().max(0.), value.upper())
}

struct Plane {
    parent: Vec<I>,
    mu: Vec<I>,
    pressure: I,
}
impl Plane {
    fn distance(&self, chart: &Neutral, rho: &[I]) -> Option<J> {
        let mut a = chart.residual(rho).ok()?;
        let mut value = a.center() + self.pressure;
        for (i, (&r, &mu)) in rho.iter().zip(&self.mu).enumerate() {
            // Keep the full plane interval in every product. Its radius
            // contributes at most rho_hi * e_mu, plus e_P for the offset.
            value += mechanical_range(r, I::ONE) - r * mu;
            let log = if r.lower() == 0. {
                I::new(
                    f64::NEG_INFINITY,
                    if r.upper() == 0. {
                        f64::NEG_INFINITY
                    } else {
                        I::point(r.upper()).log().upper()
                    },
                )
            } else {
                r.log()
            };
            a.set(i + 1, a.get(i + 1) + log - mu);
            let lane = J::pair_lane(i, i)?;
            a.set(lane, a.get(lane) + r.recip());
        }
        a.set(0, value);
        Some(a)
    }

    fn verify(chart: &Neutral, x: &[I], density: f64, pressure: I) -> Option<Self> {
        // P/(RT) = rho + rho_i Ares_i - Ares. Its derivative along
        // fixed composition is 1 + sum_ij rho_i Ares_ij x_j.
        let pressure_row = |n: I| {
            let r: Vec<_> = x.iter().map(|&v| n * v).collect();
            if dot(&r, chart.packing()).upper() > CLOSE_PACKING_FRACTION.value {
                return None;
            }
            let a = chart.residual(&r).ok()?;
            let value = n + sum(r.iter().enumerate().map(|(i, &v)| v * a.get(i + 1)))
                - a.center()
                - pressure;
            let slope = I::ONE
                + sum(r.iter().enumerate().map(|(i, &v)| {
                    v * sum(x.iter().enumerate().map(|(j, &w)| w * second(a, i, j)))
                }));
            Some((value, slope))
        };
        let n = I::point(density);
        let (f, slope) = pressure_row(n)?;
        if slope.lower() <= 0. {
            return None;
        }
        // Strict interval Newton inclusion verifies existence and uniqueness.
        // Widen only the proposal. No residual estimate enters the proof.
        let radius = (f / slope).abs().upper().max(density.next_up() - density);
        let search = n + I::new(-radius, radius) * I::point(2.);
        if search.lower() <= 0. {
            return None;
        }
        let (_, slope) = pressure_row(search)?;
        if slope.lower() <= 0. {
            return None;
        }
        let root = n - f / slope;
        if root.lower() <= search.lower() || root.upper() >= search.upper() {
            return None;
        }
        let parent: Vec<_> = x.iter().map(|&v| v * root).collect();
        let a = chart.residual(&parent).ok()?;
        let mu: Vec<_> = parent
            .iter()
            .enumerate()
            .map(|(i, r)| r.log() + a.get(i + 1))
            .collect();
        if !mu.iter().all(|v| v.is_finite()) {
            return None;
        }
        Some(Self {
            parent,
            mu,
            pressure,
        })
    }
}

// The point factor only proposes a change of coordinates. All uses of
// W = L^-1 in the curvature and fixed-point proofs are enclosed afresh.
fn parent_bound(rho: &[I], a: J, at: &[I], point: J) -> Option<f64> {
    let n = rho.len();
    let h = Matrix::from_fn(n, n, |i, j| mid(second(a, i, j)));
    let l = cholesky(
        &h,
        LuControls {
            pivot_tolerance: 0.,
            residual_tolerance: 0.,
        },
    )
    .ok()?;
    let mut inverse = Matrix::identity(n);
    for i in 0..n {
        for j in 0..=i {
            inverse[(i, j)] = (inverse[(i, j)]
                - (j..i).map(|k| l[(i, k)] * inverse[(k, j)]).sum::<f64>())
                / l[(i, i)];
        }
    }
    let w = |i, j| I::point(inverse[(i, j)]);
    let mut mu = f64::INFINITY;
    let mut norm = I::ZERO;
    for (i, &axis) in rho.iter().enumerate() {
        // Gershgorin on W H W^T. In these coordinates the linear term is W g.
        let wh = |j| sum((0..n).map(|k| w(i, k) * second(a, k, j)));
        let curvature = |j| sum((0..n).map(|k| wh(k) * w(j, k)));
        let margin = curvature(i) - sum((0..n).filter(|&j| j != i).map(|j| curvature(j).abs()));
        if margin.lower() <= 0. {
            return None;
        }
        mu = mu.min(margin.lower());
        norm += sum((0..n).map(|j| w(i, j) * point.get(j + 1)))
            .abs()
            .powi(2);

        // Strict inclusion and contraction for x -> x - W^T W grad D(x).
        let pre = |j| sum((0..n).map(|k| w(k, i) * w(k, j)));
        let mut step = at[i] - sum((0..n).map(|j| pre(j) * point.get(j + 1)));
        let mut contraction = I::ZERO;
        for (j, &v) in rho.iter().enumerate() {
            let c = diagonal(i, j) - sum((0..n).map(|k| pre(k) * second(a, k, j)));
            step += c * (v - at[j]);
            contraction += c.abs();
        }
        if contraction.upper() >= 1. || step.lower() <= axis.lower() || step.upper() >= axis.upper()
        {
            return None;
        }
    }
    let bound = point.center() - norm / (I::point(2.) * I::point(mu));
    bound.is_finite().then_some(bound.lower())
}

struct Neighborhood {
    region: Vec<I>,
    bound: f64,
    delta: f64,
}

// Grow from rounding scale, independent of the subdivision grid. A tiny
// proposal may fail inclusion until it spans the whole stationary enclosure.
fn neighborhood(
    chart: &Neutral,
    plane: &Plane,
    at: &[I],
    parent: &CertifiedParent<'_>,
) -> Option<Neighborhood> {
    let point = plane.distance(chart, at)?;
    let mut radius = at.iter().map(|&r| mid(r)).fold(0., f64::max) * f64::EPSILON.sqrt();
    let mut best = None;
    while radius > 0. {
        let region: Vec<_> = at.iter().map(|&r| r + I::new(-radius, radius)).collect();
        if region.iter().any(|r| r.lower() <= 0.)
            || dot(&region, chart.packing()).upper() > CLOSE_PACKING_FRACTION.value
        {
            break;
        }
        if let Some(bound) = plane
            .distance(chart, &region)
            .and_then(|a| parent_bound(&region, a, at, point))
        {
            // The bound uses the widened plane in both D(at) and g.
            // Even for a positive nominal offset at a coexisting parent,
            // report at least the plane allowance over the entire region.
            let allowance = I::point(parent.pressure_uncertainty_over_rt)
                + sum(region
                    .iter()
                    .zip(&parent.plane_uncertainty_over_rt)
                    .map(|(&r, &e)| I::point(r.upper()) * I::point(e)));
            best = Some(Neighborhood {
                region,
                bound,
                delta: (-bound).max(allowance.upper()),
            });
        } else if best.is_some() {
            break;
        }
        radius *= 2.;
    }
    best
}

/// A global minimizer cannot have a strictly descending feasible direction.
/// Subdivision faces are shared with the neighbor, so do not requeue their
/// constrained minima. Only a physical face can stop descent. In particular
/// increasing density must remain feasible even at the box's upper corner.
fn has_descent(rho: &[I], packing: I, ceiling: f64, gradient: &[I]) -> bool {
    rho.iter().zip(gradient).any(|(&r, &g)| {
        (g.lower() > 0. && r.lower() > 0.) || (g.upper() < 0. && packing.upper() < ceiling)
    })
}

// Coordinate interval Newton step on a rectangle. If a minimum is
// attained on a face the coordinate derivative has the corresponding
// one-sided sign. With H_ii > 0, projecting the Newton image onto the
// coordinate interval therefore retains both boundary and interior minima.
// This projection is invalid for a clipped segment.
fn interval_step(rho: &[I], center: &[I], a: J, c: J, eta: I, limit: f64) -> Option<Vec<I>> {
    if eta.upper() > limit {
        return None;
    }
    let mut next = rho.to_vec();
    for (i, &axis) in rho.iter().enumerate() {
        let d = second(a, i, i);
        if d.lower() <= 0. || !d.is_finite() {
            continue;
        }
        let offset = c.get(i + 1)
            + sum(rho
                .iter()
                .enumerate()
                .filter(|&(j, _)| i != j)
                .map(|(j, &v)| second(a, i, j) * (v - center[j])));
        let image = center[i] - offset / d;
        let project = |x: f64| x.clamp(axis.lower(), axis.upper());
        next[i] = I::new(project(image.lower()), project(image.upper()));
    }
    // Requeue only if some axis shrinks at least as much as a bisection.
    // Otherwise bisect the original box to avoid near-identity iterations.
    let width = |r: &I| r.upper() - r.lower();
    rho.iter()
        .zip(&next)
        .any(|(old, new)| width(old) > 0. && width(new) <= width(old).midpoint(0.))
        .then_some(next)
}

fn split(rho: &[I], packing: &[I]) -> Option<[Vec<I>; 2]> {
    let (i, &r) = rho
        .iter()
        .enumerate()
        .filter(|(_, r)| r.lower() < mid(**r) && mid(**r) < r.upper())
        .max_by(|(i, a), (j, b)| {
            let width = |i: usize, r: I| (r.upper() - r.lower()) * packing[i].upper();
            width(*i, **a).total_cmp(&width(*j, **b))
        })?;
    let mut pair = [rho.to_vec(), rho.to_vec()];
    pair[0][i] = I::new(r.lower(), mid(r));
    pair[1][i] = I::new(mid(r), r.upper());
    Some(pair)
}

pub fn stability_test_certified(
    model: &HelmholtzModel,
    parent: &CertifiedParent<'_>,
    options: &CertifiedOptions<'_>,
) -> CertifiedOutcome {
    use CertifiedOutcome::*;
    let p = model.parameters();
    if let Some(reason) = unsupported(p) {
        return Unsupported(reason);
    }
    let n = p.component_count();
    let errors = &parent.plane_uncertainty_over_rt;
    let ep = parent.pressure_uncertainty_over_rt;
    if parent.phases.is_empty()
        || errors.len() != n
        || errors
            .iter()
            .chain([&ep])
            .any(|&v| v < 0. || !v.is_finite())
        || [parent.temperature, parent.pressure]
            .iter()
            .any(|&v| v <= 0. || !v.is_finite())
        || options
            .candidates
            .iter()
            .any(|v| v.len() != n || v.iter().any(|&r| r < 0. || !r.is_finite()))
    {
        return InvalidInput;
    }
    let pressure = I::point(parent.pressure) / (I::point(R) * I::point(parent.temperature));
    if pressure.lower() <= 0. || !pressure.is_finite() {
        return InvalidInput;
    }
    let mut compositions = Vec::new();
    for phase in &parent.phases {
        let x = phase.composition;
        if x.len() != n
            || x.iter()
                .chain([&phase.density])
                .any(|&v| v <= 0. || !v.is_finite())
        {
            return InvalidInput;
        }
        let total = sum(x.iter().copied().map(I::point));
        let x: Vec<_> = x.iter().map(|&v| I::point(v) / total).collect();
        if x.iter().any(|v| v.lower() <= 0. || !v.is_finite()) {
            return InvalidInput;
        }
        compositions.push(x);
    }
    if p.fixed.ideal_gas {
        // On [0,inf) the worst plane shifts each minimizer from s_i to
        // s_i exp(e_i), lowering the minimum by s_i (exp(e_i) - 1).
        let x = &compositions[0];
        if compositions
            .iter()
            .skip(1)
            .any(|y| y.iter().zip(x).any(|(&v, &u)| v.intersect(u).is_none()))
        {
            return InvalidInput;
        }
        let delta = I::point(ep)
            + pressure
                * sum(x
                    .iter()
                    .zip(errors)
                    .filter(|&(_, e)| *e > 0.)
                    .map(|(&v, &e)| v * (I::point(e).exp() - I::ONE)));
        if !delta.is_finite() {
            return InvalidInput;
        }
        return CertifiedStable {
            lower_bound: -delta.upper(),
            delta: delta.upper(),
            boxes: 0,
        };
    }
    let Ok(chart) = Neutral::new(parent.temperature, p) else {
        return InvalidInput;
    };
    let mut phases = compositions
        .iter()
        .zip(&parent.phases)
        .map(|(x, phase)| Plane::verify(&chart, x, phase.density, pressure));
    let Some(Some(mut plane)) = phases.next() else {
        return InvalidInput;
    };
    plane.pressure += I::new(-ep, ep);
    for (mu, &e) in plane.mu.iter_mut().zip(errors) {
        *mu += I::new(-e, e);
    }
    if !plane.pressure.is_finite() || !plane.mu.iter().all(|v| v.is_finite()) {
        return InvalidInput;
    }
    let mut parents = vec![plane.parent.clone()];
    for other in phases {
        let Some(other) = other else {
            return InvalidInput;
        };
        // A distinct pressure root alone does not establish coexistence.
        if other
            .mu
            .iter()
            .zip(&plane.mu)
            .any(|(&x, &y)| x.intersect(y).is_none())
        {
            return InvalidInput;
        }
        parents.push(other.parent);
    }
    let limit = CLOSE_PACKING_FRACTION.value;
    let packing = chart.packing();
    let mut numerical = None;
    for candidate in options.candidates {
        let rho: Vec<_> = candidate.iter().copied().map(I::point).collect();
        if dot(&rho, packing).upper() > limit {
            continue;
        }
        let Some(point) = plane.distance(&chart, &rho) else {
            continue;
        };
        if point.center().upper() < 0. {
            return CertifiedUnstable {
                rho: candidate.clone(),
                distance: point.center(),
            };
        }
        if point.center().lower() < 0.
            && candidate.iter().all(|&v| v > 0.)
            && let Ok(e) = model.evaluate(parent.temperature, 1., candidate, DerivativeOrder::Value)
        {
            let value = e.value
                + mid(pressure)
                + candidate
                    .iter()
                    .zip(&plane.mu)
                    .map(|(&r, &mu)| r * (r.ln() - 1. - mid(mu)))
                    .sum::<f64>();
            if value < 0. && value.is_finite() {
                numerical = Some((candidate.clone(), value, point.center()));
            }
        }
    }
    let domain: Vec<_> = packing
        .iter()
        .map(|&v| I::new(0., (I::point(limit) / v).upper()))
        .collect();
    let neighborhoods: Vec<_> = parents
        .iter()
        .filter_map(|at| neighborhood(&chart, &plane, at, parent))
        .collect();
    let mut retained = Vec::new();
    let mut queue = VecDeque::from([(domain, f64::NEG_INFINITY)]);
    let mut closed = f64::INFINITY;
    let mut delta: f64 = 0.;
    let mut boxes = 0;
    while boxes < options.boxes
        && let Some((rho, mut lower)) = queue.pop_front()
    {
        boxes += 1;
        let eta = dot(&rho, packing);
        if eta.lower() > limit {
            continue;
        }
        if let Some(proof) = neighborhoods.iter().find(|proof| {
            rho.iter()
                .zip(&proof.region)
                .all(|(&r, &p)| r.intersect(p) == Some(r))
        }) {
            closed = closed.min(proof.bound);
            delta = delta.max(proof.delta);
            continue;
        }
        if let Some(mut a) = plane.distance(&chart, &rho) {
            lower = lower.max(a.center().lower());
            if lower >= 0. {
                closed = closed.min(lower);
                continue;
            }
            let center: Vec<_> = rho.iter().map(|&r| I::point(mid(r))).collect();
            let center_value = (dot(&center, packing).upper() <= limit)
                .then(|| plane.distance(&chart, &center))
                .flatten();
            if let Some(c) = center_value {
                if c.center().upper() < 0. {
                    return CertifiedUnstable {
                        rho: center.iter().map(|r| r.lower()).collect(),
                        distance: c.center(),
                    };
                }
                // Mean value on a segment in the feasible convex domain.
                // Never multiply an unbounded ideal gradient on a zero face.
                if rho.iter().all(|r| r.lower() > 0.) {
                    // Enclose gradient variation along the same segment.
                    // Integrating the linear variation gives the 1/2 factor.
                    let mut taylor = c.center();
                    for (i, &v) in rho.iter().enumerate() {
                        let change = sum(rho
                            .iter()
                            .enumerate()
                            .map(|(j, &r)| second(a, i, j) * (r - center[j])));
                        if let Some(g) = a.get(i + 1).intersect(c.get(i + 1) + change) {
                            a.set(i + 1, g);
                        }
                        taylor += (c.get(i + 1) + I::point(0.5) * change) * (v - center[i]);
                    }
                    let mean = c.center()
                        + sum(rho
                            .iter()
                            .enumerate()
                            .map(|(i, &v)| a.get(i + 1) * (v - center[i])));
                    lower = lower.max(mean.lower()).max(taylor.lower());
                }
            }
            if lower >= 0. {
                closed = closed.min(lower);
                continue;
            } else if has_descent(&rho, eta, limit, &a.lanes()[1..=rho.len()]) {
                continue;
            } else if let Some(c) = center_value
                && let Some(next) = interval_step(&rho, &center, a, c, eta, limit)
            {
                queue.push_back((next, lower));
                continue;
            }
        }
        if let Some(children) = split(&rho, packing) {
            queue.extend(children.map(|child| (child, lower)));
        } else {
            retained.push((rho, lower));
        }
    }
    let remaining_boxes = queue.len() + retained.len();
    let lower_bound = queue
        .iter()
        .chain(&retained)
        .map(|v| v.1)
        .fold(closed, f64::min);
    if remaining_boxes == 0 && closed.is_finite() && closed >= -delta {
        CertifiedStable {
            lower_bound,
            delta,
            boxes,
        }
    } else if remaining_boxes > 0
        && let Some((rho, distance, enclosure)) = numerical
    {
        NumericalWitness {
            rho,
            distance,
            enclosure,
            remaining_boxes,
            lower_bound,
        }
    } else {
        Undecided {
            remaining_boxes,
            lower_bound,
        }
    }
}

#[test]
fn clipped_decreasing_segments_keep_the_packing_face() {
    let rho = [I::new(0., 0.8), I::new(0.1, 0.5)];
    let packing = [I::ONE; 2];
    // Enclose the specified decimal rationals, including the two
    // analytically known endpoints, before evaluating the polynomial.
    let decimal = |n| I::point(n) / I::point(100.);
    let distance = |a: I, b: I| decimal(99.) - a - b + (b - decimal(40.)).powi(2);
    let gradient = [-I::ONE, -I::ONE + I::point(2.) * (rho[1] - I::point(0.4))];
    assert!(!has_descent(&rho, dot(&rho, &packing), 1., &gradient));
    // On the full rectangle the coordinate Newton image projects b to
    // 0.5, dropping the constrained minimum at b=0.4. Exercise the
    // production guard and verify the same step is active without clipping.
    let center = rho.map(|v| I::point(mid(v)));
    let mut a = J::constant(distance(rho[0], rho[1]));
    a.set(J::pair_lane(1, 1).unwrap(), I::point(2.));
    let mut c = J::constant(distance(center[0], center[1]));
    c.set(2, -I::ONE + I::point(2.) * (center[1] - decimal(40.)));
    let eta = dot(&rho, &packing);
    assert!(interval_step(&rho, &center, a, c, eta, 1.).is_none());
    let projected = interval_step(&rho, &center, a, c, eta, 2.).unwrap();
    assert!(!projected[1].contains(0.4));
    let inner = distance(decimal(80.), decimal(20.));
    assert!(inner.contains(0.03) && inner.lower() > 0.);
    let face = distance(decimal(60.), decimal(40.));
    assert!(face.contains(-0.01) && face.upper() < 0.);
    let mut box_at_min = rho.to_vec();
    for _ in 0..32 {
        let children = split(&box_at_min, &packing).unwrap();
        box_at_min = children
            .into_iter()
            .find(|v| v[0].contains(0.6) && v[1].contains(0.4))
            .unwrap();
        assert!(dot(&box_at_min, &packing).lower() <= 1.);
        assert!(distance(box_at_min[0], box_at_min[1]).contains(-0.01));
    }
    assert!(distance(box_at_min[0], box_at_min[1]).upper() < 0.);
}
