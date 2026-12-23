//! Bounded stability in partial molar densities. T, P and the parent
//! composition are specified inputs. The solved density is a root *hint*:
//! the pressure equation is enclosed again, independently of driver estimates.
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

/// K, Pa, molar fractions (normalized on entry), and mol/m³.
/// Composition is fixed, not an uncertain equilibrium output. The returned
/// certificate concerns this plane only, independent of any flash calculation.
pub struct CertifiedParent<'a> {
    pub temperature: f64,
    pub pressure: f64,
    pub composition: &'a [f64],
    pub density: f64,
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
    },
    Undecided {
        remaining_boxes: usize,
        lower_bound: f64,
    },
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

// Strict inclusion of the interval fixed-point map, with independently
// verified row contraction and a common eigenvalue lower bound. A diagonal
// preconditioner suffices for strictly diagonally dominant Hessians.
fn parent_bound(rho: &[I], a: J, at: &[I], point: J) -> Option<f64> {
    let mut m = f64::INFINITY;
    let mut norm = I::ZERO;
    for (i, &r) in rho.iter().enumerate() {
        let h = second(a, i, i);
        if h.lower() <= 0. || !h.is_finite() {
            return None;
        }
        let mut margin = h;
        let scale = I::point(mid(h)).recip();
        let mut step = at[i] - scale * point.get(i + 1);
        let mut contraction = I::ZERO;
        for (j, &s) in rho.iter().enumerate() {
            let entry = second(a, i, j);
            if i != j {
                margin -= entry.abs();
            }
            let c = diagonal(i, j) - scale * entry;
            contraction += c.abs();
            step += c * (s - at[j]);
        }
        if margin.lower() <= 0.
            || contraction.upper() >= 1.
            || step.lower() <= r.lower()
            || step.upper() >= r.upper()
        {
            return None;
        }
        m = m.min(margin.lower());
        norm += point.get(i + 1).abs().powi(2);
    }
    let bound = point.center() - norm / (I::point(2.) * I::point(m));
    bound.is_finite().then_some(bound.lower())
}

/// A decreasing coordinate can transfer to its upper face only when every
/// segment reaches that face. Retain straddling boxes, including all clipped
/// endpoints, until an enclosure of the entire intersection is available.
fn monotone_face(rho: &[I], packing: I, ceiling: f64, gradient: &[I]) -> Option<Vec<I>> {
    for (i, (&r, &g)) in rho.iter().zip(gradient).enumerate() {
        if r.lower() == r.upper() {
            continue;
        }
        let face = if g.lower() > 0. {
            r.lower()
        } else if g.upper() < 0. && packing.upper() <= ceiling {
            r.upper()
        } else {
            continue;
        };
        let mut next = rho.to_vec();
        next[i] = I::point(face);
        return Some(next);
    }
    None
}

// Coordinate interval Newton step on a rectangle. If a minimum is
// attained on a face the coordinate derivative has the corresponding
// one-sided sign. With H_ii > 0, projecting the Newton image onto the
// coordinate interval therefore retains both boundary and interior minima.
// This projection is invalid for a clipped segment.
fn interval_step(rho: &[I], center: &[I], a: J, c: J) -> Option<Vec<I>> {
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
    (next != rho).then_some(next)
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
    let missing = || Undecided {
        remaining_boxes: 1,
        lower_bound: f64::NEG_INFINITY,
    };
    let x = parent.composition;
    if x.len() != p.component_count()
        || x.iter()
            .chain([&parent.temperature, &parent.pressure, &parent.density])
            .any(|&v| v <= 0. || !v.is_finite())
    {
        return missing();
    }
    let total = sum(x.iter().copied().map(I::point));
    let x: Vec<_> = x.iter().map(|&v| I::point(v) / total).collect();
    let pressure = I::point(parent.pressure) / (I::point(R) * I::point(parent.temperature));
    if pressure.lower() <= 0.
        || !pressure.is_finite()
        || x.iter().any(|v| v.lower() <= 0. || !v.is_finite())
    {
        return missing();
    }
    if p.fixed.ideal_gas {
        // No packing ceiling. Each coordinate term is convex on [0,inf),
        // with its global minimum at rho_i = x_i P/(RT).
        return CertifiedStable {
            lower_bound: 0.,
            delta: 0.,
            boxes: 0,
        };
    }
    let Ok(chart) = Neutral::new(parent.temperature, p) else {
        return missing();
    };
    let Some(plane) = Plane::verify(&chart, &x, parent.density, pressure) else {
        return missing();
    };
    let Some(parent_point) = plane.distance(&chart, &plane.parent) else {
        return missing();
    };
    let limit = CLOSE_PACKING_FRACTION.value;
    let packing = chart.packing();
    let mut numerical = None;
    for candidate in options.candidates {
        let rho: Vec<_> = candidate.iter().copied().map(I::point).collect();
        if rho.len() != x.len() || dot(&rho, packing).upper() > limit {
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
                numerical = Some(NumericalWitness {
                    rho: candidate.clone(),
                    distance: value,
                    enclosure: point.center(),
                });
            }
        }
    }
    let domain: Vec<_> = packing
        .iter()
        .map(|&v| I::new(0., (I::point(limit) / v).upper()))
        .collect();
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
        if let Some(a) = plane.distance(&chart, &rho) {
            lower = lower.max(a.center().lower());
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
                    let mean = c.center()
                        + sum(rho
                            .iter()
                            .enumerate()
                            .map(|(i, &v)| a.get(i + 1) * (v - center[i])));
                    lower = lower.max(mean.lower());
                }
            }
            let parent_box = rho
                .iter()
                .zip(&plane.parent)
                .all(|(&r, &p)| r.intersect(p).is_some());
            if parent_box {
                if eta.upper() <= limit
                    && rho
                        .iter()
                        .zip(&plane.parent)
                        .all(|(&r, &p)| r.intersect(p) == Some(p))
                    && let Some(bound) = parent_bound(&rho, a, &plane.parent, parent_point)
                {
                    closed = closed.min(bound);
                    delta = delta.max(-bound);
                    continue;
                }
            } else if lower >= 0. {
                closed = closed.min(lower);
                continue;
            } else if let Some(face) = monotone_face(&rho, eta, limit, &a.lanes()[1..=rho.len()]) {
                queue.push_back((face, lower));
                continue;
            } else if eta.upper() <= limit
                && let Some(c) = center_value
                && let Some(next) = interval_step(&rho, &center, a, c)
            {
                queue.push_back((next, lower));
                continue;
            }
        }
        if let Some(children) = split(&rho, packing) {
            queue.extend(children.map(|child| (child, lower)));
        } else {
            queue.push_back((rho, lower));
            break;
        }
    }
    if let Some(result) = numerical {
        return result;
    }
    if queue.is_empty() && closed.is_finite() && closed >= -delta {
        CertifiedStable {
            lower_bound: closed,
            delta,
            boxes,
        }
    } else {
        Undecided {
            remaining_boxes: queue.len(),
            lower_bound: queue.iter().map(|v| v.1).fold(closed, f64::min),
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
    assert!(monotone_face(&rho, dot(&rho, &packing), 1., &gradient).is_none());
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
