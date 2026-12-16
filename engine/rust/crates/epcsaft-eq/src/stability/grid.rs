//! Integer simplex grids on a declared, already filtered species support.
use crate::problem::PhaseKind;
use std::collections::{HashMap, HashSet};

pub type Node = Vec<u64>;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GridError {
    InvalidSupport,
    InvalidDenominator,
    CountOverflow,
    ScaleOverflow,
    Ceiling { attempts: u64 },
}

fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

/// Number of weak compositions before coincident ion-pair nodes are merged.
pub fn count(m: u64, k: u64) -> Result<u64, GridError> {
    if k == 0 {
        return Ok(0);
    }
    let mut total = 1;
    for j in 1..=m.min(k - 1) {
        let divisor = gcd(total, j);
        let numerator = m
            .max(k - 1)
            .checked_add(j)
            .ok_or(GridError::CountOverflow)?;
        total = (total / divisor)
            .checked_mul(numerator / (j / divisor))
            .ok_or(GridError::CountOverflow)?;
    }
    Ok(total)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Vertex {
    pub i: usize,
    pub j: usize,
    pub left: u64,
    pub denominator: u64,
}

pub fn vertices(z: &[i32], support: &[usize]) -> Result<Vec<Vertex>, GridError> {
    let mut seen = HashSet::new();
    if support.iter().any(|&i| i >= z.len() || !seen.insert(i)) {
        return Err(GridError::InvalidSupport);
    }
    let mut list = Vec::new();
    for &i in support {
        if z[i] == 0 {
            list.push(Vertex {
                i,
                j: i,
                left: 1,
                denominator: 1,
            });
        }
        if z[i] > 0 {
            for &j in support.iter().filter(|&&j| z[j] < 0) {
                let (a, b) = (
                    u64::from(z[i].unsigned_abs()),
                    u64::from(z[j].unsigned_abs()),
                );
                let g = gcd(a, b);
                list.push(Vertex {
                    i,
                    j,
                    left: b / g,
                    denominator: (a + b) / g,
                });
            }
        }
    }
    Ok(list)
}

fn enumerate(list: &[Vertex], m: u64, multiple: u64, n: usize, mut emit: impl FnMut(Node)) {
    let mut weight = vec![0; list.len()];
    weight[0] = m;
    let last = weight.len() - 1;
    loop {
        let mut point = vec![0; n];
        for (v, w) in list.iter().zip(&weight) {
            let units = multiple / v.denominator * w;
            point[v.i] += units * v.left;
            point[v.j] += units * (v.denominator - v.left);
        }
        emit(point);
        if weight[last] == m {
            break;
        }
        let cursor = weight[..last].iter().rposition(|&w| w != 0).unwrap();
        let tail = weight[last];
        weight[last] = 0;
        weight[cursor] -= 1;
        weight[cursor + 1] = tail + 1;
    }
}

// Round a unit rational directly to binary64, even when the input integers
// exceed the exact integer range of binary64.
fn fraction(a: u64, b: u64) -> f64 {
    if a == 0 {
        return 0.0;
    }
    let mut shift = b.leading_zeros().abs_diff(a.leading_zeros());
    if (u128::from(a) << shift) < u128::from(b) {
        shift += 1;
    }
    let numerator = u128::from(a) << (shift + 52);
    let b = u128::from(b);
    let q = numerator / b;
    let twice = 2 * (numerator % b);
    let rounded = q + u128::from(twice > b || (twice == b && !q.is_multiple_of(2)));
    rounded as f64 * 2.0_f64.powi(-(shift as i32) - 52)
}

#[derive(Debug, Clone)]
pub struct Grid {
    pub denominator: u64,
    pub scale: u64,
    pub attempts: u64,
    pub nodes: Vec<Node>,
    pub rounding_bound: f64,
}
impl Grid {
    pub fn new(z: &[i32], support: &[usize], m: u64, ceiling: u64) -> Result<Self, GridError> {
        Ok(
            Schedule::new(z, &[(PhaseKind::Liquid, support)], m, ceiling)?
                .rows
                .remove(0)
                .1,
        )
    }
    fn build(list: &[Vertex], n: usize, m: u64, multiple: u64) -> Self {
        let k = list.len() as u64;
        let scale = m * multiple;
        let mut attempts = 0;
        let mut nodes = Vec::new();
        if !list.is_empty() {
            let mut seen = HashSet::new();
            enumerate(list, m, multiple, n, |node| {
                attempts += 1;
                if seen.insert(node.clone()) {
                    nodes.push(node)
                }
            });
        }
        let divisor = gcd(k, m);
        let ratio = if k <= m {
            fraction(k, m)
        } else if k - m < m {
            fraction(k, 2 * m) * 2.0
        } else {
            2.0
        };
        let rounding_bound = if (m / divisor).is_power_of_two() && k / divisor <= 1 << 53 {
            ratio
        } else {
            ratio.next_up().min(2.0)
        };
        Self {
            denominator: m,
            scale,
            attempts,
            nodes,
            rounding_bound,
        }
    }
    pub fn composition(&self, index: usize) -> Vec<f64> {
        self.nodes[index]
            .iter()
            .map(|&a| fraction(a, self.scale))
            .collect()
    }
}

/// All declared supports use the same rational scale. Check the aggregate
/// ceiling before enumeration or thermodynamic work.
#[derive(Debug)]
pub struct Schedule {
    pub attempts: u64,
    pub rows: Vec<(PhaseKind, Grid)>,
}
#[derive(Debug)]
pub struct RowEvidence {
    /// Local grid index to shared trial index.
    pub indices: Vec<usize>,
    pub coverage: Option<Coverage>,
    /// Shared trial index.
    pub best: Option<usize>,
}
#[derive(Debug)]
pub struct Evidence<T> {
    /// None marks an unvisited node. Failed evaluations remain in T.
    pub trials: Vec<Option<T>>,
    pub rows: Vec<RowEvidence>,
    /// Shared raw index and optional refinement in declared row order.
    pub refined: Vec<(usize, Option<T>)>,
}

impl Schedule {
    pub fn new(
        z: &[i32],
        supports: &[(PhaseKind, &[usize])],
        m: u64,
        ceiling: u64,
    ) -> Result<Self, GridError> {
        if m == 0 {
            return Err(GridError::InvalidDenominator);
        }
        if supports.is_empty() {
            return Err(GridError::InvalidSupport);
        }
        let mut attempts = 0u64;
        let mut lists = Vec::new();
        for &(kind, support) in supports {
            let list = vertices(z, support)?;
            attempts = attempts
                .checked_add(count(m, list.len() as u64)?)
                .ok_or(GridError::CountOverflow)?;
            lists.push((kind, list));
        }
        if attempts > ceiling {
            return Err(GridError::Ceiling { attempts });
        }
        let mut multiple = 1;
        for v in lists.iter().flat_map(|(_, list)| list) {
            multiple = (multiple / gcd(multiple, v.denominator))
                .checked_mul(v.denominator)
                .ok_or(GridError::ScaleOverflow)?;
        }
        if multiple > u64::MAX / 2 / m {
            return Err(GridError::ScaleOverflow);
        }
        let rows = lists
            .into_iter()
            .map(|(kind, list)| (kind, Grid::build(&list, z.len(), m, multiple)))
            .collect();
        Ok(Self { attempts, rows })
    }

    /// Visit each distinct (branch, composition) once, then optionally
    /// refine the lowest admitted molar TPD on each support.
    pub fn search<T>(
        &self,
        mut budget: usize,
        mut trial: impl FnMut(PhaseKind, &[f64]) -> T,
        score: impl Fn(&T) -> Option<f64>,
        refine: Option<&mut dyn FnMut(&T) -> T>,
    ) -> Evidence<T> {
        let mut shared = HashMap::new();
        let mut trials = Vec::new();
        let mut rows = Vec::new();
        for (kind, grid) in &self.rows {
            let mut indices = Vec::new();
            let mut admitted = Vec::new();
            let mut best = None;
            let mut minimum = f64::INFINITY;
            for (i, node) in grid.nodes.iter().enumerate() {
                let index = *shared
                    .entry((*kind == PhaseKind::Vapor, node))
                    .or_insert_with(|| {
                        let index = trials.len();
                        trials.push((budget > 0).then(|| {
                            budget -= 1;
                            trial(*kind, &grid.composition(i))
                        }));
                        index
                    });
                indices.push(index);
                let value = trials[index]
                    .as_ref()
                    .and_then(&score)
                    .filter(|v| v.is_finite());
                admitted.push(value.is_some());
                if let Some(v) = value
                    && v < minimum
                {
                    minimum = v;
                    best = Some(index);
                }
            }
            rows.push(RowEvidence {
                indices,
                coverage: coverage(&grid.nodes, &admitted, grid.scale),
                best,
            });
        }
        let mut refined = Vec::new();
        if let Some(f) = refine {
            for i in rows.iter().filter_map(|r| r.best) {
                refined.push((
                    i,
                    (budget > 0).then(|| {
                        budget -= 1;
                        f(trials[i].as_ref().unwrap())
                    }),
                ));
            }
        }
        Evidence {
            trials,
            rows,
            refined,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Coverage {
    pub distance: u64,
    pub gap: usize,
    pub admitted: usize,
}

fn partition(nodes: &[Node], order: &mut [usize], axis: usize) {
    if order.len() < 2 {
        return;
    }
    let (left, _, right) =
        order.select_nth_unstable_by_key(order.len() / 2, |&i| (nodes[i][axis], i));
    let next = (axis + 1) % nodes[0].len();
    partition(nodes, left, next);
    partition(nodes, right, next);
}

struct Query<'a> {
    nodes: &'a [Node],
    gap: &'a Node,
    bounds: Vec<(u64, u64)>,
    best: u64,
    index: usize,
}

impl Query<'_> {
    fn nearest(&mut self, order: &[usize], axis: usize, bound: u64) {
        if order.is_empty() || bound >= self.best {
            return;
        }
        let (left, rest) = order.split_at(order.len() / 2);
        let i = rest[0];
        let distance = self
            .gap
            .iter()
            .zip(&self.nodes[i])
            .map(|(a, b)| a.abs_diff(*b))
            .sum();
        if distance < self.best {
            self.best = distance;
            self.index = i;
        }
        let (lo, hi) = self.bounds[axis];
        let x = self.gap[axis];
        let cut = self.nodes[i][axis];
        let prior = x.abs_diff(x.clamp(lo, hi));
        for lower in [x <= cut, x > cut] {
            let (child, l, h) = if lower {
                (left, lo, cut)
            } else {
                (&rest[1..], cut, hi)
            };
            self.bounds[axis] = (l, h);
            self.nearest(
                child,
                (axis + 1) % self.gap.len(),
                bound - prior + x.abs_diff(x.clamp(l, h)),
            );
        }
        self.bounds[axis] = (lo, hi);
    }
}

/// Largest nearest-admitted L1 distance in integer units. None for an
/// empty admitted set or malformed simplex.
pub fn coverage(nodes: &[Node], admitted: &[bool], scale: u64) -> Option<Coverage> {
    let n = nodes.first()?.len();
    if n == 0
        || nodes.len() != admitted.len()
        || scale > u64::MAX / 2
        || nodes.iter().any(|row| {
            row.len() != n || row.iter().try_fold(0u64, |s, &a| s.checked_add(a)) != Some(scale)
        })
    {
        return None;
    }
    let mut order: Vec<_> = (0..nodes.len()).filter(|&i| admitted[i]).collect();
    let first = *order.first()?;
    partition(nodes, &mut order, 0);
    let mut worst = Coverage {
        distance: 0,
        gap: first,
        admitted: first,
    };
    let mut q = Query {
        nodes,
        gap: &nodes[first],
        bounds: vec![(0, scale); n],
        best: u64::MAX,
        index: first,
    };
    for (i, node) in nodes.iter().enumerate().filter(|(i, _)| !admitted[*i]) {
        q.gap = node;
        q.best = u64::MAX;
        q.nearest(&order, 0, 0);
        if q.best > worst.distance {
            worst = Coverage {
                distance: q.best,
                gap: i,
                admitted: q.index,
            };
        }
    }
    Some(worst)
}
