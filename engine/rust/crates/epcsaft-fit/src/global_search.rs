//! Fixed-stream box sampling, frozen-generation differential evolution and local fits.
use crate::{
    bootstrap::RefitStart,
    workers::{Execution, FitBatch, FitError, FitResult, Task, run_fit_candidates},
};

const ZERO: f64 = 0.0;
const ONE: f64 = 1.0;
const MAX_WEIGHT: f64 = 2.0;
const STATE: usize = 312;
/// The 64-bit Mersenne Twister with the standard single-word seed initialization.
pub struct Mt19937_64 {
    words: [u64; STATE],
    index: usize,
}
impl Mt19937_64 {
    pub fn new(seed: u64) -> Self {
        let mut words = [0; STATE];
        words[0] = seed;
        for i in 1..STATE {
            let prev = words[i - 1];
            words[i] = (prev ^ (prev >> 62))
                .wrapping_mul(6364136223846793005)
                .wrapping_add(i as u64);
        }
        Self {
            words,
            index: STATE,
        }
    }
    pub fn next_u64(&mut self) -> u64 {
        if self.index == STATE {
            const LOW: u64 = (1 << 31) - 1;
            for i in 0..STATE {
                let bits = (self.words[i] & !LOW) | (self.words[(i + 1) % STATE] & LOW);
                self.words[i] = self.words[(i + 156) % STATE]
                    ^ (bits >> 1)
                    ^ if bits & 1 != 0 { 0xb5026f5aa96619e9 } else { 0 };
            }
            self.index = 0;
        }
        let mut x = self.words[self.index];
        self.index += 1;
        x ^= (x >> 29) & 0x5555555555555555;
        x ^= (x << 17) & 0x71d67fffeda60000;
        x ^= (x << 37) & 0xfff7eee000000000;
        x ^ (x >> 43)
    }
    pub(crate) fn integer(&mut self, count: usize) -> usize {
        let bound = count as u64;
        let floor = bound.wrapping_neg() % bound;
        loop {
            let bits = self.next_u64();
            if bits >= floor {
                return (bits % bound) as usize;
            }
        }
    }
    pub(crate) fn uniform(&mut self) -> f64 {
        unit(self.next_u64())
    }
}
fn unit(bits: u64) -> f64 {
    (bits >> 11) as f64 / (1u64 << 53) as f64
}
fn in_box(lower: f64, upper: f64, fraction: f64) -> f64 {
    let span = upper - lower;
    if span.is_finite() {
        (lower + fraction * span).clamp(lower, upper)
    } else {
        (1.0 - fraction) * lower + fraction * upper
    }
}
// Dimensions 2 through 32 of Joe and Kuo's new-joe-kuo-6.21201.
// https://web.maths.unsw.edu.au/~fkuo/sobol/
//
// Copyright(c) 2008, Frances Y. Kuo and Stephen Joe
// All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are met:
//
//     * Redistributions of source code must retain the above copyright
//       notice, this list of conditions and the following disclaimer.
//
//     * Redistributions in binary form must reproduce the above copyright
//       notice, this list of conditions and the following disclaimer in the
//       documentation and/or other materials provided with the distribution.
//
//     * Neither the names of the copyright holders nor the names of the
//       University of New South Wales and the University of Waikato
//       and its contributors may be used to endorse or promote products derived
//       from this software without specific prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS ``AS IS'' AND ANY
// EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
// WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
// DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDERS BE LIABLE FOR ANY
// DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
// (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
// LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
// ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
// (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
// SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

const SEEDS: [(u64, &[u64]); 31] = [
    (0, &[1]),
    (1, &[1, 3]),
    (1, &[1, 3, 1]),
    (2, &[1, 1, 1]),
    (1, &[1, 1, 3, 3]),
    (4, &[1, 3, 5, 13]),
    (2, &[1, 1, 5, 5, 17]),
    (4, &[1, 1, 5, 5, 5]),
    (7, &[1, 1, 7, 11, 19]),
    (11, &[1, 1, 5, 1, 1]),
    (13, &[1, 1, 1, 3, 11]),
    (14, &[1, 3, 5, 5, 31]),
    (1, &[1, 3, 3, 9, 7, 49]),
    (13, &[1, 1, 1, 15, 21, 21]),
    (16, &[1, 3, 1, 13, 27, 49]),
    (19, &[1, 1, 1, 15, 7, 5]),
    (22, &[1, 3, 1, 15, 13, 25]),
    (25, &[1, 1, 5, 5, 19, 61]),
    (1, &[1, 3, 7, 11, 23, 15, 103]),
    (4, &[1, 3, 7, 13, 13, 15, 69]),
    (7, &[1, 1, 3, 13, 7, 35, 63]),
    (8, &[1, 3, 5, 9, 1, 25, 53]),
    (14, &[1, 3, 1, 13, 9, 35, 107]),
    (19, &[1, 3, 1, 5, 27, 61, 31]),
    (21, &[1, 1, 5, 11, 19, 41, 61]),
    (28, &[1, 3, 5, 3, 3, 13, 69]),
    (31, &[1, 1, 7, 13, 1, 19, 1]),
    (32, &[1, 3, 7, 5, 13, 19, 59]),
    (37, &[1, 1, 3, 9, 25, 29, 41]),
    (41, &[1, 3, 5, 13, 23, 1, 55]),
    (42, &[1, 3, 7, 3, 13, 59, 17]),
];
fn directions(d: usize) -> [u64; 64] {
    if d == 0 {
        return std::array::from_fn(|j| 1 << (63 - j));
    }
    let (polynomial, initial) = SEEDS[d - 1];
    let degree = initial.len();
    let mut axis = [0; 64];
    for (j, &v) in initial.iter().enumerate() {
        axis[j] = v << (63 - j)
    }
    for j in degree..64 {
        axis[j] = axis[j - degree] ^ (axis[j - degree] >> degree);
        for k in 1..degree {
            if polynomial >> (degree - 1 - k) & 1 != 0 {
                axis[j] ^= axis[j - k]
            }
        }
    }
    axis
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GlobalSampler {
    Sobol,
    LatinHypercube,
}
#[derive(Debug, Clone, Copy)]
pub struct DifferentialEvolution {
    pub population: usize,
    pub generations: usize,
    pub differential_weight: f64,
    pub crossover: f64,
}
#[derive(Debug, Clone, Copy)]
pub struct GlobalFitControls {
    pub sampler: GlobalSampler,
    pub sample_count: usize,
    pub seed: u64,
    pub de: Option<DifferentialEvolution>,
    pub polish_count: usize,
    pub cluster_distance: f64,
    pub screen_evaluation_budget: usize,
    pub maximum_iterations: usize,
    pub maximum_elapsed_time_seconds: f64,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GlobalSampleStage {
    Screened,
    Evolved,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum GlobalBudgetStop {
    #[default]
    None,
    Evaluations,
    Time,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum GlobalDeStatus {
    #[default]
    NotRequested,
    InsufficientPopulation,
    Completed,
    Stopped,
}

#[derive(Debug, Clone, PartialEq)]
pub struct GlobalCost {
    pub cost: Option<f64>,
    pub status: String,
    pub cause: String,
}
impl GlobalCost {
    pub fn available(cost: f64) -> Self {
        Self {
            cost: Some(cost),
            status: "available".into(),
            cause: String::new(),
        }
    }
    pub fn refused(status: impl Into<String>, cause: impl Into<String>) -> Self {
        Self {
            cost: None,
            status: status.into(),
            cause: cause.into(),
        }
    }
}
#[derive(Debug, Clone, PartialEq)]
pub struct GlobalSample {
    pub point: Vec<f64>,
    pub evaluation: GlobalCost,
    pub stage: GlobalSampleStage,
}
#[derive(Debug, PartialEq)]
pub struct GlobalPolish<T = ()> {
    pub result: T,
    pub sample: Option<usize>,
    pub declared_start: bool,
    pub fit: RefitStart,
}
#[derive(Debug, PartialEq)]
pub struct GlobalMinimum {
    pub members: Vec<usize>,
    pub best: usize,
    pub cost: f64,
}
#[derive(Debug, Default, PartialEq)]
pub struct GlobalFitResult<T = ()> {
    pub samples: Vec<GlobalSample>,
    pub generations: Vec<f64>,
    pub de_status: GlobalDeStatus,
    pub de_requested_population: usize,
    pub successful_screen_samples: usize,
    pub selected: Vec<usize>,
    pub polished: Vec<GlobalPolish<T>>,
    pub minima: Vec<GlobalMinimum>,
    pub best: Option<usize>,
    pub screen_evaluations: usize,
    pub polish_evaluations: usize,
    pub budget_stop: GlobalBudgetStop,
    pub declared_start_guarantee_established: bool,
}
pub trait GlobalEvaluator {
    fn evaluate(&mut self, point: &[f64]) -> GlobalCost;
}
impl<F: FnMut(&[f64]) -> GlobalCost> GlobalEvaluator for F {
    fn evaluate(&mut self, point: &[f64]) -> GlobalCost {
        self(point)
    }
}
pub trait GlobalOptimizer: GlobalEvaluator {
    type Evidence: Default + Send + Sync;
    fn polish(
        &mut self,
        point: &[f64],
        iterations: usize,
        task: &Task<'_>,
    ) -> FitResult<(RefitStart, Self::Evidence)>;
}
pub type GlobalBox = (Vec<f64>, Vec<f64>);
fn close(a: &[f64], b: &[f64], distance: f64) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| (x - y).abs() <= distance)
}
fn validate(start: &[f64], bounds: &GlobalBox, c: &GlobalFitControls) -> FitResult<()> {
    if start.is_empty() || start.len() != bounds.0.len() || start.len() != bounds.1.len() {
        return Err(FitError::Invalid("invalid global search dimension"));
    }
    if c.sampler == GlobalSampler::Sobol && start.len() > SEEDS.len() + 1 {
        return Err(FitError::Invalid("Sobol exceeds the 32-dimensional limit"));
    }
    if let Some(i) = start.iter().enumerate().position(|(i, x)| {
        !bounds.0[i].is_finite()
            || !bounds.1[i].is_finite()
            || !(bounds.0[i]..=bounds.1[i]).contains(x)
    }) {
        return Err(FitError::InvalidCoordinate(i));
    }
    if !c.cluster_distance.is_finite()
        || c.cluster_distance < ZERO
        || c.de.is_some_and(|de| {
            de.population < 4
                || !(de.differential_weight > ZERO && de.differential_weight <= MAX_WEIGHT)
                || !(ZERO..=ONE).contains(&de.crossover)
        })
    {
        return Err(FitError::Invalid(
            "invalid clustering or evolution controls",
        ));
    }
    Ok(())
}

struct Screen<'a, F, T> {
    bounds: &'a GlobalBox,
    c: &'a GlobalFitControls,
    run: Execution<'a>,
    factory: &'a F,
    rng: Mt19937_64,
    result: GlobalFitResult<T>,
}
impl<E: GlobalEvaluator, F: Fn(usize) -> E + Sync, T: Sync> Screen<'_, F, T> {
    fn time_left(&mut self) -> bool {
        if self.run.expired() {
            self.result.budget_stop = GlobalBudgetStop::Time;
            false
        } else {
            true
        }
    }
    fn remaining(&mut self) -> usize {
        if !self.time_left() {
            return 0;
        }
        let left = self.c.screen_evaluation_budget - self.result.screen_evaluations;
        if left == 0 {
            self.result.budget_stop = GlobalBudgetStop::Evaluations
        }
        left
    }
    fn generating(&mut self, i: usize) -> FitResult<bool> {
        if i.is_multiple_of(16) {
            self.run.check()?
        }
        Ok(self.time_left())
    }
    fn record(&mut self, points: Vec<Vec<f64>>, stage: GlobalSampleStage) -> FitResult<bool> {
        let count = points.len().min(self.remaining());
        let batch = match stage {
            GlobalSampleStage::Screened => FitBatch::Screen,
            GlobalSampleStage::Evolved => FitBatch::Evolution,
        };
        let results = run_fit_candidates(batch, count, self.run, self.factory, |e, task| {
            let mut value = task.evaluate(0, || e.evaluate(&points[task.index]))?;
            if value.status != "available" {
                value.cost = None
            } else if !value.cost.is_some_and(f64::is_finite) {
                value = GlobalCost::refused(
                    "nonfinite",
                    "screen objective is unavailable or nonfinite",
                );
            }
            Ok(value)
        })?;
        let complete = results.values.len() == points.len();
        if self.time_left() && count < points.len() {
            self.result.budget_stop = GlobalBudgetStop::Evaluations
        }
        self.result
            .samples
            .extend(
                points
                    .into_iter()
                    .zip(results.values)
                    .map(|(point, evaluation)| GlobalSample {
                        point,
                        evaluation,
                        stage,
                    }),
            );
        self.result.screen_evaluations = self.result.samples.len();
        Ok(complete)
    }
    fn sobol(&mut self) -> FitResult<()> {
        const BATCH: usize = 256;
        let axes: Vec<_> = (0..self.bounds.0.len()).map(directions).collect();
        let mut state = vec![0; axes.len()];
        let mut generated = 0;
        while generated < self.c.sample_count {
            let count = BATCH
                .min(self.c.sample_count - generated)
                .min(self.remaining());
            if count == 0 {
                break;
            }
            let mut points = Vec::with_capacity(count);
            for i in 0..count {
                if !self.generating(i)? {
                    return Ok(());
                }
                generated += 1;
                let column = generated.trailing_zeros() as usize;
                points.push(
                    state
                        .iter_mut()
                        .enumerate()
                        .map(|(d, bits)| {
                            *bits ^= axes[d][column];
                            in_box(self.bounds.0[d], self.bounds.1[d], unit(*bits))
                        })
                        .collect(),
                );
            }
            if !self.record(points, GlobalSampleStage::Screened)? {
                break;
            }
        }
        Ok(())
    }
    fn latin(&mut self) -> FitResult<()> {
        let n = self.c.sample_count;
        if n == 0 {
            return Ok(());
        }
        let count = n.min(self.remaining());
        if count == 0 {
            return Ok(());
        }
        let mut points = Vec::new();
        let mut permutation = Vec::new();
        for d in 0..self.bounds.0.len() {
            permutation.clear();
            for i in 0..n {
                if !self.generating(i)? {
                    return Ok(());
                }
                permutation.push(i)
            }
            for i in (2..=n).rev() {
                if !self.generating(i)? {
                    return Ok(());
                }
                permutation.swap(i - 1, self.rng.integer(i))
            }
            for (i, &rank) in permutation[..count].iter().enumerate() {
                if !self.generating(i)? {
                    return Ok(());
                }
                if d == 0 {
                    points.push(Vec::with_capacity(self.bounds.0.len()))
                }
                points[i].push(in_box(
                    self.bounds.0[d],
                    self.bounds.1[d],
                    (rank as f64 + 0.5) / n as f64,
                ));
            }
        }
        self.record(points, GlobalSampleStage::Screened)?;
        if count < n {
            self.remaining();
        }
        Ok(())
    }
    fn ranked(&self) -> Vec<usize> {
        let mut indices: Vec<_> = self
            .result
            .samples
            .iter()
            .enumerate()
            .filter_map(|(i, s)| s.evaluation.cost.map(|_| i))
            .collect();
        indices.sort_by(|&i, &j| self.cost(i).partial_cmp(&self.cost(j)).unwrap());
        indices
    }
    fn cost(&self, i: usize) -> f64 {
        self.result.samples[i].evaluation.cost.unwrap()
    }
    fn trial(&mut self, pop: &[usize], target: usize, de: DifferentialEvolution) -> Vec<f64> {
        let mut chosen = [target; 4];
        for i in 1..4 {
            loop {
                let k = self.rng.integer(pop.len());
                if !chosen[..i].contains(&k) {
                    chosen[i] = k;
                    break;
                }
            }
        }
        let [parent, a, b, c] = chosen.map(|k| &self.result.samples[pop[k]].point);
        let forced = self.rng.integer(parent.len());
        parent
            .iter()
            .enumerate()
            .map(|(d, &x)| {
                let draw = self.rng.uniform();
                if d != forced && draw >= de.crossover {
                    return x;
                }
                let mutant = a[d] + de.differential_weight * (b[d] - c[d]);
                let (lo, hi) = (self.bounds.0[d], self.bounds.1[d]);
                if mutant < lo {
                    in_box(lo, x, 0.5)
                } else if mutant > hi {
                    in_box(x, hi, 0.5)
                } else {
                    mutant
                }
            })
            .collect()
    }
    fn evolve(&mut self, ranked: &[usize], de: DifferentialEvolution) -> FitResult<()> {
        self.result.de_requested_population = de.population;
        if ranked.len() < de.population {
            self.result.de_status = GlobalDeStatus::InsufficientPopulation;
            return Ok(());
        }
        let mut population = ranked[..de.population].to_vec();
        self.result.de_status = GlobalDeStatus::Stopped;
        for _ in 0..de.generations {
            if self.remaining() == 0 {
                return Ok(());
            }
            let mut trials = Vec::new();
            for i in 0..population.len() {
                if !self.generating(i)? {
                    return Ok(());
                }
                trials.push(self.trial(&population, i, de));
            }
            let first = self.result.samples.len();
            if !self.record(trials, GlobalSampleStage::Evolved)? {
                return Ok(());
            }
            let mut best = f64::INFINITY;
            for (i, member) in population.iter_mut().enumerate() {
                if self.result.samples[first + i]
                    .evaluation
                    .cost
                    .is_some_and(|v| v <= self.cost(*member))
                {
                    *member = first + i
                }
                best = best.min(self.cost(*member));
            }
            self.result.generations.push(best);
        }
        self.result.de_status = GlobalDeStatus::Completed;
        Ok(())
    }
}
pub fn global_screen<E: GlobalEvaluator>(
    start: &[f64],
    bounds: &GlobalBox,
    c: &GlobalFitControls,
    run: Execution<'_>,
    factory: impl Fn(usize) -> E + Sync,
) -> FitResult<GlobalFitResult> {
    screen(start, bounds, c, run, factory)
}
fn screen<E: GlobalEvaluator, T: Default + Sync>(
    start: &[f64],
    bounds: &GlobalBox,
    c: &GlobalFitControls,
    run: Execution<'_>,
    factory: impl Fn(usize) -> E + Sync,
) -> FitResult<GlobalFitResult<T>> {
    validate(start, bounds, c)?;
    let mut s = Screen {
        bounds,
        c,
        run,
        factory: &factory,
        rng: Mt19937_64::new(c.seed),
        result: GlobalFitResult::default(),
    };
    if s.record(vec![start.to_vec()], GlobalSampleStage::Screened)? {
        match c.sampler {
            GlobalSampler::Sobol => s.sobol()?,
            GlobalSampler::LatinHypercube => s.latin()?,
        }
    }
    let mut ranked = s.ranked();
    s.result.successful_screen_samples = ranked.len();
    if let Some(de) = c.de {
        s.evolve(&ranked, de)?;
        if s.time_left() {
            ranked = s.ranked()
        }
    }
    for i in ranked {
        if s.result.selected.len() == c.polish_count || !s.generating(i)? {
            break;
        }
        let samples = &s.result.samples;
        if samples[i].point != start
            && !s
                .result
                .selected
                .iter()
                .any(|&j| close(&samples[i].point, &samples[j].point, c.cluster_distance))
        {
            s.result.selected.push(i)
        }
    }
    run.check()?;
    Ok(s.result)
}

pub fn global_fit<E: GlobalOptimizer>(
    start: &[f64],
    bounds: &GlobalBox,
    c: &GlobalFitControls,
    run: Execution<'_>,
    factory: impl Fn(usize) -> E + Sync,
) -> FitResult<GlobalFitResult<E::Evidence>> {
    let run = run.with_limit(c.maximum_elapsed_time_seconds)?;
    let mut result = screen(start, bounds, c, run, &factory)?;
    let declared = run_fit_candidates(FitBatch::Polish, 1, run, &factory, |e, t| {
        e.polish(start, c.maximum_iterations, t)
    })?;
    if let Some((fit, evidence)) = declared.values.into_iter().next() {
        result.declared_start_guarantee_established = !run.expired() && fit.usable;
        result.polished.push(GlobalPolish {
            sample: (!result.samples.is_empty()).then_some(0),
            declared_start: true,
            result: evidence,
            fit,
        });
        let others = run_fit_candidates(
            FitBatch::Polish,
            result.selected.len(),
            run,
            &factory,
            |e, t| {
                let sample = result.selected[t.index];
                let (fit, evidence) =
                    e.polish(&result.samples[sample].point, c.maximum_iterations, t)?;
                Ok(GlobalPolish {
                    sample: Some(sample),
                    declared_start: false,
                    result: evidence,
                    fit,
                })
            },
        )?;
        result.polished.extend(others.values);
    }
    let mut settled = Vec::new();
    for (i, p) in result.polished.iter().enumerate() {
        result.polish_evaluations += p.fit.residual_evaluations + p.fit.jacobian_evaluations;
        if !p.fit.usable || !p.fit.cost.is_finite() {
            continue;
        }
        if result
            .best
            .is_none_or(|j| p.fit.cost < result.polished[j].fit.cost)
        {
            result.best = Some(i)
        }
        if p.fit.status == "converged" {
            settled.push(i)
        }
    }
    settled.sort_by(|&i, &j| {
        result.polished[i]
            .fit
            .cost
            .partial_cmp(&result.polished[j].fit.cost)
            .unwrap()
    });
    for i in settled {
        let fit = &result.polished[i].fit;
        if let Some(m) = result.minima.iter_mut().find(|m| {
            close(
                &fit.optimizer,
                &result.polished[m.best].fit.optimizer,
                c.cluster_distance,
            )
        }) {
            m.members.push(i)
        } else {
            result.minima.push(GlobalMinimum {
                members: vec![i],
                best: i,
                cost: fit.cost,
            })
        }
    }
    if run.expired() {
        result.budget_stop = GlobalBudgetStop::Time
    }
    Ok(result)
}
