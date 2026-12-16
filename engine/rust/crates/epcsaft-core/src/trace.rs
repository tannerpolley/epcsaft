use crate::convergence::{Convergence, Failure, NumericalRank, WorkLimit, refusal};
use std::{sync::Arc, time::Instant};

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Event {
    pub name: &'static str,
    pub span: u32,
    pub iteration: u32,
    pub values: Vec<f64>,
    pub reason: String,
}
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Span {
    pub name: &'static str,
    pub parent: Option<u32>,
    pub convergence: Option<Convergence>,
    pub wall_us: f64,
    pub completed: bool,
}
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Trace {
    pub spans: Vec<Span>,
    pub events: Vec<Event>,
    pub current: Option<u32>,
    pub diagnostics: bool,
    pub incomplete: bool,
}
impl Trace {
    pub fn with_span<T>(
        &mut self,
        name: &'static str,
        body: impl FnOnce(&mut Self) -> Result<T, Failure>,
    ) -> Result<T, Failure> {
        let index = self.spans.len();
        let id = u32::try_from(index).map_err(|_| Failure::Shape("trace span index overflow"))?;
        let parent = self.current.replace(id);
        self.spans.push(Span {
            name,
            parent,
            ..Default::default()
        });
        let start = Instant::now();
        let result = body(self);
        self.current = parent;
        let span = &mut self.spans[index];
        span.wall_us = start.elapsed().as_secs_f64() * 1e6;
        span.completed = result.is_ok();
        if let Err(error) = &result {
            retain_failure(&mut span.convergence, error, name)
        }
        result
    }
    pub fn nested(&self, name: &str) -> bool {
        let mut parent = self.current.and_then(|i| self.spans[i as usize].parent);
        while let Some(i) = parent {
            let span = &self.spans[i as usize];
            if span.name == name {
                return true;
            }
            parent = span.parent
        }
        false
    }
    pub fn finish(&mut self, record: Convergence) {
        if let Some(i) = self.current {
            self.spans[i as usize].convergence = Some(record)
        }
    }
    pub fn probe(&mut self, name: &'static str, values: &[f64], iteration: u32, reason: &str) {
        if let Some(span) = self.current {
            self.events.push(Event {
                name,
                span,
                iteration,
                values: values.to_vec(),
                reason: reason.into(),
            })
        }
    }
}
pub fn retain_first(first: &mut Option<Convergence>, next: Option<Convergence>, earlier: bool) {
    if next.is_some() && (first.is_none() || earlier) {
        *first = next
    }
}
pub fn retain_failure(first: &mut Option<Convergence>, error: &Failure, operation: &str) {
    if first.is_some() {
        return;
    }
    let mut record = match error {
        Failure::Convergence(r) | Failure::Declaration(_, Some(r)) => r.as_ref().clone(),
        _ => refusal(String::new(), WorkLimit::None),
    };
    if record.cause.is_empty() {
        record.cause = format!("{operation}: {error}")
    }
    *first = Some(record)
}
pub fn retain_rank(
    records: &mut Vec<NumericalRank>,
    rank: &NumericalRank,
    point: &[f64],
    stage: Option<usize>,
) {
    let target = if let Some(existing) = records.iter_mut().find(|r| r.basis == rank.basis) {
        existing
    } else {
        records.push(NumericalRank::default());
        records.last_mut().unwrap()
    };
    let first = target.first_conditioning_warning.take();
    target.clone_from(rank);
    if first.is_some() {
        target.first_conditioning_warning = first
    } else if let Some(w) = &mut target.first_conditioning_warning
        && w.coordinates.is_empty()
    {
        Arc::make_mut(w).coordinates = point.to_owned()
    }
    if let Some(w) = &mut target.first_conditioning_warning
        && w.stage.is_none()
    {
        Arc::make_mut(w).stage = stage
    }
}
#[derive(Clone, Debug, Default)]
pub struct AssociationObservations {
    pub records: Vec<NumericalRank>,
    pub phase: Option<usize>,
}
impl AssociationObservations {
    pub fn publish(&mut self, mut rank: NumericalRank) {
        if let Some(w) = &mut rank.first_conditioning_warning
            && self.phase.is_some()
        {
            Arc::make_mut(w).phase = self.phase
        }
        retain_rank(&mut self.records, &rank, &[], None)
    }
    pub fn merge(&self, target: &mut Vec<NumericalRank>) {
        for rank in &self.records {
            retain_rank(target, rank, &[], None)
        }
    }
    pub fn drain(&mut self, target: &mut Vec<NumericalRank>) {
        self.merge(target);
        self.records.clear()
    }
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    pub root_calls: usize,
    pub root_evaluations: usize,
    pub energy_evaluations: usize,
    pub density_depth: usize,
    pub equilibrium_entries: usize,
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Limit {
    pub units: usize,
    pub boundary: Option<&'static str>,
}
#[derive(Debug, Default)]
pub struct CalculationWork {
    pub counts: Counts,
    pub limit: Option<Limit>,
}
impl CalculationWork {
    pub fn with_scope<T>(
        &mut self,
        limit: Option<Limit>,
        body: impl FnOnce(&mut Self) -> T,
    ) -> (T, Counts) {
        if limit.is_some() {
            return Self {
                limit,
                ..Default::default()
            }
            .with_scope(None, body);
        }
        let begin = self.counts;
        let result = body(self);
        let end = self.counts;
        (
            result,
            Counts {
                root_calls: end.root_calls - begin.root_calls,
                root_evaluations: end.root_evaluations - begin.root_evaluations,
                energy_evaluations: end.energy_evaluations - begin.energy_evaluations,
                equilibrium_entries: end.equilibrium_entries - begin.equilibrium_entries,
                density_depth: end.density_depth - begin.density_depth,
            },
        )
    }
    pub fn with_density<T>(&mut self, body: impl FnOnce(&mut Self) -> T) -> T {
        self.counts.root_calls += 1;
        self.counts.density_depth += 1;
        let result = body(self);
        self.counts.density_depth -= 1;
        result
    }
    pub fn units(&self) -> usize {
        self.counts.energy_evaluations + self.counts.equilibrium_entries
    }
    pub fn stopped(&self) -> bool {
        self.limit.is_some_and(|l| l.boundary.is_some())
    }
    pub fn stop_at(&mut self, boundary: &'static str) -> bool {
        let units = self.units();
        if let Some(l) = &mut self.limit
            && l.boundary.is_none()
            && units >= l.units
        {
            l.boundary = Some(boundary)
        }
        self.stopped()
    }
    pub fn energy_evaluation(&mut self) {
        self.counts.energy_evaluations += 1;
        if self.counts.density_depth != 0 {
            self.counts.root_evaluations += 1
        }
    }
    pub fn equilibrium_entry(&mut self) {
        if self.limit.is_some() {
            self.counts.equilibrium_entries += 1
        }
    }
}
