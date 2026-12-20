//! Thread-confined EOS scratch and shared immutable reference snapshots.
use crate::{HelmholtzDerivatives, HelmholtzModel, parameters::invalid};
use epcsaft_core::{Failure, Jet, Taylor, identity::bitwise_equal, trace as core_trace};
use epcsaft_eos::Workspace as Scratch;
use std::{
    any::Any,
    cell::RefCell,
    collections::VecDeque,
    ops::Range,
    sync::{Arc, Mutex, Weak},
    time::Instant,
};

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct SweepCounters {
    pub forward: usize,
    pub reverse: usize,
    pub hessian_calls: usize,
    pub recordings: usize,
    pub directional_paths: usize,
    pub maximum_energy_order: usize,
}
impl SweepCounters {
    fn publish(self, model: &HelmholtzModel) {
        let mut total = model.0.counters.lock().unwrap();
        total.forward += self.forward;
        total.reverse += self.reverse;
        total.hessian_calls += self.hessian_calls;
        total.recordings += self.recordings;
        total.directional_paths += self.directional_paths;
        total.maximum_energy_order = total.maximum_energy_order.max(self.maximum_energy_order);
    }
}
#[derive(Default)]
pub struct Workspace {
    pub counters: SweepCounters,
    pub center: Scratch<f64>,
    pub first: Scratch<Jet<f64, 2>>,
    pub second: Scratch<Jet<f64, 4>>,
    pub third: Scratch<Jet<f64, 8>>,
    pub fourth: Scratch<Jet<f64, 16>>,
    pub fifth: Scratch<Jet<f64, 32>>,
    pub(crate) first_parameters: Option<epcsaft_core::Parameters<Jet<f64, 2>>>,
    pub(crate) second_parameters: Option<epcsaft_core::Parameters<Jet<f64, 4>>>,
    pub(crate) third_parameters: Option<epcsaft_core::Parameters<Jet<f64, 8>>>,
    pub(crate) fourth_parameters: Option<epcsaft_core::Parameters<Jet<f64, 16>>>,
    pub(crate) fifth_parameters: Option<epcsaft_core::Parameters<Jet<f64, 32>>>,
    pub cubic: Scratch<Taylor<f64, 4>>,
    pub taylor: Scratch<Taylor<f64, 6>>,
    pub density: crate::density::DensityWorkspace,
}
#[derive(Default)]
struct WorkspaceRegistry {
    active: Vec<Weak<()>>,
    idle: VecDeque<(Weak<()>, Box<Workspace>)>,
}
thread_local! {
    static REGISTRY: RefCell<WorkspaceRegistry> = RefCell::default();
    static ACTIVE_TRACE: RefCell<Vec<Weak<Mutex<core_trace::Trace>>>> = const { RefCell::new(Vec::new()) };
}

pub fn push_trace(trace: Weak<Mutex<core_trace::Trace>>) {
    ACTIVE_TRACE.with_borrow_mut(|stack| {
        stack.retain(|v| v.strong_count() > 0);
        stack.push(trace);
    });
}

pub fn pop_trace(trace: &Arc<Mutex<core_trace::Trace>>) {
    ACTIVE_TRACE.with_borrow_mut(|stack| {
        if let Some(pos) = stack
            .iter()
            .rposition(|v| v.upgrade().is_some_and(|w| Arc::ptr_eq(&w, trace)))
        {
            stack.remove(pos);
        }
        stack.retain(|v| v.strong_count() > 0);
    });
}

fn active_trace() -> Option<Arc<Mutex<core_trace::Trace>>> {
    ACTIVE_TRACE.with_borrow(|stack| stack.iter().rev().find_map(Weak::upgrade))
}

pub fn trace_probe(name: &'static str, value: f64, iteration: u32) {
    trace_probe_values(name, &[value], iteration, "");
}

/// Record a diagnostic vector inside the active callback span.
pub fn trace_diagnostic(name: &'static str, values: &[f64]) {
    if let Some(trace) = active_trace()
        && let Ok(mut trace) = trace.lock()
        && trace.diagnostics
    {
        trace.probe(name, values, 0, "");
    }
}

pub fn with_callback_span<T, E>(
    name: &'static str,
    body: impl FnOnce() -> Result<T, E>,
) -> Result<T, E> {
    let guard = TraceSpanGuard::start(name);
    let result = body();
    if let Some(span) = guard {
        span.finish(result.is_ok(), None, None);
    }
    result
}

pub(crate) fn trace_probe_values(name: &'static str, values: &[f64], iteration: u32, reason: &str) {
    if let Some(trace) = active_trace()
        && let Ok(mut trace) = trace.lock()
    {
        trace.probe(name, values, iteration, reason);
    }
}

struct TraceSpanGuard {
    trace: Arc<Mutex<core_trace::Trace>>,
    index: usize,
    parent: Option<u32>,
    start: Instant,
    finished: bool,
}

impl TraceSpanGuard {
    fn start(name: &'static str) -> Option<Self> {
        let trace = active_trace()?;
        let (index, parent) = {
            let mut guard = trace.lock().ok()?;
            let index = guard.spans.len();
            let id = u32::try_from(index).ok()?;
            let parent = guard.current.replace(id);
            guard.spans.push(core_trace::Span {
                name,
                parent,
                ..Default::default()
            });
            (index, parent)
        };
        Some(Self {
            trace,
            index,
            parent,
            start: Instant::now(),
            finished: false,
        })
    }

    fn finish(
        mut self,
        completed: bool,
        convergence: Option<epcsaft_core::convergence::Convergence>,
        failure: Option<&Failure>,
    ) {
        self.finished = true;
        if let Ok(mut guard) = self.trace.lock() {
            guard.current = self.parent;
            if let Some(span) = guard.spans.get_mut(self.index) {
                span.wall_us = self.start.elapsed().as_secs_f64() * 1e6;
                span.completed = completed;
                if let Some(record) = convergence {
                    span.convergence = Some(record);
                } else if let Some(err) = failure {
                    core_trace::retain_failure(&mut span.convergence, err, span.name);
                }
            }
        }
    }
}

impl Drop for TraceSpanGuard {
    fn drop(&mut self) {
        if !self.finished
            && let Ok(mut guard) = self.trace.lock()
        {
            guard.current = self.parent;
            if let Some(span) = guard.spans.get_mut(self.index) {
                span.wall_us = self.start.elapsed().as_secs_f64() * 1e6;
                span.completed = false;
            }
        }
    }
}

pub fn with_trace_span<T>(
    name: &'static str,
    body: impl FnOnce() -> Result<T, Failure>,
) -> Result<T, Failure> {
    with_trace_span_convergence(name, || (body(), None))
}

pub(crate) fn with_trace_span_convergence<'a, T>(
    name: &'static str,
    body: impl FnOnce() -> (
        Result<T, Failure>,
        Option<&'a epcsaft_core::convergence::Convergence>,
    ),
) -> Result<T, Failure> {
    let guard = TraceSpanGuard::start(name);
    let (result, record) = body();
    if let Some(span) = guard {
        span.finish(result.is_ok(), record.cloned(), result.as_ref().err());
    }
    result
}

pub(crate) fn with_density_span(
    body: impl FnOnce() -> Result<crate::density::DensityRoot, crate::density::DensityError>,
) -> Result<crate::density::DensityRoot, crate::density::DensityError> {
    let guard = TraceSpanGuard::start("solve_density");
    let result = body();
    if let Some(span) = guard {
        match &result {
            Ok(root) => span.finish(true, Some(root.convergence.clone()), None),
            Err(crate::density::DensityError::Structure(err)) => {
                span.finish(false, err.first_numerical_failure.clone(), None)
            }
            Err(crate::density::DensityError::DensityUnavailable(err)) => {
                span.finish(false, None, Some(err))
            }
        }
    }
    result
}
struct Lease<'a> {
    model: &'a HelmholtzModel,
    workspace: Option<Box<Workspace>>,
    normal: bool,
}
impl Drop for Lease<'_> {
    fn drop(&mut self) {
        if self.normal {
            self.workspace
                .as_ref()
                .unwrap()
                .counters
                .publish(self.model)
        }
        let _ = REGISTRY.try_with(|registry| {
            let mut registry = registry.borrow_mut();
            let key = self.model.identity();
            registry.active.retain(|id| !id.ptr_eq(&key));
            if self.normal {
                registry
                    .idle
                    .push_back((key, self.workspace.take().unwrap()));
                if registry.idle.len() > 8 {
                    registry.idle.pop_front();
                }
            }
        });
    }
}
/// Only outer entry points lease. Release the registry borrow before any
/// calculation so other models can nest, including during stack unwinding.
pub fn with_workspace<T>(
    model: &HelmholtzModel,
    run: impl FnOnce(&mut Workspace) -> Result<T, Failure>,
) -> Result<T, Failure> {
    with_workspace_result(model, run)
}

/// Generic lease helper for operations returning a richer error type convertible from `Failure`.
pub fn with_workspace_result<T, E: From<Failure>>(
    model: &HelmholtzModel,
    run: impl FnOnce(&mut Workspace) -> Result<T, E>,
) -> Result<T, E> {
    let key = model.identity();
    let mut scratch = REGISTRY
        .try_with(|registry| {
            let mut registry = registry.borrow_mut();
            if registry.active.iter().any(|id| id.ptr_eq(&key)) {
                return Err(invalid("re-entrant HelmholtzModel evaluation"));
            }
            registry.idle.retain(|(id, _)| id.strong_count() != 0);
            let scratch = registry
                .idle
                .iter()
                .position(|(id, _)| id.ptr_eq(&key))
                .and_then(|i| registry.idle.remove(i))
                .map(|(_, w)| w)
                .unwrap_or_default();
            registry.active.push(key);
            Ok(scratch)
        })
        .unwrap_or_else(|_| Ok(Box::default()))
        .map_err(E::from)?;
    scratch.counters = SweepCounters::default();
    let mut lease = Lease {
        model,
        workspace: Some(scratch),
        normal: false,
    };
    let result = run(lease.workspace.as_deref_mut().unwrap());
    lease.normal = result.is_ok();
    result
}

struct Entry<T: ?Sized> {
    key: Vec<f64>,
    value: Arc<T>,
}
pub(crate) struct Cache<T: ?Sized, const N: usize>(Mutex<VecDeque<Entry<T>>>);
impl<T: ?Sized, const N: usize> Default for Cache<T, N> {
    fn default() -> Self {
        Self(Mutex::default())
    }
}
impl<T: ?Sized, const N: usize> Cache<T, N> {
    pub(crate) fn get_or_compute(
        &self,
        key: &[f64],
        orders: Range<usize>,
        compute: impl FnOnce() -> Result<Arc<T>, Failure>,
    ) -> Result<Arc<T>, Failure> {
        if orders.start > orders.end || orders.end > key.len() {
            return Err(Failure::Shape("reference order range"));
        }
        let covers = |e: &&Entry<T>| {
            let k = &e.key;
            k.len() == key.len()
                && bitwise_equal(&key[..orders.start], &k[..orders.start])
                && bitwise_equal(&key[orders.end..], &k[orders.end..])
                && orders.clone().all(|i| key[i] <= k[i])
        };
        if let Some(hit) = self.0.lock().unwrap().iter().find(covers) {
            return Ok(hit.value.clone());
        }
        let value = compute()?;
        let mut cache = self.0.lock().unwrap();
        if let Some(hit) = cache.iter().find(|e| bitwise_equal(&e.key, key)) {
            return Ok(hit.value.clone());
        }
        cache.push_back(Entry {
            key: key.to_vec(),
            value: value.clone(),
        });
        if cache.len() > N {
            cache.pop_front();
        }
        Ok(value)
    }
}
pub(crate) type References = Cache<HelmholtzDerivatives, 16>;
pub(crate) type ReactionReferences = Cache<dyn Any + Send + Sync, 256>;
impl HelmholtzModel {
    pub fn reference_center(
        &self,
        key: &[f64],
        compute: impl FnOnce() -> Result<HelmholtzDerivatives, Failure>,
    ) -> Result<Arc<HelmholtzDerivatives>, Failure> {
        self.0
            .references
            .get_or_compute(key, 0..0, || compute().map(Arc::new))
    }
    /// Order fields are a half-open range in the serialized reaction request.
    pub fn reaction_reference<T: Any + Send + Sync>(
        &self,
        key: &[f64],
        orders: Range<usize>,
        compute: impl FnOnce() -> Result<T, Failure>,
    ) -> Result<Arc<T>, Failure> {
        self.0
            .reaction_references
            .get_or_compute(key, orders, || Ok(Arc::new(compute()?)))?
            .downcast()
            .map_err(|_| Failure::Shape("reaction reference type"))
    }
}
