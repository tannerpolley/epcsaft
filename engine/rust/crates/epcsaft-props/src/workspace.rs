//! Thread-confined EOS scratch and shared immutable reference snapshots.
use crate::{HelmholtzDerivatives, HelmholtzModel, parameters::invalid};
use epcsaft_core::{Failure, Jet, Taylor, identity::bitwise_equal};
use epcsaft_eos::Workspace as Scratch;
use std::{
    any::Any,
    cell::RefCell,
    collections::VecDeque,
    ops::Range,
    sync::{Arc, Mutex, Weak},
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
    pub taylor: Scratch<Taylor<f64, 6>>,
    pub density: crate::density::DensityWorkspace,
}
#[derive(Default)]
struct WorkspaceRegistry {
    active: Vec<Weak<()>>,
    idle: VecDeque<(Weak<()>, Box<Workspace>)>,
}
thread_local! {static REGISTRY:RefCell<WorkspaceRegistry>=RefCell::default();}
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
    fn get_or_compute(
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
