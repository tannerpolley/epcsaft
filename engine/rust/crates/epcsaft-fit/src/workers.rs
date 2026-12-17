//! Scoped fit batches. Only the calling thread touches the host poll hook.
use std::{
    cell::Cell,
    fs::OpenOptions,
    io::Write,
    panic::{AssertUnwindSafe, catch_unwind, resume_unwind},
    sync::{
        Mutex,
        atomic::{AtomicBool, Ordering},
        mpsc,
    },
    thread,
    time::{Duration, Instant},
};

thread_local! { static INSIDE: Cell<bool> = const { Cell::new(false) }; }

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FitBatch {
    Screen,
    Evolution,
    Polish,
    Profile,
    Anchor,
    Bootstrap,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FitError {
    Invalid(&'static str),
    InvalidCoordinate(usize),
    Interrupted,
    Defect(String),
    Kernel(crate::Error),
}
impl From<crate::Error> for FitError {
    fn from(error: crate::Error) -> Self {
        Self::Kernel(error)
    }
}
pub type FitResult<T> = Result<T, FitError>;

/// A true poll result requests cancellation. Deadlines instead return the admitted prefix.
#[derive(Clone, Copy)]
pub struct Execution<'a> {
    pub workers: usize,
    pub deadline: Option<Instant>,
    pub interrupt: &'a dyn Fn() -> bool,
}
impl Default for Execution<'_> {
    fn default() -> Self {
        Self {
            workers: 1,
            deadline: None,
            interrupt: &|| false,
        }
    }
}
impl Execution<'_> {
    pub fn expired(&self) -> bool {
        self.deadline.is_some_and(|d| Instant::now() >= d)
    }
    pub fn check(&self) -> FitResult<()> {
        if (self.interrupt)() {
            Err(FitError::Interrupted)
        } else {
            Ok(())
        }
    }
    pub fn with_limit(mut self, seconds: f64) -> FitResult<Self> {
        let limit = Duration::try_from_secs_f64(seconds)
            .map_err(|_| FitError::Invalid("invalid run time"))?;
        if limit.is_zero() {
            return Err(FitError::Invalid("expected positive run time"));
        }
        if let Some(end) = Instant::now().checked_add(limit) {
            self.deadline = Some(self.deadline.map_or(end, |d| d.min(end)));
        }
        Ok(self)
    }
}
pub fn fit_workers(requested: usize, count: usize) -> usize {
    let capacity = if INSIDE.get() {
        1
    } else if requested == 0 {
        thread::available_parallelism().map_or(1, usize::from)
    } else {
        requested
    };
    count.min(capacity)
}
#[derive(Debug)]
pub struct Timing {
    pub batch: FitBatch,
    pub index: usize,
    pub worker: usize,
    pub wall: Duration,
    pub evaluations: usize,
    pub cpu: Option<Duration>,
}
#[derive(Debug)]
pub struct Batch<T> {
    pub values: Vec<T>,
    pub timings: Vec<Timing>,
}
pub struct Task<'a> {
    pub batch: FitBatch,
    pub index: usize,
    pub worker: usize,
    pub run: Execution<'a>,
    profile: bool,
    evaluations: Cell<usize>,
    cpu: Cell<Duration>,
}
impl Task<'_> {
    /// Record the exact evaluation boundary, excluding CSV setup and writing.
    pub fn evaluate<T>(&self, _columns: usize, body: impl FnOnce() -> T) -> FitResult<T> {
        self.run.check()?;
        self.evaluations.set(self.evaluations.get() + 1);
        if !self.profile {
            return Ok(body());
        }
        let start = thread_cpu()?;
        let value = body();
        let elapsed = thread_cpu()?.saturating_sub(start);
        self.cpu.set(self.cpu.get() + elapsed);
        Ok(value)
    }
}
// Linux exports per-thread scheduled runtime in nanoseconds. Never substitute wall time.
fn thread_cpu() -> FitResult<Duration> {
    // Refresh the scheduler counter even for calls shorter than one timer tick.
    thread::yield_now();
    std::fs::read_to_string("/proc/thread-self/schedstat")
        .ok()
        .and_then(|s| s.split_whitespace().next()?.parse().ok())
        .map(Duration::from_nanos)
        .ok_or_else(|| FitError::Defect("fit compute CPU clock unavailable".into()))
}

const POLL_INTERVAL: Duration = Duration::from_millis(5);
pub fn run_fit_candidates<S, T: Send>(
    batch: FitBatch,
    count: usize,
    run: Execution<'_>,
    factory: impl Fn(usize) -> S + Sync,
    body: impl Fn(&mut S, &Task<'_>) -> FitResult<T> + Sync,
) -> FitResult<Batch<T>> {
    run_batch(batch, count, run, None, factory, body)
}

/// Each observation sweep owns one ordinal across all of its worker threads.
pub(crate) fn run_observation_groups<S, T: Send>(
    count: usize,
    run: Execution<'_>,
    evaluation: usize,
    columns: bool,
    factory: impl Fn(usize) -> S + Sync,
    body: impl Fn(&mut S, &Task<'_>) -> FitResult<T> + Sync,
) -> FitResult<Batch<T>> {
    run_batch(
        FitBatch::Screen,
        count,
        run,
        Some((evaluation, columns)),
        factory,
        body,
    )
}

fn run_batch<S, T: Send>(
    batch: FitBatch,
    count: usize,
    run: Execution<'_>,
    evaluation: Option<(usize, bool)>,
    factory: impl Fn(usize) -> S + Sync,
    body: impl Fn(&mut S, &Task<'_>) -> FitResult<T> + Sync,
) -> FitResult<Batch<T>> {
    run.check()?;
    if count == 0 || run.expired() {
        return Ok(Batch {
            values: Vec::new(),
            timings: Vec::new(),
        });
    }
    let workers = fit_workers(run.workers, count);
    // Reserve one group per evaluator worker, then balance remaining groups dynamically.
    let next = Mutex::new(if evaluation.is_some() { workers } else { 0 });
    let cancelled = AtomicBool::new(false);
    let failure = Mutex::new(None);
    let fail = |error| {
        failure.lock().unwrap().get_or_insert(error);
        cancelled.store(true, Ordering::Release);
    };
    let deadline = run.deadline;
    let profile = std::env::var_os("EPCSAFT_FIT_CPU_PROFILE").map(std::path::PathBuf::from);
    let worker = |id, interrupt: &dyn Fn() -> bool| {
        struct Restore(bool);
        impl Drop for Restore {
            fn drop(&mut self) {
                INSIDE.set(self.0)
            }
        }
        let _restore = Restore(INSIDE.replace(true));
        let mut rows = Vec::new();
        let work = catch_unwind(AssertUnwindSafe(|| -> FitResult<()> {
            let mut state = factory(id);
            let mut first = evaluation.map(|_| id);
            let cpu_start = if profile.is_some() && evaluation.is_some() {
                Some(thread_cpu()?)
            } else {
                None
            };
            let local = Execution {
                workers: 1,
                deadline,
                interrupt,
            };
            loop {
                local.check()?;
                let index = if let Some(index) = first.take() {
                    if local.expired() || cancelled.load(Ordering::Acquire) {
                        break;
                    }
                    index
                } else {
                    let mut cursor = next.lock().unwrap();
                    if *cursor == count || local.expired() || cancelled.load(Ordering::Acquire) {
                        break;
                    }
                    *cursor += 1;
                    *cursor - 1
                };
                let task = Task {
                    batch,
                    index,
                    worker: id,
                    run: local,
                    profile: profile.is_some(),
                    evaluations: Cell::new(0),
                    cpu: Cell::new(Duration::ZERO),
                };
                let start = Instant::now();
                let value = body(&mut state, &task)?;
                rows.push((
                    value,
                    Timing {
                        batch,
                        index,
                        worker: id,
                        wall: start.elapsed(),
                        evaluations: task.evaluations.get(),
                        cpu: profile.as_ref().map(|_| task.cpu.get()),
                    },
                ));
            }
            if let (Some(start), Some(dir), Some((ordinal, columns))) =
                (cpu_start, &profile, evaluation)
            {
                let elapsed = thread_cpu()?.saturating_sub(start);
                let path = dir.join(format!("{}-{id}.csv", std::process::id()));
                OpenOptions::new()
                    .create(true)
                    .append(true)
                    .open(path)
                    .and_then(|mut file| {
                        writeln!(
                            file,
                            "{ordinal},{id},{},{:.17}",
                            u8::from(columns),
                            elapsed.as_secs_f64()
                        )
                    })
                    .map_err(|e| FitError::Defect(e.to_string()))?;
            }
            Ok(())
        }));
        match work {
            Ok(Ok(())) => (),
            Ok(Err(error)) => fail(error),
            Err(panic) => {
                cancelled.store(true, Ordering::Release);
                resume_unwind(panic)
            }
        }
        rows
    };
    let mut rows = if workers == 1 {
        worker(0, run.interrupt)
    } else {
        thread::scope(|scope| {
            let (send, recv) = mpsc::channel();
            let worker = &worker;
            let stop = &cancelled;
            // Also release polling workers if the host callback or thread
            // creation unwinds before normal cancellation is requested.
            struct CancelOnDrop<'a>(&'a AtomicBool);
            impl Drop for CancelOnDrop<'_> {
                fn drop(&mut self) {
                    self.0.store(true, Ordering::Release);
                }
            }
            let _guard = CancelOnDrop(stop);
            for id in 0..workers {
                let send = send.clone();
                scope.spawn(move || {
                    let rows = worker(id, &|| stop.load(Ordering::Acquire));
                    let _ = send.send(rows);
                });
            }
            drop(send);
            let mut rows = Vec::new();
            loop {
                if !stop.load(Ordering::Acquire) && (run.interrupt)() {
                    fail(FitError::Interrupted)
                }
                match recv.recv_timeout(POLL_INTERVAL) {
                    Ok(part) => rows.extend(part),
                    Err(mpsc::RecvTimeoutError::Timeout) => continue,
                    Err(mpsc::RecvTimeoutError::Disconnected) => break,
                }
            }
            rows
        })
    };
    if let Some(error) = failure.into_inner().unwrap() {
        return Err(error);
    }
    run.check()?;
    rows.sort_unstable_by_key(|(_, t)| t.index);
    let (values, timings) = rows.into_iter().unzip();
    Ok(Batch { values, timings })
}

use crate::lm::{
    self, Evaluation, EvaluationError, LeastSquaresProblem, LmControls, Objective, Solution,
};
struct Monitored<'a, P> {
    task: &'a Task<'a>,
    problem: &'a mut P,
    error: Option<FitError>,
}
impl<P: LeastSquaresProblem> LeastSquaresProblem for Monitored<'_, P> {
    fn trial_cost(&mut self, x: &[f64]) -> Option<Result<f64, EvaluationError>> {
        if let Err(e) = self.task.run.check() {
            self.error = Some(e);
            return Some(Err(EvaluationError::Failure("evaluation stopped".into())));
        }
        self.problem.trial_cost(x)
    }
    fn evaluate(&mut self, x: &[f64]) -> Result<Evaluation, EvaluationError> {
        if self.error.is_none() {
            match self.task.evaluate(x.len(), || self.problem.evaluate(x)) {
                Ok(result) => return result,
                Err(e) => self.error = Some(e),
            }
        }
        Err(EvaluationError::Failure("evaluation stopped".into()))
    }
}
impl Task<'_> {
    /// Keep a model refusal distinct from an interrupt or worker defect.
    pub fn solve(
        &self,
        problem: &mut impl LeastSquaresProblem,
        start: &[f64],
        objective: &Objective<'_>,
        mut controls: LmControls,
    ) -> FitResult<Result<Solution, EvaluationError>> {
        if let Some(end) = self.run.deadline {
            let remaining = end.saturating_duration_since(Instant::now());
            controls.time_limit = Some(controls.time_limit.map_or(remaining, |d| d.min(remaining)));
        }
        let mut model = Monitored {
            task: self,
            problem,
            error: None,
        };
        let solved = lm::solve(&mut model, start, objective, controls);
        match model.error {
            Some(e) => Err(e),
            None => Ok(solved),
        }
    }
}
