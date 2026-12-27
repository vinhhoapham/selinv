//! Tree-parallel traversal of the supernodal elimination tree.
//!
//! Factorization runs bottom-up (a supernode needs all its descendants) and
//! selected inversion top-down (it needs all its ancestors). Small subtrees are
//! processed sequentially as a single task to keep scheduling overhead low. Large
//! operations inside one supernode are split as well, see `dense::split`.

use crate::blas::BlasThreading;
use crate::symbolic::{Symbolic, NONE};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering::*};
use crate::Error;
use std::cell::RefCell;
use std::sync::mpsc::RecvTimeoutError;
use std::sync::{Arc, Mutex, OnceLock};
use std::time::{Duration, Instant};

/// Value array shared between tasks.
///
/// Safety contract: at any time a supernode's storage is written by at most one
/// task, and is read by other tasks only after that task has finished. The tree
/// order enforced below guarantees this for both traversals.
#[derive(Clone, Copy)]
pub(crate) struct Shared(*mut f64);
unsafe impl Send for Shared {}
unsafe impl Sync for Shared {}
impl Shared {
    pub fn new(v: &mut [f64]) -> Self {
        Shared(v.as_mut_ptr())
    }
    pub unsafe fn at(&self, offset: usize) -> *mut f64 {
        self.0.add(offset)
    }
}

static INTERRUPT: OnceLock<fn() -> bool> = OnceLock::new();

/// Install a process-wide function that is polled about 20 times per second during
/// long computations; returning `true` makes them stop with [`Error::Interrupted`].
/// It is only ever called on the thread that called into this crate, as hosts such
/// as R require. Can be set once; returns whether it was.
pub fn set_interrupt_hook(hook: fn() -> bool) -> bool {
    INTERRUPT.set(hook).is_ok()
}

/// How the current thread learns that it should stop.
enum Stop {
    /// On the caller's thread: ask the hook, at most once per `POLL`.
    Ask { last: Instant, stopped: bool },
    /// On a worker: watch the flag of the traversal its pool was made for.
    Watch(Arc<AtomicBool>),
}

thread_local! {
    static STOP: RefCell<Option<Stop>> = const { RefCell::new(None) };
}

/// Whether the computation was cancelled. Dense kernels call this between large
/// steps and return early, leaving garbage behind; `traverse` then reports the
/// interruption instead of using the result.
pub(crate) fn stopped() -> bool {
    let Some(hook) = INTERRUPT.get() else { return false };
    let answer = STOP.with_borrow_mut(|s| match s.get_or_insert_with(|| Stop::Ask { last: Instant::now(), stopped: false }) {
        Stop::Watch(flag) => Some(flag.load(Acquire)),
        Stop::Ask { stopped: true, .. } => Some(true),
        Stop::Ask { last, .. } if last.elapsed() <= POLL => Some(false),
        Stop::Ask { last, .. } => {
            *last = Instant::now();
            None
        }
    });
    // Asked without a borrow: the host may run code that calls into this crate again.
    answer.unwrap_or_else(|| {
        let now = hook();
        STOP.with_borrow_mut(|s| *s = Some(Stop::Ask { last: Instant::now(), stopped: now }));
        now
    })
}

/// Like `stopped`, for code outside a traversal; forgets the state afterwards.
pub(crate) fn check_interrupt() -> Result<(), Error> {
    if stopped() {
        reset_stop();
        return Err(Error::Interrupted);
    }
    Ok(())
}

fn reset_stop() {
    STOP.with_borrow_mut(|s| {
        if let Some(Stop::Ask { stopped, .. }) = s {
            *stopped = false;
        }
    });
}

/// Whether the current thread is a worker of one of our pools, so that dense kernels
/// may split large operations with `rayon::join`.
pub(crate) fn on_worker() -> bool {
    STOP.with_borrow(|s| matches!(s, Some(Stop::Watch(_))))
}

/// A pool whose workers stop when `flag` is raised and keep Accelerate single-threaded.
fn start_pool(threads: usize, flag: &Arc<AtomicBool>) -> Option<rayon::ThreadPool> {
    let flag = flag.clone();
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .stack_size(16 << 20) // waiting workers may nest several tasks
        .start_handler(move |_| {
            STOP.with_borrow_mut(|s| *s = Some(Stop::Watch(flag.clone())));
            std::mem::forget(BlasThreading::set(true)); // for the life of this thread
        })
        .build()
        .ok()
}

const POLL: Duration = Duration::from_millis(50);

pub(crate) enum Direction {
    Up,
    Down,
}

/// Run `body(scratch, s)` for every supernode in tree order. The first error stops
/// further work and is returned; with several threads, which of several failing
/// supernodes is reported can vary.
pub(crate) fn traverse<S: Send>(
    sym: &Symbolic,
    dir: Direction,
    threads: usize,
    work: impl Fn(usize) -> f64,
    scratch: impl Fn() -> S + Sync,
    body: impl Fn(&mut S, usize) -> Result<(), Error> + Sync,
) -> Result<(), Error> {
    let ns = sym.num_supernodes();
    if ns == 0 {
        return Ok(());
    }
    let weights: Vec<f64> = (0..ns).map(work).collect();
    debug_assert!(weights.iter().all(|&w| w >= 0.0), "a parent must never look cheaper than its child");
    let all: f64 = weights.iter().sum();
    let threads = threads.min(std::thread::available_parallelism().map_or(1, |p| p.get()));
    // Below about a millisecond of work, starting threads costs more than it saves. And
    // with tiny supernodes (chains, random effects) the time goes into memory access, which
    // more threads only slow down.
    let failed = Arc::new(AtomicBool::new(false));
    let pool = if threads > 1 && all > 5e7 && all > 2000.0 * ns as f64 { start_pool(threads, &failed) } else { None };
    let Some(pool) = pool else {
        let _guard = BlasThreading::set(true);
        let mut sc = scratch();
        let mut since = 0.0;
        let mut step = |s: usize| {
            // Look at the clock only every so often: many supernodes take nanoseconds.
            since += weights[s];
            if since > 1e6 {
                since = 0.0;
                check_interrupt()?;
                let r = body(&mut sc, s);
                check_interrupt()?; // before trusting r: a kernel may have been cut short
                return r;
            }
            body(&mut sc, s)
        };
        return match dir {
            Direction::Up => (0..ns).try_for_each(&mut step),
            Direction::Down => (0..ns).rev().try_for_each(&mut step),
        };
    };

    let mut total = vec![0.0f64; ns];
    for s in 0..ns {
        total[s] += weights[s];
        if sym.sparent[s] != NONE {
            total[sym.sparent[s] as usize] += total[s];
        }
    }
    let limit = all / (threads * 16) as f64;

    // Children lists; the roots are children of a virtual node `ns`.
    let parent = |s: usize| if sym.sparent[s] == NONE { ns } else { sym.sparent[s] as usize };
    let mut child_ptr = vec![0usize; ns + 2];
    for s in 0..ns {
        child_ptr[parent(s) + 1] += 1;
    }
    let pending = child_ptr[1..].iter().map(|&c| AtomicUsize::new(c)).collect();
    for s in 0..=ns {
        child_ptr[s + 1] += child_ptr[s];
    }
    let mut next = child_ptr.clone();
    let mut child = vec![0u32; ns];
    for s in 0..ns {
        child[next[parent(s)]] = s as u32;
        next[parent(s)] += 1;
    }

    let ctx = Ctx {
        sym,
        body: &body,
        scratch: Mutex::new(Vec::new()),
        new_scratch: &scratch,
        failed,
        error: Mutex::new(None),
        pending,
        child_ptr,
        child,
        total,
        limit,
    };
    let ctx = &ctx;
    let parallel = || pool.scope(|sc| {
        match dir {
            Direction::Down => ctx.spawn_children(sc, ns, |ctx, sc, batch| ctx.down(sc, batch)),
            Direction::Up => {
                for p in (0..=ns).filter(|&p| p == ns || !ctx.small(p)) {
                    if ctx.child_ptr[p] == ctx.child_ptr[p + 1] {
                        sc.spawn(move |sc| ctx.up_node(sc, p)); // heavy leaf
                    } else {
                        ctx.spawn_children(sc, p, move |ctx, sc, batch| {
                            // Heavy children start when their own children are done.
                            if ctx.small(ctx.child[batch.start] as usize) {
                                ctx.run_subtrees(batch.clone(), false);
                                ctx.finish(sc, p, batch.len());
                            }
                        });
                    }
                }
            }
        }
    });
    supervise(parallel, || {
        // Overrides an error found earlier: the host reports an interrupt only once, and
        // the caller may react to other errors by trying another method.
        *ctx.error.lock().unwrap() = Some(Error::Interrupted);
        ctx.failed.store(true, Release);
    });
    let e = ctx.error.lock().unwrap().take();
    e.map_or(Ok(()), Err)
}

/// Run `parallel`, which blocks until its pool is done, while this thread polls the
/// interrupt hook (workers must not call it) and calls `cancel` if it fires.
fn supervise(parallel: impl FnOnce() + Send, cancel: impl Fn()) {
    match INTERRUPT.get() {
        None => parallel(),
        Some(stop) => std::thread::scope(|t| {
            let (done, wait) = std::sync::mpsc::channel::<()>();
            t.spawn(move || {
                parallel();
                drop(done);
            });
            while wait.recv_timeout(POLL) == Err(RecvTimeoutError::Timeout) {
                if stop() {
                    cancel();
                }
            }
        }),
    }
}

/// Run tasks on a pool of their own, with interruption. `Ok(false)`: no pool available,
/// nothing was run.
pub(crate) fn parallel_region<'s>(threads: usize, body: impl FnOnce(&rayon::Scope<'s>) + Send) -> Result<bool, Error> {
    let threads = threads.min(std::thread::available_parallelism().map_or(1, |p| p.get()));
    let flag = Arc::new(AtomicBool::new(false));
    let Some(pool) = (if threads > 1 { start_pool(threads, &flag) } else { None }) else { return Ok(false) };
    supervise(|| pool.scope(body), || flag.store(true, Release));
    if flag.load(Acquire) { Err(Error::Interrupted) } else { Ok(true) }
}

struct Ctx<'a, S, F, N> {
    sym: &'a Symbolic,
    body: &'a F,
    /// Idle scratch spaces. A worker waiting for the pieces of a large operation may run
    /// another task meanwhile, so scratch belongs to the task, not to the thread.
    scratch: Mutex<Vec<S>>,
    new_scratch: &'a N,
    failed: Arc<AtomicBool>,
    error: Mutex<Option<Error>>,
    /// Unfinished children per node.
    pending: Vec<AtomicUsize>,
    child_ptr: Vec<usize>,
    child: Vec<u32>,
    /// Work of the subtree rooted at each node.
    total: Vec<f64>,
    limit: f64,
}

/// Range of positions in `Ctx::child`: one heavy node, or several small subtrees.
type Batch = std::ops::Range<usize>;

impl<S: Send, F: Fn(&mut S, usize) -> Result<(), Error> + Sync, N: Fn() -> S + Sync> Ctx<'_, S, F, N> {
    fn fail(&self, e: Error) {
        // The reason first: once the flag is up, kernels stop early and other workers
        // may report errors that are only a consequence of that.
        self.error.lock().unwrap().get_or_insert(e);
        self.failed.store(true, Release);
    }

    /// Small subtrees are processed whole, by one task.
    fn small(&self, s: usize) -> bool {
        self.total[s] <= self.limit
    }

    /// One task per heavy child; small siblings are grouped up to the work limit.
    fn spawn_children<'s>(&'s self, scope: &rayon::Scope<'s>, p: usize, f: impl Fn(&'s Self, &rayon::Scope<'s>, Batch) + Send + Copy + 's) {
        let end = self.child_ptr[p + 1];
        let mut start = self.child_ptr[p];
        while start < end {
            let mut stop = start + 1;
            let mut sum = self.total[self.child[start] as usize];
            while sum <= self.limit && stop < end && sum + self.total[self.child[stop] as usize] <= self.limit {
                sum += self.total[self.child[stop] as usize];
                stop += 1;
            }
            let batch = start..stop;
            scope.spawn(move |sc| f(self, sc, batch));
            start = stop;
        }
    }

    fn run(&self, nodes: impl Iterator<Item = usize>) {
        let idle = self.scratch.lock().unwrap().pop();
        let mut sc = idle.unwrap_or_else(self.new_scratch);
        for s in nodes {
            if self.failed.load(Relaxed) {
                break;
            }
            if let Err(e) = (self.body)(&mut sc, s) {
                self.fail(e);
                break;
            }
        }
        self.scratch.lock().unwrap().push(sc);
    }

    fn run_subtrees(&self, batch: Batch, down: bool) {
        let nodes = self.child[batch].iter().flat_map(|&s| self.sym.first_desc[s as usize] as usize..=s as usize);
        if down {
            self.run(nodes.rev())
        } else {
            self.run(nodes)
        }
    }

    fn down<'s>(&'s self, scope: &rayon::Scope<'s>, batch: Batch) {
        let s = self.child[batch.start] as usize;
        if self.small(s) {
            return self.run_subtrees(batch, true);
        }
        self.run(std::iter::once(s));
        self.spawn_children(scope, s, |ctx, sc, b| ctx.down(sc, b));
    }

    fn up_node<'s>(&'s self, scope: &rayon::Scope<'s>, s: usize) {
        self.run(std::iter::once(s));
        let p = self.sym.sparent[s];
        self.finish(scope, if p == NONE { self.sym.num_supernodes() } else { p as usize }, 1);
    }

    /// `count` children of `p` are done; start `p` if they were the last ones.
    fn finish<'s>(&'s self, scope: &rayon::Scope<'s>, p: usize, count: usize) {
        // AcqRel: whoever starts p sees the writes of all its children.
        if self.pending[p].fetch_sub(count, AcqRel) == count && p < self.sym.num_supernodes() {
            scope.spawn(move |sc| self.up_node(sc, p));
        }
    }
}
