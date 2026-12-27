//! Left-looking selected inversion with task parallelism (Jacquelin, Lin, Jia, Zhao &
//! Yang, "A Left-Looking Selected Inversion Algorithm and Task Parallelism on Shared
//! Memory Systems", arXiv:1604.02528).
//!
//! The usual algorithm lets supernode J *pull* Z[S,S] from its finished ancestors. Here a
//! finished supernode K *pushes* its contribution to every descendant J that has rows in
//! K, after which it is not needed again:
//!
//! ```text
//! finish(K):   Z[K,K] = inv(D_KK) - L[S,K]' Z[S,K]          (all pushes into K are done)
//! push(K, J):  Z[I,J] -= Z[I,K] L[K,J]   for the rows I >= K of J
//!              Z[K,J] -= Z[I,K]' L[I,J]  for the rows I > K of J
//! ```
//!
//! Pushes from one K into different J are independent tasks. Unlike the paper's OpenMP
//! program there is no barrier after each K: J is finished as soon as its own count of
//! outstanding pushes reaches zero. L and Z are needed at the same time, which doubles the
//! memory. The order in which pushes arrive depends on timing, so with several threads the
//! last digits of the result can vary from run to run.

use crate::blas;
use crate::inverse::{ancestor_col, relative_rows, to_block_ldl, SelectedInverse};
use crate::numeric::{grab, physical_memory, zeroed, Factor};
use crate::sched::{check_interrupt, parallel_region, stopped, traverse, Direction, Shared};
use crate::symbolic::{Block, Symbolic};
use crate::Error;
use std::sync::atomic::{AtomicUsize, Ordering::*};
use std::sync::Mutex;

struct Work<'a> {
    sym: &'a Symbolic,
    l: Shared,
    z: Shared,
    /// Pushes each supernode still waits for.
    pending: Vec<AtomicUsize>,
    /// Pushes waiting to be applied to each supernode, by index into `updates_of(k)`, and
    /// whether a task is applying them. One task at a time writes a supernode.
    ///
    /// (Not simply a lock held during the push: a worker that waits for the pieces of a
    /// large product may start another push, into the same supernode, and block itself.)
    queues: Vec<Mutex<Queue>>,
    buffers: Mutex<Vec<Buffers>>,
}

#[derive(Default)]
struct Queue {
    waiting: Vec<(u32, Block)>,
    busy: bool,
}

#[derive(Default)]
struct Buffers {
    rel: Vec<u32>,
    sub: Vec<f64>,
}

impl Factor {
    /// Like `selected_inverse`, with the left-looking algorithm. Uses twice the memory.
    pub fn selected_inverse_left_looking(self, threads: usize) -> Result<SelectedInverse, Error> {
        let kind = self.kind();
        let log_abs_det = self.log_abs_det();
        let (sym, mut val) = self.into_parts();
        let ns = sym.num_supernodes();
        let bytes = 16 * val.len();
        if bytes > physical_memory() {
            return Err(Error::TooLarge(bytes));
        }
        let mut inverse = zeroed(val.len()).ok_or(Error::TooLarge(bytes))?;
        let work = Work {
            sym: &sym,
            l: Shared::new(&mut val),
            z: Shared::new(&mut inverse),
            pending: (0..ns).map(|s| AtomicUsize::new(sym.blocks_of(s).len())).collect(),
            queues: (0..ns).map(|_| Mutex::new(Queue::default())).collect(),
            buffers: Mutex::new(Vec::new()),
        };
        // Bring every supernode into the form L[S,J] inv(L_JJ), inv(D_JJ). They are
        // independent; the tree order only serves the scheduling.
        let cost = |s: usize| (sym.width(s) as f64).powi(2) * (sym.width(s) + sym.height(s)) as f64 + 50.0;
        traverse(&sym, Direction::Up, threads, cost, Vec::new, |buf, s| {
            unsafe { to_block_ldl(&sym, kind, work.l, s, buf) };
            Ok(())
        })?;
        let work = &work;
        let flops = sym.inverse_flops();
        let ran = threads > 1
            && flops > 5e7
            && flops > 2000.0 * ns as f64
            && parallel_region(threads, |scope| {
                // Only the roots wait for nothing.
                for s in (0..ns).filter(|&s| work.sym.blocks_of(s).is_empty()) {
                    scope.spawn(move |scope| work.finish(scope, s));
                }
            })?;
        if !ran {
            let _single = blas::BlasThreading::set(true);
            let mut buf = Buffers::default();
            for k in (0..ns).rev() {
                check_interrupt()?;
                // Safety: one thread, and k's ancestors have all been pushed.
                unsafe {
                    work.diagonal(k);
                    sym.updates_of(k).iter().for_each(|u| work.push(k, u, &mut buf));
                }
            }
        }
        drop(val);
        Ok(SelectedInverse::from_parts(sym, inverse, log_abs_det))
    }
}

impl Work<'_> {
    fn finish<'s>(&'s self, scope: &rayon::Scope<'s>, k: usize) {
        // Safety: no push into k is outstanding, so its part of Z is ours alone.
        unsafe { self.diagonal(k) };
        for u in self.sym.updates_of(k) {
            scope.spawn(move |scope| {
                if stopped() {
                    return; // the region reports it
                }
                let j = u.snode as usize;
                {
                    let mut queue = self.queues[j].lock().unwrap();
                    queue.waiting.push((k as u32, *u));
                    if std::mem::replace(&mut queue.busy, true) {
                        return; // the task that is writing j will take care of it
                    }
                }
                let mut buf = self.buffers.lock().unwrap().pop().unwrap_or_default();
                let mut done = 0;
                loop {
                    let next = {
                        let mut queue = self.queues[j].lock().unwrap();
                        let next = queue.waiting.pop();
                        queue.busy = next.is_some();
                        next
                    };
                    let Some((k, u)) = next else { break };
                    // Safety: k is finished, and `busy` makes us the only writer of j.
                    unsafe { self.push(k as usize, &u, &mut buf) };
                    done += 1;
                }
                self.buffers.lock().unwrap().push(buf);
                // AcqRel: whoever finishes j sees what all pushes wrote.
                if self.pending[j].fetch_sub(done, AcqRel) == done {
                    self.finish(scope, j);
                }
            });
        }
    }

    /// Z[K,K] from the finished Z[S,K].
    unsafe fn diagonal(&self, k: usize) {
        let sym = self.sym;
        let (w, m) = (sym.width(k), sym.height(k));
        let ld = w + m;
        let (l, z) = (self.l.at(sym.val_ptr[k]), self.z.at(sym.val_ptr[k]));
        for j in 0..w {
            std::ptr::copy_nonoverlapping(l.add(j * ld), z.add(j * ld), w);
        }
        blas::gemm(true, false, w, w, m, -1.0, z.add(w), ld, l.add(w), ld, 1.0, z, ld);
        blas::symmetrize(w, z, ld);
    }

    /// Contribution of finished supernode k to its descendant j; `u.start..u.end` are the
    /// rows of j that are columns of k.
    unsafe fn push(&self, k: usize, u: &Block, buf: &mut Buffers) {
        let sym = self.sym;
        let j = u.snode as usize;
        let (w, m) = (sym.width(j), sym.height(j));
        let ld = w + m;
        let (b0, b1) = (u.start as usize, u.end as usize);
        let (lj, zj) = (self.l.at(sym.val_ptr[j]).add(w) as *const f64, self.z.at(sym.val_ptr[j]).add(w));
        let rows = sym.rows_of(j);
        let block = Block { snode: k as u32, ..*u };
        relative_rows(sym, rows, &block, &mut buf.rel);
        let (r, nc) = (m - b0, b1 - b0);
        // Z[I,K] for the rows I of j from K on, and only the columns j refers to.
        let sub = grab(&mut buf.sub, r * nc).as_mut_ptr();
        for c in 0..nc {
            let (src, dst) = (ancestor_col(sym, self.z, k, rows[b0 + c]), sub.add(c * r));
            for i in 0..r {
                *dst.add(i) = *src.add(*buf.rel.get_unchecked(i) as usize);
            }
        }
        blas::gemm(false, false, r, w, nc, -1.0, sub, r, lj.add(b0), ld, 1.0, zj.add(b0), ld);
        blas::gemm(true, false, nc, w, r - nc, -1.0, sub.add(nc), r, lj.add(b1), ld, 1.0, zj.add(b0), ld);
    }
}
