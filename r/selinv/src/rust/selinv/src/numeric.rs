//! Supernodal left-looking factorization P A P' = L D L'.
//!
//! Storage of supernode J (w columns, m below-diagonal rows) is a dense
//! column-major (w+m) x w block. After factorization it holds
//!
//! * Cholesky: `L_JJ` (lower) and `L_SJ` with `A = L L'`;
//! * LDL': `inv(D_JJ)` (full, symmetric) and the block-unit `L_SJ`, i.e. the pair
//!   the selected inversion starts from. `D_JJ` itself is kept separately
//!   because later supernodes need it for their updates.

use crate::blas;
use crate::sched::{on_worker, stopped, traverse, Direction, Shared};
use crate::symbolic::{Block, Symbolic};
use crate::{Error, Method, SymCsc};
use rayon::iter::{IndexedParallelIterator, IntoParallelIterator, ParallelIterator};
use std::sync::{Arc, Mutex};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FactorKind {
    Cholesky,
    Ldlt,
}

#[derive(Debug, Clone)]
pub struct Factor {
    pub(crate) sym: Arc<Symbolic>,
    pub(crate) kind: FactorKind,
    pub(crate) val: Vec<f64>,
    log_abs_det: f64,
    negative_pivots: usize,
}

struct Scratch {
    /// Global row -> local row of the supernode being assembled.
    map: Vec<u32>,
    buf: Buffers,
    /// Spare buffers for updates that run at the same time.
    spare: Mutex<Vec<Buffers>>,
    ipiv: Vec<i32>,
    work: Vec<f64>,
}

impl Scratch {
    fn new(n: usize) -> Self {
        Scratch { map: vec![0; n], buf: Buffers::default(), spare: Mutex::new(Vec::new()), ipiv: Vec::new(), work: Vec::new() }
    }
}

#[derive(Default)]
struct Buffers {
    rel: Vec<u32>,
    upd: Vec<f64>,
    tmp: Vec<f64>,
}

/// Bytes of installed memory; `usize::MAX` (no limit) where it cannot be determined.
pub(crate) fn physical_memory() -> usize {
    static BYTES: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *BYTES.get_or_init(|| query_memory().filter(|&b| b > 0).unwrap_or(usize::MAX))
}

#[cfg(target_os = "macos")]
fn query_memory() -> Option<usize> {
    extern "C" {
        fn sysctlbyname(name: *const std::ffi::c_char, old: *mut u64, old_len: *mut usize, new: *const std::ffi::c_void, new_len: usize) -> i32;
    }
    let (mut mem, mut len) = (0u64, 8usize);
    // Safety: hw.memsize is a 64-bit integer; name is nul-terminated.
    let ok = unsafe { sysctlbyname(c"hw.memsize".as_ptr(), &mut mem, &mut len, std::ptr::null(), 0) } == 0;
    ok.then_some(mem as usize)
}

#[cfg(windows)]
fn query_memory() -> Option<usize> {
    #[repr(C)]
    struct MemoryStatusEx {
        length: u32,
        load: u32,
        /// Total and available bytes of: physical memory, page file, address space.
        sizes: [u64; 7],
    }
    #[link(name = "kernel32")]
    extern "system" {
        fn GlobalMemoryStatusEx(status: *mut MemoryStatusEx) -> i32;
    }
    let mut s = MemoryStatusEx { length: std::mem::size_of::<MemoryStatusEx>() as u32, load: 0, sizes: [0; 7] };
    // Safety: `s` has the documented layout and announces its size.
    let ok = unsafe { GlobalMemoryStatusEx(&mut s) } != 0;
    ok.then_some(s.sizes[0] as usize)
}

#[cfg(not(any(target_os = "macos", windows)))]
fn query_memory() -> Option<usize> {
    let text = std::fs::read_to_string("/proc/meminfo").ok()?;
    let line = text.lines().find(|l| l.starts_with("MemTotal:"))?;
    let total = line.split_whitespace().nth(1)?.parse::<usize>().ok()?.checked_mul(1024)?;
    // Containers and batch jobs can have less: cgroup v2, then v1 ("max" fails to parse).
    let limit = ["/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory/memory.limit_in_bytes"]
        .iter()
        .find_map(|f| std::fs::read_to_string(f).ok()?.trim().parse::<usize>().ok());
    Some(limit.map_or(total, |l| l.min(total)))
}

/// A zeroed vector, or `None` instead of aborting the process if memory runs out.
pub(crate) fn zeroed(len: usize) -> Option<Vec<f64>> {
    if len == 0 {
        return Some(Vec::new());
    }
    let layout = std::alloc::Layout::array::<f64>(len).ok()?;
    // Safety: non-zero size; all-zero bytes are a valid f64; length and capacity match
    // the allocation, which comes from the global allocator as Vec requires.
    unsafe {
        let p = std::alloc::alloc_zeroed(layout) as *mut f64;
        (!p.is_null()).then(|| Vec::from_raw_parts(p, len, len))
    }
}

/// Grow-only buffer access; contents are unspecified.
pub(crate) fn grab(v: &mut Vec<f64>, len: usize) -> &mut [f64] {
    if v.len() < len {
        v.resize(len, 0.0);
    }
    &mut v[..len]
}

impl Factor {
    /// Numerically factor `a`, whose pattern must be the one that was analyzed.
    pub fn new(sym: Arc<Symbolic>, a: &SymCsc, method: Method, threads: usize) -> Result<Self, Error> {
        if !sym.matches(a) {
            return Err(Error::InvalidInput("matrix pattern differs from the analyzed pattern".into()));
        }
        if a.values().iter().any(|v| !v.is_finite()) {
            return Err(Error::InvalidInput("matrix contains NaN or infinite values".into()));
        }
        match method {
            Method::Cholesky => Self::factor(sym, a, FactorKind::Cholesky, threads),
            Method::Ldlt => Self::factor(sym, a, FactorKind::Ldlt, threads),
            Method::LdlNoPivot => Self::factor_no_pivot(sym, a, threads),
            Method::Auto => match Self::factor(sym.clone(), a, FactorKind::Cholesky, threads) {
                Err(Error::NotPositiveDefinite(_)) => Self::factor(sym, a, FactorKind::Ldlt, threads),
                r => r,
            },
        }
    }

    pub fn kind(&self) -> FactorKind {
        self.kind
    }
    pub fn symbolic(&self) -> &Arc<Symbolic> {
        &self.sym
    }
    pub(crate) fn into_parts(self) -> (Arc<Symbolic>, Vec<f64>) {
        (self.sym, self.val)
    }
    /// log |det A|
    pub fn log_abs_det(&self) -> f64 {
        self.log_abs_det
    }
    /// Number of negative eigenvalues of A (Sylvester's law of inertia). Only as
    /// reliable as the factorization: check `Factor::backward_error`.
    pub fn negative_pivots(&self) -> usize {
        self.negative_pivots
    }

    /// Solve A x = b.
    pub fn solve(&self, b: &[f64]) -> Vec<f64> {
        let sym = &*self.sym;
        assert_eq!(b.len(), sym.n);
        let mut x: Vec<f64> = sym.perm.iter().map(|&p| b[p as usize]).collect();
        let ns = sym.num_supernodes();
        // Supernode s as (first column, width, leading dimension, values).
        let part = |s: usize| {
            let (w, m) = (sym.width(s), sym.height(s));
            (sym.super_ptr[s] as usize, w, w + m, &self.val[sym.val_ptr[s]..sym.val_ptr[s + 1]])
        };
        let mut t = Vec::new();
        for s in 0..ns {
            let (f, w, ld, v) = part(s);
            if self.kind == FactorKind::Cholesky {
                for k in 0..w {
                    x[f + k] /= v[k * (ld + 1)];
                    for i in k + 1..w {
                        x[f + i] -= v[i + k * ld] * x[f + k];
                    }
                }
            }
            for k in 0..w {
                for (l, &r) in v[k * ld + w..(k + 1) * ld].iter().zip(sym.rows_of(s)) {
                    x[r as usize] -= l * x[f + k];
                }
            }
        }
        for s in (0..ns).rev() {
            let (f, w, ld, v) = part(s);
            if self.kind == FactorKind::Ldlt {
                // The diagonal block holds inv(D).
                t.clear();
                t.extend((0..w).map(|i| (0..w).map(|k| v[i + k * ld] * x[f + k]).sum::<f64>()));
                x[f..f + w].copy_from_slice(&t);
            }
            for k in (0..w).rev() {
                let below = v[k * ld + w..(k + 1) * ld].iter().zip(sym.rows_of(s));
                x[f + k] -= below.map(|(l, &r)| l * x[r as usize]).sum::<f64>();
                if self.kind == FactorKind::Cholesky {
                    for i in k + 1..w {
                        x[f + k] -= v[i + k * ld] * x[f + i];
                    }
                    x[f + k] /= v[k * (ld + 1)];
                }
            }
        }
        let mut out = vec![0.0; sym.n];
        for (k, &p) in sym.perm.iter().enumerate() {
            out[p as usize] = x[k];
        }
        out
    }

    /// Columns of inv(A) in which element growth may have cost the inversion of an
    /// LDL' factor its accuracy, computed independently (by solving, with one step of
    /// refinement) so that the inversion can be checked against them. Usually empty.
    ///
    /// In z_jj = inv(D)_jj + l' Z[S,S] l the first term is known to eps |inv(D)_jj|,
    /// other entries of the row to eps times its natural size (z_jj may be tiny),
    /// and errors E_i of ancestors' entries, taken as independent, enter as
    /// sum l_i^2 E_i. If a tiny pivot makes inv(D) and L huge and the terms cancel,
    /// E_j shows it. The estimate can be far too pessimistic, hence the real check.
    pub(crate) fn suspect_columns(&self, a: &SymCsc, size: &[f64]) -> Vec<(usize, Vec<f64>)> {
        const TOLERATED: f64 = 1e-9;
        const CHECKED: usize = 8;
        if self.kind == FactorKind::Cholesky {
            return Vec::new(); // no cancellation: both terms are positive
        }
        let sym = &*self.sym;
        let mut err = vec![0.0f64; sym.n];
        for s in (0..sym.num_supernodes()).rev() {
            let (w, ld) = (sym.width(s), sym.width(s) + sym.height(s));
            for k in 0..w {
                let col = &self.val[sym.val_ptr[s] + k * ld..][..ld];
                let j = sym.super_ptr[s] as usize + k;
                let own = f64::EPSILON * (col[k].abs() + 1.0 / size[sym.perm[j] as usize]);
                let inherited: f64 = col[w..].iter().zip(sym.rows_of(s)).map(|(l, &r)| l * l * err[r as usize]).sum();
                err[j] = own + inherited;
            }
        }
        let mut worst: Vec<(f64, usize)> = Vec::new();
        for (e, &p) in err.iter().zip(&sym.perm) {
            let e = e * size[p as usize];
            if !(e <= TOLERATED) {
                worst.push((if e.is_nan() { f64::INFINITY } else { e }, p as usize));
            }
        }
        if worst.len() > CHECKED {
            worst.select_nth_unstable_by(CHECKED - 1, |a, b| b.0.total_cmp(&a.0));
            worst.truncate(CHECKED);
        }
        worst.into_iter().map(|(_, j)| (j, self.inverse_column(a, j))).collect()
    }

    /// Column j of inv(A), by solving; LDL' gets one step of iterative refinement.
    pub(crate) fn inverse_column(&self, a: &SymCsc, j: usize) -> Vec<f64> {
        let mut b = vec![0.0; self.sym.n];
        b[j] = 1.0;
        let mut x = self.solve(&b);
        if self.kind == FactorKind::Ldlt {
            a.subtract_product(&x, &mut b);
            for (x, d) in x.iter_mut().zip(self.solve(&b)) {
                *x += d;
            }
        }
        x
    }

    /// Componentwise backward error of solving with a (fixed) random right-hand side:
    /// the size of the relative perturbation of A that the factors really represent.
    /// Near machine precision when the factorization is stable.
    pub fn backward_error(&self, a: &SymCsc) -> f64 {
        let n = a.n();
        let mut rng = crate::gen::Rng::new(20110201);
        // Scale b like A's rows so that badly scaled problems are judged fairly.
        let size = a.equilibration();
        let b: Vec<f64> = size.iter().map(|s| s.sqrt() * (rng.unit() + 0.5) * if rng.unit() < 0.5 { -1.0 } else { 1.0 }).collect();
        let x = self.solve(&b);
        let (mut r, mut scale) = (b.clone(), b.iter().map(|v| v.abs()).collect::<Vec<_>>());
        for j in 0..n {
            for q in a.colptr()[j]..a.colptr()[j + 1] {
                let (i, v) = (a.rowidx()[q] as usize, a.values()[q]);
                r[i] -= v * x[j];
                scale[i] += (v * x[j]).abs();
                if i != j {
                    r[j] -= v * x[i];
                    scale[j] += (v * x[i]).abs();
                }
            }
        }
        r.iter().zip(&scale).fold(0.0, |m: f64, (r, s)| {
            let e = r.abs() / s;
            if e.is_nan() { f64::INFINITY } else { m.max(e) }
        })
    }

    /// Supernodal left-looking LDL' with diagonal D and without pivoting (Ng & Peyton).
    ///
    /// During the factorization a supernode holds the unit lower triangular L with D on the
    /// diagonal. A second sweep converts it into the form shared with `FactorKind::Ldlt`:
    /// inv(D_JJ) of the *block* factorization and the block-unit L_SJ.
    fn factor_no_pivot(sym: Arc<Symbolic>, a: &SymCsc, threads: usize) -> Result<Self, Error> {
        let ns = sym.num_supernodes();
        let bytes = 8 * sym.val_ptr[ns];
        if bytes > physical_memory() {
            return Err(Error::TooLarge(bytes));
        }
        let mut val = zeroed(sym.val_ptr[ns]).ok_or(Error::TooLarge(bytes))?;
        let vs = Shared::new(&mut val);
        let work = |s: usize| factor_work(&sym, s);
        let scratch = || Scratch::new(sym.n);
        traverse(&sym, Direction::Up, threads, work, scratch, |sc, s| unsafe {
            // Safety: as in `factor`.
            assemble(&sym, a.values(), vs, s, sc);
            update_all(&sym, vs, s, &|_| Middle::Diagonal, work(s), sc);
            let (w, m) = (sym.width(s), sym.height(s));
            dense_ldl(w + m, w, vs.at(sym.val_ptr[s]), w + m, &mut sc.buf.tmp)
                .map_err(|c| Error::SingularPivot(sym.perm[sym.super_ptr[s] as usize + c] as usize))
        })?;
        let (mut log_abs_det, mut negative_pivots) = (0.0, 0);
        for s in 0..ns {
            for k in 0..sym.width(s) {
                let d: f64 = val[sym.val_ptr[s] + k * (sym.width(s) + sym.height(s) + 1)];
                log_abs_det += d.abs().ln();
                negative_pivots += (d < 0.0) as usize;
            }
        }
        let vs = Shared::new(&mut val);
        // Supernodes are independent here; the tree order is only used for scheduling.
        let convert = |s: usize| (sym.width(s) as f64).powi(2) * (sym.width(s) + 2 * sym.height(s)) as f64 + 50.0;
        traverse(&sym, Direction::Up, threads, convert, || Vec::new(), |buf, s| unsafe {
            to_block_form(sym.width(s), sym.height(s), vs.at(sym.val_ptr[s]), buf);
            Ok(())
        })?;
        Ok(Factor { sym, kind: FactorKind::Ldlt, val, log_abs_det, negative_pivots })
    }

    fn factor(sym: Arc<Symbolic>, a: &SymCsc, kind: FactorKind, threads: usize) -> Result<Self, Error> {
        let ns = sym.num_supernodes();
        // LDL' only: D_JJ (w x w) per supernode, plus (log|det|, #negative) of each block.
        let mut d_ptr = vec![0usize; ns + 1];
        for s in 0..ns {
            d_ptr[s + 1] = d_ptr[s] + sym.width(s) * sym.width(s);
        }
        // A failed allocation would abort the process (and a host such as R with it).
        let bytes = 8 * (sym.val_ptr[ns] + if kind == FactorKind::Ldlt { d_ptr[ns] } else { 0 });
        if bytes > physical_memory() {
            return Err(Error::TooLarge(bytes));
        }
        let mut val = zeroed(sym.val_ptr[ns]).ok_or(Error::TooLarge(bytes))?;
        let mut d = zeroed(if kind == FactorKind::Ldlt { d_ptr[ns] } else { 0 }).ok_or(Error::TooLarge(bytes))?;
        let mut stats = vec![0.0; 2 * ns];
        let (vs, ds, st) = (Shared::new(&mut val), Shared::new(&mut d), Shared::new(&mut stats));

        let work = |s: usize| factor_work(&sym, s);
        let scratch = || Scratch::new(sym.n);

        traverse(&sym, Direction::Up, threads, work, scratch, |sc, s| unsafe {
            // Safety: s's storage is written only here; descendants are finished (see `Shared`).
            assemble(&sym, a.values(), vs, s, sc);
            let dk = |k: usize| if kind == FactorKind::Ldlt { Middle::Block(ds.at(d_ptr[k])) } else { Middle::None };
            update_all(&sym, vs, s, &dk, work(s), sc);
            let (w, m) = (sym.width(s), sym.height(s));
            let x = vs.at(sym.val_ptr[s]);
            let stat = st.at(2 * s);
            match kind {
                FactorKind::Cholesky => dense_cholesky(w, m, x, stat).map_err(|c| {
                    Error::NotPositiveDefinite(sym.perm[sym.super_ptr[s] as usize + c] as usize)
                }),
                FactorKind::Ldlt => dense_ldlt(w, m, x, ds.at(d_ptr[s]), stat, sc).map_err(|c| {
                    Error::SingularPivot(sym.perm[sym.super_ptr[s] as usize + c] as usize)
                }),
            }
        })?;
        let log_abs_det = stats.chunks(2).map(|c| c[0]).sum();
        let negative_pivots = stats.chunks(2).map(|c| c[1] as usize).sum();
        Ok(Factor { sym, kind, val, log_abs_det, negative_pivots })
    }
}

/// Cost of the updates *into* supernode s plus its own dense factorization.
fn factor_work(sym: &Symbolic, s: usize) -> f64 {
    let (w, m) = (sym.width(s) as f64, sym.height(s) as f64);
    let update = |u: &Block| {
        let k = u.snode as usize;
        2.0 * (u.end - u.start) as f64 * (sym.height(k) as f64 - u.start as f64) * sym.width(k) as f64 + 50.0
    };
    sym.updates_of(s).iter().map(update).sum::<f64>() + w * w * (w / 3.0 + m) + 100.0
}

/// Scatter A's columns into supernode s and set `sc.map` for its rows.
unsafe fn assemble(sym: &Symbolic, ax: &[f64], vs: Shared, s: usize, sc: &mut Scratch) {
    let (first, last) = (sym.super_ptr[s] as usize, sym.super_ptr[s + 1] as usize);
    let (w, m) = (last - first, sym.height(s));
    for (k, r) in (first..last).enumerate() {
        sc.map[r] = k as u32;
    }
    for (k, &r) in sym.rows_of(s).iter().enumerate() {
        sc.map[r as usize] = (w + k) as u32;
    }
    let x = vs.at(sym.val_ptr[s]);
    for j in first..last {
        let col = x.add((j - first) * (w + m));
        for q in sym.ap[j]..sym.ap[j + 1] {
            *col.add(sc.map[sym.ai[q] as usize] as usize) = ax[sym.amap[q]];
        }
    }
}

/// Subtract the contributions of all descendants from supernode s. If that is much work,
/// the columns of s are divided into panels that are updated at the same time: every
/// panel reads the (finished) descendants and writes only its own columns.
unsafe fn update_all(sym: &Symbolic, vs: Shared, s: usize, dk: &(dyn Fn(usize) -> Middle + Sync), cost: f64, sc: &mut Scratch) {
    let w = sym.width(s);
    let panels = if cost > 2e7 && on_worker() { (w / 32).min(4 * rayon::current_num_threads()) } else { 1 };
    let Scratch { map, buf, spare, .. } = sc;
    if panels <= 1 {
        for u in sym.updates_of(s) {
            let k = u.snode as usize;
            update(sym, vs, s, k, u.start as usize, u.end as usize, dk(k), map, buf);
        }
        return;
    }
    let (map, spare, first) = (&map[..], &*spare, sym.super_ptr[s]);
    (0..panels).into_par_iter().with_max_len(1).for_each(|p| {
        // Equal numbers of columns; the first panels are longer, but there are more
        // panels than threads, so that stealing evens this out.
        let (c0, c1) = ((p * w / panels) as u32, ((p + 1) * w / panels) as u32);
        let idle = spare.lock().unwrap().pop();
        let mut buf = idle.unwrap_or_default();
        for u in sym.updates_of(s) {
            let k = u.snode as usize;
            let rows = &sym.rows_of(k)[u.start as usize..u.end as usize];
            let q0 = u.start as usize + rows.partition_point(|&r| r < first + c0);
            let q1 = u.start as usize + rows.partition_point(|&r| r < first + c1);
            if q0 < q1 && !stopped() {
                update(sym, vs, s, k, q0, q1, dk(k), map, &mut buf);
            }
        }
        spare.lock().unwrap().push(buf);
    });
}

/// Subtract supernode k's contribution from supernode s. Rows p0..p1 of k's row
/// list are the columns of s being updated.
unsafe fn update(sym: &Symbolic, vs: Shared, s: usize, k: usize, p0: usize, p1: usize, dk: Middle, map: &[u32], sc: &mut Buffers) {
    let (wk, mk) = (sym.width(k), sym.height(k));
    let ldk = wk + mk;
    let ld = sym.width(s) + sym.height(s);
    let x = vs.at(sym.val_ptr[s]);
    let src = vs.at(sym.val_ptr[k]).add(wk + p0) as *const f64; // first updating row
    let (nc, nr) = (p1 - p0, mk - p0);

    sc.rel.clear();
    sc.rel.extend(sym.rows_of(k)[p0..].iter().map(|&r| map[r as usize]));
    let rel = &sc.rel[..];

    if nr * wk <= 32 || (wk == 1 && nr <= 64) {
        // Tiny source: update in place, avoiding call and buffer overhead.
        for j in 0..nc {
            let dst = x.add(rel[j] as usize * ld);
            for c in 0..wk {
                let col = src.add(c * ldk);
                let f = match dk {
                    Middle::None => *col.add(j),
                    Middle::Diagonal => *col.add(j) * *vs.at(sym.val_ptr[k] + c * (ldk + 1)),
                    Middle::Block(d) => (0..wk).map(|e| *d.add(c + e * wk) * *src.add(j + e * ldk)).sum(),
                };
                for i in j..nr {
                    *dst.add(*rel.get_unchecked(i) as usize) -= *col.add(i) * f;
                }
            }
        }
        return;
    }

    let contiguous = (rel[nr - 1] - rel[0]) as usize == nr - 1;
    if matches!(dk, Middle::None) && contiguous {
        // The target rows are contiguous: no need for a temporary (Ng & Peyton).
        let dst = x.add(rel[0] as usize * (ld + 1));
        blas::syrk_lower(nc, wk, -1.0, src, ldk, 1.0, dst, ld);
        blas::gemm(false, true, nr - nc, nc, wk, -1.0, src.add(nc), ldk, src, ldk, 1.0, dst.add(nc), ld);
        return;
    }
    let u = grab(&mut sc.upd, nr * nc).as_mut_ptr();
    match dk {
        Middle::None => {
            blas::syrk_lower(nc, wk, 1.0, src, ldk, 0.0, u, nr);
            blas::gemm(false, true, nr - nc, nc, wk, 1.0, src.add(nc), ldk, src, ldk, 0.0, u.add(nc), nr);
        }
        Middle::Diagonal => {
            let t = grab(&mut sc.tmp, wk * nc).as_mut_ptr(); // D L_{s,k}'
            for c in 0..wk {
                let d = *vs.at(sym.val_ptr[k] + c * (ldk + 1));
                for j in 0..nc {
                    *t.add(c + j * wk) = d * *src.add(j + c * ldk);
                }
            }
            if contiguous {
                return blas::gemm_lower(nr, nc, wk, -1.0, src, ldk, t, wk, 1.0, x.add(rel[0] as usize * (ld + 1)), ld);
            }
            blas::gemm_lower(nr, nc, wk, 1.0, src, ldk, t, wk, 0.0, u, nr);
        }
        Middle::Block(d) => {
            let t = grab(&mut sc.tmp, wk * nc).as_mut_ptr(); // D_kk L_{s,k}'
            blas::gemm(false, true, wk, nc, wk, 1.0, d, wk, src, ldk, 0.0, t, wk);
            blas::gemm(false, false, nr, nc, wk, 1.0, src, ldk, t, wk, 0.0, u, nr);
        }
    }
    for j in 0..nc {
        let dst = x.add(rel[j] as usize * ld);
        let col = u.add(j * nr);
        for i in j..nr {
            *dst.add(*rel.get_unchecked(i) as usize) -= *col.add(i);
        }
    }
}

/// What stands between L and L' in the factorization.
#[derive(Clone, Copy)]
enum Middle {
    /// Nothing: Cholesky.
    None,
    /// A diagonal matrix, stored on the diagonal of L's supernodes.
    Diagonal,
    /// A dense block per supernode.
    Block(*const f64),
}

/// LDL' of the n leading columns of a dense m x n lower trapezoid, without pivoting. On
/// return it holds L below the diagonal and D on it. Err(k): pivot k is zero.
unsafe fn dense_ldl(m: usize, n: usize, a: *mut f64, lda: usize, buf: &mut Vec<f64>) -> Result<(), usize> {
    if n <= 8 {
        for j in 0..n {
            let cj = a.add(j * lda);
            for k in 0..j {
                let ck = a.add(k * lda);
                let f = *ck.add(j) * *ck.add(k);
                for i in j..m {
                    *cj.add(i) -= f * *ck.add(i);
                }
            }
            let d = *cj.add(j);
            if d == 0.0 || !d.is_finite() {
                return Err(j);
            }
            for i in j + 1..m {
                *cj.add(i) /= d;
            }
        }
        return Ok(());
    }
    let h = (n / 2).next_multiple_of(4);
    dense_ldl(m, h, a, lda, buf)?;
    if n > 1024 && stopped() {
        return Err(0); // reported as an interruption by the caller
    }
    let r = n - h;
    let t = grab(buf, h * r).as_mut_ptr(); // D1 L21'
    for k in 0..h {
        let d = *a.add(k * (lda + 1));
        for j in 0..r {
            *t.add(k + j * h) = d * *a.add(h + j + k * lda);
        }
    }
    let trailing = a.add(h * (lda + 1));
    blas::gemm_lower(m - h, r, h, -1.0, a.add(h), lda, t, h, 1.0, trailing, lda);
    dense_ldl(m - h, r, trailing, lda, buf).map_err(|k| k + h)
}

/// Turn a supernode of the scalar LDL' (unit L, D on the diagonal) into the block form:
/// L_SJ <- L_SJ inv(L_JJ) and the diagonal block <- inv(L_JJ D L_JJ'), full.
unsafe fn to_block_form(w: usize, m: usize, x: *mut f64, buf: &mut Vec<f64>) {
    let ld = w + m;
    if w == 1 {
        *x = 1.0 / *x;
        return;
    }
    // Unit triangular copy of L_JJ, its inverse V, and inv(D) V.
    let all = grab(buf, 3 * w * w);
    all.fill(0.0);
    let (l, rest) = all.split_at_mut(w * w);
    let (v, dv) = rest.split_at_mut(w * w);
    for j in 0..w {
        l[j * (w + 1)] = 1.0;
        v[j * (w + 1)] = 1.0;
        for i in j + 1..w {
            l[i + j * w] = *x.add(i + j * ld);
        }
    }
    blas::trsm_right_lower(false, m, w, l.as_ptr(), w, x.add(w), ld);
    blas::trsm_right_lower(false, w, w, l.as_ptr(), w, v.as_mut_ptr(), w);
    for j in 0..w {
        for i in j..w {
            dv[i + j * w] = v[i + j * w] / *x.add(i * (ld + 1));
        }
    }
    blas::gemm(true, false, w, w, w, 1.0, v.as_ptr(), w, dv.as_ptr(), w, 0.0, l.as_mut_ptr(), w);
    for j in 0..w {
        std::ptr::copy_nonoverlapping(l.as_ptr().add(j * w), x.add(j * ld), w);
    }
    blas::symmetrize(w, x, ld);
}

unsafe fn dense_cholesky(w: usize, m: usize, x: *mut f64, stat: *mut f64) -> Result<(), usize> {
    let ld = w + m;
    if w == 1 {
        let d = *x;
        if d.is_nan() || d <= 0.0 {
            return Err(0);
        }
        let r = d.sqrt();
        *x = r;
        for i in 1..=m {
            *x.add(i) /= r;
        }
        *stat = d.ln();
        return Ok(());
    }
    let info = blas::potrf_lower(w, x, ld);
    if info != 0 {
        return Err((info.max(1) - 1) as usize);
    }
    let mut logdet = 0.0;
    for j in 0..w {
        let d = *x.add(j * (ld + 1));
        // Some LAPACKs let NaN pivots through without setting info.
        if d.is_nan() || d <= 0.0 {
            return Err(j);
        }
        logdet += 2.0 * d.ln();
    }
    *stat = logdet;
    blas::trsm_right_lower(true, m, w, x, ld, x.add(w), ld);
    Ok(())
}

unsafe fn dense_ldlt(w: usize, m: usize, x: *mut f64, d: *mut f64, stat: *mut f64, sc: &mut Scratch) -> Result<(), usize> {
    let ld = w + m;
    if w == 1 {
        let p = *x;
        if p == 0.0 || !p.is_finite() {
            return Err(0);
        }
        *d = p;
        *x = 1.0 / p;
        for i in 1..=m {
            *x.add(i) /= p;
        }
        *stat = p.abs().ln();
        *stat.add(1) = (p < 0.0) as u8 as f64;
        return Ok(());
    }
    blas::mirror_lower(w, x, ld);
    for j in 0..w {
        std::ptr::copy_nonoverlapping(x.add(j * ld), d.add(j * w), w);
    }
    let info = blas::sytrf_lower(w, x, ld, &mut sc.ipiv, &mut sc.work);
    if info != 0 {
        return Err((info.max(1) - 1) as usize);
    }
    // Determinant and inertia from the 1x1 and 2x2 pivots.
    let (mut logdet, mut neg, mut j) = (0.0, 0, 0);
    while j < w {
        let a = *x.add(j * (ld + 1));
        if sc.ipiv[j] > 0 {
            logdet += a.abs().ln();
            neg += (a < 0.0) as usize;
            j += 1;
        } else {
            let b = *x.add(j * (ld + 1) + 1);
            let c = *x.add((j + 1) * (ld + 1));
            // Bunch-Kaufman 2x2 pivots always have a negative determinant.
            logdet += ((a / b) * (c / b) - 1.0).abs().ln() + 2.0 * b.abs().ln();
            neg += 1;
            j += 2;
        }
    }
    if !logdet.is_finite() {
        return Err(0);
    }
    *stat = logdet;
    *stat.add(1) = neg as f64;
    let info = blas::inverse_from_ldlt(w, x, ld, &sc.ipiv, &mut sc.work);
    if info != 0 {
        return Err((info.max(1) - 1) as usize);
    }
    if m > 0 {
        // L_SJ = B inv(D), then one refinement step L += (B - L D) inv(D) to remove the
        // error of multiplying by an explicit inverse. Several times faster than dsytrs.
        let b = x.add(w);
        let t = grab(&mut sc.buf.tmp, w * m).as_mut_ptr();
        blas::gemm(false, false, m, w, w, 1.0, b, ld, x, ld, 0.0, t, m);
        blas::gemm(false, false, m, w, w, -1.0, t, m, d, w, 1.0, b, ld);
        let r = grab(&mut sc.buf.upd, w * m).as_mut_ptr();
        for j in 0..w {
            std::ptr::copy_nonoverlapping(b.add(j * ld), r.add(j * m), m);
            std::ptr::copy_nonoverlapping(t.add(j * m), b.add(j * ld), m);
        }
        blas::gemm(false, false, m, w, w, 1.0, r, m, x, ld, 1.0, b, ld);
    }
    Ok(())
}
