//! C ABI used by `src/init.c`. No R API calls happen here, and no panic crosses
//! the boundary, so R's longjmp-based errors never skip Rust destructors.

use selinv::{selected_entries, selected_inverse, Error, Kernel, Method, Options, Ordering, Relax, SelectedInverse, SymCsc, Triangle};
use std::os::raw::{c_char, c_int};
use std::sync::OnceLock;
use std::panic::{catch_unwind, AssertUnwindSafe};

pub struct Handle {
    a: SymCsc,
    z: SelectedInverse,
}

unsafe fn report(buf: *mut c_char, len: usize, msg: &str) {
    if len == 0 {
        return;
    }
    let n = msg.len().min(len - 1);
    std::ptr::copy_nonoverlapping(msg.as_ptr() as *const c_char, buf, n);
    *buf.add(n) = 0;
}

/// R represents the data of empty vectors by a dangling, misaligned pointer, which
/// Rust slices and copies must not touch.
unsafe fn view<'a, T>(p: *const T, len: usize) -> &'a [T] {
    if len == 0 { &[] } else { std::slice::from_raw_parts(p, len) }
}

unsafe fn store(v: &[f64], dst: *mut f64) {
    if !v.is_empty() {
        std::ptr::copy_nonoverlapping(v.as_ptr(), dst, v.len());
    }
}

/// The dense backend compiled in, as a nul-terminated string.
#[no_mangle]
pub extern "C" fn selinvr_backend() -> *const c_char {
    static NAME: OnceLock<std::ffi::CString> = OnceLock::new();
    NAME.get_or_init(|| std::ffi::CString::new(selinv::blas::BACKEND).unwrap_or_default()).as_ptr()
}

static HOOK: OnceLock<extern "C" fn() -> c_int> = OnceLock::new();

/// Register the function that reports whether the user pressed Ctrl-C.
#[no_mangle]
pub extern "C" fn selinvr_set_interrupt_hook(hook: extern "C" fn() -> c_int) {
    let _ = HOOK.set(hook);
    selinv::set_interrupt_hook(|| HOOK.get().is_some_and(|h| h() != 0));
}

fn guarded<T>(f: impl FnOnce() -> Result<T, Error>) -> Result<T, String> {
    match catch_unwind(AssertUnwindSafe(f)) {
        Ok(r) => r.map_err(|e| e.to_string()),
        Err(p) => {
            let m = p.downcast_ref::<String>().cloned().or_else(|| p.downcast_ref::<&str>().map(|s| s.to_string()));
            Err(format!("internal error: {}", m.unwrap_or_default()))
        }
    }
}

/// A `dsCMatrix` and the options, as passed from C. `perm` may be null (use AMD).
#[repr(C)]
pub struct Problem {
    n: c_int,
    p: *const c_int,
    i: *const c_int,
    x: *const f64,
    upper: c_int,
    perm: *const c_int,
    method: c_int,
    relax: c_int,
    threads: c_int,
}

/// Copies (rather than casts) keep negative indices from turning into huge ones.
fn indices(v: &[c_int]) -> Result<Vec<u32>, Error> {
    v.iter().map(|&k| u32::try_from(k)).collect::<Result<_, _>>().map_err(|_| Error::InvalidInput("malformed sparse matrix".into()))
}

/// # Safety
/// `p` must have n+1 readable entries, `i` and `x` p[n] entries, `perm` n entries.
unsafe fn parse(q: &Problem) -> Result<(SymCsc, Options), Error> {
    let n = usize::try_from(q.n).map_err(|_| Error::InvalidInput("negative dimension".into()))?;
    let p: Vec<usize> = indices(view(q.p, n + 1))?.into_iter().map(|v| v as usize).collect();
    let i = indices(view(q.i, p[n]))?;
    let a = SymCsc::from_csc(n, &p, &i, view(q.x, p[n]), if q.upper != 0 { Triangle::Upper } else { Triangle::Lower })?;
    if q.method == 3 {
        // The original SelInv throughout; only the ordering and the threads can be chosen.
        let base = Options::selinv2011();
        let ordering = if q.perm.is_null() { base.ordering.clone() } else { Ordering::Given(indices(view(q.perm, n))?) };
        return Ok((a, Options { ordering, threads: q.threads.max(1) as usize, ..base }));
    }
    let opts = Options {
        ordering: if q.perm.is_null() { Ordering::Amd } else { Ordering::Given(indices(view(q.perm, n))?) },
        kernel: if q.method == 4 { Kernel::LeftLooking } else { Kernel::Auto },
        relax: if q.relax != 0 { Relax::default() } else { Relax::none() },
        method: match q.method {
            1 => Method::Cholesky,
            2 => Method::Ldlt,
            _ => Method::Auto,
        },
        threads: q.threads.max(1) as usize,
    };
    Ok((a, opts))
}

/// Returns null and a message in `err` on failure.
///
/// # Safety
/// `q` must describe valid arrays (see `parse`); `err` must have `err_len` bytes.
#[no_mangle]
pub unsafe extern "C" fn selinvr_compute(q: *const Problem, err: *mut c_char, err_len: usize) -> *mut Handle {
    let r = guarded(|| {
        let (a, opts) = parse(&*q)?;
        let z = selected_inverse(&a, &opts)?;
        Ok(Box::new(Handle { a, z }))
    });
    match r {
        Ok(h) => Box::into_raw(h),
        Err(m) => {
            report(err, err_len, &m);
            std::ptr::null_mut()
        }
    }
}

/// Entries of inv(A) at the `len` 0-based positions (at_i, at_j), written to `out`;
/// `stats` as in `selinvr_diag`. Returns 0 on success, else 1 and a message in `err`.
///
/// # Safety
/// As for `selinvr_compute`; `at_i`, `at_j` and `out` must have `len` entries, `stats` 3.
#[no_mangle]
pub unsafe extern "C" fn selinvr_entries(
    q: *const Problem, len: usize, at_i: *const c_int, at_j: *const c_int, out: *mut f64, stats: *mut f64, err: *mut c_char, err_len: usize,
) -> c_int {
    let r = guarded(|| {
        let (a, opts) = parse(&*q)?;
        let at: Vec<(u32, u32)> = indices(view(at_i, len))?.into_iter().zip(indices(view(at_j, len))?).collect();
        let (v, z, _) = selected_entries(&a, &at, &opts, None)?;
        store(&v, out);
        store(&summary(&a, &z), stats);
        Ok(())
    });
    match r {
        Ok(()) => 0,
        Err(m) => {
            report(err, err_len, &m);
            1
        }
    }
}

/// {nnz(L), log|det A|, identity residual}
fn summary(a: &SymCsc, z: &SelectedInverse) -> [f64; 3] {
    [z.symbolic().nnz_l() as f64, z.log_abs_det(), z.identity_residual(a)]
}

/// # Safety
/// `h` must come from `selinvr_compute` and not have been freed; `h` may be null.
#[no_mangle]
pub unsafe extern "C" fn selinvr_free(h: *mut Handle) {
    if !h.is_null() {
        drop(Box::from_raw(h));
    }
}

/// Fills `diag` (length n) and `stats` = {nnz(L), log|det A|, identity residual}.
///
/// # Safety
/// `h` must be valid; `diag` and `stats` must be writable for n and 3 doubles.
#[no_mangle]
pub unsafe extern "C" fn selinvr_diag(h: *const Handle, diag: *mut f64, stats: *mut f64) -> c_int {
    let h = &*h;
    let r = guarded(|| {
        store(&h.z.diag(), diag);
        store(&summary(&h.a, &h.z), stats);
        Ok(())
    });
    r.is_err() as c_int
}

/// Number of entries `selinvr_fill` will write, or -1 if it exceeds R's 2^31-1 limit.
///
/// # Safety
/// `h` must be valid.
#[no_mangle]
pub unsafe extern "C" fn selinvr_nnz(h: *const Handle, full: c_int) -> f64 {
    let h = &*h;
    let k = if full != 0 { h.z.symbolic().nnz_stored() } else { h.a.nnz_lower() };
    if k > i32::MAX as usize { -1.0 } else { k as f64 }
}

/// Writes inv(A) in CSC form: `full` = all computed entries (upper triangle),
/// otherwise only those on the pattern of A (lower triangle).
///
/// # Safety
/// `h` must be valid; `p` needs n+1 slots, `i` and `x` as many as `selinvr_nnz` says.
#[no_mangle]
pub unsafe extern "C" fn selinvr_fill(h: *const Handle, full: c_int, p: *mut c_int, i: *mut c_int, x: *mut f64) -> c_int {
    let h = &*h;
    let r = guarded(|| {
        let put = |cp: &[usize], ri: &[u32], v: &[f64]| {
            for (k, &q) in cp.iter().enumerate() {
                *p.add(k) = q as c_int;
            }
            for (k, &r) in ri.iter().enumerate() {
                *i.add(k) = r as c_int;
            }
            store(v, x);
        };
        if full != 0 {
            let c = h.z.to_csc(true);
            put(&c.colptr, &c.rowidx, &c.values);
        } else {
            let v = h.z.at_pattern(&h.a).ok_or(Error::InvalidInput("pattern not covered".into()))?;
            put(h.a.colptr(), h.a.rowidx(), &v);
        }
        Ok(())
    });
    r.is_err() as c_int
}
