//! Dense kernels from Apple's Accelerate framework.
//!
//! The `$NEWLAPACK` symbols are the modern (macOS 13.3+) interfaces. Their
//! suffixed names also mean we never collide with R's own BLAS/LAPACK when this
//! code is loaded into an R process.

use std::os::raw::{c_char, c_int};

const COL: c_int = 102;
const NO: c_int = 111;
const TR: c_int = 112;
const LOWER: c_int = 122;
const NONUNIT: c_int = 131;
const RIGHT: c_int = 142;

#[link(name = "Accelerate", kind = "framework")]
extern "C" {
    #[link_name = "cblas_dgemm$NEWLAPACK"]
    fn cblas_dgemm(o: c_int, ta: c_int, tb: c_int, m: c_int, n: c_int, k: c_int, alpha: f64, a: *const f64, lda: c_int, b: *const f64, ldb: c_int, beta: f64, c: *mut f64, ldc: c_int);
    #[link_name = "cblas_dsyrk$NEWLAPACK"]
    fn cblas_dsyrk(o: c_int, uplo: c_int, t: c_int, n: c_int, k: c_int, alpha: f64, a: *const f64, lda: c_int, beta: f64, c: *mut f64, ldc: c_int);
    #[link_name = "cblas_dtrsm$NEWLAPACK"]
    fn cblas_dtrsm(o: c_int, side: c_int, uplo: c_int, t: c_int, diag: c_int, m: c_int, n: c_int, alpha: f64, a: *const f64, lda: c_int, b: *mut f64, ldb: c_int);
    #[link_name = "dpotrf$NEWLAPACK"]
    fn dpotrf_(uplo: *const c_char, n: *const c_int, a: *mut f64, lda: *const c_int, info: *mut c_int);
    #[link_name = "dpotri$NEWLAPACK"]
    fn dpotri_(uplo: *const c_char, n: *const c_int, a: *mut f64, lda: *const c_int, info: *mut c_int);
    #[link_name = "dsytrf$NEWLAPACK"]
    fn dsytrf_(uplo: *const c_char, n: *const c_int, a: *mut f64, lda: *const c_int, ipiv: *mut c_int, work: *mut f64, lwork: *const c_int, info: *mut c_int);
    #[link_name = "dsytri$NEWLAPACK"]
    fn dsytri_(uplo: *const c_char, n: *const c_int, a: *mut f64, lda: *const c_int, ipiv: *const c_int, work: *mut f64, info: *mut c_int);
}

extern "C" {
    fn dlsym(handle: *mut std::ffi::c_void, name: *const c_char) -> *mut std::ffi::c_void;
}

/// Scoped control of Accelerate's internal threading for the *current thread*
/// (`BLASSetThreading`, macOS 15+; silently a no-op on older systems).
pub(crate) struct BlasThreading {
    previous: Option<c_int>,
    /// The setting is thread-local, so the guard must stay on its thread.
    _not_send: std::marker::PhantomData<*const ()>,
}

type SetFn = unsafe extern "C" fn(c_int) -> c_int;
type GetFn = unsafe extern "C" fn() -> c_int;

fn threading_api() -> Option<(SetFn, GetFn)> {
    static API: std::sync::OnceLock<Option<(SetFn, GetFn)>> = std::sync::OnceLock::new();
    *API.get_or_init(|| unsafe {
        let default = -2isize as *mut std::ffi::c_void; // RTLD_DEFAULT on macOS
        let s = dlsym(default, c"BLASSetThreading".as_ptr());
        let g = dlsym(default, c"BLASGetThreading".as_ptr());
        if s.is_null() || g.is_null() {
            return None;
        }
        Some((std::mem::transmute::<*mut std::ffi::c_void, SetFn>(s), std::mem::transmute::<*mut std::ffi::c_void, GetFn>(g)))
    })
}

impl BlasThreading {
    pub fn set(single: bool) -> Self {
        // BLAS_THREADING_MULTI_THREADED = 0, BLAS_THREADING_SINGLE_THREADED = 1
        let previous = threading_api().map(|(set, get)| unsafe {
            let p = get();
            set(single as c_int);
            p
        });
        BlasThreading { previous, _not_send: std::marker::PhantomData }
    }
}

impl Drop for BlasThreading {
    fn drop(&mut self) {
        if let (Some(p), Some((set, _))) = (self.previous, threading_api()) {
            unsafe { set(p) };
        }
    }
}

const L: *const c_char = b"L\0".as_ptr() as *const c_char;

/// Widest triangular system / block inverse worth handing to LAPACK in one piece:
/// its `dtrsm` and `dpotri` run several times slower than its `dgemm`.
pub const LEAF: usize = 128;
/// Largest Cholesky factorization done in one call.
pub const POTRF_LEAF: usize = 1024;
/// Operations above this many flops are split between threads. The matrix units are
/// fast and shared by the cores, so only large pieces are worth it.
pub const PAR_FLOPS: f64 = 1e8;
/// Rough time per operation on large blocks (for choosing an ordering).
pub const SECONDS_PER_FLOP: f64 = 0.7e-11;

pub unsafe fn gemm(ta: bool, tb: bool, m: usize, n: usize, k: usize, alpha: f64, a: *const f64, lda: usize, b: *const f64, ldb: usize, beta: f64, c: *mut f64, ldc: usize) {
    cblas_dgemm(COL, if ta { TR } else { NO }, if tb { TR } else { NO }, m as _, n as _, k as _, alpha, a, lda as _, b, ldb as _, beta, c, ldc as _)
}

pub unsafe fn syrk_lower(n: usize, k: usize, alpha: f64, a: *const f64, lda: usize, beta: f64, c: *mut f64, ldc: usize) {
    cblas_dsyrk(COL, LOWER, NO, n as _, k as _, alpha, a, lda as _, beta, c, ldc as _)
}

pub unsafe fn trsm_leaf(trans: bool, m: usize, n: usize, l: *const f64, ldl: usize, b: *mut f64, ldb: usize) {
    cblas_dtrsm(COL, RIGHT, LOWER, if trans { TR } else { NO }, NONUNIT, m as _, n as _, 1.0, l, ldl as _, b, ldb as _)
}

pub unsafe fn potrf_leaf(n: usize, a: *mut f64, lda: usize) -> i32 {
    let mut info = 0;
    dpotrf_(L, &(n as c_int), a, &(lda as c_int), &mut info);
    info
}

/// Full symmetric inv(L L') from L.
pub unsafe fn inverse_leaf(n: usize, a: *mut f64, lda: usize) {
    let mut info = 0;
    dpotri_(L, &(n as c_int), a, &(lda as c_int), &mut info);
    debug_assert_eq!(info, 0);
    super::mirror_lower(n, a, lda);
}

pub unsafe fn sytrf_lower(n: usize, a: *mut f64, lda: usize, ipiv: &mut Vec<i32>, work: &mut Vec<f64>) -> i32 {
    ipiv.clear();
    ipiv.resize(n, 0);
    if work.len() < 64 * n {
        work.resize(64 * n, 0.0);
    }
    let mut info = 0;
    dsytrf_(L, &(n as c_int), a, &(lda as c_int), ipiv.as_mut_ptr(), work.as_mut_ptr(), &(work.len() as c_int), &mut info);
    info
}

pub unsafe fn sytri_lower(n: usize, a: *mut f64, lda: usize, ipiv: &[i32], work: &mut Vec<f64>) -> i32 {
    if work.len() < n {
        work.resize(n, 0.0);
    }
    let mut info = 0;
    dsytri_(L, &(n as c_int), a, &(lda as c_int), ipiv.as_ptr(), work.as_mut_ptr(), &mut info);
    info
}
