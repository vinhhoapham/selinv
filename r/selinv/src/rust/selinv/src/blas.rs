//! Thin wrappers over the few Accelerate BLAS/LAPACK routines we need.
//!
//! The `$NEWLAPACK` symbols are the modern (macOS 13.3+) interfaces. Their
//! suffixed names also mean we never collide with R's own BLAS/LAPACK when this
//! code is loaded into an R process.
//!
//! All matrices are column-major. The wrappers are `unsafe`: the caller must
//! guarantee that every pointer covers `ld * (cols-1) + rows` elements and that
//! outputs do not alias inputs.

#![allow(clippy::too_many_arguments)]

use crate::sched::stopped;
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

/// C <- alpha op(A) op(B) + beta C
pub unsafe fn gemm(ta: bool, tb: bool, m: usize, n: usize, k: usize, alpha: f64, a: *const f64, lda: usize, b: *const f64, ldb: usize, beta: f64, c: *mut f64, ldc: usize) {
    if m == 0 || n == 0 {
        return;
    }
    cblas_dgemm(COL, if ta { TR } else { NO }, if tb { TR } else { NO }, m as _, n as _, k as _, alpha, a, lda as _, b, ldb as _, beta, c, ldc as _)
}

/// Lower triangle of C <- alpha A A' + beta C, A is n x k
pub unsafe fn syrk_lower(n: usize, k: usize, alpha: f64, a: *const f64, lda: usize, beta: f64, c: *mut f64, ldc: usize) {
    cblas_dsyrk(COL, LOWER, NO, n as _, k as _, alpha, a, lda as _, beta, c, ldc as _)
}

/// B <- B inv(L) (`trans=false`) or B inv(L') (`trans=true`); B is m x n
///
/// Accelerate's `dtrsm` runs several times slower than its `dgemm`, so wide
/// systems are split recursively until most of the work is matrix multiplication.
pub unsafe fn trsm_right_lower(trans: bool, m: usize, n: usize, l: *const f64, ldl: usize, b: *mut f64, ldb: usize) {
    if m == 0 || n == 0 {
        return;
    }
    if n <= SMALL && m <= 4 * SMALL {
        return small_trsm(trans, m, n, l, ldl, b, ldb);
    }
    if n > 128 {
        if n > BIG && stopped() {
            return;
        }
        let h = n / 2;
        let (b2, l21, l22) = (b.add(h * ldb), l.add(h), l.add(h * (ldl + 1)));
        if trans {
            trsm_right_lower(true, m, h, l, ldl, b, ldb);
            gemm(false, true, m, n - h, h, -1.0, b, ldb, l21, ldl, 1.0, b2, ldb);
            trsm_right_lower(true, m, n - h, l22, ldl, b2, ldb);
        } else {
            trsm_right_lower(false, m, n - h, l22, ldl, b2, ldb);
            gemm(false, false, m, h, n - h, -1.0, b2, ldb, l21, ldl, 1.0, b, ldb);
            trsm_right_lower(false, m, h, l, ldl, b, ldb);
        }
        return;
    }
    cblas_dtrsm(COL, RIGHT, LOWER, if trans { TR } else { NO }, NONUNIT, m as _, n as _, 1.0, l, ldl as _, b, ldb as _)
}

/// Returns LAPACK `info` (0 = success, k>0 = leading minor k not positive).
/// Split recursively so that huge blocks can be interrupted.
pub unsafe fn potrf_lower(n: usize, a: *mut f64, lda: usize) -> i32 {
    if n > BIG {
        if stopped() {
            return 0;
        }
        let h = n / 2;
        let (a21, a22) = (a.add(h), a.add(h * (lda + 1)));
        let info = potrf_lower(h, a, lda);
        if info != 0 {
            return info;
        }
        trsm_right_lower(true, n - h, h, a, lda, a21, lda);
        syrk_lower(n - h, h, -1.0, a21, lda, 1.0, a22, lda);
        let info = potrf_lower(n - h, a22, lda);
        return if info > 0 { info + h as i32 } else { info };
    }
    let mut info = 0;
    dpotrf_(L, &(n as c_int), a, &(lda as c_int), &mut info);
    info
}

/// Full symmetric inv(L L') from L (lower), in place. `work` is scratch space.
///
/// Large blocks use the selected-inversion identity itself (eq. 5 of the paper)
/// on a 2x2 partition, which again turns the work into matrix multiplication.
pub unsafe fn inverse_from_cholesky(n: usize, a: *mut f64, lda: usize, work: &mut Vec<f64>) {
    if n <= SMALL {
        return small_inverse(n, a, lda);
    }
    if n <= 128 {
        let info = potri_lower(n, a, lda);
        debug_assert_eq!(info, 0);
        return mirror_lower(n, a, lda);
    }
    if n > BIG && stopped() {
        return;
    }
    let h = n / 2;
    let r = n - h;
    let (a21, a22) = (a.add(h), a.add(h * (lda + 1)));
    trsm_right_lower(false, r, h, a, lda, a21, lda); // L21 inv(L11)
    inverse_from_cholesky(r, a22, lda, work);
    inverse_from_cholesky(h, a, lda, work);
    if work.len() < r * h {
        work.resize(r * h, 0.0);
    }
    let y = work.as_mut_ptr();
    gemm(false, false, r, h, r, 1.0, a22, lda, a21, lda, 0.0, y, r);
    gemm(true, false, h, h, r, 1.0, y, r, a21, lda, 1.0, a, lda);
    symmetrize(h, a, lda);
    let a12 = a.add(h * lda);
    for j in 0..h {
        for i in 0..r {
            let v = -*y.add(i + j * r);
            *a21.add(i + j * lda) = v;
            *a12.add(j + i * lda) = v;
        }
    }
}

/// Blocks wider than this check for interruption while they are processed.
const BIG: usize = 1024;

/// Up to this many columns, plain loops beat the call overhead of BLAS.
const SMALL: usize = 8;

/// Same contract as `trsm_right_lower`.
unsafe fn small_trsm(trans: bool, m: usize, n: usize, l: *const f64, ldl: usize, b: *mut f64, ldb: usize) {
    let axpy = |f: f64, src: usize, dst: usize| {
        for i in 0..m {
            *b.add(i + dst * ldb) -= f * *b.add(i + src * ldb);
        }
    };
    let scale = |j: usize| {
        let r = 1.0 / *l.add(j * (ldl + 1));
        for i in 0..m {
            *b.add(i + j * ldb) *= r;
        }
    };
    if trans {
        for j in 0..n {
            for k in 0..j {
                axpy(*l.add(j + k * ldl), k, j);
            }
            scale(j);
        }
    } else {
        for j in (0..n).rev() {
            for k in j + 1..n {
                axpy(*l.add(k + j * ldl), k, j);
            }
            scale(j);
        }
    }
}

/// Same contract as `inverse_from_cholesky`; Algorithm 1 of the paper on L L'.
unsafe fn small_inverse(n: usize, a: *mut f64, lda: usize) {
    let mut v = [0.0f64; SMALL];
    for j in (0..n).rev() {
        let r = 1.0 / *a.add(j * (lda + 1));
        for (i, vi) in v.iter_mut().enumerate().take(n).skip(j + 1) {
            *vi = *a.add(i + j * lda) * r;
        }
        let mut d = r * r;
        for i in j + 1..n {
            let mut y = 0.0;
            for k in j + 1..n {
                y += *a.add(i + k * lda) * v[k]; // trailing block is already full
            }
            d += y * v[i];
            *a.add(j + i * lda) = -y;
        }
        for i in j + 1..n {
            *a.add(i + j * lda) = *a.add(j + i * lda);
        }
        *a.add(j * (lda + 1)) = d;
    }
}

/// Copy the strict lower triangle onto the upper one, cache-blocked.
pub unsafe fn mirror_lower(n: usize, a: *mut f64, ld: usize) {
    const NB: usize = 32;
    for jj in (0..n).step_by(NB) {
        for ii in (jj..n).step_by(NB) {
            for j in jj..(jj + NB).min(n) {
                for i in ii.max(j + 1)..(ii + NB).min(n) {
                    *a.add(j + i * ld) = *a.add(i + j * ld);
                }
            }
        }
    }
}

/// Replace a nearly symmetric matrix by its symmetric part.
pub unsafe fn symmetrize(n: usize, a: *mut f64, ld: usize) {
    const NB: usize = 32;
    for jj in (0..n).step_by(NB) {
        for ii in (jj..n).step_by(NB) {
            for j in jj..(jj + NB).min(n) {
                for i in ii.max(j + 1)..(ii + NB).min(n) {
                    let v = 0.5 * (*a.add(i + j * ld) + *a.add(j + i * ld));
                    *a.add(i + j * ld) = v;
                    *a.add(j + i * ld) = v;
                }
            }
        }
    }
}

/// Lower triangle of inv(L L') from L.
pub unsafe fn potri_lower(n: usize, a: *mut f64, lda: usize) -> i32 {
    let mut info = 0;
    dpotri_(L, &(n as c_int), a, &(lda as c_int), &mut info);
    info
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
