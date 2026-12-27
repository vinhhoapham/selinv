//! Dense column-major kernels used on supernodes.
//!
//! The algorithms here split large operations recursively until nearly all work is
//! matrix multiplication. What remains comes from one of two backends:
//!
//! * `accelerate`: Apple's BLAS/LAPACK, on macOS;
//! * `portable`: pure Rust, everywhere else, or on macOS with the `portable` feature.
//!
//! The functions are `unsafe`: the caller must guarantee that every pointer covers
//! `ld * (cols-1) + rows` elements and that outputs do not alias inputs.

#![allow(clippy::too_many_arguments)]

use rayon::iter::{IndexedParallelIterator, IntoParallelIterator, ParallelIterator};

#[cfg(all(target_os = "macos", not(feature = "portable")))]
#[path = "accelerate.rs"]
mod backend;
#[cfg(not(all(target_os = "macos", not(feature = "portable"))))]
#[path = "portable.rs"]
mod backend;

pub(crate) use backend::BlasThreading;
pub use backend::{sytrf_lower, sytri_lower};
pub(crate) use backend::SECONDS_PER_FLOP;

use crate::sched::{on_worker, stopped};
use backend::{LEAF, PAR_FLOPS, POTRF_LEAF};

/// Name of the dense backend compiled in.
pub const BACKEND: &str = if cfg!(all(target_os = "macos", not(feature = "portable"))) { "Accelerate" } else { "portable (pure Rust)" };

/// Pointers handed to parallel pieces. Every piece writes its own part of the output
/// and only reads the inputs, which nobody writes meanwhile.
#[derive(Clone, Copy)]
struct Mut(*mut f64);
#[derive(Clone, Copy)]
struct Ref(*const f64);
unsafe impl Send for Mut {}
unsafe impl Sync for Mut {}
unsafe impl Send for Ref {}
unsafe impl Sync for Ref {}
impl Mut {
    /// (A method, so that closures capture the wrapper and not the bare pointer.)
    unsafe fn at(self, offset: usize) -> *mut f64 {
        self.0.add(offset)
    }
}
impl Ref {
    unsafe fn at(self, offset: usize) -> *const f64 {
        self.0.add(offset)
    }
}

/// Whether an operation of this size should be split between threads.
fn split(flops: f64) -> bool {
    flops > PAR_FLOPS && on_worker()
}

/// C <- alpha op(A) op(B) + beta C
pub unsafe fn gemm(ta: bool, tb: bool, m: usize, n: usize, k: usize, alpha: f64, a: *const f64, lda: usize, b: *const f64, ldb: usize, beta: f64, c: *mut f64, ldc: usize) {
    if m == 0 || n == 0 {
        return;
    }
    if split(2.0 * m as f64 * n as f64 * k as f64) && m.max(n) >= 32 {
        // Halve the output along its longer side, on a multiple of the kernels' tile size.
        let (a, b, c) = (Ref(a), Ref(b), Mut(c));
        if n >= m {
            let h = (n / 2).next_multiple_of(8);
            let skip = if tb { h } else { h * ldb };
            rayon::join(
                || gemm(ta, tb, m, h, k, alpha, a.at(0), lda, b.at(0), ldb, beta, c.at(0), ldc),
                || gemm(ta, tb, m, n - h, k, alpha, a.at(0), lda, b.at(skip), ldb, beta, c.at(h * ldc), ldc),
            );
        } else {
            let h = (m / 2).next_multiple_of(8);
            let skip = if ta { h * lda } else { h };
            rayon::join(
                || gemm(ta, tb, h, n, k, alpha, a.at(0), lda, b.at(0), ldb, beta, c.at(0), ldc),
                || gemm(ta, tb, m - h, n, k, alpha, a.at(skip), lda, b.at(0), ldb, beta, c.at(h), ldc),
            );
        }
        return;
    }
    backend::gemm(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
}

/// Lower triangle of C <- alpha A A' + beta C, A is n x k. The upper one is untouched.
pub unsafe fn syrk_lower(n: usize, k: usize, alpha: f64, a: *const f64, lda: usize, beta: f64, c: *mut f64, ldc: usize) {
    if split(n as f64 * n as f64 * k as f64) && n >= 64 {
        let h = (n / 2).next_multiple_of(8);
        let (a, c) = (Ref(a), Mut(c));
        rayon::join(
            || gemm(false, true, n - h, h, k, alpha, a.at(h), lda, a.at(0), lda, beta, c.at(h), ldc),
            || {
                rayon::join(
                    || syrk_lower(h, k, alpha, a.at(0), lda, beta, c.at(0), ldc),
                    || syrk_lower(n - h, k, alpha, a.at(h), lda, beta, c.at(h * (ldc + 1)), ldc),
                )
            },
        );
        return;
    }
    backend::syrk_lower(n, k, alpha, a, lda, beta, c, ldc)
}

/// Lower trapezoid (i >= j) of C <- alpha A B + beta C, where A is m x k, B is k x n and
/// m >= n. For products known to be symmetric in their top n rows, such as L D L'.
pub unsafe fn gemm_lower(m: usize, n: usize, k: usize, alpha: f64, a: *const f64, lda: usize, b: *const f64, ldb: usize, beta: f64, c: *mut f64, ldc: usize) {
    if n <= 16 {
        let mut top = [0.0f64; 256];
        gemm(false, false, n, n, k, alpha, a, lda, b, ldb, 0.0, top.as_mut_ptr(), n);
        for j in 0..n {
            for i in j..n {
                let v = c.add(i + j * ldc);
                *v = top[i + j * n] + if beta == 0.0 { 0.0 } else { beta * *v };
            }
        }
        return gemm(false, false, m - n, n, k, alpha, a.add(n), lda, b, ldb, beta, c.add(n), ldc);
    }
    let h = (n / 2).next_multiple_of(8);
    gemm_lower(h, h, k, alpha, a, lda, b, ldb, beta, c, ldc);
    gemm(false, false, m - h, h, k, alpha, a.add(h), lda, b, ldb, beta, c.add(h), ldc);
    gemm_lower(m - h, n - h, k, alpha, a.add(h), lda, b.add(h * ldb), ldb, beta, c.add(h * (ldc + 1)), ldc);
}

/// B <- B inv(L) (`trans=false`) or B inv(L') (`trans=true`); B is m x n
pub unsafe fn trsm_right_lower(trans: bool, m: usize, n: usize, l: *const f64, ldl: usize, b: *mut f64, ldb: usize) {
    if m == 0 || n == 0 {
        return;
    }
    if n <= SMALL && m <= 4 * SMALL {
        return small_trsm(trans, m, n, l, ldl, b, ldb);
    }
    if split(m as f64 * n as f64 * n as f64) && m >= 64 {
        // Rows of B are independent of each other.
        let h = (m / 2).next_multiple_of(8);
        let (l, b) = (Ref(l), Mut(b));
        rayon::join(
            || trsm_right_lower(trans, h, n, l.at(0), ldl, b.at(0), ldb),
            || trsm_right_lower(trans, m - h, n, l.at(0), ldl, b.at(h), ldb),
        );
        return;
    }
    if n > LEAF {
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
    backend::trsm_leaf(trans, m, n, l, ldl, b, ldb)
}

/// Cholesky factor of the lower triangle, in place. Returns 0, or k > 0 if the
/// leading minor of order k is not positive.
pub unsafe fn potrf_lower(n: usize, a: *mut f64, lda: usize) -> i32 {
    if n > POTRF_LEAF {
        if n > BIG && stopped() {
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
    backend::potrf_leaf(n, a, lda)
}

/// Full symmetric inv(L L') from L (lower), in place. `work` is scratch space.
///
/// Large blocks use the selected-inversion identity itself (eq. 5 of the paper)
/// on a 2x2 partition, which again turns the work into matrix multiplication.
pub unsafe fn inverse_from_cholesky(n: usize, a: *mut f64, lda: usize, work: &mut Vec<f64>) {
    if n <= SMALL {
        return small_inverse(n, a, lda);
    }
    if n <= LEAF {
        return backend::inverse_leaf(n, a, lda);
    }
    if n > BIG && stopped() {
        return;
    }
    let h = n / 2;
    let r = n - h;
    trsm_right_lower(false, r, h, a, lda, a.add(h), lda); // L21 inv(L11)
    if split((n as f64).powi(3) / 4.0) {
        let a = Mut(a); // the two diagonal blocks are disjoint
        rayon::join(|| inverse_from_cholesky(r, a.at(h * (lda + 1)), lda, &mut Vec::new()), || inverse_from_cholesky(h, a.at(0), lda, work));
    } else {
        inverse_from_cholesky(r, a.add(h * (lda + 1)), lda, work);
        inverse_from_cholesky(h, a, lda, work);
    }
    complete_inverse(h, r, a, lda, work);
}

/// Full symmetric inverse from `sytrf_lower`'s output, in place. Returns 0, or k > 0 if
/// pivot k is singular.
///
/// LAPACK's unblocked `dsytri` is slow for large blocks. This uses the 2x2 partition of
/// `inverse_from_cholesky`, for which L is needed in its fully permuted form.
pub unsafe fn inverse_from_ldlt(n: usize, a: *mut f64, lda: usize, ipiv: &[i32], work: &mut Vec<f64>) -> i32 {
    if n <= LDLT_LEAF {
        let info = sytri_lower(n, a, lda, ipiv, work);
        mirror_lower(n, a, lda);
        return info;
    }
    // LAPACK leaves later row interchanges unapplied in earlier columns of L. Apply them,
    // after which every pivot is "in place"; they are undone on the inverse at the end.
    let mut in_place = ipiv.to_vec();
    let mut swaps = Vec::new();
    // Unit lower triangular L with explicit diagonal (and zeros inside 2x2 pivots).
    let mut l = vec![0.0; n * n];
    let mut k = 0;
    while k < n {
        let step = if ipiv[k] > 0 { 1 } else { 2 };
        let (kk, p) = (k + step - 1, ipiv[k].unsigned_abs() as usize - 1);
        if p != kk {
            for j in 0..k {
                std::ptr::swap(a.add(kk + j * lda), a.add(p + j * lda));
            }
            swaps.push((kk, p));
        }
        in_place[k] = if step == 1 { k as i32 + 1 } else { -(k as i32 + 2) };
        in_place[kk] = in_place[k];
        k += step;
    }
    let mut k = 0;
    while k < n {
        let step = if ipiv[k] > 0 { 1 } else { 2 };
        for c in k..k + step {
            l[c * (n + 1)] = 1.0;
            std::ptr::copy_nonoverlapping(a.add(k + step + c * lda), l.as_mut_ptr().add(k + step + c * n), n - k - step);
        }
        k += step;
    }
    let info = invert_ldlt_part(0, n, a, lda, l.as_ptr(), n, &in_place, work);
    for &(p, q) in swaps.iter().rev() {
        for i in 0..n {
            std::ptr::swap(a.add(i + p * lda), a.add(i + q * lda));
        }
        for i in 0..n {
            std::ptr::swap(a.add(p + i * lda), a.add(q + i * lda));
        }
    }
    info
}

/// Diagonal block `a` of order n, starting at row `lo` of the whole matrix (order nl),
/// whose L is given separately and whose pivots need no interchanges.
unsafe fn invert_ldlt_part(lo: usize, n: usize, a: *mut f64, lda: usize, l: *const f64, nl: usize, ipiv: &[i32], work: &mut Vec<f64>) -> i32 {
    if n <= LDLT_LEAF {
        let shift = lo as i32;
        let local: Vec<i32> = ipiv[lo..lo + n].iter().map(|&p| if p > 0 { p - shift } else { p + shift }).collect();
        let info = sytri_lower(n, a, lda, &local, work);
        mirror_lower(n, a, lda);
        return if info > 0 { info + shift } else { 0 };
    }
    if n > BIG && stopped() {
        return 0;
    }
    let mut h = 0;
    while h < n / 2 {
        h += if ipiv[lo + h] > 0 { 1 } else { 2 }; // never split a 2x2 pivot
    }
    let r = n - h;
    let (a21, a22) = (a.add(h), a.add(h * (lda + 1)));
    trsm_right_lower(false, r, h, l.add(lo * (nl + 1)), nl, a21, lda);
    let info = invert_ldlt_part(lo + h, r, a22, lda, l, nl, ipiv, work);
    let info = if info != 0 { info } else { invert_ldlt_part(lo, h, a, lda, l, nl, ipiv, work) };
    if info != 0 {
        return info;
    }
    complete_inverse(h, r, a, lda, work);
    0
}

/// Last step for a 2x2 partition: given inv(D11) and inv(S) on the diagonal and the block
/// L21 below, all full, form the inverse (eq. 5 of the paper).
unsafe fn complete_inverse(h: usize, r: usize, a: *mut f64, lda: usize, work: &mut Vec<f64>) {
    let (a21, a22, a12) = (a.add(h), a.add(h * (lda + 1)), a.add(h * lda));
    if work.len() < r * h {
        work.resize(r * h, 0.0);
    }
    let y = work.as_mut_ptr();
    gemm(false, false, r, h, r, 1.0, a22, lda, a21, lda, 0.0, y, r);
    gemm(true, false, h, h, r, 1.0, y, r, a21, lda, 1.0, a, lda);
    symmetrize(h, a, lda);
    for j in 0..h {
        for i in 0..r {
            let v = -*y.add(i + j * r);
            *a21.add(i + j * lda) = v;
            *a12.add(j + i * lda) = v;
        }
    }
}

/// Largest indefinite block inverted without splitting.
const LDLT_LEAF: usize = 48;

/// Run `strip(start)` for start = 0, nb, 2 nb, ... < n, in parallel if n is large.
fn for_strips(n: usize, nb: usize, strip: &(dyn Fn(usize) + Sync)) {
    if n >= 768 && on_worker() {
        (0..n.div_ceil(nb)).into_par_iter().with_min_len(2).for_each(|k| strip(k * nb));
    } else {
        (0..n).step_by(nb).for_each(strip);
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
    let a = Mut(a);
    // Columns jj.. of the lower triangle and rows jj.. of the upper one: disjoint for
    // different jj.
    let strip = |jj: usize| {
        let a = a.at(0);
        for ii in (jj..n).step_by(NB) {
            for j in jj..(jj + NB).min(n) {
                for i in ii.max(j + 1)..(ii + NB).min(n) {
                    *a.add(j + i * ld) = *a.add(i + j * ld);
                }
            }
        }
    };
    for_strips(n, NB, &strip);
}

/// Replace a nearly symmetric matrix by its symmetric part.
pub unsafe fn symmetrize(n: usize, a: *mut f64, ld: usize) {
    const NB: usize = 32;
    let a = Mut(a);
    // Columns jj.. of the lower triangle and rows jj.. of the upper one: disjoint for
    // different jj.
    let strip = |jj: usize| {
        let a = a.at(0);
        for ii in (jj..n).step_by(NB) {
            for j in jj..(jj + NB).min(n) {
                for i in ii.max(j + 1)..(ii + NB).min(n) {
                    let v = 0.5 * (*a.add(i + j * ld) + *a.add(j + i * ld));
                    *a.add(i + j * ld) = v;
                    *a.add(j + i * ld) = v;
                }
            }
        }
    };
    for_strips(n, NB, &strip);
}
