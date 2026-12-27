//! Dense kernels in pure Rust, for any platform. Matrix multiplication comes from the
//! `matrixmultiply` crate, which picks SIMD code (AVX-512, AVX2/FMA, NEON) at run time.
//! `sytrf_lower` and `sytri_lower` follow LAPACK's DSYTF2 and DSYTRI, see NOTICE.

/// Triangular systems and block inverses are split down to this width; the rest is
/// plain loops.
pub const LEAF: usize = super::SMALL;
pub const POTRF_LEAF: usize = 16;
/// Operations above this many flops (about 0.1 ms) are split between threads.
pub const PAR_FLOPS: f64 = 4e6;
/// Rough time per operation on large blocks (for choosing an ordering).
pub const SECONDS_PER_FLOP: f64 = 2.5e-11;

/// Nothing to control: these kernels never start threads.
pub struct BlasThreading;
impl BlasThreading {
    pub fn set(_single: bool) -> Self {
        BlasThreading
    }
}

pub unsafe fn gemm(ta: bool, tb: bool, m: usize, n: usize, k: usize, alpha: f64, a: *const f64, lda: usize, b: *const f64, ldb: usize, beta: f64, c: *mut f64, ldc: usize) {
    // Row and column strides of op(A) and op(B).
    let (ra, ca) = if ta { (lda, 1) } else { (1, lda) };
    let (rb, cb) = if tb { (ldb, 1) } else { (1, ldb) };
    if m * n * k <= if ta { 128 } else { 256 } {
        // Too small for packing to pay off.
        for j in 0..n {
            let col = c.add(j * ldc);
            for i in 0..m {
                // As in BLAS, beta = 0 must ignore (possibly NaN) old contents.
                *col.add(i) = if beta == 0.0 { 0.0 } else { beta * *col.add(i) };
            }
            for p in 0..k {
                let f = alpha * *b.add(p * rb + j * cb);
                for i in 0..m {
                    *col.add(i) += f * *a.add(i * ra + p * ca);
                }
            }
        }
        return;
    }
    matrixmultiply::dgemm(m, k, n, alpha, a, ra as isize, ca as isize, b, rb as isize, cb as isize, beta, c, 1, ldc as isize)
}

/// Lower triangle of C <- alpha A A' + beta C, A is n x k. The upper one is untouched.
pub unsafe fn syrk_lower(n: usize, k: usize, alpha: f64, a: *const f64, lda: usize, beta: f64, c: *mut f64, ldc: usize) {
    if n <= 12 && n * n * k > 512 {
        let mut full = [0.0f64; 144];
        super::gemm(false, true, n, n, k, alpha, a, lda, a, lda, 0.0, full.as_mut_ptr(), n);
        for j in 0..n {
            for i in j..n {
                let v = c.add(i + j * ldc);
                *v = full[i + j * n] + if beta == 0.0 { 0.0 } else { beta * *v };
            }
        }
        return;
    }
    if n <= 12 {
        for j in 0..n {
            let col = c.add(j * ldc);
            for i in j..n {
                *col.add(i) = if beta == 0.0 { 0.0 } else { beta * *col.add(i) };
            }
            for p in 0..k {
                let ap = a.add(p * lda);
                let f = alpha * *ap.add(j);
                for i in j..n {
                    *col.add(i) += f * *ap.add(i);
                }
            }
        }
        return;
    }
    let h = n / 2;
    syrk_lower(h, k, alpha, a, lda, beta, c, ldc);
    gemm(false, true, n - h, h, k, alpha, a.add(h), lda, a, lda, beta, c.add(h), ldc);
    syrk_lower(n - h, k, alpha, a.add(h), lda, beta, c.add(h * (ldc + 1)), ldc);
}

pub unsafe fn trsm_leaf(trans: bool, m: usize, n: usize, l: *const f64, ldl: usize, b: *mut f64, ldb: usize) {
    super::small_trsm(trans, m, n, l, ldl, b, ldb)
}

pub unsafe fn potrf_leaf(n: usize, a: *mut f64, lda: usize) -> i32 {
    for j in 0..n {
        let col = a.add(j * lda);
        for p in 0..j {
            let cp = a.add(p * lda);
            let f = *cp.add(j);
            for i in j..n {
                *col.add(i) -= f * *cp.add(i);
            }
        }
        let d = *col.add(j);
        if d.is_nan() || d <= 0.0 {
            return j as i32 + 1;
        }
        let r = d.sqrt();
        *col.add(j) = r;
        for i in j + 1..n {
            *col.add(i) /= r;
        }
    }
    0
}

pub unsafe fn inverse_leaf(n: usize, a: *mut f64, lda: usize) {
    super::small_inverse(n, a, lda)
}

/// Swap rows and columns p < q of a symmetric matrix stored in its lower triangle,
/// leaving columns before p alone.
unsafe fn swap_symmetric(n: usize, a: *mut f64, lda: usize, p: usize, q: usize) {
    let at = |i: usize, j: usize| a.add(i + j * lda);
    for i in q + 1..n {
        std::ptr::swap(at(i, p), at(i, q));
    }
    for i in p + 1..q {
        std::ptr::swap(at(i, p), at(q, i));
    }
    std::ptr::swap(at(p, p), at(q, q));
}

/// Bunch-Kaufman factorization P A P' = L D L' of the lower triangle, in place.
/// Results and `ipiv` follow LAPACK's `dsytf2`: `ipiv[k] = p+1` for a 1x1 pivot
/// swapped with row p, `-(p+1)` twice for a 2x2 pivot. Returns k+1 if D_kk = 0.
pub unsafe fn sytrf_lower(n: usize, a: *mut f64, lda: usize, ipiv: &mut Vec<i32>, _work: &mut Vec<f64>) -> i32 {
    ipiv.clear();
    ipiv.resize(n, 0);
    let at = |i: usize, j: usize| a.add(i + j * lda);
    let alpha = (1.0 + 17f64.sqrt()) / 8.0;
    // Index and size of the largest entry; NaN counts as largest so that it is noticed.
    let largest = |entries: &mut dyn Iterator<Item = (usize, f64)>| {
        entries.fold((0, 0.0f64), |m, (i, v)| if v.abs() > m.1 || v.is_nan() { (i, v.abs()) } else { m })
    };
    let (mut info, mut k) = (0, 0);
    while k < n {
        if n > super::BIG && k % 32 < 2 && crate::sched::stopped() {
            return k as i32 + 1; // must not look like success: the other pivots are unset
        }
        let akk = (*at(k, k)).abs();
        let (imax, colmax) = largest(&mut (k + 1..n).map(|i| (i, *at(i, k))));
        let (mut p, mut step) = (k, 1);
        if akk.max(colmax) == 0.0 || akk.is_nan() || colmax.is_nan() {
            if info == 0 {
                info = k as i32 + 1;
            }
            ipiv[k] = k as i32 + 1;
            k += 1;
            continue;
        }
        if akk < alpha * colmax {
            let row = largest(&mut (k..imax).map(|j| (j, *at(imax, j)))).1;
            let rowmax = row.max(largest(&mut (imax + 1..n).map(|i| (i, *at(i, imax)))).1);
            if akk < alpha * colmax * (colmax / rowmax) {
                p = imax;
                if (*at(imax, imax)).abs() < alpha * rowmax {
                    step = 2;
                }
            }
        }
        let kk = k + step - 1;
        if p != kk {
            swap_symmetric(n, a, lda, kk, p);
            if step == 2 {
                std::ptr::swap(at(kk, k), at(p, k));
            }
        }
        if step == 1 {
            let d = 1.0 / *at(k, k);
            for j in k + 1..n {
                let f = d * *at(j, k);
                for i in j..n {
                    *at(i, j) -= f * *at(i, k);
                }
            }
            for i in k + 1..n {
                *at(i, k) *= d;
            }
            ipiv[k] = p as i32 + 1;
        } else {
            let b = *at(k + 1, k);
            let (d11, d22) = (*at(k + 1, k + 1) / b, *at(k, k) / b);
            let t = 1.0 / (d11 * d22 - 1.0) / b;
            for j in k + 2..n {
                let u = t * (d11 * *at(j, k) - *at(j, k + 1));
                let v = t * (d22 * *at(j, k + 1) - *at(j, k));
                for i in j..n {
                    *at(i, j) -= *at(i, k) * u + *at(i, k + 1) * v;
                }
                *at(j, k) = u;
                *at(j, k + 1) = v;
            }
            ipiv[k] = -(p as i32 + 1);
            ipiv[k + 1] = ipiv[k];
        }
        k += step;
    }
    info
}

/// Lower triangle of the inverse from `sytrf_lower`'s output, as LAPACK's `dsytri`.
pub unsafe fn sytri_lower(n: usize, a: *mut f64, lda: usize, ipiv: &[i32], work: &mut Vec<f64>) -> i32 {
    let at = |i: usize, j: usize| a.add(i + j * lda);
    if let Some(k) = (0..n).find(|&k| ipiv[k] > 0 && *at(k, k) == 0.0) {
        return k as i32 + 1;
    }
    if work.len() < n {
        work.resize(n, 0.0);
    }
    let w = work.as_mut_ptr();
    // Column c (below row k) <- -S * column c, with S the finished trailing inverse;
    // returns the product of the old and the new column.
    let apply = |k: usize, c: usize| -> f64 {
        for i in k + 1..n {
            *w.add(i) = *at(i, c);
            *at(i, c) = 0.0;
        }
        for j in k + 1..n {
            let x = *w.add(j);
            let mut dot = *at(j, j) * x;
            for i in j + 1..n {
                *at(i, c) -= *at(i, j) * x;
                dot += *at(i, j) * *w.add(i);
            }
            *at(j, c) -= dot;
        }
        (k + 1..n).map(|i| *w.add(i) * *at(i, c)).sum()
    };
    let mut end = n;
    while end > 0 {
        let k = end - 1;
        let step = if ipiv[k] > 0 {
            *at(k, k) = 1.0 / *at(k, k);
            *at(k, k) -= apply(k, k);
            1
        } else {
            let t = (*at(k, k - 1)).abs();
            let (p, q, r) = (*at(k - 1, k - 1) / t, *at(k, k) / t, *at(k, k - 1) / t);
            let d = t * (p * q - 1.0);
            *at(k - 1, k - 1) = q / d;
            *at(k, k) = p / d;
            *at(k, k - 1) = -r / d;
            *at(k, k) -= apply(k, k);
            *at(k, k - 1) -= (k + 1..n).map(|i| *at(i, k) * *at(i, k - 1)).sum::<f64>();
            *at(k - 1, k - 1) -= apply(k, k - 1);
            2
        };
        let p = ipiv[k].unsigned_abs() as usize - 1;
        if p != k {
            swap_symmetric(n, a, lda, k, p);
            if step == 2 {
                std::ptr::swap(at(k, k - 1), at(p, k - 1));
            }
        }
        end -= step;
    }
    0
}
