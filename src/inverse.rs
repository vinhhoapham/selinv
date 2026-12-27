//! Selected inversion (Algorithms 3 and 4 of the paper).
//!
//! Supernodes are visited from last to first. With S the below-diagonal rows of
//! supernode J and Z = inv(P A P'):
//!
//! ```text
//! Y       = Z[S,S] L[S,J]
//! Z[J,J]  = inv(D[J,J]) + Y' L[S,J]
//! Z[S,J]  = -Y
//! ```
//!
//! Z[S,S] only involves ancestors of J and is always available, because each row
//! of S beyond an ancestor supernode K is also a row of K. Z overwrites L.

use crate::blas;
use crate::matrix::{Csc, SymCsc};
use crate::numeric::{grab, Factor, FactorKind};
use crate::sched::{on_worker, traverse, Direction, Shared};
use rayon::iter::{IndexedParallelIterator, IntoParallelIterator, IntoParallelRefIterator, ParallelIterator};
use crate::symbolic::{Block, Symbolic};
use crate::Error;
use std::sync::Arc;

/// How `Y = Z[S,S] L[S,J]` is evaluated.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kernel {
    /// `Scalar` for small supernodes, `Gather` otherwise.
    Auto,
    /// Algorithm 4 of the paper: one BLAS-3 call per contiguous sub-block of
    /// Z[S,S], in place in the ancestors' storage. Sub-blocks are contiguous in the
    /// ancestor's storage, so they can be longer than the paper's, which are also
    /// contiguous in global index.
    BlockInPlace,
    /// Copy Z[S,S] into a contiguous buffer, then a single matrix product.
    Gather,
    /// Column-oriented loops, no BLAS calls for Y.
    Scalar,
    /// A different algorithm: finished supernodes push updates to their descendants, as
    /// parallel tasks (see `leftlooking.rs`). Twice the memory.
    LeftLooking,
}

#[derive(Debug, Clone)]
pub struct SelectedInverse {
    sym: Arc<Symbolic>,
    val: Vec<f64>,
    log_abs_det: f64,
}

#[derive(Default)]
struct Scratch {
    rel: Vec<u32>,
    runs: Vec<(u32, u32, u32)>,
    z: Vec<f64>,
    y: Vec<f64>,
    col: Vec<f64>,
}

impl Factor {
    /// Overwrites the factor with the selected inverse. Fails only if interrupted.
    pub fn selected_inverse(self, kernel: Kernel, threads: usize) -> Result<SelectedInverse, Error> {
        if kernel == Kernel::LeftLooking {
            return self.selected_inverse_left_looking(threads);
        }
        let log_abs_det = self.log_abs_det();
        let Factor { sym, kind, mut val, .. } = self;
        let vs = Shared::new(&mut val);
        let work = |s: usize| {
            let (w, m) = (sym.width(s) as f64, sym.height(s) as f64);
            2.0 * m * m * (w + 2.0) + 3.0 * m * w * w + w * w * w + 200.0
        };
        traverse(&sym, Direction::Down, threads, work, Scratch::default, |sc, s| {
            // Safety: s's storage is written only here; ancestors are finished (see `Shared`).
            unsafe { invert_supernode(&sym, kind, kernel, vs, s, sc) };
            Ok(())
        })?;
        Ok(SelectedInverse { sym, val, log_abs_det })
    }
}

/// L L' -> block LDL': L[S,J] <- L[S,J] inv(L_JJ), and inv(D_JJ) = inv(L_JJ L_JJ') on the
/// diagonal. Nothing to do for an LDL' factor, which already has this form.
pub(crate) unsafe fn to_block_ldl(sym: &Symbolic, kind: FactorKind, vs: Shared, s: usize, buf: &mut Vec<f64>) {
    if kind != FactorKind::Cholesky {
        return;
    }
    let (w, m) = (sym.width(s), sym.height(s));
    let ld = w + m;
    let x = vs.at(sym.val_ptr[s]);
    let l = x.add(w);
    if w == 1 {
        let r = 1.0 / *x;
        for i in 0..m {
            *l.add(i) *= r;
        }
        *x = r * r;
    } else {
        blas::trsm_right_lower(false, m, w, x, ld, l, ld);
        blas::inverse_from_cholesky(w, x, ld, buf);
    }
}

unsafe fn invert_supernode(sym: &Symbolic, kind: FactorKind, kernel: Kernel, vs: Shared, s: usize, sc: &mut Scratch) {
    let (w, m) = (sym.width(s), sym.height(s));
    let ld = w + m;
    let x = vs.at(sym.val_ptr[s]);
    let l = x.add(w); // L[S,J]

    to_block_ldl(sym, kind, vs, s, &mut sc.y);
    if m == 0 {
        return;
    }

    let kernel = match kernel {
        Kernel::Auto if w <= 2 || m * w <= 48 => Kernel::Scalar,
        Kernel::BlockInPlace if w == 1 => Kernel::Scalar, // as in the authors' code
        Kernel::Auto => Kernel::Gather,
        k => k,
    };
    grab(&mut sc.y, m * w);
    match kernel {
        Kernel::Scalar => scalar(sym, vs, s, l, ld, w, m, sc),
        Kernel::BlockInPlace => block_in_place(sym, vs, s, l, ld, w, m, sc),
        Kernel::Gather | Kernel::Auto | Kernel::LeftLooking => gather(sym, vs, s, l, ld, w, m, sc),
    }
    let y = sc.y.as_mut_ptr();

    if w == 1 {
        let mut d = 0.0;
        for i in 0..m {
            d += *y.add(i) * *l.add(i);
            *l.add(i) = -*y.add(i);
        }
        *x += d;
        return;
    }
    if m * w * w <= 256 {
        for j in 0..w {
            for i in j..w {
                let mut d = 0.0;
                for k in 0..m {
                    d += *y.add(k + i * m) * *l.add(k + j * ld);
                }
                *x.add(i + j * ld) += d;
                *x.add(j + i * ld) = *x.add(i + j * ld);
            }
        }
    } else {
        blas::gemm(true, false, w, w, m, 1.0, y, m, l, ld, 1.0, x, ld);
        // Y'L is symmetric in exact arithmetic; average away the rounding asymmetry.
        blas::symmetrize(w, x, ld);
    }
    for j in 0..w {
        for i in 0..m {
            *l.add(i + j * ld) = -*y.add(i + j * m);
        }
    }
}

/// Positions, inside ancestor K's storage, of rows `rows[b.start..]` (all of which
/// are rows of K). Plays the role of the paper's `indmap`, but gallops through
/// K's rows so that small supernodes do not pay for scanning a large ancestor.
pub(crate) fn relative_rows(sym: &Symbolic, rows: &[u32], b: &Block, rel: &mut Vec<u32>) {
    let k = b.snode as usize;
    let first = sym.super_ptr[k];
    let wk = sym.width(k);
    let kr = sym.rows_of(k);
    rel.clear();
    rel.extend(rows[b.start as usize..b.end as usize].iter().map(|r| r - first));
    let mut pos = 0;
    for &r in &rows[b.end as usize..] {
        if kr[pos] != r {
            let mut step = 1;
            while pos + step < kr.len() && kr[pos + step] < r {
                step *= 2;
            }
            let hi = (pos + step + 1).min(kr.len());
            pos += step / 2;
            pos += kr[pos..hi].partition_point(|&v| v < r);
            debug_assert_eq!(kr[pos], r);
        }
        rel.push((wk + pos) as u32);
    }
}

/// Start of ancestor K's column holding global column `c`.
pub(crate) unsafe fn ancestor_col(sym: &Symbolic, vs: Shared, k: usize, c: u32) -> *const f64 {
    vs.at(sym.val_ptr[k] + (c - sym.super_ptr[k]) as usize * (sym.width(k) + sym.height(k)))
}

unsafe fn gather(sym: &Symbolic, vs: Shared, s: usize, l: *const f64, ld: usize, w: usize, m: usize, sc: &mut Scratch) {
    let rows = sym.rows_of(s);
    let z = Shared::new(grab(&mut sc.z, m * m));
    // Column c of the lower triangle of Z[S,S], from the ancestor that owns it.
    let copy = |b: &Block, rel: &[u32], c: usize| {
        let b0 = b.start as usize;
        let (src, dst) = (ancestor_col(sym, vs, b.snode as usize, rows[c]), z.at(c * m + b0));
        for i in c - b0..m - b0 {
            *dst.add(i) = *src.add(*rel.get_unchecked(i) as usize);
        }
    };
    if m >= 512 && on_worker() {
        // Tasks write different columns, and only read finished ancestors.
        sym.blocks_of(s).par_iter().with_max_len(1).for_each(|b| {
            let mut rel = Vec::new();
            relative_rows(sym, rows, b, &mut rel);
            (b.start as usize..b.end as usize).into_par_iter().with_min_len(16).for_each(|c| copy(b, &rel, c));
        });
    } else {
        for b in sym.blocks_of(s) {
            relative_rows(sym, rows, b, &mut sc.rel);
            for c in b.start as usize..b.end as usize {
                copy(b, &sc.rel, c);
            }
        }
    }
    blas::mirror_lower(m, z.at(0), m);
    blas::gemm(false, false, m, w, m, 1.0, z.at(0), m, l, ld, 0.0, sc.y.as_mut_ptr(), m);
}

unsafe fn scalar(sym: &Symbolic, vs: Shared, s: usize, l: *const f64, ld: usize, w: usize, m: usize, sc: &mut Scratch) {
    let rows = sym.rows_of(s);
    let y = sc.y.as_mut_ptr();
    std::ptr::write_bytes(y, 0, m * w);
    let col = grab(&mut sc.col, m).as_mut_ptr();
    for b in sym.blocks_of(s) {
        relative_rows(sym, rows, b, &mut sc.rel);
        let b0 = b.start as usize;
        for c in b0..b.end as usize {
            let src = ancestor_col(sym, vs, b.snode as usize, rows[c]);
            for i in c..m {
                *col.add(i) = *src.add(*sc.rel.get_unchecked(i - b0) as usize);
            }
            for k in 0..w {
                // Column c of the symmetric Z[S,S]: axpy below, dot for its mirror image.
                let (lk, yk) = (l.add(k * ld), y.add(k * m));
                let lc = *lk.add(c);
                let mut dot = *col.add(c) * lc;
                for i in c + 1..m {
                    let v = *col.add(i);
                    *yk.add(i) += v * lc;
                    dot += v * *lk.add(i);
                }
                *yk.add(c) += dot;
            }
        }
    }
}

unsafe fn block_in_place(sym: &Symbolic, vs: Shared, s: usize, l: *const f64, ld: usize, w: usize, m: usize, sc: &mut Scratch) {
    let rows = sym.rows_of(s);
    let y = sc.y.as_mut_ptr();
    std::ptr::write_bytes(y, 0, m * w);
    for b in sym.blocks_of(s) {
        let k = b.snode as usize;
        let ldk = sym.width(k) + sym.height(k);
        relative_rows(sym, rows, b, &mut sc.rel);
        // Maximal contiguous runs I_1, I_2, ... as (position in S, position in K, length),
        // additionally split at the boundary of K.
        let (b0, nb) = (b.start as usize, (b.end - b.start) as usize);
        sc.runs.clear();
        for (i, &r) in sc.rel.iter().enumerate() {
            match sc.runs.last_mut() {
                Some(run) if run.1 + run.2 == r && i != nb => run.2 += 1,
                _ => sc.runs.push(((b0 + i) as u32, r, 1)),
            }
        }
        let base = vs.at(sym.val_ptr[k]) as *const f64;
        for (a, &(sj, kj, nj)) in sc.runs.iter().enumerate() {
            let (sj, kj, nj) = (sj as usize, kj as usize, nj as usize);
            if sj >= b.end as usize {
                break;
            }
            let zcol = base.add(kj * ldk);
            blas::gemm(false, false, nj, w, nj, 1.0, zcol.add(kj), ldk, l.add(sj), ld, 1.0, y.add(sj), m);
            for &(si, ki, ni) in &sc.runs[a + 1..] {
                let (si, ni) = (si as usize, ni as usize);
                let zij = zcol.add(ki as usize);
                blas::gemm(false, false, ni, w, nj, 1.0, zij, ldk, l.add(sj), ld, 1.0, y.add(si), m);
                blas::gemm(true, false, nj, w, ni, 1.0, zij, ldk, l.add(si), ld, 1.0, y.add(sj), m);
            }
        }
    }
}

impl SelectedInverse {
    pub(crate) fn from_parts(sym: Arc<Symbolic>, val: Vec<f64>, log_abs_det: f64) -> Self {
        SelectedInverse { sym, val, log_abs_det }
    }
    pub fn n(&self) -> usize {
        self.sym.n
    }
    pub fn symbolic(&self) -> &Symbolic {
        &self.sym
    }
    /// log |det A|, a by-product of the factorization.
    pub fn log_abs_det(&self) -> f64 {
        self.log_abs_det
    }

    /// Diagonal of inv(A) in the original ordering.
    pub fn diag(&self) -> Vec<f64> {
        let sym = &*self.sym;
        let mut d = vec![0.0; sym.n];
        for s in 0..sym.num_supernodes() {
            let ld = sym.width(s) + sym.height(s);
            for k in 0..sym.width(s) {
                d[sym.perm[sym.super_ptr[s] as usize + k] as usize] = self.val[sym.val_ptr[s] + k * (ld + 1)];
            }
        }
        d
    }

    /// Entry (i, j) of inv(A) (original indices), or `None` if it was not computed.
    pub fn get(&self, i: usize, j: usize) -> Option<f64> {
        self.sym.position(i, j).map(|q| self.val[q])
    }

    /// Values of inv(A) at the stored entries of `a` (same order as `a.values()`).
    /// `a` may be any matrix whose pattern is contained in the computed one.
    pub fn at_pattern(&self, a: &SymCsc) -> Option<Vec<f64>> {
        if a.n() != self.n() {
            return None;
        }
        let mut out = Vec::with_capacity(a.nnz_lower());
        for j in 0..a.n() {
            for &i in &a.rowidx()[a.colptr()[j]..a.colptr()[j + 1]] {
                out.push(self.get(i as usize, j)?);
            }
        }
        Some(out)
    }

    /// All computed entries as one sorted triangle in the original ordering
    /// (`upper` selects which). Includes positions added by supernode relaxation;
    /// those are genuine entries of inv(A) as well.
    pub fn to_csc(&self, upper: bool) -> Csc {
        let sym = &*self.sym;
        let n = sym.n;
        let visit = |f: &mut dyn FnMut(u32, u32, usize)| {
            for s in 0..sym.num_supernodes() {
                let (first, w) = (sym.super_ptr[s] as usize, sym.width(s));
                let ld = w + sym.height(s);
                for k in 0..w {
                    let c = sym.perm[first + k];
                    let base = sym.val_ptr[s] + k * ld;
                    for i in k..w {
                        f(sym.perm[first + i], c, base + i);
                    }
                    for (i, &r) in sym.rows_of(s).iter().enumerate() {
                        f(sym.perm[r as usize], c, base + w + i);
                    }
                }
            }
        };
        // Two stable bucket passes (by row, then by column) leave each column sorted.
        let key = |i: u32, j: u32| if upper { (i.min(j), i.max(j)) } else { (i.max(j), i.min(j)) };
        let mut rp = vec![0usize; n + 1];
        let mut cp = vec![0usize; n + 1];
        visit(&mut |i, j, _| {
            let (r, c) = key(i, j);
            rp[r as usize + 1] += 1;
            cp[c as usize + 1] += 1;
        });
        for j in 0..n {
            rp[j + 1] += rp[j];
            cp[j + 1] += cp[j];
        }
        let nnz = cp[n];
        let mut by_row = vec![(0u32, 0.0f64); nnz];
        let mut next = rp[..n].to_vec();
        visit(&mut |i, j, q| {
            let (r, c) = key(i, j);
            by_row[next[r as usize]] = (c, self.val[q]);
            next[r as usize] += 1;
        });
        let mut next = cp[..n].to_vec();
        let mut rowidx = vec![0u32; nnz];
        let mut values = vec![0.0; nnz];
        for r in 0..n {
            for &(c, v) in &by_row[rp[r]..rp[r + 1]] {
                let q = &mut next[c as usize];
                rowidx[*q] = r as u32;
                values[*q] = v;
                *q += 1;
            }
        }
        Csc { nrow: n, ncol: n, colptr: cp, rowidx, values }
    }

    /// Largest difference between this result and the given reference columns of
    /// inv(A), relative to the largest entry after scaling A to unit size.
    pub(crate) fn error_against(&self, size: &[f64], columns: &[(usize, Vec<f64>)]) -> f64 {
        let top = self.diag().iter().zip(size).fold(0.0f64, |m, (z, t)| m.max((z * t).abs()));
        let (mut err, mut top) = (0.0f64, top);
        for (j, x) in columns {
            for (i, want) in x.iter().enumerate() {
                let scale = (size[i] * size[*j]).sqrt();
                top = top.max(want.abs() * scale);
                if let Some(z) = self.get(i, *j) {
                    let e = (z - want).abs() * scale;
                    err = if e.is_nan() { f64::INFINITY } else { err.max(e) };
                }
            }
        }
        if err == 0.0 { 0.0 } else { err / top }
    }

    /// Largest |z_ij| sqrt(size_i size_j) over all computed entries. With `size` from
    /// `SymCsc::equilibration` this bounds the condition number of the scaled A from
    /// below, whatever A's diagonal looks like.
    pub(crate) fn scaled_max(&self, size: &[f64]) -> f64 {
        let sym = &*self.sym;
        let scale: Vec<f64> = sym.perm.iter().map(|&p| size[p as usize].sqrt()).collect();
        let mut top = 0.0f64;
        for s in 0..sym.num_supernodes() {
            let (first, w) = (sym.super_ptr[s] as usize, sym.width(s));
            let ld = w + sym.height(s);
            for k in 0..w {
                let col = &self.val[sym.val_ptr[s] + k * ld..][..ld];
                let rows = (first..first + w).chain(sym.rows_of(s).iter().map(|&r| r as usize));
                for (z, r) in col.iter().zip(rows) {
                    let v = z.abs() * scale[r] * scale[first + k];
                    top = if v.is_nan() { f64::INFINITY } else { top.max(v) };
                }
            }
        }
        top
    }

    /// `max_j |a_jj z_jj|`, a lower bound (up to a factor n) on the condition number of
    /// A after symmetric scaling to unit diagonal. Infinite if Z is not finite. Useful for
    /// positive definite A; it says nothing about rows with a zero diagonal.
    pub fn condition_bound(&self, a: &SymCsc) -> f64 {
        let d = self.diag();
        (0..a.n()).fold(0.0, |m: f64, j| {
            let c = (a.values()[a.colptr()[j]] * d[j]).abs();
            if d[j].is_finite() && !c.is_nan() { m.max(c) } else { f64::INFINITY }
        })
    }

    /// Cheap a-posteriori check: `max_i |(A inv(A))_ii - 1|`. Needs only entries of
    /// inv(A) on the pattern of A. A large value proves the result inaccurate; a
    /// small one does not prove it accurate (errors in z_jj are weighted by a_jj).
    ///
    /// # Panics
    /// If `a`'s pattern is not contained in the computed one.
    pub fn identity_residual(&self, a: &SymCsc) -> f64 {
        let n = a.n();
        assert_eq!(n, self.n());
        let mut r = vec![-1.0f64; n];
        for j in 0..n {
            for q in a.colptr()[j]..a.colptr()[j + 1] {
                let i = a.rowidx()[q] as usize;
                let v = a.values()[q] * self.get(i, j).expect("pattern of A not contained in pattern of L");
                r[i] += v;
                if i != j {
                    r[j] += v;
                }
            }
        }
        r.iter().fold(0.0, |m: f64, v| if v.is_nan() { f64::INFINITY } else { m.max(v.abs()) })
    }
}
