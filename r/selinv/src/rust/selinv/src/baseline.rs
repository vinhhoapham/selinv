//! Reference algorithms the supernodal code is compared against.

use crate::blas;
use crate::{Error, SymCsc, Symbolic};
use crate::symbolic::NONE;

/// Simplicial (column-by-column) factor P A P' = L D L', exact pattern, sorted
/// rows, unit diagonal not stored. Left-looking: column j collects the updates of all
/// earlier columns that have an entry in row j, found through linked lists as in the
/// classic sparse Cholesky codes (George & Liu 1981).
pub struct SimplicialLdl {
    n: usize,
    perm: Vec<u32>,
    parent: Vec<u32>,
    lp: Vec<usize>,
    li: Vec<u32>,
    lx: Vec<f64>,
    d: Vec<f64>,
}

impl SimplicialLdl {
    /// Uses the ordering stored in `sym`, so timings compare algorithms, not orderings.
    pub fn new(sym: &Symbolic, a: &SymCsc) -> Result<Self, Error> {
        if !sym.matches(a) {
            return Err(Error::InvalidInput("matrix pattern differs from the analyzed pattern".into()));
        }
        let n = sym.n();
        let (parent, lp, li) = exact_pattern(n, &sym.ap, &sym.ai);
        let mut lx = vec![0.0; li.len()];
        let mut d = vec![0.0; n];
        let mut col = vec![0.0; n]; // column j, scattered by row
        // Every finished column waits in the list of the row it updates next.
        // `first[r]` and `link` form these lists; `at[k]` is where row r is stored in column k.
        let mut first = vec![NONE; n];
        let mut link = vec![NONE; n];
        let mut at = lp[..n].to_vec();
        for j in 0..n {
            for q in sym.ap[j]..sym.ap[j + 1] {
                col[sym.ai[q] as usize] += a.values()[sym.amap[q]];
            }
            let mut waiting = first[j];
            while waiting != NONE {
                let k = waiting as usize;
                waiting = link[k];
                let (from, to) = (at[k], lp[k + 1]);
                let scale = lx[from] * d[k];
                for (&i, &v) in li[from..to].iter().zip(&lx[from..to]) {
                    col[i as usize] -= v * scale;
                }
                if from + 1 < to {
                    at[k] = from + 1;
                    let r = li[from + 1] as usize;
                    link[k] = first[r];
                    first[r] = k as u32;
                }
            }
            let pivot = std::mem::take(&mut col[j]);
            if pivot == 0.0 || !pivot.is_finite() {
                return Err(Error::SingularPivot(sym.perm()[j] as usize));
            }
            d[j] = pivot;
            for q in lp[j]..lp[j + 1] {
                lx[q] = std::mem::take(&mut col[li[q] as usize]) / pivot;
            }
            if lp[j] < lp[j + 1] {
                let r = li[lp[j]] as usize;
                link[j] = first[r];
                first[r] = j as u32;
            }
        }
        Ok(SimplicialLdl { n, perm: sym.perm().to_vec(), parent, lp, li, lx, d })
    }

    /// Algorithm 2 of the paper / Takahashi recurrence, one column at a time.
    /// Column-oriented, exploiting symmetry. Returns diag(inv(A)) in the original ordering.
    pub fn takahashi_diag(&self) -> Vec<f64> {
        let (zd, _) = self.takahashi();
        self.unpermute(&zd)
    }

    /// (diagonal, values aligned with L's pattern), both in the permuted ordering.
    fn takahashi(&self) -> (Vec<f64>, Vec<f64>) {
        let n = self.n;
        let mut z = vec![0.0; self.lx.len()];
        let mut zd = vec![0.0; n];
        // l and y are dense work vectors indexed by row; `l` is zero off the current column.
        let (mut l, mut y) = (vec![0.0; n], vec![0.0; n]);
        for j in (0..n).rev() {
            let range = self.lp[j]..self.lp[j + 1];
            let rows = &self.li[range.clone()];
            for q in range.clone() {
                l[self.li[q] as usize] = self.lx[q];
                y[self.li[q] as usize] = 0.0;
            }
            for &c in rows {
                let c = c as usize;
                let lc = l[c];
                let mut dot = zd[c] * lc;
                for q in self.lp[c]..self.lp[c + 1] {
                    let i = self.li[q] as usize;
                    y[i] += z[q] * lc; // harmless write when i is outside the column
                    dot += z[q] * l[i];
                }
                y[c] += dot;
            }
            let mut dj = 1.0 / self.d[j];
            for q in range {
                let i = self.li[q] as usize;
                z[q] = -y[i];
                dj += y[i] * self.lx[q];
                l[i] = 0.0;
            }
            zd[j] = dj;
        }
        (zd, z)
    }

    /// The paper's "direct inversion": for every j solve L y = e_j touching only the
    /// etree path from j, then (inv A)_jj = y' inv(D) y. `limit` restricts the number of
    /// columns processed (evenly spaced) so that large cases can be extrapolated.
    /// Returns the diagonal (NaN where skipped), the number of columns processed and the
    /// seconds they took (without the one-off set-up, which must not be extrapolated).
    pub fn direct_diag(&self, limit: usize) -> (Vec<f64>, usize, f64) {
        let n = self.n;
        let step = n.div_ceil(limit.max(1)).max(1);
        let mut y = vec![0.0; n];
        let mut out = vec![f64::NAN; n];
        let mut done = 0;
        let start = std::time::Instant::now();
        for j in (0..n).step_by(step) {
            y[j] = 1.0;
            let mut s = 0.0;
            let mut k = j;
            loop {
                let yk = std::mem::take(&mut y[k]);
                s += yk * yk / self.d[k];
                for q in self.lp[k]..self.lp[k + 1] {
                    y[self.li[q] as usize] -= self.lx[q] * yk;
                }
                if self.parent[k] == NONE {
                    break;
                }
                k = self.parent[k] as usize;
            }
            out[j] = s;
            done += 1;
        }
        let seconds = start.elapsed().as_secs_f64();
        (self.unpermute(&out), done, seconds)
    }

    fn unpermute(&self, v: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; self.n];
        for (k, &p) in self.perm.iter().enumerate() {
            out[p as usize] = v[k];
        }
        out
    }
}

/// Exact pattern of L below the diagonal from the lower triangle (`ap`, `ai`) of the
/// permuted matrix: (elimination tree, column starts, sorted rows). The rows of column j are
/// those of A and of all children of j in the tree. The longest child is copied, as it
/// usually holds nearly everything, and only what is missing is sorted and merged in.
fn exact_pattern(n: usize, ap: &[usize], ai: &[u32]) -> (Vec<u32>, Vec<usize>, Vec<u32>) {
    let mut parent = vec![NONE; n];
    let mut lp = vec![0usize; n + 1];
    let mut li: Vec<u32> = Vec::with_capacity(4 * ai.len());
    // The children of a column form a linked list.
    let mut child = vec![NONE; n];
    let mut sibling = vec![NONE; n];
    let mut seen = vec![NONE; n];
    let mut extra: Vec<u32> = Vec::new();
    for j in 0..n {
        // A child's first row is j itself.
        let below = |c: u32| lp[c as usize] + 1..lp[c as usize + 1];
        let mut longest = child[j];
        let mut c = child[j];
        while c != NONE {
            if below(c).len() > below(longest).len() {
                longest = c;
            }
            c = sibling[c as usize];
        }
        let base = if longest == NONE { 0..0 } else { below(longest) };
        seen[j] = j as u32;
        for &i in &li[base.clone()] {
            seen[i as usize] = j as u32;
        }
        extra.clear();
        let mut add = |rows: &[u32]| {
            for &i in rows {
                if seen[i as usize] != j as u32 {
                    seen[i as usize] = j as u32;
                    extra.push(i);
                }
            }
        };
        add(&ai[ap[j]..ap[j + 1]]);
        let mut c = child[j];
        while c != NONE {
            if c != longest {
                add(&li[below(c)]);
            }
            c = sibling[c as usize];
        }
        if extra.len() > 1 {
            extra.sort_unstable();
        }
        let start = li.len();
        let mut from = base.start;
        for &e in &extra {
            let cut = from + li[from..base.end].partition_point(|&i| i < e);
            li.extend_from_within(from..cut);
            li.push(e);
            from = cut;
        }
        li.extend_from_within(from..base.end);
        lp[j + 1] = li.len();
        if let Some(&p) = li.get(start) {
            parent[j] = p;
            sibling[j] = child[p as usize];
            child[p as usize] = j as u32;
        }
    }
    (parent, lp, li)
}

/// Dense inverse through a Cholesky (or, if `!spd`, Bunch-Kaufman) factorization.
/// Column-major, both triangles filled.
pub fn dense_inverse(a: &SymCsc, spd: bool) -> Result<Vec<f64>, Error> {
    let n = a.n();
    let mut d = a.to_dense();
    if n == 0 {
        return Ok(d);
    }
    let info = unsafe {
        if spd {
            match blas::potrf_lower(n, d.as_mut_ptr(), n) {
                0 => {
                    blas::inverse_from_cholesky(n, d.as_mut_ptr(), n, &mut Vec::new());
                    0
                }
                i => i,
            }
        } else {
            let (mut p, mut w) = (Vec::new(), Vec::new());
            match blas::sytrf_lower(n, d.as_mut_ptr(), n, &mut p, &mut w) {
                0 => blas::inverse_from_ldlt(n, d.as_mut_ptr(), n, &p, &mut w),
                i => i,
            }
        }
    };
    if info != 0 {
        return Err(if spd { Error::NotPositiveDefinite(info.max(1) as usize - 1) } else { Error::SingularPivot(info.max(1) as usize - 1) });
    }
    unsafe { blas::mirror_lower(n, d.as_mut_ptr(), n) };
    Ok(d)
}
