//! Reference algorithms the supernodal code is compared against.

use crate::blas;
use crate::{Error, SymCsc, Symbolic};
use crate::symbolic::NONE;

/// Simplicial (column-by-column) factor P A P' = L D L', exact pattern, sorted
/// rows, unit diagonal not stored. Up-looking algorithm of Davis' LDL package.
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
        // Rows of the lower triangle = columns of the upper one.
        let mut up = vec![0usize; n + 1];
        for &i in &sym.ai {
            up[i as usize + 1] += 1;
        }
        for i in 0..n {
            up[i + 1] += up[i];
        }
        let mut next = up[..n].to_vec();
        let mut ui = vec![0u32; sym.ai.len()];
        let mut ux = vec![0.0; sym.ai.len()];
        for j in 0..n {
            for q in sym.ap[j]..sym.ap[j + 1] {
                let k = &mut next[sym.ai[q] as usize];
                ui[*k] = j as u32;
                ux[*k] = a.values()[sym.amap[q]];
                *k += 1;
            }
        }

        let mut parent = vec![NONE; n];
        let mut flag = vec![NONE; n];
        let mut lp = vec![0usize; n + 1];
        for k in 0..n {
            flag[k] = k as u32;
            for &i in &ui[up[k]..up[k + 1]] {
                let mut i = i as usize;
                while flag[i] != k as u32 {
                    if parent[i] == NONE {
                        parent[i] = k as u32;
                    }
                    lp[i + 1] += 1;
                    flag[i] = k as u32;
                    i = parent[i] as usize;
                }
            }
        }
        for i in 0..n {
            lp[i + 1] += lp[i];
        }
        let mut li = vec![0u32; lp[n]];
        let mut lx = vec![0.0; lp[n]];
        let mut end = lp[..n].to_vec();
        let mut d = vec![0.0; n];
        let mut y = vec![0.0; n];
        let mut pattern = vec![0u32; n];
        flag.fill(NONE);
        for k in 0..n {
            let mut top = n;
            flag[k] = k as u32;
            for q in up[k]..up[k + 1] {
                let mut i = ui[q] as usize;
                y[i] += ux[q];
                let mut len = 0;
                while flag[i] != k as u32 {
                    pattern[len] = i as u32;
                    len += 1;
                    flag[i] = k as u32;
                    i = parent[i] as usize;
                }
                while len > 0 {
                    top -= 1;
                    len -= 1;
                    pattern[top] = pattern[len];
                }
            }
            d[k] = std::mem::take(&mut y[k]);
            for &i in &pattern[top..n] {
                let i = i as usize;
                let yi = std::mem::take(&mut y[i]);
                for q in lp[i]..end[i] {
                    y[li[q] as usize] -= lx[q] * yi;
                }
                let l = yi / d[i];
                d[k] -= l * yi;
                li[end[i]] = k as u32;
                lx[end[i]] = l;
                end[i] += 1;
            }
            if d[k] == 0.0 || !d[k].is_finite() {
                return Err(Error::SingularPivot(sym.perm()[k] as usize));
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
