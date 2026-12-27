use crate::Error;

/// Plain compressed-sparse-column matrix (used for outputs).
#[derive(Debug, Clone, PartialEq)]
pub struct Csc {
    pub nrow: usize,
    pub ncol: usize,
    pub colptr: Vec<usize>,
    pub rowidx: Vec<u32>,
    pub values: Vec<f64>,
}

/// Which part of a symmetric matrix the caller supplies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Triangle {
    Lower,
    Upper,
    /// Both triangles; must be numerically symmetric.
    Full,
}

/// Symmetric sparse matrix. Stores the lower triangle in CSC form with strictly
/// increasing row indices per column and an explicit entry for every diagonal.
#[derive(Debug, Clone, PartialEq)]
pub struct SymCsc {
    n: usize,
    colptr: Vec<usize>,
    rowidx: Vec<u32>,
    values: Vec<f64>,
}

impl SymCsc {
    /// Build from CSC arrays. Unsorted rows are accepted, duplicates are summed
    /// and missing diagonal entries are inserted as explicit zeros.
    pub fn from_csc(n: usize, p: &[usize], i: &[u32], x: &[f64], tri: Triangle) -> Result<Self, Error> {
        let bad = |s: &str| Err(Error::InvalidInput(s.into()));
        if n >= i32::MAX as usize {
            return bad("dimension too large");
        }
        if p.len() != n + 1 || p[0] != 0 || p[n] != i.len() || i.len() != x.len() {
            return bad("inconsistent CSC array lengths");
        }
        if p.windows(2).any(|w| w[0] > w[1]) {
            return bad("column pointers must be nondecreasing");
        }
        if i.iter().any(|&r| r as usize >= n) {
            return bad("row index out of range");
        }
        if x.iter().any(|v| !v.is_finite()) {
            return bad("matrix contains NA, NaN or infinite values");
        }
        let build = |lower: bool| -> Result<SymCsc, Error> {
            let mut t = Vec::with_capacity(i.len() + n);
            for j in 0..n {
                for q in p[j]..p[j + 1] {
                    let r = i[q] as usize;
                    if r == j || (r > j) == lower {
                        t.push((r.max(j) as u32, r.min(j) as u32, x[q]));
                    } else if tri != Triangle::Full {
                        return Err(Error::InvalidInput("entry found outside the declared triangle".into()));
                    }
                }
            }
            Ok(Self::from_lower_triplets(n, &t))
        };
        match tri {
            Triangle::Lower => build(true),
            Triangle::Upper => build(false),
            Triangle::Full => {
                let (l, u) = (build(true)?, build(false)?);
                // Explicit zeros may be present in only one triangle, so compare values, not patterns.
                // Judge each entry against the size of its own row and column.
                let mut size = vec![0.0f64; n];
                for j in 0..n {
                    for q in p[j]..p[j + 1] {
                        size[j] = size[j].max(x[q].abs());
                        size[i[q] as usize] = size[i[q] as usize].max(x[q].abs());
                    }
                }
                if !l.close_to(&u, |i, j| 1e-10 * size[i].min(size[j])) {
                    return bad("matrix is not symmetric");
                }
                Ok(l)
            }
        }
    }

    /// Whether all entries agree within `tol(row, col)`.
    fn close_to(&self, o: &SymCsc, tol: impl Fn(usize, usize) -> f64) -> bool {
        for j in 0..self.n {
            let (mut a, ae) = (self.colptr[j], self.colptr[j + 1]);
            let (mut b, be) = (o.colptr[j], o.colptr[j + 1]);
            while a < ae || b < be {
                let ra = if a < ae { self.rowidx[a] } else { u32::MAX };
                let rb = if b < be { o.rowidx[b] } else { u32::MAX };
                let mut v = 0.0;
                if ra <= rb {
                    v += self.values[a];
                    a += 1;
                }
                if rb <= ra {
                    v -= o.values[b];
                    b += 1;
                }
                if v.abs() > tol(ra.min(rb) as usize, j) {
                    return false;
                }
            }
        }
        true
    }

    /// `(row, col, value)` with row >= col; duplicates are summed.
    pub fn from_lower_triplets(n: usize, t: &[(u32, u32, f64)]) -> Self {
        assert!(n < i32::MAX as usize, "dimension too large");
        // Bucket by column (reserving a slot for the diagonal), then sort each column.
        let mut start = vec![0usize; n + 1];
        for &(r, c, _) in t {
            assert!(r >= c && (r as usize) < n, "triplet outside lower triangle");
            start[c as usize + 1] += 1;
        }
        for j in 0..n {
            start[j + 1] += start[j] + 1;
        }
        let mut next = start[..n].to_vec();
        let mut buf = vec![(0u32, 0.0f64); start[n]];
        for j in 0..n {
            buf[next[j]] = (j as u32, 0.0);
            next[j] += 1;
        }
        for &(r, c, v) in t {
            buf[next[c as usize]] = (r, v);
            next[c as usize] += 1;
        }
        let mut colptr = Vec::with_capacity(n + 1);
        let mut rowidx = Vec::with_capacity(buf.len());
        let mut values: Vec<f64> = Vec::with_capacity(buf.len());
        colptr.push(0);
        for j in 0..n {
            let col = &mut buf[start[j]..start[j + 1]];
            if !col.windows(2).all(|w| w[0].0 <= w[1].0) {
                col.sort_by_key(|e| e.0);
            }
            let begin = rowidx.len();
            for &(r, v) in col.iter() {
                if rowidx.len() > begin && rowidx[rowidx.len() - 1] == r {
                    *values.last_mut().unwrap() += v;
                } else {
                    rowidx.push(r);
                    values.push(v);
                }
            }
            colptr.push(rowidx.len());
        }
        SymCsc { n, colptr, rowidx, values }
    }

    pub fn n(&self) -> usize {
        self.n
    }
    /// Stored entries (lower triangle including the diagonal).
    pub fn nnz_lower(&self) -> usize {
        self.rowidx.len()
    }
    pub fn colptr(&self) -> &[usize] {
        &self.colptr
    }
    pub fn rowidx(&self) -> &[u32] {
        &self.rowidx
    }
    pub fn values(&self) -> &[f64] {
        &self.values
    }
    /// Values may be changed freely; the pattern is fixed.
    pub fn values_mut(&mut self) -> &mut [f64] {
        &mut self.values
    }

    /// `t` such that `|a_ij| / sqrt(t_i t_j)` has largest entry about 1 in every row
    /// (Ruiz' iteration): the natural size of each variable's own scale.
    pub(crate) fn equilibration(&self) -> Vec<f64> {
        let mut s = vec![1.0f64; self.n];
        for _ in 0..12 {
            let mut big = vec![0.0f64; self.n];
            for j in 0..self.n {
                for q in self.colptr[j]..self.colptr[j + 1] {
                    let i = self.rowidx[q] as usize;
                    let v = (self.values[q] / s[i] / s[j]).abs();
                    big[i] = big[i].max(v);
                    big[j] = big[j].max(v);
                }
            }
            let mut off = 0.0f64;
            for (s, b) in s.iter_mut().zip(big) {
                if b > 0.0 && b.is_finite() {
                    *s *= b.sqrt();
                    off = off.max((b - 1.0).abs());
                }
            }
            if off < 0.5 {
                break;
            }
        }
        s.iter().map(|s| s * s).collect()
    }

    /// y <- y - A x
    pub(crate) fn subtract_product(&self, x: &[f64], y: &mut [f64]) {
        for j in 0..self.n {
            for q in self.colptr[j]..self.colptr[j + 1] {
                let (i, v) = (self.rowidx[q] as usize, self.values[q]);
                y[i] -= v * x[j];
                if i != j {
                    y[j] -= v * x[i];
                }
            }
        }
    }

    /// Dense column-major copy (tests and dense baselines).
    pub fn to_dense(&self) -> Vec<f64> {
        let n = self.n;
        let mut d = vec![0.0; n * n];
        for j in 0..n {
            for q in self.colptr[j]..self.colptr[j + 1] {
                let i = self.rowidx[q] as usize;
                d[i + j * n] = self.values[q];
                d[j + i * n] = self.values[q];
            }
        }
        d
    }
}
