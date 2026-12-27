//! Shared by structures.rs, numerics.rs and api.rs: an independent dense oracle, matrix
//! builders and the accuracy criteria. Nothing here uses the crate's own dense code,
//! generators or `to_dense`.
#![allow(dead_code)]

use selinv::*;

pub const EPS: f64 = f64::EPSILON;

/// SplitMix64.
pub struct Rng(u64);
impl Rng {
    pub fn new(seed: u64) -> Self {
        Rng(seed)
    }
    pub fn bits(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// Uniform in [0, 1).
    pub fn unit(&mut self) -> f64 {
        (self.bits() >> 11) as f64 / (1u64 << 53) as f64
    }
    pub fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.unit()
    }
    pub fn below(&mut self, n: usize) -> usize {
        (self.bits() % n as u64) as usize
    }
    pub fn chance(&mut self, p: f64) -> bool {
        self.unit() < p
    }
    pub fn sign(&mut self) -> f64 {
        if self.chance(0.5) { -1.0 } else { 1.0 }
    }
    pub fn perm(&mut self, n: usize) -> Vec<usize> {
        let mut p: Vec<usize> = (0..n).collect();
        for i in (1..n).rev() {
            p.swap(i, self.below(i + 1));
        }
        p
    }
}

/// A symmetric matrix as triplets of either triangle, duplicates summed.
#[derive(Clone, Debug, Default)]
pub struct Mat {
    pub n: usize,
    pub t: Vec<(usize, usize, f64)>,
}

impl Mat {
    pub fn new(n: usize) -> Self {
        Mat { n, t: Vec::new() }
    }
    pub fn add(&mut self, i: usize, j: usize, v: f64) {
        self.t.push((i.max(j), i.min(j), v));
    }
    /// Entries of a dense matrix; zeros are left out of the pattern.
    pub fn from_dense(n: usize, d: &[f64]) -> Self {
        let mut m = Mat::new(n);
        for j in 0..n {
            for i in j..n {
                if d[i + j * n] != 0.0 {
                    m.add(i, j, d[i + j * n]);
                }
            }
        }
        m
    }
    pub fn sym(&self) -> SymCsc {
        let t: Vec<_> = self.t.iter().map(|&(i, j, v)| (i as u32, j as u32, v)).collect();
        SymCsc::from_lower_triplets(self.n, &t)
    }
    pub fn dense(&self) -> Vec<f64> {
        // Sum duplicates in insertion order, as the crate does, so both see the same floats.
        let n = self.n;
        let mut d = vec![0.0; n * n];
        for &(i, j, v) in &self.t {
            d[i + j * n] += v;
            if i != j {
                d[j + i * n] += v;
            }
        }
        d
    }
    /// B with B[p[i], p[j]] = A[i, j].
    pub fn relabel(&self, p: &[usize]) -> Mat {
        let mut m = Mat::new(self.n);
        for &(i, j, v) in &self.t {
            m.add(p[i], p[j], v);
        }
        m
    }
    /// D A D
    pub fn scale(&self, d: &[f64]) -> Mat {
        Mat { n: self.n, t: self.t.iter().map(|&(i, j, v)| (i, j, v * d[i] * d[j])).collect() }
    }
}

pub type Edges = Vec<(usize, usize)>;

/// Strictly diagonally dominant with random off-diagonals: positive definite, or with
/// `indefinite` a diagonal of random signs (still well conditioned).
pub fn dominant(n: usize, edges: &[(usize, usize)], indefinite: bool, rng: &mut Rng) -> Mat {
    let mut m = Mat::new(n);
    let mut sum = vec![0.0; n];
    for &(i, j) in edges {
        let v = rng.sign() * rng.range(0.1, 1.0);
        m.add(i, j, v);
        sum[i] += v.abs();
        sum[j] += v.abs();
    }
    for (i, s) in sum.iter().enumerate() {
        let sign = if indefinite { rng.sign() } else { 1.0 };
        m.add(i, i, sign * (1.1 * s + 0.1));
    }
    m
}

/// Sum over edges of c v v' plus `shift` I: like a finite element or least squares
/// matrix, not diagonally dominant. Random signs c with `indefinite`.
pub fn gram(n: usize, edges: &[(usize, usize)], shift: f64, indefinite: bool, rng: &mut Rng) -> Mat {
    let mut m = Mat::new(n);
    for &(i, j) in edges {
        let c = if indefinite { rng.sign() } else { 1.0 };
        let (u, v) = (rng.range(0.3, 1.5), rng.sign() * rng.range(0.3, 1.5));
        m.add(i, i, c * u * u);
        m.add(j, j, c * v * v);
        m.add(i, j, c * u * v);
    }
    for i in 0..n {
        m.add(i, i, shift);
    }
    m
}

/// inv(A) by Gauss-Jordan with full pivoting, then refined with residuals in twice the
/// working precision, so that it is accurate to about eps for conditions up to 1e14.
pub struct Oracle {
    pub n: usize,
    pub a: Vec<f64>,
    pub inv: Vec<f64>,
    pub log_abs_det: f64,
    /// Row scales (powers of two) that bring A to about unit size.
    pub size: Vec<f64>,
    /// Infinity-norm condition number after that scaling.
    pub cond: f64,
}

/// `None` if A is singular to working precision.
pub fn oracle(m: &Mat) -> Option<Oracle> {
    let n = m.n;
    let a = m.dense();
    let mut size = vec![1.0f64; n];
    for _ in 0..30 {
        for i in 0..n {
            let big = (0..n).fold(0.0f64, |b, j| b.max((a[i + j * n] * size[i] * size[j]).abs()));
            if big == 0.0 {
                return None;
            }
            // Row i scales with size[i] except on the diagonal, where it is squared.
            size[i] *= (-0.5 * big.log2()).round().exp2();
        }
    }
    let s: Vec<f64> = (0..n * n).map(|q| a[q] * size[q % n] * size[q / n]).collect();
    let (mut x, mut log_abs_det) = gauss_jordan(n, &s)?;
    for _ in 0..3 {
        // X <- X + X (I - S X)
        let mut r = vec![0.0; n * n];
        for j in 0..n {
            for i in 0..n {
                let (mut hi, mut lo) = (if i == j { 1.0 } else { 0.0 }, 0.0);
                for k in 0..n {
                    let (u, v) = (-s[k + i * n], x[k + j * n]); // S is symmetric
                    let p = u * v;
                    let t = hi + p;
                    let b = t - hi;
                    lo += u.mul_add(v, -p) + ((hi - (t - b)) + (p - b));
                    hi = t;
                }
                r[i + j * n] = hi + lo;
            }
        }
        let norm = (0..n).map(|i| (0..n).map(|j| r[i + j * n].abs()).sum::<f64>()).fold(0.0, f64::max);
        if !(norm < 0.1) {
            return None;
        }
        let mut dx = vec![0.0; n * n];
        for j in 0..n {
            for k in 0..n {
                let rkj = r[k + j * n];
                for i in 0..n {
                    dx[i + j * n] += x[i + k * n] * rkj;
                }
            }
        }
        x.iter_mut().zip(&dx).for_each(|(x, d)| *x += d);
    }
    let norm = |v: &[f64]| (0..n).map(|j| v[j * n..(j + 1) * n].iter().map(|v| v.abs()).sum::<f64>()).fold(0.0, f64::max);
    let cond = norm(&s) * norm(&x);
    let inv = (0..n * n).map(|q| x[q] * size[q % n] * size[q / n]).collect();
    log_abs_det -= 2.0 * size.iter().map(|s| s.ln()).sum::<f64>();
    Some(Oracle { n, a, inv, log_abs_det, size, cond })
}

fn gauss_jordan(n: usize, a: &[f64]) -> Option<(Vec<f64>, f64)> {
    // [A | I] with explicit row operations; full pivoting via a column permutation.
    let mut a = a.to_vec();
    let mut x = vec![0.0; n * n];
    for i in 0..n {
        x[i * (n + 1)] = 1.0;
    }
    let mut row_used = vec![false; n];
    let mut pivot_row = vec![usize::MAX; n]; // of each column
    let mut log = 0.0;
    for _ in 0..n {
        let (mut best, mut pr, mut pc) = (0.0, 0, 0);
        for j in (0..n).filter(|&j| pivot_row[j] == usize::MAX) {
            for i in (0..n).filter(|&i| !row_used[i]) {
                if a[i + j * n].abs() > best {
                    (best, pr, pc) = (a[i + j * n].abs(), i, j);
                }
            }
        }
        if best < 1e-15 {
            return None;
        }
        log += best.ln();
        row_used[pr] = true;
        pivot_row[pc] = pr;
        let p = a[pr + pc * n];
        let f: Vec<f64> = (0..n).map(|i| if i == pr { 0.0 } else { a[i + pc * n] / p }).collect();
        for m in [&mut a, &mut x] {
            for col in m.chunks_exact_mut(n) {
                let v = col[pr];
                if v != 0.0 {
                    col.iter_mut().zip(&f).for_each(|(c, f)| *c -= f * v);
                    col[pr] = v / p;
                }
            }
        }
    }
    let inv = (0..n * n).map(|q| x[pivot_row[q % n] + (q / n) * n]).collect();
    Some((inv, log))
}

/// Eigenvalues by cyclic Jacobi rotations (ascending).
pub fn eigenvalues(n: usize, a: &[f64]) -> Vec<f64> {
    let mut a = a.to_vec();
    for _ in 0..60 {
        let off: f64 = (0..n * n).filter(|q| q % n != q / n).map(|q| a[q] * a[q]).sum();
        let all: f64 = a.iter().map(|v| v * v).sum();
        if off <= 1e-30 * all {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                let g = a[p + q * n];
                if g == 0.0 {
                    continue;
                }
                let th = (a[q + q * n] - a[p + p * n]) / (2.0 * g);
                let t = if th >= 0.0 { 1.0 } else { -1.0 } / (th.abs() + th.hypot(1.0));
                let c = 1.0 / t.hypot(1.0);
                let s = t * c;
                for k in 0..n {
                    let (u, v) = (a[k + p * n], a[k + q * n]);
                    a[k + p * n] = c * u - s * v;
                    a[k + q * n] = s * u + c * v;
                }
                for k in 0..n {
                    let (u, v) = (a[p + k * n], a[q + k * n]);
                    a[p + k * n] = c * u - s * v;
                    a[q + k * n] = s * u + c * v;
                }
            }
        }
    }
    let mut e: Vec<f64> = (0..n).map(|i| a[i * (n + 1)]).collect();
    e.sort_by(f64::total_cmp);
    e
}

/// How large an error is acceptable.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Judge {
    /// Positive definite, or indefinite but strictly diagonally dominant. With A scaled to
    /// unit diagonal, a backward error of c eps gives |dZ_ij| <= c eps |Z| sqrt(z_ii z_jj),
    /// and |Z| <= K = sum a_jj z_jj. The factor c is 8.
    Tight,
    /// General indefinite: what the crate documents, a backward error of 1e-10 (times the
    /// condition number) or an error of 1e-8, both relative to the largest scaled entry.
    Documented,
}

impl Oracle {
    pub fn new(m: &Mat) -> Self {
        oracle(m).expect("the oracle found the test matrix singular")
    }
    pub fn at(&self, i: usize, j: usize) -> f64 {
        self.inv[i + j * self.n]
    }
    /// The scale and relative tolerance of entry (i, j) is `unit(i, j) * tol`.
    pub fn tolerance(&self, judge: Judge) -> impl Fn(usize, usize) -> f64 + '_ {
        let n = self.n;
        let d = move |i: usize| self.inv[i * (n + 1)].abs();
        let k: f64 = (0..n).map(|i| (self.a[i * (n + 1)] * d(i)).abs()).sum();
        let top = (0..n * n).fold(0.0f64, |m, q| m.max((self.inv[q] / self.size[q % n] / self.size[q / n]).abs()));
        let loose = (1e-8 + 1e-10 * self.cond) * top;
        move |i, j| match judge {
            Judge::Tight => 8.0 * EPS * k * (d(i) * d(j)).sqrt(),
            Judge::Documented => loose * self.size[i] * self.size[j],
        }
    }
    /// Largest error over all computed entries, relative to the tolerance; also checks that
    /// `get`, `diag`, `to_csc` and `at_pattern` tell the same story.
    pub fn error(&self, z: &SelectedInverse, a: &SymCsc, judge: Judge) -> f64 {
        let n = self.n;
        let tol = self.tolerance(judge);
        let mut worst = 0.0f64;
        let c = z.to_csc(false);
        let mut seen = 0;
        for j in 0..n {
            let mut q = c.colptr[j];
            for i in 0..n {
                let v = z.get(i, j);
                assert_eq!(v, z.get(j, i));
                if i >= j {
                    let listed = q < c.colptr[j + 1] && c.rowidx[q] as usize == i;
                    assert_eq!(listed, v.is_some(), "({i},{j}): get and to_csc disagree");
                    if let Some(v) = v {
                        assert!(v == c.values[q] || v.is_nan());
                        let e = (v - self.at(i, j)).abs();
                        let r = if e == 0.0 { 0.0 } else { e / tol(i, j) };
                        worst = if r.is_nan() { f64::INFINITY } else { worst.max(r) };
                        q += 1;
                        seen += 1;
                    }
                }
            }
        }
        assert_eq!(seen, z.symbolic().nnz_stored());
        for (j, d) in z.diag().iter().enumerate() {
            assert!(z.get(j, j) == Some(*d) || d.is_nan());
        }
        assert!(z.at_pattern(a).is_some(), "the pattern of A is not covered");
        worst
    }
}

/// Positions of L (lower, in elimination order) by elimination on a dense boolean matrix.
pub fn fill(m: &Mat, perm: &[u32]) -> Vec<Vec<bool>> {
    let n = m.n;
    let mut inv = vec![0; n];
    perm.iter().enumerate().for_each(|(k, &p)| inv[p as usize] = k);
    let mut l = vec![vec![false; n]; n];
    for &(i, j, _) in &m.t {
        let (i, j) = (inv[i], inv[j]);
        l[i.max(j)][i.min(j)] = true;
    }
    for k in 0..n {
        l[k][k] = true;
        let below: Vec<usize> = (k + 1..n).filter(|&i| l[i][k]).collect();
        for (x, &j) in below.iter().enumerate() {
            for &i in &below[x..] {
                l[i][j] = true;
            }
        }
    }
    l
}

/// The computed positions must be exactly the fill (without relaxation) or include it.
pub fn check_pattern(z: &SelectedInverse, m: &Mat, relaxed: bool) {
    let p = z.symbolic().perm();
    let l = fill(m, p);
    let mut nnz = 0;
    for i in 0..m.n {
        for j in 0..=i {
            let have = z.get(p[i] as usize, p[j] as usize).is_some();
            assert!(if relaxed { have || !l[i][j] } else { have == l[i][j] }, "pattern at ({i},{j})");
            nnz += l[i][j] as usize;
        }
    }
    assert_eq!(z.symbolic().nnz_l(), nnz);
}

pub fn eager_relax() -> Relax {
    Relax { enabled: true, cols: [4, 32, 128], zeros: [0.9, 0.7, 0.5] }
}

pub fn given(rng: &mut Rng, n: usize) -> Ordering {
    Ordering::Given(rng.perm(n).iter().map(|&p| p as u32).collect())
}

/// A few very different configurations.
pub fn configurations(n: usize, rng: &mut Rng) -> Vec<Options> {
    let o = |ordering, relax, method, kernel, threads| Options { ordering, relax, method, kernel, threads };
    vec![
        Options::default(),
        o(Ordering::Amd, Relax::none(), Method::Ldlt, Kernel::Gather, 1),
        o(Ordering::Natural, Relax::none(), Method::Auto, Kernel::Scalar, 1),
        o(Ordering::Natural, eager_relax(), Method::Ldlt, Kernel::BlockInPlace, 2),
        o(given(rng, n), Relax::default(), Method::Auto, Kernel::BlockInPlace, 4),
        o(given(rng, n), Relax::none(), Method::Ldlt, Kernel::Auto, 3),
    ]
}

/// Must succeed and be accurate, with every one of `configurations`. The one exception:
/// LDL' promises an error below 1e-8, so it may refuse a matrix when eps * cond is larger.
pub fn check_reliable(name: &str, m: &Mat, spd: bool, rng: &mut Rng) {
    let (a, want) = (m.sym(), Oracle::new(m));
    for o in configurations(m.n, rng) {
        let z = match selected_inverse(&a, &o) {
            Err(Error::Unstable(_)) if o.method == Method::Ldlt && EPS * want.cond > 1e-8 => continue,
            r => r.unwrap_or_else(|e| panic!("{name} n={} cond {:.1e} {o:?}: {e}", m.n, want.cond)),
        };
        let e = want.error(&z, &a, Judge::Tight);
        assert!(e <= 1.0, "{name} n={} {o:?}: {e} times the tolerance", m.n);
        let d = (z.log_abs_det() - want.log_abs_det).abs();
        assert!(d <= 1e-12 * want.cond.max(m.n as f64), "{name}: log determinant off by {d}");
        check_pattern(&z, m, o.relax.enabled);
        if spd {
            assert!(z.diag().iter().all(|&d| d > 0.0), "{name}: negative variance");
        }
    }
    tally(1);
}

/// May be refused, but must not be silently wrong. Returns (accepted, refused) runs.
pub fn check_honest(name: &str, m: &Mat, rng: &mut Rng) -> (usize, usize) {
    let a = m.sym();
    let want = oracle(m);
    let mut count = (0, 0);
    for o in configurations(m.n, rng) {
        match (selected_inverse(&a, &o), &want) {
            (Ok(z), Some(want)) => {
                let e = want.error(&z, &a, Judge::Documented);
                assert!(e <= 1.0, "{name} n={} cond {:.1e} {o:?}: silently wrong, {e} times the tolerance\n{:?}", m.n, want.cond, m.t);
                count.0 += 1;
            }
            (Ok(_), None) => panic!("{name} {o:?}: result for a singular matrix\n{:?}", m.t),
            (Err(Error::Unstable(_) | Error::SingularPivot(_) | Error::NumericallySingular(_)), _) => count.1 += 1,
            (Err(e), _) => panic!("{name} {o:?}: unexpected error {e}"),
        }
    }
    tally(1);
    count
}

static MATRICES: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
/// Matrices checked so far in this test binary (printed with --nocapture).
pub fn tally(k: usize) {
    MATRICES.fetch_add(k, std::sync::atomic::Ordering::Relaxed);
}
pub fn report() {
    println!("matrices so far: {}", MATRICES.load(std::sync::atomic::Ordering::Relaxed));
}
