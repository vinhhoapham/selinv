//! Test-problem generators (dependency-free, deterministic).

use crate::SymCsc;

/// Small xorshift generator so test matrices are reproducible everywhere.
pub struct Rng(u64);
impl Rng {
    pub fn new(seed: u64) -> Self {
        Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1)
    }
    pub fn next_u64(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    pub fn unit(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
    pub fn below(&mut self, n: usize) -> usize {
        (self.next_u64() % n as u64) as usize
    }
}

/// 5-point Laplacian on an nx x ny grid plus `shift` on the diagonal.
pub fn laplace2d(nx: usize, ny: usize, shift: f64) -> SymCsc {
    laplace3d(nx, ny, 1, shift)
}

/// 7-point Laplacian (Dirichlet) on an nx x ny x nz grid plus `shift`.
pub fn laplace3d(nx: usize, ny: usize, nz: usize, shift: f64) -> SymCsc {
    let id = |x, y, z| (x + nx * (y + ny * z)) as u32;
    let diag = 2.0 * [nx, ny, nz].iter().filter(|&&d| d > 1).count().max(1) as f64 + shift;
    let mut t = Vec::with_capacity(4 * nx * ny * nz);
    for z in 0..nz {
        for y in 0..ny {
            for x in 0..nx {
                let c = id(x, y, z);
                t.push((c, c, diag));
                if x + 1 < nx {
                    t.push((id(x + 1, y, z), c, -1.0));
                }
                if y + 1 < ny {
                    t.push((id(x, y + 1, z), c, -1.0));
                }
                if z + 1 < nz {
                    t.push((id(x, y, z + 1), c, -1.0));
                }
            }
        }
    }
    SymCsc::from_lower_triplets(nx * ny * nz, &t)
}

/// Precision matrix of a Matern(nu=1) SPDE field on a grid, Q = (kappa^2 I + G)^2.
/// The 13-point stencil is the typical workload of INLA-style latent Gaussian models.
pub fn spde2d(nx: usize, ny: usize, kappa2: f64) -> SymCsc {
    let n = nx * ny;
    let k = |c: usize| -> Vec<(usize, f64)> {
        let (x, y) = (c % nx, c / nx);
        let mut v = Vec::with_capacity(5);
        if x > 0 {
            v.push((c - 1, -1.0));
        }
        if x + 1 < nx {
            v.push((c + 1, -1.0));
        }
        if y > 0 {
            v.push((c - nx, -1.0));
        }
        if y + 1 < ny {
            v.push((c + nx, -1.0));
        }
        v.push((c, kappa2 + v.len() as f64));
        v
    };
    let mut t = Vec::with_capacity(8 * n);
    for c in 0..n {
        for (m, a) in k(c) {
            for (r, b) in k(m) {
                if r >= c {
                    t.push((r as u32, c as u32, a * b));
                }
            }
        }
    }
    SymCsc::from_lower_triplets(n, &t)
}

/// Vector-valued 27-point stencil with `dof` unknowns per node: mimics 3D solid
/// FEM matrices (shipsec1, pwtk), which have large supernodes.
pub fn fem3d(nx: usize, ny: usize, nz: usize, dof: usize, seed: u64) -> SymCsc {
    let mut rng = Rng::new(seed);
    let n = nx * ny * nz * dof;
    let mut t = Vec::new();
    let mut rowsum = vec![0.0; n];
    for z in 0..nz {
        for y in 0..ny {
            for x in 0..nx {
                let c = x + nx * (y + ny * z);
                for (dx, dy, dz) in (0..27).map(|q| (q % 3, (q / 3) % 3, q / 9)) {
                    let (a, b, e) = (x + dx, y + dy, z + dz);
                    if a < 1 || b < 1 || e < 1 || a > nx || b > ny || e > nz {
                        continue;
                    }
                    let m = (a - 1) + nx * ((b - 1) + ny * (e - 1));
                    if m < c {
                        continue;
                    }
                    for p in 0..dof {
                        for q in 0..dof {
                            let (i, j) = (m * dof + p, c * dof + q);
                            if i > j {
                                let v = -rng.unit();
                                t.push((i as u32, j as u32, v));
                                rowsum[i] += v.abs();
                                rowsum[j] += v.abs();
                            }
                        }
                    }
                }
            }
        }
    }
    for (i, s) in rowsum.iter().enumerate() {
        t.push((i as u32, i as u32, s * 1.01 + 0.01));
    }
    SymCsc::from_lower_triplets(n, &t)
}

/// Random symmetric pattern with about `per_row` off-diagonals per row.
/// `dominance` > 1 gives a diagonally dominant SPD matrix; with
/// `indefinite`, diagonal signs alternate at random.
pub fn random(n: usize, per_row: f64, dominance: f64, indefinite: bool, seed: u64) -> SymCsc {
    let mut rng = Rng::new(seed);
    let m = (n as f64 * per_row / 2.0) as usize;
    let mut t = Vec::with_capacity(m + n);
    let mut rowsum = vec![0.0; n];
    for _ in 0..m {
        let (i, j) = (rng.below(n), rng.below(n));
        if i != j {
            let v = 2.0 * rng.unit() - 1.0;
            t.push((i.max(j) as u32, i.min(j) as u32, v));
            rowsum[i] += v.abs();
            rowsum[j] += v.abs();
        }
    }
    for (i, s) in rowsum.iter().enumerate() {
        let sign = if indefinite && rng.unit() < 0.5 { -1.0 } else { 1.0 };
        t.push((i as u32, i as u32, sign * (s * dominance + 0.1)));
    }
    SymCsc::from_lower_triplets(n, &t)
}

/// Precision matrix of a tree-structured model: node k's parent is k / arity.
/// `arity` 1 gives a chain (AR(1) process).
pub fn tree(n: usize, arity: usize) -> SymCsc {
    let mut t = Vec::with_capacity(2 * n);
    for k in 0..n {
        t.push((k as u32, k as u32, 2.0 + arity as f64));
        if k > 0 {
            let p = if arity <= 1 { k - 1 } else { (k - 1) / arity };
            t.push((k as u32, p as u32, -0.9));
        }
    }
    SymCsc::from_lower_triplets(n, &t)
}
