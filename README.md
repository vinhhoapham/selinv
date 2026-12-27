# selinv

Selected inversion of sparse symmetric matrices in Rust, with an R package. Given
a sparse symmetric `A`, it computes the entries of `inv(A)` on the sparsity pattern
of its Cholesky (or LDL') factor, which includes the whole diagonal, without
forming the dense inverse. A typical use is marginal variances from a sparse
precision matrix.

The method is the supernodal algorithm of Lin, Yang, Meza, Lu, Ying and E,
*SelInv*, ACM TOMS 37(4):40, 2011. `method = "selinv2011"` follows the authors' original program step by
step, and `method = "leftlooking"` the parallel version of Jacquelin et al. (arXiv:1604.02528, 2016); the
default is usually faster than both. Use `threads = ` for several cores.

It runs on macOS, Linux and Windows (64-bit). On a Mac the dense kernels come from Apple's
Accelerate; everywhere else they are pure Rust, so no BLAS or other library is needed.

## Use

```r
library(selinv)
v <- sparse_inv_diag(Q)              # diag(solve(Q))
Z <- sparse_inv(Q)                   # all computed entries, a dsCMatrix
Z <- sparse_inv(Q, pattern = "A")    # only the positions stored in Q
sparse_inv_at(Q, i, j)               # any positions you choose, in your order
```

Positions missing from `Z` were not computed; they are not zeros of the inverse. Use
`sparse_inv_at()` for specific entries: it validates all positions first and computes every one.

```rust
use selinv::{gen, selected_inverse, Options};
let a = gen::laplace2d(100, 100, 0.1);
let z = selected_inverse(&a, &Options::default())?;
let d = z.diag();
```

| Task | Command |
|---|---|
| Rust tests | `cargo test --release` |
| R tests | `R CMD build r/selinv`, then `R CMD check --no-manual` on the tarball |
| Install the R package | `R CMD INSTALL r/selinv` (needs Rust 1.80 or later, no internet) |
| Copy core changes into the R package | `tools/sync-r.sh` |
| Benchmarks | `bench/run-all.sh` (25 minutes), `Rscript bench/scaling/run.R` (two hours) |

## Is it faster?

Time to get the entries of the inverse, each package on one core or on several, whichever was faster. Under each kind of matrix is its number of rows.

<!-- table: comparison -->

| Package | Chain<br>1,000,000 | Nested effects<br>1,000,000 | 2D grid<br>1,000,000 | 2D SPDE<br>1,000,000 | 3D grid<br>97,000 | Crossed effects<br>100,000 | Irregular mesh<br>140,000 | Typical time<br>vs. selinv |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| **selinv** | **155 ms** | **216 ms** | **730 ms** | **2.5 s** | **1.3 s** | **890 ms** | **408 ms** | 1x |
| selinv, portable build | **153 ms** | **217 ms** | 861 ms | 3.1 s | 2.1 s | 1.2 s | 505 ms | 1.1x |
| TMB | 339 ms | 361 ms | 2.4 s | 14 s | 1.7 s | 2.4 s | 1.4 s | 2.0x |
| mgcv | **159 ms** | **213 ms** | 14 s | > 60 s | 31 s | 32 s | 5.4 s | 11x |
| sparseinv | 255 ms | 460 ms | 54 s | > 60 s | > 60 s | > 60 s | 31 s | 50x |
| LMMsolver | 312 ms | > 60 s | 4.6 s | 25 s | 26 s | > 60 s | 3.2 s | 12x |
| INLA | 3.5 s | 5.0 s | 13 s | 46 s | 15 s | 30 s | 5.1 s | 20x |
| Matrix, `solve(Q)` | too big | too big | too big | too big | too big | too big | too big | mostly fails |
| Dense inverse | too big | too big | too big | too big | too big | too big | too big | mostly fails |

<!-- end -->

**Bold**: fastest, or within 5% of it. "> 60 s": stopped. "Too big": would need more than 10 GB. "Typical": the median
over 30 matrices with 10,000 to 1,000,000 rows. Apple M5, 16 GB; the portable build is what Linux and Windows get, here run on the same Mac.

* **selinv is fastest, or within 5% of it, on 26 of those 30 matrices.** On the other four, time series, trends, nested effects and
  splines, mgcv is 5 to 17% faster.
* **TMB is the closest overall** and typically takes twice as long.
* **On a nearly full matrix or factor, a dense inverse is better**: `chol2inv(chol(Q))`.

**[docs/PERFORMANCE.md](docs/PERFORMANCE.md)** has all 51 matrices, one core against several, the diagonal alone, memory, and how it
was measured. [docs/SCENARIOS.md](docs/SCENARIOS.md) gives the formula of every scenario, and [docs/METHODS.md](docs/METHODS.md) surveys the methods that exist.

![Time against n for five kinds of sparse matrix](docs/figures/scaling-n.png)

The rest of this section is a closer comparison with TMB and with other algorithms.

Measured on an Apple M5 (macOS 27.3, R 4.6.0) following a protocol drawn from the
benchmarking literature: [bench/METHODOLOGY.md](bench/METHODOLOGY.md). Each R problem ran in
10 fresh processes in random order; a method counts as faster only if the 95% interval of the
time ratio excludes 1 and the difference exceeds 5%. Full tables:
[bench/results/compare.md](bench/results/compare.md).

### Against TMB, the closest competitor

21 problems (grids, SPDE and mesh precisions, mixed models, time series, four based on real
data), one thread, the same Accelerate BLAS, the same output from both packages:

| Task | selinv faster | TMB faster | Tie | Average time, selinv / TMB |
|---|---|---|---|---|
| All computed entries | **17** | 3 | 1 | 5.3 / 6.9 ms |
| Diagonal only | **14** | 5 | 2 | 4.7 / 5.3 ms |
| New values, known pattern | **18** | 1 | 2 | 4.3 / 5.5 ms |
| Numerical kernels alone | 7 | **9** | 5 | 4.2 / 4.2 ms |

(Average = shifted geometric mean, shift 1 ms.) Some of the problems, all computed entries:

| Problem | n | selinv, ms | TMB, ms | TMB / selinv [95% interval] |
|---|---|---|---|---|
| 3D grid | 15,625 | 52 | 113 | 2.16 [2.15, 2.20] |
| 2D grid | 90,000 | 72 | 137 | 1.89 [1.84, 1.98] |
| Irregular mesh (SPDE) | 39,494 | 117 | 206 | 1.77 [1.70, 1.91] |
| Mixed model | 5,040 | 9.7 | 13 | 1.36 [1.34, 1.37] |
| US counties graph | 3,111 | 2.6 | 3.2 | 1.22 [1.21, 1.23] |
| Crossed random effects | 5,250 | 19 | 18 | 0.95 [0.93, 0.97] |
| Dense-ish | 1,000 | 14 | 9.7 | 0.70 [0.67, 0.71] |

* **The kernels are about equal.** selinv's lead comes from the steps around them: ordering,
  building the result in the original order, and conversion.
* **TMB is better** for dense-ish matrices (1.4-1.8x) and slightly for crossed random effects,
  unless the ordering is reused, where selinv leads.
* **On the BLAS that CRAN R ships with,** selinv wins 20 of 21, by up to 14x. That is mostly
  the BLAS: selinv always uses Accelerate, TMB uses whatever R uses.
* **INLA** needs about 0.2 s per call to start its external program. Even on the largest
  problems it took 10-13x as long as selinv. **sparseinv** and **mgcv** took 21-127x as long on
  the three largest problems.

### Requested entries

`sparse_inv_at()` against TMB with the same positions added by hand, ms:

| Problem | Request | selinv | TMB | Plain column solves |
|---|---|---|---|---|
| 2D grid, n = 40,000 | 5,000 stored positions | **23** | 83 | |
| 2D grid, n = 40,000 | 1,000 random pairs | **69** | 197 | |
| 2D grid, n = 40,000 | one full column | 27 | 86 | **16** |
| 3D grid, n = 8,000 | 1,000 random pairs | **47** | 100 | |
| Crossed effects, n = 5,250 | 10 random pairs | 19 | 19 | **16** |

For one column or a handful of pairs, `Matrix::solve()` is the better tool. This table comes
from a simpler script (`bench/entries.R`: one process, median of three calls).

### Against other algorithms, in Rust

One thread, same ordering, ms as factorization + inversion. "Column by column" is the
Takahashi recurrence (Algorithm 2 of the paper); "direct" is the paper's baseline, one
triangular solve per column, extrapolated from a sample of columns.

| Problem | n | selinv | Column by column | Speedup, total | Direct, inversion only |
|---|---|---|---|---|---|
| 2D grid | 90,000 | 16 + 23 | 108 + 338 | 12x | 10,000 |
| 2D grid | 1,000,000 | 239 + 353 | 3,730 + 15,000 | 32x | 1,280,000 |
| SPDE | 90,000 | 51 + 79 | 867 + 2,990 | 30x | 48,000 |
| 3D grid | 32,768 | 45 + 88 | 1,690 + 4,580 | 47x | 34,900 |
| 3D FEM-like | 12,288 | 34 + 67 | 1,300 + 3,560 | 48x | 12,200 |
| Chain | 300,000 | 6.9 + 4.5 | 6 + 3.6 | 0.8x | 195,000 |
| Tree | 300,000 | 6.9 + 4.8 | 6.1 + 4.2 | 0.9x | 39 |
| Random graph | 20,000 | 43 + 84 | 1,550 + 2,460 | 32x | 24,000 |

* **Much of this is hardware.** An audit attributed about 4-5.5x to the supernodal layout and
  fewer operations, and the rest to dense products on Apple's matrix unit. Expect less on
  other CPUs.
* **A departure from the paper.** Copying `inv(A)[S,S]` into one buffer and doing a single
  product is 1.8-5.1x faster here than the paper's in-place Algorithm 4 on grid, FEM and
  random problems, and equal on chains and trees.
* **Threads:** 4 threads give 2.3-2.6x on larger 2D problems and 1.4-1.9x on 3D, FEM and random ones.
  More threads, which mix fast and efficiency cores, usually add little. This is factorization and inversion alone; a
  whole call from R gains less, because the ordering runs on one core.

### What this does not show

One machine. None of the paper's own matrices were run, so ratios do not compare with its
tables. The baselines in Rust were written for this project.

## Accuracy and limits

* **Tests:** 80 Rust tests over about 10,000 matrices in 23 structural families, and about
  2,700 R checks: every matrix class, statistical models with known answers, real data, and
  agreement with TMB, sparseinv, mgcv and nlme. In the comparison with TMB every method agrees with
  independent refined solves to 5e-12 or better, selinv to 7e-13.
* **Positive definite matrices** showed no failure in millions of fuzz runs; errors stay within
  a small multiple of machine precision times the condition number.
* **Indefinite matrices** use LDL' with pivoting inside supernodes only, as in the paper. A tiny
  pivot can then ruin the result, so it is checked: by a test solve, and by recomputing the
  columns where error growth looks possible. Doubtful results are errors. In the last 362,000
  fuzz runs no error above 1e-6 went unnoticed for condition numbers below 1e10. This is strong
  evidence, not a proof.
* The price is that some valid indefinite problems are refused: many saddle-point (KKT)
  matrices, and some Helmholtz-type grids.
* A factor larger than physical memory is an error. Ctrl-C works, but waits for the
  dense operation in progress (seconds on very large problems).
* Real matrices only; the paper also covers complex symmetric ones.
* Tests run on macOS, Linux (x86 and ARM) and Windows; on macOS before 13.3 the pure-Rust kernels
  are used automatically, and `SELINV_PORTABLE=1` selects them on any Mac.
* `R CMD check` gives one warning: Rust's standard library contains a call to `abort`.

## Layout

| Path | Content |
|---|---|
| `src/symbolic.rs` | elimination tree, supernodes, choice of the ordering |
| `src/mmd.rs`, `src/nd.rs` | orderings: multiple minimum degree, nested dissection |
| `src/numeric.rs` | left-looking Cholesky and LDL', stability checks |
| `src/inverse.rs` | selected inversion, Algorithms 3 and 4 |
| `src/leftlooking.rs` | the task-parallel inversion of Jacquelin et al. |
| `src/entries.rs` | entries at requested positions |
| `src/sched.rs` | parallel tree traversal |
| `src/dense/` | dense kernels: Accelerate and pure Rust |
| `src/baseline.rs` | methods to compare with |
| `tests/` | Rust tests |
| `r/selinv/` | R package (contains a copy of `src/`) |
| `bench/` | benchmark scripts and results |
| `docs/` | performance page, survey of methods |

## Licence

MIT, see [LICENSE](LICENSE).
