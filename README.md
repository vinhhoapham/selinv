# selinv

Selected inversion of sparse symmetric matrices in Rust, with an R package. Given
a sparse symmetric `A`, it computes the entries of `inv(A)` on the sparsity pattern
of its Cholesky (or LDL') factor, which includes the whole diagonal, without
forming the dense inverse. A typical use is marginal variances from a sparse
precision matrix.

The method is the supernodal algorithm of Lin, Yang, Meza, Lu, Ying and E,
*SelInv*, ACM TOMS 37(4):40, 2011.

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
| Benchmarks | `bench/run-all.sh` (30 minutes), `Rscript bench/scaling/run.R` (over an hour) |

## Is it faster?

**See [docs/PERFORMANCE.md](docs/PERFORMANCE.md)** for ten methods compared as n grows from 100 to
1,000,000 and as the share of nonzeros grows, and [docs/METHODS.md](docs/METHODS.md) for a survey
of the methods that exist. In short: at n = 1,000,000 with a few nonzeros per row (chains, random
effects, 2D problems) selinv takes 0.2 to 3.4 s, and TMB, the closest overall, 1.7 to 3.6 times as
long. When the factor fills up, as for random patterns with a few percent nonzeros, a dense inverse
is better. Large 3D problems benefit from a better elimination order than the built-in one.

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
| All computed entries | **17** | 3 | 1 | 5.4 / 7.1 ms |
| Diagonal only | **14** | 5 | 2 | 4.7 / 5.4 ms |
| New values, known pattern | **18** | 1 | 2 | 4.3 / 5.5 ms |
| Numerical kernels alone | 6 | **9** | 6 | 4.2 / 4.2 ms |

(Average = shifted geometric mean, shift 1 ms.) Some of the problems, all computed entries:

| Problem | n | selinv, ms | TMB, ms | TMB / selinv [95% interval] |
|---|---|---|---|---|
| 3D grid | 15,625 | 53 | 117 | 2.19 [2.17, 2.21] |
| 2D grid | 90,000 | 72 | 140 | 1.95 [1.91, 2.04] |
| Irregular mesh (SPDE) | 39,494 | 117 | 203 | 1.74 [1.67, 1.80] |
| Mixed model | 5,040 | 10 | 14 | 1.35 [1.33, 1.37] |
| US counties graph | 3,111 | 2.7 | 3.2 | 1.21 [1.21, 1.23] |
| Crossed random effects | 5,250 | 20 | 18 | 0.92 [0.91, 0.94] |
| Dense-ish | 1,000 | 14 | 10 | 0.69 [0.68, 0.70] |

* **The kernels are about equal.** selinv's lead comes from the steps around them: ordering,
  building the result in the original order, and conversion.
* **TMB is better** for dense-ish matrices (1.4-1.8x) and slightly for crossed random effects,
  unless the ordering is reused, where selinv leads.
* **On the BLAS that CRAN R ships with,** selinv wins 19 of 21, by up to 13x. That is mostly
  the BLAS: selinv always uses Accelerate, TMB uses whatever R uses.
* **INLA** needs about 0.2 s per call to start its external program. Even on the largest
  problems it took 11-13x as long as selinv. **sparseinv** and **mgcv** took 21-130x as long on
  the three largest problems.

### Requested entries

`sparse_inv_at()` against TMB with the same positions added by hand, ms:

| Problem | Request | selinv | TMB | Plain column solves |
|---|---|---|---|---|
| 2D grid, n = 40,000 | 5,000 stored positions | **23** | 84 | |
| 2D grid, n = 40,000 | 1,000 random pairs | **70** | 203 | |
| 2D grid, n = 40,000 | one full column | 27 | 87 | **16** |
| 3D grid, n = 8,000 | 1,000 random pairs | **49** | 103 | |
| Crossed effects, n = 5,250 | 10 random pairs | 21 | 19 | **17** |

For one column or a handful of pairs, `Matrix::solve()` is the better tool. This table comes
from a simpler script (`bench/entries.R`: one process, median of three calls).

### Against other algorithms, in Rust

One thread, same ordering, ms as factorization + inversion. "Column by column" is the
Takahashi recurrence (Algorithm 2 of the paper); "direct" is the paper's baseline, one
triangular solve per column, extrapolated from a sample of columns.

| Problem | n | selinv | Column by column | Speedup, total | Direct, inversion only |
|---|---|---|---|---|---|
| 2D grid | 90,000 | 15 + 23 | 116 + 357 | 13x | 11,000 |
| 2D grid | 1,000,000 | 224 + 356 | 3,980 + 15,500 | 34x | 1,420,000 |
| SPDE | 90,000 | 47 + 77 | 910 + 3,150 | 33x | 51,100 |
| 3D grid | 32,768 | 46 + 93 | 1,800 + 4,780 | 47x | 34,100 |
| 3D FEM-like | 12,288 | 35 + 69 | 1,300 + 3,600 | 47x | 11,200 |
| Chain | 300,000 | 6.1 + 4.7 | 6.8 + 5 | 1.1x | 202,000 |
| Tree | 300,000 | 6.1 + 5 | 5.4 + 3.1 | 0.8x | 36 |
| Random graph | 20,000 | 43 + 84 | 1,500 + 2,390 | 31x | 25,400 |

* **Much of this is hardware.** An audit attributed about 4-5.5x to the supernodal layout and
  fewer operations, and the rest to dense products on Apple's matrix unit. Expect less on
  other CPUs.
* **A departure from the paper.** Copying `inv(A)[S,S]` into one buffer and doing a single
  product is 1.7-5.4x faster here than the paper's in-place Algorithm 4 on grid, FEM and
  random problems, and equal on chains and trees.
* **Threads:** 4 threads give 2.2-2.7x on larger 2D problems and 1.3-1.7x on 3D and FEM.
  8 threads, which mixes fast and efficiency cores, add little.

### What this does not show

One machine. None of the paper's own matrices were run, so ratios do not compare with its
tables. The baselines in Rust were written for this project.

## Accuracy and limits

* **Tests:** 73 Rust tests over about 10,000 matrices in 23 structural families, and about
  2,650 R checks: every matrix class, statistical models with known answers, real data, and
  agreement with TMB, sparseinv, mgcv and nlme. In the benchmark every method agrees with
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
| `src/symbolic.rs` | ordering, elimination tree, supernodes |
| `src/numeric.rs` | left-looking Cholesky and LDL', stability checks |
| `src/inverse.rs` | selected inversion, Algorithms 3 and 4 |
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
