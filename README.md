# selinv

**Fast entries of the inverse of a large sparse symmetric matrix, for R and Rust.**

[![tests](https://github.com/vinhhoapham/selinv/actions/workflows/ci.yml/badge.svg)](https://github.com/vinhhoapham/selinv/actions/workflows/ci.yml)

The inverse of a sparse matrix is almost always full: for a million rows it would need 8 terabytes. Usually only a
few of its entries matter, for example the marginal variances of a Gaussian model with precision matrix $`Q`$:

```math
x \sim \mathcal N(\mu,\, Q^{-1}), \qquad \operatorname{Var}(x_i) = (Q^{-1})_{ii}, \qquad \operatorname{Cov}(x_i, x_j) = (Q^{-1})_{ij} .
```

selinv computes the diagonal, and every entry on the pattern of the Cholesky factor, exactly up to rounding and without forming the rest. This is
called *selected inversion*. On a grid with a million unknowns it takes 1.1 seconds on one core of an Apple M5, or 0.7 with ten.

The algorithm is not ours. It is **SelInv** by Lin Lin, Chao Yang, Juan Meza, Jianfeng Lu, Lexing Ying and Weinan E (2011), written anew in
Rust with several changes. See [Where this comes from](#where-this-comes-from).

* [Install](#install)
* [Use it in R](#use-it-in-r) and [in Rust](#use-it-in-rust)
* [Benchmark](#benchmark): against TMB, INLA, mgcv, sparseinv, LMMsolver, excursions and Matrix
* [How it works](#how-it-works)
* [Where this comes from](#where-this-comes-from)
* [Accuracy and limits](#accuracy-and-limits)

## Install

You need R 4.1 or later, and **Rust 1.80 or later**, because the package is compiled on your computer.

**1. Install Rust** from [rustup.rs](https://rustup.rs), and the usual tools for building R packages:

| System | Also needed |
|---|---|
| macOS | Apple's command line tools: `xcode-select --install` |
| Windows (64-bit) | [Rtools](https://cran.r-project.org/bin/windows/Rtools/) for your version of R, then `rustup target add x86_64-pc-windows-gnu` |
| Linux | a C compiler and R's development files, for example `sudo apt install build-essential r-base-dev` |

**2. Install the package**, in R:

```r
install.packages("remotes")
remotes::install_github("vinhhoapham/selinv", subdir = "r/selinv")
```

**3. Check it:**

```r
library(selinv)
selinv_backend()
```

On a Mac this mentions Apple's Accelerate library, elsewhere it says "portable". Both give the same results up to rounding.
No other library is needed, and the Rust libraries that selinv uses are included, so compiling needs no internet.

<details>
<summary>Other ways to install, and what to do if it fails</summary>

* **From a copy of the repository:** `git clone https://github.com/vinhhoapham/selinv`, then `R CMD INSTALL selinv/r/selinv`.
* **"cargo was not found":** open a new terminal and restart R after installing Rust. The installer also looks in `~/.cargo/bin`.
* **"this Rust is too old":** run `rustup update`.
* **"the Rust target ... is missing"** on Windows: run the `rustup target add` command it prints.
* **Pure-Rust version on a Mac:** `SELINV_PORTABLE=1 R CMD INSTALL selinv/r/selinv`. Macs before macOS 13.3 get it automatically.

</details>

## Use it in R

| Function | Returns |
|---|---|
| `sparse_inv_diag(Q)` | `diag(solve(Q))`, a numeric vector |
| `sparse_inv(Q)` | all computed entries, a sparse symmetric matrix (`dsCMatrix`) |
| `sparse_inv(Q, pattern = "A")` | only the positions stored in `Q`, and the diagonal |
| `sparse_inv_at(Q, i, j)` | the entries at any positions you choose, in your order |

`Q` can be any symmetric matrix from the Matrix package, or an ordinary R matrix.

### Marginal variances of a spatial field

```r
library(Matrix)
library(selinv)

# A 300 x 300 grid: each cell depends on its four neighbours
m <- 300
D <- bandSparse(m, k = 0:1, diagonals = list(rep(2, m), rep(-1, m - 1)), symmetric = TRUE)
Q <- kronecker(D, Diagonal(m)) + kronecker(Diagonal(m), D) + 0.1 * Diagonal(m^2)
dim(Q)
#> [1] 90000 90000

v <- sparse_inv_diag(Q)           # the 90,000 marginal variances
summary(as.numeric(v))
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max.
#>  0.2900  0.4544  0.4544  0.4516  0.4544  0.4544

Z <- sparse_inv(Q)                # all computed entries
Z[1, 2]                           # covariance of two neighbours
#> [1] 0.09452781
attr(Z, "log_abs_det")            # log-determinant of Q
#> [1] 109889.1

sparse_inv_at(Q, c(1, 1), c(2, 20))  # any entries, in your order
#> [1] 9.452781e-02 3.935069e-06
```

> **Positions missing from `Z` were not computed. They are not zeros of the inverse.** Use `sparse_inv_at()` for specific entries.

### A mixed model

Standard errors of the predicted random effects of $`y = \mu + Z u + \varepsilon`$, from the matrix of the mixed model equations:

```r
library(Matrix)
library(selinv)
set.seed(1)
subject <- gl(1000, 5)                              # 1,000 subjects, 5 measurements each
Z <- t(fac2sparse(subject))                         # which measurement belongs to whom
X <- cbind(1, rep(1:5, 1000))                       # intercept and time
s2_u <- 2; s2_e <- 1                                # variances, taken as known here

M <- forceSymmetric(rbind(
  cbind(crossprod(X) / s2_e,      crossprod(X, Z) / s2_e),
  cbind(crossprod(Z, X) / s2_e,   crossprod(Z) / s2_e + Diagonal(1000) / s2_u)))

se <- sqrt(as.numeric(sparse_inv_diag(M)))
se[1:2]                                             # intercept and slope
#> [1] 0.05567764 0.01000000
se[3]                                               # random effect of the first subject
#> [1] 0.4285281
```

### Options

| Option | Meaning |
|---|---|
| `threads = 4` | use several cores. This helps on large 2D and 3D problems, and little or not at all on chains. The default is 1 |
| `perm = p` | your own order of the rows. By default selinv chooses one that keeps the factor sparse |
| `method = "auto"` | Cholesky, or LDLᵀ if the matrix is not positive definite |
| `method = "selinv2011"` | the steps of the original SelInv program, usually slower |
| `method = "leftlooking"` | the parallel algorithm of Jacquelin et al. (2016) |

`attr(Z, "log_abs_det")` holds the log-determinant, which comes for free. See `?sparse_inv` for everything else.

### Which tool for which matrix

| Your matrix | Use |
|---|---|
| Large and sparse: grids, meshes, spatial, random effects, networks | selinv |
| Long chains, trends, nested effects, splines | selinv, mgcv or TMB, all within a factor of about two |
| Factor nearly full, for example 2,000 rows and 10% random nonzeros | the dense inverse, `chol2inv(chol(Q))` |
| One column, or a handful of entries | `Matrix::solve(Q, b)` |
| Saddle-point (KKT) systems | a solver that can pivot across the whole matrix; selinv often refuses them |

## Use it in Rust

```toml
[dependencies]
selinv = { git = "https://github.com/vinhhoapham/selinv" }
```

```rust
use selinv::{selected_inverse, Options, SymCsc};

fn main() -> Result<(), selinv::Error> {
    // The lower triangle as (row, column, value), counted from 0.
    let q = SymCsc::from_lower_triplets(3, &[(0, 0, 2.0), (1, 0, -1.0), (1, 1, 2.0), (2, 1, -1.0), (2, 2, 2.0)]);
    let z = selected_inverse(&q, &Options { threads: 4, ..Options::default() })?;
    println!("{:.2?}", z.diag());        // [0.75, 1.00, 0.75]
    println!("{:.2?}", z.get(1, 0));     // Some(0.50), or None if it was not computed
    println!("{:.4}", z.log_abs_det());  // 1.3863
    Ok(())
}
```

`selected_entries` returns entries at any positions. On a Mac, `features = ["portable"]` selects the pure-Rust kernels.

## Benchmark

Time to get the entries of the inverse in R. Each package ran on one core, and again on several if it has parallel code; the faster of the two is shown.
Under each kind of matrix is its number of rows.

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

The diagonal alone, for the packages that offer it:

<!-- table: comparison diagonal -->

| Package | Chain<br>1,000,000 | Nested effects<br>1,000,000 | 2D grid<br>1,000,000 | 2D SPDE<br>1,000,000 | 3D grid<br>97,000 | Crossed effects<br>100,000 | Irregular mesh<br>140,000 | Typical time<br>vs. selinv |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| **selinv** | **143 ms** | **197 ms** | **464 ms** | **1.4 s** | **985 ms** | **795 ms** | **247 ms** | 1x |
| TMB | 254 ms | 245 ms | 1.2 s | 6.9 s | 1.1 s | 2.0 s | 1.1 s | 1.8x |
| excursions | 185 ms | > 60 s | 18 s | > 60 s | 41 s | 22 s | 7.3 s | 30x |

<!-- end -->

**Bold**: fastest, or within 5% of it. "> 60 s": stopped. "Too big": would need more than 10 GB. "Typical": the median
over 30 matrices with 10,000 to 1,000,000 rows, where a method that did not finish counts as slower. Apple M5, 16 GB. The portable build is what Linux and Windows get, here run on the same Mac.

* **selinv is fastest, or within 5% of it, on 26 of those 30 matrices**, and on 29 of 30 for the diagonal alone.
* **mgcv is 5 to 17% faster on the other four**: time series, trends, nested effects and splines. There the factor has so few entries per
  column that a plain loop is as good as blocks. mgcv also leaves its result in its own row order, which saves it a step.
* **TMB is the closest overall** and typically takes twice as long. On the splines it is also faster than selinv (31 against 35 ms).
* **excursions returned wrong variances** on 2 of the 30 matrices, which are left out of its typical time. [The reason](docs/PERFORMANCE.md#why-excursions-looks-good-on-chains)
  is a bug that appears when the last row is not connected to any other.
* **mgcv and excursions were built specially** for this test so that they can use several cores. The usual Mac versions cannot.
* **On a nearly full matrix or factor, a dense inverse is better.**

![Time against n for five kinds of sparse matrix](docs/figures/scaling-n.png)

### Fourteen statistical models

Every formula is in [docs/SCENARIOS.md](docs/SCENARIOS.md).

<!-- table: scenarios best -->

| Scenario | n | Nonzeros | selinv | selinv portable | TMB | mgcv | sparseinv | LMMsolver | INLA |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Time series, AR(1) | 100,000 | 300K | 15 ms | 15 ms | 29 ms | **13 ms** | 23 ms | 25 ms | 425 ms |
| Smooth trend (RW2) | 100,000 | 500K | 18 ms | 18 ms | 32 ms | **17 ms** | 35 ms | 37 ms | 484 ms |
| Penalized splines | 50,000 | 1.0M | 35 ms | **26 ms** | 31 ms | 29 ms | 70 ms | 70 ms | 543 ms |
| Nested random effects | 100,002 | 682K | 21 ms | 21 ms | 31 ms | **19 ms** | 47 ms | 7.0 s | 394 ms |
| Crossed random effects | 20,000 | 399K | **71 ms** | **74 ms** | 87 ms | 314 ms | 836 ms | 987 ms | 891 ms |
| Groups + 40 fixed effects | 50,040 | 4.1M | **78 ms** | **78 ms** | 137 ms | 168 ms | 433 ms | 36 s | 748 ms |
| Animal model (pedigree) | 10,000 | 67K | **51 ms** | 71 ms | 140 ms | 1.6 s | 6.8 s | 1.3 s | 1.0 s |
| Spatial grid | 99,856 | 498K | **49 ms** | 56 ms | 177 ms | 575 ms | 2.3 s | 184 ms | 989 ms |
| Spatial mesh (SPDE) | 39,494 | 784K | **78 ms** | 90 ms | 217 ms | 1.2 s | 4.3 s | 469 ms | 1.2 s |
| Space-time | 12,500 | 442K | **125 ms** | 181 ms | 229 ms | 2.4 s | 20 s | 2.0 s | 1.5 s |
| 3D field | 27,000 | 184K | **95 ms** | 132 ms | 263 ms | 2.5 s | 13 s | 1.4 s | 1.5 s |
| Social network | 15,000 | 60K | **56 ms** | 79 ms | 182 ms | 3.0 s | 7.6 s | 2.3 s | 2.4 s |
| US counties (real) | 3,111 | 21K | 2.6 ms | **2.4 ms** | 3.2 ms | 3.7 ms | 9.1 ms | 4.1 ms | 197 ms |
| World 1-degree cells (real) | 15,260 | 127K | 12 ms | **11 ms** | 17 ms | 23 ms | 63 ms | 24 ms | 268 ms |

<!-- end -->

### When the matrix fills up

Random patterns with 2,000 rows. The factor fills up long before the matrix does, and then an ordinary dense inverse wins:

<!-- table: density best -->

| Share of nonzeros | n | Nonzeros | selinv | TMB | mgcv | LMMsolver | INLA | dense inverse |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.1% | 2,000 | 4,000 | **0.31 ms** | 0.51 ms | 0.56 ms | 0.61 ms | 187 ms | 33 ms |
| 0.2% | 2,000 | 8,000 | **1.8 ms** | 3 ms | 13 ms | 7 ms | 202 ms | 33 ms |
| 0.5% | 2,000 | 20K | **10 ms** | 24 ms | 312 ms | 269 ms | 364 ms | 31 ms |
|   2% | 2,000 | 80K | **30 ms** | 92 ms | 1.4 s | 983 ms | 888 ms | **31 ms** |
|  10% | 2,000 | 400K | 41 ms | 121 ms | 2.3 s | 741 ms | 1.2 s | **32 ms** |
|  50% | 2,000 | 2.0M | 48 ms | 63 ms | 2.3 s | 741 ms | 1.7 s | **32 ms** |
| 100% | 2,000 | 4.0M | 66 ms | 51 ms | 2.3 s | 683 ms | 1.4 s | **32 ms** |

<!-- end -->

### One core or several

selinv gains at most 1.7x from ten cores on this Mac, or 2.1x for the diagonal alone, because one core already gets about three quarters of what
Apple's matrix unit can do. The portable build gains 2.6x (median) and up to 3.4x. TMB, INLA and Matrix gain almost nothing.
[The performance page](docs/PERFORMANCE.md#one-core-or-several) has the numbers.

### What is being compared

| Package | What it is | Method used | Returns | Licence |
|---|---|---|---|---|
| **selinv** | this package | supernodal selected inversion | all computed entries, the diagonal, or any entries requested | MIT |
| [TMB](https://cran.r-project.org/package=TMB) | engine for random-effects models | supernodal inverse subset, `TMB:::solveSubset` | all computed entries, or the diagonal | GPL-2 |
| [mgcv](https://cran.r-project.org/package=mgcv) | generalized additive models | column by column, `mgcv:::isa` | all computed entries, in the factor's row order | GPL (≥ 2) |
| [sparseinv](https://cran.r-project.org/package=sparseinv) | sparse inverse subset, with C code by T. Davis | column by column (Takahashi) | all computed entries | GPL (≥ 2.1) |
| [LMMsolver](https://cran.r-project.org/package=LMMsolver) | linear mixed models | derivative of the log-determinant through the Cholesky factorization | derivatives, from which the entries follow | GPL-3 |
| [INLA](https://www.r-inla.org) | Bayesian inference for latent Gaussian models | `inla.qinv`, an external program | the entries stored in `Q` | MIT, with third-party parts |
| [excursions](https://cran.r-project.org/package=excursions) | excursion sets of random fields | column by column | the diagonal only | GPL (≥ 3) |
| [Matrix](https://cran.r-project.org/package=Matrix) | R's sparse matrix package | `solve(Q)` | the full inverse | GPL (≥ 2) |
| base R | dense linear algebra | `chol2inv(chol(Q))` | the full inverse | GPL (≥ 2) |

The functions of TMB, mgcv and LMMsolver are internal: they are parts of larger packages and not meant to be called directly. Most of these
packages do much more than selected inversion.

### Against TMB, the closest competitor

This part follows a stricter protocol, drawn from the literature on benchmarking: [bench/METHODOLOGY.md](bench/METHODOLOGY.md). Each problem ran in
10 fresh processes in random order. A method counts as faster only if the 95% interval of the time ratio excludes 1 and
the difference exceeds 5%. Full tables: [bench/results/compare.md](bench/results/compare.md).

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
* **TMB is better** for the dense-ish matrix (1.4-1.8x), whether or not the ordering is reused, and slightly better for crossed
  random effects, unless the ordering is reused.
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
| 2D grid | 90,000 | 16 + 23 | 106 + 339 | 11x | 11,100 |
| 2D grid | 1,000,000 | 226 + 366 | 4,450 + 15,300 | 33x | 1,280,000 |
| SPDE | 90,000 | 51 + 78 | 822 + 3,210 | 31x | 56,100 |
| 3D grid | 32,768 | 45 + 89 | 1,800 + 4,710 | 49x | 33,400 |
| 3D FEM-like | 12,288 | 34 + 67 | 1,280 + 3,520 | 48x | 10,600 |
| Chain | 300,000 | 7.0 + 4.3 | 7.9 + 5.5 | 1.2x | 308,000 |
| Tree | 300,000 | 6.9 + 4.8 | 6.4 + 3.8 | 0.9x | 46 |
| Random graph | 20,000 | 43 + 82 | 1,390 + 2,270 | 29x | 23,300 |

* **On chains and trees the two are about equal**, because there is nothing to gain from blocks.
* **Much of this is hardware.** By our estimate, about 4-5.5x comes from working in blocks with fewer operations, and the rest from
  Apple's matrix unit, which makes dense products very fast. Expect less on other computers.
* **A departure from the paper.** Copying $`Z_{S,S}`$ into one array and doing a single product is 1.8-5.1x faster here than the
  paper's Algorithm 4, which works in place, on grid, FEM and random problems. On chains and trees selinv uses simple loops instead.
* **Threads:** 4 threads give 2.2-2.6x on the larger 2D problems and 1.4-1.9x on 3D, FEM and random ones.
  More threads, which mix fast and slow cores, add little in most cases. This is factorization and inversion alone. A
  whole call from R gains less, because the ordering runs on one core.

### Limits of this benchmark

* **One machine.** Speed on Linux and Windows has not been measured, only that all tests pass there.
* **Not independent.** The benchmark was written together with selinv, on the computer where selinv was developed, and we chose the matrices.
* **The original SelInv program was not run**, nor were the matrices of its paper. Nothing here says that selinv is faster than the original.
* **INLA** ran with its built-in solver. With the PARDISO solver, which needs a licence, it may be faster.
* The algorithms in the last table were written for this project.

**[docs/PERFORMANCE.md](docs/PERFORMANCE.md)** has all 51 matrices, one core against several, memory, versions and how everything was measured.

### Run it yourself

```sh
bench/run-all.sh                                         # against TMB, and in Rust: 25 minutes
Rscript bench/scaling/run.R bench/results/full.csv 3     # all packages: two hours
python3 bench/scaling/build_page.py                      # tables and figures
```

The packages to compare with must be installed first. To add your own matrix, add a line to
[bench/scaling/scenarios.R](bench/scaling/scenarios.R).

## How it works

1. **Order** the rows so that the factor stays sparse: approximate minimum degree, or nested dissection where that saves much work.
2. **Factorize** $`P Q P^\top = L D L^\top`$, or by Cholesky, in blocks of columns with the same or nearly the same pattern ("supernodes").
3. **Invert backwards**, from the last block to the first. With $`C`$ the columns of a block and $`S`$ the nonzero rows below it,

```math
Z_{S,C} = -Z_{S,S}\, L_{S,C} L_{C,C}^{-1}, \qquad
Z_{C,C} = (L_{C,C} D_C L_{C,C}^\top)^{-1} - (L_{S,C} L_{C,C}^{-1})^\top Z_{S,C}, \qquad Z = (P Q P^\top)^{-1} .
```

Everything needed from $`Z_{S,S}`$ was computed in an earlier step, so the full inverse never appears. Working in blocks turns nearly all of the work into
products of dense matrices, which computers do fastest. [docs/METHODS.md](docs/METHODS.md) surveys the methods that exist.

## Where this comes from

selinv is a new implementation of published ideas. If you use it in research, **please cite the SelInv paper**:

```bibtex
@article{LinEtAl2011SelInv,
  author  = {Lin, Lin and Yang, Chao and Meza, Juan C. and Lu, Jianfeng and Ying, Lexing and E, Weinan},
  title   = {{SelInv}---An Algorithm for Selected Inversion of a Sparse Symmetric Matrix},
  journal = {ACM Transactions on Mathematical Software},
  volume  = {37}, number = {4}, articleno = {40}, year = {2011},
  doi     = {10.1145/1916461.1916464}
}
```

### The ideas

| Part of selinv | Who it comes from |
|---|---|
| The recursion that finds entries of the inverse on the pattern of the factor | K. Takahashi, J. Fagan, M.-S. Chen, *Formation of a sparse bus impedance matrix and its application to short circuit study*, 8th PICA Conference, 1973; A. M. Erisman, W. F. Tinney, *On computing certain elements of the inverse of a sparse matrix*, [CACM 18(3), 1975](https://doi.org/10.1145/360680.360704) |
| **The algorithm: the recursion on supernodes** | L. Lin, C. Yang, J. C. Meza, J. Lu, L. Ying, W. E, *SelInv*, [ACM TOMS 37(4):40, 2011](https://doi.org/10.1145/1916461.1916464). It grew out of L. Lin, J. Lu, L. Ying, R. Car, W. E, *Fast algorithm for extracting the diagonal of the inverse matrix with application to the electronic structure analysis of metallic systems*, [Commun. Math. Sci. 7(3), 2009](https://doi.org/10.4310/CMS.2009.v7.n3.a12) |
| The task-parallel version, `method = "leftlooking"` | M. Jacquelin, L. Lin, W. Jia, Y. Zhao, C. Yang, *A left-looking selected inversion algorithm and task parallelism on shared memory systems*, [arXiv:1604.02528, 2016](https://arxiv.org/abs/1604.02528) |
| Factorization in supernodes | E. G. Ng, B. W. Peyton, *Block sparse Cholesky algorithms on advanced uniprocessor computers*, [SIAM J. Sci. Comput. 14(5), 1993](https://doi.org/10.1137/0914063) |
| Minimum degree orderings | J. W. H. Liu, *Modification of the minimum-degree algorithm by multiple elimination*, [ACM TOMS 11(2), 1985](https://doi.org/10.1145/214392.214398); P. R. Amestoy, T. A. Davis, I. S. Duff, *An approximate minimum degree ordering algorithm*, [SIAM J. Matrix Anal. Appl. 17(4), 1996](https://doi.org/10.1137/S0895479894278952) |
| Nested dissection | A. George, *Nested dissection of a regular finite element mesh*, [SIAM J. Numer. Anal. 10(2), 1973](https://doi.org/10.1137/0710032); G. Karypis, V. Kumar, *A fast and high quality multilevel scheme for partitioning irregular graphs*, [SIAM J. Sci. Comput. 20(1), 1998](https://doi.org/10.1137/S1064827595287997) |
| Elimination trees and column counts | J. W. H. Liu, *The role of elimination trees in sparse factorization*, [SIAM J. Matrix Anal. Appl. 11(1), 1990](https://doi.org/10.1137/0611010); J. R. Gilbert, E. G. Ng, B. W. Peyton, *An efficient algorithm to compute row and column counts for sparse Cholesky factorization*, [SIAM J. Matrix Anal. Appl. 15(4), 1994](https://doi.org/10.1137/S0895479892236921) |
| When to merge blocks, and when to try nested dissection | Y. Chen, T. A. Davis, W. W. Hager, S. Rajamanickam, *Algorithm 887: CHOLMOD*, [ACM TOMS 35(3):22, 2008](https://doi.org/10.1145/1391989.1391995) |
| Pivoting for indefinite blocks | J. R. Bunch, L. Kaufman, *Some stable methods for calculating inertia and solving symmetric linear systems*, [Math. Comp. 31, 1977](https://doi.org/10.1090/S0025-5718-1977-0428694-0) |

### The code

* **The original program.** The authors publish SelInv as a [Fortran program](https://math.berkeley.edu/~linlin/software.html) (Lawrence Berkeley National Laboratory,
  with a BSD-style licence in its README). It contains the factorization by Esmond Ng and Barry Peyton and the ordering by Joseph Liu. We read it to
  learn how the steps fit together. No Fortran code is included here, and the original was not compiled or run.
* **selinv** was written in Rust from the papers and that reading. Most of the code, tests, benchmarks and documentation were written with
  [Claude Code](https://claude.com/claude-code), an AI assistant.
* **The indefinite blocks** of the portable build follow the LAPACK routines `DSYTF2` and `DSYTRI`.
* **Libraries used:** [amd](https://github.com/rwl/amd_order), a Rust version by Richard Lincoln of the AMD ordering by Amestoy, Davis and Duff;
  [matrixmultiply](https://github.com/bluss/matrixmultiply) for matrix products in the portable build; [rayon](https://github.com/rayon-rs/rayon) for threads;
  and Apple's Accelerate on the Mac.
* **TMB, mgcv, sparseinv, nlme and Matrix** serve as independent checks: selinv's results are compared with theirs in the tests or benchmarks.

selinv is not affiliated with, or endorsed by, the authors of SelInv or of any package named here. All notices are in [NOTICE](NOTICE).

### What is different here

* **Copying first.** $`Z_{S,S}`$ is copied into one array and multiplied once, instead of the many small products of the paper's Algorithm 4.
* **Merged blocks.** Columns with nearly the same pattern share a block, as other sparse solvers do.
* **Cholesky first**, and pivoting inside blocks when the matrix is not positive definite.
* **Choice of ordering** between approximate minimum degree and nested dissection.
* **Checks.** Unstable factorizations and matrices that are singular to working precision are errors, and a large residual gives a warning.
* **Any requested entry**, not only those on the pattern of the factor.

`method = "selinv2011"` switches the first four off.

## Accuracy and limits

* **Tests:** 80 Rust tests over about 10,000 matrices in 23 structural families, and about
  2,700 R checks: every matrix class, statistical models with known answers, real data, and
  agreement with TMB, sparseinv, mgcv and nlme. In the comparison with TMB every method agrees with
  independent refined solves to 5e-12 or better, selinv to 7e-13.
* **Positive definite matrices** showed no failure in millions of random matrices tried during development (that
  program is not in the repository). Errors stay within a small multiple of machine precision times the condition number.
* **Indefinite matrices** use LDL' with pivoting inside supernodes only. A tiny
  pivot can then ruin the result, so it is checked: by a test solve, and by recomputing the
  columns where error growth looks possible. If they fail, you get an error message. In the last 362,000 random
  matrices of that kind, no error above 1e-6 went unnoticed for condition numbers below 1e10. This is strong
  evidence, not a proof.
* **Any matrix:** if the result does not fit the matrix (residual above 1e-6), you get a warning.
* The price is that some valid indefinite problems are refused: many saddle-point (KKT)
  matrices, and some Helmholtz-type grids.
* A factor larger than physical memory is an error. Ctrl-C works, but waits for the
  dense operation in progress (seconds on very large problems).
* Real matrices only; the paper also covers complex symmetric ones.
* **Tested automatically** on GitHub: the Rust code on Linux (x86 and ARM) and Windows, the R package on Linux and Windows, and on
  macOS for pull requests and the main branch.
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

MIT, see [LICENSE](LICENSE). Notices for the software it builds on are in [NOTICE](NOTICE), and the bundled Rust packages are listed in
[r/selinv/inst/COPYRIGHTS](r/selinv/inst/COPYRIGHTS). Versions of this repository up to commit `0a1c752` contained parts modelled closely on
SuiteSparse and should be treated as GPL-2.0-or-later. These parts have been replaced.
