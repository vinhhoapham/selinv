# Performance

How long does it take to get entries of the inverse of a sparse symmetric matrix, and how does
that change as the matrix grows or fills up? This page compares selinv with nine other
methods run from R. For a survey of many more, see [METHODS.md](METHODS.md).

**In short**

* **Large and sparse is where selinv is strongest.** At n = 1,000,000 with 3 to 13 nonzeros per row
  (chains, random effects, 2D problems) it takes 0.2 to 3.4 s. TMB, the closest overall, takes 1.7 to
  3.6 times as long (the 3.6 is a single run near the memory limit), INLA 12 to 24 times. Several
  others were stopped after 90 s.
* **Computing the whole inverse is only possible for small n.** At n = 10,000 it already takes 0.6 to
  4 s; at 100,000 it would need 160 GB.
* **selinv is not always the fastest.** On chains, mgcv and excursions are up to 1.3x faster. For a random
  pattern with 2% nonzeros or more at n = 2,000, a plain dense inverse wins. On the largest 3D grid
  TMB nearly draws level, see [3D problems](#3d-problems).

![Time against n for five kinds of sparse matrix](figures/scaling-n.png)

## How to read the tables

Times are milliseconds unless marked "s", from the sparse matrix to the result, one thread
except where stated. "Share of all entries" is the number of nonzeros divided by n².
**Bold**: fastest exact method, and any within 5% of it. "> 60 s": stopped after 90 s including
set-up. "memory": would need more than 10 GB. "–": not tried, because of either at a smaller size.

The methods do not all return the same thing. selinv, TMB, INLA and sparseinv return a matrix in the
original order with at least the entries on the pattern of the input. mgcv's result stays in its
elimination order, and LMMsolver's is a vector of derivatives from which the entries follow;
converting them is not timed. excursions and Monte Carlo return only the diagonal. "Matrix `solve`" and "dense
inverse" compute all n² entries. The TMB, mgcv and LMMsolver functions are internal to their packages.
INLA starts an external program, which takes about 0.19 s of every call.
"selinv, pure Rust" is the build used on Linux and Windows, here run on the same Mac.

\* Monte Carlo is approximate: 100 random samples, root mean square error 1 to 15% depending on the matrix.
† excursions 2.5.11 returned wrong variances here. Even `Q = [2 -1 0; -1 2 0; 0 0 5]` gives
(0.5, 0, 0.2) instead of (0.667, 0.667, 0.2); we saw it only for matrices with unconnected rows.

## Growing n, few nonzeros per row

### AR(1) chain: 3 per row

| n | Nonzeros | Share of all entries |selinv | selinv, 4 threads | selinv, pure Rust | TMB | INLA | LMMsolver | excursions | sparseinv | mgcv | Matrix `solve` | dense inverse | Monte Carlo\*|
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 298 |   3% | **0.047** | **0.047** | **0.047** | 0.062 | 188 | 0.41 | 0.24 | 0.73 | 0.41 | 0.064 | 0.085 | 0.45 |
| 1,000 | 2,998 | 0.3% | **0.18** | **0.18** | **0.18** | 0.33 | 188 | 0.63 | 0.35 | 0.93 | 0.51 | 4.9 | 5.7 | 2.3 |
| 10,000 | 29,998 | 0.03% | 1.6 | 1.6 | 1.6 | 3.1 | 206 | 2.9 | **1.5** | 3 | 1.7 | 612 | 3,712 | 20 |
| 100,000 | 299,998 | 0.003% | 16 | 16 | 16 | 31 | 450 | 27 | **14** | 24 | **13** | memory | memory | 253 |
| 1,000,000 | 2,999,998 | 0.0003% | 164 | 277 | 162 | 353 | 3,545 | 296 | 139 | 268 | **129** | – | – | 2,345 |


### Nested random effects: 7 per row

| n | Nonzeros | Share of all entries |selinv | selinv, 4 threads | selinv, pure Rust | TMB | INLA | LMMsolver | excursions | sparseinv | mgcv | Matrix `solve` | dense inverse | Monte Carlo\*|
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 103 | 691 | 6.5% | **0.054** | **0.054** | **0.054** | 0.066 | 187 | 0.45 | 0.25 | 0.76 | 0.41 | 0.062 | 0.087 | 0.46 |
| 1,002 | 6,822 | 0.68% | **0.24** | **0.24** | **0.24** | 0.34 | 188 | 1.6 | 0.7 | 1.2 | 0.7 | 4.6 | 5.6 | 2.3 |
| 10,003 | 68,191 | 0.068% | **2.1** | **2.1** | **2.1** | 3.2 | 205 | 79 | 27 | 5.5 | 4 | 559 | 3,630 | 21 |
| 100,002 | 681,822 | 0.0068% | **21** | **21** | **21** | 32 | 424 | 7,268 | 2,449 | 49 | 41 | memory | memory | 274 |
| 1,000,003 | 6,818,191 | 0.00068% | 222 | **200** | 223 | 374 | 5,323 | > 60 s | > 60 s | 504 | 484 | – | – | 2,351 |


### 2D grid: 5 per row

| n | Nonzeros | Share of all entries |selinv | selinv, 4 threads | selinv, pure Rust | TMB | INLA | LMMsolver | excursions | sparseinv | mgcv | Matrix `solve` | dense inverse | Monte Carlo\*|
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 460 | 4.6% | **0.064** | **0.063** | **0.063** | 0.088 | 187 | 0.47 | 0.27 | 0.8 | 0.48 | 0.073 | 0.084 | 0.49 |
| 1,024 | 4,992 | 0.48% | 0.51 | 0.51 | **0.47** | 0.81 | 189 | 1.2 | 1.2 | 2.7 | 2.9 | 7 | 7.7 | 2.9 |
| 10,000 | 49,600 | 0.05% | **6.3** | **6.3** | **6.5** | 11 | 243 | 10 | 39 | 55 | 128 | 889 | 3,728 | 25 |
| 99,856 | 498,016 | 0.005% | 80 | **54** | 105 | 177 | 1,035 | 193 | 1,398 | 2,047 | 4,329 | memory | memory | 315 |
| 1,000,000 | 4,996,000 | 0.0005% | 1,118 | **798** | 2,100 | 2,465 | 14 s | 4,675 | 40 s | 53 s | > 60 s | – | – | 3,001 |


### 2D SPDE precision (Matérn field): 13 per row

| n | Nonzeros | Share of all entries |selinv | selinv, 4 threads | selinv, pure Rust | TMB | INLA | LMMsolver | excursions | sparseinv | mgcv | Matrix `solve` | dense inverse | Monte Carlo\*|
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 1,104 |  11% | 0.093 | 0.093 | **0.083** | 0.11 | 187 | 0.54 | 0.31 | 0.95 | 0.64 | 0.099 | **0.084** | 0.51 |
| 1,024 | 12,676 | 1.2% | **1.1** | **1.1** | **1.1** | 1.6 | 192 | 2.4 | 5.8 | 9.5 | 16 | 13 | 7.9 | 3.4 |
| 10,000 | 128,004 | 0.13% | 14 | **9.6** | 17 | 22 | 313 | 33 | 201 | 278 | 530 | 1,668 | 3,707 | 30 |
| 99,856 | 1,291,812 | 0.013% | 192 | **128** | 364 | 357 | 2,431 | 860 | 7,820 | 8,965 | 21 s | memory | memory | 360 |
| 1,000,000 | 12,980,004 | 0.0013% | 3,405 | **2,571** | 9,294 | 12 s | 49 s | 26 s | > 60 s | > 60 s | > 60 s | – | – | 7,505 |


### 3D grid: 7 per row

| n | Nonzeros | Share of all entries |selinv | selinv, 4 threads | selinv, pure Rust | TMB | INLA | LMMsolver | excursions | sparseinv | mgcv | Matrix `solve` | dense inverse | Monte Carlo\*|
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 125 | 725 | 4.6% | 0.091 | 0.091 | **0.086** | 0.13 | 186 | 0.51 | 0.31 | 0.93 | 0.62 | 0.12 | 0.11 | 0.58 |
| 1,000 | 6,400 | 0.64% | **1** | **1** | 1.2 | 1.6 | 192 | 2.7 | 8 | 10 | 22 | 11 | 5.7 | 3.1 |
| 10,648 | 71,632 | 0.063% | 27 | **21** | 62 | 47 | 459 | 207 | 1,353 | 1,582 | 4,087 | 3,285 | 4,343 | 37 |
| 97,336 | 668,656 | 0.0071% | 1,567 | **1,370** | 7,228 | 1,702 | 15 s | 27 s | > 60 s | > 60 s | > 60 s | memory | memory | 860 |


n = 1,000,000 was not run in 3D: we expected factor, inverse and working memory together to exceed
this machine's 16 GB.

## Growing density at fixed n = 2,000

| n | Nonzeros | Share of all entries |selinv | selinv, 4 threads | selinv, pure Rust | TMB | INLA | LMMsolver | excursions | sparseinv | mgcv | Matrix `solve` | dense inverse | Monte Carlo\*|
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2,000 | 4,000 | 0.1% | **0.32** | **0.33** | **0.32** | 0.58 | 189 | 0.86 | wrong† | 1.3 | 0.73 | 6.4 | 31 | 4.2 |
| 2,000 | 8,000 | 0.2% | **1.9** | **1.9** | 2.4 | 3 | 205 | 7.4 | wrong† | 25 | 79 | 37 | 32 | 5.5 |
| 2,000 | 20,000 | 0.5% | 12 | **12** | 31 | 24 | 377 | 309 | 386 | 778 | 2,361 | 253 | 31 | 15 |
| 2,000 | 80,000 |   2% | 39 | 38 | 133 | 94 | 919 | 1,032 | 2,129 | 3,868 | 11 s | 795 | **31** | 30 |
| 2,000 | 400,000 |  10% | 47 | 47 | 192 | 124 | 1,266 | 783 | 3,407 | 6,155 | 17 s | 1,140 | **32** | 59 |
| 2,000 | 2,000,000 |  50% | 54 | 54 | 199 | 64 | 1,735 | 803 | 3,677 | 6,901 | 18 s | 1,220 | **32** | 50 |
| 2,000 | 4,000,000 | 100% | 74 | 72 | 218 | 52 | 1,434 | 708 | 3,630 | 6,853 | 17 s | 1,231 | **32** | 86 |


![Time against the share of nonzeros at n = 2,000](figures/scaling-density.png)

A random pattern is a hard case for sparse methods: at 2% nonzeros the factor is three-quarters full, at 10%
completely. What matters is this fill, not the density itself: a banded matrix with n = 2,000 and 5%
nonzeros took selinv 6 ms and a dense inverse 34 ms. On the completely full matrix TMB is also faster than selinv.

## Growth and memory

Time multiplies by this factor when n grows tenfold, for the largest step each method completed (so from
1,000 to 10,000 for the full inverses, and up to 1,000,000 for the others):


| Matrix |selinv | selinv, 4 threads | selinv, pure Rust | TMB | INLA | LMMsolver | excursions | sparseinv | mgcv | Matrix `solve` | dense inverse | Monte Carlo\*|
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| AR(1) chain | 10 | 17 | 10 | 11 | 8 | 11 | 10 | 11 | 10 | 124 | 648 | 9 |
| nested effects | 10 | 9 | 10 | 12 | 13 | 92 | 90 | 10 | 12 | 123 | 650 | 9 |
| 2D grid | 14 | 15 | 20 | 14 | 13 | 24 | 28 | 26 | 34 | 134 | 520 | 10 |
| 2D SPDE | 18 | 20 | 25 | 35 | 20 | 30 | 39 | 32 | 39 | 140 | 499 | 21 |
| 3D grid | 67 | 77 | 142 | 42 | 38 | 158 | 148 | 132 | 160 | 251 | 637 | 26 |


Peak memory of the R process at the largest size, GB, including R itself and building the matrix. ‡: from the one
process that also ran the accuracy check, which added up to 1.3 GB elsewhere. INLA's external program may not be fully counted.


| Matrix | n |selinv | selinv, 4 threads | selinv, pure Rust | TMB | INLA | LMMsolver | excursions | sparseinv | mgcv | Matrix `solve` | dense inverse | Monte Carlo\*|
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| AR(1) chain | 1,000,000 | 0.8 | 0.8 | 0.8 | 2.0 | 4.1 | 1.2 | 0.8 | 0.9 | 0.8 | – | – | 2.3 |
| nested effects | 1,000,003 | 1.7 | 1.7 | 1.7 | 2.0 | 3.8‡ | – | – | 1.8 | 1.7 | – | – | 2.6 |
| 2D grid | 1,000,000 | 4.1 | 4.1 | 3.4 | 6.8 | 6.4‡ | 2.5 | 5.9‡ | 6.4‡ | – | – | – | 3.2 |
| 2D SPDE | 1,000,000 | 8.4 | 8.4 | 8.3‡ | 10.3‡ | 6.6‡ | 8.5‡ | – | – | – | – | – | 6.3‡ |
| 3D grid | 97,336 | 3.4 | 3.7 | 2.7‡ | 4.8 | 2.8‡ | 4.7‡ | – | – | – | – | – | 1.1 |

## 3D problems

Large 3D problems are limited by the elimination order. selinv orders with approximate minimum
degree; TMB's library (CHOLMOD) also tries nested dissection, which suits 3D better. Giving
selinv that order halves its time on the 3D grid with n = 97,336, from 1.55 to 0.78 s:

```r
p <- Matrix::Cholesky(Q, super = TRUE, perm = TRUE)@perm + 1L
Z <- sparse_inv(Q, perm = p)
```

Computing `p` takes about 0.6 s, so the gain is small for a single call and large when the pattern is reused.
(Script: `bench/scaling/ordering.R`.)

## On other machines

selinv runs on macOS, Linux and Windows. On a Mac it uses Apple's Accelerate library; elsewhere
its own pure-Rust kernels, which need no BLAS. Measured on the same Mac, the pure-Rust build is
equally fast for chains and random effects, 1.3 to 2.7x slower for large 2D problems and 4.6x
slower for the largest 3D grid, probably because Apple's matrix hardware matters most there. **Speed on actual
Linux or Windows machines has not been measured**, only that all tests pass there.

## Which method for what

| Your matrix | Use |
|---|---|
| Large and sparse (grids, spatial, random effects, time series) | selinv |
| Large 3D | selinv with a nested-dissection order, or TMB |
| Factor nearly full, e.g. a random pattern with 2% nonzeros or more at n = 2,000 | dense inverse (`chol2inv(chol(Q))`) |
| One column or a few entries | `Matrix::solve` with a right-hand side |
| Factor does not fit in memory | Monte Carlo with an iterative solver, not tested here, see [METHODS.md](METHODS.md) |
| Indefinite saddle-point (KKT) systems | often refused by selinv; a solver with full pivoting |

## How it was measured

* Apple M5 (16 GB), macOS 27.3, R 4.6.0. TMB, Matrix and the dense inverse used Apple's
  Accelerate BLAS, one thread.
* Every method ran in its own fresh R process: 6 processes for selinv and TMB, 3 for the others,
  1 where a call takes over 5 s. Shown is the median over processes; order randomized within a size.
  The slowest process is typically 2% slower than the fastest (over 5% in one case out of ten).
* Four threads are shown for selinv only. They can hurt: on the longest chain they are 1.7x slower.
* The diagonal was compared with refined solves at three random positions, in one process per case:
  agreement to 5e-13 or better for every exact method, apart from the cases marked †.
* Versions: Matrix 1.7-5, TMB 1.9.27, INLA 26.08.07, LMMsolver 1.0.14.1, excursions 2.5.11, sparseinv 0.1.4,
  mgcv 1.9-4.
* Not included: sTiles, by its authors' tests a strong rival on banded and arrowhead matrices, because its
  solver is a separate download with its own licence terms; Panua PARDISO (commercial); and methods without a usable macOS build.
* Reproduce with `Rscript bench/scaling/run.R`, then `Rscript bench/scaling/report.R
  bench/results/scaling-r.csv docs/figures`. Raw data: `bench/results/scaling-r*.csv`. The protocol is a
  reduced version of [bench/METHODOLOGY.md](../bench/METHODOLOGY.md): fewer processes and no confidence intervals.
* A separate comparison with TMB on 21 problems, with confidence intervals, is in the
  [README](../README.md#against-tmb-the-closest-competitor).
