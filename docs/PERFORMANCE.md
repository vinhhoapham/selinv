# Performance

How long does it take to get entries of the inverse of a sparse symmetric matrix in R? This page compares
selinv with the methods R users have, TMB, INLA, mgcv, Matrix, sparseinv, LMMsolver and excursions, on 51
matrices with up to a million rows. **Every method ran on one core, and again on several cores** if it has
any parallel code.

* [Results in short](#results-in-short)
* [Which method for what](#which-method-for-what)
* [One core or several?](#one-core-or-several)
* [Growing n, few nonzeros per row](#growing-n-few-nonzeros-per-row)
* [Fourteen scenarios](#fourteen-scenarios), each explained with its formula in [SCENARIOS.md](SCENARIOS.md)
* [Very large problems](#very-large-problems)
* [Growing density](#growing-density)
* [The authors' method and its parallel version](#the-authors-method-and-its-parallel-version)
* [The methods, and why excursions looks good](#the-methods)
* [macOS and other systems](#macos-and-other-systems)
* [How it was measured](#how-it-was-measured)

## Results in short

Each package at its faster setting, on one core or on several. Under each kind of matrix is its number of rows.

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

For the diagonal alone, the marginal variances:

<!-- table: comparison diagonal -->

| Package | Chain<br>1,000,000 | Nested effects<br>1,000,000 | 2D grid<br>1,000,000 | 2D SPDE<br>1,000,000 | 3D grid<br>97,000 | Crossed effects<br>100,000 | Irregular mesh<br>140,000 | Typical time<br>vs. selinv |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| **selinv** | **143 ms** | **197 ms** | **464 ms** | **1.4 s** | **985 ms** | **795 ms** | **247 ms** | 1x |
| TMB | 254 ms | 245 ms | 1.2 s | 6.9 s | 1.1 s | 2.0 s | 1.1 s | 1.8x |
| excursions | 185 ms | > 60 s | 18 s | > 60 s | 41 s | 22 s | 7.3 s | 30x |

<!-- end -->

**Bold**: fastest, or within 5% of it. "> 60 s": stopped. "Too big": would need more than 10 GB. "Typical": the median over 30
matrices with 10,000 to 1,000,000 rows, where a method that did not finish counts as slower. The portable build is what Linux and Windows get, here run on the same Mac.

* **selinv is the fastest package, or within 5% of it, on 26 of these 30 matrices**, and on 29 of 30 for the diagonal alone.
* **mgcv is faster on the other four**, all chain-like: 5 to 17% on time series, trends, nested effects and splines. TMB is also ahead on
  the splines.
* **TMB is the closest overall.** It typically takes twice as long as selinv, or 1.8 times on one core.
* **The other packages do well on some shapes only.** sparseinv is faster than TMB on chains, but was stopped on six of the larger problems.
* **More cores help less than one might hope:** at most 1.7x for selinv on this Mac, 2.1x for the diagonal alone.
* **When the matrix or its factor is nearly full, use a dense inverse**; see [Growing density](#growing-density).

## Which method for what

| Your matrix | Use |
|---|---|
| Large and sparse: grids, spatial, random effects, networks | selinv; with `threads` for 2D and 3D problems |
| Long chains, nested effects, splines | selinv, mgcv or TMB: all within a factor of about two |
| Factor nearly full, e.g. a random pattern with 2% nonzeros or more at n = 2,000 | dense inverse (`chol2inv(chol(Q))`) |
| One column or a few entries | `Matrix::solve` with a right-hand side |
| Factor does not fit in memory | Monte Carlo with an iterative solver, not tested here, see [METHODS.md](METHODS.md) |
| Indefinite saddle-point (KKT) systems | often refused by selinv; a solver with full pivoting |

## How to read the tables

Times are milliseconds unless marked "s", from the sparse matrix to the result. "Share" is the number of
nonzeros divided by n². **Bold**: the fastest method, and any within 5% of it.

* "> 60 s": stopped after 70 s, including about 10 s for starting R and loading the matrix.
* "too big": not run, because the full inverse and its work space would need more than 10 GB.
* "–": not run, because a smaller matrix of the same kind already failed.
* "wrong": returned wrong numbers.

Two columns are this project: **selinv** is the default, on a Mac with Apple's Accelerate library, and **selinv portable** is the
pure-Rust build for Linux and Windows, here run on the same Mac. Compare the other packages with the first column, not with the better of the two.
Two published algorithms that selinv also offers are [compared separately](#the-authors-method-and-its-parallel-version). The tables for several cores
leave out LMMsolver and sparseinv, which have no parallel code, and problems below n = 10,000 in the first section.

**The methods do not return the same amount.** selinv, TMB and sparseinv return all computed entries, in the original order. INLA
returns only the entries where Q is not zero. mgcv leaves its result in its own order, which saves it some work. `solve` and the
dense inverse compute every entry. All times include finding a good order of the rows and any conversion a package needs.

## One core or several?

The machine has ten cores, four fast and six slow. Each method could use ten, except mgcv and
excursions, which got four. In a test at n = 100,000 with 4, 6 and 10 threads, mgcv got no faster beyond four. With ten,
excursions was 11% faster on the 2D SPDE, 17% slower on the 2D grid and three times slower on the chain. The gain is the time on one core divided by the time on
several, for all cases that take over 50 ms on one core:

<!-- table: cores -->

| Method | Cores allowed | Kept busy, median | Cases | Lowest gain | Median gain | Best gain | Best case |
|:---|---:|---:|---:|---:|---:|---:|:---|
| selinv | 10 | 3.0 | 23 | 0.86x | 1.27x | 1.67x | 2D SPDE, n = 99,856 |
| selinv portable | 10 | 4.4 | 26 | 1.00x | 2.59x | 3.40x | Random graph, 3 per row, n = 100,000 |
| selinv2011 | 10 | 2.3 | 28 | 0.98x | 1.15x | 1.71x | 2D SPDE, n = 99,856 |
| leftlooking | 10 | 4.6 | 23 | 0.60x | 1.11x | 1.41x | 2D SPDE, n = 99,856 |
| TMB | 10 | 1.0 | 25 | 0.96x | 0.99x | 1.12x | 2D SPDE, n = 1,000,000 |
| INLA | 10 | 1.0 | 40 | 0.98x | 1.00x | 1.14x | nested effects, n = 1,000,003 |
| mgcv | 4 | 1.2 | 26 | 0.80x | 1.00x | 1.25x | 2D grid, n = 1,000,000 |
| Matrix `solve` | 10 | 1.0 | 16 | 0.87x | 1.00x | 1.03x | US counties (real), n = 3,111 |
| dense inverse | 10 | 1.7 | 11 | 0.98x | 1.03x | 1.08x | Social network, n = 15,000 |
| selinv, diagonal | 10 | 4.2 | 22 | 0.79x | 1.39x | 2.14x | 2D SPDE, n = 99,856 |
| TMB, diagonal | 10 | 1.1 | 22 | 0.95x | 0.99x | 1.07x | Random graph, 4 per row, n = 100,000 |
| excursions, diagonal | 4 | 4.0 | 24 | 0.32x | 2.32x | 2.84x | Spatial mesh (SPDE), n = 39,494 |

<!-- end -->

* **selinv** gains most on 2D problems, about 1.6x, and nothing on chains and nested effects, where there is
  too little work per row to share.
* **Ten cores do not give ten times the speed.** With Accelerate, one core already gets about three quarters of the
  speed that all cores reach together in dense matrix products, because they share Apple's matrix unit. The pure-Rust kernels do
  not use that unit: they start slower but gain 2.6x (median), up to 3.4x.
* **More cores can hurt.** On the random graph with 4 nonzeros per row, selinv takes 12 s on one core, 13 s on four and 14 s on ten. excursions
  on chains and mgcv on nested effects also get slower. For selinv, four threads give nearly the whole gain on large 2D problems.
* **TMB, INLA, Matrix and the dense inverse** gain almost nothing. TMB's algorithm runs on one core, and only the
  matrix products inside it can use more. INLA stayed on one core whatever we
  asked for: its parallel solver, PARDISO, needs a licence that we do not have. With it, INLA may be faster.
* **mgcv and excursions** can only use several cores if built with OpenMP. The Mac versions on CRAN are not, so they
  were [built from source](../bench/openmp/README.md) for this test, and excursions needed a special setting. excursions then gains 2.3x (median).
  A normal installation will not show this.

## Growing n, few nonzeros per row

![Time against n for five kinds of sparse matrix](figures/scaling-n.png)

### AR(1) chain: 3 per row

<!-- table: AR(1) chain -->

One core:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | LMMsolver | sparseinv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 298 |   3% | **0.044** | **0.044** | 0.051 | 174 | 0.3 | 0.22 | 0.65 | 0.059 | 0.081 |
| 1,000 | 2,998 | 0.3% | **0.18** | **0.18** | 0.31 | 178 | 0.42 | 0.44 | 0.87 | 4.8 | 5.5 |
| 10,000 | 30K | 0.03% | **1.5** | **1.5** | 3 | 197 | **1.5** | 2.7 | 2.9 | 543 | 3,644 |
| 100,000 | 300K | 0.003% | 15 | 15 | 30 | 434 | **13** | 26 | 23 | too big | too big |
| 1,000,000 | 3.0M | 0.0003% | **156** | **154** | 339 | 3,464 | **159** | 312 | 255 | too big | too big |

Several cores:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10,000 | 30K | 0.03% | **1.6** | **1.5** | 3 | 195 | 1.7 | 552 | 3,617 |
| 100,000 | 300K | 0.003% | 15 | 15 | 30 | 430 | **14** | too big | too big |
| 1,000,000 | 3.0M | 0.0003% | **155** | **153** | 343 | 3,499 | 179 | too big | too big |

<!-- end -->

### Nested random effects: 7 per row

<!-- table: nested effects -->

One core:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | LMMsolver | sparseinv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 103 | 691 | 6.5% | **0.052** | **0.052** | 0.055 | 173 | 0.31 | 0.26 | 0.69 | 0.06 | 0.087 |
| 1,002 | 6,822 | 0.68% | **0.23** | **0.24** | 0.32 | 179 | 0.49 | 1.4 | 1.1 | 4.5 | 5.5 |
| 10,003 | 68K | 0.068% | **2.1** | **2.1** | 3 | 197 | 2.2 | 75 | 5.2 | 513 | 3,574 |
| 100,002 | 682K | 0.0068% | 21 | 21 | 31 | 404 | **20** | 6,988 | 47 | too big | too big |
| 1,000,003 | 6.8M | 0.00068% | **216** | **217** | 361 | 5,768 | **213** | > 60 s | 460 | too big | too big |

Several cores:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10,003 | 68K | 0.068% | **2.1** | **2.1** | 3 | 197 | 2.7 | 513 | 3,458 |
| 100,002 | 682K | 0.0068% | **21** | **21** | 31 | 405 | 25 | too big | too big |
| 1,000,003 | 6.8M | 0.00068% | **218** | **217** | 361 | 5,048 | 266 | too big | too big |

<!-- end -->

LMMsolver's jump comes from its default ordering of the rows, which it does not let users change.

### 2D grid: 5 per row

<!-- table: 2D grid -->

One core:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | LMMsolver | sparseinv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 460 | 4.6% | **0.062** | **0.06** | 0.077 | 177 | 0.33 | 0.25 | 0.73 | 0.071 | 0.08 |
| 1,024 | 4,992 | 0.48% | 0.5 | **0.46** | 0.76 | 180 | 1 | 0.9 | 2.6 | 6.8 | 7.6 |
| 10,000 | 50K | 0.05% | **6.4** | **6.2** | 11 | 233 | 26 | 9.9 | 52 | 821 | 3,868 |
| 99,856 | 498K | 0.005% | **80** | 101 | 175 | 992 | 696 | 187 | 2,108 | too big | too big |
| 1,000,000 | 5.0M | 0.0005% | **1,108** | 2,049 | 2,422 | 13 s | 18 s | 4,595 | 54 s | too big | too big |

Several cores:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10,000 | 50K | 0.05% | **6.3** | **6.2** | 11 | 232 | 22 | 821 | 3,615 |
| 99,856 | 498K | 0.005% | **49** | 56 | 177 | 993 | 575 | too big | too big |
| 1,000,000 | 5.0M | 0.0005% | **730** | 861 | 2,442 | 13 s | 14 s | too big | too big |

<!-- end -->

### 2D SPDE precision (Matérn field): 13 per row

<!-- table: 2D SPDE -->

One core:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | LMMsolver | sparseinv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 1,104 |  11% | 0.09 | **0.081** | 0.1 | 177 | 0.38 | 0.31 | 0.85 | 0.095 | **0.082** |
| 1,024 | 13K | 1.2% | **1.1** | **1.1** | 1.5 | 183 | 3.8 | 2 | 9 | 12 | 7.6 |
| 10,000 | 128K | 0.13% | **14** | 17 | 21 | 299 | 88 | 31 | 264 | 1,564 | 3,851 |
| 99,856 | 1.3M | 0.013% | **192** | 349 | 349 | 2,330 | 2,996 | 814 | 8,995 | too big | too big |
| 1,000,000 | 13M | 0.0013% | **3,527** | 8,806 | 16 s | 47 s | > 60 s | 25 s | > 60 s | too big | too big |

Several cores:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10,000 | 128K | 0.13% | **9** | 10 | 22 | 298 | 77 | 1,564 | 3,620 |
| 99,856 | 1.3M | 0.013% | **115** | 136 | 354 | 2,328 | 2,543 | too big | too big |
| 1,000,000 | 13M | 0.0013% | **2,546** | 3,110 | 14 s | 46 s | > 60 s | too big | too big |

<!-- end -->

### 3D grid: 7 per row

<!-- table: 3D grid -->

One core:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | LMMsolver | sparseinv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 125 | 725 | 4.6% | 0.089 | **0.084** | 0.12 | 177 | 0.38 | 0.3 | 0.84 | 0.12 | 0.11 |
| 1,000 | 6,400 | 0.64% | **1** | 1.1 | 1.5 | 183 | 4.5 | 2.4 | 9.9 | 11 | 5.6 |
| 10,648 | 72K | 0.063% | **27** | 63 | 47 | 449 | 528 | 182 | 2,009 | 3,198 | 4,343 |
| 97,336 | 669K | 0.0071% | **1,549** | 6,922 | 1,657 | 15 s | 35 s | 26 s | > 60 s | too big | too big |

Several cores:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10,648 | 72K | 0.063% | **20** | 25 | 49 | 443 | 513 | 3,203 | 4,292 |
| 97,336 | 669K | 0.0071% | **1,290** | 2,077 | 1,659 | 15 s | 31 s | too big | too big |

<!-- end -->

n = 1,000,000 was not run in 3D: we expected factor, inverse and working memory together to exceed
this machine's 16 GB.

### Diagonal only

Often only the marginal variances are wanted. selinv and TMB have an option for that, and it is all that excursions
returns.

<details><summary>Tables for the five kinds of matrix</summary>

**AR(1) chain**

<!-- table: AR(1) chain diagonal -->

One core:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 100 | 298 |   3% | **0.03** | 0.034 | 0.22 |
| 1,000 | 2,998 | 0.3% | **0.15** | 0.22 | 0.37 |
| 10,000 | 30K | 0.03% | **1.4** | 2.1 | 1.9 |
| 100,000 | 300K | 0.003% | **14** | 22 | 17 |
| 1,000,000 | 3.0M | 0.0003% | **143** | 255 | 185 |

Several cores:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 10,000 | 30K | 0.03% | **1.4** | 2.1 | 5.7 |
| 100,000 | 300K | 0.003% | **14** | 22 | 55 |
| 1,000,000 | 3.0M | 0.0003% | **143** | 254 | 583 |

<!-- end -->

**Nested random effects**

<!-- table: nested effects diagonal -->

One core:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 103 | 691 | 6.5% | **0.037** | **0.038** | 0.23 |
| 1,002 | 6,822 | 0.68% | **0.2** | 0.23 | 0.71 |
| 10,003 | 68K | 0.068% | **1.9** | 2.3 | 26 |
| 100,002 | 682K | 0.0068% | **19** | 23 | 2,367 |
| 1,000,003 | 6.8M | 0.00068% | **197** | 247 | > 60 s |

Several cores:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 10,003 | 68K | 0.068% | **1.9** | 2.3 | 19 |
| 100,002 | 682K | 0.0068% | **19** | 23 | 1,336 |
| 1,000,003 | 6.8M | 0.00068% | **198** | 245 | > 60 s |

<!-- end -->

**2D grid**

<!-- table: 2D grid diagonal -->

One core:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 100 | 460 | 4.6% | **0.044** | 0.054 | 0.24 |
| 1,024 | 4,992 | 0.48% | **0.43** | 0.53 | 1.2 |
| 10,000 | 50K | 0.05% | **5.3** | 7.3 | 36 |
| 99,856 | 498K | 0.005% | **64** | 92 | 1,311 |
| 1,000,000 | 5.0M | 0.0005% | **841** | 1,221 | 38 s |

Several cores:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 10,000 | 50K | 0.05% | **5.3** | 7.6 | 21 |
| 99,856 | 498K | 0.005% | **32** | 94 | 634 |
| 1,000,000 | 5.0M | 0.0005% | **464** | 1,239 | 18 s |

<!-- end -->

**2D SPDE**

<!-- table: 2D SPDE diagonal -->

One core:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 100 | 1,104 |  11% | **0.071** | **0.069** | 0.29 |
| 1,024 | 13K | 1.2% | **0.95** | 1 | 5.6 |
| 10,000 | 128K | 0.13% | **11** | 14 | 190 |
| 99,856 | 1.3M | 0.013% | **146** | 193 | 7,809 |
| 1,000,000 | 13M | 0.0013% | **2,481** | 6,863 | > 60 s |

Several cores:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 10,000 | 128K | 0.13% | **6** | 15 | 84 |
| 99,856 | 1.3M | 0.013% | **68** | 199 | 3,166 |
| 1,000,000 | 13M | 0.0013% | **1,413** | 6,928 | > 60 s |

<!-- end -->

**3D grid**

<!-- table: 3D grid diagonal -->

One core:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 125 | 725 | 4.6% | **0.069** | 0.082 | 0.3 |
| 1,000 | 6,400 | 0.64% | **0.84** | 1.1 | 6.9 |
| 10,648 | 72K | 0.063% | **21** | 29 | 1,247 |
| 97,336 | 669K | 0.0071% | 1,252 | **1,137** | > 60 s |

Several cores:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 10,648 | 72K | 0.063% | **13** | 31 | 470 |
| 97,336 | 669K | 0.0071% | **985** | 1,139 | 41 s |

<!-- end -->

</details>

### Memory

Peak memory of the R process at the largest size, one core, GB, including R itself and the matrix. INLA's external program may not be fully
counted.

<!-- table: memory -->

| Matrix | n | selinv | selinv portable | TMB | INLA | mgcv | LMMsolver | sparseinv | Matrix `solve` | dense inverse |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| AR(1) chain | 1,000,000 | 0.7 | 0.7 | 1.7 | 4.1 | 0.8 | 1.2 | 0.9 | – | – |
| nested effects | 1,000,003 | 1.1 | 1.1 | 1.5 | 4.3 | 1.2 | – | 1.4 | – | – |
| 2D grid | 1,000,000 | 3.7 | 3.0 | 6.4 | 6.8 | 7.3 | 2.5 | 4.3 | – | – |
| 2D SPDE | 1,000,000 | 7.9 | 7.9 | 7.7 | 9.1 | – | 9.8 | – | – | – |
| 3D grid | 97,336 | 3.4 | 2.6 | 4.8 | 2.8 | 4.6 | 4.7 | – | – | – |

<!-- end -->

## Fourteen scenarios

Typical statistical models at realistic sizes. What each one is, with its formula: [SCENARIOS.md](SCENARIOS.md).

![Time of each method relative to selinv in fourteen scenarios](figures/scenarios.png)

<!-- table: scenarios -->

One core:

| Scenario | n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | LMMsolver | sparseinv | Matrix `solve` | dense inverse |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Time series, AR(1) | 100K | 300K | 0.003% | 15 | 15 | 30 | 425 | **13** | 25 | 23 | too big | too big |
| Smooth trend (RW2) | 100K | 500K | 0.005% | 18 | 18 | 32 | 485 | **17** | 37 | 35 | too big | too big |
| Penalized splines | 50K | 1.0M | 0.042% | 35 | **26** | 32 | 545 | 29 | 70 | 70 | too big | too big |
| Nested random effects | 100K | 682K | 0.0068% | 21 | 21 | 31 | 396 | **19** | 6,984 | 47 | too big | too big |
| Crossed random effects | 20K | 399K | 0.1% | **72** | 90 | 87 | 897 | 314 | 987 | 836 | 6,123 | 28 s |
| Groups + 40 fixed effects | 50K | 4.1M | 0.16% | **97** | **98** | 137 | 752 | 168 | 36 s | 433 | too big | too big |
| Animal model (pedigree) | 10K | 67K | 0.067% | **65** | 225 | 140 | 1,044 | 1,640 | 1,340 | 6,759 | 4,947 | 3,857 |
| Spatial grid | 100K | 498K | 0.005% | **79** | 102 | 177 | 991 | 692 | 184 | 2,266 | too big | too big |
| Spatial mesh (SPDE) | 39K | 784K | 0.05% | **115** | 184 | 217 | 1,189 | 1,347 | 469 | 4,269 | too big | too big |
| Space-time | 12K | 442K | 0.28% | **167** | 598 | 229 | 1,452 | 2,458 | 2,044 | 20 s | 11 s | 7,134 |
| 3D field | 27K | 184K | 0.025% | **130** | 428 | 263 | 1,459 | 2,628 | 1,361 | 13 s | too big | too big |
| Social network | 15K | 60K | 0.027% | **76** | 259 | 182 | 2,426 | 2,985 | 2,260 | 7,629 | 7,652 | 12 s |
| US counties (real) | 3,111 | 21K | 0.22% | 2.6 | **2.5** | 3.2 | 200 | 3.9 | 4.1 | 9.1 | 71 | 118 |
| World 1-degree cells (real) | 15K | 127K | 0.055% | 12 | **11** | 17 | 268 | 25 | 24 | 63 | 1,575 | 12 s |

Several cores:

| Scenario | n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | Matrix `solve` | dense inverse |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Time series, AR(1) | 100K | 300K | 0.003% | 15 | 15 | 29 | 431 | **14** | too big | too big |
| Smooth trend (RW2) | 100K | 500K | 0.005% | **18** | **18** | 32 | 484 | **18** | too big | too big |
| Penalized splines | 50K | 1.0M | 0.042% | 35 | **26** | 31 | 543 | 30 | too big | too big |
| Nested random effects | 100K | 682K | 0.0068% | **21** | **21** | 31 | 394 | 25 | too big | too big |
| Crossed random effects | 20K | 399K | 0.1% | **71** | **74** | 87 | 891 | 320 | 7,002 | 28 s |
| Groups + 40 fixed effects | 50K | 4.1M | 0.16% | **78** | **78** | 138 | 748 | 207 | too big | too big |
| Animal model (pedigree) | 10K | 67K | 0.067% | **51** | 71 | 144 | 1,042 | 1,762 | 4,945 | 3,647 |
| Spatial grid | 100K | 498K | 0.005% | **49** | 56 | 177 | 989 | 575 | too big | too big |
| Spatial mesh (SPDE) | 39K | 784K | 0.05% | **78** | 90 | 224 | 1,186 | 1,177 | too big | too big |
| Space-time | 12K | 442K | 0.28% | **125** | 181 | 229 | 1,455 | 2,407 | 11 s | 6,653 |
| 3D field | 27K | 184K | 0.025% | **95** | 132 | 269 | 1,459 | 2,465 | too big | too big |
| Social network | 15K | 60K | 0.027% | **56** | 79 | 184 | 2,419 | 3,240 | 7,660 | 11 s |
| US counties (real) | 3,111 | 21K | 0.22% | 2.6 | **2.4** | 3.2 | 197 | 3.7 | 69 | 119 |
| World 1-degree cells (real) | 15K | 127K | 0.055% | 12 | **12** | 17 | 268 | 23 | 1,572 | 12 s |

<!-- end -->

* selinv is fastest or nearly so in ten of the fourteen. On the other four, mgcv is 5 to 17% faster.
* **Splines** are selinv's weakest scenario: TMB, mgcv and selinv's own pure-Rust build are all faster, probably because the blocks there are too small for
  Accelerate to pay off.
* **Fixed effects** (almost full rows) and **nested effects** hit LMMsolver hardest, 36 s and 7 s.
* **mgcv** falls behind as soon as the factor fills up: 25x behind selinv on the pedigree, 39x on the social network, on one core.

### Diagonal only

<!-- table: scenarios diagonal -->

One core:

| Scenario | n | Nonzeros | Share | selinv | TMB | excursions |
|:---|---:|---:|---:|---:|---:|---:|
| Time series, AR(1) | 100K | 300K | 0.003% | **14** | 22 | 17 |
| Smooth trend (RW2) | 100K | 500K | 0.005% | **17** | 24 | 21 |
| Penalized splines | 50K | 1.0M | 0.042% | 33 | **24** | 30 |
| Nested random effects | 100K | 682K | 0.0068% | **19** | 23 | 2,370 |
| Crossed random effects | 20K | 399K | 0.1% | **68** | 78 | 551 |
| Groups + 40 fixed effects | 50K | 4.1M | 0.16% | **91** | 133 | 12 s |
| Animal model (pedigree) | 10K | 67K | 0.067% | **51** | 82 | 3,428 |
| Spatial grid | 100K | 498K | 0.005% | **63** | 91 | 1,310 |
| Spatial mesh (SPDE) | 39K | 784K | 0.05% | **88** | 104 | 4,487 |
| Space-time | 12K | 442K | 0.28% | **129** | 144 | 6,681 |
| 3D field | 27K | 184K | 0.025% | **99** | 171 | 6,263 |
| Social network | 15K | 60K | 0.027% | **63** | 113 | wrong |
| US counties (real) | 3,111 | 21K | 0.22% | **2.3** | **2.4** | wrong |
| World 1-degree cells (real) | 15K | 127K | 0.055% | **11** | 12 | 38 |

Several cores:

| Scenario | n | Nonzeros | Share | selinv | TMB | excursions |
|:---|---:|---:|---:|---:|---:|---:|
| Time series, AR(1) | 100K | 300K | 0.003% | **14** | 21 | 57 |
| Smooth trend (RW2) | 100K | 500K | 0.005% | **16** | 24 | 71 |
| Penalized splines | 50K | 1.0M | 0.042% | 33 | **24** | 53 |
| Nested random effects | 100K | 682K | 0.0068% | **19** | 23 | 1,321 |
| Crossed random effects | 20K | 399K | 0.1% | **69** | 78 | 244 |
| Groups + 40 fixed effects | 50K | 4.1M | 0.16% | **70** | 136 | 6,641 |
| Animal model (pedigree) | 10K | 67K | 0.067% | **38** | 86 | 1,328 |
| Spatial grid | 100K | 498K | 0.005% | **32** | 94 | 626 |
| Spatial mesh (SPDE) | 39K | 784K | 0.05% | **51** | 110 | 1,582 |
| Space-time | 12K | 442K | 0.28% | **88** | 147 | 2,526 |
| 3D field | 27K | 184K | 0.025% | **64** | 177 | 2,440 |
| Social network | 15K | 60K | 0.027% | **44** | 115 | wrong |
| US counties (real) | 3,111 | 21K | 0.22% | **2.3** | **2.4** | wrong |
| World 1-degree cells (real) | 15K | 127K | 0.055% | **11** | 12 | 29 |

<!-- end -->

## Very large problems

Six more matrices with 100,000 to 1,000,000 rows, including two with completely full rows:

<!-- table: large -->

One core:

| Matrix | n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | LMMsolver | sparseinv | Matrix `solve` | dense inverse |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Irregular mesh | 137K | 2.7M | 0.015% | **566** | 1,162 | 1,443 | 5,120 | 6,296 | 3,224 | 31 s | too big | too big |
| Crossed effects | 100K | 2.0M | 0.02% | **1,003** | 3,172 | 2,463 | 30 s | 32 s | > 60 s | > 60 s | too big | too big |
| Chain + 1 dense row | 1.0M | 5.0M | 0.0005% | **193** | 205 | 377 | 3,693 | 205 | > 60 s | 376 | too big | too big |
| 2D grid + 10 dense rows | 1.0M | 25M | 0.0025% | **2,378** | 4,543 | 5,355 | 17 s | 18 s | > 60 s | > 60 s | too big | too big |
| Random graph, 3 per row | 100K | 300K | 0.003% | **720** | 3,259 | 1,275 | 37 s | 37 s | 33 s | > 60 s | too big | too big |
| Random graph, 4 per row | 100K | 400K | 0.004% | **12 s** | 65 s | 18 s | > 60 s | > 60 s | > 60 s | > 60 s | too big | too big |

Several cores:

| Matrix | n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | Matrix `solve` | dense inverse |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Irregular mesh | 137K | 2.7M | 0.015% | **408** | 505 | 1,468 | 5,125 | 5,426 | too big | too big |
| Crossed effects | 100K | 2.0M | 0.02% | **890** | 1,172 | 2,388 | 30 s | 35 s | too big | too big |
| Chain + 1 dense row | 1.0M | 5.0M | 0.0005% | **191** | 206 | 375 | 3,780 | 215 | too big | too big |
| 2D grid + 10 dense rows | 1.0M | 25M | 0.0025% | **1,502** | 1,739 | 5,380 | 17 s | 16 s | too big | too big |
| Random graph, 3 per row | 100K | 300K | 0.003% | **598** | 959 | 1,226 | 38 s | 43 s | too big | too big |
| Random graph, 4 per row | 100K | 400K | 0.004% | **14 s** | 23 s | 16 s | > 60 s | > 60 s | too big | too big |

<!-- end -->

The diagonal only:

<!-- table: large diagonal -->

One core:

| Matrix | n | Nonzeros | Share | selinv | TMB | excursions |
|:---|---:|---:|---:|---:|---:|---:|
| Irregular mesh | 137K | 2.7M | 0.015% | **404** | 1,061 | 19 s |
| Crossed effects | 100K | 2.0M | 0.02% | **910** | 2,077 | 56 s |
| Chain + 1 dense row | 1.0M | 5.0M | 0.0005% | **175** | 276 | > 60 s |
| 2D grid + 10 dense rows | 1.0M | 25M | 0.0025% | **1,733** | 4,203 | > 60 s |
| Random graph, 3 per row | 100K | 300K | 0.003% | **603** | 955 | wrong |
| Random graph, 4 per row | 100K | 400K | 0.004% | **11 s** | 12 s | > 60 s |

Several cores:

| Matrix | n | Nonzeros | Share | selinv | TMB | excursions |
|:---|---:|---:|---:|---:|---:|---:|
| Irregular mesh | 137K | 2.7M | 0.015% | **247** | 1,076 | 7,332 |
| Crossed effects | 100K | 2.0M | 0.02% | **795** | 2,026 | 22 s |
| Chain + 1 dense row | 1.0M | 5.0M | 0.0005% | **176** | 279 | > 60 s |
| 2D grid + 10 dense rows | 1.0M | 25M | 0.0025% | **1,024** | 4,229 | > 60 s |
| Random graph, 3 per row | 100K | 300K | 0.003% | **477** | 913 | wrong |
| Random graph, 4 per row | 100K | 400K | 0.004% | 13 s | **12 s** | > 60 s |

<!-- end -->

* selinv is fastest on all six, except for the diagonal of the last one on several cores, where TMB is.
* **Sparsity alone does not predict the time.** The random graph with 4 nonzeros per row instead of 3 takes 17 times as long,
  because its factor fills up.
* **Full rows** are harmless for selinv, TMB, INLA and mgcv, but stop LMMsolver.
* TMB on the 2D SPDE with n = 1,000,000 needed up to 10 GB of this machine's 16, and its three runs differed by up to 30%.

## Growing density

Random patterns with n = 2,000:

<!-- table: density -->

One core:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | LMMsolver | sparseinv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2,000 | 4,000 | 0.1% | **0.31** | **0.32** | 0.52 | 187 | 0.56 | 0.61 | 1.2 | 6.1 | 33 |
| 2,000 | 8,000 | 0.2% | **1.8** | 2.4 | 3 | 202 | 13 | 7 | 24 | 36 | 33 |
| 2,000 | 20K | 0.5% | **12** | 30 | 24 | 364 | 312 | 269 | 739 | 243 | 31 |
| 2,000 | 80K |   2% | 39 | 127 | 92 | 888 | 1,385 | 983 | 3,707 | 762 | **31** |
| 2,000 | 400K |  10% | 46 | 183 | 121 | 1,217 | 2,253 | 741 | 5,927 | 1,091 | **32** |
| 2,000 | 2.0M |  50% | 52 | 191 | 63 | 1,660 | 2,285 | 741 | 6,685 | 1,170 | **32** |
| 2,000 | 4.0M | 100% | 72 | 208 | 51 | 1,391 | 2,292 | 683 | 6,665 | 1,175 | **32** |

Several cores:

| n | Nonzeros | Share | selinv | selinv portable | TMB | INLA | mgcv | Matrix `solve` | dense inverse |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2,000 | 4,000 | 0.1% | **0.32** | **0.31** | 0.51 | 189 | 1 | 6.2 | 34 |
| 2,000 | 8,000 | 0.2% | **1.9** | 2.4 | 3.3 | 203 | 13 | 36 | 34 |
| 2,000 | 20K | 0.5% | **10** | 13 | 26 | 364 | 313 | 243 | 33 |
| 2,000 | 80K |   2% | **30** | 40 | 92 | 890 | 1,386 | 761 | 33 |
| 2,000 | 400K |  10% | 41 | 58 | 123 | 1,220 | 2,254 | 1,091 | **34** |
| 2,000 | 2.0M |  50% | 48 | 67 | 65 | 1,661 | 2,285 | 1,171 | **34** |
| 2,000 | 4.0M | 100% | 66 | 86 | 53 | 1,382 | 2,293 | 1,177 | **34** |

<!-- end -->

![Time against the share of nonzeros at n = 2,000](figures/scaling-density.png)

A random pattern is a hard case for sparse methods: at 2% nonzeros the factor is three-quarters full, at 10%
completely. What matters is this fill, not the density itself: a banded matrix with the same share of nonzeros stays
cheap. Where the factor is full, the dense inverse is the right tool, and on the completely full matrix TMB is also faster than selinv.

<details><summary>The diagonal only</summary>

<!-- table: density diagonal -->

One core:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 2,000 | 4,000 | 0.1% | **0.28** | 0.41 | wrong |
| 2,000 | 8,000 | 0.2% | **1.5** | 2 | wrong |
| 2,000 | 20K | 0.5% | **9.7** | 17 | 371 |
| 2,000 | 80K |   2% | **33** | 48 | 2,006 |
| 2,000 | 400K |  10% | **37** | 73 | 3,374 |
| 2,000 | 2.0M |  50% | 44 | **39** | 3,662 |
| 2,000 | 4.0M | 100% | 63 | **48** | 3,681 |

Several cores:

| n | Nonzeros | Share | selinv | TMB | excursions |
|---:|---:|---:|---:|---:|---:|
| 2,000 | 4,000 | 0.1% | **0.28** | 0.4 | wrong |
| 2,000 | 8,000 | 0.2% | **1.5** | 2.3 | wrong |
| 2,000 | 20K | 0.5% | **7.8** | 18 | 155 |
| 2,000 | 80K |   2% | **24** | 48 | 784 |
| 2,000 | 400K |  10% | **33** | 75 | 1,398 |
| 2,000 | 2.0M |  50% | **41** | **42** | 1,536 |
| 2,000 | 4.0M | 100% | 58 | **50** | 1,653 |

<!-- end -->

</details>

## The authors' method and its parallel version

The paper behind this package (Lin et al. 2011) comes with a Fortran program, SelInv. We read that program and the papers
it builds on, and wrote the same steps in Rust. In R they are `method = "selinv2011"` and `method = "leftlooking"`.
**The original programs were not compiled or run, so nothing here says how fast they are.**

For a factorization $`Q = L D L^\top`$, both start from the same formulas. With $`C`$ the columns of one block and $`S`$ the rows
below it that are not zero:

```math
\hat L_{S,C} = L_{S,C}\, L_{C,C}^{-1}, \qquad
Z_{S,C} = -Z_{S,S}\, \hat L_{S,C}, \qquad
Z_{C,C} = L_{C,C}^{-\top} D_C^{-1} L_{C,C}^{-1} - \hat L_{S,C}^\top Z_{S,C}, \qquad Z = Q^{-1} .
```

| Step | `selinv2011` | Default |
|---|---|---|
| Order of the rows | multiple minimum degree (Liu) | approximate minimum degree, or nested dissection if that saves much work |
| Blocks | columns with exactly the same pattern | also merges nearly equal ones |
| Factorization | $`LDL^\top`$ of Ng and Peyton, no pivoting | Cholesky, or $`LDL^\top`$ with pivoting inside blocks |
| $`Z_{S,S}\hat L_{S,C}`$ | many small products, in place | copies $`Z_{S,S}`$ into one array, one large product |

Milliseconds, or seconds where marked:

<!-- table: published -->

| Matrix | n | Default<br>one core | Default<br>ten cores | `selinv2011`<br>one core | `selinv2011`<br>ten cores | `leftlooking`<br>one core | `leftlooking`<br>ten cores |
|:---|---:|---:|---:|---:|---:|---:|---:|
| Chain | 1,000,000 | 156 | 155 | 250 | 251 | 175 | 176 |
| Nested effects | 1,000,003 | 216 | 218 | 329 | 337 | 269 | 268 |
| 2D grid | 1,000,000 | 1,108 | 730 | 1,679 | 1,151 | 1,260 | 1,742 |
| 2D SPDE | 1,000,000 | 3,527 | 2,546 | 6,122 | 4,366 | 3,617 | 2,573 |
| 3D grid | 97,336 | 1,549 | 1,290 | 2,497 | 1,809 | 1,598 | 1,350 |
| Crossed effects | 99,750 | 1,003 | 890 | 61 s | 61 s | 1,043 | 942 |
| Irregular mesh | 136,728 | 566 | 408 | 897 | 637 | 603 | 453 |

<!-- end -->

* **The default is faster**, by 1.6x (median, n of at least 10,000).
* The largest gaps come from the ordering step. With the crossed random effects of the scenarios, the ordering takes about 1.27 of the
  1.3 s; given another order, the same method needs 0.03 s.
* **The parallel version** (Jacquelin et al. 2016) splits the inversion into tasks that wait only for the results they
  need. `leftlooking` uses the default ordering and factorization, then this scheme. It needs a second copy of the factor. Here it was never faster
  than the default, and with ten cores 1.2x slower (median). The paper reports good speedups on 16 to 60 cores of server processors, which we could not test.
* The default is parallel in a simpler way: independent branches of the elimination tree run at the same time, and
  large matrix products are split into tiles.
* We added checks the original does not have: a result that may be inaccurate is an error. Rows with very many nonzeros are ordered last, which the original does not do.

## The methods

| Method | What it is | What it returns | CRAN downloads per month |
|---|---|---|---|
| [TMB](https://cran.r-project.org/package=TMB) | engine for random-effects models (glmmTMB is built on it); block algorithm. `TMB:::solveSubset`, internal | all computed entries, or the diagonal | 66,000 |
| [INLA](https://www.r-inla.org) | Bayesian inference for latent Gaussian models. `inla.qinv` starts an external program, about 0.18 s per call; one column after another with its built-in solver | entries on the pattern | not on CRAN |
| [mgcv](https://cran.r-project.org/package=mgcv) | additive models. `mgcv:::isa`, internal, column by column | all computed entries, left in elimination order | 109,000 |
| [Matrix](https://cran.r-project.org/package=Matrix) | R's sparse matrix package. `solve(Q)` has no selected inversion | the whole inverse | 272,000 |
| [sparseinv](https://cran.r-project.org/package=sparseinv) | the classic C code by T. Davis, column by column | all computed entries | 1,300 |
| [LMMsolver](https://cran.r-project.org/package=LMMsolver) | linear mixed models; differentiates the Cholesky factorization by blocks. Internal function | derivatives, from which the entries follow | 1,400 |
| [excursions](https://cran.r-project.org/package=excursions) | regions where a random field exceeds a level; needs variances for that, column by column | the diagonal only | 900 |

Downloads are for the whole package, 26 November to 25 December 2026, and say little about the use of these functions.
sTiles is not included: its solver is a separate download with its own licence terms. INLA seems to have
used its built-in solver TAUCS here: asking for TAUCS gives the same times as the default.

### Why excursions looks good on chains

On long chains and trends, `excursions.variances` is only about 1.3x slower than selinv, and on the spline problem slightly faster.
Its source shows why:

* **It returns only the diagonal.** So it must be compared with `sparse_inv_diag`, as in the tables here, not with methods that return
  all entries.
* **It loops over single columns.** With a few entries per column of the factor, there is nothing that the block algorithm of
  selinv or TMB could speed up, and a plain loop has little overhead.

As soon as columns of the factor get longer, the same loops fall behind: 38 s against 0.84 s on the 2D grid
with n = 1,000,000. With completely full rows, as in the nested model, its time grows with the square of n,
because it scans the full row again for every column.

**It can also return wrong variances.** The C++ code decides whether the factor is stored as an upper or a lower triangle by
checking if the last column has a single entry. If the row ordered last is not connected to any other, an upper triangle
is mistaken for a lower one. This happened in five of our 51 cases, including the real map of US counties, which has islands.
For example (version 2.5.11):

```r
Q <- Matrix::sparseMatrix(c(1, 1, 2, 3), c(1, 2, 2, 3), x = c(2, -1, 2, 5), symmetric = TRUE)
excursions::excursions.variances(Q = Q)   # 0.5   0     0.2
diag(solve(as.matrix(Q)))                 # 0.667 0.667 0.2
```

## macOS and other systems

selinv has two sets of dense kernels:

| | Used | Needs |
|---|---|---|
| **Accelerate** (macOS-specific) | by default on macOS 13.3 or later | nothing, it is part of macOS |
| **Pure Rust** (portable) | on Linux and Windows, on older macOS, and on any Mac with `SELINV_PORTABLE=1` at installation | nothing |

`selinv_backend()` tells which one is active. Results agree up to rounding. On this Mac and one core, the pure-Rust build
is equally fast where the factor stays very sparse (chains, random effects), 1.3 to 2.6x slower on the larger 2D
problems and up to 5.3x slower where the factor fills up most (3D, random graphs), where Apple's matrix unit matters most. With ten cores the
gap shrinks to at most 1.6x.
**Speed on actual Linux or Windows machines has not been measured**, only that all tests pass there.

## How it was measured

* **Machine:** Apple M5 (4 fast and 6 slow cores, 16 GB), macOS 27.3, R 4.6.0. TMB, Matrix and the dense inverse used Apple's Accelerate
  BLAS. With the BLAS that CRAN's R uses by default, TMB is up to 13x slower, see the [README](../README.md#against-tmb-the-closest-competitor).
* **Processes:** every measurement ran in a fresh R process, one at a time, in random order within a case. Three processes, or one if
  a call takes over 2 s; a few doubtful slow results were measured three times as well. Each repeats short calls after a warm-up. Shown is the median. The slowest of the three processes was typically 1.2% slower than the
  fastest, and below 5% in nine out of ten. Still, do not take
  differences below about 10% seriously.
* **Limits:** 70 s for a whole process. `solve` and the dense inverse are not run where 16 n² bytes, the result and its work
  space, exceed 10 GB, which is from about n = 25,000. Nothing else is left out.
* **Several cores:** ten threads, or four for mgcv and excursions. Threads of Accelerate were set to ten for the packages that use it.
* **Accuracy:** in one process per case, the diagonal was compared with independent solves with one correction step at five positions,
  made with the Matrix package. Entries off the diagonal are checked in the package's tests, not here. The largest relative error of any
  method was 3e-11, apart from the results marked "wrong".
* **Not timed:** converting mgcv's and LMMsolver's results to the original order. The TMB, mgcv and LMMsolver functions are internal.
* **Versions:** Matrix 1.7-5, TMB 1.9.27, INLA 26.08.07, LMMsolver 1.0.14.1, excursions 2.5.11, sparseinv 0.1.4, mgcv 1.9-5 (the
  OpenMP build, also for one core, where it is faster than the 1.9-4 that comes with R).
* **Who made this:** the benchmark was written together with selinv, on the computer where selinv was developed. A few of selinv's
  internal settings (when to use threads, when to use nested dissection) were tuned on grids and meshes like the ones here, not on separate matrices.
* **What this does not show:** other machines, and confidence intervals. A comparison with TMB on 21 problems with confidence intervals
  is in the [README](../README.md#against-tmb-the-closest-competitor).
* **Raw data:** `bench/results/full.csv`, all runs with their outcome in `full.status.csv`. To reproduce (about two hours):

```sh
Rscript bench/scaling/run.R bench/results/full.csv 3     # continues where it stopped if interrupted
python3 bench/scaling/build_page.py                      # tables and figures
```

## Sources

* L. Lin, C. Yang, J. Meza, J. Lu, L. Ying, W. E. SelInv: an algorithm for selected inversion of a sparse symmetric matrix. ACM TOMS 37(4):40, 2011.
  The authors' Fortran program (Lawrence Berkeley National Laboratory, BSD-style licence) was read, not copied.
* M. Jacquelin, L. Lin, W. Jia, Y. Zhao, C. Yang. A left-looking selected inversion algorithm and task parallelism on shared memory
  systems. arXiv:1604.02528, 2016.
* E. Ng, B. Peyton. Block sparse Cholesky algorithms on advanced uniprocessor computers. ORNL/TM-11960, 1991.
* J. Liu. Modification of the minimum-degree algorithm by multiple elimination. ACM TOMS 11(2), 1985.
