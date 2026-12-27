# Benchmark protocol

How `selinv` is compared with other solvers on an Apple M5 (4 fast + 6 efficiency cores, 16 GB). Numbers in [ ] refer to the sources at the end; all were opened unless marked otherwise. **(ours)** marks a choice made for this project without a source.

## Protocol

### A. Timing

1. **Discard a warm-up.** In every process, call each method once untimed; the first call sets up state on demand [1]. Load all packages before the clock starts (ours).
2. **Repeat whole processes, not only calls.** Runs inside one process share whatever that process was dealt (memory placement, for example). Use 10 fresh R processes per problem, each with 5 timed calls per method. Repeating processes is advised by [2, 3]; the counts 10 and 5 are ours. [3] derives the best split from a pilot run that measures the variation at each level.
3. **Randomize the order.** Shuffle the methods inside each process and the order of (problem, process) jobs, with a recorded seed. [1] suggests randomizing what cannot be controlled; R's `microbenchmark` randomizes by default [4].
4. **Batch very short calls.** Time a batch and divide by its size, as criterion does [5]. Aim for at least 20 ms per batch (ours; the current script already does this).
5. **Report the median with a 95% interval, not the minimum.** Timings are skewed, so use the median and a rank-based interval, which needs more than 5 measurements [1]. Reporting only the best run can reverse a conclusion [2]. Take the median inside each process, then treat the 10 process medians as the sample: the 2nd and 9th smallest give a 97.9% interval (our binomial calculation).
6. **Judge a comparison by the interval of the ratio.** [3] argues for an interval on the ratio of times itself. Compute `time(other) / time(selinv)` within each process, then median and interval as in rule 5. Say "faster" only if the interval excludes 1 and the difference exceeds 5% (ours; criterion ignores changes below 2% by default [6]).
7. **Keep every measurement.** Do not delete outliers; robust statistics make that unnecessary [1]. Write one CSV row per timed call. For garbage collection, `bench::mark` drops affected iterations [7]; we instead collect before each timed batch and keep the time of any later collection (ours).

### B. Problems

8. **Use real matrices as well as generated ones.** The SuiteSparse maintainers warn that artificial matrices can mislead [8]. Gould, Scott and Hu took every matrix meeting two stated conditions (order above 10,000; publicly available) [9]. State our selection rule before running.
9. **Proposed set, about 20 problems (ours).** The nine generated problems in use now, plus these from Table II of the SelInv paper [10]: bcsstk14, bcsstk28, bcsstk18, bodyy6, crystm03, wathen120, thermal1, shipsec1, pwtk, parabolic_fem. Add one or two precision matrices from real mixed or spatial models. Leave out G3_circuit (197 million entries in L) because of time and memory.

### C. Fairness

10. **Same output.** Report two tables: (a) diagonal only, (b) all computed entries in the original order. `TMB:::solveSubset(diag = TRUE)` computes all entries and then takes the diagonal, so (a) alone hides part of the difference (from reading its code). MUMPS and PSelInv were compared with a stated set of requested entries [11].
11. **Same BLAS, stated for every method.** Main results use Accelerate throughout. Results with R's reference BLAS go in a separate table, since that is what CRAN users have. [9] used the vendor BLAS wherever a code could.
12. **Same thread count.** Accelerate decides on its own whether to use several threads unless told otherwise [12], and that setting applies per thread, not per process [13]. For the one-thread table set `VECLIB_MAXIMUM_THREADS=1` before the process starts, because the value may be cached [14]. Check that CPU time is close to elapsed time for every method (ours).
13. **Default settings, plus one equal-ordering run.** [9] kept the authors' defaults, because most users do. CHOLMOD tries AMD and may then try METIS [9], so also run all methods that accept a permutation with the same one. That separates ordering from kernels.
14. **No reuse unless it is measured.** Give each call a fresh matrix object, because `Matrix` stores factorizations inside it. Measure "same pattern, new values" as its own case: Serinv left analysis out of its timings because it can be shared across matrices with one pattern [15].

### D. What to report

15. **Phases.** Analysis (ordering + symbolic), factorization and inversion separately, plus the total [9]. Published work often times inversion alone ([10] Table IV, [16]); do not compare such numbers with our totals.
16. **Fill.** n, nnz(A), nnz(L) and flops per problem; [9] reports factor entries and memory, [10] flop rates.
17. **Failures.** Limit each call to 10 s, enforced from outside the process (ours). [9] counts a code over its limit as failed. List every failure and show the count beside each average: averaging only solved problems favours codes that fail on the hard ones [17].
18. **Summary over problems.** Shifted geometric mean of times, shift 1 ms (ours); the shift stops tiny problems from dominating [17]. Prefer averaging times to averaging ratios [1].
19. **Performance profiles** [18] show, per method, the share of problems solved within a factor f of the best; failures count as infinitely slow. With more than two methods they cannot rank those that are not best [19], so draw selinv against each competitor separately. With 20 problems each step is 5%.
20. **Accuracy.** Check every method against a reference that is not a competitor: refined column solves on a random sample of columns (ours). [9] rejects results with a large residual.
21. **Setup.** Record chip, OS, compiler, R and package versions, BLAS, threads, seed, power state and all varied factors [1].

### E. Apple silicon

22. **Do not lower the priority.** On M4, threads at high quality of service behaved like fast cores and "utility" threads like efficiency cores [20]. Run in the foreground, without `nice` or `taskpolicy`.
23. **More than 4 threads mixes core types.** [20] measured near-linear scaling to 4 threads on M4, then roughly an efficiency core's worth per extra thread. Report 1 and 4 threads; label 8 as mixed.
24. **Matrix units are shared.** [20] infers two on M4, and four threads gave no more matrix throughput than one. Expect little thread scaling in dense blocks. Whether M5 is the same is unverified.
25. **Power and heat.** Mains power, Low Power Mode off (it lowers clock speed [21]). Record `pmset -g therm` before and after. Repeat one fixed `selinv` problem about every 2 minutes; if it drifts by more than 5%, repeat the run (ours).

### Time budget (planned beforehand; the actual run took 24 minutes)

20 problems x 10 processes x about 4 s (R start, 1 warm-up and 5 calls of the fast methods) is about 13 minutes. `sparseinv` and `mgcv` need up to 7 s a call on large problems: run them in 3 processes with one call each and report the range, no interval. Problems over 0.5 s a call: 6 processes, 1 call (smallest to largest is then a 96.9% interval). If the total passes 20 minutes, drop calls per process before dropping processes.

## How published work reports selected inversion

| Work | Problems | Baseline | Reported |
|---|---|---|---|
| SelInv 2011 [10] | 14 Harwell-Boeing / Florida matrices | one solve per column, 3 h limit | seconds and flop rate per phase; no repetition count found |
| PSelInv [11] | same collections plus electronic structure | MUMPS | scaling tests: mean of 10 runs, standard deviation |
| Serinv 2025 [15] | block-tridiagonal arrowhead, synthetic and climate | PARDISO, MUMPS | median of 10-20 runs, 95% interval, factorization + inversion |
| sTiles 2025 [16] | arrowhead, n up to 500,200 | PARDISO | inversion only, each case run once |
| INLA + PARDISO 2019 [22] | one synthetic 3D space-time matrix | none | factorization and inversion time against cores |
| SelectedInversion.jl [23] | none | none | documentation gives no timings |

## Where the benchmark in this repository deviates

`bench/compare/` implements the rules above, except:

1. **Problems (8, 9).** 17 generated problems and 4 based on real data that ships with R
   packages. The matrices of the SelInv paper were not downloaded.
2. **Phases (15).** Only the Rust suite reports analysis, factorization and inversion separately.
3. **Threads (23).** The R comparison uses one thread; 1 to 10 threads are in the Rust suite.
4. **Slow packages.** INLA, sparseinv and mgcv: 3 processes, one call each, no intervals.
5. **Reference BLAS:** 6 processes, so the interval runs from the smallest to the largest value.
6. **`bench/entries.R` and the Rust suites** use one process and report medians only.

## Sources

1. Hoefler, Belli. *Scientific Benchmarking of Parallel Computing Systems.* SC15, 2015. https://htor.inf.ethz.ch/publications/img/hoefler-scientific-benchmarking.pdf
2. Georges, Buytaert, Eeckhout. *Statistically Rigorous Java Performance Evaluation.* OOPSLA 2007. https://dri.es/files/oopsla07-georges.pdf
3. Kalibera, Jones. *Quantifying Performance Changes with Effect Size Confidence Intervals.* 2020. https://arxiv.org/abs/2007.10899 (their ISMM 2013 paper *Rigorous Benchmarking in Reasonable Time* did not open; only its abstract was read, https://evaluate.inf.usi.ch/node/364)
4. *microbenchmark* reference manual, CRAN. https://cran.r-project.org/web/packages/microbenchmark/refman/microbenchmark.html
5. *Criterion.rs* book, Analysis Process. https://bheisler.github.io/criterion.rs/book/analysis.html
6. *Criterion.rs* book, Command-Line Output. https://bheisler.github.io/criterion.rs/book/user_guide/command_line_output.html
7. *bench* reference, `mark()`. https://bench.r-lib.org/reference/mark.html
8. *SuiteSparse Matrix Collection*, About (Davis, Hu, Kolodziej). https://sparse.tamu.edu/about
9. Gould, Scott, Hu. *A Numerical Evaluation of Sparse Direct Solvers for the Solution of Large Sparse Symmetric Linear Systems of Equations.* ACM TOMS 33(2):10, 2007. https://numerical.rl.ac.uk/media/people/nick-gould/GoulHuScot07_toms.pdf
10. Lin, Yang, Meza, Lu, Ying, E. *SelInv.* ACM TOMS 37(4):40, 2011. https://doi.org/10.1145/1916461.1916464
11. Jacquelin, Lin, Yang. *PSelInv: the Symmetric Case.* 2014 preprint, ACM TOMS 43(3):21, 2016. https://arxiv.org/abs/1404.0447
12. Apple. *BLAS_THREADING.* https://developer.apple.com/documentation/accelerate/blas_threading
13. Apple. *BLASSetThreading(_:)*, macOS 15+. https://developer.apple.com/documentation/accelerate/blassetthreading(_:)
14. Apple. *ACCELERATE(7)* manual page, installed with macOS: run `man vecLib` (no web address).
15. Maillou, Gaedke-Merzhaeuser, Ziogas, Schenk, Luisier. *Serinv.* 2025. https://arxiv.org/abs/2503.17528
16. Fattah, Ltaief, Rue, Keyes. *GPU-Accelerated Parallel Selected Inversion for Structured Matrices Using sTiles.* 2025. https://arxiv.org/abs/2504.19171
17. Maher, Ralphs, Shinano. *Assessing the Effectiveness of (Parallel) Branch-and-bound Algorithms.* 2021. https://arxiv.org/abs/2104.10025
18. Dolan, More. *Benchmarking Optimization Software with Performance Profiles.* Math. Programming 91, 2002. https://arxiv.org/abs/cs/0102001
19. Gould, Scott. *A Note on Performance Profiles for Benchmarking Software.* ACM TOMS 43(2):15, 2016. https://numerical.rl.ac.uk/media/people/nick-gould/GoulScot16_toms.pdf
20. Remke, Breuer. *Hello SME!* 2024. https://arxiv.org/abs/2409.18779
21. Oakley. *Power throttle.* Eclectic Light Company, 2025. https://eclecticlight.co/2025/01/12/last-week-on-my-mac-power-throttle/
22. van Niekerk, Bakka, Rue, Schenk. *New Frontiers in Bayesian Modeling Using the INLA Package in R.* 2019. https://arxiv.org/abs/1907.10426 (read on ar5iv)
23. Weiland. *SelectedInversion.jl* documentation. https://timweiland.github.io/SelectedInversion.jl/dev
