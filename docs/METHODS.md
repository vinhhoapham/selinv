# Computing selected entries of the inverse of a large sparse symmetric matrix: survey (2026-12-26)

Evidence tags. **[V]** read on a page/PDF/source file opened today (many HTML pages were read through a summarising fetch tool, not verbatim). **[S]** only a search-result summary, page not opened. **[M]** from memory, not checked. **[D]** derived here, not stated by a source.
Notation: n = dimension, L = Cholesky factor, k = number of samples/probes, b/a = block size / arrow size.

## 1. Costs that apply to every exact factor-based method
| Problem | Factor time | Selected inversion time | Memory (L + inverse on L's pattern) | Source |
|---|---|---|---|---|
| quasi-1D / fixed bandwidth w | O(n) (O(n w^2) [D]) | O(n) | O(n w) [D] | Panua manual [V, R6] |
| 2D mesh | O(n^1.5) | O(n^1.5) | O(n log n) | Xia Table 2 [V, R10] |
| 3D mesh | O(n^2) | O(n^2) | O(n^(4/3)) | Xia Table 2 [V, R10] |
- [D] n x10 means about x32 time and just over x10 memory in 2D, but x100 time and x22 memory in 3D. These hold for nested-dissection-like orderings.
- One solve per column costs O(n^2) in 2D and O(n^(7/3)) in 3D, against O(n^1.5) and O(n^2) for selected inversion [V, R1].
- In practice memory, not time, is the wall in 3D: n = 500,000 (3D lattice x 5 variables) needed 55 GB [V, R12].
- The recursion is closed on the pattern of L, so diag and entries on A's pattern come free. Entries outside L need extra solves, or a factor pattern enlarged with the requested graph [V, R12].

## 2. Exact direct methods
| Method / software | Idea | Returns | Cost | Language, licence, platform, status | Good / bad | Ref |
|---|---|---|---|---|---|---|
| Takahashi 1973, Erisman-Tinney 1975 (column by column) | Backward recursion from LDL^T | Entries on pattern of L | Similar to factorization [V, R12]; section 1 | Algorithm; many codes | Good: small n, very sparse L. Bad: big fronts (no BLAS-3) [D] | R1, R12 |
| SelInv (Lin et al. 2011) | Same recursion on supernodes with dense kernels | Pattern of L | O(n^1.5) 2D, O(n^2) 3D [V]. 2009-era core: pwtk n=218k 14.6 s, G3_circuit n=1.59M 219 s, both excluding factorization [V] | Fortran; bundled BSD-style [V, R3] | Default for general sparse problems that fit in RAM | R1 |
| `selinv` (PyPI) 1.0.2, Sep 2026 | Python wrapper of SelInv | diag, or L pattern | as SelInv | BSD-3; Linux wheels, macOS source build, Windows untested [V] | Easy Python route. Entries off the pattern read as 0, not as missing [V] | R3 |
| SelectedInversion.jl | Supernodal and simplicial, on CHOLMOD factors | Pattern of L, or diag | About one CHOLMOD factorization: ecology2 n=1M 1.4 s, G3_circuit 6.6 s (M1 Max) [V] | Julia >= 1.10, MIT, commit Oct 2026 [V] | Strong open desktop baseline | R2 |
| TMB inverse subset | Supernodal recursion (DTRSM/DSYMM/DPOTRI/DGEMM); simplicial fallback | Pattern of L / Hessian | section 1 | C/C++, GPL-2 file, active Dec 2026 [V] | Good reference code. Used for log-det gradients | R14 |
| `sparseinv` (Davis, SuiteSparse) | Takahashi in C, non-supernodal [D from source/docs] | Pattern of L+U | section 1 | MATLAB/C, BSD-3; real only [V]. R package `sparseinv` 0.1.4 (Jul 2026), GPL >= 2.1 [V] | Good: small/medium n. Bad: large 3D | R4 |
| cholmod-extra `spinv` | Sparse inverse from a CHOLMOD factor | Pattern of A / L | section 1 | C, GPL-2+; only simplicial LDL, real [V]; last commit Nov 2023 | Small to medium n; stale | R5 |
| CHOMPACK `projected_inverse` | Supernodal-multifrontal, chordal matrices | Chordal pattern (= L) | section 1 [D] | Python/C, GPL-3, commit Mar 2026 [V] | Python with autodiff-like needs; copyleft | R19 |
| Panua PARDISO-INV 8.2 | Parallel (threaded) supernodal selected inversion, phase -22 | Pattern of L; IPARM(36)=0 overwrites L (saves memory), 1 keeps it [V] | O(n), O(n^1.5), O(n^2) for 1D/2D/3D [V] | Closed, licence file needed; Linux/Windows/macOS incl. Arm [V]; release Feb 2024 | Usual reference to beat on shared memory. **Intel MKL PARDISO lacks it** [S] | R6 |
| MUMPS ICNTL(30) | Pruned triangular solves for each requested entry | **Any** requested entries, as sparse RHS | No closed form given; grows with number of requests | Fortran/MPI, CeCILL-C, 5.9.2 Nov 2026 [V] | Good: few or off-pattern entries. Bad: whole diagonal / pattern (PSelInv paper reports beating it) [V, R8] | R7 |
| PSelInv / PEXSI 2.0 (with SuperLU_DIST) | Distributed-memory SelInv; symmetric and unsymmetric | Pattern of L+U | section 1; scales to 4,096 cores [V] | C++/MPI, BSD [V]. Called "not actively maintained" by the sTiles author [V, R9] | Only when one node's RAM is too small. On one node PARDISO was faster in every stage: about 7x numeric factorization, 2-30x inversion [V, R20] | R8 |
| sTiles | Tile Cholesky + tile selected inversion, static schedule, optional GPU | Requested tiles; diag or element getters | O(B^2 n b^2) for bandwidth of B tiles [V] | C core as prebuilt binaries, "free for research and academic use"; R wrapper MIT on CRAN (Dec 2026); Linux/macOS/Windows [V] | Good: banded + arrowhead, density > 1% (up to 13.5x vs Panua, authors' tests). Bad: density < 0.1%, where PARDISO wins [V] | R9 |
| Serinv (and INLA_BTA, DALIA) | Block Cholesky + block recursion for block-tridiagonal-arrowhead (BTA) | Blocks of the BTA pattern | O(N_b b^3), N_b = number of blocks; linear in time steps [V]; memory O(N_b b (b+a)) [D] | Python, NumPy/CuPy, MPI/NCCL, BSD-3 (GitHub), last commit Aug 2025 | Good: space-time models, GPUs (71x vs CPU PARDISO on one set [V]). Bad: BTA density < about 3%: PARDISO faster on CPU [V] | R11 |
| RGF (recursive Green's function) | Block-tridiagonal special case, two sweeps | Diagonal and off-diagonal blocks | O(N_b b^3) [D] | Technique, in-house codes [M] | Good: long thin 1D-like. Bad: 2D/3D with wide blocks | R11 |
| FIND / FIND-SS | Nested dissection, each cluster's complement eliminated via a tree | Diagonal and nearby entries | 2D Nx x Ny: O(Nx^2 Ny) vs O(Nx^3 Ny) for best alternatives; crossover near 40x40 [V] | Research code; availability not found | Superseded by supernodal SelInv for general matrices [D] | R13 |
| Hierarchical Schur complement (Lin et al. 2009) | Nested-dissection Schur recursion; ancestor of SelInv | Diagonal | O(n^1.5) 2D, O(n^2) 3D; 2D Laplacian of n = 4.3 billion on 4,096 processors [V, in R1] | Stencil-specific code | Historical | R1 |
| YAMS / FSPAK | YAMS: supernodal factor + inverse multifrontal. FSPAK: older Takahashi code | Sparse inverse on pattern of C / L | section 1; matrix must fit in RAM [V] | Fortran, inside BLUPF90 | YAMS good with dense genomic blocks; FSPAK only small systems [V] | R15 |
| Reverse-mode AD of log det through Cholesky (LMMsolver; Smith 1995) | d logdet/dA_ij = inverse entries (x2 off-diagonal), so the reverse sweep gives weighted sums of Z on the pattern | Derivatives; seeding with A gives Z on the pattern [D] | About a small constant x factorization [D]; supernodal Ng-Peyton in LMMsolver [V] | R/C++, GPL-3, 1.0.14.1 Oct 2026 [V] | Best when only tr(A^-1 dA) is needed. Same asymptotic cost as Takahashi [D] | R16 |

**HSL:** the catalogue page lists no routine for entries of the inverse; MA57, HSL_MA87, MA48 are described as factor/solve codes [V, R17]. Absence from that page is not proof of absence.

## 3. Approximate methods
| Method / software | Idea | Returns | Cost and error | Language, licence, status | Good / bad | Ref |
|---|---|---|---|---|---|---|
| GMRF Monte Carlo | Sample x ~ N(0, A^-1), take empirical variances | Any entries | Relative RMSE sqrt(2/k): 32% at k=20 [V]. One solve per sample | Trivial with any Cholesky or CG sampler | Only for rough answers | R12 |
| Hutchinson / Bekas diagonal | diag approx mean of v * (A^-1 v) | Diagonal | 2-norm error ~ sqrt(log(1/d)/k) x off-diagonal Frobenius norm, independent of n [V, R18] | Few lines | Better than MC in one test, but can return negative variances [V, R12] | R12, R18 |
| **Rao-Blackwellized MC (Siden et al. 2018)** | Conditional variance exactly inside a block, sample only the outside | Diagonal and in-block covariances | n=500k 3D: simple 2.0% RMSE in 13 s; 1000 blocks 0.016% in 132 s, < 3 GB; exact 14.2 h (unoptimised code), 55 GB [V] | Method, easy to write; distributed C/PETSc/MUMPS version run to 1.66M unknowns (R12b) [V] | **Best option when exact does not fit.** Weaker for long-range correlation (needs larger blocks) | R12 |
| Hutch++ / XTrace / XDiag | Low-rank capture + residual sampling, leave-one-out | Trace / diagonal | Trace variance O(1/m^2) vs O(1/m) for plain Hutchinson, m matvecs [V]; each matvec is one solve; m^2 n extra | MATLAB, MIT, last commit Apr 2023 [V] | Good if A^-1 has fast spectral decay. Bad for flat spectra (typical of a well-conditioned A [D]) | R18 |
| Probing (Tang-Saad); hierarchical probing | Colour graph of A^p, one solve per colour | Diagonal (all kept entries with more colours) | Solves = number of colours, about independent of n when decay holds [V] | Research codes | Good: strong decay, well conditioned. Bad: condition number about 1e6, where it is no better than MC [V] | R21 |
| Lanczos / Krylov variance | Project A^-1 on Krylov space | Diagonal | O(k^2 n) with reorthogonalisation; monotone underestimate [V, R22] | Inside GP packages | Usually beaten by sampling at equal RMSE [V, R22] | R22 |
| Structured (HSS/low-rank) multifrontal, HIF | Compress fronts/Schur complements, then invert | Diagonal and near blocks | HSS rank r (may grow with n): inversion O(rn) 2D, O(r^1.5 n) 3D, but factorization first costs O(rn log n) 2D, O(r n^(4/3)) 3D; memory O(r^0.5 n) 3D [V, R10]. HIF: est. O(n) in 2D and 3D [V, R23] | Research codes; no packaged release found | **Only family with a better asymptotic order than supernodal at controlled error.** Needs elliptic-PDE-like low rank; large constants | R10, R23 |
| H-matrix / HODLR inverse | Full approximate inverse in hierarchical format | All entries, compressed | About n log^2 n for fixed rank [S] | H2Lib, STRUMPACK etc. exist [M]; no diagonal-of-inverse feature confirmed | Good for elliptic FEM inverses; overkill for diag only | - |
| Incomplete LDL^T + selected inversion, Neumann, SPAI (Sep 2026) | Recursion on a dropped factor, low-rank correction | Entries on ILDL pattern | Diagonal error 5e-4 to 6e-2; up to 176x faster than an unnamed direct reference; tests only to n = 218k [V] | Licence not stated | Promising for ill-fitting 3D; error hard to certify | R24 |
| Vecchia + selected inversion | Sparse approximate Cholesky of a GP precision, then Takahashi | Marginal variances | O(n m^3) build, O(n m^2) selected inverse for some orderings [V] | GPvecchia (R), commit Jan 2026 | For dense-kernel GPs, not for a given sparse A | R25 |

## 4. What statistics packages do
| Package | Internals | Tag |
|---|---|---|
| R-INLA / GMRFLib | `inla.qinv` returns diagonal + neighbours. TAUCS path: own sequential Takahashi. PARDISO path: parallel selected inversion, pays off for latent size >= about 1e4, mostly 3D | [V, R26] |
| R-INLA + sTiles | sTiles targets INLA workloads; whether it is the default solver now is not confirmed | not verified |
| TMB, glmmTMB (AGPL-3, built on TMB) | Laplace gradient = trace with inverse subset on Hessian pattern; CHOLMOD supernodal; second-order reverse mode not implemented | [V, R14] |
| lme4 | Fit needs only log det. `condVar`: one dense block of solves per grouping level, no selected inversion (merPredD::condVar) | [V, R27] |
| LMMsolver | Reverse-mode AD of supernodal Cholesky instead of explicit Takahashi | [V, R16] |
| BLUPF90 | FSPAK or YAMS (`OPTION use_yams`); Monte Carlo REML / iterative programs suggested when it does not fit | [V, R15] |
| DMU | DMUAI uses FSPAK (sparse) or LAPACK (dense); DMU4 needs all non-zeros in memory; DMU5 is PCG | [V, R28] |
| ASReml | Average-information REML with sparse matrix methods; selected inverse surely used but no page describing it was opened | [M] |
| mgcv | Has an internal, undocumented inverse subset (`mgcv:::isa`, simplicial), found in the installed package | [V] |
| spam | `solve`/`chol2inv` give the inverse; manual mentions no partial inverse. LGPL-2 or BSD-3 | [V] |
| Matrix | Manual has no hit for "sparse inverse" or "selected inverse"; `chol2inv` gives a full inverse in a sparse class | [V] |
| GPBoost (Apache-2.0, C++/R/Python, Dec 2026) | Vecchia-Laplace: CG + simulation for predictive variances, often > 10x faster than Lanczos at equal RMSE | [V, R22] |
| Stan / brms | Stan's sparse chapter covers CSR conversion and sparse matrix x vector only, so no sparse Cholesky there; brms inherits this [M] | [V] / [M] |
| scikit-sparse 0.5 | `inv()` is the whole inverse (csc_array); no `spinv` in the source checked | [V] |
| PyTorch / JAX | `gabp-sparse-inv` 0.4.1: self-described reference implementation, not high-performance | [V, R29] |

## 5. Choosing
- n up to about 1e4, or density high: dense or simplicial is enough [D].
- General sparse 1D/2D, and 3D that fits in RAM: supernodal (or tile) selected inversion. Nothing exact found has a better order.
- Banded or arrowhead, density > 1%, or GPU: tile or BTA methods. Same order, better constants.
- A few arbitrary entries: pruned solves (MUMPS). Only traces with dA: AD or pattern dot product.
- 3D beyond RAM: block RBMC first; HSS/HIF if the matrix is PDE-like; probing if decay is strong.
- Memory tricks for exact codes: overwrite L with Z (Panua default), good nested-dissection ordering.

## 6. Not verified
Rothberg and Gupta 1994 (block fan-out Cholesky; the copy found needs a login, related reports were read instead); Takahashi 1973, Erisman-Tinney 1975, Smith 1995 originals; MUMPS inverse-entry papers (HAL blocked the fetch; the manual was read instead); ASReml internals; H2Lib/STRUMPACK features; FIND code availability; PARDISO prices; INLA's current default solver; independent (non-author) sTiles and Serinv benchmarks; R/Julia HODLR tools.

## 7. References
- R1 SelInv, ACM TOMS 37(4):40, 2011: https://math.berkeley.edu/%7Elinlin/publications/selinv.pdf
- R2 https://github.com/timweiland/SelectedInversion.jl ; https://timweiland.github.io/SelectedInversion.jl/dev/supernodal_matrix/
- R3 https://pypi.org/project/selinv/
- R4 https://github.com/DrTimothyAldenDavis/SuiteSparse (MATLAB_Tools/sparseinv) ; https://cran.r-project.org/web/packages/sparseinv/index.html
- R5 https://github.com/jluttine/cholmod-extra
- R6 https://panua.ch/static/manual/manual.pdf ; https://panua.ch/pardiso/ ; MKL thread [S]: https://community.intel.com/t5/Intel-oneAPI-Math-Kernel-Library/selected-inversion-with-pardiso/m-p/1030754
- R7 https://mumps-solver.org/doc/userguide_5.9.2.pdf (sections 3.18, 5.18) ; https://mumps-solver.org/index.php?page=features
- R8 PSelInv: https://ar5iv.labs.arxiv.org/html/1404.0447 ; https://pexsi.readthedocs.io/en/latest/introduction.html
- R9 sTiles: https://arxiv.org/html/2504.19171v2 ; https://esmail-abdulfattah.github.io/sTiles/ ; https://cran.r-project.org/web/packages/sTiles/index.html ; talk: https://esmail-abdulfattah.github.io/sTiles/presentations/SIAMPP26/index_talk2.html
- R10 Xia et al. 2015, SIMAX 36(3): https://www.math.purdue.edu/~xiaj/work/diaginv.pdf
- R11 Serinv: https://arxiv.org/html/2503.17528v1 ; https://github.com/vincent-maillou/serinv ; DALIA: https://arxiv.org/html/2507.06938
- R12 Siden et al. 2018: https://arxiv.org/pdf/1705.08656 ; R12b distributed RBMC: https://arxiv.org/html/2309.05435v2
- R13 FIND: https://arxiv.org/abs/1104.0623
- R14 TMB: https://ar5iv.labs.arxiv.org/html/1509.00660 ; https://github.com/kaskr/adcomp (TMB/src/solve_subset.c, tmbutils/newton.hpp) ; https://cran.r-project.org/web/packages/glmmTMB/index.html
- R15 https://masuday.github.io/blupf90_tutorial/largescale_reml.html
- R16 Boer 2023: https://edepot.wur.nl/637326 ; https://cran.r-project.org/web/packages/LMMsolver/index.html
- R17 https://www.hsl.rl.ac.uk/catalogue/
- R18 XTrace/XDiag: https://arxiv.org/html/2301.07825v2 ; https://github.com/eepperly/XTrace ; Hutchinson diagonal bound: https://arxiv.org/abs/2208.03268
- R19 https://chompack.readthedocs.io/en/latest/documentation.html ; https://github.com/cvxopt/chompack
- R20 Verbosio thesis 2019 (PARDISO vs PSelInv, ch. 5): https://sonar.ch/documents/318877/files/2019INFO002.pdf
- R21 Tang-Saad: https://www-users.cse.umn.edu/~saad/PDF/umsi-2010-42.pdf ; hierarchical probing: https://ar5iv.labs.arxiv.org/html/1302.4018
- R22 GPBoost iterative: https://arxiv.org/html/2310.12000v4 ; https://github.com/fabsig/GPBoost
- R23 HIF: 2D https://ar5iv.labs.arxiv.org/html/2105.09200 ; 3D https://arxiv.org/abs/2307.01060
- R24 https://arxiv.org/html/2609.11363
- R25 https://ar5iv.labs.arxiv.org/html/1805.03309
- R26 https://ar5iv.labs.arxiv.org/html/2204.04678 ; https://www.r-inla.org/learnmore/docs/reference/qinv.html
- R27 https://github.com/lme4/lme4 (src/predModule.cpp)
- R28 https://dmu.ghpc.au.dk/dmu/DMU/Guide/html/modules.html
- R29 https://discuss.pytorch.org/t/released-gabp-sparse-inv-0-4-1-differentiable-selected-inversion-in-pytorch/225573
