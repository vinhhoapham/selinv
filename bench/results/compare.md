# Results of the R comparison

Time in ms: median over processes of each process's median. Ratios are computed within
processes; brackets are 95% (or slightly wider) intervals. One thread, Accelerate BLAS unless stated.

### All computed entries, original order

| Problem | n | nnz(L) | selinv, ms | TMB, ms | TMB / selinv | Faster |
|---|---|---|---|---|---|---|
| ar1_100 | 100 | 199 | 0.044 | 0.054 | 1.20 [1.18, 1.35] | selinv |
| grid2d_7 | 49 | 255 | 0.043 | 0.047 | 1.08 [0.96, 1.14] | tie |
| lund_a | 147 | 2,339 | 0.12 | 0.14 | 1.16 [1.09, 1.17] | selinv |
| nested_1k | 1,102 | 4,303 | 0.25 | 0.36 | 1.41 [1.38, 1.42] | selinv |
| crossed_500 | 525 | 4,921 | 1.2 | 1.1 | 0.95 [0.93, 0.97] | TMB |
| koenker_ng | 712 | 7,441 | 0.47 | 0.58 | 1.25 [1.15, 1.30] | selinv |
| spde_30 | 900 | 31,524 | 0.98 | 1.4 | 1.37 [1.34, 1.41] | selinv |
| grid3d_10 | 1,000 | 32,190 | 1.1 | 1.6 | 1.51 [1.48, 1.54] | selinv |
| counties | 3,111 | 43,652 | 2.6 | 3.2 | 1.22 [1.21, 1.23] | selinv |
| grid2d_60 | 3,600 | 59,765 | 2.1 | 3.5 | 1.62 [1.60, 1.68] | selinv |
| crossed_5k | 5,250 | 85,377 | 19 | 18 | 0.95 [0.93, 0.97] | TMB |
| nested_20k | 22,002 | 86,003 | 4.5 | 6.7 | 1.48 [1.47, 1.50] | selinv |
| ar1_100k | 100,000 | 199,999 | 15 | 31 | 2.03 [1.96, 2.11] | selinv |
| mixed_5k | 5,040 | 205,820 | 9.7 | 13 | 1.36 [1.34, 1.37] | selinv |
| mesh_2k | 4,139 | 283,531 | 8.2 | 11 | 1.40 [1.38, 1.42] | selinv |
| world | 15,260 | 302,974 | 12 | 17 | 1.37 [1.35, 1.38] | selinv |
| densish_1k | 1,000 | 500,449 | 14 | 9.7 | 0.70 [0.67, 0.71] | TMB |
| spde_100 | 10,000 | 611,627 | 14 | 22 | 1.56 [1.52, 1.58] | selinv |
| grid3d_25 | 15,625 | 2,406,646 | 52 | 113 | 2.16 [2.15, 2.20] | selinv |
| grid2d_300 | 90,000 | 2,928,059 | 72 | 137 | 1.89 [1.84, 1.98] | selinv |
| mesh_20k | 39,494 | 4,626,930 | 117 | 206 | 1.77 [1.70, 1.91] | selinv |

Wins: selinv 17, TMB 3, ties 1. Shifted geometric mean (shift 1 ms): selinv 5.3 ms, TMB 6.9 ms. Share of problems within a factor 1.5 (2) of the faster one: selinv 100% (100%), TMB 67% (90%).

### Diagonal only

| Problem | n | nnz(L) | selinv, ms | TMB, ms | TMB / selinv | Faster |
|---|---|---|---|---|---|---|
| ar1_100 | 100 | 199 | 0.030 | 0.034 | 1.16 [1.15, 1.18] | selinv |
| grid2d_7 | 49 | 255 | 0.029 | 0.027 | 0.92 [0.90, 0.96] | TMB |
| lund_a | 147 | 2,339 | 0.095 | 0.090 | 0.95 [0.93, 0.98] | TMB |
| nested_1k | 1,102 | 4,303 | 0.22 | 0.26 | 1.17 [1.16, 1.18] | selinv |
| crossed_500 | 525 | 4,921 | 1.1 | 1.0 | 0.91 [0.90, 0.92] | TMB |
| koenker_ng | 712 | 7,441 | 0.40 | 0.42 | 1.05 [1.01, 1.08] | tie |
| spde_30 | 900 | 31,524 | 0.83 | 0.90 | 1.08 [1.05, 1.10] | selinv |
| grid3d_10 | 1,000 | 32,190 | 0.89 | 1.1 | 1.22 [1.19, 1.26] | selinv |
| counties | 3,111 | 43,652 | 2.3 | 2.4 | 1.00 [1.00, 1.01] | tie |
| grid2d_60 | 3,600 | 59,765 | 1.8 | 2.3 | 1.29 [1.28, 1.31] | selinv |
| crossed_5k | 5,250 | 85,377 | 18 | 17 | 0.92 [0.91, 0.94] | TMB |
| nested_20k | 22,002 | 86,003 | 4.2 | 5.0 | 1.21 [1.18, 1.22] | selinv |
| ar1_100k | 100,000 | 199,999 | 14 | 21 | 1.50 [1.48, 1.50] | selinv |
| mixed_5k | 5,040 | 205,820 | 8.9 | 13 | 1.43 [1.41, 1.44] | selinv |
| mesh_2k | 4,139 | 283,531 | 6.8 | 7.5 | 1.10 [1.09, 1.11] | selinv |
| world | 15,260 | 302,974 | 11 | 12 | 1.09 [1.08, 1.10] | selinv |
| densish_1k | 1,000 | 500,449 | 12 | 9.0 | 0.74 [0.73, 0.74] | TMB |
| spde_100 | 10,000 | 611,627 | 11 | 14 | 1.24 [1.22, 1.27] | selinv |
| grid3d_25 | 15,625 | 2,406,646 | 40 | 82 | 2.07 [2.05, 2.08] | selinv |
| grid2d_300 | 90,000 | 2,928,059 | 57 | 81 | 1.41 [1.39, 1.42] | selinv |
| mesh_20k | 39,494 | 4,626,930 | 89 | 103 | 1.16 [1.15, 1.17] | selinv |

Wins: selinv 14, TMB 5, ties 2. Shifted geometric mean (shift 1 ms): selinv 4.7 ms, TMB 5.3 ms. Share of problems within a factor 1.5 (2) of the faster one: selinv 100% (100%), TMB 95% (95%).

### New values on a known pattern, all entries

| Problem | n | nnz(L) | selinv, ms | TMB, ms | TMB / selinv | Faster |
|---|---|---|---|---|---|---|
| ar1_100 | 100 | 199 | 0.044 | 0.054 | 1.20 [1.09, 1.25] | selinv |
| grid2d_7 | 49 | 255 | 0.042 | 0.038 | 0.91 [0.89, 1.04] | tie |
| lund_a | 147 | 2,339 | 0.11 | 0.11 | 1.01 [1.00, 1.04] | tie |
| nested_1k | 1,102 | 4,303 | 0.23 | 0.29 | 1.23 [1.22, 1.27] | selinv |
| crossed_500 | 525 | 4,921 | 0.23 | 0.30 | 1.31 [1.29, 1.35] | selinv |
| koenker_ng | 712 | 7,441 | 0.35 | 0.42 | 1.22 [1.21, 1.26] | selinv |
| spde_30 | 900 | 31,524 | 0.82 | 1.1 | 1.32 [1.29, 1.37] | selinv |
| grid3d_10 | 1,000 | 32,190 | 0.81 | 1.3 | 1.60 [1.56, 1.67] | selinv |
| counties | 3,111 | 43,652 | 1.9 | 2.2 | 1.19 [1.14, 1.21] | selinv |
| grid2d_60 | 3,600 | 59,765 | 1.8 | 3.0 | 1.70 [1.66, 1.73] | selinv |
| crossed_5k | 5,250 | 85,377 | 2.8 | 5.0 | 1.73 [1.72, 1.76] | selinv |
| nested_20k | 22,002 | 86,003 | 4.4 | 5.4 | 1.21 [1.18, 1.24] | selinv |
| ar1_100k | 100,000 | 199,999 | 22 | 26 | 1.19 [1.18, 1.21] | selinv |
| mixed_5k | 5,040 | 205,820 | 9.0 | 11 | 1.24 [1.23, 1.26] | selinv |
| mesh_2k | 4,139 | 283,531 | 6.8 | 9.5 | 1.41 [1.39, 1.42] | selinv |
| world | 15,260 | 302,974 | 10 | 13 | 1.29 [1.28, 1.31] | selinv |
| densish_1k | 1,000 | 500,449 | 13 | 7.2 | 0.56 [0.54, 0.56] | TMB |
| spde_100 | 10,000 | 611,627 | 13 | 20 | 1.57 [1.55, 1.59] | selinv |
| grid3d_25 | 15,625 | 2,406,646 | 40 | 69 | 1.74 [1.71, 1.95] | selinv |
| grid2d_300 | 90,000 | 2,928,059 | 74 | 129 | 1.72 [1.69, 1.77] | selinv |
| mesh_20k | 39,494 | 4,626,930 | 103 | 188 | 1.78 [1.71, 1.89] | selinv |

Wins: selinv 18, TMB 1, ties 2. Shifted geometric mean (shift 1 ms): selinv 4.3 ms, TMB 5.5 ms. Share of problems within a factor 1.5 (2) of the faster one: selinv 95% (100%), TMB 67% (100%).

### Kernels only: input already ordered, output left in that order

| Problem | n | nnz(L) | selinv, ms | TMB, ms | TMB / selinv | Faster |
|---|---|---|---|---|---|---|
| ar1_100 | 100 | 199 | 0.044 | 0.024 | 0.54 [0.52, 0.55] | TMB |
| grid2d_7 | 49 | 255 | 0.042 | 0.016 | 0.39 [0.38, 0.40] | TMB |
| lund_a | 147 | 2,339 | 0.11 | 0.069 | 0.62 [0.61, 0.63] | TMB |
| nested_1k | 1,102 | 4,303 | 0.23 | 0.20 | 0.88 [0.87, 0.89] | TMB |
| crossed_500 | 525 | 4,921 | 0.23 | 0.26 | 1.13 [1.11, 1.14] | selinv |
| koenker_ng | 712 | 7,441 | 0.33 | 0.29 | 0.86 [0.82, 0.87] | TMB |
| spde_30 | 900 | 31,524 | 0.80 | 0.71 | 0.88 [0.87, 0.89] | TMB |
| grid3d_10 | 1,000 | 32,190 | 0.78 | 0.83 | 1.05 [1.02, 1.08] | selinv |
| counties | 3,111 | 43,652 | 1.7 | 1.6 | 0.93 [0.91, 0.94] | TMB |
| grid2d_60 | 3,600 | 59,765 | 1.7 | 2.0 | 1.15 [1.14, 1.17] | selinv |
| crossed_5k | 5,250 | 85,377 | 3.0 | 4.6 | 1.53 [1.51, 1.57] | selinv |
| nested_20k | 22,002 | 86,003 | 4.2 | 4.0 | 0.97 [0.96, 0.98] | tie |
| ar1_100k | 100,000 | 199,999 | 19 | 18 | 0.94 [0.93, 0.95] | TMB |
| mixed_5k | 5,040 | 205,820 | 9.0 | 12 | 1.32 [1.31, 1.33] | selinv |
| mesh_2k | 4,139 | 283,531 | 6.1 | 5.9 | 0.96 [0.96, 0.97] | tie |
| world | 15,260 | 302,974 | 9.8 | 9.5 | 0.97 [0.96, 0.97] | tie |
| densish_1k | 1,000 | 500,449 | 13 | 7.2 | 0.56 [0.55, 0.57] | TMB |
| spde_100 | 10,000 | 611,627 | 12 | 12 | 1.01 [1.00, 1.02] | tie |
| grid3d_25 | 15,625 | 2,406,646 | 46 | 48 | 1.05 [1.04, 1.07] | selinv |
| grid2d_300 | 90,000 | 2,928,059 | 66 | 74 | 1.11 [1.09, 1.13] | selinv |
| mesh_20k | 39,494 | 4,626,930 | 88 | 87 | 0.99 [0.98, 1.00] | tie |

Wins: selinv 7, TMB 9, ties 5. Shifted geometric mean (shift 1 ms): selinv 4.2 ms, TMB 4.2 ms. Share of problems within a factor 1.5 (2) of the faster one: selinv 81% (95%), TMB 95% (100%).

### All computed entries, on the BLAS that CRAN R ships with

| Problem | n | nnz(L) | selinv, ms | TMB, ms | TMB / selinv | Faster |
|---|---|---|---|---|---|---|
| ar1_100 | 100 | 199 | 0.045 | 0.055 | 1.21 [1.16, 1.53] | selinv |
| grid2d_7 | 49 | 255 | 0.044 | 0.049 | 1.12 [1.01, 1.17] | selinv |
| lund_a | 147 | 2,339 | 0.12 | 0.15 | 1.23 [1.20, 1.37] | selinv |
| nested_1k | 1,102 | 4,303 | 0.26 | 0.32 | 1.26 [1.22, 1.27] | selinv |
| crossed_500 | 525 | 4,921 | 1.2 | 1.1 | 0.93 [0.89, 0.95] | TMB |
| koenker_ng | 712 | 7,441 | 0.48 | 0.64 | 1.34 [1.25, 1.43] | selinv |
| spde_30 | 900 | 31,524 | 1.0 | 1.9 | 1.84 [1.77, 1.97] | selinv |
| grid3d_10 | 1,000 | 32,190 | 1.1 | 2.6 | 2.37 [2.26, 2.45] | selinv |
| counties | 3,111 | 43,652 | 2.6 | 3.6 | 1.38 [1.38, 1.40] | selinv |
| grid2d_60 | 3,600 | 59,765 | 2.1 | 4.2 | 1.95 [1.91, 2.08] | selinv |
| crossed_5k | 5,250 | 85,377 | 18 | 20 | 1.07 [1.06, 1.08] | selinv |
| nested_20k | 22,002 | 86,003 | 4.6 | 5.9 | 1.30 [1.29, 1.31] | selinv |
| ar1_100k | 100,000 | 199,999 | 15 | 28 | 1.81 [1.67, 1.83] | selinv |
| mixed_5k | 5,040 | 205,820 | 9.7 | 11 | 1.15 [1.12, 1.16] | selinv |
| mesh_2k | 4,139 | 283,531 | 8.2 | 23 | 2.83 [2.66, 2.86] | selinv |
| world | 15,260 | 302,974 | 12 | 21 | 1.65 [1.64, 1.68] | selinv |
| densish_1k | 1,000 | 500,449 | 14 | 193 | 13.52 [13.05, 13.56] | selinv |
| spde_100 | 10,000 | 611,627 | 14 | 51 | 3.55 [3.52, 3.60] | selinv |
| grid3d_25 | 15,625 | 2,406,646 | 53 | 553 | 10.55 [10.32, 10.63] | selinv |
| grid2d_300 | 90,000 | 2,928,059 | 73 | 329 | 4.50 [4.37, 5.08] | selinv |
| mesh_20k | 39,494 | 4,626,930 | 117 | 844 | 7.16 [7.02, 7.39] | selinv |

Wins: selinv 20, TMB 1, ties 0. Shifted geometric mean (shift 1 ms): selinv 5.3 ms, TMB 11.1 ms. Share of problems within a factor 1.5 (2) of the faster one: selinv 100% (100%), TMB 48% (67%).

### Other packages, all entries (3 processes, one call each)

| Problem | n | selinv | INLA | sparseinv | mgcv `isa` |
|---|---|---|---|---|---|
| ar1_100 | 100 | 0.044 | 187 | 3.0 | 12 |
| grid2d_7 | 49 | 0.043 | 193 | 2.7 | 12 |
| lund_a | 147 | 0.12 | 189 | 3.2 | 13 |
| nested_1k | 1,102 | 0.25 | 245 | 3.3 | 15 |
| crossed_500 | 525 | 1.2 | 194 | 4.1 | 13 |
| koenker_ng | 712 | 0.47 | 193 | 4.3 | 13 |
| spde_30 | 900 | 0.98 | 197 | 11 | 26 |
| grid3d_10 | 1,000 | 1.1 | 193 | 12 | 32 |
| counties | 3,111 | 2.6 | 204 | 12 | 22 |
| grid2d_60 | 3,600 | 2.1 | 200 | 16 | 29 |
| crossed_5k | 5,250 | 19 | 301 | 39 | 64 |
| nested_20k | 22,002 | 4.5 | 238 | 13 | 22 |
| ar1_100k | 100,000 | 15 | 463 | 28 | 26 |
| mixed_5k | 5,040 | 9.7 | 275 | 42 | 66 |
| mesh_2k | 4,139 | 8.2 | 248 | 117 | 278 |
| world | 15,260 | 12 | 283 | 68 | 102 |
| densish_1k | 1,000 | 14 | 487 | 875 | 2,083 |
| spde_100 | 10,000 | 14 | 314 | 258 | 612 |
| grid3d_25 | 15,625 | 52 | 677 | 4,176 | 6,624 |
| grid2d_300 | 90,000 | 72 | 933 | 1,484 | 3,686 |
| mesh_20k | 39,494 | 117 | 1,221 | 4,303 | 9,736 |

### Checks

Largest error against refined column solves, relative to the largest entry of the sampled columns:

* all.INLA: 1.1e-12
* all.mgcv: 8.1e-13
* all.selinv: 6.9e-13
* all.sparseinv: 4.3e-12
* all.TMB: 1.2e-12
* diag.selinv: 6.9e-13
* diag.TMB: 1.1e-12
* kernel.selinv: 3.4e-13
* kernel.TMB: 4.7e-13
* reuse.selinv: 3.9e-13
* reuse.TMB: 4.9e-13

CPU time over elapsed time, one-thread runs above 5 ms: median 1.00, largest process median 1.06.

Failures: none.
