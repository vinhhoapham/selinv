# Results of the R comparison

Time in ms: median over processes of each process's median. Ratios are computed within
processes; brackets are 95% (or slightly wider) intervals. One thread, Accelerate BLAS unless stated.

### All computed entries, original order

| Problem | n | nnz(L) | selinv, ms | TMB, ms | TMB / selinv | Faster |
|---|---|---|---|---|---|---|
| ar1_100 | 100 | 199 | 0.047 | 0.055 | 1.20 [1.15, 1.36] | selinv |
| grid2d_7 | 49 | 255 | 0.045 | 0.049 | 1.06 [0.94, 1.19] | tie |
| lund_a | 147 | 2,339 | 0.12 | 0.14 | 1.16 [1.10, 1.18] | selinv |
| nested_1k | 1,102 | 4,303 | 0.26 | 0.38 | 1.44 [1.42, 1.48] | selinv |
| crossed_500 | 525 | 4,921 | 1.3 | 1.2 | 0.89 [0.87, 0.91] | TMB |
| koenker_ng | 712 | 7,441 | 0.49 | 0.59 | 1.20 [1.18, 1.27] | selinv |
| spde_30 | 900 | 31,524 | 0.98 | 1.3 | 1.38 [1.35, 1.42] | selinv |
| grid3d_10 | 1,000 | 32,190 | 1.1 | 1.6 | 1.53 [1.50, 1.55] | selinv |
| counties | 3,111 | 43,652 | 2.7 | 3.2 | 1.21 [1.21, 1.23] | selinv |
| grid2d_60 | 3,600 | 59,765 | 2.1 | 3.5 | 1.64 [1.61, 1.68] | selinv |
| crossed_5k | 5,250 | 85,377 | 20 | 18 | 0.92 [0.91, 0.94] | TMB |
| nested_20k | 22,002 | 86,003 | 4.6 | 7.0 | 1.51 [1.49, 1.52] | selinv |
| ar1_100k | 100,000 | 199,999 | 16 | 33 | 2.00 [1.96, 2.06] | selinv |
| mixed_5k | 5,040 | 205,820 | 10 | 14 | 1.35 [1.33, 1.37] | selinv |
| mesh_2k | 4,139 | 283,531 | 8.2 | 12 | 1.42 [1.40, 1.44] | selinv |
| world | 15,260 | 302,974 | 13 | 17 | 1.37 [1.36, 1.39] | selinv |
| densish_1k | 1,000 | 500,449 | 14 | 10 | 0.69 [0.68, 0.70] | TMB |
| spde_100 | 10,000 | 611,627 | 14 | 22 | 1.59 [1.55, 1.60] | selinv |
| grid3d_25 | 15,625 | 2,406,646 | 53 | 117 | 2.19 [2.17, 2.21] | selinv |
| grid2d_300 | 90,000 | 2,928,059 | 72 | 140 | 1.95 [1.91, 2.04] | selinv |
| mesh_20k | 39,494 | 4,626,930 | 117 | 203 | 1.74 [1.67, 1.80] | selinv |

Wins: selinv 17, TMB 3, ties 1. Shifted geometric mean (shift 1 ms): selinv 5.4 ms, TMB 7.1 ms. Share of problems within a factor 1.5 (2) of the faster one: selinv 100% (100%), TMB 62% (90%).

### Diagonal only

| Problem | n | nnz(L) | selinv, ms | TMB, ms | TMB / selinv | Faster |
|---|---|---|---|---|---|---|
| ar1_100 | 100 | 199 | 0.032 | 0.036 | 1.15 [1.12, 1.20] | selinv |
| grid2d_7 | 49 | 255 | 0.030 | 0.028 | 0.93 [0.89, 0.97] | TMB |
| lund_a | 147 | 2,339 | 0.095 | 0.090 | 0.95 [0.94, 0.96] | TMB |
| nested_1k | 1,102 | 4,303 | 0.23 | 0.27 | 1.19 [1.18, 1.20] | selinv |
| crossed_500 | 525 | 4,921 | 1.3 | 1.1 | 0.85 [0.83, 0.86] | TMB |
| koenker_ng | 712 | 7,441 | 0.42 | 0.42 | 1.01 [0.94, 1.04] | tie |
| spde_30 | 900 | 31,524 | 0.81 | 0.88 | 1.07 [1.05, 1.10] | selinv |
| grid3d_10 | 1,000 | 32,190 | 0.89 | 1.1 | 1.22 [1.20, 1.24] | selinv |
| counties | 3,111 | 43,652 | 2.4 | 2.4 | 0.99 [0.98, 0.99] | tie |
| grid2d_60 | 3,600 | 59,765 | 1.8 | 2.3 | 1.27 [1.26, 1.29] | selinv |
| crossed_5k | 5,250 | 85,377 | 19 | 17 | 0.90 [0.88, 0.90] | TMB |
| nested_20k | 22,002 | 86,003 | 4.2 | 5.3 | 1.24 [1.23, 1.25] | selinv |
| ar1_100k | 100,000 | 199,999 | 15 | 22 | 1.49 [1.48, 1.51] | selinv |
| mixed_5k | 5,040 | 205,820 | 9.4 | 13 | 1.43 [1.41, 1.44] | selinv |
| mesh_2k | 4,139 | 283,531 | 6.8 | 7.5 | 1.10 [1.08, 1.11] | selinv |
| world | 15,260 | 302,974 | 11 | 12 | 1.08 [1.08, 1.09] | selinv |
| densish_1k | 1,000 | 500,449 | 13 | 9.3 | 0.73 [0.72, 0.74] | TMB |
| spde_100 | 10,000 | 611,627 | 11 | 14 | 1.24 [1.22, 1.26] | selinv |
| grid3d_25 | 15,625 | 2,406,646 | 40 | 84 | 2.11 [2.10, 2.12] | selinv |
| grid2d_300 | 90,000 | 2,928,059 | 56 | 80 | 1.41 [1.40, 1.43] | selinv |
| mesh_20k | 39,494 | 4,626,930 | 89 | 103 | 1.17 [1.16, 1.17] | selinv |

Wins: selinv 14, TMB 5, ties 2. Shifted geometric mean (shift 1 ms): selinv 4.7 ms, TMB 5.4 ms. Share of problems within a factor 1.5 (2) of the faster one: selinv 100% (100%), TMB 95% (95%).

### New values on a known pattern, all entries

| Problem | n | nnz(L) | selinv, ms | TMB, ms | TMB / selinv | Faster |
|---|---|---|---|---|---|---|
| ar1_100 | 100 | 199 | 0.046 | 0.058 | 1.20 [1.11, 1.27] | selinv |
| grid2d_7 | 49 | 255 | 0.044 | 0.040 | 0.91 [0.87, 1.05] | tie |
| lund_a | 147 | 2,339 | 0.11 | 0.12 | 1.02 [1.01, 1.04] | tie |
| nested_1k | 1,102 | 4,303 | 0.24 | 0.30 | 1.26 [1.23, 1.29] | selinv |
| crossed_500 | 525 | 4,921 | 0.23 | 0.31 | 1.32 [1.28, 1.42] | selinv |
| koenker_ng | 712 | 7,441 | 0.35 | 0.43 | 1.22 [1.19, 1.24] | selinv |
| spde_30 | 900 | 31,524 | 0.81 | 1.1 | 1.35 [1.31, 1.37] | selinv |
| grid3d_10 | 1,000 | 32,190 | 0.79 | 1.3 | 1.62 [1.59, 1.65] | selinv |
| counties | 3,111 | 43,652 | 1.9 | 2.2 | 1.20 [1.15, 1.21] | selinv |
| grid2d_60 | 3,600 | 59,765 | 1.7 | 3.0 | 1.72 [1.66, 1.76] | selinv |
| crossed_5k | 5,250 | 85,377 | 3.0 | 5.2 | 1.75 [1.72, 1.77] | selinv |
| nested_20k | 22,002 | 86,003 | 4.5 | 5.6 | 1.24 [1.22, 1.27] | selinv |
| ar1_100k | 100,000 | 199,999 | 23 | 28 | 1.20 [1.16, 1.20] | selinv |
| mixed_5k | 5,040 | 205,820 | 9.4 | 12 | 1.23 [1.22, 1.26] | selinv |
| mesh_2k | 4,139 | 283,531 | 6.7 | 9.6 | 1.43 [1.41, 1.45] | selinv |
| world | 15,260 | 302,974 | 10 | 13 | 1.31 [1.29, 1.33] | selinv |
| densish_1k | 1,000 | 500,449 | 13 | 7.4 | 0.55 [0.55, 0.56] | TMB |
| spde_100 | 10,000 | 611,627 | 13 | 20 | 1.60 [1.59, 1.62] | selinv |
| grid3d_25 | 15,625 | 2,406,646 | 40 | 70 | 1.77 [1.74, 1.86] | selinv |
| grid2d_300 | 90,000 | 2,928,059 | 74 | 129 | 1.74 [1.68, 1.88] | selinv |
| mesh_20k | 39,494 | 4,626,930 | 104 | 184 | 1.75 [1.72, 1.88] | selinv |

Wins: selinv 18, TMB 1, ties 2. Shifted geometric mean (shift 1 ms): selinv 4.3 ms, TMB 5.5 ms. Share of problems within a factor 1.5 (2) of the faster one: selinv 95% (100%), TMB 67% (100%).

### Kernels only: input already ordered, output left in that order

| Problem | n | nnz(L) | selinv, ms | TMB, ms | TMB / selinv | Faster |
|---|---|---|---|---|---|---|
| ar1_100 | 100 | 199 | 0.046 | 0.025 | 0.54 [0.52, 0.55] | TMB |
| grid2d_7 | 49 | 255 | 0.044 | 0.017 | 0.39 [0.38, 0.39] | TMB |
| lund_a | 147 | 2,339 | 0.11 | 0.067 | 0.59 [0.57, 0.59] | TMB |
| nested_1k | 1,102 | 4,303 | 0.24 | 0.21 | 0.90 [0.88, 0.92] | TMB |
| crossed_500 | 525 | 4,921 | 0.24 | 0.27 | 1.12 [1.09, 1.14] | selinv |
| koenker_ng | 712 | 7,441 | 0.33 | 0.28 | 0.84 [0.83, 0.86] | TMB |
| spde_30 | 900 | 31,524 | 0.78 | 0.68 | 0.88 [0.86, 0.89] | TMB |
| grid3d_10 | 1,000 | 32,190 | 0.77 | 0.81 | 1.04 [1.03, 1.05] | tie |
| counties | 3,111 | 43,652 | 1.7 | 1.6 | 0.92 [0.91, 0.93] | TMB |
| grid2d_60 | 3,600 | 59,765 | 1.7 | 1.9 | 1.13 [1.12, 1.15] | selinv |
| crossed_5k | 5,250 | 85,377 | 3.1 | 4.8 | 1.56 [1.54, 1.57] | selinv |
| nested_20k | 22,002 | 86,003 | 4.2 | 4.2 | 0.99 [0.99, 1.00] | tie |
| ar1_100k | 100,000 | 199,999 | 20 | 19 | 0.95 [0.93, 0.95] | TMB |
| mixed_5k | 5,040 | 205,820 | 9.3 | 12 | 1.32 [1.31, 1.33] | selinv |
| mesh_2k | 4,139 | 283,531 | 6.1 | 5.8 | 0.96 [0.95, 0.96] | tie |
| world | 15,260 | 302,974 | 9.7 | 9.3 | 0.96 [0.96, 0.96] | tie |
| densish_1k | 1,000 | 500,449 | 13 | 7.4 | 0.56 [0.55, 0.56] | TMB |
| spde_100 | 10,000 | 611,627 | 12 | 12 | 1.00 [1.00, 1.01] | tie |
| grid3d_25 | 15,625 | 2,406,646 | 46 | 49 | 1.05 [1.03, 1.06] | selinv |
| grid2d_300 | 90,000 | 2,928,059 | 65 | 72 | 1.10 [1.09, 1.12] | selinv |
| mesh_20k | 39,494 | 4,626,930 | 87 | 86 | 0.99 [0.97, 0.99] | tie |

Wins: selinv 6, TMB 9, ties 6. Shifted geometric mean (shift 1 ms): selinv 4.2 ms, TMB 4.2 ms. Share of problems within a factor 1.5 (2) of the faster one: selinv 81% (95%), TMB 95% (100%).

### All computed entries, on the BLAS that CRAN R ships with

| Problem | n | nnz(L) | selinv, ms | TMB, ms | TMB / selinv | Faster |
|---|---|---|---|---|---|---|
| ar1_100 | 100 | 199 | 0.048 | 0.058 | 1.21 [1.17, 1.29] | selinv |
| grid2d_7 | 49 | 255 | 0.047 | 0.051 | 1.10 [1.05, 1.13] | selinv |
| lund_a | 147 | 2,339 | 0.12 | 0.15 | 1.26 [1.22, 1.32] | selinv |
| nested_1k | 1,102 | 4,303 | 0.26 | 0.33 | 1.27 [1.24, 1.45] | selinv |
| crossed_500 | 525 | 4,921 | 1.3 | 1.2 | 0.87 [0.83, 0.89] | TMB |
| koenker_ng | 712 | 7,441 | 0.49 | 0.65 | 1.34 [1.28, 1.40] | selinv |
| spde_30 | 900 | 31,524 | 0.98 | 1.9 | 1.97 [1.94, 2.06] | selinv |
| grid3d_10 | 1,000 | 32,190 | 1.1 | 2.7 | 2.47 [2.45, 2.71] | selinv |
| counties | 3,111 | 43,652 | 2.7 | 3.8 | 1.41 [1.40, 1.44] | selinv |
| grid2d_60 | 3,600 | 59,765 | 2.1 | 4.4 | 2.06 [2.03, 2.09] | selinv |
| crossed_5k | 5,250 | 85,377 | 20 | 21 | 1.05 [1.02, 1.06] | tie |
| nested_20k | 22,002 | 86,003 | 4.7 | 6.2 | 1.33 [1.31, 1.33] | selinv |
| ar1_100k | 100,000 | 199,999 | 16 | 28 | 1.74 [1.71, 1.79] | selinv |
| mixed_5k | 5,040 | 205,820 | 10 | 12 | 1.14 [1.13, 1.16] | selinv |
| mesh_2k | 4,139 | 283,531 | 8.2 | 24 | 2.95 [2.93, 3.11] | selinv |
| world | 15,260 | 302,974 | 12 | 22 | 1.74 [1.71, 1.75] | selinv |
| densish_1k | 1,000 | 500,449 | 15 | 203 | 13.56 [13.23, 13.96] | selinv |
| spde_100 | 10,000 | 611,627 | 14 | 53 | 3.80 [3.78, 3.94] | selinv |
| grid3d_25 | 15,625 | 2,406,646 | 54 | 581 | 10.79 [10.62, 10.85] | selinv |
| grid2d_300 | 90,000 | 2,928,059 | 72 | 340 | 4.68 [4.61, 5.41] | selinv |
| mesh_20k | 39,494 | 4,626,930 | 118 | 880 | 7.46 [7.42, 7.71] | selinv |

Wins: selinv 19, TMB 1, ties 1. Shifted geometric mean (shift 1 ms): selinv 5.4 ms, TMB 11.5 ms. Share of problems within a factor 1.5 (2) of the faster one: selinv 100% (100%), TMB 48% (62%).

### Other packages, all entries (3 processes, one call each)

| Problem | n | selinv | INLA | sparseinv | mgcv `isa` |
|---|---|---|---|---|---|
| ar1_100 | 100 | 0.047 | 193 | 3.0 | 11 |
| grid2d_7 | 49 | 0.045 | 231 | 2.9 | 17 |
| lund_a | 147 | 0.12 | 195 | 3.5 | 13 |
| nested_1k | 1,102 | 0.26 | 245 | 3.6 | 15 |
| crossed_500 | 525 | 1.3 | 203 | 4.4 | 14 |
| koenker_ng | 712 | 0.49 | 199 | 4.4 | 13 |
| spde_30 | 900 | 0.98 | 205 | 11 | 26 |
| grid3d_10 | 1,000 | 1.1 | 202 | 13 | 34 |
| counties | 3,111 | 2.7 | 249 | 13 | 24 |
| grid2d_60 | 3,600 | 2.1 | 256 | 16 | 35 |
| crossed_5k | 5,250 | 20 | 311 | 41 | 67 |
| nested_20k | 22,002 | 4.6 | 251 | 14 | 23 |
| ar1_100k | 100,000 | 16 | 458 | 29 | 26 |
| mixed_5k | 5,040 | 10 | 255 | 46 | 69 |
| mesh_2k | 4,139 | 8.2 | 259 | 121 | 289 |
| world | 15,260 | 13 | 296 | 70 | 108 |
| densish_1k | 1,000 | 14 | 456 | 896 | 2,127 |
| spde_100 | 10,000 | 14 | 324 | 269 | 641 |
| grid3d_25 | 15,625 | 53 | 691 | 4,297 | 6,868 |
| grid2d_300 | 90,000 | 72 | 963 | 1,525 | 3,785 |
| mesh_20k | 39,494 | 117 | 1,279 | 4,472 | 10,170 |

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
