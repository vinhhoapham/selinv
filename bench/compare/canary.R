.libPaths(c(Sys.getenv("SELINV_RLIB"), ".Rlib", .libPaths())); suppressMessages({library(Matrix); library(selinv)})
source("bench/compare/problems.R"); Q <- get_problem("grid2d_300")
cat(round(1e3 * median(replicate(7, system.time(sparse_inv_diag(Q))[["elapsed"]])), 1), "\n")
