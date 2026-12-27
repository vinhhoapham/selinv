# Effect of the elimination order (docs/PERFORMANCE.md, "3D problems").
# Run with bench/rscript-accelerate.sh on macOS, Rscript elsewhere.
.libPaths(c(".Rlib", .libPaths())); suppressMessages({library(Matrix); library(selinv)}); source("bench/scaling/problems.R")
ms <- function(f) round(1e3 * median(replicate(3, system.time(f())[["elapsed"]])))
for (family in c("3D grid", "2D SPDE", "2D grid")) {
  Q <- get_case("size", family, 1e5); order <- function() Cholesky(Q, super = TRUE, perm = TRUE)@perm + 1L
  t0 <- system.time(p <- order())[["elapsed"]]
  cat(sprintf("%-8s n = %d: own order %d ms, CHOLMOD's order %d ms (computing it: %d ms)\n", family, nrow(Q),
              ms(function() sparse_inv(Q)), ms(function() sparse_inv(Q, perm = p)), round(1e3 * t0)))
}
