# Requested entries of solve(Q): sparse_inv_at() against what one can do with TMB and
# Matrix. Run with bench/rscript-accelerate.sh so that all methods use Accelerate.
.libPaths(c(Sys.getenv("SELINV_RLIB", ".Rlib"), .libPaths()))
suppressMessages({library(Matrix); library(selinv)}); invisible(requireNamespace("TMB"))
lap1d <- function(m) bandSparse(m, k = 0:1, diagonals = list(rep(2, m), rep(-1, m - 1)), symmetric = TRUE)
I <- Diagonal
lap2d <- function(m, s = 0.01) kronecker(lap1d(m), I(m)) + kronecker(I(m), lap1d(m)) + s * I(m^2)
crossed <- function(g) { set.seed(1); N <- 10 * g; h <- g %/% 20
  crossprod(cbind(sparseMatrix(1:N, sample(g, N, TRUE), x = 1, dims = c(N, g)), sparseMatrix(1:N, sample(h, N, TRUE), x = 1, dims = c(N, h)))) + I(g + h) }
as_sym <- function(Q) drop0(forceSymmetric(as(Q, "CsparseMatrix"), "U"))
probs <- list("2D grid" = as_sym(lap2d(200)),
              "3D grid" = as_sym(kronecker(lap2d(20, 0), I(20)) + kronecker(I(400), lap1d(20)) + .01 * I(8000)),
              "crossed effects" = as_sym(crossed(5000)))
# TMB returns the pattern of L only and 0 elsewhere, so wanted positions are added by hand.
tmb_at <- function(Q, p) {
  t <- as(Q, "TsparseMatrix"); lo <- pmin(p[, 1], p[, 2]); hi <- pmax(p[, 1], p[, 2])
  Q2 <- as(new("dsTMatrix", i = c(t@i, as.integer(lo - 1)), j = c(t@j, as.integer(hi - 1)), x = c(t@x, numeric(nrow(p))), Dim = t@Dim, uplo = "U"), "CsparseMatrix")
  TMB:::solveSubset(Q2)[p]
}
solve_at <- function(Q, p) { u <- unique(p[, 2]); X <- solve(Cholesky(Q, super = TRUE), sparseMatrix(u, seq_along(u), x = 1, dims = c(nrow(Q), length(u)))); X[cbind(p[, 1], match(p[, 2], u))] }
for (nm in names(probs)) {
  Q0 <- probs[[nm]]; n <- nrow(Q0); set.seed(2); t <- as(Q0, "TsparseMatrix"); k <- sample(length(t@i), 5000)
  sets <- list("5000 stored positions" = cbind(t@i, t@j)[k, ] + 1, "10 random pairs" = matrix(sample(n, 20), 10),
               "1000 random pairs" = matrix(sample(n, 2000, TRUE), 1000), "one full column" = cbind(seq_len(n), 7))
  for (s in names(sets)) { p <- sets[[s]]; ref <- NULL; out <- character()
    fs <- list(selinv = function(Q) sparse_inv_at(Q, p), TMB = function(Q) tmb_at(Q, p),
               "column solves" = if (length(unique(p[, 2])) <= 20) function(Q) solve_at(Q, p))
    for (f in names(fs)) { if (is.null(fs[[f]])) { out <- c(out, "-"); next }
      tm <- replicate(4, { Q <- new("dsCMatrix", i = Q0@i + 0L, p = Q0@p + 0L, x = Q0@x + 0, Dim = Q0@Dim, uplo = "U"); gc(FALSE)
        s0 <- Sys.time(); v <<- fs[[f]](Q); as.numeric(difftime(Sys.time(), s0, units = "secs")) })
      if (is.null(ref)) ref <- v
      out <- c(out, sprintf("%.1f ms (diff %.0e)", 1e3 * median(tm[-1]), max(abs(v - ref)) / max(abs(ref)))) }
    cat(sprintf("%-16s n=%-6d %-22s selinv %-24s TMB %-26s column solves %s\n", nm, n, s, out[1], out[2], out[3])) } }
