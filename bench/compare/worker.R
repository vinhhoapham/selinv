# One process: worker.R <problem> <process id> <seed> <set> <out.csv>
# Sets: "main" (selinv and TMB, four tasks), "blas" (two of them, on R's own BLAS),
# "slow" (INLA, sparseinv, mgcv). Appends one row per timed batch.
.libPaths(c(Sys.getenv("SELINV_RLIB"), ".Rlib", .libPaths()))
suppressMessages({library(Matrix); library(selinv)})
invisible(lapply(c("TMB", "sparseinv", "INLA"), requireNamespace, quietly = TRUE))
source("bench/compare/problems.R")
a <- commandArgs(TRUE); name <- a[1]; proc <- as.integer(a[2]); seed <- as.integer(a[3]); set <- a[4]; out <- a[5]
Q0 <- get_problem(name); n <- nrow(Q0)
fresh <- function(Q) new("dsCMatrix", i = Q@i + 0L, p = Q@p + 0L, x = Q@x + 0, Dim = Q@Dim, uplo = Q@uplo) # no cached factors
ch0 <- Cholesky(fresh(Q0), super = TRUE, perm = TRUE); perm0 <- ch0@perm + 1L
P <- sparseinv:::.amd_Davis(Q0); Qp <- fresh(forceSymmetric(Q0[P, P], "U")); id <- seq_len(n)

main <- list(
  # (a) the diagonal only
  diag.selinv = function(Q) as.numeric(sparse_inv_diag(Q)),
  diag.TMB = function(Q) TMB:::solveSubset(Q, diag = TRUE),
  # (b) all computed entries, as a sparse matrix in the original order
  all.selinv = function(Q) sparse_inv(Q),
  all.TMB = function(Q) TMB:::solveSubset(Q),
  # (c) as (b) for new values on a known pattern: each reuses what its interface allows
  reuse.selinv = function(Q) sparse_inv(Q, perm = perm0),
  reuse.TMB = function(Q) TMB:::solveSubset(Q, L = update(ch0, Q)),
  # (d) numerical kernels alone: input already in a good (AMD) order, kept as is
  kernel.selinv = function(Q) sparse_inv(Q, perm = id),
  kernel.TMB = function(Q) .Call("tmb_invQ", Cholesky(Q, super = TRUE, perm = FALSE), PACKAGE = "TMB"))
slow <- list(
  all.INLA = function(Q) INLA::inla.qinv(Q, num.threads = "1:1"),
  all.sparseinv = function(Q) sparseinv::Takahashi_Davis(Q),
  all.mgcv = function(Q) { # result stays in the factor's order
    ch <- Cholesky(Q, perm = TRUE, LDL = FALSE, super = NA)
    mgcv:::isa(triu(as(as(t(expand1(ch, "L")), "CsparseMatrix"), "generalMatrix"))) })
methods <- switch(set, main = main, blas = main[1:4], slow = slow)
input <- function(m) fresh(if (startsWith(m, "kernel")) Qp else Q0)

timed <- function(m, k) {
  Qs <- lapply(seq_len(k), function(i) input(m)); f <- methods[[m]]
  gc(FALSE); c0 <- proc.time(); t0 <- Sys.time()
  for (Q in Qs) r <- f(Q)
  t <- as.numeric(difftime(Sys.time(), t0, units = "secs")); cpu <- sum((proc.time() - c0)[1:2])
  list(t = t / k, cpu = cpu / k, r = r)
}
set.seed(seed)
blas <- if (grepl("Accelerate", extSoftVersion()[["BLAS"]])) "Accelerate" else "reference"
rows <- list(); est <- list(); res <- list(); msg <- setNames(rep("", length(methods)), names(methods))
for (m in sample(names(methods))) { # warm-up; also shows how large batches must be
  r <- tryCatch(timed(m, 1), error = function(e) { msg[m] <<- gsub("[\",\n]", " ", conditionMessage(e)); NULL })
  if (!is.null(r)) { est[[m]] <- r$t; res[[m]] <- r$r }
  if (set == "slow" && !is.null(r)) rows[[length(rows) + 1]] <- data.frame(method = m, call = 1, seconds = r$t, cpu = r$cpu)
}
total <- sum(unlist(est)); calls <- if (set == "slow") 0 else if (total < 0.3) 5 else if (total < 1.5) 3 else 1
for (k in seq_len(calls)) for (m in sample(names(est))) {
  r <- timed(m, max(1, min(200, ceiling(0.02 / est[[m]]))))
  rows[[length(rows) + 1]] <- data.frame(method = m, call = k, seconds = r$t, cpu = r$cpu)
}
for (m in names(msg)[msg != ""]) rows[[length(rows) + 1]] <- data.frame(method = m, call = 0, seconds = NA, cpu = NA)

# Accuracy, once per problem: refined solves for random columns, no competitor involved.
err <- setNames(rep(NA_real_, length(methods)), names(methods))
if (proc == 1L) {
  cols <- sort(sample(n, min(n, 5))); E <- sparseMatrix(cols, seq_along(cols), x = 1, dims = c(n, length(cols)))
  X <- as.matrix(solve(ch0, E)); X <- X + as.matrix(solve(ch0, as.matrix(E) - as.matrix(Q0 %*% X)))
  for (m in names(res)) {
    r <- res[[m]]
    if (is.numeric(r)) e <- r[cols] - X[cbind(cols, seq_along(cols))]
    else if (startsWith(m, "all") && m != "all.mgcv") { z <- as.matrix(r[, cols]); e <- (z - X)[z != 0] }
    else if (startsWith(m, "reuse")) { z <- as.matrix(r[, cols]); e <- (z - X)[z != 0] }
    else { o <- if (m == "all.mgcv") Cholesky(fresh(Q0), perm = TRUE, LDL = FALSE, super = NA)@perm + 1L else P
      z <- as.matrix(r[, match(cols, o)]); e <- (z - X[o, , drop = FALSE])[z != 0] }
    err[m] <- max(abs(e)) / max(abs(X))
  }
}
d <- do.call(rbind, rows)
d <- data.frame(problem = name, n, nnz = length(Q0@x), nnz_l = length(Cholesky(Qp, super = FALSE, perm = FALSE, LDL = FALSE)@x),
                blas, set, process = proc, d, error = err[d$method], message = msg[d$method])
write.table(d, out, sep = ",", append = file.exists(out), col.names = !file.exists(out), row.names = FALSE)
