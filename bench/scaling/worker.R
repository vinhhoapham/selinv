# One method on one case in one process: worker.R <part> <family> <value> <method> <process> <out.csv>
.libPaths(c(Sys.getenv("SELINV_RLIB"), ".Rlib", .libPaths()))
a <- commandArgs(TRUE)
if (a[4] == "selinv, pure Rust") .libPaths(c(".Rlib-portable", .libPaths())) # installed with SELINV_PORTABLE=1
suppressMessages({library(Matrix); library(selinv)})
stopifnot(startsWith(selinv_backend(), "portable") == (a[4] == "selinv, pure Rust" || Sys.info()[["sysname"]] != "Darwin"))
part <- a[1]; family <- a[2]; value <- as.numeric(a[3]); m <- a[4]; proc <- as.integer(a[5]); out <- a[6]
source("bench/scaling/problems.R"); source("bench/scaling/methods.R")
pkg <- c(TMB = "TMB", INLA = "INLA", sparseinv = "sparseinv", LMMsolver = "LMMsolver", excursions = "excursions")[m]; if (!is.na(pkg)) requireNamespace(pkg, quietly = TRUE)
Q0 <- get_case(part, family, value); f <- methods[[m]]$f
fresh <- function() new("dsCMatrix", i = Q0@i + 0L, p = Q0@p + 0L, x = Q0@x + 0, Dim = Q0@Dim, uplo = "U")
timed <- function(k) { Qs <- lapply(seq_len(k), function(i) fresh()); gc(FALSE); t0 <- Sys.time(); for (Q in Qs) Z <<- f(Q)
  as.numeric(difftime(Sys.time(), t0, units = "secs")) / k }
Z <- NULL; first <- timed(1)
# Seconds-long calls are timed once; the warm-up only matters for short ones.
t <- if (first > 2) first else { b <- max(1, min(200, ceiling(0.02 / first))); vapply(seq_len(if (first > 0.3) 2 else 5), function(k) timed(b), 0) }
err <- NA
if (proc == 1L) { # refined solves for a few columns: independent of every method compared
  n <- nrow(Q0); set.seed(1); cols <- sort(sample(n, min(n, 3))); ch <- Cholesky(fresh(), super = TRUE)
  x <- vapply(cols, function(j) { b <- numeric(n); b[j] <- 1; x <- as.vector(solve(ch, b)); x <- x + as.vector(solve(ch, b - as.vector(Q0 %*% x))); x[j] }, 0)
  d <- diagonal(m, Z, fresh())
  err <- max(abs(d[cols] - x) / abs(x))
  if (startsWith(m, "Monte Carlo")) { e <- as.numeric(sparse_inv_diag(fresh())); err <- sqrt(mean((d / e - 1)^2)) } # RMS over all entries
}
nnz <- 2 * length(Q0@x) - nrow(Q0)
write.table(data.frame(part, family, value, n = nrow(Q0), nnz, density = nnz / nrow(Q0)^2, method = m, process = proc, seconds = median(t), error = err),
            out, sep = ",", append = file.exists(out), col.names = !file.exists(out), row.names = FALSE)
