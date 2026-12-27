# One method on one case in one process:
# worker.R <part> <family> <value> <method> <cores> <process> <out.csv>
a <- commandArgs(TRUE); part <- a[1]; family <- a[2]; value <- as.numeric(a[3]); m <- a[4]; cores <- as.integer(a[5]); proc <- as.integer(a[6]); out <- a[7]
.libPaths(c(".Rlib", .libPaths())); source("bench/scaling/methods.R"); spec <- methods[[m]]
special <- c(spec$lib, if (cores > 1) spec$lib_multi)
if (length(special)) .libPaths(c(special, .libPaths()))
suppressMessages({library(Matrix); library(selinv)})
stopifnot(startsWith(selinv_backend(), "portable") == (m == "selinv, pure Rust" || Sys.info()[["sysname"]] != "Darwin"))
source("bench/scaling/cases.R")
pkg <- sub(",.*", "", m); if (pkg %in% c("TMB", "INLA", "sparseinv", "LMMsolver", "excursions", "mgcv")) requireNamespace(pkg, quietly = TRUE)
saved <- readRDS(cache_file(part, family, value)); Q0 <- saved$Q # built once by run.R
fresh <- function() new("dsCMatrix", i = Q0@i + 0L, p = Q0@p + 0L, x = Q0@x + 0, Dim = Q0@Dim, uplo = "U") # no cached factor
timed <- function(k) { Qs <- lapply(seq_len(k), function(i) fresh()); gc(FALSE); c0 <- proc.time(); t0 <- Sys.time(); for (Q in Qs) Z <<- spec$f(Q, cores)
  c(as.numeric(difftime(Sys.time(), t0, units = "secs")), sum((proc.time() - c0)[c(1, 2, 4, 5)])) / k }
Z <- NULL; first <- timed(1)
# Seconds-long calls are timed once. For short ones the first call is a warm-up, and the second
# decides how many calls are timed together (fewer if that would pile up much garbage).
t <- if (first[1] > 2) cbind(first) else { b <- ceiling(max(1, min(200, 0.02 / timed(1)[1], 1e7 / as.numeric(object.size(Z))))); vapply(seq_len(if (first[1] > 0.3) 2 else 5), function(k) timed(b), c(0, 0)) }
err <- NA
if (proc == 1L) err <- max(abs(diagonal(m, Z, fresh())[saved$cols] - saved$x) / abs(saved$x))
nnz <- 2 * length(Q0@x) - nrow(Q0)
write.table(data.frame(part, family, value, n = nrow(Q0), nnz, density = nnz / nrow(Q0)^2, method = m, cores, process = proc, seconds = median(t[1, ]), cpu = median(t[2, ]), error = err),
            out, sep = ",", append = file.exists(out), col.names = !file.exists(out), row.names = FALSE)
