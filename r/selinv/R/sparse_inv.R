# Documentation: man/sparse_inv.Rd (written by hand).

sparse_inv <- function(A, pattern = c("L", "A"), method = c("auto", "cholesky", "ldlt", "selinv2011", "leftlooking"),
                       perm = NULL, threads = 1L, relax = TRUE) {
  pattern <- match.arg(pattern)
  r <- run_selinv(problem(A, match.arg(method), perm, threads, relax), if (pattern == "L") 2L else 1L)
  n <- length(r$diag)
  # Filling a template avoids the generic constructor, which dominates for tiny matrices.
  Z <- empty_dsC
  Z@i <- r$i
  Z@p <- r$p
  Z@x <- r$x
  Z@Dim <- c(n, n)
  Z@uplo <- if (pattern == "L") "U" else "L"
  if (!is.null(r$dimnames[[1L]]) || !is.null(r$dimnames[[2L]])) Z@Dimnames <- r$dimnames
  attr(Z, "log_abs_det") <- r$stats[2L]
  attr(Z, "residual") <- r$stats[3L]
  Z
}

empty_dsC <- new("dsCMatrix")

sparse_inv_diag <- function(A, method = c("auto", "cholesky", "ldlt", "selinv2011", "leftlooking"), perm = NULL,
                            threads = 1L, relax = TRUE) {
  r <- run_selinv(problem(A, match.arg(method), perm, threads, relax), 0L)
  structure(r$diag, names = r$dimnames[[1L]], log_abs_det = r$stats[2L], residual = r$stats[3L])
}

sparse_inv_at <- function(A, i, j = NULL, method = c("auto", "cholesky", "ldlt", "selinv2011", "leftlooking"),
                          perm = NULL, threads = 1L, relax = TRUE) {
  q <- problem(A, match.arg(method), perm, threads, relax)
  at <- positions(i, j, q$A$n)
  if (length(at$i) == 0L) return(numeric())
  r <- finished(.Call(C_entries, q$A, at$i, at$j))
  check_residual(r$stats)
  r$values
}

# Validate all requested positions before any numerical work; returns 0-based integers.
positions <- function(i, j, n) {
  fail <- function(...) stop(sprintf(...), call. = FALSE)
  if (is.null(j)) {
    if (is(i, "Matrix")) i <- as.matrix(i)
    if (!is.matrix(i) || ncol(i) != 2L)
      fail("give the positions as a two-column matrix 'i', or as two vectors 'i' and 'j'")
    j <- i[, 2L]
    i <- i[, 1L]
  } else if (length(dim(i)) > 1L || length(dim(j)) > 1L) {
    fail("give either one two-column matrix 'i', or two plain vectors 'i' and 'j', not a mixture")
  }
  if (!is.numeric(i) || !is.numeric(j))
    fail("positions must be row and column numbers (use match() to look up names)")
  if (length(i) != length(j)) {
    if ((length(i) != 1L && length(j) != 1L) || length(i) == 0L || length(j) == 0L)
      fail("'i' and 'j' differ in length (%d and %d)", length(i), length(j))
    if (length(i) == 1L) i <- rep(i, length(j)) else j <- rep(j, length(i))
  }
  ok <- function(k) !is.na(k) & k >= 1 & k <= n & k == trunc(k)
  bad <- which(!(ok(i) & ok(j)))
  if (length(bad)) {
    b <- bad[1L]
    show <- function(k) format(k[[b]], digits = 17)
    fail("%d of %d requested positions are invalid; the first is number %d: (%s, %s). Indices must be whole numbers from 1 to %d",
         length(bad), length(i), b, show(i), show(j), n)
  }
  list(i = as.integer(i) - 1L, j = as.integer(j) - 1L)
}

# An interrupted computation returns the condition that stopped it: signal it here,
# where no compiled code is active any more.
finished <- function(r) {
  if (is.null(r)) { # interrupted, but the reason was not captured
    why <- geterrmessage()
    r <- if (grepl("time limit", why, fixed = TRUE)) simpleError(trimws(sub("^Error[^:]*: ", "", why)))
         else structure(class = c("interrupt", "condition"), list(message = "", call = NULL))
  }
  if (inherits(r, "error")) stop(r)
  if (inherits(r, "interrupt")) {
    signalCondition(r)
    if (!interactive()) quit("no", status = 130L) # what an interrupt does to a script
    invokeRestart("abort")
  }
  r
}

# Validate the arguments common to all functions and convert 'A'.
problem <- function(A, method, perm, threads, relax) {
  if (!is(A, "Matrix") && !(is.matrix(A) && (is.numeric(A) || is.logical(A))))
    stop("'A' must be a numeric matrix or a 'Matrix'")
  if (is.object(A) && !isS4(A)) A <- unclass(A) # e.g. a table
  if (nrow(A) != ncol(A)) stop("'A' must be a square matrix")
  n <- nrow(A)
  if (!is.null(perm)) {
    if (!is.numeric(perm) || length(perm) != n || anyDuplicated(perm) || !all(perm %in% seq_len(n)))
      stop("'perm' must be a permutation of 1:nrow(A)")
    perm <- as.integer(perm) - 1L
  }
  if (!is.numeric(threads) || length(threads) != 1L || !is.finite(threads) || threads < 1 || threads %% 1 != 0)
    stop("'threads' must be a positive integer")
  if (!is.logical(relax) || length(relax) != 1L || is.na(relax)) stop("'relax' must be TRUE or FALSE")

  if (class(A)[1L] != "dsCMatrix") A <- as_dsC(A)
  dn <- dimnames(A) # Matrix symmetrizes these consistently
  list(A = list(n = n, p = A@p, i = A@i, x = A@x, upper = A@uplo == "U", perm = perm,
                method = match(method, c("auto", "cholesky", "ldlt", "selinv2011", "leftlooking")) - 1L, relax = relax,
                threads = as.integer(min(threads, 1024))),
       dimnames = if (is.null(dn)) list(NULL, NULL) else dn)
}

run_selinv <- function(q, what) {
  r <- finished(.Call(C_selinv, q$A, what))
  if (q$A$n > 0L) check_residual(r$stats)
  r$dimnames <- q$dimnames
  r
}

check_residual <- function(stats) {
  if (!(stats[3L] < 1e-6))
    warning(sprintf("the selected inverse may be inaccurate (residual %.1e): 'A' is ill-conditioned",
                    stats[3L]), call. = FALSE)
}

as_dsC <- function(A) {
  if (!is(A, "symmetricMatrix")) {
    A <- as(as(as(A, "dMatrix"), "generalMatrix"), "CsparseMatrix")
    if (!all(is.finite(A@x))) stop("'A' contains NA, NaN or infinite values")
    if (!is_symmetric(A)) stop("'A' must be symmetric")
    A <- forceSymmetric(A)
  }
  # Covers logical/pattern/diagonal/packed classes as well.
  as(as(as(A, "dMatrix"), "symmetricMatrix"), "CsparseMatrix")
}

# Matrix::isSymmetric() compares with the average size of all differing entries, so
# rounding in one large pair can hide a gross mismatch in a small one. Judge each
# pair by its own size and by that of its two diagonal entries.
is_symmetric <- function(A) {
  D <- as(drop0(A - t(A)), "TsparseMatrix")
  if (!length(D@x)) return(TRUE)
  at <- cbind(D@i, D@j) + 1L
  d <- sqrt(abs(diag(A)))
  off <- abs(D@x)
  bad <- off > 1e-12 * d[at[, 1L]] * d[at[, 2L]]
  if (any(bad)) bad[bad] <- off[bad] > 1e-8 * abs(A[at[bad, , drop = FALSE]])
  !any(bad)
}

selinv_backend <- function() .Call(C_backend)
