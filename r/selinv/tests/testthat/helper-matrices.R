library(Matrix)
# In a package's tests, functions of base are found before those of attached packages.
# Generics that base does not dispatch on S4 classes are therefore written Matrix::t() etc.

# ---- comparison --------------------------------------------------------------------

# Row and column numbers of all stored entries, both triangles.
stored_ij <- function(Z) {
  g <- as(as(as(Z, "CsparseMatrix"), "generalMatrix"), "TsparseMatrix")
  cbind(g@i + 1L, g@j + 1L)
}

dense_inverse <- function(A) {
  S <- solve(as.matrix(A), tol = 0)
  dimnames(S) <- NULL
  (S + t(S)) / 2
}

# Largest error, entry by entry, relative to sqrt(S[i,i] * S[j,j]) when that is
# meaningful (positive definite) and to the largest entry of S otherwise.
# Unlike all.equal(), one bad entry cannot hide among many good ones.
max_error <- function(value, ref, di = NULL, dj = NULL, largest = max(abs(ref))) {
  if (length(value) != length(ref) || anyNA(value)) return(Inf)
  if (!length(ref)) return(0)
  scale <- if (is.null(di)) largest else sqrt(di * dj)
  max(abs(as.numeric(value) - as.numeric(ref)) / scale)
}

# Compare every function of the package with the reference inverse S (a dense matrix).
expect_inverse <- function(A, S = dense_inverse(A), tol = 1e-10, ...) {
  n <- nrow(S)
  d <- if (all(diag(S) > 0)) diag(S) else NULL
  err <- function(v, k) max_error(v, S[k], d[k[, 1L]], d[k[, 2L]], max(abs(S)))
  dia <- cbind(seq_len(n), seq_len(n))

  expect_lt(err(sparse_inv_diag(A, ...), dia), tol)
  a <- stored_ij(A)
  for (pat in c("L", "A")) {
    Z <- sparse_inv(A, pattern = pat, ...)
    expect_true(validObject(Z))
    k <- stored_ij(Z)
    expect_lt(err(as.matrix(Z)[k], k), tol)
    key <- function(k) (k[, 1L] - 1) * n + k[, 2L]
    want <- key(rbind(a, dia)) # the pattern of A and the diagonal must be present
    expect_true(if (pat == "L") all(want %in% key(k)) else setequal(want, key(k)))
  }
  # Corners, a whole column, and scattered positions, mostly outside the pattern.
  m <- 40L
  k <- rbind(c(1L, n), c(n, 1L), cbind(seq_len(n), (n + 1L) %/% 2L),
             cbind((seq_len(m) * 7919L) %% n + 1L, (seq_len(m) * 104729L) %% n + 1L))
  expect_lt(err(sparse_inv_at(A, k, ...), k), tol)
}

# For matrices too large for a dense inverse: whole columns by sparse solves.
expect_inverse_columns <- function(A, cols, tol = 1e-10, ...) {
  n <- nrow(A)
  E <- as.matrix(Matrix::solve(A, as.matrix(sparseMatrix(cols, seq_along(cols), x = 1, dims = c(n, length(cols))))))
  d <- as.numeric(sparse_inv_diag(A, ...))
  expect_true(all(d > 0))
  expect_lt(max_error(d[cols], E[cbind(cols, seq_along(cols))], d[cols], d[cols]), tol)
  Z <- as(sparse_inv(A, ...), "generalMatrix")
  for (k in seq_along(cols)) {
    s <- Z@p[cols[k]] + seq_len(Z@p[cols[k] + 1L] - Z@p[cols[k]])
    r <- Z@i[s] + 1L
    expect_lt(max_error(Z@x[s], E[r, k], d[r], d[cols[k]]), tol)
  }
  at <- sparse_inv_at(A, rep(seq_len(n), 2L), rep(cols[1:2], each = n), ...)
  expect_lt(max_error(at, E[, 1:2], rep(d, 2L), rep(d[cols[1:2]], each = n)), tol)
}

# A result must be right, or there must be an error or a warning. Returns what happened
# to each function; "value" is a result that cannot be judged because S is NULL.
right_or_refused <- function(A, S = tryCatch(dense_inverse(A), error = function(e) NULL), tol = 1e-6, ...) {
  one <- function(expr, ref) tryCatch({
    force(expr)
    if (is.null(ref)) "value" else if (max_error(expr, ref, largest = max(abs(S))) < tol) "right" else "WRONG"
  },
    error = function(e) {
      if (grepl("singular|unstable|not positive definite", conditionMessage(e))) "refused"
      else paste("unexpected error:", conditionMessage(e))
    }, warning = function(w) "warned")
  n <- nrow(A)
  c(one(sparse_inv_diag(A, ...), if (!is.null(S)) diag(S)),
    one(as.matrix(sparse_inv(A, pattern = "A", ...))[stored_ij(A)], if (!is.null(S)) S[stored_ij(A)]),
    one(sparse_inv_at(A, seq_len(n), n, ...), if (!is.null(S)) S[, n]))
}

# Functions and data of other packages, without a declared dependency on them.
from_package <- function(pkg, name) {
  suppressWarnings(suppressMessages(loadNamespace(pkg)))
  get(name, envir = asNamespace(pkg))
}
package_data <- function(pkg, name) {
  e <- new.env()
  suppressWarnings(utils::data(list = name, package = pkg, envir = e))
  if (!exists(name, envir = e, inherits = FALSE)) skip(paste0("no data set '", name, "' in ", pkg))
  get(name, envir = e)
}

# ---- generators --------------------------------------------------------------------

tridiag <- function(n, d, e) {
  bandSparse(n, k = 0:1, diagonals = list(rep_len(d, n), rep_len(e, n - 1L)), symmetric = TRUE)
}

# Random sparse positive definite matrix, diagonally dominant.
random_spd <- function(n, density = 0.05, seed = 1) {
  set.seed(seed)
  k <- max(1L, round(density * n * n / 2))
  i <- sample.int(n, k, TRUE)
  j <- sample.int(n, k, TRUE)
  B <- sparseMatrix(pmin(i, j), pmax(i, j), x = stats::rnorm(k), dims = c(n, n), symmetric = TRUE)
  diag(B) <- 0
  forceSymmetric(drop0(B) + Diagonal(n, Matrix::rowSums(abs(B)) + 0.5))
}

# Laplacian of a path (free ends): the structure matrix of a first-order random walk.
path_laplacian <- function(n) crossprod(Matrix::diff(Diagonal(n)))

grid_laplacian <- function(nr, nc) {
  forceSymmetric(kronecker(Diagonal(nc), path_laplacian(nr)) + kronecker(path_laplacian(nc), Diagonal(nr)))
}

# Laplacian of the graph with the off-diagonal pattern of W.
graph_laplacian <- function(W) {
  W <- as(as(as(W, "CsparseMatrix"), "nMatrix"), "dMatrix")
  diag(W) <- 0
  W <- drop0(W)
  forceSymmetric(Diagonal(nrow(W), Matrix::rowSums(W)) - W)
}

indicator <- function(f) Matrix::t(fac2sparse(f))
