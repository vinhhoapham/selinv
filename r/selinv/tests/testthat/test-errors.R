# Invalid arguments give a clear error; singular, indefinite and ill-conditioned
# matrices give the right value or an error, never a silent wrong number.

every_function <- function(A, ...) list(
  function() sparse_inv(A, ...), function() sparse_inv(A, pattern = "A", ...),
  function() sparse_inv_diag(A, ...), function() sparse_inv_at(A, 1, 1, ...))
expect_all_fail <- function(A, regexp, ...) for (f in every_function(A, ...)) expect_error(f(), regexp)

test_that("things that are not a symmetric matrix are rejected", {
  for (bad in list(NULL, 1, 1:4, "a", list(1), data.frame(a = 1:2, b = 2:3), array(1, c(2, 2, 2)), mean,
                   matrix("a"), matrix(list(1)), matrix(1i), as(c(1, 0, 2), "sparseVector"),
                   dist(1:3), Cholesky(tridiag(3, 2, 1))))
    expect_all_fail(bad, "'A' must be a numeric matrix")
  for (bad in list(matrix(1:6, 2), sparseMatrix(1, 2, x = 1), Matrix(0, 0, 3), Matrix(1, 3, 1)))
    expect_all_fail(bad, "square")
  asym <- matrix(c(2, 1, 0, 2), 2)
  for (bad in list(asym, as(asym, "CsparseMatrix"), as(asym, "generalMatrix"), as(asym, "RsparseMatrix"),
                   as(asym, "TsparseMatrix"), as(matrix(c(2, 1, -1, 2), 2), "CsparseMatrix")))
    expect_all_fail(bad, "symmetric")
  expect_error(sparse_inv(), "missing")
  # clearly more than rounding
  B <- as.matrix(random_spd(20)); B[1, 2] <- B[1, 2] + 1e-6
  expect_all_fail(B, "symmetric")
  expect_all_fail(as(B, "CsparseMatrix"), "symmetric")
})

test_that("asymmetry of small entries is noticed next to large entries", {
  A <- sparseMatrix(c(1, 2, 3, 4, 1, 2, 3, 4), c(1, 2, 3, 4, 2, 1, 4, 3),
                    x = c(1e10, 1e10, 1e-5, 1e-5, 1e9 * (1 + 3e-16), 1e9, 1e-6, 9e-6))
  expect_error(sparse_inv_diag(A), "symmetric") # returns 101010 for [3, 3]; solve(A) has 109890
})

test_that("missing and infinite values are rejected in every storage", {
  M <- as.matrix(tridiag(5, 4, -1)); dimnames(M) <- NULL
  for (v in c(NA, NaN, Inf, -Inf)) for (at in list(c(1, 1), c(5, 5), c(2, 3))) {
    B <- M; B[rbind(at, rev(at))] <- v
    C <- tridiag(5, 4, -1); C[at[1], at[2]] <- v
    for (A in list(B, C, as(B, "CsparseMatrix"))) expect_all_fail(A, "NaN or infinite|symmetric")
  }
  expect_all_fail(matrix(c(TRUE, NA, NA, TRUE), 2), "NaN or infinite")
  expect_all_fail(Diagonal(3, c(1, NA, 1)), "NaN or infinite")
})

test_that("option arguments are checked in every function", {
  A <- tridiag(6, 4, -1)
  for (p in list(1:5, 1:7, c(1:5, 5), 0:5, c(1:5, NA), c(1:5, 7), 6:1 + 0.1, letters[1:6], integer(), list(1, 2, 3, 4, 5, 6), TRUE))
    expect_all_fail(A, "permutation", perm = p)
  for (t in list(0, -1, NA, NA_integer_, NULL, 1.5, "1", 1:2, TRUE, NaN)) expect_all_fail(A, "threads", threads = t)
  for (r in list(NA, NULL, 1, "TRUE", c(TRUE, FALSE))) expect_all_fail(A, "relax", relax = r)
  for (m in list("lu", "", 1, NA)) expect_all_fail(A, "arg", method = m)
  for (p in list("U", "", 1)) expect_error(sparse_inv(A, pattern = p), "arg")
  expect_error(sparse_inv(A, bogus = 1), "unused argument")
  expect_error(sparse_inv_diag(A, pattern = "A"), "unused argument")
  # valid but unusual values
  v <- as.numeric(sparse_inv_diag(A))
  expect_equal(as.numeric(sparse_inv_diag(A, threads = 1e6)), v)
  expect_equal(as.numeric(sparse_inv_diag(A, method = "chol")), v)
  expect_equal(as.numeric(sparse_inv_diag(A, perm = c(6, 5, 4, 3, 2, 1))), v)
})

test_that("threads = Inf is a clear error", {
  expect_error(sparse_inv_diag(tridiag(6, 4, -1), threads = Inf), "threads")
})

test_that("positions of every numeric type, and nothing else, are accepted", {
  A <- tridiag(6, 4, -1); S <- dense_inverse(A)
  expect_equal(sparse_inv_at(A, 2L, 3), S[2, 3])
  expect_equal(sparse_inv_at(A, c(a = 1, b = 2), c(3, 3)), S[cbind(1:2, 3)])
  expect_equal(sparse_inv_at(A, which(S > 0.05, arr.ind = TRUE)), S[S > 0.05])
  expect_equal(sparse_inv_at(A, matrix(integer(), 0, 2)), numeric())
  for (bad in list(matrix(TRUE, 6, 6), matrix("a", 1, 2), matrix(1, 2, 1), data.frame(1, 2), list(1, 2), NULL, 1))
    expect_error(sparse_inv_at(A, bad), "two-column|row and column numbers")
  for (bad in list(TRUE, "1", list(1), 1i, factor("1")))
    expect_error(sparse_inv_at(A, bad, 1), "row and column numbers")
  for (bad in list(0, -1, 7, 1e10, 2.5, NA_real_, NA_integer_, NaN, Inf, -Inf)) {
    expect_error(sparse_inv_at(A, bad, 1), "1 of 1 requested positions are invalid")
    expect_error(sparse_inv_at(A, 1:3, c(1, bad, 2)), "number 2")
  }
  expect_error(sparse_inv_at(A, 1:4, 1:2), "differ in length")
  expect_error(sparse_inv_at(A), "missing")
  expect_error(sparse_inv_at(Matrix(0, 0, 0), 1, 1), "invalid")
})

test_that("exactly singular matrices are errors", {
  R <- graph_laplacian(as(grid_laplacian(6, 5), "CsparseMatrix")) # intrinsic CAR
  X <- cbind(1, as.matrix(indicator(factor(rep(1:4, 5)))))        # dummy variable trap
  for (A in list(matrix(0, 3, 3), matrix(0), matrix(1, 4, 4), path_laplacian(10), R, crossprod(X),
                 Diagonal(4, c(1, 2, 0, 3)), Matrix::bdiag(tridiag(3, 2, 1), path_laplacian(4)),
                 sparseMatrix(1, 1, x = 1, dims = c(3, 3)), tcrossprod(1:5) + 0))
    expect_all_fail(A, "singular|unstable")
})

test_that("rank-deficient problems with rounding are errors", {
  for (seed in 1:25) {
    set.seed(seed)
    X <- rsparsematrix(30, 60, 0.1)          # more variables than observations
    r <- right_or_refused(crossprod(X), S = NULL)
    W <- rsparsematrix(40, 40, 0.05, symmetric = TRUE, rand.x = runif) # weighted intrinsic CAR
    diag(W) <- 0
    L <- forceSymmetric(Diagonal(40, Matrix::rowSums(W)) - W)
    B <- matrix(rnorm(100), 20); B <- cbind(B, B %*% rnorm(5)) # a collinear column
    r <- c(r, right_or_refused(L, S = NULL), right_or_refused(crossprod(B), S = NULL))
    expect_setequal(r, "refused")
  }
})

test_that("not positive definite: cholesky refuses, auto and ldlt solve it", {
  A <- tridiag(9, 1, 2)
  expect_all_fail(A, "not positive definite", method = "cholesky")
  expect_all_fail(Diagonal(3, c(1, -1, 1)), "not positive definite", method = "cholesky")
  expect_all_fail(-tridiag(5, 4, 1), "not positive definite", method = "cholesky")
  expect_inverse(-tridiag(50, 4, 1), -dense_inverse(tridiag(50, 4, 1)))
  expect_inverse(-tridiag(50, 4, 1), -dense_inverse(tridiag(50, 4, 1)), method = "ldlt")
  expect_inverse(matrix(c(0, 1, 1, 0), 2), matrix(c(0, 1, 1, 0), 2)) # needs a 2 x 2 pivot
  expect_inverse(matrix(c(1, 2, 2, 1), 2), matrix(c(-1, 2, 2, -1), 2) / 3)
})

test_that("indefinite problems are right or refused", {
  seen <- character()
  for (seed in 1:60) {
    set.seed(seed)
    n <- sample(5:60, 1)
    A <- rsparsematrix(n, n, runif(1, 0.05, 0.4), symmetric = TRUE)
    diag(A) <- switch(seed %% 4 + 1, rnorm(n), 1e-9 * rnorm(n), rnorm(n, 0, 5), sample(c(-1, 0, 1), n, TRUE))
    M <- as.matrix(A)
    rc <- rcond(M)
    if (rc < 1e-13) next # the reference would be useless
    r <- right_or_refused(A, dense_inverse(M), tol = max(1e-6, 100 * .Machine$double.eps / rc))
    expect_true(all(r %in% c("right", "refused")), info = paste(seed, toString(r)))
    seen <- c(seen, r)
  }
  expect_true(all(c("right", "refused") %in% seen)) # both branches were exercised
})

test_that("saddle-point (KKT) systems are right or refused", {
  for (seed in 1:20) {
    set.seed(seed)
    H <- random_spd(30, 0.05, seed)
    B <- cbind(rsparsematrix(8, 22, 0.2), Diagonal(8))
    K <- forceSymmetric(rbind(cbind(H, Matrix::t(B)), cbind(B, Diagonal(8, 0))))
    expect_true(all(right_or_refused(K) %in% c("right", "refused")), info = seed)
    # with a regularized lower block the matrix is quasidefinite: always solvable
    K <- forceSymmetric(rbind(cbind(H, Matrix::t(B)), cbind(B, Diagonal(8, -0.1))))
    expect_inverse(K, tol = 1e-9)
  }
  # shifted grid Laplacian (Helmholtz)
  for (shift in c(0.5, 1.3, 2.7, 3.9))
    expect_true(all(right_or_refused(forceSymmetric(grid_laplacian(14, 13) - shift * Diagonal(182))) %in% c("right", "refused")))
})

test_that("ill-conditioned positive definite matrices are accurate, warned about or refused", {
  # the exact inverse of a Hilbert matrix consists of integers
  hilbert_inverse <- function(n) outer(1:n, 1:n, function(i, j)
    (-1)^(i + j) * (i + j - 1) * choose(n + i - 1, n - j) * choose(n + j - 1, n - i) * choose(i + j - 2, i - 1)^2)
  for (n in 2:14) {
    H <- outer(1:n, 1:n, function(i, j) 1 / (i + j - 1))
    S <- hilbert_inverse(n)
    cond <- norm(H, "1") * norm(S, "1")
    # entry errors are at most a modest multiple of eps * condition number
    r <- right_or_refused(H, S, tol = max(1e-12, 50 * n * .Machine$double.eps * cond))
    expect_false("WRONG" %in% r, info = n)
    if (cond < 1e10) expect_setequal(r, "right")
  }
  # nearly singular random walk: the variance along the constant vector is 1 / (n eps)
  for (eps in 10^-(2:8)) {
    v <- sparse_inv_diag(forceSymmetric(path_laplacian(50) + eps * Diagonal(50)))
    expect_equal(mean(v), mean(1 / (2 - 2 * cos(pi * (0:49) / 50) + eps)), tolerance = 1e-13 / eps)
  }
})

test_that("a failed call leaves the next one unaffected", {
  A <- tridiag(20, 3, -1); ref <- sparse_inv_diag(A)
  for (k in 1:50) try(sparse_inv(path_laplacian(20)), silent = TRUE)
  expect_identical(sparse_inv_diag(A), ref)
})
