library(Matrix)

lap2d <- function(m, shift = 0.1) {
  D <- bandSparse(m, k = 0:1, diagonals = list(rep(2, m), rep(-1, m - 1)), symmetric = TRUE)
  forceSymmetric(kronecker(D, Diagonal(m)) + kronecker(Diagonal(m), D) + shift * Diagonal(m^2))
}
stored <- function(Z) which(as.matrix(as(as(Z, "generalMatrix"), "nMatrix")))

expect_selinv <- function(A, ..., tol = 1e-9) {
  S <- solve(as.matrix(A))
  dimnames(S) <- NULL
  for (pat in c("L", "A")) {
    Z <- sparse_inv(A, pattern = pat, ...)
    expect_true(validObject(Z))
    k <- stored(Z)
    expect_equal(as.matrix(Z)[k], S[k], tolerance = tol, ignore_attr = TRUE)
    expect_true(all(stored(as(as(A, "CsparseMatrix"), "generalMatrix")) %in% k))
  }
  expect_equal(as.numeric(sparse_inv_diag(A, ...)), diag(S), tolerance = tol)
}

test_that("matches the dense inverse", {
  A <- lap2d(12)
  expect_selinv(A)
  expect_selinv(A, threads = 4)
  expect_selinv(A, relax = FALSE)
  expect_selinv(A, method = "ldlt")
  expect_selinv(A, perm = rev(seq_len(nrow(A))))
  expect_selinv(as(A, "generalMatrix"))
  expect_selinv(Matrix::t(A)) # uplo flips
  expect_selinv(as.matrix(A))
  expect_selinv(Diagonal(5, 2))
  expect_selinv(Matrix(crossprod(matrix(sin(1:36), 6)) + diag(6)))
  expect_selinv(sparseMatrix(1, 1, x = 4))
})

test_that("indefinite matrices use LDL'", {
  A <- lap2d(9, shift = -1.3)
  expect_selinv(A)
  expect_error(sparse_inv(A, method = "cholesky"), "not positive definite")
})

test_that("log determinant and dimnames", {
  A <- lap2d(6)
  Z <- sparse_inv(A)
  expect_equal(attr(Z, "log_abs_det"), as.numeric(determinant(as.matrix(A))$modulus))
  expect_lt(attr(Z, "residual"), 1e-12)
  dimnames(A) <- rep(list(paste0("v", 1:36)), 2)
  expect_identical(dimnames(sparse_inv(A)), dimnames(A))
  expect_identical(names(sparse_inv_diag(A)), rownames(A))
  A@Dimnames <- list(paste0("r", 1:36), paste0("c", 1:36)) # valid; Matrix reports the column names
  expect_identical(dimnames(sparse_inv(A)), dimnames(A))
})

test_that("bad input is an error, not a crash", {
  A <- lap2d(4)
  expect_error(sparse_inv(A[, 1:3]), "square")
  B <- as(A, "generalMatrix"); B[1, 2] <- 5
  expect_error(sparse_inv(B), "symmetric")
  A2 <- A; A2@x[3] <- NA
  expect_error(sparse_inv(A2), "NA")
  expect_error(sparse_inv(A, perm = rep(1, 16)), "permutation")
  expect_error(sparse_inv(A, perm = 1:3), "permutation")
  expect_error(sparse_inv(A, perm = 0:15), "permutation")
  expect_error(sparse_inv(A, perm = 1:16 + 0.5), "permutation")
  for (th in list(0, NA, 1.5, "2")) expect_error(sparse_inv(A, threads = th), "threads")
  for (rl in list(1, NA, NULL)) expect_error(sparse_inv(A, relax = rl), "relax")
  expect_error(sparse_inv(data.frame(1)), "must be a numeric matrix")
  expect_error(sparse_inv(sparseMatrix(1:2, 1:2, x = c(1, 0))), "singular")
})

test_that("empty and structurally empty matrices are handled", {
  expect_length(sparse_inv_diag(Matrix(0, 0, 0, sparse = TRUE)), 0)
  expect_equal(dim(sparse_inv(Matrix(0, 0, 0, sparse = TRUE))), c(0L, 0L))
  expect_error(sparse_inv(as(Matrix(0, 3, 3, sparse = TRUE), "symmetricMatrix")), "singular")
})

test_that("numerically singular or unstable problems are errors", {
  w <- 0.47226381263037387
  expect_error(sparse_inv(Matrix(c(w, -w, -w, w), 2, sparse = TRUE)), "singular")
  star <- sparseMatrix(c(1:17, 1:16), c(1:17, rep(17, 16)), symmetric = TRUE,
                       x = c(rep(1, 15), 1e-20, 3, rep(1, 16)))
  expect_error(sparse_inv(star), "unstable")
  # Condition number 9, but tiny pivots make a factorization without global pivoting lose 11 digits.
  M <- matrix(0, 9, 9)
  M[upper.tri(M, TRUE)] <- c(1e-6,0,1e-7,2,0,1,0,0,0,1e-7,0,0,0,0,3,0,2,0,0,1,1e-6,-1,2,-1,0,0,0,3,0,1,0,2,0,0,0,1e-6,0,0,0,-1,2,-1,0,0,3e-7)
  expect_error(sparse_inv(M + t(M) - diag(diag(M))), "unstable")
})

test_that("sparse_inv_at returns requested entries in order", {
  A <- lap2d(12); n <- nrow(A); S <- solve(as.matrix(A)); dimnames(S) <- NULL
  set.seed(1)
  for (k in c(1, 5, 500)) {
    i <- sample(n, k, TRUE); j <- sample(n, k, TRUE)
    expect_equal(sparse_inv_at(A, i, j), S[cbind(i, j)], tolerance = 1e-9)
    expect_equal(sparse_inv_at(A, cbind(i, j)), S[cbind(i, j)], tolerance = 1e-9)
    expect_equal(sparse_inv_at(A, j, i, threads = 3), S[cbind(i, j)], tolerance = 1e-9)
  }
  expect_equal(sparse_inv_at(A, 1:n, 1:n), diag(S), tolerance = 1e-9)
  expect_equal(sparse_inv_at(A, 1:n, 7), S[, 7], tolerance = 1e-9)
  expect_equal(sparse_inv_at(A, 7, 1:n), S[7, ], tolerance = 1e-9)
  expect_equal(sparse_inv_at(A, c(1, n, 1), c(n, 1, n)), rep(S[1, n], 3), tolerance = 1e-9)
  expect_equal(sparse_inv_at(A, as.matrix(expand.grid(1:n, 1:n))), c(S), tolerance = 1e-9)
  expect_identical(sparse_inv_at(A, integer(), integer()), numeric())
  B <- lap2d(9, shift = -1.3) # indefinite
  expect_equal(sparse_inv_at(B, 1:20, 81:62), solve(as.matrix(B))[cbind(1:20, 81:62)], tolerance = 1e-9, ignore_attr = TRUE)
  expect_equal(sparse_inv_at(Diagonal(5, 2), c(1, 1), c(1, 5)), c(0.5, 0))
})

test_that("sparse_inv_at checks every position before computing", {
  A <- lap2d(4)
  singular <- sparseMatrix(1:16, 1:16, x = c(rep(1, 15), 0)) # would fail if any computing were done
  for (M in list(A, singular)) {
    expect_error(sparse_inv_at(M, c(1, 17, 0), c(1, 1, 2)), "2 of 3 .* number 2: \\(17, 1\\)")
    expect_error(sparse_inv_at(M, c(1, NA), c(1, 1)), "1 of 2")
    expect_error(sparse_inv_at(M, 1.5, 1), "whole numbers")
    expect_error(sparse_inv_at(M, -1, 1), "invalid")
    expect_error(sparse_inv_at(M, 1, Inf), "invalid")
    expect_error(sparse_inv_at(M, 1:3, 1:2), "differ in length")
    expect_error(sparse_inv_at(M, 1:3), "two-column")
    expect_error(sparse_inv_at(M, matrix(1, 2, 3)), "two-column")
    expect_error(sparse_inv_at(M, cbind(1:3, 4:6), 1), "mixture")
    expect_error(sparse_inv_at(M, cbind(1:3, 4:6), cbind(1:3, 4:6)), "mixture")
    expect_error(sparse_inv_at(M, integer(), 99), "differ in length")
    expect_error(sparse_inv_at(M, 1 + 1e-7, 1), "1.0000001")
    expect_warning(try(sparse_inv_at(M, 2^60, 1), silent = TRUE), NA)
    expect_error(sparse_inv_at(M, "a", "b"), "match\\(\\)")
    expect_error(sparse_inv_at(M, factor(1), 1), "row and column numbers")
  }
  expect_error(sparse_inv_at(singular, 1, 1), "singular")
})

test_that("requested positions do not decide whether an indefinite matrix works", {
  set.seed(4)
  tried <- 0
  for (k in 1:60) { # small saddle-point systems
    B <- matrix(rnorm(40) * (runif(40) < 0.5), 4, 10)
    K <- rbind(cbind(diag(runif(10, 0.5, 2)), t(B)), cbind(B, matrix(0, 4, 4)))
    d <- tryCatch(sparse_inv_diag(K), error = function(e) NULL)
    if (is.null(d)) next
    tried <- tried + 1
    S <- solve(K); i <- sample(14, 14); j <- sample(14, 14)
    expect_equal(sparse_inv_at(K, i, j), S[cbind(i, j)], tolerance = 1e-7)
  }
  expect_gt(tried, 5)
})

test_that("time limits stop a computation with their own message", {
  A <- lap2d(500)
  expect_error({
    on.exit(setTimeLimit())
    setTimeLimit(elapsed = 0.1, transient = TRUE)
    for (k in 1:50) sparse_inv_diag(A)
  }, "time limit")
})

test_that("the two published configurations give the same results", {
  for (A in list(lap2d(12), lap2d(40), lap2d(9, shift = -1.3), Diagonal(5, 2))) for (th in c(1, 4)) for (how in c("selinv2011", "leftlooking")) {
    Z <- sparse_inv(A, method = how, threads = th)
    S <- solve(as.matrix(A)); k <- stored(Z)
    expect_equal(as.matrix(Z)[k], S[k], tolerance = 1e-9, ignore_attr = TRUE)
    expect_equal(as.numeric(sparse_inv_diag(A, method = how, threads = th)), diag(S), tolerance = 1e-9)
    expect_equal(sparse_inv_at(A, 1, 1:4, method = how), S[1, 1:4], tolerance = 1e-9)
  }
})
