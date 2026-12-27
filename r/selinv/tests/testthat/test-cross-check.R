# Agreement with other implementations on shared positions.

cases <- function() {
  set.seed(21)
  X <- rsparsematrix(500, 200, 0.01)
  g <- cbind(indicator(factor(sample(60, 900, TRUE), 1:60)), indicator(factor(sample(45, 900, TRUE), 1:45)))
  list(grid = forceSymmetric(grid_laplacian(25, 18) + 0.1 * Diagonal(450)),
       spde = forceSymmetric(crossprod(grid_laplacian(20, 20) + 0.2 * Diagonal(400))),
       chain = tridiag(3000, 2.1, -1),
       random = random_spd(300, 0.01, seed = 22),
       ridge = forceSymmetric(crossprod(X) + 0.3 * Diagonal(200)),
       crossed = forceSymmetric(crossprod(g) + Diagonal(105)),
       arrow = forceSymmetric(sparseMatrix(c(1:200, 1:199), c(1:200, rep(200, 199)),
                                           x = c(rep(2, 199), 300, rep(1, 199)), symmetric = TRUE)),
       blocks = forceSymmetric(Matrix::bdiag(lapply(1:20, function(k) crossprod(matrix(rnorm(k^2), k)) + diag(k)))),
       dense = forceSymmetric(as(crossprod(matrix(rnorm(120 * 80), 120)), "CsparseMatrix")))
}

# Compare the selected inverse Z of another package with ours where both have entries.
expect_agreement <- function(Q, Z, tol, info) {
  d <- as.numeric(sparse_inv_diag(Q))
  k <- stored_ij(Q)
  theirs <- as(Z, "generalMatrix")[k]
  ours <- as(sparse_inv(Q), "generalMatrix")[k]
  expect_lt(max_error(ours, theirs, d[k[, 1]], d[k[, 2]]), tol, label = info)
  expect_lt(max_error(d, Matrix::diag(Z), d, d), tol, label = info)
  z <- stored_ij(Z) # everything they computed, through sparse_inv_at()
  if (nrow(z) > 20000) z <- z[seq(1, nrow(z), length.out = 20000), ]
  expect_lt(max_error(sparse_inv_at(Q, z), as(Z, "generalMatrix")[z], d[z[, 1]], d[z[, 2]]), tol, label = info)
}

test_that("agrees with TMB:::solveSubset", {
  skip_if_not_installed("TMB")
  solve_subset <- from_package("TMB", "solveSubset")
  Q <- cases()
  for (nm in names(Q)) {
    expect_agreement(Q[[nm]], solve_subset(Q[[nm]]), 1e-10, nm)
    expect_equal(as.numeric(sparse_inv_diag(Q[[nm]])), as.numeric(solve_subset(Q[[nm]], diag = TRUE)), tolerance = 1e-10)
  }
})

test_that("agrees with sparseinv::Takahashi_Davis", {
  skip_if_not_installed("sparseinv")
  takahashi <- from_package("sparseinv", "Takahashi_Davis")
  Q <- cases()
  for (nm in names(Q)) expect_agreement(Q[[nm]], takahashi(as(Q[[nm]], "generalMatrix")), 1e-10, nm)
})

test_that("agrees with Matrix::solve", {
  Q <- cases()
  for (nm in names(Q)) {
    n <- nrow(Q[[nm]])
    expect_inverse_columns(Q[[nm]], unique(c(1, n %/% 3, n)))
  }
})

test_that("agrees with chol2inv and Matrix's determinant", {
  Q <- cases()
  for (nm in setdiff(names(Q), "chain")) expect_inverse(Q[[nm]], chol2inv(chol(as.matrix(Q[[nm]]))))
  for (nm in names(Q))
    expect_equal(attr(sparse_inv(Q[[nm]]), "log_abs_det"), as.numeric(Matrix::determinant(Q[[nm]])$modulus), tolerance = 1e-10)
})

test_that("a permutation from Matrix::Cholesky can be passed on", {
  for (Q in cases()[c("grid", "crossed")]) {
    p <- Cholesky(Q, perm = TRUE, LDL = FALSE)@perm + 1L
    expect_inverse(Q, perm = p)
  }
})
