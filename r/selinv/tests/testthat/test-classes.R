# Every way a user can hold a symmetric matrix must give the same answer.

base_spd <- function() {
  A <- as.matrix(random_spd(14, 0.15, seed = 3))
  dimnames(A) <- NULL
  A
}

test_that("all numeric Matrix classes give the same result", {
  M <- base_spd()
  S <- dense_inverse(M)
  D <- Matrix(M, sparse = FALSE, doDiag = FALSE)
  C <- as(as(M, "CsparseMatrix"), "symmetricMatrix")
  G <- as(C, "generalMatrix")
  objects <- list(
    base = M, dgC = G, dgR = as(G, "RsparseMatrix"), dgT = as(G, "TsparseMatrix"),
    dsC = C, dsR = as(C, "RsparseMatrix"), dsT = as(C, "TsparseMatrix"),
    dge = as(M, "generalMatrix"), dsy = as(D, "symmetricMatrix"),
    dsp = as(as(D, "symmetricMatrix"), "packedMatrix"),
    dpo = as(as(D, "symmetricMatrix"), "dpoMatrix"),
    dpp = as(as(as(D, "symmetricMatrix"), "dpoMatrix"), "packedMatrix"))
  classes <- c(dgC = "dgCMatrix", dgR = "dgRMatrix", dgT = "dgTMatrix", dsC = "dsCMatrix", dsR = "dsRMatrix",
               dsT = "dsTMatrix", dge = "dgeMatrix", dsy = "dsyMatrix", dsp = "dspMatrix",
               dpo = "dpoMatrix", dpp = "dppMatrix")
  for (nm in names(classes)) expect_identical(as.vector(class(objects[[nm]])), classes[[nm]])
  ref <- sparse_inv_diag(C)
  for (nm in names(objects)) {
    A <- objects[[nm]]
    expect_inverse(A, S)
    expect_identical(sparse_inv_diag(A), ref, info = nm)
    expect_identical(as.vector(class(sparse_inv(A))), "dsCMatrix")
  }
})

test_that("uplo does not matter", {
  C <- as(as(base_spd(), "CsparseMatrix"), "symmetricMatrix")
  S <- dense_inverse(C)
  for (cl in c("CsparseMatrix", "RsparseMatrix", "TsparseMatrix", "unpackedMatrix", "packedMatrix"))
    for (uplo in c("U", "L")) {
      A <- as(forceSymmetric(C, uplo), cl)
      expect_identical(A@uplo, uplo)
      expect_inverse(A, S)
    }
})

test_that("correlation matrix classes work", {
  R <- cov2cor(base_spd())
  for (cl in c("corMatrix", "dpoMatrix")) expect_inverse(as(R, cl), dense_inverse(R))
  expect_inverse(pack(as(R, "corMatrix")), dense_inverse(R))
  expect_inverse(nearPD(R)$mat, dense_inverse(R))
})

test_that("diagonal, unit diagonal and triangular storage work", {
  expect_inverse(Diagonal(6), diag(6))
  expect_inverse(Diagonal(6, 1:6), diag(1 / 1:6))
  expect_inverse(Diagonal(3, c(-2, 4, -8)), diag(1 / c(-2, 4, -8)))
  expect_inverse(Diagonal(4, rep(TRUE, 4)), diag(4))
  expect_inverse(diag(4), diag(4))
  tri <- as(as(Diagonal(5, 1:5), "CsparseMatrix"), "triangularMatrix")
  expect_s4_class(tri, "dtCMatrix")
  expect_inverse(tri, diag(1 / 1:5))
  unit <- as(as(Diagonal(5), "CsparseMatrix"), "triangularMatrix")
  expect_inverse(unit, diag(5))
  unit@diag <- "U"; unit@i <- integer(); unit@x <- numeric(); unit@p <- integer(6) # implicit unit diagonal
  expect_true(validObject(unit))
  expect_inverse(unit, diag(5))
  expect_error(sparse_inv(Matrix::triu(as(base_spd(), "CsparseMatrix"))), "symmetric")
})

test_that("permutation matrices that are symmetric work", {
  P <- as(c(2L, 1L, 4L, 3L, 5L), "pMatrix")
  expect_inverse(P, as.matrix(P) * 1)
  expect_error(sparse_inv(as(c(2L, 3L, 1L), "pMatrix")), "symmetric")
})

test_that("integer, logical and pattern matrices are read as numbers", {
  I <- matrix(c(4L, 1L, 0L, 1L, 5L, 2L, 0L, 2L, 6L), 3)
  expect_type(I, "integer")
  expect_inverse(I, dense_inverse(I))
  L <- matrix(c(TRUE, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, TRUE, TRUE), 3) # indefinite
  S <- dense_inverse(L * 1)
  expect_inverse(L, S)
  lC <- as(L, "CsparseMatrix")
  for (A in list(lC, forceSymmetric(lC), as(lC, "nMatrix"), forceSymmetric(as(lC, "nMatrix")),
                 as(lC, "TsparseMatrix"), as(lC, "RsparseMatrix"), Matrix(L, sparse = FALSE)))
    expect_inverse(A, S)
})

test_that("triplets with repeated positions are summed", {
  # (1,2) is stored twice, as is the first diagonal entry
  A <- new("dsTMatrix", i = c(0L, 0L, 0L, 0L, 1L, 2L, 1L), j = c(0L, 0L, 1L, 1L, 1L, 2L, 2L),
           x = c(2, 3, 0.5, 0.5, 4, 5, -1), Dim = c(3L, 3L), uplo = "U")
  expect_inverse(A, dense_inverse(matrix(c(5, 1, 0, 1, 4, -1, 0, -1, 5), 3)))
  expect_inverse(as(A, "generalMatrix"), dense_inverse(as.matrix(A)))
  n <- sparseMatrix(c(1, 1, 2, 1, 2), c(1, 1, 2, 2, 1), dims = c(2, 2), repr = "T") # a pattern: repeats are not summed
  n <- as(n, "nMatrix")
  B <- n; B[1, 2] <- FALSE; B[2, 1] <- FALSE
  expect_equal(as.numeric(sparse_inv_diag(B)), c(1, 1))
})

test_that("explicit zeros are kept in the pattern and do no harm", {
  A <- tridiag(8, 4, -1)
  Z <- sparseMatrix(c(1:8, 1:7, 1), c(1:8, 2:8, 8), x = c(rep(4, 8), rep(-1, 7), 0), symmetric = TRUE)
  expect_equal(length(Z@x), 16L)
  expect_inverse(Z, dense_inverse(A))
  expect_true(any(stored_ij(sparse_inv(Z, "A")) %*% c(100, 1) == 108)) # so (1, 8) was computed
  A0 <- A; A0@x[] <- ifelse(A0@x == -1, 0, A0@x) # all off-diagonal entries zero
  expect_inverse(A0, diag(8) / 4)
  G <- as(Z, "generalMatrix"); G@x[G@x == 0] <- c(0, -0)
  expect_inverse(G, dense_inverse(A))
})

test_that("a missing diagonal entry counts as zero", {
  A <- sparseMatrix(c(1, 1, 2), c(1, 2, 3), x = c(2, 1, 1), symmetric = TRUE, dims = c(3, 3))
  expect_equal(diff(A@p), c(1L, 1L, 1L))
  expect_inverse(A, dense_inverse(matrix(c(2, 1, 0, 1, 0, 1, 0, 1, 0), 3)))
  B <- sparseMatrix(c(1, 1), c(1, 2), x = c(2, 1), symmetric = TRUE, dims = c(2, 2))
  expect_inverse(B, matrix(c(0, 1, 1, -2), 2))
})

test_that("cached factors are neither trusted nor changed", {
  A <- as(random_spd(30, 0.1, seed = 5), "CsparseMatrix")
  S <- dense_inverse(A)
  Matrix::solve(A, rep(1, 30))
  invisible(Cholesky(A))
  expect_gt(length(A@factors), 0)
  before <- A@factors
  expect_inverse(A, S)
  expect_identical(A@factors, before)
  A@x[diff(c(0L, A@p)) > 0] <- A@x[diff(c(0L, A@p)) > 0] # keep the factor, then change the values
  stale <- A
  stale@x <- 2 * A@x
  expect_gt(length(stale@factors), 0)
  expect_inverse(stale, S / 2)
  D <- as(as.matrix(A), "dpoMatrix")
  invisible(chol(D))
  expect_inverse(D, S)
})

test_that("the input is not modified", {
  A <- as(random_spd(25, 0.1, seed = 6), "CsparseMatrix")
  copy <- A
  copy@x <- A@x + 0; copy@i <- A@i + 0L; copy@p <- A@p + 0L
  i <- c(3, 1); j <- c(25, 1); perm <- 25:1
  sparse_inv(A); sparse_inv_diag(A, perm = perm); sparse_inv_at(A, i, j, perm = perm)
  expect_identical(A@x, copy@x)
  expect_identical(A@i, copy@i)
  expect_identical(A@p, copy@p)
  expect_identical(list(i, j, perm), list(c(3, 1), c(25, 1), 25:1))
})

test_that("dimnames are carried over from every class", {
  M <- base_spd()
  nm <- paste0("v", seq_len(nrow(M)))
  dimnames(M) <- list(nm, nm)
  C <- as(as(M, "CsparseMatrix"), "symmetricMatrix")
  for (A in list(M, C, as(C, "generalMatrix"), as(C, "TsparseMatrix"), as(C, "RsparseMatrix"),
                 as(C, "unpackedMatrix"), as(C, "packedMatrix"), forceSymmetric(C, "L"))) {
    for (pat in c("L", "A")) expect_identical(dimnames(sparse_inv(A, pat)), list(nm, nm))
    expect_identical(names(sparse_inv_diag(A)), nm)
    expect_null(names(sparse_inv_at(A, 1:3, 1:3)))
    expect_equal(sparse_inv(A)["v3", "v3"], sparse_inv_at(A, 3, 3), tolerance = 1e-12)
  }
  # a base matrix with names on one side only
  for (side in 1:2) {
    B <- unname(M); dimnames(B) <- if (side == 1) list(nm, NULL) else list(NULL, nm)
    expect_identical(names(sparse_inv_diag(B)), nm)
  }
  # different row and column names: still a symmetric matrix of numbers
  B <- M; dimnames(B) <- list(nm, toupper(nm))
  expect_inverse(B, dense_inverse(M))
  expect_inverse(as(as(B, "CsparseMatrix"), "generalMatrix"), dense_inverse(M))
  # names(dimnames()), as from table() and crossprod()
  B <- M; names(dimnames(B)) <- c("a", "a")
  expect_identical(names(sparse_inv_diag(B)), nm)
  expect_null(names(sparse_inv_diag(unname(M))))
})

test_that("results of common R operations are accepted", {
  set.seed(8)
  X <- rsparsematrix(40, 12, 0.3)
  S <- dense_inverse(crossprod(as.matrix(X)) + diag(12))
  expect_inverse(crossprod(X) + Diagonal(12), S)
  expect_inverse(Matrix::t(X) %*% X + Diagonal(12), S)                 # dgCMatrix
  expect_inverse(tcrossprod(Matrix::t(X)) + diag(12), S)
  expect_inverse(crossprod(as.matrix(X)) + diag(12), S)
  tab <- table(g = rep(1:3, each = 6), h = rep(1:2, 9))
  expect_inverse(crossprod(tab) + 10 * diag(2), dense_inverse(crossprod(unclass(tab)) + 10 * diag(2)))
  A <- Matrix::bdiag(tridiag(4, 3, 1), Diagonal(2, 5), matrix(c(2, 1, 1, 2), 2))
  expect_inverse(A)
  expect_inverse(kronecker(tridiag(4, 3, 1), tridiag(5, 3, -1)))
  expect_inverse(var(mtcars), dense_inverse(var(mtcars)), tol = 1e-8)
  # not exactly symmetric, because of rounding only
  B <- crossprod(as.matrix(X)) + diag(12)
  B[upper.tri(B)] <- B[upper.tri(B)] * (1 + 4e-16)
  expect_inverse(B, S)
  expect_inverse(as(B, "CsparseMatrix"), S)
})

test_that("base matrices with an S3 class are accepted", {
  M <- matrix(c(4, 1, 1, 3), 2)
  expect_equal(as.numeric(sparse_inv_diag(structure(M, class = c("lavaan.matrix.symmetric", "matrix")))), diag(solve(M)))
  tab <- table(c(1, 1, 1, 2, 2), c(1, 1, 2, 1, 2))
  expect_equal(sparse_inv_at(tab, c(1, 1, 2), c(1, 2, 2)), c(1, -1, 2))
})

test_that("sizes 1, 2 and disconnected blocks work", {
  expect_inverse(matrix(5), matrix(0.2))
  expect_inverse(matrix(-5L), matrix(-0.2))
  expect_inverse(Matrix(c(2, 1, 1, 2), 2), matrix(c(2, -1, -1, 2) / 3, 2))
  A <- Matrix::bdiag(lapply(1:40, function(k) tridiag(k %% 4 + 2, 3 + k, 1)))
  expect_inverse(A)
  expect_identical(sparse_inv_at(A, 1, nrow(A)), 0) # different blocks are independent
  p <- (seq_len(nrow(A)) * 37) %% nrow(A) + 1
  expect_false(anyDuplicated(p) > 0)
  expect_inverse(A[p, p])
})

test_that("options do not change the answer", {
  A <- random_spd(120, 0.03, seed = 9)
  S <- dense_inverse(A)
  set.seed(1)
  for (method in c("auto", "cholesky", "ldlt")) for (relax in c(TRUE, FALSE)) for (threads in c(1, 2L))
    expect_inverse(A, S, method = method, relax = relax, threads = threads)
  for (k in 1:3) expect_inverse(A, S, perm = sample(120))
  expect_inverse(A, S, perm = 1:120)
  expect_inverse(-A, -S, tol = 1e-10)
  # permuting the matrix permutes the inverse
  p <- sample(120)
  expect_lt(max_error(sparse_inv_diag(A[p, p]), diag(S)[p]), 1e-12)
})

test_that("scaling the matrix scales the inverse", {
  A <- random_spd(40, 0.1, seed = 10)
  S <- dense_inverse(A)
  for (s in c(1e-200, 1e-100, 1e-12, 1e12, 1e100, 1e200))
    expect_lt(max_error(sparse_inv_diag(A * s) * s, diag(S)), 1e-11)
  # variables in very different units
  u <- 10^seq(-6, 6, length.out = 40)
  B <- forceSymmetric(Diagonal(40, u) %*% A %*% Diagonal(40, u))
  expect_inverse(B, S / tcrossprod(u), tol = 1e-9)
})

test_that("the dense backend is known", {
  expect_true(selinv_backend() %in% c("Accelerate", "portable (pure Rust)"))
})
