# Matrices and data sets that ship with R and with packages.

test_that("Matrix: CAex", {
  A <- package_data("Matrix", "CAex") # symmetric 72 x 72, stored as general
  expect_s4_class(A, "dgCMatrix")
  M <- as.matrix(A)
  expect_inverse(forceSymmetric(crossprod(A) + Diagonal(72, 0.1)))
  ev <- eigen(M, symmetric = TRUE, only.values = TRUE)$values
  shift <- max(0, -min(ev)) + 0.05
  expect_inverse(forceSymmetric(A + Diagonal(72, shift)))
  # as it is: indefinite or singular, so the answer may be refused but not wrong
  expect_false("WRONG" %in% right_or_refused(A))
})

test_that("Matrix: KNex least squares", {
  X <- package_data("Matrix", "KNex")$mm # 1850 x 712
  XtX <- crossprod(X)
  S <- chol2inv(chol(as.matrix(XtX)))
  expect_inverse(XtX, S, tol = 1e-8)
  expect_inverse(forceSymmetric(XtX + Diagonal(ncol(X), 1e-2)), tol = 1e-9)
  Z <- as(sparse_inv(XtX, pattern = "A"), "generalMatrix")
  lev <- as.numeric(Matrix::rowSums((X %*% Z) * X))
  expect_equal(sum(lev), 712, tolerance = 1e-9) # the trace of the hat matrix is its rank
  expect_equal(lev, rowSums(qr.Q(qr(as.matrix(X)))^2), tolerance = 1e-8)
})

test_that("Matrix: USCounties, spatial models", {
  W <- package_data("Matrix", "USCounties") # 3111 counties, row-standardized then symmetrized
  n <- nrow(W)
  cols <- c(1, 500, 1234, 2222, n)
  expect_inverse_columns(forceSymmetric(graph_laplacian(W) + 0.1 * Diagonal(n)), cols)
  for (rho in c(-0.5, 0.9)) { # simultaneous autoregression: (I - rho W)'(I - rho W)
    B <- Diagonal(n) - rho * W
    expect_inverse_columns(forceSymmetric(crossprod(B)), cols, tol = 1e-9)
    expect_equal(attr(sparse_inv_diag(crossprod(B)), "log_abs_det"),
                 2 * as.numeric(Matrix::determinant(as(B, "generalMatrix"))$modulus), tolerance = 1e-9)
  }
  expect_inverse_columns(Diagonal(n) - 0.95 * W, cols)
})

test_that("Matrix: wrld_1deg, 15260 grid cells", {
  W <- package_data("Matrix", "wrld_1deg")
  n <- nrow(W)
  Q <- forceSymmetric(graph_laplacian(W) + 0.05 * Diagonal(n))
  expect_inverse_columns(Q, c(1, 7000, n))
  expect_equal(as.numeric(sparse_inv_diag(Q, threads = 2)), as.numeric(sparse_inv_diag(Q)), tolerance = 1e-12)
})

test_that("spam: adjacency of US counties", {
  skip_if_not_installed("spam")
  for (nm in c("UScounties.storder", "UScounties.ndorder")) {
    s <- package_data("spam", nm)
    suppressWarnings(suppressMessages(loadNamespace("spam")))
    W <- sparseMatrix(j = s@colindices, p = s@rowpointers - 1L, x = s@entries, dims = s@dimension)
    Q <- forceSymmetric(graph_laplacian(W) + 0.5 * Diagonal(nrow(W)))
    expect_inverse_columns(Q, c(1, 1000, nrow(W)))
  }
})

test_that("mgcv: Columbus neighbourhoods from polygons", {
  skip_if_not_installed("mgcv")
  p <- package_data("mgcv", "columb.polys") # list of polygon coordinates
  key <- lapply(p, function(x) unique(paste(x[, 1], x[, 2])))
  W <- outer(seq_along(key), seq_along(key), Vectorize(function(i, j) i != j && any(key[[i]] %in% key[[j]])))
  L <- graph_laplacian(as(W, "CsparseMatrix"))
  expect_inverse(forceSymmetric(L + 0.2 * Diagonal(nrow(L))))
})

test_that("sp: tapered kriging of the meuse data", {
  skip_if_not_installed("sp")
  m <- package_data("sp", "meuse")
  d <- as.matrix(dist(cbind(m$x, m$y)))
  dimnames(d) <- NULL
  K <- exp(-d / 300) * ifelse(d < 600, (1 - d / 600)^2 * (1 + d / 1200), 0) + 0.1 * diag(nrow(d))
  expect_inverse(as(K, "CsparseMatrix"))
})

test_that("nlme: crossed and nested designs", {
  skip_if_not_installed("nlme")
  for (nm in c("Oats", "Pixel", "Assay", "Oxide")) {
    d <- as.data.frame(package_data("nlme", nm))
    f <- Filter(is.factor, d)
    Z <- do.call(cbind, lapply(f, function(x) indicator(factor(as.character(x)))))
    A <- forceSymmetric(crossprod(cbind(1, Z)) + Diagonal(ncol(Z) + 1, 0.5))
    expect_inverse(A)
  }
})

test_that("datasets: covariance and correlation matrices", {
  for (d in list(mtcars, iris[1:4], USArrests, swiss, stackloss, attitude)) {
    S <- cov(d)
    expect_inverse(cor(d), tol = 1e-9)
    expect_inverse(S, tol = 1e-7)
    expect_identical(names(sparse_inv_diag(S)), names(d))
    # variance inflation factors
    r2 <- vapply(seq_along(d), function(k) summary(lm(d[[k]] ~ as.matrix(d[-k])))$r.squared, 0)
    expect_equal(as.numeric(sparse_inv_diag(cor(d))), 1 / (1 - r2), tolerance = 1e-8)
  }
  expect_inverse(Harman74.cor$cov)
  expect_inverse(ability.cov$cov)
  expect_inverse(cor(longley), tol = 1e-8) # the classical collinear example
})

test_that("datasets: precision of a gridded and a monthly random effect", {
  h <- volcano # 87 x 61: weights that vary over the grid
  Q <- forceSymmetric(grid_laplacian(nrow(h), ncol(h)) * 4 + Diagonal(length(h), (c(h) - 90) / 100))
  expect_inverse_columns(Q, c(1, 2000, length(h)))
  n <- length(UKDriverDeaths)
  D2 <- Matrix::diff(Diagonal(n), differences = 2); D12 <- Matrix::diff(Diagonal(n), lag = 12)
  Q <- forceSymmetric(1e3 * crossprod(D2) + 50 * crossprod(D12) + Diagonal(n, as.numeric(UKDriverDeaths) / 1000))
  expect_inverse(Q, tol = 1e-9)
})
