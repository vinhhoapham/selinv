# Statistical models. Where possible the reference is a formula or another algorithm,
# not a dense inverse of the same matrix.

test_that("random walk from zero: covariance min(i, j)", {
  n <- 400
  Q <- tridiag(n, c(rep(2, n - 1), 1), -1)
  expect_inverse(Q, outer(1:n, 1:n, pmin) * 1)
  expect_equal(as.numeric(sparse_inv_diag(Q)), 1:n, tolerance = 1e-10)
})

test_that("Brownian bridge: covariance i (n + 1 - j) / (n + 1)", {
  n <- 300
  S <- outer(1:n, 1:n, function(i, j) pmin(i, j) * (n + 1 - pmax(i, j)) / (n + 1))
  expect_inverse(tridiag(n, 2, -1), S)
})

test_that("AR(1): covariance sigma^2 phi^|h| / (1 - phi^2)", {
  ar1 <- function(n, phi, s2) tridiag(n, c(1, rep(1 + phi^2, n - 2), 1) / s2, -phi / s2)
  for (phi in c(-0.9, 0, 0.5, 0.99))
    expect_inverse(ar1(200, phi, 0.7), 0.7 * phi^abs(outer(1:200, 1:200, "-")) / (1 - phi^2))
  # long series: every marginal variance is the same number
  n <- 1e5
  Q <- ar1(n, 0.95, 2)
  v <- 2 / (1 - 0.95^2)
  expect_lt(max(abs(sparse_inv_diag(Q) / v - 1)), 1e-10)
  h <- c(0, 1, 5, 50)
  expect_equal(sparse_inv_at(Q, 5e4, 5e4 + h), v * 0.95^h, tolerance = 1e-10)
  expect_equal(attr(sparse_inv_diag(Q), "log_abs_det"), log(1 - 0.95^2) - n * log(2), tolerance = 1e-10)
})

test_that("AR(2): autocovariances from the Yule-Walker equations", {
  n <- 250
  for (phi in list(c(0.5, 0.3), c(1.2, -0.5), c(0.1, -0.8))) {
    r <- numeric(n) # autocorrelation
    r[1:2] <- c(1, phi[1] / (1 - phi[2]))
    for (k in 3:n) r[k] <- phi[1] * r[k - 1] + phi[2] * r[k - 2]
    g0 <- 1 / (1 - phi[1] * r[2] - phi[2] * r[3])
    B <- bandSparse(n - 2, n, 0:2, list(rep(-phi[2], n), rep(-phi[1], n), rep(1, n))) # innovations 3..n
    Q <- crossprod(B) + Matrix::bdiag(solve(g0 * toeplitz(r[1:2])), Diagonal(n - 2, 0))
    expect_inverse(forceSymmetric(Q), g0 * toeplitz(r))
  }
})

test_that("random walk plus noise: hyperbolic closed form", {
  # Q = R / q + I / r, R the path Laplacian; posterior variances of the level
  exact <- function(n, q, r) {
    th <- acosh(1 + q / r / 2)
    function(i, j) {
      a <- pmin(i, j) - 0.5; b <- n - pmax(i, j) + 0.5 # cosh(a th) cosh(b th) / sinh(n th), no overflow
      q / sinh(th) * exp((a + b - n) * th) * (1 + exp(-2 * a * th)) * (1 + exp(-2 * b * th)) /
        (2 * (1 - exp(-2 * n * th)))
    }
  }
  for (q in c(0.01, 1, 25)) {
    n <- 200
    Q <- forceSymmetric(path_laplacian(n) / q + Diagonal(n, 1 / 0.4))
    expect_inverse(Q, outer(1:n, 1:n, exact(n, q, 0.4)))
  }
  n <- 20000
  Q <- forceSymmetric(path_laplacian(n) / 0.1 + Diagonal(n))
  f <- exact(n, 0.1, 1)
  expect_lt(max(abs(sparse_inv_diag(Q) / f(1:n, 1:n) - 1)), 1e-10)
  expect_equal(sparse_inv_at(Q, 1:100, 101:200), f(1:100, 101:200), tolerance = 1e-10)
})

test_that("cyclic seasonal effects: circulant covariance from the FFT", {
  n <- 360
  L <- 2 * Diagonal(n) - sparseMatrix(1:n, c(2:n, 1), x = 1) - sparseMatrix(c(2:n, 1), 1:n, x = 1)
  Q <- crossprod(L) * 50 + Diagonal(n, 0.3)
  s <- Re(fft(1 / (50 * (2 - 2 * cos(2 * pi * (0:(n - 1)) / n))^2 + 0.3))) / n
  expect_inverse(forceSymmetric(Q), toeplitz(s), tol = 1e-9)
})

test_that("Matern SPDE precision on a grid: exact by cosine transform", {
  # Q = tau^2 (kappa^2 I + G)^2 (alpha = 2) has eigenvectors u_k %x% u_l, u the DCT basis
  dct <- function(n) {
    U <- outer(1:n, 0:(n - 1), function(i, k) cos(pi * (i - 0.5) * k / n))
    sweep(U, 2, sqrt(colSums(U^2)), "/")
  }
  lam <- function(n) 2 - 2 * cos(pi * (0:(n - 1)) / n)
  for (dims in list(c(70, 50), c(200, 12))) for (kappa in c(0.2, 1)) {
    nr <- dims[1]; nc <- dims[2]
    K <- kappa^2 * Diagonal(nr * nc) + grid_laplacian(nr, nc)
    Q <- forceSymmetric(1.7^2 * crossprod(K))
    D <- 1 / (1.7^2 * (kappa^2 + outer(lam(nr), lam(nc), "+"))^2)
    Ur <- dct(nr); Uc <- dct(nc)
    v <- c(Ur^2 %*% D %*% t(Uc^2))
    expect_lt(max(abs(sparse_inv_diag(Q) / v - 1)), 1e-10)
    # covariances of cell (3, 4) with the whole field
    s <- c(Ur %*% (D * tcrossprod(Ur[3, ], Uc[4, ])) %*% t(Uc))
    k <- 3 + 3 * nr
    expect_lt(max_error(sparse_inv_at(Q, 1:(nr * nc), k), s, v, v[k]), 1e-10)
  }
})

test_that("SPDE model with observations: posterior covariance by the Woodbury formula", {
  set.seed(2)
  nr <- 18
  Q <- forceSymmetric(crossprod(0.3 * Diagonal(nr^2) + grid_laplacian(nr, nr)))
  obs <- sort(sample(nr^2, 50))
  A <- sparseMatrix(1:50, obs, x = 1, dims = c(50, nr^2))
  A <- (A + sparseMatrix(1:50, pmax(obs - 1, 1), x = 1, dims = c(50, nr^2))) / 2 # interpolation
  P <- as.matrix(dense_inverse(Q))
  PA <- P %*% as.matrix(Matrix::t(A))
  post <- P - PA %*% solve(as.matrix(A) %*% PA + 0.25 * diag(50), t(PA))
  expect_inverse(forceSymmetric(Q + crossprod(A) / 0.25), post)
})

random_map <- function(n, seed) { # neighbours of points in the plane: irregular degree
  set.seed(seed)
  d <- as.matrix(dist(cbind(runif(n), runif(n))))
  W <- d < sqrt(6 / (pi * n)) # about 6 neighbours, some isolated
  diag(W) <- FALSE
  W[cbind(1:(n - 1), 2:n)[seq(1, n - 1, 3), ]] <- TRUE
  as(W | t(W), "CsparseMatrix")
}

test_that("ICAR, proper CAR and Leroux priors", {
  for (seed in 1:3) {
    W <- random_map(250, seed)
    R <- graph_laplacian(W)
    e <- eigen(as.matrix(R), symmetric = TRUE)
    f <- function(g) e$vectors %*% (g(e$values) * t(e$vectors))
    expect_inverse(forceSymmetric(3 * R + Diagonal(250, 0.5)), f(function(l) 1 / (3 * l + 0.5)))
    expect_inverse(forceSymmetric(0.9 * R + 0.1 * Diagonal(250)), f(function(l) 1 / (0.9 * l + 0.1))) # Leroux
    Wd <- as(W, "dMatrix")
    expect_inverse(forceSymmetric(Diagonal(250, Matrix::rowSums(Wd) + 1e-3) - 0.99 * Wd), tol = 1e-9)
  }
})

test_that("BYM: joint precision of total and spatial effect", {
  # x | u ~ N(u, 1/tv), u ~ ICAR(tu), y | x ~ N(x, 1/w). Integrating out x leaves
  # u with precision tu R + diag(1 / (1/tv + 1/w)).
  n <- 220
  R <- graph_laplacian(random_map(n, 4))
  tu <- 2; tv <- 5
  w <- seq(0.5, 3, length.out = n)
  J <- rbind(cbind(Diagonal(n, w + tv), Diagonal(n, -tv)), cbind(Diagonal(n, -tv), tu * R + Diagonal(n, tv)))
  Su <- dense_inverse(tu * R + Diagonal(n, 1 / (1 / tv + 1 / w)))
  B <- diag(tv / (w + tv))                      # E(x | u, y) has slope B in u
  Sx <- diag(1 / (w + tv)) + B %*% Su %*% B
  Sxu <- B %*% Su
  expect_inverse(J, rbind(cbind(Sx, Sxu), cbind(t(Sxu), Su)))
})

test_that("one-way random effects: prediction error variances", {
  q <- 60; n <- 5; se <- 1.3; sb <- 0.8
  X <- cbind(1, indicator(factor(rep(1:q, each = n))))
  C <- crossprod(X) / se + Diagonal(q + 1, c(0, rep(1 / sb, q)))
  rho <- n * sb / (n * sb + se)
  v0 <- (sb + se / n) / q                       # variance of the estimated mean
  S <- matrix(rho^2 * v0, q + 1, q + 1)         # covariances of different groups
  S[1, ] <- S[, 1] <- -rho * v0
  diag(S) <- c(v0, rep(sb * (1 - rho) + rho^2 * v0, q))
  expect_inverse(forceSymmetric(C), S)
})

test_that("mixed-model equations agree with V = Z G Z' + R", {
  # var(beta-hat) and PEV of b computed from the marginal model of the observations
  check <- function(X, Z, g, se) {
    V <- as.matrix(Z %*% Diagonal(x = g) %*% Matrix::t(Z)) + se * diag(nrow(X))
    Vi <- solve(V)
    Sb <- solve(t(X) %*% Vi %*% X)
    P <- Vi - Vi %*% X %*% Sb %*% t(X) %*% Vi
    GZ <- g * as.matrix(Matrix::t(Z))
    S <- rbind(cbind(Sb, -Sb %*% t(X) %*% Vi %*% t(GZ)),
               cbind(-GZ %*% Vi %*% X %*% Sb, diag(g) - GZ %*% P %*% t(GZ)))
    W <- cbind(Matrix(X, sparse = TRUE), Z)
    M <- crossprod(W) / se + Diagonal(x = c(rep(0, ncol(X)), 1 / g))
    expect_inverse(forceSymmetric(M), S, tol = 1e-9)
  }
  set.seed(11)
  N <- 400
  school <- factor(sample(12, N, TRUE)); class <- interaction(school, sample(4, N, TRUE), drop = TRUE)
  X <- cbind(1, rnorm(N), rbinom(N, 1, 0.4))
  check(X, cbind(indicator(school), indicator(class)),
        rep(c(0.6, 0.2), c(nlevels(school), nlevels(class))), 1.1)                       # nested
  a <- factor(sample(40, N, TRUE)); b <- factor(sample(25, N, TRUE))
  check(X, cbind(indicator(a), indicator(b)), rep(c(2, 0.05), c(nlevels(a), nlevels(b))), 0.5) # crossed
  check(X, cbind(indicator(a), indicator(a) * X[, 2]), rep(c(1, 0.3), each = nlevels(a)), 0.9) # random slopes
})

test_that("animal model: inverse of Henderson's A-inverse is the relationship matrix", {
  set.seed(12)
  n <- 300
  sire <- dam <- integer(n)
  for (k in 21:n) { sire[k] <- sample(k - 1, 1); dam[k] <- sample(setdiff(seq_len(k - 1), sire[k]), 1) }
  A <- diag(n) # tabular method
  for (k in 21:n) {
    A[k, seq_len(k - 1)] <- A[seq_len(k - 1), k] <- (A[sire[k], seq_len(k - 1)] + A[dam[k], seq_len(k - 1)]) / 2
    A[k, k] <- 1 + A[sire[k], dam[k]] / 2
  }
  kid <- 21:n
  Tinv <- Diagonal(n) - sparseMatrix(rep(kid, 2), c(sire[kid], dam[kid]), x = 0.5, dims = c(n, n))
  d <- rep(1, n)
  d[kid] <- 1 - (diag(A)[sire[kid]] + diag(A)[dam[kid]]) / 4
  Ainv <- crossprod(Diagonal(x = 1 / sqrt(d)) %*% Tinv)
  expect_inverse(forceSymmetric(Ainv), A)
})

test_that("lme(): variances of the fixed effects", {
  skip_if_not_installed("nlme")
  d <- package_data("nlme", "Machines")
  fit <- from_package("nlme", "lme")(score ~ Machine, d, ~ 1 | Worker)
  s2 <- fit$sigma^2
  g <- as.numeric(from_package("nlme", "getVarCov")(fit))
  W <- cbind(Matrix(stats::model.matrix(~Machine, d), sparse = TRUE), indicator(factor(as.character(d$Worker))))
  M <- forceSymmetric(crossprod(W) / s2 + Diagonal(x = rep(c(0, 1 / g), c(3, nlevels(d$Worker)))))
  Z <- as.matrix(sparse_inv(M))
  expect_equal(diag(Z)[1:3], diag(fit$varFix), tolerance = 1e-6, ignore_attr = TRUE)
  expect_equal(sparse_inv_at(M, as.matrix(expand.grid(1:3, 1:3))), c(fit$varFix), tolerance = 1e-6)
})

test_that("gam(): Bayesian covariance of a penalized spline", {
  skip_if_not_installed("mgcv")
  set.seed(13)
  x <- sort(runif(300))
  y <- sin(6 * x) + rnorm(300, sd = 0.3)
  sm <- from_package("mgcv", "s")(x, bs = "ps", k = 40)
  B <- from_package("mgcv", "smooth.construct")(sm, data.frame(x = x), NULL) # unconstrained P-spline basis
  X <- Matrix(B$X, sparse = TRUE)
  P <- forceSymmetric(crossprod(X) + 0.8 * Matrix(B$S[[1]], sparse = TRUE))
  expect_lt(nnzero(P), 0.3 * 40^2)
  expect_inverse(P, tol = 1e-8)
  # Vp is the inverse of (X'X + sp S) / scale
  U <- B$X; S1 <- B$S[[1]]
  fit <- from_package("mgcv", "gam")(y ~ U - 1, paraPen = list(U = list(S1, sp = 0.8)), scale = 1)
  expect_lt(max_error(as.matrix(sparse_inv(P, "A"))[stored_ij(P)], fit$Vp[stored_ij(P)], largest = max(abs(fit$Vp))), 1e-9)
  expect_equal(as.numeric(sparse_inv_diag(P)), diag(fit$Vp), tolerance = 1e-9)
})

test_that("Whittaker smoother: effective degrees of freedom and leverages", {
  n <- 500
  D <- Matrix::diff(Diagonal(n), differences = 2)
  R <- crossprod(D)
  ev <- eigen(as.matrix(R), symmetric = TRUE, only.values = TRUE)$values
  for (lambda in c(1e-2, 1, 1e4)) {
    lev <- sparse_inv_diag(forceSymmetric(Diagonal(n) + lambda * R))
    expect_equal(sum(lev), sum(1 / (1 + lambda * pmax(ev, 0))), tolerance = 1e-8)
    expect_true(all(lev > 0 & lev <= 1))
  }
  expect_inverse(forceSymmetric(Diagonal(n) + 100 * R), tol = 1e-9)
})

test_that("Gaussian process with compact covariance: leave-one-out formulas", {
  set.seed(14)
  n <- 300
  x <- cbind(runif(n), runif(n))
  d <- as.matrix(dist(x)) / 0.18
  K <- as(ifelse(d < 1, (1 - d)^4 * (4 * d + 1), 0) + 0.05 * diag(n), "CsparseMatrix") # Wendland
  y <- rnorm(n)
  expect_inverse(K)
  prec <- sparse_inv_diag(K) # 1 / variance of y[i] given all others
  Ki <- as.matrix(K)
  for (i in c(1, 77, 300)) {
    b <- solve(Ki[-i, -i], Ki[-i, i])
    expect_equal(1 / prec[[i]], Ki[i, i] - sum(b * Ki[-i, i]), tolerance = 1e-9)
    expect_equal(y[i] - as.numeric(Matrix::solve(K, y))[i] / prec[[i]], sum(b * y[-i]), tolerance = 1e-9)
  }
})

test_that("Kalman smoother: block tridiagonal precision of a local linear trend", {
  n <- 150; m <- 2
  F <- matrix(c(1, 0, 1, 1), 2); W <- matrix(c(0.1, 0.02, 0.02, 0.03), 2); H <- t(c(1, 0)); r <- 0.5
  P0 <- matrix(c(4, 0.5, 0.5, 2), 2)
  seen <- !(1:n %in% c(10, 40:60, 150)) # missing observations
  # forward filter and backward (RTS) smoother for the covariances
  Pp <- Pf <- Ps <- vector("list", n); lag <- vector("list", n - 1)
  for (t in 1:n) {
    Pp[[t]] <- if (t == 1) P0 else F %*% Pf[[t - 1]] %*% t(F) + W
    G <- if (seen[t]) Pp[[t]] %*% t(H) / (c(H %*% Pp[[t]] %*% t(H)) + r) else matrix(0, 2, 1)
    Pf[[t]] <- (diag(2) - G %*% H) %*% Pp[[t]]
  }
  Ps[[n]] <- Pf[[n]]
  for (t in (n - 1):1) {
    J <- Pf[[t]] %*% t(F) %*% solve(Pp[[t + 1]])
    Ps[[t]] <- Pf[[t]] + J %*% (Ps[[t + 1]] - Pp[[t + 1]]) %*% t(J)
    lag[[t]] <- J %*% Ps[[t + 1]] # cov(state t, state t + 1)
  }
  # the same model as one sparse precision matrix
  B <- Diagonal(m * n) - kronecker(sparseMatrix(2:n, 1:(n - 1), x = 1, dims = c(n, n)), F)
  Q <- Matrix::t(B) %*% Matrix::bdiag(c(list(solve(P0)), rep(list(solve(W)), n - 1))) %*% B +
    kronecker(Diagonal(x = seen / r), crossprod(H))
  Q <- forceSymmetric(Q)
  expect_inverse(Q, tol = 1e-9)
  Z <- as.matrix(sparse_inv(Q, pattern = "A"))
  at <- function(t) m * (t - 1) + 1:m
  expect_lt(max(sapply(1:n, function(t) max(abs(Z[at(t), at(t)] - Ps[[t]])))), 1e-10)
  expect_lt(max(sapply(1:(n - 1), function(t) max(abs(Z[at(t), at(t + 1)] - lag[[t]])))), 1e-10)
})

test_that("ridge regression: leverages from the entries on the pattern of X'X", {
  set.seed(15)
  X <- rsparsematrix(600, 150, 0.02)
  for (lambda in c(0.01, 1, 100)) {
    A <- forceSymmetric(crossprod(X) + Diagonal(150, lambda))
    Z <- sparse_inv(A, pattern = "A")
    lev <- Matrix::rowSums((X %*% as(Z, "generalMatrix")) * X) # needs only entries where X'X is nonzero
    s <- svd(as.matrix(X))
    expect_equal(as.numeric(lev), c(s$u^2 %*% (s$d^2 / (s$d^2 + lambda))), tolerance = 1e-9)
    # the same through sparse_inv_at()
    nz <- as(as(X[1:20, ], "generalMatrix"), "TsparseMatrix")
    one <- vapply(1:20, function(i) {
      j <- nz@j[nz@i == i - 1L] + 1L; x <- nz@x[nz@i == i - 1L]
      if (!length(j)) return(0)
      sum(outer(x, x) * sparse_inv_at(A, as.matrix(expand.grid(j, j))))
    }, 0)
    expect_equal(one, as.numeric(lev)[1:20], tolerance = 1e-9)
  }
})

test_that("ordinary regression: standard errors and hat values of lm()", {
  set.seed(16)
  d <- data.frame(y = rnorm(200), f = factor(sample(20, 200, TRUE)), g = factor(sample(8, 200, TRUE)), x = rnorm(200))
  fit <- lm(y ~ f + g + x, d)
  X <- sparse.model.matrix(y ~ f + g + x, d)
  v <- sparse_inv_diag(crossprod(X))
  expect_equal(sqrt(as.numeric(v)) * summary(fit)$sigma, unname(coef(summary(fit))[, 2]), tolerance = 1e-9)
  expect_identical(names(v), names(coef(fit)))
  Z <- as(sparse_inv(crossprod(X)), "generalMatrix")
  expect_equal(as.numeric(Matrix::rowSums((X %*% Z) * X)), unname(hatvalues(fit)), tolerance = 1e-9)
})

test_that("log determinant gives the Gaussian log likelihood", {
  set.seed(17)
  Q <- random_spd(150, 0.03, seed = 17)
  x <- rnorm(150)
  ll <- -75 * log(2 * pi) + attr(sparse_inv_diag(Q), "log_abs_det") / 2 - sum(x * as.numeric(Q %*% x)) / 2
  R <- chol(dense_inverse(Q))
  expect_equal(ll, -75 * log(2 * pi) - sum(log(diag(R))) - sum(backsolve(R, x, transpose = TRUE)^2) / 2, tolerance = 1e-10)
})
