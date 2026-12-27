# Test problems for the R comparison: name -> function returning an SPD dsCMatrix.
# Selection rule (fixed before any timing): the model classes for which R users need
# entries of an inverse precision matrix, at a small and a large size; every usable
# matrix that ships with an installed package; and classes known to suit other methods.
lap1d <- function(m) bandSparse(m, k = 0:1, diagonals = list(rep(2, m), rep(-1, m - 1)), symmetric = TRUE)
I <- function(n) Diagonal(n)
lap2d <- function(m, s = 0.01) kronecker(lap1d(m), I(m)) + kronecker(I(m), lap1d(m)) + s * I(m^2)
lap3d <- function(m, s = 0.01) kronecker(lap2d(m, 0), I(m)) + kronecker(I(m^2), lap1d(m)) + s * I(m^3)
graph_laplacian <- function(W) { W <- abs(W); diag(W) <- 0; Diagonal(x = rowSums(W)) - W }
spde <- function(m, k = 0.1) { G <- graph_laplacian(lap2d(m, 0)); crossprod(G + k * I(m^2)) }
mesh <- function(n) { # Matern SPDE precision on an irregular triangulation, as used by INLA
  set.seed(1)
  m <- fmesher::fm_mesh_2d(cbind(runif(n), runif(n))^1.5, max.edge = c(1.5 / sqrt(n), .3), cutoff = .2 / sqrt(n))
  f <- fmesher::fm_fem(m, order = 2); k <- 25
  k^4 * f$c0 + 2 * k^2 * f$g1 + f$g2
}
levels_matrix <- function(f, n) sparseMatrix(seq_along(f), f, x = 1, dims = c(length(f), n))
nested <- function(g) { # observations in groups in regions, two fixed effects
  set.seed(1); f <- rep(seq_len(g), each = 4); r <- (f - 1) %/% 10 + 1
  crossprod(cbind(levels_matrix(f, g), levels_matrix(r, max(r)), Matrix(cbind(1, rnorm(4 * g)), sparse = TRUE)))
}
mixed <- function(g, p = 40) { # many groups and a dense block of p fixed effects
  set.seed(1); f <- rep(seq_len(g), each = 5)
  crossprod(cbind(levels_matrix(f, g), as(matrix(rnorm(length(f) * p), ncol = p), "CsparseMatrix")))
}
crossed <- function(g) {
  set.seed(1); N <- 10 * g; h <- g %/% 20
  crossprod(cbind(levels_matrix(sample(g, N, TRUE), g), levels_matrix(sample(h, N, TRUE), h)))
}
shipped <- function(name) { e <- new.env(); data(list = name, package = "Matrix", envir = e); e[[name]] }

problems <- list(
  grid2d_7 = function() lap2d(7), grid2d_60 = function() lap2d(60), grid2d_300 = function() lap2d(300),
  grid3d_10 = function() lap3d(10), grid3d_25 = function() lap3d(25),
  spde_30 = function() spde(30), spde_100 = function() spde(100),
  mesh_2k = function() mesh(2000), mesh_20k = function() mesh(20000),
  ar1_100 = function() 0.05 * I(100) + lap1d(100), ar1_100k = function() 0.05 * I(1e5) + lap1d(1e5),
  nested_1k = function() nested(1000) + I(1102), nested_20k = function() nested(20000) + I(22002),
  mixed_5k = function() mixed(5000) + I(5040),
  crossed_500 = function() crossed(500) + I(525), crossed_5k = function() crossed(5000) + I(5250),
  densish_1k = function() { set.seed(1); crossprod(rsparsematrix(1000, 1000, 0.05)) + I(1000) },
  # Real data. Spatial weights become graph precisions, design matrices X'X + I.
  counties = function() graph_laplacian(shipped("USCounties")) + 0.1 * I(3111),
  world = function() { W <- shipped("wrld_1deg"); graph_laplacian(W) + 0.1 * I(nrow(W)) },
  koenker_ng = function() { X <- shipped("KNex")$mm; crossprod(X) + I(ncol(X)) },
  lund_a = function() readMM(system.file("external", "lund_a.mtx", package = "Matrix"))
)
get_problem <- function(name) {
  Q <- drop0(forceSymmetric(as(as(problems[[name]](), "dMatrix"), "CsparseMatrix"), "U"))
  new("dsCMatrix", i = Q@i, p = Q@p, x = Q@x, Dim = Q@Dim, uplo = "U")
}
