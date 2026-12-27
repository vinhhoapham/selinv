# Realistic large sparse problems (part "scenario"). Formulas: docs/SCENARIOS.md.
source("bench/scaling/problems.R", local = TRUE)
rw2 <- function(n) { D <- bandSparse(n - 2, n, k = 0:2, diagonals = list(rep(1, n - 2), rep(-2, n - 2), rep(1, n - 2))); crossprod(D) }
bspline_penalty <- function(n, p = 10) { # banded: B'B + penalty for splines of high order
  set.seed(1); B <- bandSparse(3 * n, n, k = 0, diagonals = list(rep(0, n)))
  row <- seq_len(3 * n); col <- pmin(pmax(1, ceiling(row / 3)), n - p); i <- rep(row, p + 1); j <- rep(col, p + 1) + rep(0:p, each = length(row))
  crossprod(sparseMatrix(i, j, x = runif(length(i)), dims = c(3 * n, n))) + rw2(n) + 0.01 * I(n)
}
pedigree <- function(n) { # animal model: inverse relationship matrix (Henderson) + data
  set.seed(1); f <- n %/% 20 # founders; parents come from the preceding 2 f animals
  k <- (f + 1):n; sire <- pmax(1, k - sample.int(2 * f, length(k), TRUE)); dam <- pmax(1, k - sample.int(2 * f, length(k), TRUE)); dam <- ifelse(dam == sire, pmax(1, dam - 1), dam)
  ok <- sire != dam; k <- k[ok]; sire <- sire[ok]; dam <- dam[ok]
  T <- I(n) - sparseMatrix(c(k, k), c(sire, dam), x = 0.5, dims = c(n, n)); d <- rep(1, n); d[k] <- 2
  crossprod(Diagonal(x = sqrt(d)) %*% T) + I(n)
}
space_time <- function(m, T) kronecker(0.05 * I(T) + lap1d(T), spde(m, 0.5)) + 0.01 * I(m^2 * T)
random_graph <- function(n, per_row) {
  set.seed(1); m <- n * (per_row - 1) / 2; i <- sample.int(n, m, TRUE); j <- sample.int(n, m, TRUE); k <- i != j
  W <- sparseMatrix(pmin(i, j)[k], pmax(i, j)[k], x = -1, dims = c(n, n), symmetric = TRUE); W + Diagonal(x = 0.1 - rowSums(W))
}
plus_I <- function(Q, s = 1) Q + s * I(nrow(Q))
# name = list(n (nominal), description, function)
scenarios <- list(
  "Time series, AR(1)"            = list(1e5, "one long autoregressive series", function() families[["AR(1) chain"]](1e5)),
  "Smooth trend (RW2)"            = list(1e5, "second-order random walk with noise", function() rw2(1e5) + 0.01 * I(1e5)),
  "Penalized splines"             = list(5e4, "banded, 21 per row", function() bspline_penalty(5e4)),
  "Nested random effects"         = list(1e5, "groups in regions, two fixed effects", function() families[["nested effects"]](1e5)),
  "Crossed random effects"        = list(2e4, "two crossed factors, 190,480 observations", function() plus_I(crossed(19048))),
  "Groups + 40 fixed effects"     = list(5e4, "40 dense columns", function() plus_I(mixed(5e4))),
  "Animal model (pedigree)"       = list(1e4, "inverse relationship matrix, quantitative genetics", function() pedigree(1e4)),
  "Spatial grid"                  = list(1e5, "2D lattice (CAR)", function() families[["2D grid"]](1e5)),
  "Spatial mesh (SPDE)"           = list(4e4, "Matern field on an irregular mesh, as INLA uses", function() mesh(20000)),
  "Space-time"                    = list(1.2e4, "SPDE field x AR(1) in time, 20 time points", function() space_time(25, 20)),
  "3D field"                      = list(2.7e4, "3D lattice", function() lap3d(30)),
  "Social network"                = list(1.5e4, "random graph, 4 per row", function() random_graph(1.5e4, 4)),
  "US counties (real)"            = list(3.1e3, "neighbourhood graph, spatial statistics", function() problems$counties()),
  "World 1-degree cells (real)"   = list(1.5e4, "neighbourhood graph of land cells", function() problems$world()))
cases <- data.frame(part = "scenario", family = names(scenarios), value = vapply(scenarios, function(s) s[[1]], 0), stringsAsFactors = FALSE)
get_case <- function(part, family, value) {
  Q <- drop0(forceSymmetric(as(as(scenarios[[family]][[3]](), "dMatrix"), "CsparseMatrix"), "U"))
  new("dsCMatrix", i = Q@i, p = Q@p, x = Q@x, Dim = Q@Dim, uplo = "U")
}
