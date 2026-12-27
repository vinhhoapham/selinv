# Families of SPD matrices indexed by n (part "size") or by density (part "density").
source("bench/compare/problems.R", local = TRUE)
random_spd <- function(n, density) { # random pattern with the given share of nonzeros, diagonally dominant
  set.seed(1); m <- round((density * n^2 - n) / 2)
  if (density >= 1) { i <- rep(1:n, n); j <- rep(1:n, each = n); k <- i < j; i <- i[k]; j <- j[k] }
  else { k <- sort(sample.int(n * (n - 1) / 2, m)); j <- ceiling((1 + sqrt(1 + 8 * k)) / 2); i <- k - (j - 1) * (j - 2) / 2 }
  W <- sparseMatrix(i, j, x = -runif(length(i)), dims = c(n, n), symmetric = TRUE)
  W + Diagonal(x = 0.1 - rowSums(W))
}
side <- function(n, d) round(n^(1 / d))
families <- list(
  "AR(1) chain"    = function(n) 0.05 * I(n) + lap1d(n),
  "nested effects" = function(n) { g <- round(n / 1.1); Q <- nested(g); Q + I(nrow(Q)) },
  "2D grid"        = function(n) lap2d(side(n, 2)),
  "2D SPDE"        = function(n) spde(side(n, 2)),
  "3D grid"        = function(n) lap3d(side(n, 3)))
# n = 1e6 in 3D is expected to exceed 16 GB with factor, inverse and working memory.
sizes <- c(1e2, 1e3, 1e4, 1e5, 1e6)
cases <- rbind(
  expand.grid(part = "size", family = names(families), value = sizes, stringsAsFactors = FALSE),
  expand.grid(part = "density", family = c("random, n = 2000"), value = c(0.001, 0.002, 0.005, 0.02, 0.1, 0.5, 1), stringsAsFactors = FALSE))
cases <- cases[!(cases$family == "3D grid" & cases$value > 1e5), ]
get_case <- function(part, family, value) {
  Q <- if (part == "size") families[[family]](value) else random_spd(2000, value)
  Q <- drop0(forceSymmetric(as(as(Q, "dMatrix"), "CsparseMatrix"), "U"))
  new("dsCMatrix", i = Q@i, p = Q@p, x = Q@x, Dim = Q@Dim, uplo = "U")
}
