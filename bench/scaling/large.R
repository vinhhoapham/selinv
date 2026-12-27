# Very large sparse problems (part "large").
source("bench/scaling/scenarios.R", local = TRUE) # for random_graph and crossed
bordered <- function(Q, k) { # k dense rows and columns
  set.seed(1); n <- nrow(Q); B <- Matrix(rnorm(n * k, sd = 0.01), n, k, sparse = TRUE)
  rbind(cbind(Q, B), cbind(t(B), Diagonal(k, 1 + n * 1e-3)))
}
large <- list(
  "Irregular mesh"          = list(1.4e5, function() mesh(70000)),
  "Crossed effects"         = list(1e5, function() plus_I(crossed(95000))),
  "Chain + 1 dense row"     = list(1e6, function() bordered(families[["AR(1) chain"]](1e6), 1)),
  "2D grid + 10 dense rows" = list(1e6, function() bordered(lap2d(1000), 10)),
  "Random graph, 3 per row" = list(1e5, function() random_graph(1e5, 3)),
  "Random graph, 4 per row" = list(1e5, function() random_graph(1e5, 4)))
cases <- data.frame(part = "large", family = names(large), value = vapply(large, function(s) s[[1]], 0), stringsAsFactors = FALSE)
get_case <- function(part, family, value) {
  Q <- drop0(forceSymmetric(as(as(large[[family]][[2]](), "dMatrix"), "CsparseMatrix"), "U"))
  new("dsCMatrix", i = Q@i, p = Q@p, x = Q@x, Dim = Q@Dim, uplo = "U")
}
