# All benchmark problems. case_matrix(part, family, value) builds one; `all_cases` lists them.
local({ # each file defines `cases` and `get_case`
  read <- function(file) { e <- new.env(parent = globalenv()); sys.source(file, e); e }
  sets <- list(size = read("bench/scaling/problems.R"), scenario = read("bench/scaling/scenarios.R"), large = read("bench/scaling/large.R"))
  sets$density <- sets$size
  assign("case_matrix", function(part, family, value) sets[[part]]$get_case(part, family, value), globalenv())
  assign("all_cases", rbind(sets$size$cases, sets$scenario$cases, sets$large$cases), globalenv())
})
cache_file <- function(part, family, value)
  file.path(Sys.getenv("BENCH_CACHE", "bench/.cache"), paste0(gsub("[^A-Za-z0-9]+", "-", paste(part, family, format(value, scientific = FALSE))), ".rds"))
# The matrix, and a few diagonal entries of its inverse from refined solves, which are
# independent of every method compared.
prepare <- function(part, family, value) {
  f <- cache_file(part, family, value); if (file.exists(f)) return(readRDS(f)$n)
  dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
  Q <- case_matrix(part, family, value); n <- nrow(Q)
  set.seed(1); cols <- sort(sample(n, min(n, 5))); ch <- Cholesky(Q, super = TRUE)
  x <- vapply(cols, function(j) { b <- numeric(n); b[j] <- 1; x <- as.vector(solve(ch, b)); x <- x + as.vector(solve(ch, b - as.vector(Q %*% x))); x[j] }, 0)
  Q <- new("dsCMatrix", i = Q@i, p = Q@p, x = Q@x, Dim = Q@Dim, uplo = Q@uplo) # without the cached factor
  saveRDS(list(Q = Q, n = n, cols = cols, x = x), f, compress = FALSE); n
}
