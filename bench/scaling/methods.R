# Every method: function(Q) returning entries of solve(Q) on (at least) Q's pattern.
# `memory(n)`: bytes it is certain to need, to skip hopeless cases without running them.
full <- function(n) 2 * 8 * n^2
methods <- list(
  "selinv"              = list(f = function(Q) sparse_inv(Q)),
  "selinv, 4 threads"   = list(f = function(Q) sparse_inv(Q, threads = 4)),
  "selinv, pure Rust"   = list(f = function(Q) sparse_inv(Q)), # the backend of non-Mac systems; see worker.R
  "TMB"                 = list(f = function(Q) TMB:::solveSubset(Q)),
  "INLA"                = list(f = function(Q) INLA::inla.qinv(Q, num.threads = "1:1")),
  "sparseinv"           = list(f = function(Q) sparseinv::Takahashi_Davis(Q)),
  "mgcv isa"            = list(f = function(Q) {
    ch <- Cholesky(Q, perm = TRUE, LDL = FALSE, super = NA)
    mgcv:::isa(triu(as(as(t(expand1(ch, "L")), "CsparseMatrix"), "generalMatrix"))) }),
  "LMMsolver"           = list(f = function(Q) { # derivative of log|Q| with respect to Q, through the Cholesky
    LMMsolver:::SparseCholesky(spam::as.spam.dgCMatrix(as(Q, "generalMatrix"))) }),
  "excursions"          = list(f = function(Q) excursions::excursions.variances(Q = Q, max.threads = 1)), # diagonal only
  # Approximate, diagonal only: sample x from N(0, solve(Q)) and average the conditional
  # variances ("simple Rao-Blackwellized Monte Carlo", Siden et al. 2018).
  "Monte Carlo, 100 samples" = list(f = function(Q) {
    ch <- Cholesky(Q, super = TRUE, perm = TRUE); n <- nrow(Q); q <- diag(Q); s <- numeric(n)
    for (k in 1:5) {
      x <- as.matrix(solve(ch, solve(ch, matrix(rnorm(20 * n), n), system = "Lt"), system = "Pt"))
      s <- s + rowSums((x - as.matrix(Q %*% x) / q)^2)
    }
    1 / q + s / 100 }),
  "Matrix solve (full inverse)" = list(f = function(Q) solve(Q), memory = full),
  "dense chol2inv (full inverse)" = list(f = function(Q) chol2inv(chol(as.matrix(Q))), memory = full))
diagonal <- function(m, Z, Q) { # in Q's order, to check the result
  n <- nrow(Q); d <- numeric(n)
  if (is.numeric(Z) && is.null(dim(Z))) as.numeric(Z)
  else if (m == "mgcv isa") { d[Cholesky(Q, perm = TRUE, LDL = FALSE, super = NA)@perm + 1L] <- diag(Z); d }
  else if (m == "LMMsolver") { d[Z@pivot + 1] <- Z@ADentries[Z@colpointers[seq_len(n)] + 1]; d }
  else diag(Z)
}
