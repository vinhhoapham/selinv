# Every method: function(Q, cores) returning entries of solve(Q).
#   multi  : cores used in the multi-core runs, or NULL if the method has no parallel code.
#            All 10 cores, except where fewer were clearly faster for that method.
#   env    : environment for the multi-core runs. "blas" = threads of Apple's BLAS.
#   memory : bytes certainly needed for order n, to skip hopeless cases.
#   lib    : library with a special build (relative to the project); lib_multi: only for the
#            multi-core runs. mgcv 1.9-5 is also the faster version on one core.
#   small  : left out of the really large problems (n of about 100,000 or more). Chosen by speed in
#            earlier runs, whoever is ahead: these are far behind everything else there.
large_n <- 9e4 # about 100,000: grids are rounded to whole sides
full <- function(n) 2 * 8 * n^2
blas <- c(VECLIB_MAXIMUM_THREADS = "10")
methods <- list(
  # --- selinv: default (Accelerate on the Mac), pure Rust, and the two published algorithms
  "selinv"               = list(f = function(Q, k) sparse_inv(Q, threads = k), multi = 10),
  "selinv, pure Rust"    = list(f = function(Q, k) sparse_inv(Q, threads = k), multi = 10, lib = ".Rlib-portable"),
  "selinv2011"           = list(f = function(Q, k) sparse_inv(Q, method = "selinv2011", threads = k), multi = 10),
  "leftlooking"          = list(f = function(Q, k) sparse_inv(Q, method = "leftlooking", threads = k), multi = 10),
  # --- other packages
  "TMB"                  = list(f = function(Q, k) TMB:::solveSubset(Q), multi = 10, env = blas),
  "INLA"                 = list(f = function(Q, k) INLA::inla.qinv(Q, num.threads = paste0(k, ":1")), multi = 10),
  "mgcv"                 = list(f = function(Q, k) { # result in the factor's order
    ch <- Cholesky(Q, perm = TRUE, LDL = FALSE, super = NA)
    mgcv:::isa(triu(as(as(t(expand1(ch, "L")), "CsparseMatrix"), "generalMatrix")), nt = k) }, multi = 4, lib = ".Rlib-openmp"),
  "LMMsolver"            = list(f = function(Q, k) # derivative of log|Q| with respect to Q
    LMMsolver:::SparseCholesky(spam::as.spam.dgCMatrix(as(Q, "generalMatrix"))), multi = NULL),
  "sparseinv"            = list(f = function(Q, k) sparseinv::Takahashi_Davis(Q), multi = NULL, small = TRUE),
  "Matrix solve"         = list(f = function(Q, k) solve(Q), multi = 10, env = blas, memory = full, small = TRUE),
  "dense inverse"        = list(f = function(Q, k) chol2inv(chol(as.matrix(Q))), multi = 10, env = blas, memory = full, small = TRUE),
  # --- the diagonal only
  "selinv, diagonal"     = list(f = function(Q, k) sparse_inv_diag(Q, threads = k), multi = 10),
  "TMB, diagonal"        = list(f = function(Q, k) TMB:::solveSubset(Q, diag = TRUE), multi = 10, env = blas),
  "excursions, diagonal" = list(f = function(Q, k) excursions::excursions.variances(Q = Q, max.threads = k), multi = 4,
                                env = c(OMP_WAIT_POLICY = "active"), lib_multi = ".Rlib-openmp"))
diagonal <- function(m, Z, Q) { # in Q's order, to check the result
  n <- nrow(Q); d <- numeric(n)
  if (is.numeric(Z) && is.null(dim(Z))) as.numeric(Z)
  else if (m == "mgcv") { d[Cholesky(Q, perm = TRUE, LDL = FALSE, super = NA)@perm + 1L] <- diag(Z); d }
  else if (m == "LMMsolver") { d[Z@pivot + 1] <- Z@ADentries[Z@colpointers[seq_len(n)] + 1]; d }
  else diag(Z)
}
