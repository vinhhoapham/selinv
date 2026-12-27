\name{sparse_inv}
\alias{sparse_inv}
\alias{sparse_inv_at}
\alias{sparse_inv_diag}
\title{Selected inverse of a sparse symmetric matrix}
\description{
  Computes the entries of \code{solve(A)} on the sparsity pattern of the
  Cholesky (or LDL') factor of \code{A}, which includes the diagonal and the
  pattern of \code{A}, without forming the dense inverse.
}
\usage{
sparse_inv(A, pattern = c("L", "A"), method = c("auto", "cholesky", "ldlt", "selinv2011", "leftlooking"),
           perm = NULL, threads = 1L, relax = TRUE)
sparse_inv_diag(A, method = c("auto", "cholesky", "ldlt", "selinv2011", "leftlooking"), perm = NULL,
                threads = 1L, relax = TRUE)
sparse_inv_at(A, i, j = NULL, method = c("auto", "cholesky", "ldlt", "selinv2011", "leftlooking"),
              perm = NULL, threads = 1L, relax = TRUE)
}
\arguments{
  \item{A}{symmetric matrix: any \pkg{Matrix} class or a base matrix.}
  \item{pattern}{\code{"L"} returns everything the algorithm computes;
    \code{"A"} only the nonzero positions of \code{A} and the diagonal.}
  \item{i, j}{the wanted positions: row and column numbers of equal length (or one
    of length 1), or a two-column matrix \code{i}. Any order, both triangles and
    repeated positions are allowed. All are checked before anything is computed. Names, logicals, factors and data
    frames are not accepted.}
  \item{method}{\code{"auto"} tries Cholesky and falls back to LDL' if \code{A}
    is not positive definite. \code{"selinv2011"} uses the algorithm of the SelInv
    paper and the settings of the original program: multiple minimum degree ordering, exact supernodes, the
    LDL' factorization of Ng and Peyton without pivoting, and Algorithm 4 of the
    paper. Rows with very many nonzeros are ordered last, which the original does not do.
    It gives the same results, usually more slowly, ignores \code{relax}, and refuses
    more indefinite matrices as unstable.
    \code{"leftlooking"} is the task-parallel algorithm of Jacquelin et al. (2016)
    after the default factorization; it needs twice the memory, and with several
    threads the last digits can vary from run to run.}
  \item{perm}{optional fill-reducing permutation of \code{1:nrow(A)}; the
    default is approximate minimum degree, or nested dissection where that
    promises much less work (large 3D problems, for example).}
  \item{threads}{maximal number of threads. Small problems always use one. For a
    given number of threads results are reproducible; between different numbers
    they can differ in the last digits, and a badly conditioned matrix close to the
    limits of the accuracy checks may be accepted with one number and refused with another.}
  \item{relax}{merge similar supernodes. Usually faster; adds some entries to
    \code{pattern = "L"}.}
}
\value{
  \code{sparse_inv} returns a \code{dsCMatrix}. Positions that are not stored
  were \emph{not computed}; they are not zeros of the inverse.
  \code{sparse_inv_diag} returns the numeric vector \code{diag(solve(A))}.
  \code{sparse_inv_at} returns a plain numeric vector: the entries of
  \code{solve(A)} at the requested positions, in the order given. All of them are
  computed, wherever they are; the time and memory needed grow with the number
  of positions far from the pattern of \code{A}.

  The first two carry the attributes \code{log_abs_det}, the logarithm of |det(A)|, and
  \code{residual}, the largest deviation of the diagonal of A times the inverse
  from 1. A large residual proves the result inaccurate; a small one does not
  prove it accurate. The attributes describe \code{A} and survive some
  arithmetic on the result; use \code{as.numeric()} to drop them from the vector.
}
\section{Indefinite matrices}{
  LDL' pivots only within supernodes (dense diagonal blocks). When that is not
  enough the function stops with a \dQuote{singular pivot} or \dQuote{unstable}
  error, even though \code{A} itself may be well conditioned. This is common if
  many diagonal entries are zero or tiny, for example in saddle-point (KKT)
  systems, and happens for some strongly indefinite discretized operators. Positive definite matrices are
  not affected. A different \code{perm} can help.
}
\references{
  Lin, L., Yang, C., Meza, J. C., Lu, J., Ying, L. and E, W. (2011) SelInv -- An
  algorithm for selected inversion of a sparse symmetric matrix. \emph{ACM
  Transactions on Mathematical Software} \bold{37}(4), 40.
  \doi{10.1145/1916461.1916464}

  Jacquelin, M., Lin, L., Jia, W., Zhao, Y. and Yang, C. (2016) A left-looking
  selected inversion algorithm and task parallelism on shared memory systems.
  \emph{arXiv:1604.02528}.

  Ng, E. and Peyton, B. (1993) Block sparse Cholesky algorithms on advanced
  uniprocessor computers. \emph{SIAM Journal on Scientific Computing} \bold{14}(5),
  1034--1056. \doi{10.1137/0914063}

  Liu, J. W. H. (1985) Modification of the minimum-degree algorithm by multiple
  elimination. \emph{ACM Transactions on Mathematical Software} \bold{11}(2), 141--153.
}
\examples{
library(Matrix)
n <- 50
Q <- bandSparse(n, k = 0:1, symmetric = TRUE,
                diagonals = list(rep(2.1, n), rep(-1, n - 1)))
v <- sparse_inv_diag(Q)               # marginal variances for precision Q
all.equal(as.numeric(v), diag(solve(as.matrix(Q))))
Z <- sparse_inv(Q, pattern = "A")
attr(Z, "log_abs_det")
sparse_inv_at(Q, c(1, 1, 10), c(2, 50, 10))  # any entries, in this order
}
