\name{selinv_backend}
\alias{selinv_backend}
\title{Dense matrix backend in use}
\description{Tells which dense linear algebra kernels the package was built with.}
\usage{selinv_backend()}
\value{\code{"Accelerate"} (Apple's library, the default on macOS) or
  \code{"portable (pure Rust)"}, used on every other system. Results agree up to
  rounding; only the speed differs. Neither uses R's own BLAS. On macOS, set the
  environment variable \code{SELINV_PORTABLE=1} when installing to choose the latter.}
\examples{selinv_backend()}
