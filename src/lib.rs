//! Selected inversion of sparse symmetric matrices.
//!
//! Given a sparse symmetric `A`, computes the entries of `inv(A)` at every
//! position where the factor `L` of `P A P' = L D L'` is structurally nonzero,
//! without forming the (dense) inverse. Follows the supernodal algorithm of
//! Lin, Yang, Meza, Lu, Ying & E, "SelInv - An Algorithm for Selected Inversion
//! of a Sparse Symmetric Matrix", ACM TOMS 37(4):40, 2011.
//!
//! ```
//! use selinv::{gen, selected_inverse, Options};
//! let a = gen::laplace2d(20, 20, 0.1);
//! let z = selected_inverse(&a, &Options::default()).unwrap();
//! assert_eq!(z.diag().len(), 400);
//! ```

pub mod baseline;
#[cfg(not(target_pointer_width = "64"))]
compile_error!("selinv needs a 64-bit platform");

#[path = "dense/mod.rs"]
pub mod blas;
pub mod gen;
mod inverse;
mod leftlooking;
mod matrix;
mod mmd;
mod nd;
mod entries;
mod numeric;
mod sched;
mod symbolic;

pub use entries::{selected_entries, Strategy};
pub use inverse::{Kernel, SelectedInverse};
pub use matrix::{Csc, SymCsc, Triangle};
pub use numeric::{Factor, FactorKind};
pub use sched::set_interrupt_hook;
pub use symbolic::{Ordering, Relax, Symbolic};

#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    InvalidInput(String),
    /// Cholesky hit a non-positive pivot at this (original) column.
    NotPositiveDefinite(usize),
    /// A supernode's diagonal block is exactly singular. Pivoting is confined to
    /// supernodes, so this can happen for nonsingular indefinite matrices too.
    SingularPivot(usize),
    /// The factor needs this many bytes, more than the machine's physical memory.
    TooLarge(usize),
    /// The LDL' result would be inaccurate: a tiny pivot occurred that only pivoting
    /// across supernodes could have avoided. Holds an estimate of the relative error.
    Unstable(f64),
    /// The hook installed with [`set_interrupt_hook`] asked to stop.
    Interrupted,
    /// The matrix is singular to working precision. Holds a lower bound on the
    /// condition number of the symmetrically scaled matrix.
    NumericallySingular(f64),
}

/// Largest acceptable backward error of an LDL' factorization.
const MAX_BACKWARD_ERROR: f64 = 1e-10;
/// Largest acceptable relative error in the columns that are checked individually
/// because element growth makes them suspect (LDL' only).
const MAX_INVERSION_ERROR: f64 = 1e-8;
/// Largest acceptable product of backward error and condition number without pivoting.
const MAX_UNPIVOTED_ERROR: f64 = 1e-7;
/// Largest acceptable condition number (estimated from below).
const MAX_CONDITION: f64 = 1e14;

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::InvalidInput(s) => write!(f, "invalid input: {s}"),
            Error::NotPositiveDefinite(j) => {
                write!(f, "matrix is not positive definite (pivot failed at or near column {})", j + 1)
            }
            Error::SingularPivot(j) => write!(
                f,
                "singular pivot block at or near column {} (matrix is singular, or needs pivoting across supernodes)",
                j + 1
            ),
            Error::TooLarge(b) => {
                write!(f, "the factor needs {:.1} GB, more than the available memory (try a better ordering)", *b as f64 / 1e9)
            }
            Error::Unstable(e) => write!(
                f,
                "LDL' factorization is unstable (estimated error {e:.1e}): the matrix is ill-conditioned, or indefinite and needs pivoting across supernodes"
            ),
            Error::Interrupted => write!(f, "interrupted"),
            Error::NumericallySingular(c) => {
                write!(f, "matrix is singular to working precision (condition number at least {c:.1e})")
            }
        }
    }
}
impl std::error::Error for Error {}

/// Which factorization to use.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Method {
    /// Cholesky, falling back to LDL' if the matrix is not positive definite.
    Auto,
    Cholesky,
    /// Block LDL' with Bunch-Kaufman pivoting confined to each supernode.
    Ldlt,
    /// LDL' with a diagonal D and no pivoting at all: the supernodal left-looking
    /// method of Ng & Peyton (1993) that the original SelInv is built on.
    LdlNoPivot,
}

#[derive(Debug, Clone)]
pub struct Options {
    pub ordering: Ordering,
    pub relax: Relax,
    pub method: Method,
    pub kernel: Kernel,
    /// 1 = fully sequential.
    pub threads: usize,
}

impl Options {
    /// The configuration of the original SelInv (Lin et al. 2011): multiple minimum degree,
    /// exact supernodes, Ng & Peyton's LDL' and inversion with Algorithm 4 in place.
    pub fn selinv2011() -> Self {
        Options { ordering: Ordering::Mmd, relax: Relax::none(), method: Method::LdlNoPivot, kernel: Kernel::BlockInPlace, threads: 1 }
    }
}

impl Default for Options {
    fn default() -> Self {
        Options {
            ordering: Ordering::Auto,
            relax: Relax::default(),
            method: Method::Auto,
            kernel: Kernel::Auto,
            threads: 1,
        }
    }
}

/// Order, factor and selectively invert `a` in one call, and verify the result.
///
/// Pivoting is confined to supernodes, so on indefinite matrices a tiny pivot can
/// ruin the result without any routine failing; saddle-point (KKT) matrices with a
/// zero diagonal block are often rejected for that reason. When driving [`Factor`]
/// directly, [`Factor::backward_error`] and [`SelectedInverse::condition_bound`] are
/// available, but the check of the inversion itself is only made here.
pub fn selected_inverse(a: &SymCsc, opts: &Options) -> Result<SelectedInverse, Error> {
    let sym = Symbolic::analyze_threaded(a, &opts.ordering, opts.relax, opts.threads)?;
    checked_inverse(a, sym, opts, |_| Ok(()))
}

/// `with_factor` can use the verified factor before the inversion overwrites it.
fn checked_inverse(a: &SymCsc, sym: Symbolic, opts: &Options, with_factor: impl FnOnce(&Factor) -> Result<(), Error>) -> Result<SelectedInverse, Error> {
    let f = Factor::new(std::sync::Arc::new(sym), a, opts.method, opts.threads)?;
    let (mut size, mut reference) = (Vec::new(), Vec::new());
    let mut backward = 0.0;
    if f.kind() == FactorKind::Ldlt {
        backward = f.backward_error(a);
        if backward > MAX_BACKWARD_ERROR {
            return Err(Error::Unstable(backward));
        }
        size = a.equilibration();
        reference = f.suspect_columns(a, &size);
    }
    with_factor(&f)?;
    let z = f.selected_inverse(opts.kernel, opts.threads)?;
    let e = if reference.is_empty() { 0.0 } else { z.error_against(&size, &reference) };
    if e > MAX_INVERSION_ERROR {
        return Err(Error::Unstable(e));
    }
    // Large entries of an indefinite inverse can sit where A has a zero diagonal.
    let c = if size.is_empty() { z.condition_bound(a) } else { z.scaled_max(&size) };
    if c > MAX_CONDITION {
        return Err(Error::NumericallySingular(c));
    }
    // Without pivoting, elements can also grow inside a supernode, where the test for suspect
    // columns does not see it. Then only this product bounds the error. (Rounding alone gives
    // a backward error below 1e-14, for which the condition test is enough.)
    if opts.method == Method::LdlNoPivot && backward > 1e-14 && backward * c > MAX_UNPIVOTED_ERROR {
        return Err(Error::Unstable(backward * c));
    }
    Ok(z)
}
