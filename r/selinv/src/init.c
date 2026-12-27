#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

#include <R_ext/Utils.h>
#include <string.h>

typedef struct Handle Handle;
extern const char *selinvr_backend(void);
extern void selinvr_set_interrupt_hook(int (*hook)(void));
/* Mirrors `Problem` in rust/src/lib.rs. */
typedef struct {
    int n;
    const int *p, *i;
    const double *x;
    int upper;
    const int *perm;
    int method, relax, threads;
} Problem;
extern Handle *selinvr_compute(const Problem *q, char *err, size_t err_len);
extern int selinvr_entries(const Problem *q, size_t len, const int *at_i, const int *at_j,
                           double *out, double *stats, char *err, size_t err_len);
extern void selinvr_free(Handle *h);
extern int selinvr_diag(const Handle *h, double *diag, double *stats);
extern double selinvr_nnz(const Handle *h, int full);
extern int selinvr_fill(const Handle *h, int full, int *p, int *i, double *x);

/* Polled from Rust on R's main thread. R_CheckUserInterrupt may longjmp (an
   interrupt, or the error of setTimeLimit), which must not cross Rust frames.
   R_tryCatch catches the condition so that R can signal it again later; it runs R
   code itself, which may be hit before the handler is in place, so R_ToplevelExec
   around it is what guarantees that nothing gets past. */
static SEXP pending = NULL;
static SEXP check_body(void *unused) { R_CheckUserInterrupt(); return R_NilValue; }
static SEXP check_caught(SEXP cond, void *caught) {
    R_PreserveObject(cond);
    *(SEXP *) caught = cond;
    return R_NilValue;
}
static void check(void *caught) {
    SEXP classes = PROTECT(allocVector(STRSXP, 2));
    SET_STRING_ELT(classes, 0, mkChar("interrupt"));
    SET_STRING_ELT(classes, 1, mkChar("error"));
    R_tryCatch(check_body, NULL, classes, check_caught, caught, NULL, NULL);
    UNPROTECT(1);
}
static void drop_pending(void) {
    if (pending) R_ReleaseObject(pending);
    pending = NULL;
}
static int interrupted(void) {
    SEXP caught = NULL;
    Rboolean normal = R_ToplevelExec(check, &caught);
    if (normal && !caught) return 0;
    drop_pending();
    pending = caught;
    return 1;
}

/* After a failed call: an R error with Rust's message or, if it was interrupted,
   what to signal from R: the condition, or NULL if it could not be captured. */
static SEXP failure(const char *msg) {
    if (strcmp(msg, "interrupted") != 0) {
        drop_pending();
        error("%s", msg);
    }
    SEXP cond = pending ? PROTECT(pending) : PROTECT(R_NilValue);
    drop_pending();
    UNPROTECT(1);
    return cond;
}

static void finalize(SEXP ptr) {
    selinvr_free((Handle *) R_ExternalPtrAddr(ptr));
    R_ClearExternalPtr(ptr);
}

/* problem: list(n, p, i, x, upper, perm, method, relax, threads); see problem() in R. */
static Problem read_problem(SEXP list) {
    if (!isNewList(list) || XLENGTH(list) != 9) error("malformed problem");
    SEXP p = VECTOR_ELT(list, 1), i = VECTOR_ELT(list, 2), x = VECTOR_ELT(list, 3), perm = VECTOR_ELT(list, 5);
    int n = asInteger(VECTOR_ELT(list, 0));
    if (n < 0 || !isInteger(p) || !isInteger(i) || !isReal(x) || XLENGTH(p) != (R_xlen_t) n + 1 ||
        INTEGER(p)[n] < 0 || XLENGTH(i) != INTEGER(p)[n] || XLENGTH(x) != XLENGTH(i) ||
        (perm != R_NilValue && (!isInteger(perm) || XLENGTH(perm) != n)))
        error("malformed sparse matrix");
    Problem q = {n, INTEGER(p), INTEGER(i), REAL(x), asLogical(VECTOR_ELT(list, 4)),
                 perm == R_NilValue ? NULL : INTEGER(perm), asInteger(VECTOR_ELT(list, 6)),
                 asLogical(VECTOR_ELT(list, 7)), asInteger(VECTOR_ELT(list, 8))};
    return q;
}

/* Values at the 0-based positions (i, j). Returns list(values, stats). */
static SEXP C_entries(SEXP problem, SEXP i_, SEXP j_) {
    Problem q = read_problem(problem);
    if (!isInteger(i_) || !isInteger(j_) || XLENGTH(i_) != XLENGTH(j_)) error("malformed positions");
    /* Everything is allocated first, so no R error can occur while Rust holds memory. */
    const char *names[] = {"values", "stats", ""};
    SEXP out = PROTECT(mkNamed(VECSXP, names));
    SET_VECTOR_ELT(out, 0, allocVector(REALSXP, XLENGTH(i_)));
    SET_VECTOR_ELT(out, 1, allocVector(REALSXP, 3));
    char msg[512] = "";
    if (selinvr_entries(&q, (size_t) XLENGTH(i_), INTEGER(i_), INTEGER(j_), REAL(VECTOR_ELT(out, 0)),
                        REAL(VECTOR_ELT(out, 1)), msg, sizeof msg)) {
        UNPROTECT(1);
        return failure(msg);
    }
    UNPROTECT(1);
    return out;
}

/* what: 0 = diagonal only, 1 = pattern of A, 2 = pattern of L.
   Returns list(diag, stats, p, i, x); the last three are NULL when what == 0. */
static SEXP C_selinv(SEXP problem, SEXP what_) {
    Problem q = read_problem(problem);
    int n = q.n, what = asInteger(what_);

    /* The external pointer owns the Rust object, so an R allocation error below
       cannot leak it. */
    SEXP ptr = PROTECT(R_MakeExternalPtr(NULL, R_NilValue, R_NilValue));
    R_RegisterCFinalizerEx(ptr, finalize, TRUE);
    char msg[512] = "";
    Handle *h = selinvr_compute(&q, msg, sizeof msg);
    if (!h) {
        UNPROTECT(1);
        return failure(msg);
    }
    R_SetExternalPtrAddr(ptr, h);

    const char *names[] = {"diag", "stats", "p", "i", "x", ""};
    SEXP out = PROTECT(mkNamed(VECSXP, names));
    SET_VECTOR_ELT(out, 0, allocVector(REALSXP, n));
    SET_VECTOR_ELT(out, 1, allocVector(REALSXP, 3));
    if (selinvr_diag(h, REAL(VECTOR_ELT(out, 0)), REAL(VECTOR_ELT(out, 1))))
        error("internal error while extracting the diagonal");
    if (what > 0) {
        double nnz = selinvr_nnz(h, what == 2);
        if (nnz < 0) error("result has more than 2^31-1 entries; use pattern = \"A\" or sparse_inv_diag()");
        SET_VECTOR_ELT(out, 2, allocVector(INTSXP, (R_xlen_t) n + 1));
        SET_VECTOR_ELT(out, 3, allocVector(INTSXP, (R_xlen_t) nnz));
        SET_VECTOR_ELT(out, 4, allocVector(REALSXP, (R_xlen_t) nnz));
        if (selinvr_fill(h, what == 2, INTEGER(VECTOR_ELT(out, 2)), INTEGER(VECTOR_ELT(out, 3)),
                         REAL(VECTOR_ELT(out, 4))))
            error("internal error while extracting the inverse");
    }
    finalize(ptr); /* release the factor now rather than at the next gc */
    UNPROTECT(2);
    return out;
}

static SEXP C_backend(void) { return mkString(selinvr_backend()); }

static const R_CallMethodDef calls[] = {
    {"backend", (DL_FUNC) &C_backend, 0},
    {"selinv", (DL_FUNC) &C_selinv, 2}, {"entries", (DL_FUNC) &C_entries, 3}, {NULL, NULL, 0}};

void R_init_selinv(DllInfo *dll) {
    selinvr_set_interrupt_hook(interrupted);
    R_registerRoutines(dll, NULL, calls, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
