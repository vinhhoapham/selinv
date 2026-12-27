# Summarise compare.csv as markdown: Rscript bench/compare/report.R <compare.csv>
# Rules 5, 6, 18 and 19 of bench/METHODOLOGY.md.
d <- read.csv(commandArgs(TRUE)[1], stringsAsFactors = FALSE)
failed <- unique(d[is.na(d$seconds), c("problem", "set", "method", "message")])
d <- d[!is.na(d$seconds), ]
info <- unique(d[c("problem", "n", "nnz", "nnz_l")]); info <- info[order(info$nnz_l), ]; rownames(info) <- info$problem
# One number per process: the median of its calls.
p <- aggregate(cbind(seconds, cpu) ~ problem + set + method + process, d, median)
wide <- function(set, method) { q <- p[p$set == set & p$method == method, ]; split(setNames(q$seconds, q$process), q$problem) }
interval <- function(x) { # order statistics around the median; at least 95% if there are 6 or more
  x <- sort(x); n <- length(x); if (n < 6) return(c(NA, NA)); k <- qbinom(0.025, n, 0.5); x[c(max(k, 1), n + 1 - max(k, 1))] }
fmt <- function(ms) formatC(ms, digits = 3, format = "fg", flag = "#", big.mark = ",")
fmt <- function(ms) ifelse(ms >= 100, format(round(ms), big.mark = ",", trim = TRUE), sub("\\.$", "", formatC(ms, digits = 2, format = "fg", flag = "#")))
sgm <- function(x, shift = 1) exp(mean(log(x + shift))) - shift

pair <- function(set, task, other = "TMB") {
  a <- wide(set, paste0(task, ".selinv")); b <- wide(set, paste0(task, ".", other))
  do.call(rbind, lapply(intersect(info$problem, intersect(names(a), names(b))), function(q) {
    k <- intersect(names(a[[q]]), names(b[[q]])); r <- b[[q]][k] / a[[q]][k]; ci <- interval(r); m <- median(r)
    data.frame(problem = q, n = info[q, "n"], nnz_l = info[q, "nnz_l"], selinv = 1e3 * median(a[[q]]), other = 1e3 * median(b[[q]]),
               ratio = m, lo = ci[1], hi = ci[2],
               verdict = if (is.na(ci[1])) "" else if (ci[1] > 1 && m > 1.05) "selinv" else if (ci[2] < 1 && m < 1 / 1.05) other else "tie")
  }))
}
show <- function(title, x, other = "TMB") {
  cat("\n### ", title, "\n\n| Problem | n | nnz(L) | selinv, ms | ", other, ", ms | ", other, " / selinv | Faster |\n|---|---|---|---|---|---|---|\n", sep = "")
  for (i in seq_len(nrow(x))) with(x[i, ], cat(sprintf("| %s | %s | %s | %s | %s | %.2f [%.2f, %.2f] | %s |\n", problem, format(n, big.mark = ","),
    format(nnz_l, big.mark = ","), fmt(selinv), fmt(other), ratio, lo, hi, verdict)))
  best <- pmin(x$selinv, x$other); w <- function(t, f) sprintf("%.0f%%", 100 * mean(t <= f * best))
  cat(sprintf("\nWins: selinv %d, %s %d, ties %d. Shifted geometric mean (shift 1 ms): selinv %.1f ms, %s %.1f ms. Share of problems within a factor 1.5 (2) of the faster one: selinv %s (%s), %s %s (%s).\n",
    sum(x$verdict == "selinv"), other, sum(x$verdict == other), sum(x$verdict == "tie"), sgm(x$selinv), other, sgm(x$other),
    w(x$selinv, 1.5), w(x$selinv, 2), other, w(x$other, 1.5), w(x$other, 2)))
}
cat("# Results of the R comparison\n\nTime in ms: median over processes of each process's median. Ratios are computed within\nprocesses; brackets are 95% (or slightly wider) intervals. One thread, Accelerate BLAS unless stated.\n")
show("All computed entries, original order", pair("main", "all"))
show("Diagonal only", pair("main", "diag"))
show("New values on a known pattern, all entries", pair("main", "reuse"))
show("Kernels only: input already ordered, output left in that order", pair("main", "kernel"))
show("All computed entries, on the BLAS that CRAN R ships with", pair("blas", "all"))

cat("\n### Other packages, all entries (3 processes, one call each)\n\n| Problem | n | selinv | INLA | sparseinv | mgcv `isa` |\n|---|---|---|---|---|---|\n")
a <- wide("main", "all.selinv"); o <- lapply(c("INLA", "sparseinv", "mgcv"), function(m) wide("slow", paste0("all.", m)))
for (q in info$problem) cat(sprintf("| %s | %s | %s | %s |\n", q, format(info[q, "n"], big.mark = ","), fmt(1e3 * median(a[[q]])),
  paste(vapply(o, function(x) if (is.null(x[[q]])) "failed" else fmt(1e3 * median(x[[q]])), ""), collapse = " | ")))

cat("\n### Checks\n\n")
e <- aggregate(error ~ method, d[!is.na(d$error), ], max)
cat("Largest error against refined column solves, relative to the largest entry of the sampled columns:\n\n", paste0("* ", e$method, ": ", formatC(e$error, format = "e", digits = 1), collapse = "\n"), "\n", sep = "")
m <- p[p$set == "main" & p$seconds > 0.005, ]
cat(sprintf("\nCPU time over elapsed time, one-thread runs above 5 ms: median %.2f, largest process median %.2f.\n", median(m$cpu / m$seconds), max(m$cpu / m$seconds)))
cat("\nFailures: ", if (nrow(failed)) paste(apply(failed, 1, paste, collapse = " / "), collapse = "; ") else "none", ".\n", sep = "")
