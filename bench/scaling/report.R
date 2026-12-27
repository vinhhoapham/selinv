# Tables and figures for docs/PERFORMANCE.md: Rscript bench/scaling/report.R <full.csv> <tables.md> <figure dir>
suppressMessages(library(ggplot2))
a <- commandArgs(TRUE); d <- read.csv(a[1], stringsAsFactors = FALSE); s <- read.csv(sub("csv$", "status.csv", a[1]), stringsAsFactors = FALSE)
main <- c("selinv", "selinv, pure Rust", "selinv2011", "leftlooking", "TMB", "INLA", "mgcv", "LMMsolver", "sparseinv", "Matrix solve", "dense inverse")
diag3 <- c("selinv, diagonal", "TMB, diagonal", "excursions, diagonal")
packages <- setdiff(main, c("selinv2011", "leftlooking")) # the published algorithms have a table of their own
label <- function(m) sub("selinv, pure Rust", "selinv portable", sub("Matrix solve", "Matrix `solve`", sub(", diagonal", "", m)))
short <- Vectorize(function(x) if (x < 9950) big(x) else if (x < 999500) paste0(round(x / 1e3), "K") else paste0(formatC(x / 1e6, digits = if (x < 9.95e6) 1 else 0, format = "f"), "M"))
fmt <- Vectorize(function(ms) if (ms >= 9950) paste(format(round(ms / 1e3), trim = TRUE), "s") else if (ms >= 99.5) format(round(ms), big.mark = ",") else formatC(signif(ms, 2), format = "fg"))
d$many <- d$cores > 1; s$many <- s$cores > 1
d$wrong <- !is.na(d$error) & d$error > 1e-6
m <- aggregate(cbind(seconds, cpu) ~ part + family + value + n + nnz + density + method + many, d, median)
pick <- function(x, part, family, value, method, many) x[x$part == part & x$family == family & x$value == value & x$method == method & x$many == many, ]
secs <- function(...) { x <- pick(m, ...)$seconds; if (length(x)) x else NA }
state <- function(...) { st <- pick(s, ...)$status; st <- st[st != "ok"]
  if (!length(st)) "" else if (st[1] == "timeout") "> 60 s" else if (st[1] == "memory") "too big" else if (st[1] == "skipped") "–" else "failed" }
pct <- function(x) paste0(formatC(100 * x, digits = 2, format = "fg", big.mark = ","), "%")
big <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
all_c <- unique(s[, c("part", "family", "value")]); size <- unique(m[, c("part", "family", "value", "n", "nnz", "density")]); all_c <- merge(all_c, size)
table_for <- function(c0, methods, many, name = NULL) { # one row per case
  if (many) methods <- methods[methods %in% s$method[s$many]]
  cat("\n|", if (!is.null(name)) paste0(" ", name, " |"), " n | Nonzeros | Share |", paste0(" ", label(methods), " |"), "\n|", if (!is.null(name)) ":---|", strrep("---:|", 3 + length(methods)), "\n", sep = "")
  for (i in seq_len(nrow(c0))) { k <- c0[i, ]
    x <- vapply(methods, function(q) secs(k$part, k$family, k$value, q, many), 0)
    bad <- vapply(methods, function(q) any(pick(d, k$part, k$family, k$value, q, many)$wrong), NA)
    if (many && all(is.na(x))) next
    v <- ifelse(is.na(x), vapply(methods, function(q) state(k$part, k$family, k$value, q, many), ""), fmt(1e3 * ifelse(is.na(x), 1, x)))
    x[bad] <- NA; best <- !is.na(x) & x <= 1.05 * min(x, na.rm = TRUE); v[best] <- paste0("**", v[best], "**"); v[bad] <- "wrong"
    cat("|", if (!is.null(name)) paste0(" ", k$family, " |"), " ", if (is.null(name)) big(k$n) else short(k$n), " | ", short(k$nnz), " | ", pct(k$density), " |", paste0(" ", v, " |"), "\n", sep = "")
  }
}
both <- function(title, c0, name = NULL) {
  cat("\n#### ", title, "\n\nOne core:\n", sep = ""); table_for(c0, packages, FALSE, name)
  cat("\nSeveral cores:\n"); table_for(c0, packages, TRUE, name)
  cat("\n#### ", title, " diagonal\n\nOne core:\n", sep = ""); table_for(c0, diag3, FALSE, name)
  cat("\nSeveral cores:\n"); table_for(c0, diag3, TRUE, name)
}
fams <- unique(s$family[s$part == "size"]); suppressMessages(library(Matrix)); source("bench/scaling/cases.R") # for the order of the rows
scen <- all_cases$family[all_cases$part == "scenario"]; scen <- scen[scen %in% s$family]; lar <- all_cases$family[all_cases$part == "large"]; lar <- lar[lar %in% s$family]
sink(a[2])
for (g in fams) { c0 <- all_c[all_c$part == "size" & all_c$family == g, ]; both(g, c0[order(c0$value), ]) }
c0 <- all_c[all_c$part == "density", ]; if (nrow(c0)) both("density", c0[order(c0$value), ])
c0 <- all_c[all_c$part == "scenario", ]; if (nrow(c0)) both("scenarios", c0[match(scen, c0$family), ], "Scenario")
c0 <- all_c[all_c$part == "large", ]; if (nrow(c0)) both("large", c0[match(lar, c0$family), ], "Matrix")
# One table for everything: each package at its faster setting (one core or several).
quick <- function(part, family, value, q) { # seconds; NA if there is no valid result
  if (any(d$wrong[d$part == part & d$family == family & d$value == value & d$method == q])) return("wrong")
  x <- c(secs(part, family, value, q, FALSE), secs(part, family, value, q, TRUE)); if (all(is.na(x))) state(part, family, value, q, FALSE) else min(x, na.rm = TRUE) }
show <- list(c("Chain", "size", "AR(1) chain", 1e6), c("Nested effects", "size", "nested effects", 1e6), c("2D grid", "size", "2D grid", 1e6), c("2D SPDE", "size", "2D SPDE", 1e6),
  c("3D grid", "size", "3D grid", 1e5), c("Crossed effects", "large", "Crossed effects", 1e5), c("Irregular mesh", "large", "Irregular mesh", 1.4e5))
twin <- d$part == "size" & d$value == 1e5 & d$family %in% c("AR(1) chain", "nested effects", "2D grid") # the same matrices are among the scenarios
judge <- unique(d[d$n >= 1e4 & !twin, c("part", "family", "value")])
comparison <- function(rows, base) {
  n <- vapply(show, function(k) max(d$n[d$part == k[2] & d$family == k[3] & d$value == as.numeric(k[4])]), 0)
  cat("| Package |", paste0(" ", vapply(show, `[`, "", 1), "<br>", ifelse(n >= 9.9e5, "1,000,000", big(signif(n, 2))), " |"), " Typical time<br>vs. selinv |\n|:---|", strrep("---:|", length(show) + 1), "\n", sep = "")
  cell <- vapply(show, function(k) vapply(names(rows), function(q) as.character(quick(k[2], k[3], as.numeric(k[4]), q)), ""), character(length(rows)))
  num <- suppressWarnings(matrix(as.numeric(cell), nrow(cell))); txt <- cell
  txt[!is.na(num)] <- vapply(num[!is.na(num)], function(x) if (x < 0.9995) paste(round(1e3 * x), "ms") else if (x < 9.95) sprintf("%.1f s", x) else paste(round(x), "s"), "")
  lead <- apply(num, 2, min, na.rm = TRUE); for (j in seq_along(show)) { b <- !is.na(num[, j]) & num[, j] <= 1.05 * lead[j]; txt[b, j] <- paste0("**", txt[b, j], "**") }
  txt[txt == "–"] <- "> 60 s"
  r <- vapply(names(rows), function(q) median(unlist(lapply(seq_len(nrow(judge)), function(i) { k <- judge[i, ]; x <- quick(k$part, k$family, k$value, q); y <- quick(k$part, k$family, k$value, base)
    if (identical(x, "wrong")) NULL else if (is.character(x)) Inf else x / y }))), 0)
  typical <- ifelse(names(rows) == base, "1x", ifelse(is.finite(r), paste0(ifelse(r >= 9.95, round(r), sprintf("%.1f", r)), "x"), "mostly fails"))
  for (i in seq_along(rows)) cat("| ", rows[i], " |", paste0(" ", txt[i, ], " |"), " ", typical[i], " |\n", sep = "")
}
cat("\n#### comparison\n\n")
comparison(c(selinv = "**selinv**", "selinv, pure Rust" = "selinv, portable build", TMB = "TMB", mgcv = "mgcv", sparseinv = "sparseinv", LMMsolver = "LMMsolver", INLA = "INLA",
             "Matrix solve" = "Matrix, `solve(Q)`", "dense inverse" = "Dense inverse"), "selinv")
cat("\n#### comparison diagonal\n\n")
comparison(c("selinv, diagonal" = "**selinv**", "TMB, diagonal" = "TMB", "excursions, diagonal" = "excursions"), "selinv, diagonal")
# Shorter tables for README.md: one line per case, each package at its faster setting.
human <- function(x) if (x < 0.00995) paste(signif(1e3 * x, 2), "ms") else if (x < 0.9995) paste(round(1e3 * x), "ms") else if (x < 9.95) sprintf("%.1f s", x) else paste(big(round(x)), "s")
best <- function(title, c0, methods, first, name) {
  cat("\n#### ", title, "\n\n| ", first, " | n | Nonzeros |", paste0(" ", label(methods), " |"), "\n|:---|", strrep("---:|", 2 + length(methods)), "\n", sep = "")
  for (i in seq_len(nrow(c0))) { k <- c0[i, ]; v <- vapply(methods, function(q) as.character(quick(k$part, k$family, k$value, q)), "")
    x <- suppressWarnings(as.numeric(v)); ok <- !is.na(x); v[ok] <- sub(" ", "\u00a0", vapply(x[ok], human, "")); # no line break before the unit
    b <- ok & x <= 1.05 * min(x[ok]); v[b] <- paste0("**", v[b], "**")
    cat("| ", name(k), " | ", big(k$n), " | ", short(k$nnz), " |", paste0(" ", v, " |"), "\n", sep = "") }
}
c0 <- all_c[all_c$part == "scenario", ]
best("scenarios best", c0[match(scen, c0$family), ], c("selinv", "selinv, pure Rust", "TMB", "mgcv", "sparseinv", "LMMsolver", "INLA"), "Scenario", function(k) k$family)
c0 <- all_c[all_c$part == "density", ]
best("density best", c0[order(c0$value), ], c("selinv", "TMB", "mgcv", "LMMsolver", "INLA", "dense inverse"), "Share of nonzeros", function(k) pct(k$density))
rival <- c("TMB", "mgcv", "sparseinv", "LMMsolver", "INLA", "Matrix solve", "dense inverse"); lead <- function(qs, base) {
  x <- vapply(seq_len(nrow(judge)), function(i) { k <- judge[i, ]; t <- suppressWarnings(as.numeric(vapply(c(base, qs), function(q) as.character(quick(k$part, k$family, k$value, q)), ""))); t[1] <= 1.05 * min(t, na.rm = TRUE) }, NA)
  sprintf("%d of %d (others ahead: %s)", sum(x), length(x), paste(judge$family[!x], collapse = "; ")) }
cat("\n#### lead\n\nselinv fastest or within 5%, n >= 10,000: ", lead(rival, "selinv"), "\n\nDiagonal: ", lead(c("TMB, diagonal", "excursions, diagonal"), "selinv, diagonal"), "\n", sep = "")
# Gain from several cores, over cases where one core needs at least 50 ms.
w <- merge(m[!m$many, ], m[m$many, ], by = c("part", "family", "value", "method")); w <- w[w$seconds.x > 0.05, ]; w$gain <- w$seconds.x / w$seconds.y
used <- tapply(d$cores[d$many], d$method[d$many], max)
cat("\n#### cores\n\n| Method | Cores allowed | Kept busy, median | Cases | Lowest gain | Median gain | Best gain | Best case |\n|:---|---:|---:|---:|---:|---:|---:|:---|\n")
for (q in c(main, diag3)) if (any(w$method == q)) { x <- w[w$method == q, ]; b <- x[which.max(x$gain), ]
  cat(sprintf("| %s | %d | %.1f | %d | %.2fx | %.2fx | %.2fx | %s, n = %s |\n", sub("selinv, pure Rust", "selinv portable", sub("Matrix solve", "Matrix `solve`", q)), used[[q]], median(x$cpu.y / x$seconds.y), nrow(x), min(x$gain), median(x$gain), b$gain, b$family, big(b$n.x))) }
cat("\n#### published\n\n| Matrix | n | Default<br>one core | Default<br>ten cores | `selinv2011`<br>one core | `selinv2011`<br>ten cores | `leftlooking`<br>one core | `leftlooking`<br>ten cores |\n|:---|---:|---:|---:|---:|---:|---:|---:|\n")
for (k in show) { x <- d[d$part == k[2] & d$family == k[3] & d$value == as.numeric(k[4]), ]
  v <- unlist(lapply(c("selinv", "selinv2011", "leftlooking"), function(q) vapply(c(FALSE, TRUE), function(w) fmt(1e3 * secs(k[2], k[3], as.numeric(k[4]), q, w)), "")))
  cat("| ", k[1], " | ", big(x$n[1]), " |", paste0(" ", v, " |"), "\n", sep = "") }
cat("\n#### memory\n\n| Matrix | n |", paste0(" ", label(packages), " |"), "\n|", ":---|", strrep("---:|", 1 + length(packages)), "\n", sep = "")
for (g in fams) { x <- all_c[all_c$part == "size" & all_c$family == g, ]; x <- x[which.max(x$value), ]
  v <- vapply(packages, function(q) { y <- pick(s, "size", g, x$value, q, FALSE); y <- y$peak_gb[y$status == "ok"]; if (length(y)) sprintf("%.1f", min(y)) else "–" }, "")
  cat("| ", g, " | ", big(x$n), " |", paste0(" ", v, " |"), "\n", sep = "") }
e <- d[!is.na(d$error) & !d$wrong, ]; cat("\n#### accuracy\n\n"); for (q in c(main, diag3)) if (any(e$method == q)) cat(sprintf("* %s: %.1e\n", q, max(e$error[e$method == q])))
spread <- aggregate(seconds ~ part + family + value + method + many, d, function(x) if (length(x) > 1) max(x) / min(x) - 1 else NA, na.action = na.pass)$seconds
cat(sprintf("\n#### spread\n\nmedian %.1f%%, 90%% below %.0f%%\n", 100 * median(spread, na.rm = TRUE), 100 * quantile(spread, 0.9, na.rm = TRUE)))
sink()

# Figures: every method at its faster setting (one core or several).
d0 <- m[paste(m$part, m$family, m$value, m$method, m$many) %in% with(d[!d$wrong, ], paste(part, family, value, method, many)) , ]
bad <- unique(with(d[d$wrong, ], paste(part, family, value, method))); d0 <- d0[!(paste(d0$part, d0$family, d0$value, d0$method) %in% bad), ]
b <- aggregate(seconds ~ part + family + value + n + density + method, d0, min); b$ms <- 1e3 * b$seconds
ink <- "#191919"; soft <- "#666666"; col <- c(selinv = "#257de0", TMB = "#f47230", INLA = "#00b894", other = "#b8b8b8")
b$who <- factor(ifelse(b$method %in% names(col), b$method, "other"), names(col))
look <- theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e6e6e6", linewidth = 0.3),
  text = element_text(colour = ink), axis.text = element_text(colour = soft), axis.title = element_text(colour = soft), strip.text = element_text(face = "bold", hjust = 0),
  legend.position = "top", legend.justification = "left", legend.title = element_blank(), plot.title.position = "plot", plot.subtitle = element_text(colour = soft),
  plot.background = element_rect(fill = "white", colour = NA), panel.spacing = unit(1.4, "lines"))
ms_lab <- Vectorize(function(x) if (is.na(x)) "" else if (x >= 1000) paste(x / 1000, "s") else paste(format(x, drop0trailing = TRUE, scientific = FALSE), "ms"))
draw <- function(x, xvar, xs, title, subtitle, file, w, h, facet) {
  x <- x[!(x$method %in% c("selinv, pure Rust", "selinv2011", "leftlooking", diag3)), ]; x$X <- x[[xvar]]
  hi <- x[x$who != "other", ]; ends <- do.call(rbind, lapply(split(hi, paste(hi$family, hi$method)), function(q) q[which.max(q$X), ]))
  p <- ggplot(x, aes(X, ms, group = method, colour = who)) + geom_line(data = x[x$who == "other", ], linewidth = 0.6) + geom_line(data = hi, linewidth = 1) +
    geom_point(data = ends, size = 4.2, colour = "white") + geom_point(data = ends, size = 2.9, show.legend = FALSE) +
    scale_colour_manual(values = col, breaks = names(col), labels = c("selinv", "TMB", "INLA", "other packages and full inverses")) + xs +
    scale_y_log10(labels = ms_lab, breaks = 10^(-2:5)) + labs(title = title, subtitle = subtitle, y = NULL) + look
  if (facet) p <- p + facet_wrap(~ factor(family, fams), nrow = 2)
  ggsave(file.path(a[3], file), p, width = w, height = h, dpi = 160)
}
if (any(b$part == "size")) draw(b[b$part == "size", ], "n", scale_x_log10(labels = function(x) ifelse(x >= 1e6, "1M", ifelse(x >= 1e3, paste0(x / 1e3, "K"), x)), breaks = 10^(2:6), name = "n (rows of the matrix)"),
  "Time to get the entries of the inverse as the matrix grows", "Few nonzeros per row at every size; both axes are logarithmic; each method with one or several cores, whichever was faster.\nLines stop where a method became too slow or needs too much memory. selinv is the default version.", "scaling-n.png", 10, 6.4, TRUE)
if (any(b$part == "density")) draw(b[b$part == "density", ], "density", scale_x_log10(labels = function(x) paste0(100 * x, "%"), breaks = c(.001, .01, .1, 1), name = "share of nonzero entries"),
  "Time as the matrix fills up (n = 2,000, random pattern)", "Both axes are logarithmic; each method with one or several cores, whichever was faster.", "scaling-density.png", 7, 4.4, FALSE)
x <- b[b$part == "scenario" & b$method %in% c("selinv", "TMB", "INLA", "mgcv", "LMMsolver"), ]
if (nrow(x)) { base <- x[x$method == "selinv", c("family", "ms")]; x$ratio <- x$ms / base$ms[match(x$family, base$family)]; o <- x[x$method == "TMB", ]
  x <- x[x$method != "selinv" & !is.na(x$ratio), ]; x$family <- factor(x$family, rev(scen))
  p <- ggplot(x, aes(ratio, family, colour = who)) + geom_vline(xintercept = 1, colour = ink, linewidth = 0.4) +
    geom_point(data = x[x$who == "other", ], size = 2.6) + geom_point(data = x[x$who != "other", ], size = 3.6, alpha = 0.85) +
    scale_colour_manual(values = col, breaks = names(col)[-1], labels = c("TMB", "INLA", "mgcv and LMMsolver")) + scale_x_log10(labels = function(v) paste0(v, "x"), breaks = c(0.5, 1, 2, 5, 10, 100, 1000)) +
    labs(title = "Time compared with selinv, fourteen scenarios", subtitle = "Right of the line: selinv is faster. Each method with one or several cores, whichever was faster.\nselinv is the default version; the slower sparseinv and full inverses are only in the table.", x = NULL, y = NULL) + look
  ggsave(file.path(a[3], "scenarios.png"), p, width = 9, height = 5.6, dpi = 160) }
