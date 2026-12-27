# Tables and figures for PERFORMANCE.md: Rscript bench/scaling/report.R <scaling-r.csv> <out dir>
suppressMessages(library(ggplot2))
a <- commandArgs(TRUE); f <- a[1]; dir <- a[2]
d <- read.csv(f, stringsAsFactors = FALSE); s <- read.csv(sub("csv$", "status.csv", f), stringsAsFactors = FALSE)
mem <- read.csv(sub("csv$", "memory.csv", f), stringsAsFactors = FALSE)
key <- function(x) paste(x$part, x$family, x$value)
order_m <- c("selinv", "selinv, 4 threads", "selinv, pure Rust", "TMB", "INLA", "LMMsolver", "excursions", "sparseinv", "mgcv isa",
             "Matrix solve (full inverse)", "dense chol2inv (full inverse)", "Monte Carlo, 100 samples")
short <- c("selinv", "selinv, 4 threads", "selinv, pure Rust", "TMB", "INLA", "LMMsolver", "excursions", "sparseinv", "mgcv", "Matrix `solve`", "dense inverse", "Monte Carlo\\*")
fmt <- function(x) ifelse(x >= 9950, paste(format(round(x / 1e3), trim = TRUE), "s"), ifelse(x >= 99.5, format(round(x), big.mark = ",", trim = TRUE),
         formatC(signif(x, 2), format = "fg")))
fmt <- Vectorize(fmt)
m <- aggregate(seconds ~ part + family + value + n + nnz + density + method, d, median)
cell <- function(part, family, value, method) {
  x <- m$seconds[m$part == part & m$family == family & m$value == value & m$method == method]
  if (length(x)) return(fmt(1e3 * x))
  st <- s$status[s$part == part & s$family == family & s$value == value & s$method == method]
  if (!length(st)) "" else if (st == "memory") "memory" else if (startsWith(st, "over")) "> 60 s" else if (startsWith(st, "not tried")) "–" else "failed"
}
pct <- function(x) paste0(formatC(100 * x, digits = 2, format = "fg", big.mark = ","), "%")
table_for <- function(part, family) {
  c0 <- unique(m[m$part == part & m$family == family, c("value", "n", "nnz", "density")]); c0 <- c0[order(c0$value), ]
  cat("\n| n | Nonzeros | Share of all entries |", paste(short, collapse = " | "), "|\n|", strrep("---|", 3 + length(short)), "\n", sep = "")
  for (i in seq_len(nrow(c0))) {
    v <- vapply(order_m, function(q) cell(part, family, c0$value[i], q), "")
    x <- vapply(order_m[-12], function(q) { y <- m$seconds[m$part == part & m$family == family & m$value == c0$value[i] & m$method == q]; if (length(y)) y else Inf }, 0)
    best <- x <= 1.05 * min(x); v[-12][best] <- paste0("**", v[-12][best], "**") # differences below 5% are ties
    wrong <- vapply(order_m[-12], function(q) any(d$error[d$part == part & d$family == family & d$value == c0$value[i] & d$method == q] > 1e-6, na.rm = TRUE), NA)
    v[-12][wrong] <- "wrong†"
    cat("|", format(c0$n[i], big.mark = ","), "|", format(c0$nnz[i], big.mark = ",", scientific = FALSE), "|", pct(c0$density[i]), "|", paste(v, collapse = " | "), "|\n")
  }
}
sink(file.path("bench/results", "scaling-r-tables.md"))
fams <- unique(d$family[d$part == "size"])
for (g in fams) { cat("\n#### ", g, "\n", sep = ""); table_for("size", g) }
cat("\n#### Rising density, random pattern\n"); table_for("density", unique(d$family[d$part == "density"]))
cat("\n#### Peak memory of the R process at the largest size, GB\n\n| Matrix | n |", paste(short, collapse = " | "), "|\n|", strrep("---|", 2 + length(short)), "\n", sep = "")
pk <- aggregate(peak_gb ~ part + family + value + method, mem, min)
for (g in fams) { v <- max(m$value[m$family == g & m$method == "selinv"])
  x <- vapply(order_m, function(q) { y <- pk$peak_gb[pk$family == g & pk$value == v & pk$method == q]; if (length(y)) sprintf("%.1f%s", y, if (sum(mem$family == g & mem$value == v & mem$method == q) == 1) "‡" else "") else "–" }, "")
  cat("|", g, "|", format(m$n[m$family == g & m$value == v][1], big.mark = ","), "|", paste(x, collapse = " | "), "|\n") }
cat("\n#### Growth: time multiplies by this factor when n grows tenfold (last step measured)\n\n| Matrix |", paste(short, collapse = " | "), "|\n|", strrep("---|", 1 + length(short)), "\n", sep = "")
for (g in fams) { x <- vapply(order_m, function(q) { y <- m[m$part == "size" & m$family == g & m$method == q, ]; y <- y[order(y$n), ]; k <- nrow(y)
    if (k < 2 || y$n[k] < 5e3) "–" else sprintf("%.0f", (y$seconds[k] / y$seconds[k - 1])^(1 / log10(y$n[k] / y$n[k - 1]))) }, ""); cat("|", g, "|", paste(x, collapse = " | "), "|\n") }
cat("\n#### Largest relative error of the diagonal\n\n")
e <- aggregate(error ~ method, d[!is.na(d$error) & !(d$method == "excursions" & d$error > 1e-6), ], max); e <- e[match(order_m, e$method), ]
cat(paste0("* ", short, ": ", formatC(e$error, format = "e", digits = 1), collapse = "\n"), "\n")
sink()

# Figures. Colour marks the three methods the text is about; the rest is context.
ink <- "#191919"; soft <- "#666666"; col <- c(selinv = "#257de0", TMB = "#f47230", INLA = "#00b894", other = "#b8b8b8")
m <- m[m$method != "Monte Carlo, 100 samples" & !(m$method %in% c("selinv, 4 threads", "selinv, pure Rust")), ]
m$who <- ifelse(m$method %in% names(col), m$method, "other"); m$ms <- 1e3 * m$seconds
look <- theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e6e6e6", linewidth = 0.3),
  text = element_text(colour = ink), axis.text = element_text(colour = soft), axis.title = element_text(colour = soft), strip.text = element_text(face = "bold", hjust = 0),
  legend.position = "top", legend.justification = "left", legend.title = element_blank(), plot.title.position = "plot", plot.subtitle = element_text(colour = soft),
  plot.background = element_rect(fill = "white", colour = NA), panel.spacing = unit(1.4, "lines"))
ms_lab <- function(x) ifelse(x >= 1000, paste0(format(x / 1000, trim = TRUE, drop0trailing = TRUE), " s"), paste0(format(x, trim = TRUE, drop0trailing = TRUE, scientific = FALSE), " ms"))
ms_lab <- Vectorize(ms_lab); wrong <- unique(key(d[d$method == "excursions" & !is.na(d$error) & d$error > 1e-6, ]))
m <- m[!(m$method == "excursions" & key(m) %in% wrong), ] 
n_lab <- function(x) ifelse(x >= 1e6, "1M", ifelse(x >= 1e3, paste0(x / 1e3, "K"), x))
draw <- function(x, xvar, xs, title, subtitle, file, w, h, facet = TRUE) {
  x$X <- x[[xvar]]; x$who <- factor(x$who, names(col))
  ends <- do.call(rbind, lapply(split(x[x$who != "other", ], paste(x$family, x$method)[x$who != "other"]), function(q) q[which.max(q$X), ]))
  p <- ggplot(x, aes(X, ms, group = method, colour = who)) +
    geom_line(data = x[x$who == "other", ], linewidth = 0.6) + geom_line(data = x[x$who != "other", ], linewidth = 1) +
    geom_point(data = ends, size = 4.2, colour = "white") + geom_point(data = ends, size = 2.9, show.legend = FALSE) +
    scale_colour_manual(values = col, labels = c("selinv", "TMB", "INLA", "other packages and full inverses"), drop = FALSE) + xs +
    scale_y_log10(labels = ms_lab, breaks = 10^(-2:5)) + labs(title = title, subtitle = subtitle, y = NULL) + look
  if (!facet) { q <- x[x$method == "dense chol2inv (full inverse)", ]; q <- q[which.min(q$X), ]
    p <- p + annotate("text", x = q$X, y = q$ms * 1.35, label = "dense inverse", hjust = 0, size = 3.4, colour = soft) }
  if (facet) p <- p + facet_wrap(~ factor(family, fams), nrow = 2)
  ggsave(file.path(dir, file), p, width = w, height = h, dpi = 160)
}
draw(m[m$part == "size", ], "n", scale_x_log10(labels = n_lab, breaks = 10^(2:6), name = "n (rows of the matrix)"),
     "Time to get the entries of the inverse as the matrix grows", "Few nonzeros per row at every size; both axes are logarithmic; one thread. Lines stop where a method became too slow or too big.\n3D was run only up to n = 97,336. Not shown: Monte Carlo, 4 threads, pure Rust.",
     "scaling-n.png", 10, 6.4)
draw(m[m$part == "density", ], "density", scale_x_log10(labels = function(x) paste0(100 * x, "%"), breaks = c(.001, .01, .1, 1), name = "share of nonzero entries"),
     "Time as the matrix fills up (n = 2,000, random pattern)", "Both axes are logarithmic; one thread. Two wrong results of excursions are left out.", "scaling-density.png", 7, 4.4, facet = FALSE)
