# The full benchmark: every method on every case, on one core and on several.
#   Rscript bench/scaling/run.R <out.csv> [processes] [part ...]
# Runs strictly one process at a time. Continues where an earlier run into the same files
# stopped; delete them to start afresh. Progress is written to <out>.log.
a <- commandArgs(TRUE); out <- if (length(a)) a[1] else "bench/results/full.csv"
np <- if (length(a) > 1) as.integer(a[2]) else 3L
repeated <- c("Crossed random effects: Matrix solve", outer(c("Random graph, 4 per row", "2D SPDE"), c("selinv", "TMB", "selinv, diagonal", "TMB, diagonal"),
  paste, sep = ": ")) # slow, but measured in all processes because the first results were doubtful
limit <- 60; setup <- 10; ram <- 10e9 # seconds per call, seconds for everything else, bytes per process
suppressMessages(library(Matrix)); .libPaths(c(".Rlib", .libPaths()))
source("bench/scaling/cases.R"); source("bench/scaling/methods.R")
cases <- all_cases; if (length(a) > 2) cases <- cases[cases$part %in% a[-(1:2)], ]
# In every part from small to large, so that a method over the limit is not tried again on
# a larger case of the same family.
cases <- cases[order(match(cases$part, c("size", "density", "scenario", "large")), ifelse(cases$part == "size", cases$value, 0)), ]
status <- sub("csv$", "status.csv", out); log <- sub("csv$", "log", out)
if (!file.exists(status)) cat("part,family,value,method,cores,process,status,peak_gb\n", file = status)
say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n", file = log, append = TRUE)
mac <- Sys.info()[["sysname"]] == "Darwin"
run <- function(part, family, value, m, cores, p) {
  env <- c(VECLIB_MAXIMUM_THREADS = "1", OMP_NUM_THREADS = as.character(cores)); if (cores > 1) env[names(methods[[m]]$env)] <- methods[[m]]$env
  err <- tempfile(); base <- if (mac) "bench/rscript-accelerate.sh" else "Rscript"
  args <- c(part, family, format(value, scientific = FALSE), m, cores, p, out)
  st <- system2("/usr/bin/time", c(if (mac) "-l" else "-v", "timeout", limit + setup, base, "bench/scaling/worker.R", shQuote(args)),
                stdout = FALSE, stderr = err, env = paste0(names(env), "=", env))
  l <- readLines(err, warn = FALSE); peak <- as.numeric(gsub("[^0-9]", "", grep("aximum resident", l, value = TRUE)[1])) * if (mac) 1e-9 else 1024e-9
  text <- if (st == 0) "ok" else if (st == 124) "timeout" else paste("failed:", paste(tail(grep("rror|cannot", l, value = TRUE), 1), collapse = ""))
  record(part, family, value, m, cores, p, text, peak); text
}
record <- function(part, family, value, m, cores, p, text, peak = NA)
  cat(sprintf("%s,\"%s\",%s,\"%s\",%d,%d,\"%s\",%.3f\n", part, family, format(value, scientific = FALSE), m, as.integer(cores), as.integer(p), gsub("[\",]", " ", text), peak), file = status, append = TRUE)
set.seed(20261227); start <- Sys.time()
for (k in seq_len(nrow(cases))) {
  part <- cases$part[k]; family <- cases$family[k]; value <- cases$value[k]
  n <- as.numeric(system2("Rscript", c("bench/scaling/prepare.R", shQuote(c(part, family, format(value, scientific = FALSE)))), stdout = TRUE))
  jobs <- do.call(rbind, lapply(names(methods), function(m) data.frame(m, cores = c(1, if (!(part == "size" && value < 1e4)) methods[[m]]$multi)))) # tiny problems never use threads
  jobs <- merge(jobs, data.frame(p = seq_len(np)))
  jobs <- jobs[order(jobs$p, runif(nrow(jobs))), ]
  for (j in seq_len(nrow(jobs))) {
    m <- jobs$m[j]; cores <- jobs$cores[j]; p <- jobs$p[j]
    s <- read.csv(status, stringsAsFactors = FALSE); mine <- s$part == part & s$family == family & s$method == m & s$cores == cores
    if (any(mine & s$value == value & s$process == p)) next                                   # done earlier
    if (any(mine & s$value == value & s$status != "ok")) next                                 # did not work the first time
    need <- methods[[m]]$memory; if (!is.null(need) && need(n) > ram) { record(part, family, value, m, cores, p, "memory"); next }
    if (part == "size" && any(mine & s$value < value & s$status %in% c("timeout", "memory", "skipped"))) { record(part, family, value, m, cores, p, "skipped"); next }
    if (p > 1 && !paste(family, m, sep = ": ") %in% repeated) { d <- read.csv(out); if (any(d$part == part & d$family == family & d$value == value & d$method == m & d$cores == cores & d$seconds > 2)) next } # one process if slow
    run(part, family, value, m, cores, p)
  }
  say(sprintf("%d of %d cases done: %s, %s, %s (%.0f minutes so far)", k, nrow(cases), part, family, format(value, scientific = FALSE, big.mark = ","), as.numeric(difftime(Sys.time(), start, units = "mins"))))
}
