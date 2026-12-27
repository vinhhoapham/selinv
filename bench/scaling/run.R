# Rscript bench/scaling/run.R [processes] [out.csv] : see README for what is measured.
# Goes from small to large, so that a method over the limit is not tried on larger cases.
a <- commandArgs(TRUE); np <- if (length(a)) as.integer(a[1]) else 6L
out <- if (length(a) > 1) a[2] else "bench/results/scaling-r.csv"
limit <- 60; ram <- 10e9 # seconds per call, bytes per process
suppressMessages(library(Matrix)); source("bench/scaling/problems.R"); source("bench/scaling/methods.R")
cases <- cases[cases$part == "density" | cases$value <= as.numeric(Sys.getenv("SCALING_MAX_N", "Inf")), ]
if (file.exists(out)) file.remove(out)
status <- sub("csv$", "status.csv", out); cat("part,family,value,method,status,peak_gb\n", file = status)
Sys.setenv(VECLIB_MAXIMUM_THREADS = "1", OMP_NUM_THREADS = "1")
# Peak memory of every process; the first one also does the accuracy check, so the
# report uses the smallest value.
peaks <- sub("csv$", "memory.csv", out); cat("part,family,value,method,process,peak_gb\n", file = peaks)
mac <- Sys.info()[["sysname"]] == "Darwin"
run <- function(args) { # returns exit status and peak memory; the limit covers building the case too
  err <- tempfile(); base <- if (mac) "bench/rscript-accelerate.sh" else "Rscript"
  cmd <- c(if (mac) c("-l") else c("-v"), "timeout", as.character(limit + 30), base, "bench/scaling/worker.R", shQuote(args))
  st <- system2("/usr/bin/time", cmd, stdout = FALSE, stderr = err); l <- readLines(err, warn = FALSE)
  k <- grep("maximum resident|Maximum resident", l, value = TRUE); peak <- as.numeric(gsub("[^0-9]", "", k[1])) * if (mac) 1 else 1024
  if (st == 0) cat(sprintf("%s,\"%s\",%s,\"%s\",%s,%.3f\n", args[1], args[2], args[3], args[4], args[5], peak / 1e9), file = peaks, append = TRUE)
  list(status = st, peak = peak / 1e9, message = paste(tail(grep("Error|error|cannot", l, value = TRUE), 1), collapse = ""))
}
set.seed(20261227); dead <- character()
note <- function(k, m, s, peak = NA) cat(sprintf("%s,\"%s\",%g,\"%s\",\"%s\",%.2f\n", cases$part[k], cases$family[k], cases$value[k], m, gsub("[\",]", " ", s), peak), file = status, append = TRUE)
for (k in order(cases$part != "size", cases$value)) {
  part <- cases$part[k]; family <- cases$family[k]; value <- cases$value[k]
  jobs <- expand.grid(m = names(methods), p = seq_len(np), stringsAsFactors = FALSE)
  first <- jobs[jobs$p == 1, ]; ok <- character()
  for (m in sample(first$m)) { # one process each decides who takes part here
    key <- paste(part, family, m); need <- if (is.null(methods[[m]]$memory)) 0 else methods[[m]]$memory(if (part == "size") value else 2000)
    if (key %in% dead) { note(k, m, "not tried: over the limit at a smaller size"); next }
    if (need > ram) { note(k, m, "memory"); dead <- c(dead, key); next }
    r <- run(c(part, family, format(value, scientific = FALSE), m, 1, out))
    if (r$status == 0) { ok <- c(ok, m); note(k, m, "ok", r$peak) }
    else { note(k, m, if (r$status == 124) sprintf("over %d s", limit) else paste("failed:", r$message), r$peak); dead <- c(dead, key) }
    if (r$status == 0) { d <- read.csv(out); s <- tail(d$seconds, 1); if (s > limit) dead <- c(dead, key) }
  }
  d <- read.csv(out); slow <- d$method[d$part == part & d$family == family & d$value == value & d$seconds > 5]
  rest <- jobs[jobs$p > 1 & jobs$m %in% ok, ]
  rest <- rest[!(rest$m %in% slow & rest$p > 1), ]                                  # over 5 s: one process
  rest <- rest[rest$m %in% c("selinv", "selinv, 4 threads", "selinv, pure Rust", "TMB") | rest$p <= 3, ] # the others: three
  for (q in sample(nrow(rest))) run(c(part, family, format(value, scientific = FALSE), rest$m[q], rest$p[q], out))
}
