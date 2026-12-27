# Run the whole comparison: Rscript bench/compare/run.R [processes] [out.csv] [problem ...]
# Jobs run strictly one after another in random order; see bench/METHODOLOGY.md.
a <- commandArgs(TRUE)
np <- if (length(a) > 0) as.integer(a[1]) else 10L
out <- if (length(a) > 1) a[2] else "bench/results/compare.csv"
suppressMessages(library(Matrix)); source("bench/compare/problems.R")
names <- if (length(a) > 2) a[-(1:2)] else names(problems)
if (file.exists(out)) file.remove(out)
seed <- 20261226L; set.seed(seed)
jobs <- rbind(expand.grid(problem = names, process = seq_len(np), set = "main"),
              expand.grid(problem = names, process = seq_len(min(np, 6)), set = "blas"),
              expand.grid(problem = names, process = seq_len(min(np, 3)), set = "slow"))
jobs <- jobs[sample(nrow(jobs)), ]; jobs$seed <- sample.int(1e6, nrow(jobs))
# Read once by Accelerate at start-up, so it must be set before the workers start.
Sys.setenv(VECLIB_MAXIMUM_THREADS = "1", OMP_NUM_THREADS = "1")
log <- sub("csv$", "log", out); say <- function(...) cat(..., "\n", file = log, append = TRUE)
cat("", file = log)
state <- function() say(format(Sys.time(), "%H:%M:%S"), "load", system("sysctl -n vm.loadavg", TRUE),
                        "|", paste(system("pmset -g therm", TRUE), collapse = " "))
say(R.version.string, "|", system("sysctl -n machdep.cpu.brand_string", TRUE), "| macOS", system("sw_vers -productVersion", TRUE),
    "| seed", seed, "|", system("pmset -g batt | head -1", TRUE), "| lowpower", system("pmset -g | grep -i lowpower", TRUE))
ip <- installed.packages(lib.loc = c(".Rlib", .libPaths()))
say(paste(c("selinv", "Matrix", "TMB", "INLA", "sparseinv", "mgcv"), ip[c("selinv", "Matrix", "TMB", "INLA", "sparseinv", "mgcv"), "Version"], collapse = "; "))
canary <- function() { # one fixed job every so often shows drift (heat, other load)
  system2("bench/rscript-accelerate.sh", c("bench/compare/canary.R"), stdout = log.tmp <- tempfile()); say("canary ms", readLines(log.tmp)) }
for (k in seq_len(nrow(jobs))) {
  if (k %% 40 == 1) { state(); canary() }
  j <- jobs[k, ]; args <- c("bench/compare/worker.R", as.character(j$problem), j$process, j$seed, as.character(j$set), out)
  # Limit enforced from outside: a hung method loses its whole job, which is recorded.
  run <- if (j$set == "blas") c("Rscript", args) else c("bench/rscript-accelerate.sh", args)
  st <- system2("/usr/bin/timeout", c("90", run), stdout = FALSE, stderr = log.err <- tempfile())
  if (st != 0) say("FAILED", paste(args, collapse = " "), "status", st, paste(tail(readLines(log.err), 2), collapse = " "))
}
state(); canary()
