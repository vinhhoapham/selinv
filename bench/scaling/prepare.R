# prepare.R <part> <family> <value>: builds one case for run.R and prints its order.
a <- commandArgs(TRUE); .libPaths(c(".Rlib", .libPaths())); suppressMessages(library(Matrix)); source("bench/scaling/cases.R")
cat(format(prepare(a[1], a[2], as.numeric(a[3])), scientific = FALSE), "\n")
