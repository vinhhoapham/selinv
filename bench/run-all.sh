#!/bin/sh
# Reproduce the comparison with TMB, the requested entries and the Rust tables in README.md
# (about 25 minutes; bench/scaling/run.R does the other tables). Use an idle machine on mains
# power. The method is described in bench/METHODOLOGY.md.
set -eu
cd "$(dirname "$0")/.."
cargo build --release
mkdir -p .Rlib && R CMD INSTALL -l .Rlib r/selinv
Rscript bench/compare/run.R 10 bench/results/compare.csv
./bench/rscript-accelerate.sh bench/entries.R > bench/results/entries.txt
for s in rust threads kernels scaling; do ./target/release/selinv-bench $s 5 > bench/results/$s.csv; done
Rscript bench/compare/report.R bench/results/compare.csv > bench/results/compare.md
