#!/bin/sh
# Run an R script with R's BLAS replaced by Accelerate for this process only.
# (R's shell wrapper strips DYLD_* variables, so the R binary is started directly.)
set -eu
export R_HOME=/Library/Frameworks/R.framework/Resources
dir=$(mktemp -d); trap 'rm -rf "$dir"' EXIT
for n in libRblas.dylib libRblas.0.dylib; do ln -s "$R_HOME/lib/libRblas.vecLib.dylib" "$dir/$n"; done
script=$1; shift
DYLD_LIBRARY_PATH="$dir:$R_HOME/lib" "$R_HOME/bin/exec/R" --no-echo --no-restore --file="$script" --args "$@"
