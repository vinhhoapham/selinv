#!/bin/sh
# See README.md. macOS only; needs the packages' dependencies in .Rlib.
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd); root=$(CDPATH= cd -- "$here/../.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
ln -s "$here" "$tmp/inc" # compiler flags cannot contain spaces
cat > "$tmp/Makevars" <<M
SHLIB_OPENMP_CFLAGS = -Xclang -fopenmp -I$tmp/inc
SHLIB_OPENMP_CXXFLAGS = -Xclang -fopenmp -I$tmp/inc
LDFLAGS = -L/opt/R/arm64/lib -L/Library/Frameworks/R.framework/Resources/lib -lomp
FLIBS =
M
mkdir -p "$root/.Rlib-openmp"
(cd "$tmp" && Rscript -e 'download.packages(c("mgcv", "excursions"), ".", type = "source", repos = "https://cloud.r-project.org")')
export R_MAKEVARS_USER="$tmp/Makevars" R_LIBS="$root/.Rlib-openmp:$root/.Rlib" PATH="$here/gsl/bin:$PATH"
for p in mgcv excursions; do R CMD INSTALL --no-docs --library="$root/.Rlib-openmp" "$tmp"/${p}_*.tar.gz; done
