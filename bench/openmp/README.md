# mgcv and excursions with OpenMP on macOS

CRAN's macOS binaries of these packages are built without OpenMP, so they can use only one
core. For the multi-core benchmark they were built from the CRAN sources (mgcv 1.9-5,
excursions 2.5.11) against the OpenMP runtime that comes with R. Three small stand-ins make that
possible without installing anything:

* `omp.h` declares the few OpenMP functions the packages use;
* `libintl.h` switches off translated messages (mgcv);
* `gsl/` maps two functions of the GNU Scientific Library to R's own (excursions; not used by
  `excursions.variances`). Use the real GSL for anything but this benchmark.

`build.sh` downloads the two sources from CRAN and installs them into `.Rlib-openmp`.
