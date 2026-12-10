#!/usr/bin/env sh
# FEAST is only on GitHub: install it at a pinned commit; its imports and the compilers come from feast.yaml
# dependencies = FALSE: every Depends, Imports and LinkingTo of FEAST at this commit is in feast.linux-64.pin.txt. With the
# default, remotes checks them against the CRAN metadata of the day and compiles from source (unpinned) whatever it lists
# that the env lacks.
# R_REMOTES_NO_ERRORS_FROM_WARNINGS is left at its default here, unlike in DAtest.post-deploy.sh: set to false it turns
# warnings into errors in R CMD INSTALL too, and loading FEAST always warns "replacing previous import 'dplyr::combine' by
# 'gridExtra::combine'" (both are in its NAMESPACE), so the install would always fail. The requireNamespace check below
# stops the build instead when the install failed.
set -eu
R -e 'remotes::install_github("cozygene/FEAST@2f8f3df8051e0e08341f597a9f4693bfb76b3bf6", dependencies = FALSE, upgrade = "never"); if (!requireNamespace("FEAST", quietly = TRUE)) quit(status = 1)'
