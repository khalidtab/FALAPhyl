#!/bin/sh
set -eu  # snakemake runs this with sh inside the activated env
# GitHub-only R packages, pinned to commits.
# DAtest: HEAD of Russel88/DAtest on 2026-12-09.
# Tweedieverse: last commit before the Bioconductor rework (2025-11-20). Its HEAD (28174c1, 0.99.3)
# needs R >= 4.6 and this env resolves to R 4.5.x; this commit has the API the DA scripts call.
# dependencies = FALSE: every Depends/Imports of both packages is in the conda pin. With the default,
# remotes checks dependencies against today's CRAN/Bioconductor metadata and compiles from source
# (unpinned) whatever that lists and the env lacks: in December 2026 RTMB, which only CRAN's newer
# glmmTMB needs (the pinned glmmTMB 1.1.14 does not), and which took most of the 16-minute post-deploy.
# R_REMOTES_NO_ERRORS_FROM_WARNINGS=false makes a failed install stop the build (remotes only warns
# by default, so Rscript exits 0); the last line stops it if either package is missing or won't load.
export R_REMOTES_NO_ERRORS_FROM_WARNINGS=false
Rscript -e 'remotes::install_github("Russel88/DAtest@42a71b58ba5192fb9077af0a79e427f37ecfafed", dependencies = FALSE, upgrade = "never")'
Rscript -e 'remotes::install_github("himelmallick/Tweedieverse@5b45cd737e4509c50b24ce115c15cbc6297b54f9", dependencies = FALSE, upgrade = "never")'
Rscript -e 'library(DAtest); library(Tweedieverse)'
