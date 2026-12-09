#!/bin/sh
set -eu  # snakemake runs this with sh inside the activated env
# GitHub-only R packages, pinned to commits.
# DAtest: HEAD of Russel88/DAtest on 2026-12-09.
# Tweedieverse: last commit before the Bioconductor rework (2025-11-20). Its HEAD (28174c1, 0.99.3)
# needs R >= 4.6 and this env resolves to R 4.5.x; this commit has the API the DA scripts call.
Rscript -e 'remotes::install_github("Russel88/DAtest@42a71b58ba5192fb9077af0a79e427f37ecfafed", upgrade = "never")'
Rscript -e 'remotes::install_github("himelmallick/Tweedieverse@5b45cd737e4509c50b24ce115c15cbc6297b54f9", upgrade = "never")'
