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
# ANCOMBC 2.16.0 (Bioconductor 3.24), for abc2 and abc2r: bioconda only has 2.14.0 (Bioconductor 3.23), which has no
# `conservative` argument. DAtest.yaml still lists bioconductor-ancombc and is left unchanged on purpose: Snakemake
# reruns every output of an env whose yaml bytes change. The pin no longer has 2.14.0; the yaml fallback installs it,
# and the lines below install 2.16.0 over it. Same install as ancombc2.post-deploy.sh (the ANCOM-BC2 module's env),
# which explains each step: the Bioconductor git mirror on GitHub at 2533e3b (RELEASE_3_24, Version 2.16.0), from
# codeload.github.com without credentials, by R CMD INSTALL into the env's own library. It installs no dependencies:
# every Import is in DAtest.linux-64.pin.txt, and ANCOMBC has no compiled code.
commit=2533e3be3d0646cba8610edf983b0ef3bbf00566
lib=$(Rscript --vanilla -e 'cat(.Library)')
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
Rscript --vanilla -e "options(timeout = 600); download.file('https://codeload.github.com/bioc/ANCOMBC/tar.gz/$commit', '$tmp/ANCOMBC.tar.gz', mode = 'wb', quiet = TRUE)"
R CMD INSTALL -l "$lib" "$tmp/ANCOMBC.tar.gz"
Rscript -e "library(DAtest); library(Tweedieverse); library(ANCOMBC, lib.loc = '$lib'); stopifnot(packageVersion('ANCOMBC', lib.loc = '$lib') == '2.16.0', 'conservative' %in% names(formals(ancombc2)))"
