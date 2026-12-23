#!/bin/sh
set -eu  # snakemake runs this with sh inside the activated env
# GitHub-only R packages, pinned to commits.
# DAtest: HEAD of Russel88/DAtest on 2026-12-09.
# Tweedieverse: last commit before the Bioconductor rework (2025-11-20). Its HEAD (28174c1, 0.99.3)
# needs R >= 4.6 and this env resolves to R 4.5.x; this commit has the API the DA scripts call.
# ANCOMBC 2.16.0 (Bioconductor 3.24), for abc2 and abc2r: bioconda only has 2.14.0 (Bioconductor 3.23), which has no
# `conservative` argument. It is the Bioconductor git mirror on GitHub at 2533e3b (RELEASE_3_24, Version 2.16.0), the same
# as in ancombc2.post-deploy.sh (the ANCOM-BC2 module's env). DAtest.yaml lists bioconductor-ancombc for the packages it
# needs: where the pin is not used (another platform than linux-64), conda installs 2.14.0, and this script installs
# 2.16.0 over it. The pin has the needed packages without 2.14.0.
# - The tarballs come from codeload.github.com without credentials. remotes::install_github is not used: it first asks
#   GitHub's API, which answers 60 requests an hour from one address without a login and then stops the build with
#   HTTP 403, and it would send a GitHub token from the user's git credential store if there is one.
# - R CMD INSTALL installs no dependencies: every Depends and Import of the three packages is in
#   DAtest.linux-64.pin.txt, and a missing one stops the build instead of being fetched unpinned. None of the three has
#   compiled code.
# - -l: into the env's own library (.Library), even if R_LIBS or R_LIBS_USER point somewhere else.
# - The last line stops the build unless the three load from the env's library, ANCOMBC as 2.16.0.
lib=$(Rscript --vanilla -e 'cat(.Library)')
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for tarball in \
  Russel88/DAtest/tar.gz/42a71b58ba5192fb9077af0a79e427f37ecfafed \
  himelmallick/Tweedieverse/tar.gz/5b45cd737e4509c50b24ce115c15cbc6297b54f9 \
  bioc/ANCOMBC/tar.gz/2533e3be3d0646cba8610edf983b0ef3bbf00566
do
  Rscript --vanilla -e "options(timeout = 600); download.file('https://codeload.github.com/$tarball', '$tmp/package.tar.gz', mode = 'wb', quiet = TRUE)"
  R CMD INSTALL -l "$lib" "$tmp/package.tar.gz"
done
Rscript --vanilla -e "library(DAtest, lib.loc = '$lib'); library(Tweedieverse, lib.loc = '$lib'); library(ANCOMBC, lib.loc = '$lib'); stopifnot(packageVersion('ANCOMBC', lib.loc = '$lib') == '2.16.0', 'conservative' %in% names(formals(ancombc2)))"
