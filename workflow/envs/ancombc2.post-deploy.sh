#!/bin/sh
set -eu  # snakemake runs this with sh inside the activated env
# ANCOMBC 2.16.0 (Bioconductor 3.24) is not on bioconda, which has 2.14.0 (Bioconductor 3.23) only. 2.14.0 has no
# `conservative` argument and stops when the trend test runs with the sensitivity analysis but without the global test.
# So 2.16.0 is installed here from source: the Bioconductor git mirror on GitHub (bioc/ANCOMBC) at 2533e3b, the head of
# RELEASE_3_24, from which the 2.16.0 release was built (the 3.24 tarball's DESCRIPTION says git_last_commit 2533e3b).
# - The tarball comes from codeload.github.com without credentials. remotes::install_github is not used: it would send
#   a GitHub token from the user's git credential store if there is one.
# - Every Import of ANCOMBC 2.16.0 is in ancombc2.linux-64.pin.txt, and ANCOMBC has no compiled code. R CMD INSTALL
#   installs no dependencies, so a missing one stops the build instead of being fetched unpinned.
# - -l: into the env's own library (.Library), even if R_LIBS or R_LIBS_USER point somewhere else.
# - Only this file is needed: under the Build Cloud Dockerfile (PR #3) a post-deploy sees nothing outside workflow/envs.
# - The last line stops the build unless ANCOMBC 2.16.0 loads from the env's library.
commit=2533e3be3d0646cba8610edf983b0ef3bbf00566
lib=$(Rscript --vanilla -e 'cat(.Library)')
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
Rscript --vanilla -e "options(timeout = 600); download.file('https://codeload.github.com/bioc/ANCOMBC/tar.gz/$commit', '$tmp/ANCOMBC.tar.gz', mode = 'wb', quiet = TRUE)"
R CMD INSTALL -l "$lib" "$tmp/ANCOMBC.tar.gz"
Rscript --vanilla -e "library(ANCOMBC, lib.loc = '$lib'); stopifnot(packageVersion('ANCOMBC', lib.loc = '$lib') == '2.16.0', 'conservative' %in% names(formals(ancombc2)))"
