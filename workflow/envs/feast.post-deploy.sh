#!/bin/sh
set -eu  # snakemake runs this with sh inside the activated env
# FEAST is only on GitHub (cozygene/FEAST): it is installed here from source at a pinned commit.
# - The tarball comes from codeload.github.com without credentials. remotes::install_github is not used: it first asks
#   GitHub's API, which answers 60 requests an hour from one address without a login and then stops the build with
#   HTTP 403, and it would send a GitHub token from the user's git credential store if there is one.
# - The repository also holds the files that its author's Mac compiled (src/*.o and src/FEAST.so). They are deleted
#   first: R CMD INSTALL would link them instead of compiling the source, and Linux cannot read them.
# - R CMD INSTALL installs no dependencies: every Depends, Imports and LinkingTo of FEAST at this commit, and the
#   compilers, are in feast.linux-64.pin.txt, and a missing one stops the build instead of being fetched unpinned.
# - -l: into the env's own library (.Library), even if R_LIBS or R_LIBS_USER point somewhere else.
# - The last line stops the build unless FEAST loads from the env's library. Loading it always gives the warning
#   "replacing previous import 'dplyr::combine' by 'gridExtra::combine'": its NAMESPACE imports both packages.
commit=2f8f3df8051e0e08341f597a9f4693bfb76b3bf6
lib=$(Rscript --vanilla -e 'cat(.Library)')
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
Rscript --vanilla -e "options(timeout = 600); download.file('https://codeload.github.com/cozygene/FEAST/tar.gz/$commit', '$tmp/FEAST.tar.gz', mode = 'wb', quiet = TRUE); untar('$tmp/FEAST.tar.gz', exdir = '$tmp', tar = 'internal')"
rm -f "$tmp/FEAST-$commit/src/"*.o "$tmp/FEAST-$commit/src/"*.so
R CMD INSTALL -l "$lib" "$tmp/FEAST-$commit"
Rscript --vanilla -e "library(FEAST, lib.loc = '$lib')"
