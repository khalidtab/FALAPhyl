#!/usr/bin/env sh
# FEAST is only on GitHub: install it at a pinned commit; its imports and the compilers come from feast.yaml
set -eu
R -e 'remotes::install_github("cozygene/FEAST@2f8f3df8051e0e08341f597a9f4693bfb76b3bf6", upgrade = "never"); if (!requireNamespace("FEAST", quietly = TRUE)) quit(status = 1)'
