#!/usr/local/bin/Rscript --vanilla
# Multi-variable PERMANOVA (vegan::adonis2) on a distance matrix.
set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))
suppressWarnings(suppressMessages(library(vegan)))
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(if (length(here)) dirname(normalizePath(here)) else ".", "model_utils.R"))

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="Distance matrix (tsv, from rule beta_div)"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file"),
  make_option(c("-f", "--formula"), type="character", default=NULL, help="Right-hand side of the model, e.g. 'condition + age'"),
  make_option(c("-b", "--by"), type="character", default="margin", help="terms | margin | onedf | none [default %default]"),
  make_option(c("-k", "--blocks"), type="character", default="", help="Mapping column for restricted permutations (how(blocks=))"),
  make_option(c("-p", "--permutations"), type="integer", default=999, help="Number of permutations [default %default]"),
  make_option(c("-n", "--name"), type="character", default="", help="Model name (used in messages)"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Output text file")
)
opt = parse_args(OptionParser(option_list=option_list))
if (is.null(opt$input) || is.null(opt$mapping) || is.null(opt$output)) stop("-i, -m and -o are required.", call.=FALSE)
if (!opt$by %in% c("terms", "margin", "onedf", "none")) stop("by must be terms, margin, onedf or none (config key beta_models: by), got '", opt$by, "'.", call.=FALSE)
blocks = if (is.null(opt$blocks) || is.na(opt$blocks)) "" else opt$blocks

D = as.matrix(read.table(opt$input, sep="\t", header=TRUE, row.names=1, check.names=FALSE))
mod = prepare_model(read_mapping(opt$mapping), rownames(D), opt$formula, blocks, opt$name, "beta_models")
D = as.dist(D[mod$ids, mod$ids])
map = mod$map

perm = perm_design(map, blocks, opt$permutations)
by = if (opt$by == "none") NULL else opt$by
res = adonis2(as.formula(paste("D ~", opt$formula)), data = map, by = by, permutations = perm)
tb = data.frame(Term = rownames(res), as.data.frame(res), check.names = FALSE, row.names = NULL)

header = mod$header
between = between_block_terms(map, opt$formula, blocks)
if (length(between)) {
  if (is.null(by)) {
    if (setequal(between, attr(terms(as.formula(paste("~", opt$formula))), "term.labels")))
      header = c(header, paste("#", between_warning("all model terms", blocks)))
  } else {
    pcol = grep("^Pr\\(", colnames(tb))
    for (t in between) {
      tb[tb$Term == t, pcol] = NA
      header = c(header, paste("#", between_warning(t, blocks)))
    }
  }
}
header = c(header, sprintf("# model: D ~ %s | by = %s | blocks = %s | permutations = %d", opt$formula, opt$by, if (nzchar(blocks)) blocks else "none", opt$permutations))
for (h in header[grepl("WARNING", header)]) message(sub("^# ", "", h))

con = file(opt$output, "w")
writeLines(header, con)
write.table(tb, con, sep="\t", quote=FALSE, row.names=FALSE)
close(con)
