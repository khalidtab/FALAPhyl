#!/usr/local/bin/Rscript --vanilla
# Constrained ordination (vegan): dbrda on a distance matrix, rda on CLR counts or PhILR coordinates, cca on counts.
set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))
suppressWarnings(suppressMessages(library(vegan)))
suppressWarnings(suppressMessages(library(ggplot2)))
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(if (length(here)) dirname(normalizePath(here)) else ".", "model_utils.R"))

option_list = list(
  make_option(c("-t", "--type"), type="character", default=NULL, help="dbrda | rda | cca"),
  make_option(c("-i", "--input"), type="character", default=NULL, help="dbrda: distance matrix; rda/cca: feature table tsv (features x samples), or the PhILR coordinates (samples x balances) for rda"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file"),
  make_option(c("-f", "--formula"), type="character", default=NULL, help="Right-hand side of the model, e.g. 'condition + age'"),
  make_option(c("-k", "--blocks"), type="character", default="", help="Mapping column for restricted permutations"),
  make_option(c("-p", "--permutations"), type="integer", default=999, help="Number of permutations [default %default]"),
  make_option(c("-n", "--name"), type="character", default="", help="Model name (used in messages)"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Output text file"),
  make_option(c("-s", "--svg"), type="character", default=NULL, help="Output triplot (svg)"),
  make_option(c("-x", "--width"), type="double", default=8, help="SVG width"),
  make_option(c("-y", "--height"), type="double", default=6, help="SVG height")
)
opt = parse_args(OptionParser(option_list=option_list))
if (is.null(opt$type) || !opt$type %in% c("dbrda", "rda", "cca")) stop("-t must be dbrda, rda or cca.", call.=FALSE)
if (is.null(opt$input) || is.null(opt$mapping) || is.null(opt$output)) stop("-i, -m and -o are required.", call.=FALSE)
blocks = if (is.null(opt$blocks) || is.na(opt$blocks)) "" else opt$blocks
method = opt$type
notes = character()

# ---- load the response -------------------------------------------------------
first_line = (function(l) l[!grepl("^# ", l)][1])(readLines(opt$input, n = 3, warn = FALSE))
is_coords = grepl("PhILR_coords", basename(opt$input)) || (method != "dbrda" && startsWith(first_line, "\t"))  # coordinates file: blank corner cell
read_features = function(f) {   # `biom convert --to-tsv` layout: comment line(s), "#OTU ID" header, features x samples
  l = readLines(f, warn = FALSE)
  l = l[!grepl("^# ", l)]
  read.delim(text = l, quote = "", comment.char = "", check.names = FALSE, row.names = 1)
}
if (method == "dbrda") {
  Y = as.matrix(read.table(opt$input, sep="\t", header=TRUE, row.names=1, check.names=FALSE))
  ids = rownames(Y)
} else if (is_coords) {
  if (method == "cca") stop("cca needs counts, not PhILR coordinates.", call.=FALSE)
  Y = as.matrix(read.table(opt$input, sep="\t", header=TRUE, row.names=1, check.names=FALSE))
  ids = rownames(Y)
} else {
  Y = t(as.matrix(read_features(opt$input)))   # samples x features counts
  ids = rownames(Y)
}

mod = prepare_model(read_mapping(opt$mapping), ids, opt$formula, blocks, opt$name, "beta_models")
Y = if (method == "dbrda") as.dist(Y[mod$ids, mod$ids]) else Y[mod$ids, , drop = FALSE]
map = mod$map

if (method == "rda" && !is_coords) {            # centred log-ratio, pseudocount 0.5
  L = log(Y + 0.5)
  Y = L - rowMeans(L)
  notes = c(notes, "rda on CLR-transformed counts (pseudocount 0.5)")
} else if (method == "rda") {
  notes = c(notes, "rda on PhILR coordinates (euclidean)")
} else if (method == "cca") {
  empty = rowSums(Y) == 0
  if (any(empty)) {
    Y = Y[!empty, , drop = FALSE]; map = map[!empty, , drop = FALSE]
    prior = sum(!mod$keep); why = sub("^.*dropped: missing ([^)]*)\\)$", "\\1", mod$header)
    why = if (prior > 0) paste0("missing ", why, "; ") else ""
    mod$header = sprintf("# n = %d (%d dropped: %s%d with zero counts)", nrow(Y), prior + sum(empty), why, sum(empty))
    notes = c(notes, sprintf("%d samples with zero counts removed", sum(empty)))
  }
  Y = Y[, colSums(Y) > 0, drop = FALSE]
  notes = c(notes, "CAUTION: cca uses chi-square distances on raw counts and is not designed for compositional data; interpret with caution and compare with the CLR-based rda.")
} else {
  notes = c(notes, "dbrda on the supplied dissimilarity matrix")
}
header = c(mod$header, paste("#", notes),
           sprintf("# model: %s ~ %s | method = %s | blocks = %s | permutations = %d", if (method == "dbrda") "D" else "Y", opt$formula, method, if (nzchar(blocks)) blocks else "none", opt$permutations))

# ---- fit ---------------------------------------------------------------------
fml = as.formula(paste("Y ~", opt$formula))
fit = switch(method, dbrda = dbrda(fml, data = map), rda = rda(fml, data = map), cca = cca(fml, data = map))
perm = perm_design(map, blocks, opt$permutations)
between = between_block_terms(map, opt$formula, blocks)
for (t in between) header = c(header, paste("#", between_warning(t, blocks)))
for (h in header[grepl("WARNING", header)]) message(sub("^# ", "", h))

tab = function(by) {
  a = tryCatch(anova(fit, by = by, permutations = perm), error = function(e) e)
  if (inherits(a, "error")) return(paste("not available:", conditionMessage(a)))
  if (by %in% c("terms", "margin")) { pc = grep("^Pr\\(", colnames(a)); a[rownames(a) %in% between, pc] = NA }
  c(attr(a, "heading"), capture.output(print(as.data.frame(a))))
}
overall = tryCatch({ a = anova(fit, permutations = perm); c(attr(a, "heading"), capture.output(print(as.data.frame(a)))) }, error = function(e) paste("not available:", conditionMessage(e)))
r2 = tryCatch(RsquareAdj(fit), error = function(e) list(r.squared = NA, adj.r.squared = NA))
body = c("## anova overall", overall, "", "## anova by terms", tab("terms"), "", "## anova by margin", tab("margin"), "", "## anova by axis", tab("axis"), "",
        "## R2", sprintf("R2 = %s; adjusted R2 = %s", format(r2$r.squared, digits = 4), format(r2$adj.r.squared, digits = 4)))
writeLines(c(header, "", body), opt$output)

# ---- triplot -----------------------------------------------------------------
if (!is.null(opt$svg)) {
  sc = scores(fit, display = c("sites", "bp", if (method != "dbrda") "species"), scaling = 2, choices = 1:2)
  sites = as.data.frame(sc$sites); xn = colnames(sites)[1]; yn = colnames(sites)[2]
  colnames(sites) = c("A1", "A2")
  first = mod$vars[1]
  sites$grp = map[[first]]
  mul = function(arr) {   # scale arrows to the site cloud; fall back to max(abs()) when an axis has no spread (e.g. one arrow)
    if (is.null(arr) || !nrow(arr)) return(1)
    r = c(diff(range(sites$A1)) / diff(range(arr[, 1])), diff(range(sites$A2)) / diff(range(arr[, 2])))
    r = r[is.finite(r) & r > 0]
    if (length(r)) return(0.8 * min(r))
    m = max(abs(arr)); s0 = max(abs(as.matrix(sites[, c("A1", "A2")])))
    if (is.finite(m) && m > 0) 0.8 * s0 / m else 1
  }
  p = ggplot(sites, aes(A1, A2)) + geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
    geom_point(aes(colour = grp), size = 3, alpha = 0.85) + labs(x = xn, y = yn, colour = first, title = paste0(method, ": ", opt$formula)) + theme_bw()
  bp = sc$biplot
  if (!is.null(bp) && nrow(bp)) {
    bp = as.data.frame(bp[, 1:2, drop = FALSE]); colnames(bp) = c("A1", "A2"); k = mul(as.matrix(bp)); bp = bp * k; bp$lab = rownames(bp)
    p = p + geom_segment(data = bp, aes(x = 0, y = 0, xend = A1, yend = A2), arrow = arrow(length = unit(0.2, "cm")), colour = "firebrick", inherit.aes = FALSE) +
      geom_text(data = bp, aes(A1, A2, label = lab), colour = "firebrick", vjust = -0.5, size = 3, inherit.aes = FALSE)
  }
  if (method != "dbrda" && !is.null(sc$species)) {
    sp = as.data.frame(sc$species[, 1:2, drop = FALSE]); colnames(sp) = c("A1", "A2")
    sp = sp[order(-(sp$A1^2 + sp$A2^2)), , drop = FALSE][seq_len(min(10, nrow(sp))), , drop = FALSE]
    k = mul(as.matrix(sp)); sp$A1 = sp$A1 * k; sp$A2 = sp$A2 * k
    sp$lab = sub(".*;\\s*", "", rownames(sp))   # deepest taxonomic rank only
    p = p + geom_segment(data = sp, aes(x = 0, y = 0, xend = A1, yend = A2), arrow = arrow(length = unit(0.15, "cm")), colour = "grey35", inherit.aes = FALSE) +
      geom_text(data = sp, aes(A1, A2, label = lab), colour = "grey35", vjust = 1.2, size = 2.5, inherit.aes = FALSE)
  }
  ggsave(filename = opt$svg, plot = p, width = opt$width, height = opt$height)
}
