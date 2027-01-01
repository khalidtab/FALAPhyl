#!/usr/local/bin/Rscript --vanilla
# QC report: sequencing depth and Good's coverage per sample, depth histogram and rarefaction curves coloured by each
# group column, and the effect of the DA prefilter (DAtest::preDA, as workflow/scripts/DA_test.R applies it) for every
# DA_minabund x DA_minread x DA_minsample combination.
set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))
suppressWarnings(suppressMessages(library(vegan)))
suppressWarnings(suppressMessages(library(ggplot2)))
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
for (f in c("model_utils.R", "qc_utils.R")) source(file.path(if (length(here)) dirname(normalizePath(here)) else ".", f))

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="Feature table tsv (features x samples, data/tsv/{sample}.tsv)"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file"),
  make_option(c("-g", "--groups"), type="character", default=NULL, help="Comma-separated mapping columns to colour the plots by (config key group)"),
  make_option(c("-n", "--steps"), type="integer", default=50, help="Points along each rarefaction curve (config key qc: rarefaction_steps) [default %default]"),
  make_option(c("-a", "--minabund"), type="character", default="", help="Comma-separated DA_minabund values"),
  make_option(c("-r", "--minread"), type="character", default="", help="Comma-separated DA_minread values"),
  make_option(c("-s", "--minsample"), type="character", default="", help="Comma-separated DA_minsample values"),
  make_option(c("-d", "--depth"), type="character", default=NULL, help="Output: depth summary (tsv)"),
  make_option(c("-f", "--filter"), type="character", default=NULL, help="Output: DA prefilter effect (tsv)"),
  make_option(c("-p", "--histogram"), type="character", default=NULL, help="Output: depth histogram (svg)"),
  make_option(c("-c", "--curves"), type="character", default=NULL, help="Output: rarefaction curves (svg)"),
  make_option(c("-x", "--width"), type="double", default=8, help="SVG width"),
  make_option(c("-y", "--height"), type="double", default=6, help="SVG height")
)
opt = parse_args(OptionParser(option_list=option_list))
for (o in c("input", "mapping", "groups", "depth", "filter", "histogram", "curves"))
  if (is.null(opt[[o]])) stop("-i, -m, -g, -d, -f, -p and -c are required.", call.=FALSE)

split_list = function(s) { v = trimws(strsplit(s, ",", fixed=TRUE)[[1]]); unique(v[nzchar(v)]) }

# ---- inputs ---------------------------------------------------------------------
x = read_features(opt$input)
if (!is.numeric(x) || anyNA(x) || any(x < 0) || any(x != round(x)))
  stop("The feature table must hold raw read counts (rarefaction and Good's coverage need them).", call.=FALSE)
map = read_mapping_text(opt$mapping)
groups = split_list(opt$groups)
if (!length(groups)) stop("No group column given (config key group).", call.=FALSE)
absent = setdiff(groups, colnames(map))
if (length(absent)) stop("Column '", paste(absent, collapse="', '"), "' is not in the mapping file (config key group).", call.=FALSE)
ids = colnames(x)
idx = match(ids, map[[1]])
if (anyNA(idx)) stop("Samples in the feature table but not in the mapping file: ", paste(head(ids[is.na(idx)], 10), collapse=", "), call.=FALSE)
message(sprintf("QC of %s: %d samples, %d features, %.0f reads", basename(opt$input), ncol(x), nrow(x), sum(x)))

# ---- depth summary ---------------------------------------------------------------
reads = colSums(x)
singletons = colSums(x == 1)
depth = data.frame(SampleID=ids, reads=reads, observed_features=colSums(x > 0),
                   goods_coverage=round(ifelse(reads > 0, 1 - singletons / pmax(reads, 1), NA), 6),
                   check.names=FALSE, stringsAsFactors=FALSE)
if (!any(x == 1)) message("No singletons in the table (e.g. DADA2 output): Good's coverage is 1 for every sample and says little.")

# ---- plots: one panel per group column, coloured by its levels --------------------
long = do.call(rbind, lapply(groups, function(g)
  data.frame(SampleID=ids, variable=g, level=paste0(g, ": ", map[[g]][idx]), stringsAsFactors=FALSE)))
long$variable = factor(long$variable, levels=groups)

hist_data = merge(long, depth[, c("SampleID", "reads")], by="SampleID")
p_hist = ggplot(hist_data, aes(x=reads, fill=level)) +
  geom_histogram(bins=30, colour="white") +
  facet_wrap(~ variable, ncol=1) +
  labs(x="Reads per sample", y="Samples", fill=NULL, title="Sequencing depth") +
  theme_bw()

steps = max(2L, opt$steps)
empty = ids[reads == 0]
if (length(empty)) message("Left out of the rarefaction curves (no reads): ", paste(empty, collapse=", "))
curves = do.call(rbind, lapply(setdiff(ids, empty), function(s) {
  n = unique(round(seq(1, reads[[s]], length.out=steps)))   # `steps` sample sizes from 1 read to all reads, like vegan::rarecurve
  data.frame(SampleID=s, sampled=n, observed=as.numeric(suppressWarnings(rarefy(x[, s], n))), stringsAsFactors=FALSE)
}))
curve_data = merge(long, curves, by="SampleID")
p_curves = ggplot(curve_data, aes(x=sampled, y=observed, group=SampleID, colour=level)) +
  geom_line(alpha=0.7) +
  facet_wrap(~ variable, ncol=1) +
  labs(x="Reads sampled", y="Observed features (rarefied)", colour=NULL, title="Rarefaction curves") +
  theme_bw()

# ---- DA prefilter effect ---------------------------------------------------------------
# DAtest::preDA (DAtest 2.8.0) on a features x samples table, the orientation DA_test.R gives it. DA_test.R does not
# call preDA when all three thresholds are 0. preDA stops when there is a feature called "Others", when no feature
# would be pooled and when every feature would be.
pre_da = function(counts, min.samples, min.reads, min.abundance) {
  total = nrow(counts)
  if (min.samples == 0 && min.reads == 0 && min.abundance == 0)
    return(list(kept=total, others=0, pct=100, note="no filtering: all three thresholds are 0, so DA_test.R skips preDA"))
  if ("Others" %in% rownames(counts))
    return(list(kept=NA, others=NA, pct=NA, note="preDA stops: There is already a feature named 'Others' in data. Maybe data has been pre-processed already"))
  exclude.samples = which(rowSums(counts > 0) < min.samples)
  exclude.reads = which(rowSums(counts) < min.reads)
  count_rel = apply(counts, 2, function(v) v / sum(v))
  exclude.abundance = which(rowMeans(count_rel) < min.abundance)
  exclude = unique(c(exclude.samples, exclude.reads, exclude.abundance))
  kept = setdiff(seq_len(total), exclude)
  note = if (!length(exclude)) "preDA stops: No features to group!" else
         if (!length(kept)) "preDA stops: All features would be grouped as 'Others'!" else ""
  list(kept=length(kept), others=length(exclude), pct=100 * sum(counts[kept, , drop=FALSE]) / sum(counts), note=note)
}
da_lists = list(DA_minabund=split_list(opt$minabund), DA_minread=split_list(opt$minread), DA_minsample=split_list(opt$minsample))
for (k in names(da_lists)) {
  bad = da_lists[[k]][is.na(suppressWarnings(as.numeric(da_lists[[k]])))]
  if (length(bad)) stop("Config key ", k, " must hold numbers; got '", bad[1], "'.", call.=FALSE)
}
combos = expand.grid(minsample=da_lists$DA_minsample, minread=da_lists$DA_minread, minabund=da_lists$DA_minabund,
                     stringsAsFactors=FALSE)[, c("minabund", "minread", "minsample")]
if (!nrow(combos)) message("DA_minabund, DA_minread or DA_minsample is an empty list, so there is no combination: DA_filter_effect.tsv has a header and no rows.")
eff = lapply(seq_len(nrow(combos)), function(i)
  pre_da(x, as.numeric(combos$minsample[i]), as.numeric(combos$minread[i]), as.numeric(combos$minabund[i])))
filter_effect = data.frame(combos, features_total=rep(nrow(x), nrow(combos)),
                           features_kept=vapply(eff, function(e) as.numeric(e$kept), numeric(1)),
                           features_in_Others=vapply(eff, function(e) as.numeric(e$others), numeric(1)),
                           pct_reads_retained=round(vapply(eff, function(e) as.numeric(e$pct), numeric(1)), 4),
                           note=vapply(eff, function(e) e$note, character(1)), stringsAsFactors=FALSE)

# ---- write -------------------------------------------------------------------------
save_svg = function(p, file) {   # R's own svg device
  grDevices::svg(file, width=opt$width, height=opt$height)
  print(p)
  invisible(grDevices::dev.off())
}
write.table(depth, opt$depth, sep="\t", quote=FALSE, row.names=FALSE, na="NA")
write.table(filter_effect, opt$filter, sep="\t", quote=FALSE, row.names=FALSE, na="NA")
save_svg(p_hist, opt$histogram)
save_svg(p_curves, opt$curves)
message("Wrote ", opt$depth, ", ", opt$filter, ", ", opt$histogram, " and ", opt$curves)
