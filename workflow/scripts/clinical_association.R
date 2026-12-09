#!/usr/local/bin/Rscript --vanilla
# Taxon association with one clinical variable (MaAsLin 3; TSS normalization, LOG transform), adjusted for covariates,
# with an optional random intercept. Writes the variable's abundance and prevalence associations and a coefficient
# plot of the features with q < 0.25.
set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))
suppressWarnings(suppressMessages(library(maaslin3)))
suppressWarnings(suppressMessages(library(ggplot2)))

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="Feature table, features x samples (data/tsv/{sample}.tsv)"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file; the first column is the sample ID"),
  make_option(c("-v", "--variable"), type="character", default=NULL, help="Clinical variable (a mapping column)"),
  make_option(c("-c", "--covariates"), type="character", default="", help="Comma-separated covariate columns [default none]"),
  make_option(c("-r", "--random_effect"), type="character", default="", help="Mapping column for a random intercept, e.g. subject_ID [default none]"),
  make_option(c("-p", "--min_prevalence"), type="double", default=0.1, help="Keep features present in more than this fraction of samples [default %default]"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Output table of associations (tsv)"),
  make_option(c("-s", "--svg"), type="character", default=NULL, help="Output coefficient plot (svg)"),
  make_option(c("-x", "--width"), type="double", default=16, help="SVG width [default %default]"),
  make_option(c("-y", "--height"), type="double", default=8, help="SVG height [default %default]")
)
opt = parse_args(OptionParser(option_list=option_list))
if (is.null(opt$input) || is.null(opt$mapping) || is.null(opt$output) || is.null(opt$svg)) stop("-i, -m, -o and -s are required.", call.=FALSE)
key = function(k) paste0("config key clinical_association: ", k)
arg = function(x) if (is.null(x) || is.na(x)) "" else trimws(x)
variable = arg(opt$variable)
random = arg(opt$random_effect)
covariates = setdiff(unique(trimws(strsplit(arg(opt$covariates), ",", fixed=TRUE)[[1]])), c("", variable))
if (!nzchar(variable)) stop("No clinical variable given (", key("variables"), ").", call.=FALSE)
if (is.na(opt$min_prevalence) || opt$min_prevalence < 0 || opt$min_prevalence >= 1)
  stop("min_prevalence must be at least 0 and below 1 (", key("min_prevalence"), "), got ", opt$min_prevalence, ".", call.=FALSE)

# ---- inputs ------------------------------------------------------------------
read_features = function(f) {  # `biom convert --to-tsv` layout: optional "# ..." comment line, "#OTU ID" header, features x samples
  l = readLines(f, warn=FALSE)
  read.delim(text = l[!grepl("^# ", l)], quote = "", comment.char = "", check.names = FALSE, row.names = 1)
}
counts = read_features(opt$input)
map = read.delim(opt$mapping, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", ""), quote = "\"", comment.char = "")

for (k in list(list("variables", variable), list("covariates", covariates), list("random_effect", random[nzchar(random)]))) {
  absent = setdiff(k[[2]], colnames(map))
  if (length(absent)) stop("Column '", paste(absent, collapse="', '"), "' is not in the mapping file ", opt$mapping, " (", key(k[[1]]), ").", call.=FALSE)
}
if (nzchar(random) && random %in% c(variable, covariates))
  stop("'", random, "' cannot be both the random effect and a variable or covariate (", key("random_effect"), ").", call.=FALSE)

unknown = setdiff(colnames(counts), map[[1]])
if (length(unknown)) stop("Samples not found in the mapping file: ", paste(head(unknown, 5), collapse=", "), call.=FALSE)
used = c(variable, covariates, random[nzchar(random)])
md = map[match(colnames(counts), map[[1]]), used, drop=FALSE]

# complete cases only; say how many samples were dropped and why
ok = complete.cases(md)
miss = used[vapply(used, function(v) anyNA(md[[v]]), logical(1))]
n_line = if (any(!ok)) sprintf("n = %d (%d dropped: missing %s)", sum(ok), sum(!ok), paste(miss, collapse=", ")) else sprintf("n = %d", sum(ok))
message(n_line)
md = md[ok, , drop=FALSE]
counts = counts[, ok, drop=FALSE]
if (nrow(md) < 3) stop("Fewer than 3 samples have values for ", paste(used, collapse=", "), ".", call.=FALSE)
# Categorical columns become factors (reference = first level in sort order). The random effect is always a grouping
# factor, also when its IDs are numbers: maaslin3 would otherwise z-score it like any numeric column.
for (v in used) if (v == random || is.character(md[[v]]) || is.logical(md[[v]])) md[[v]] = factor(md[[v]])
md = droplevels(md)
for (v in c(variable, covariates))
  if (length(unique(md[[v]])) < 2)
    stop("Column '", v, "' has fewer than 2 distinct values in the ", nrow(md), " samples analysed (", key(if (v == variable) "variables" else "covariates"), ").", call.=FALSE)
if (nzchar(random) && nlevels(md[[random]]) == nrow(md))
  stop("Random effect '", random, "' has one sample per level; a random intercept needs repeated samples (", key("random_effect"), ").", call.=FALSE)
if (!any(rowSums(counts > 0) > ncol(counts) * opt$min_prevalence))  # maaslin3's own prevalence filter
  stop("No feature is present in more than ", opt$min_prevalence * 100, "% of the ", ncol(counts), " samples (", key("min_prevalence"), ").", call.=FALSE)

# Fewer than 4 samples per random-effect group on average: a logistic random intercept then inflates prevalence
# coefficients and deflates their p-values. As MaAsLin 3 advises (small_random_effects), the prevalence model uses the
# group as a fixed effect instead; the abundance model keeps the random intercept. A variable term that is constant
# within every group is collinear with those fixed effects, so it has no prevalence estimate (maaslin3 would still
# report an arbitrary coefficient for it, which is removed below).
small_groups = FALSE
between_only = character(0)  # maaslin3 'value' of each variable term that does not vary within any group
if (nzchar(random)) {
  per_group = nrow(md) / nlevels(md[[random]])
  small_groups = per_group < 4
  if (small_groups) {
    message(sprintf("Random effect %s: %.1f samples per group on average (fewer than 4), so the prevalence model uses %s as a fixed effect (MaAsLin 3 small_random_effects); the abundance model keeps the random intercept.",
                    random, per_group, random))
    varies = function(x) any(tapply(x, md[[random]], function(z) length(unique(z)) > 1))
    if (is.numeric(md[[variable]])) {
      if (!varies(md[[variable]])) between_only = "V1"
    } else for (l in levels(md[[variable]])[-1]) if (!varies(md[[variable]] == l)) between_only = c(between_only, l)
    if (length(between_only))
      message(sprintf("%s%s does not vary within %s groups, so it has no prevalence estimate (MaAsLin 3 advises one sample per group, or group means, for such variables).",
                      variable, if (is.numeric(md[[variable]])) "" else paste0(" (", paste(between_only, "vs", levels(md[[variable]])[1], collapse = ", "), ")"), random))
  }
}

# ---- MaAsLin 3 -----------------------------------------------------------------
# Safe names: maaslin3 builds formulas from column names and rewrites feature names (taxonomy strings, spaces).
feat = rownames(counts)
fid = paste0("F", seq_along(feat))
sid = paste0("S", seq_len(ncol(counts)))
dat = as.data.frame(t(as.matrix(counts)))
dimnames(dat) = list(sid, fid)
fixed = c("V1", if (length(covariates)) paste0("C", seq_along(covariates)))
meta = setNames(md[, c(variable, covariates), drop=FALSE], fixed)
if (nzchar(random)) meta$R1 = md[[random]]
rownames(meta) = sid

out_dir = tempfile("maaslin3_")  # fresh output folder per run; maaslin3's own plots are off
n_singular = 0
res = tryCatch({
  withCallingHandlers(
    maaslin3(input_data = dat, input_metadata = meta, output = out_dir,
             fixed_effects = fixed, random_effects = if (nzchar(random)) "R1" else NULL, small_random_effects = small_groups,
             min_prevalence = opt$min_prevalence, normalization = "TSS", transform = "LOG",
             plot_summary_plot = FALSE, plot_associations = FALSE, save_models = FALSE, cores = 1, verbosity = "WARN"),
    message = function(m) if (grepl("boundary (singular) fit", conditionMessage(m), fixed=TRUE)) { n_singular <<- n_singular + 1; invokeRestart("muffleMessage") },
    warning = function(w) if (grepl("has moved to the reformulas package", conditionMessage(w), fixed=TRUE)) invokeRestart("muffleWarning"))  # lme4 2.x notice (findbars, nobars), not actionable here
  read.delim(file.path(out_dir, "all_results.tsv"), check.names = FALSE, stringsAsFactors = FALSE,
             colClasses = c(feature = "character", value = "character", error = "character"))
}, finally = unlink(out_dir, recursive = TRUE))
if (n_singular > 0) message(sprintf("lme4: %d models had a singular fit (random-effect variance estimated as 0).", n_singular))

res = res[res$metadata == "V1", , drop=FALSE]
no_prev = res$model == "prevalence" & res$value %in% between_only
res[no_prev, c("coef", "stderr", "pval_individual", "qval_individual")] = NA
res$error[no_prev] = sprintf("Not estimable: %s does not vary within %s groups, which the prevalence model includes as a fixed effect (fewer than 4 samples per group)", variable, random)
# q-values over the reported family only: the variable's abundance and prevalence rows that MaAsLin 3 tested (those with
# a qval_individual). maaslin3's own qval_individual pools every term of the model, covariates included, and those
# covariate rows are not reported here.
tested = !is.na(res$qval_individual)
qval = rep(NA_real_, nrow(res))
qval[tested] = p.adjust(res$pval_individual[tested], method = "BH")
contrast = if (is.numeric(md[[variable]])) rep_len(sprintf("per SD (%s)", signif(sd(md[[variable]]), 3)), nrow(res)) else paste(res$value, "vs", levels(md[[variable]])[1])
out = data.frame(Feature = feat[match(res$feature, fid)], model = res$model, coef = res$coef, stderr = res$stderr,
                 pval = res$pval_individual, qval = qval, N = res$N, N_not_zero = res$N_not_zero,
                 contrast = contrast, error = gsub("\\s+", " ", trimws(res$error)), check.names = FALSE, stringsAsFactors = FALSE)
out = out[order(match(out$model, c("abundance", "prevalence")), out$qval, out$pval), , drop=FALSE]
write.table(out, opt$output, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
# Rows that MaAsLin 3 flagged in the error column (for example "Prevalence association possibly induced by stronger
# abundance association") keep their q-value in the table, but are not counted as associations and not plotted.
flagged = !is.na(out$error)
for (m in c("abundance", "prevalence")) {
  in_m = out$model == m
  n_flagged = sum(in_m & flagged & out$qval < 0.25, na.rm=TRUE)
  message(sprintf("%s, %s model: %d features tested; associations with q < 0.1: %d, with q < 0.25: %d%s", variable, m,
                  length(unique(out$Feature[in_m & !is.na(out$qval)])),
                  sum(in_m & !flagged & out$qval < 0.1, na.rm=TRUE), sum(in_m & !flagged & out$qval < 0.25, na.rm=TRUE),
                  if (n_flagged) sprintf(" (%d more with q < 0.25 left out: flagged by MaAsLin 3, see the error column)", n_flagged) else ""))
}

# ---- coefficient plot of the features with q < 0.25 --------------------------------
short_names = function(x) {  # last two named ranks of a taxonomy string, unique
  lab = vapply(strsplit(x, ";", fixed=TRUE), function(r) {
    r = trimws(r); r = r[nzchar(r) & !grepl("^[A-Za-z0-9_]*__$", r)]
    paste(tail(r, 2), collapse = "; ")
  }, character(1))
  lab[!nzchar(lab)] = x[!nzchar(lab)]
  make.unique(lab, sep = " #")
}
model_txt = sprintf("%s ~ %s%s  |  %s", "feature", paste(c(variable, covariates), collapse = " + "),
                    if (!nzchar(random)) "" else if (small_groups) sprintf(" + (1 | %s); prevalence: %s as a fixed effect", random, random)
                    else sprintf(" + (1 | %s)", random), n_line)
sig = out[!is.na(out$qval) & out$qval < 0.25 & !flagged, , drop=FALSE]
if (nrow(sig) == 0) {
  p = ggplot() + annotate("text", x = 0, y = 0, label = sprintf("No features with q < 0.25 for %s", variable), size = 5, colour = "#191919") +
    theme_void() + labs(title = sprintf("%s: MaAsLin 3 associations", variable), subtitle = model_txt) +
    theme(plot.margin = margin(12, 12, 12, 12))
} else {
  best = sig[order(sig$qval), , drop=FALSE]
  best = best[!duplicated(best$Feature), , drop=FALSE]  # each feature's most significant row
  top_n = 25
  if (nrow(best) > top_n) model_txt = sprintf("%s  |  the %d smallest q of %d features", model_txt, top_n, nrow(best))
  best = best[seq_len(min(top_n, nrow(best))), , drop=FALSE]
  sig = sig[sig$Feature %in% best$Feature, , drop=FALSE]
  lab = setNames(short_names(best$Feature), best$Feature)
  sig$label = factor(lab[sig$Feature], levels = lab[best$Feature[order(best$coef)]])
  sig$panel = paste0(sig$model, ": ", sig$contrast)
  tiers = c("q < 0.1", "0.1 <= q < 0.25")  # ASCII only: under a C locale R writes other glyphs as dots
  sig$tier = factor(ifelse(sig$qval < 0.1, tiers[1], tiers[2]), levels = tiers)
  p = ggplot(sig, aes(x = coef, y = label)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "#9c9c9c", linewidth = 0.4) +
    geom_errorbar(aes(xmin = coef - stderr, xmax = coef + stderr), orientation = "y", width = 0.3, linewidth = 0.6, colour = "#257de0") +
    geom_point(aes(fill = tier), shape = 21, size = 3, stroke = 0.9, colour = "#257de0") +
    scale_fill_manual(values = setNames(c("#257de0", "white"), tiers), name = NULL) +
    facet_wrap(~ panel, scales = "free_x") +
    labs(title = sprintf("%s: features with q < 0.25 (MaAsLin 3)", variable), subtitle = model_txt, x = "Coefficient (+/- 1 SE)", y = NULL,
         caption = "abundance: log2 fold change; prevalence: log odds. Numeric variables are standardized (per SD).") +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_line(colour = "#efefef"), legend.position = "top",
          strip.background = element_rect(fill = "#efefef", colour = NA), plot.caption = element_text(colour = "#666666"))
}
ggsave(opt$svg, plot = p, width = opt$width, height = opt$height)
