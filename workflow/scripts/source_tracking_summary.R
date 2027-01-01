#!/usr/local/bin/Rscript --vanilla
# Source tracking summary for one engine (FEAST or SourceTracker2). It combines the per-run long tables written by
# source_tracking_feast.R / source_tracking_st2.sh into:
#   proportions: one row per sink; the mean share of each source environment and Unknown over runs, then <source>_sd
#   loo: one row per source environment; the share its left-out samples get back (own_mean, own_sd over runs), the
#        number of its samples whose largest share among the source environments is their own (n_assigned_back;
#        Unknown aside), the mean share per source
#   stacked bar and heatmap plots of the sink proportions; a summary text that starts with the caveat line
#   with --compare_by: Wilcoxon rank-sum (2 groups) or Kruskal-Wallis (more) per source between sink groups, BH-adjusted
#   FEAST only: a warning in the summary and the plot captions when a few shallow samples hold COVERAGE below a quarter
#   of the median depth (feast_coverage_warning in source_tracking_utils.R)
set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))
suppressWarnings(suppressMessages(library(ggplot2)))
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
for (f in c("model_utils.R", "source_tracking_utils.R")) source(file.path(if (length(here)) dirname(normalizePath(here)) else ".", f))

option_list = list(
  make_option(c("-e", "--engine"), type="character", default="feast", help="feast | sourcetracker2 [default %default]"),
  make_option(c("-g", "--design"), type="character", default=NULL, help="Design file from source_tracking_design.R"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file (for --compare_by)"),
  make_option(c("-c", "--compare_by"), type="character", default="", help="Optional mapping column: compare the sink shares between its groups"),
  make_option(c("-r", "--depth"), type="integer", default=0, help="SourceTracker2 rarefaction depth, for the summary text"),
  make_option(c("-p", "--proportions"), type="character", default=NULL, help="Output: sink proportions (tsv)"),
  make_option(c("-l", "--loo"), type="character", default=NULL, help="Output: leave-one-out table (tsv)"),
  make_option(c("-s", "--summary"), type="character", default=NULL, help="Output: summary text"),
  make_option(c("-b", "--stacked"), type="character", default=NULL, help="Output: stacked bar plot (svg)"),
  make_option(c("-t", "--heatmap"), type="character", default=NULL, help="Output: heatmap (svg)"),
  make_option(c("-k", "--compare"), type="character", default=NULL, help="Output: compare_by tests (tsv); required with --compare_by"),
  make_option(c("-x", "--width"), type="double", default=8, help="SVG width"),
  make_option(c("-y", "--height"), type="double", default=6, help="SVG height")
)
parsed = parse_args(OptionParser(usage = "%prog [options] run_file ...", option_list=option_list), positional_arguments = c(1, Inf))
opt = parsed$options
for (o in c("design", "mapping", "proportions", "loo", "summary", "stacked", "heatmap"))
  if (is.null(opt[[o]])) stop("--", o, " is required.", call.=FALSE)
compare_by = if (is.na(opt$compare_by)) "" else opt$compare_by
if (nzchar(compare_by) && is.null(opt$compare)) stop("--compare is required with --compare_by.", call.=FALSE)
if (!opt$engine %in% c("feast", "sourcetracker2")) stop("--engine must be feast or sourcetracker2.", call.=FALSE)
label = c(feast = "FEAST", sourcetracker2 = "SourceTracker2")[[opt$engine]]
caveat = "Shared ASVs indicate similarity to a source, not transmission."

design = read_design(opt$design)
# FEAST only: a few shallow samples holding COVERAGE far below the median depth lower every sink's Unknown share
cov_warn = if (opt$engine == "feast") feast_coverage_warning(design) else ""
caption = if (nzchar(cov_warn)) sprintf("%s\nWARNING: COVERAGE is only %.0f reads, below a quarter of the median depth; see the summary.",
                                        caveat, min(design$depth)) else caveat
sinks = design$sample[design$SourceSink == "sink"]
src_samples = design$sample[design$SourceSink == "source"]
own = design[src_samples, "Env"]
envs = sort(unique(own))
srcs = c(envs, "Unknown")
raw = do.call(rbind, lapply(parsed$args, read.delim, quote = "", check.names = FALSE,
                            colClasses = c(analysis = "character", run = "integer", sample = "character", source = "character", proportion = "numeric")))
if (length(bad <- setdiff(raw$source, srcs))) stop("Unexpected sources in the run files: ", first_n(bad), call.=FALSE)

# samples x sources x runs; a source environment missing from a sink's source set contributes 0
shares = function(analysis, expected) {
  d = raw[raw$analysis == analysis, ]
  if (!nrow(d)) stop("No ", analysis, " runs among the input files.", call.=FALSE)
  runs = sort(unique(d$run))
  a = array(0, c(length(expected), length(srcs), length(runs)), dimnames = list(expected, srcs, runs))
  for (r in runs) {
    dr = d[d$run == r, ]
    if (length(m <- setdiff(expected, dr$sample))) stop(analysis, " run ", r, " has no result for ", first_n(m), call.=FALSE)
    if (length(m <- setdiff(dr$sample, expected))) stop(analysis, " run ", r, " has samples not in the design: ", first_n(m), call.=FALSE)
    a[cbind(match(dr$sample, expected), match(dr$source, srcs), match(r, runs))] = dr$proportion
  }
  total = apply(a, c(1, 3), sum)
  if (any(off <- abs(total - 1) > 1e-6 | is.na(total)))
    stop(analysis, " shares do not sum to 1 for ", first_n(unique(expected[row(total)[off]])), " (run ",
         first_n(unique(runs[col(total)[off]])), "); the engine output is not valid.", call.=FALSE)
  a
}
S = shares("sink", sinks)
L = shares("loo", src_samples)
runs = dimnames(S)[[3]]

# ---- sink proportions ---------------------------------------------------------------------------------------------
M = apply(S, c(1, 2), mean)
prop = data.frame(sample = sinks, M, setNames(as.data.frame(apply(S, c(1, 2), sd)), paste0(srcs, "_sd")), check.names = FALSE, row.names = NULL)
write.table(prop, opt$proportions, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# ---- leave-one-out ------------------------------------------------------------------------------------------------
own_idx = cbind(seq_along(src_samples), match(own, srcs))
own_run = do.call(cbind, lapply(dimnames(L)[[3]], function(r) tapply(L[, , r][own_idx], own, mean)))  # envs x runs
Lm = apply(L, c(1, 2), mean)
n = as.vector(table(own)[envs])
# Assigned back: the own environment has the largest run-mean share among the source environments. Unknown is left out
# of this (it has its own column): a sample poorly explained by its pooled environment is not a sign that two
# environments are alike, which is what this check is for.
back = Lm[own_idx] > 0 & Lm[own_idx] >= apply(Lm[, envs, drop = FALSE], 1, max)
loo = data.frame(env = envs, n = n, own_mean = rowMeans(own_run)[envs], own_sd = apply(own_run, 1, sd)[envs],
                 n_assigned_back = as.vector(tapply(back, own, sum)[envs]),
                 rowsum(Lm, own)[envs, , drop = FALSE] / n, check.names = FALSE, row.names = NULL)
write.table(loo, opt$loo, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# ---- compare_by ---------------------------------------------------------------------------------------------------
group = NULL
if (nzchar(compare_by)) {
  group = compare_groups(read_map(opt$mapping), compare_by, sinks)
  ok = !is.na(group)
  g = factor(group[ok])
  test = if (nlevels(g) == 2) "Wilcoxon rank-sum" else "Kruskal-Wallis"
  res = t(vapply(srcs, function(s) {
    x = M[ok, s]
    if (length(unique(x)) < 2) return(c(statistic = NA_real_, p.value = NA_real_))  # the same share in every sink
    tt = if (nlevels(g) == 2) wilcox.test(x ~ g, exact = !anyDuplicated(x) && length(x) < 50) else kruskal.test(x, g)
    c(statistic = unname(tt$statistic), p.value = tt$p.value)
  }, numeric(2)))
  medians = t(vapply(srcs, function(s) tapply(M[ok, s], g, median), numeric(nlevels(g))))
  cmp = data.frame(source = srcs, test = test, n = sum(ok), res, p.adj = p.adjust(res[, "p.value"], "BH"),
                   setNames(as.data.frame(medians), paste0("median_", levels(g))), check.names = FALSE, row.names = NULL)
  write.table(cmp, opt$compare, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

# ---- plots --------------------------------------------------------------------------------------------------------
pal = c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")
fill = setNames(c(if (length(envs) <= length(pal)) pal[seq_along(envs)] else grDevices::hcl.colors(length(envs), "Dark 3"), "grey70"), srcs)
long = data.frame(sample = factor(rep(sinks, length(srcs)), levels = sinks[order(M[, "Unknown"])]),
                  source = factor(rep(srcs, each = length(sinks)), levels = srcs), share = as.vector(M))
if (!is.null(group)) long$group = rep(ifelse(is.na(group), "missing", group), length(srcs))
title = sprintf("%s: mean share of each source per sink (%d run%s)", label, length(runs), if (length(runs) > 1) "s" else "")

stacked = ggplot(long, aes(x = sample, y = share, fill = source)) +
  geom_col(width = 0.9, position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = fill, name = "Source") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Sink", y = "Mean share", title = title, caption = caption) +
  theme_bw() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1), panel.grid.major.x = element_blank())
heatmap = ggplot(long, aes(x = source, y = sample, fill = share)) +
  geom_tile(colour = "white") +
  scale_fill_gradient(low = "white", high = "#08306B", limits = c(0, 1), oob = scales::squish, name = "Mean share") +
  labs(x = NULL, y = "Sink", title = title, caption = caption) +
  theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
if (!is.null(group)) {
  stacked = stacked + facet_grid(. ~ group, scales = "free_x", space = "free_x")
  heatmap = heatmap + facet_grid(group ~ ., scales = "free_y", space = "free_y")
}
ggsave(opt$stacked, stacked, width = opt$width, height = opt$height)
ggsave(opt$heatmap, heatmap, width = opt$width, height = opt$height)

# ---- summary text -------------------------------------------------------------------------------------------------
show = function(df) capture.output(print(format(df, digits = 3), row.names = FALSE))
per_run = apply(S, 3, colMeans)   # sources x runs: mean share across sinks in each run
rarefaction = if (opt$engine == "feast") {
  sprintf("# FEAST rarefied every sample to %.0f reads, the lowest depth among the samples (COVERAGE).", min(design$depth))
} else if (opt$depth == 0) {
  "# SourceTracker2 used all reads of each sink and of each collapsed source environment (rarefaction_depth: 0); in the leave-one-out check each source sample was the sink."
} else {
  sprintf("# SourceTracker2 rarefied each sink and each collapsed source environment to %d reads (rarefaction_depth); in the leave-one-out check each source sample was the sink.", opt$depth)
}
txt = c(paste("#", caveat),
        sprintf("# %s source tracking of %d sinks against %d source samples (%s).", label, length(sinks), length(src_samples),
                paste(sprintf("%s %d", envs, n), collapse = ", ")),
        sprintf("# Each sink was compared with %s; the leave-one-out check pools all source samples.",
                if (all(design$id == "all")) "all source samples" else "the source samples sharing its id_column value"),
        rarefaction,
        if (nzchar(cov_warn)) paste("#", strwrap(cov_warn, width = 116)),
        if (length(runs) > 1) sprintf("# %d runs (seeds %s): values are means over runs, with the SD over runs.", length(runs), paste(runs, collapse = ", "))
        else sprintf("# 1 run (seed %s): there is no SD over runs, so the sd columns are NA.", runs),
        "", "Mean share across sinks:",
        show(data.frame(source = srcs, mean = rowMeans(per_run), sd = apply(per_run, 1, sd))),
        "", "Leave-one-out: each source sample classified against the other source samples. own_mean: the share it gets from",
        "its own environment; n_assigned_back: samples whose largest share among the source environments is their own",
        "(Unknown aside). A low own_mean with a high Unknown means the samples are poorly explained by the other samples of",
        "their environment, not that two environments are alike:",
        show(loo[, c("env", "n", "own_mean", "own_sd", "n_assigned_back", "Unknown")]))
if (!is.null(group)) {
  by_warn = compare_warning(group, compare_by)
  txt = c(txt, "", sprintf("Sink shares by %s (%s, BH-adjusted; %d sinks):", compare_by, test, sum(ok)),
          if (nzchar(by_warn)) strwrap(by_warn, width = 116),
          show(cmp[, c("source", "statistic", "p.value", "p.adj")]))
}
writeLines(txt, opt$summary)
cat(txt, sep = "\n")
