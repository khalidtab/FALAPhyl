#!/usr/local/bin/Rscript --vanilla
# Composition of the samples grouped by one mapping column: stacked bars per sample and of the group means,
# a heatmap of the top taxa, the core taxa of each group level (tsv) and an UpSet plot of the core sets.
# Taxa are read from "k__...; p__...; c__...; o__...; f__...; g__..." feature IDs at the chosen level and told apart by
# their lineage, not by their name alone; counts are summed per taxon before the top taxa are chosen.
set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))
suppressWarnings(suppressMessages(library(grid)))
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(svglite)))
suppressWarnings(suppressPackageStartupMessages(library(ComplexHeatmap)))

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="Feature table (tsv, features x samples, from rule filter_biom)"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file; the first column is the sample ID"),
  make_option(c("-g", "--group"), type="character", default=NULL, help="Mapping column to group the samples by (config key group)"),
  make_option(c("-l", "--level"), type="character", default="genus", help="feature | phylum | class | order | family | genus [default %default]"),
  make_option(c("-n", "--top_n"), type="double", default=15, help="Taxa shown in the stacked plots and the heatmap, at most 16; the rest are summed into Other [default %default]"),
  make_option(c("-p", "--prevalence"), type="double", default=0.8, help="Core: minimum fraction of the samples of a group level in which a taxon is detected [default %default]"),
  make_option(c("-d", "--detection"), type="double", default=0.001, help="Core: a taxon is detected in a sample when its relative abundance is above this value [default %default]"),
  make_option("--stacked", type="character", default=NULL, help="Output: stacked bars per sample, faceted by group level (svg)"),
  make_option("--stacked_mean", type="character", default=NULL, help="Output: stacked bars of the group-level means (svg)"),
  make_option("--heatmap", type="character", default=NULL, help="Output: heatmap of the top taxa (svg)"),
  make_option("--upset", type="character", default=NULL, help="Output: UpSet plot of the core taxa of the group levels (svg)"),
  make_option("--core", type="character", default=NULL, help="Output: core taxa of each group level (tsv)"),
  make_option("--stacked_table", type="character", default=NULL, help="Output: the data of the stacked plot per sample (tsv)"),
  make_option(c("-x", "--width"), type="double", default=16, help="Plot width in inches [default %default]"),
  make_option(c("-y", "--height"), type="double", default=8, help="Plot height in inches [default %default]")
)
opt = parse_args(OptionParser(option_list=option_list))
die = function(...) stop(paste0(...), call.=FALSE)

outputs = c("stacked", "stacked_mean", "heatmap", "upset", "core", "stacked_table")
if (is.null(opt$input) || is.null(opt$mapping) || is.null(opt$group) || any(vapply(opt[outputs], is.null, logical(1))))
  die("-i, -m, -g and the outputs --", paste(outputs, collapse=", --"), " are required.")

# Categorical fills, in fixed order: 16 hues, every adjacent pair checked for colour-vision-deficiency separation.
# Unassigned and Other are neutral greys, as they are not taxa.
PALETTE = c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647",
            "#a4055f", "#855900", "#583ac3", "#076f14", "#0659ac", "#953b02", "#08856b", "#ac011b")
GREYS = c(Unassigned = "#666666", Other = "#c2c2c2")
LEVELS = c("feature", "phylum", "class", "order", "family", "genus")
PREFIX = c(phylum = "p", class = "c", order = "o", family = "f", genus = "g")

level = opt$level
top_n = opt$top_n
if (!level %in% LEVELS) die("taxonomic_level must be one of ", paste(LEVELS, collapse=", "), " (config key composition: taxonomic_level), got '", level, "'.")
if (is.na(top_n) || top_n %% 1 != 0 || top_n < 1 || top_n > length(PALETTE))
  die("top_n must be a whole number from 1 to ", length(PALETTE), " (config key composition: top_n), got '", opt$top_n, "'.")
if (is.na(opt$prevalence) || opt$prevalence <= 0 || opt$prevalence > 1)
  die("core_prevalence must be above 0 and at most 1 (config key composition: core_prevalence), got '", opt$prevalence, "'.")
if (is.na(opt$detection) || opt$detection < 0 || opt$detection >= 1)
  die("core_detection must be at least 0 and below 1 (config key composition: core_detection), got '", opt$detection, "'.")

# ---- inputs -------------------------------------------------------------------------------------
# `biom convert --to-tsv` layout: optional "# ..." comment line, "#OTU ID" header, features x samples. The feature names are
# read as text: as numbers, 0001 would be 1.
read_features = function(f) {
  l = readLines(f, warn=FALSE)
  l = l[!grepl("^# ", l)]
  n = length(strsplit(l[1], "\t", fixed=TRUE)[[1]])
  tab = read.delim(text=l, quote="", comment.char="", check.names=FALSE, row.names=1, colClasses=c("character", rep(NA, n - 1)))
  bad = names(tab)[!vapply(tab, is.numeric, logical(1))]
  if (length(bad)) die("The feature table must hold counts only; column(s) ", paste(head(bad, 5), collapse=", "), " are not numeric.")
  as.matrix(tab)
}
counts = read_features(opt$input)
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(if (length(here)) dirname(normalizePath(here)) else ".", "model_utils.R"))   # mapping_utf8()
map = mapping_utf8(read.delim(opt$mapping, check.names=FALSE, colClasses="character", na.strings=c("NA", "")), opt$mapping)
group = opt$group
if (!group %in% colnames(map)) die("Column '", group, "' is not in the mapping file (config key group).")

# Samples: in the mapping file, with a group value and with reads
dropped = function(n, why) if (n > 0) cat(sprintf("%d sample%s dropped: %s\n", n, if (n == 1) "" else "s", why))
grp = map[[group]][match(colnames(counts), map[[1]])]
in_map = colnames(counts) %in% map[[1]]
dropped(sum(!in_map), "not in the mapping file")
dropped(sum(in_map & is.na(grp)), paste("missing", group))
keep = !is.na(grp)
dropped(sum(keep & colSums(counts) == 0), "no reads")
keep = keep & colSums(counts) > 0
if (!any(keep)) die("No samples left to plot for ", group, ".")
counts = counts[, keep, drop=FALSE]
grp = grp[keep]
lv = unique(grp)
num = suppressWarnings(as.numeric(lv))
b = lv; Encoding(b) = "bytes"   # as text, R's radix sort stops at an accent in the first name
lv = if (!anyNA(num)) lv[order(num)] else lv[order(b, method="radix")]
grp = factor(grp, levels=lv)

# ---- taxonomy: taxa at `level`, told apart by their lineage ------------------------------------------
# A taxon is its lineage of named ranks from the top down to `level` ("k__Bacteria; ...; f__Family1; g__Genus1"), so taxa
# that share a name in different lineages (SILVA's g__uncultured under many families) are not merged, as in QIIME 2's
# taxa collapse. A feature without a name at `level` (no taxonomy string, no such rank, or an empty one such as "g__")
# is counted as Unassigned.
ids = rownames(counts)
has_tax = grepl("(^|[;|])[[:space:]]*[a-z]__", ids)
if (level != "feature" && !any(has_tax)) {
  message("WARNING: no feature ID carries a taxonomy string (k__...; p__...; ...; g__...), so taxonomic_level ", level,
          " cannot be used; using the feature IDs instead (config key composition: taxonomic_level).")
  level = "feature"
}
lineage = function(id, prefix) {   # the named ranks down to and including `prefix`, as "k__A; p__B; ..."; "" if none there
  parts = trimws(strsplit(id, "[;|]")[[1]])
  parts = parts[grepl("^[a-z]__", parts)]
  parts = paste0(substr(parts, 1, 3), trimws(substring(parts, 4)))   # "g__ X" and "g__X" alike
  at = match(paste0(prefix, "__"), substr(parts, 1, 3))
  if (is.na(at) || nchar(parts[at]) == 3) return("")
  parts = parts[seq_len(at)]
  paste(parts[nchar(parts) > 3], collapse="; ")   # ranks without a name (an empty "f__") are left out
}
# Shown name of each lineage: its name at `level`. A name shared by several lineages (or that reads as Unassigned or
# Other) gets, for each of them, the fewest parent ranks that tell it apart from the others, e.g. "uncultured
# (f__Family1)", or "uncultured (o__Order3; f__uncultured)" where the parents share a name too.
taxon_labels = function(lineages) {
  parts = strsplit(lineages, "; ", fixed=TRUE)
  name = vapply(parts, function(p) substring(p[length(p)], 4), character(1))
  up = lapply(parts, function(p) rev(head(p, -1)))   # parent ranks, nearest first
  label = name
  clash = unique(name[duplicated(name) | name %in% names(GREYS)])
  for (nm in clash) {
    i = which(name == nm)
    depth = max(lengths(up[i]), 1)
    # parents[r, d]: the d nearest parent ranks of lineage r, top-down ("o__X; f__Y")
    parents = matrix(vapply(seq_len(depth), function(d) vapply(up[i], function(u) paste(rev(head(u, d)), collapse="; "), character(1)),
                            character(length(i))), nrow=length(i))
    for (r in seq_along(i)) {
      d = 1
      while (d < depth && sum(parents[, d] == parents[r, d]) > 1) d = d + 1
      label[i[r]] = if (parents[r, d] == "") nm else sprintf("%s (%s)", nm, parents[r, d])
    }
  }
  bad = label %in% c(label[duplicated(label)], names(GREYS))   # never in practice; the whole lineage is unique
  label[bad] = lineages[bad]
  dup = unique(name[duplicated(name)])
  attr(label, "shared") = vapply(dup, function(nm) sum(name == nm), integer(1))   # for the log
  label
}
if (level == "feature") {
  taxon = ids
} else {
  taxon = vapply(ids, lineage, character(1), prefix=PREFIX[[level]], USE.NAMES=FALSE)
  taxon[!has_tax | taxon == ""] = "Unassigned"
}
agg = rowsum(counts, taxon)                      # counts summed per taxon, then made relative
shared = integer(0)
if (level != "feature") {
  lin = rownames(agg) != "Unassigned"
  lab = taxon_labels(rownames(agg)[lin])
  rownames(agg)[lin] = lab
  shared = attr(lab, "shared")
}
rel = sweep(agg, 2, colSums(agg), "/")
cat(sprintf("%d samples in %d level%s of %s: %s\n", ncol(rel), nlevels(grp), if (nlevels(grp) == 1) "" else "s", group,
            paste(sprintf("%s (%d)", lv, as.vector(table(grp))), collapse=", ")))
cat(sprintf("%d features -> %d taxa at %s level", nrow(counts), nrow(rel), level),
    if (level != "feature" && any(taxon == "Unassigned")) sprintf(" (%d features counted as Unassigned)", sum(taxon == "Unassigned")), "\n", sep="")
if (length(shared))
  cat("Names shared by taxa of different lineages, shown with their parent ranks:",
      paste(sprintf("%s (%d taxa)", names(shared), shared), collapse=", "), "\n")

# ---- top taxa: highest mean relative abundance; the rest summed into Other -------------------------
mean_rel = rowMeans(rel)
ranked = names(mean_rel)[order(-mean_rel, names(mean_rel), method="radix")]
top = head(ranked, top_n)
shown_taxa = c(setdiff(top, "Unassigned"), intersect("Unassigned", top))   # Unassigned and Other drawn last
shown = rel[shown_taxa, , drop=FALSE]
if (length(ranked) > top_n) shown = rbind(shown, Other=colSums(rel[setdiff(ranked, top), , drop=FALSE]))
taxa = rownames(shown)
named = setdiff(taxa, names(GREYS))
fills = c(setNames(PALETTE[seq_along(named)], named), GREYS)[taxa]
cat("Shown:", paste(taxa, collapse=", "), "\n")

# Samples ordered within each group by the most abundant named taxon, so the stacks read as a gradient
lead = named[1]
sample_order = if (is.na(lead)) colnames(shown) else colnames(shown)[order(-shown[lead, ], colnames(shown), method="radix")]
sample_order = sample_order[order(grp[match(sample_order, colnames(shown))])]
n_lv = as.vector(table(grp))
lv_label = setNames(sprintf("%s (n = %d)", lv, n_lv), lv)

st = data.frame(sample=rep(sample_order, each=length(taxa)),
                group=rep(as.character(grp[match(sample_order, colnames(shown))]), each=length(taxa)),
                taxon=rep(taxa, times=length(sample_order)),
                relative_abundance=as.vector(shown[, sample_order, drop=FALSE]))

# ---- core: prevalence = fraction of a level's samples with relative abundance > detection ----------
core = do.call(rbind, lapply(lv, function(l) {
  r = rel[, grp == l, drop=FALSE]
  prev = rowMeans(r > opt$detection)
  ab = rowMeans(r)
  k = names(prev)[prev >= opt$prevalence]
  k = k[order(-prev[k], -ab[k], k, method="radix")]
  data.frame(group=rep(l, length(k)), taxon=k, prevalence=unname(prev[k]), mean_relative_abundance=unname(ab[k]),
             n_samples=rep(sum(grp == l), length(k)))
}))
cat("Core taxa per level:", paste(sprintf("%s %d", lv, vapply(lv, function(l) sum(core$group == l), integer(1))), collapse=", "), "\n")

# ---- outputs ------------------------------------------------------------------------------------
for (f in unlist(opt[outputs])) dir.create(dirname(f), recursive=TRUE, showWarnings=FALSE)
write.table(st, opt$stacked_table, sep="\t", quote=FALSE, row.names=FALSE)
write.table(core, opt$core, sep="\t", quote=FALSE, row.names=FALSE)

save_svg = function(file, plot_fun) {
  # svglite converts the path to UTF-8; under a C locale that turns the en dash of the output names into "<e2><80><93>".
  # The bytes from the command line already are UTF-8, so declare them as such.
  Encoding(file) = "UTF-8"
  svglite(file, width=opt$width, height=opt$height)
  on.exit(invisible(dev.off()))
  plot_fun()
}
pct_axis = function(x) paste0(round(100 * x), "%")
pct_text = function(x) paste0(format(100 * x, drop0trailing=TRUE), "%")
level_title = paste0(toupper(substring(level, 1, 1)), substring(level, 2))
other_note = if ("Other" %in% taxa) sprintf("; the other %d taxa are summed into Other", length(ranked) - top_n) else ""
theme_comp = theme_minimal(base_size=11) +
  theme(panel.grid.major.x=element_blank(), panel.grid.minor=element_blank(), legend.key.size=unit(4, "mm"))
fill_scale = scale_fill_manual(values=fills, breaks=taxa, name=level_title)

st$sample = factor(st$sample, levels=sample_order)
st$taxon = factor(st$taxon, levels=taxa)
st$group = factor(st$group, levels=lv)
p = ggplot(st, aes(x=sample, y=relative_abundance, fill=taxon)) +
  geom_col(width=0.9, colour="white", linewidth=0.1, position=position_stack(reverse=TRUE)) +
  facet_grid(. ~ group, scales="free_x", space="free_x", labeller=as_labeller(lv_label)) +
  fill_scale + scale_y_continuous(labels=pct_axis, expand=expansion(mult=c(0, 0.01))) +
  labs(x=NULL, y="Relative abundance", title=sprintf("Composition at %s level, by %s", level, group),
       subtitle=sprintf("Top %d taxa by mean relative abundance%s", length(top), other_note)) +
  theme_comp +
  theme(axis.text.x=if (nlevels(st$sample) <= 100) element_text(angle=90, vjust=0.5, hjust=1, size=6) else element_blank())
save_svg(opt$stacked, function() print(p))

means = data.frame(group=factor(rep(lv, each=length(taxa)), levels=lv), taxon=factor(rep(taxa, times=length(lv)), levels=taxa),
                   relative_abundance=as.vector(vapply(lv, function(l) rowMeans(shown[, grp == l, drop=FALSE]), numeric(length(taxa)))))
p = ggplot(means, aes(x=group, y=relative_abundance, fill=taxon)) +
  geom_col(width=0.7, colour="white", linewidth=0.2, position=position_stack(reverse=TRUE)) +
  fill_scale + scale_x_discrete(labels=lv_label) + scale_y_continuous(labels=pct_axis, expand=expansion(mult=c(0, 0.01))) +
  labs(x=group, y="Mean relative abundance", title=sprintf("Mean composition at %s level, by %s", level, group),
       subtitle=sprintf("Top %d taxa by mean relative abundance%s", length(top), other_note)) +
  theme_comp
save_svg(opt$stacked_mean, function() print(p))

# Heatmap: top taxa (no Other) x samples, colour on a log10 scale of the percentage (values below 0.01% share the lightest step)
pct = 100 * shown[setdiff(taxa, "Other"), , drop=FALSE]
hm = Heatmap(log10(pmax(pct, 0.01)), name="abundance",
             col=circlize::colorRamp2(-2:2, c("#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e")),
             column_split=grp, cluster_column_slices=FALSE, cluster_columns=ncol(pct) > 1, cluster_rows=FALSE,
             show_column_dend=FALSE, column_title_gp=gpar(fontsize=10),
             show_column_names=ncol(pct) <= 100, column_names_gp=gpar(fontsize=6), row_names_gp=gpar(fontsize=8),
             row_names_max_width=max_text_width(rownames(pct), gp=gpar(fontsize=8)),
             heatmap_legend_param=list(title="Relative\nabundance (%)", at=-2:2, labels=c("<=0.01", "0.1", "1", "10", "100")))
save_svg(opt$heatmap, function() draw(hm, column_title=sprintf("Top %d taxa at %s level, by %s (samples clustered within each level)",
                                                               nrow(pct), level, group)))

# UpSet plot of the core sets, one set per group level
core_rule = sprintf("relative abundance > %s in >= %s of the samples", pct_text(opt$detection), pct_text(opt$prevalence))
save_svg(opt$upset, function() {
  if (nrow(core) == 0) {
    grid.text(sprintf("No core taxa at %s level in any level of %s\n(%s)", level, group, core_rule))
  } else {
    m = make_comb_mat(lapply(setNames(lv, lv), function(l) core$taxon[core$group == l]))
    draw(UpSet(m, set_order=lv, comb_order=order(-comb_size(m)),
               top_annotation=upset_top_annotation(m, add_numbers=TRUE, numbers_rot=0),
               right_annotation=upset_right_annotation(m, add_numbers=TRUE)),
         column_title=sprintf("Core taxa at %s level shared between the levels of %s (%s)", level, group, core_rule),
         padding=unit(c(5.5, 17.5, 5.5, 5.5), "points"))  # 12 more on the left: the title of the bars lost its first letter
  }
})
cat("Done\n")
