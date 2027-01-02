#!/usr/local/bin/Rscript --vanilla
# NetCoMi association networks for the levels of a mapping column.
#   one level (-a):            the network of that level -> edge table (-e)
#   two levels (-a and -b):    both networks compared with netCompare -> text summary (-o) and plot (-s)
# The nodes are the -n most abundant features (mean relative abundance over all samples with a value in the column),
# so the networks of all levels share their nodes and every pair can be compared.
set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="Feature table (data/tsv/{sample}.tsv, features x samples)"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file (first column: sample ID)"),
  make_option(c("-g", "--group"), type="character", default=NULL, help="Mapping column whose levels get a network (config key group)"),
  make_option(c("-a", "--level"), type="character", default=NULL, help="Level whose network is built"),
  make_option(c("-b", "--level2"), type="character", default="", help="Second level: compare the networks of --level and --level2"),
  make_option(c("-t", "--method"), type="character", default="spieceasi", help="spieceasi | sparcc | spring | pearson [default %default]"),
  make_option(c("-n", "--top"), type="integer", default=50, help="Number of most abundant features used as nodes [default %default]"),
  make_option(c("-k", "--min-samples"), dest="min_samples", type="integer", default=10,
              help="Fewest samples with counts a level needs for a network [default %default]"),
  make_option(c("-u", "--subject"), type="character", default="",
              help="Mapping column with subject IDs (config key subjectID): pairs the permutation tests when the two levels are matched 1:1 on it"),
  make_option(c("-p", "--permutations"), type="integer", default=0, help="Permutations for the netCompare tests; 0 = no tests, 1000 for p-values that can survive the adjustment (slow) [default %default]"),
  make_option(c("-c", "--cores"), type="integer", default=1, help="Cores for the permutation tests [default %default]"),
  make_option(c("-e", "--edges"), type="character", default=NULL, help="Output edge table (one level)"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Output netCompare text file (two levels)"),
  make_option(c("-s", "--svg"), type="character", default=NULL, help="Output plot of both networks (two levels)"),
  make_option(c("-x", "--width"), type="double", default=16, help="Plot width in inches [default %default]"),
  make_option(c("-y", "--height"), type="double", default=8, help="Plot height in inches [default %default]")
)
opt = parse_args(OptionParser(option_list=option_list))

compare = nzchar(opt$level2)
if (is.null(opt$input) || is.null(opt$mapping) || is.null(opt$group) || is.null(opt$level))
  stop("-i, -m, -g and -a are required.", call.=FALSE)
if (compare && (is.null(opt$output) || is.null(opt$svg))) stop("Comparing two levels needs -o and -s.", call.=FALSE)
if (!compare && is.null(opt$edges)) stop("A single level needs -e.", call.=FALSE)
if (!opt$method %in% c("spieceasi", "sparcc", "spring", "pearson"))
  stop("Unknown method '", opt$method, "' (config key netcomi: method); use spieceasi, sparcc, spring or pearson.", call.=FALSE)
if (is.na(opt$top) || opt$top < 2) stop("top_features must be at least 2 (config key netcomi: top_features).", call.=FALSE)
# NetCoMi cannot run a single permutation (its permutation matrix collapses to a vector)
if (is.na(opt$permutations) || opt$permutations < 0 || opt$permutations == 1)
  stop("permutations must be 0 (no permutation tests) or at least 2 (config key netcomi: permutations).", call.=FALSE)
if (is.na(opt$min_samples) || opt$min_samples < 3) stop("min_samples must be at least 3 (config key netcomi: min_samples).", call.=FALSE)
min_samples = opt$min_samples   # fewest samples with counts a level needs for a network

# ---- mapping: the column, its levels and the subjects ------------------------------
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(if (length(here)) dirname(normalizePath(here)) else ".", "model_utils.R"))   # mapping_utf8(), trimmed_names()
map = read.delim(opt$mapping, check.names=FALSE, colClasses="character", na.strings=c("NA", ""))
not_utf8 = if (!all(validUTF8(c(colnames(map), unlist(map))))) " The file is not in UTF-8. Save it as UTF-8 in a text editor."   # one from Excel for Mac gets wrong letters below
map = mapping_utf8(map, opt$mapping)
group = opt$group
if (!group %in% colnames(map)) stop("Column '", group, "' is not in the mapping file (config key group).", not_utf8, call.=FALSE)
levels_wanted = c(opt$level, if (compare) opt$level2)
if (compare && opt$level == opt$level2) stop("The two levels must differ.", call.=FALSE)
for (l in levels_wanted)
  if (!l %in% map[[group]]) stop("'", l, "' is not a value of column '", group, "' in the mapping file (config key group).", not_utf8, call.=FALSE)
level_name = function(l) paste(group, "=", l)
subject_col = opt$subject
subject = NULL   # subject ID of each sample (names: sample IDs); NULL without a subject column
if (nzchar(subject_col)) {
  if (subject_col %in% colnames(map)) subject = setNames(trimmed_names(map[[subject_col]]), map[[1]])   # "p7" and "p7 " are one subject
  else if (opt$permutations > 0 && !is.null(not_utf8) && grepl("[^ -~]", subject_col, perl=TRUE))   # it can be there, with wrong letters: the tests would not be paired
    stop("Column '", subject_col, "' (config key subjectID) is not in the mapping file.", not_utf8, call.=FALSE)
  else if (compare) message("Column '", subject_col, "' (config key subjectID) is not in the mapping file: the permutation tests cannot be paired.")
}

# ---- feature table: samples x features, samples with a value in the column ----
# `biom convert --to-tsv` layout: comment line(s), "#OTU ID" header, features x samples. The feature names are read as
# text: as numbers, 0001 would be 1.
read_features = function(f) {
  l = readLines(f, warn=FALSE); l = l[!grepl("^# ", l)]
  n = length(strsplit(l[1], "\t", fixed=TRUE)[[1]])
  read.delim(text=l, quote="", comment.char="", check.names=FALSE, row.names=1, colClasses=c("character", rep(NA, n - 1)))
}
X = t(as.matrix(read_features(opt$input)))
value = setNames(map[[group]][match(rownames(X), map[[1]])], rownames(X))
n_missing = sum(is.na(value))
X = X[!is.na(value), , drop=FALSE]
if (any(rowSums(X) == 0)) message("Samples without counts are not used: ", paste(rownames(X)[rowSums(X) == 0], collapse=", "))
X = X[rowSums(X) > 0, , drop=FALSE]
value = value[rownames(X)]

# Nodes: the most abundant features, labelled by their last taxonomy rank (unique) in the summary and the plot
mean_rel = colMeans(X / rowSums(X))
mean_rel = mean_rel[mean_rel > 0]
n_top = min(opt$top, length(mean_rel))
if (n_top < opt$top) message("Only ", n_top, " features have counts; all of them are used as nodes.")
top = names(mean_rel)[order(-mean_rel, names(mean_rel))][seq_len(n_top)]
deepest_rank = function(id) {   # empty ranks such as "g__", "__" or "D_5__" are skipped
  ranks = trimws(strsplit(id, ";", fixed=TRUE)[[1]])
  ranks = ranks[nzchar(sub("^.*__", "", ranks))]
  if (length(ranks)) ranks[length(ranks)] else id
}
labels = make.unique(vapply(top, deepest_rank, "", USE.NAMES=FALSE))
id_of = setNames(top, labels)
X = X[, top, drop=FALSE]
colnames(X) = labels

# Samples of a level with counts in the nodes, ordered by subject when there is a subject column, so that a level's
# samples are in the same order in its own network and in every comparison (StARS subsamples by position), and two
# levels matched 1:1 on the subject are paired row by row.
usable = function(l) {
  s = rownames(X)[value == l & rowSums(X) > 0]
  if (!is.null(subject)) { b = subject[s]; Encoding(b) = "bytes"; s = s[order(b, method="radix", na.last=TRUE)] }   # as text, R's radix sort stops at an accent in the first name
  s
}
samples = lapply(setNames(levels_wanted, levels_wanted), usable)
n_samples = vapply(samples, length, integer(1))

# ---- NetCoMi settings per method ------------------------------------------------
# NetCoMi's "signed" dissimilarity, sqrt((1 - association) / 2), but an association below 1e-10 in absolute value
# (numerical noise, e.g. averaged neighbourhood-selection coefficients) is no edge. NetCoMi only drops exact zeros.
signed_diss = function(x) { d = sqrt(0.5 * (1 - x)); d[abs(x) < 1e-10] = Inf; diag(d) = 0; d }
# SPIEC-EASI: a fine path near lambda.max (the empty network). SpiecEasi's default path (20 values down to
# 0.001 lambda.max) is so coarse near lambda.max that StARS often picks lambda.max itself.
settings = switch(opt$method,
  spieceasi = list(measure="spieceasi", sparsMethod="none", dissFunc=signed_diss,
                   measurePar=list(method="mb", lambda.min.ratio=1e-2, nlambda=100, pulsar.params=list(seed=1234))),
  spring    = list(measure="spring", sparsMethod="none", dissFunc=signed_diss, measurePar=list(seed=1234)),
  sparcc    = list(measure="sparcc", sparsMethod="t-test", alpha=0.05, adjust="adaptBH"),
  pearson   = list(measure="pearson", zeroMethod="pseudo", zeroPar=list(pseudocount=0.5), normMethod="clr",
                   sparsMethod="t-test", alpha=0.05, adjust="adaptBH"))
description = switch(opt$method,
  spieceasi = paste("SPIEC-EASI (neighbourhood selection); StARS (stability threshold 0.05) picks the penalty from 100 values",
                    "between lambda.max and 0.01 lambda.max; associations below 1e-10 in absolute value are no edges"),
  spring    = paste("SPRING (semi-parametric rank-based partial correlations); StARS (stability threshold 0.1) picks the penalty",
                    "from 20 values between lambda.max and 0.01 lambda.max; associations below 1e-10 in absolute value are no edges"),
  sparcc    = "SparCC correlations; edges kept by t-test (adaptive BH, alpha 0.05)",
  pearson   = "Pearson correlation of CLR-transformed counts (pseudocount 0.5); edges kept by t-test (adaptive BH, alpha 0.05)")

netconstruct = function(counts, grp = NULL, match = NULL) {
  suppressWarnings(suppressMessages(library(NetCoMi)))
  args = c(list(data=counts, group=grp, matchDesign=match, verbose=1, seed=1234), settings)
  tryCatch(do.call(netConstruct, args), error = function(e)
    stop("NetCoMi (", opt$method, ") failed for ", paste(level_name(levels(grp) %||% opt$level), collapse=" vs "), ": ",
         conditionMessage(e), call.=FALSE))
}
# StARS (spieceasi, spring) picks the penalty from a path that starts at lambda.max, the empty network. A pick at
# either end of the path is not a stability selection, so that network is not reported.
stars_problem = function(out) {
  st = if (opt$method == "spieceasi") out$select$stars else if (opt$method == "spring") out$output$stars   # pulsar's StARS result
  if (is.null(st$opt.index)) return("")
  n = length(st$summary)   # one instability value per penalty of the path
  if (st$opt.index == 1)
    return(sprintf("StARS chose the largest penalty of the path (value 1 of %d, the empty network): the next smaller penalty already gave unstable edges", n))
  if (st$opt.index == n)
    return(sprintf("StARS chose the smallest penalty of the path (value %d of %d, the densest network): no penalty gave unstable edges, as happens with too few samples", n, n))
  ""
}
n_edges = function(el) if (is.null(el)) 0L else nrow(el)
too_few = function(l) sprintf("%s has %d samples with counts (at least %d are needed for a network; config key netcomi: min_samples)",
                              level_name(l), n_samples[[l]], min_samples)

# ---- one level: edge table ------------------------------------------------------
if (!compare) {
  l = opt$level
  edges = data.frame(feature1=character(), feature2=character(), association=numeric(), dissimilarity=numeric(), adjacency=numeric())
  if (n_samples[[l]] < min_samples) {
    message(too_few(l), "; the edge table is empty.")
  } else {
    net = netconstruct(X[samples[[l]], , drop=FALSE])
    problem = stars_problem(net$measureOut1)
    if (nzchar(problem)) {
      message(level_name(l), ": no reliable network (", n_samples[[l]], " samples, ", opt$method, "): ", problem, ". The edge table is empty.")
    } else {
      el = net$edgelist1
      if (n_edges(el) > 0)
        edges = data.frame(feature1=id_of[el$v1], feature2=id_of[el$v2], association=el$asso, dissimilarity=el$diss, adjacency=el$adja)
      message(level_name(l), ": ", nrow(edges), " edges among ", n_top, " nodes (", n_samples[[l]], " samples, ", opt$method, ").")
    }
  }
  write.table(edges, opt$edges, sep="\t", quote=FALSE, row.names=FALSE)
  quit(save="no")
}

# ---- two levels: netCompare and plot ---------------------------------------------
a = opt$level; b = opt$level2
names_ab = level_name(c(a, b))

# Permutation tests: paired when the two levels are matched 1:1 on the subject (labels swapped within subjects);
# otherwise the labels are shuffled freely, which assumes independent samples.
pairing = function(sa, sb) {
  if (is.null(subject))
    return(list(paired=FALSE, text=paste("they treat the samples as independent (different subjects in each level);",
      if (nzchar(subject_col)) sprintf("column '%s' (config key subjectID) is not in the mapping file, so this was not checked", subject_col)
      else "there is no subject column (config key subjectID) to check this")))
  ua = subject[sa]; ub = subject[sb]
  if (!anyNA(c(ua, ub)) && !anyDuplicated(ua) && !anyDuplicated(ub) && setequal(ua, ub))
    return(list(paired=TRUE, text=sprintf("paired by '%s': the group labels are swapped only within a subject (each of the %d subjects has one sample in each level)",
                                          subject_col, length(ua))))
  u = c(ua, ub); known = u[!is.na(u)]
  repeated = unique(known[duplicated(known)])
  no_id = if (anyNA(u)) sprintf("; %d samples have no value in '%s'", sum(is.na(u)), subject_col) else ""
  if (length(repeated))
    list(paired=FALSE, text=sprintf(paste("they treat the samples as independent, but %d subjects ('%s') have more than one sample in these two levels,",
                                          "so the p-values are not valid. A paired test needs one sample of each subject in each level%s"),
                                    length(repeated), subject_col, no_id))
  else list(paired=FALSE, text=sprintf("they treat the samples as independent: no subject ('%s') has more than one sample in these two levels%s", subject_col, no_id))
}
pair = pairing(samples[[a]], samples[[b]])
enough = all(n_samples[c(a, b)] >= min_samples)
n_perm = opt$permutations; exact = FALSE
if (n_perm > 0 && enough) {   # NetCoMi stops when fewer distinct label permutations exist than requested: run the exact test instead
  possible = if (pair$paired) 2^n_samples[[a]] else choose(n_samples[[a]] + n_samples[[b]], n_samples[[a]])
  if (n_perm >= possible) { n_perm = as.integer(possible); exact = TRUE }
}
perm_text = if (n_perm == 0) "none (permutations: 0)" else paste0(
  if (exact) sprintf(paste("exact test with all %d possible permutations of the group labels (permutations: %d asks for at least that many);",
                           "the smallest possible p-value is 1/%d = %s"), n_perm, opt$permutations, n_perm, signif(1 / n_perm, 2))
  else sprintf("%d permutations; the smallest possible p-value is 1/%d = %s", n_perm, n_perm + 1L, signif(1 / (n_perm + 1), 2)),
  "; ", pair$text)

header = c(
  sprintf("# NetCoMi network comparison: %s vs %s", names_ab[1], names_ab[2]),
  sprintf("# method: %s. %s", opt$method, description),
  sprintf("# nodes: the %d most abundant features (mean relative abundance over the %d samples with a value in '%s')", n_top, nrow(X), group),
  sprintf("# samples: %s: %d, %s: %d%s", names_ab[1], n_samples[[a]], names_ab[2], n_samples[[b]],
          if (n_missing > 0) sprintf(" (%d samples without a value in '%s' are not used)", n_missing, group) else ""),
  sprintf("# permutation tests: %s", perm_text),
  "# Putative hubs: nodes whose eigenvector centrality (in the largest connected component) is above the 95% quantile of their network; a statistical label, not evidence of a keystone role.")

open_svg = function() svglite::svglite(gsub("%", "%%", opt$svg, fixed=TRUE), width=opt$width, height=opt$height)   # a single % is a page number to svglite
placeholder_svg = function(note) {
  open_svg()
  par(mar=c(0, 0, 0, 0)); plot.new()
  text(0.5, 0.5, paste(c(paste(names_ab, collapse=" vs "), strwrap(note, 90)), collapse="\n"), cex=1.3)
  invisible(dev.off())
}
write_result = function(lines) {
  con = file(opt$output, "w"); writeLines(c(header, "", lines), con); close(con)
}

note = character()
if (!enough) {
  note = paste0("Network comparison not possible: ", paste(vapply(c(a, b)[n_samples[c(a, b)] < min_samples], too_few, ""), collapse="; "), ".")
} else {
  grp = factor(rep(c(a, b), n_samples[c(a, b)]), levels=c(a, b))
  net = netconstruct(X[c(samples[[a]], samples[[b]]), , drop=FALSE], grp, if (pair$paired) c(1, 1))
  problem = c(stars_problem(net$measureOut1), stars_problem(net$measureOut2))
  empty = c(n_edges(net$edgelist1), n_edges(net$edgelist2)) == 0
  if (any(nzchar(problem))) {
    note = paste0("Network comparison not possible: ",
                  paste(sprintf("the %s network of %s is not reliable: %s", opt$method, names_ab, problem)[nzchar(problem)], collapse="; "), ".")
  } else if (all(empty)) {
    note = "Network comparison not possible: neither network has edges."
  }
}
if (length(note)) {
  message(note)
  write_result(note)
  placeholder_svg(note)
  quit(save="no")
}

props = netAnalyze(net, gcmHeat=FALSE, verbose=0)   # defaults: fast greedy clusters, hubs = eigenvector centrality > 95% quantile
options(width=200)
if (any(empty)) {
  note = sprintf("Network comparison not possible: the network of %s has no edges.", names_ab[empty])
  body = c(note, "", capture.output(summary(props, groupNames=names_ab, showHubs=FALSE)))
} else {
  # bquote puts the values (not the option names) in the CALL line of the summary
  comp = tryCatch(eval(bquote(netCompare(props, permTest=.(n_perm > 0), nPerm=.(as.integer(n_perm)), cores=.(opt$cores),
                                         seed=1234, verbose=FALSE))),
                  error = function(e) stop("netCompare failed for ", names_ab[1], " vs ", names_ab[2], " with ", n_perm,
                                           " permutations (config key netcomi: permutations): ", conditionMessage(e), call.=FALSE))
  body = capture.output(summary(comp, groupNames=names_ab))
}
message(paste(c(note, sprintf("%s: %d edges; %s: %d edges.", names_ab[1], n_edges(net$edgelist1), names_ab[2], n_edges(net$edgelist2))), collapse="\n"))
body = sub("^hub taxa     ", "putative hubs", body)   # same width, keeps the Jaccard table aligned
hubs = list(props$hubs$hubs1, props$hubs$hubs2)
relabelled = labels[labels != top]
write_result(c(body, "",
  "______________________________", "Putative hubs",
  "- eigenvector centrality above the 95% quantile of the network; a statistical label, not evidence of a keystone role",
  "``````````````````````````````",
  sprintf("%s: %s", names_ab, vapply(hubs, function(h) if (length(h)) paste(sort(h), collapse=", ") else "(none)", "")),
  if (length(relabelled)) c("", "______________________________", "Node labels (label: feature ID)", "``````````````````````````````",
                            sprintf("%s: %s", relabelled, id_of[relabelled]))))

open_svg()
plot(props, sameLayout=TRUE, layoutGroup="union", rmSingles="inboth", nodeSize="mclr", groupNames=names_ab,
     highlightHubs=TRUE, hubBorderCol="black", labelScale=FALSE, cexLabels=0.9, mar=c(5, 3, 3, 3))
par(fig=c(0, 1, 0, 1), mar=c(0.5, 0, 0, 0), new=TRUE); plot.new()
legend("bottom", ncol=2, bty="n", cex=0.95,
       legend=c("putative hub (black border, bold label)", "node colour: cluster; node size: abundance (mclr)",
                "positive association", "negative association"),
       pch=c(21, NA, NA, NA), pt.cex=2, pt.lwd=2, col=c("black", NA, "#009900", "red"), lty=c(NA, NA, 1, 1), lwd=c(NA, NA, 3, 3))
invisible(dev.off())
