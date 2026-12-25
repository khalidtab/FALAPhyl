#!/usr/local/bin/Rscript --vanilla
# Batch effects.
#   -t diagnose: how strongly the batch column goes with each group column (contingency table, Fisher's exact or
#                chi-square test, Cramer's V; CONFOUNDED when V > 0.5) and how much of each distance it explains
#                (adonis2: batch alone, and group + batch by margin), with a PCoA coloured by batch. With -c TRUE it
#                also says what the correction (rule batch_correct_, which runs after it) will do.
#   -t correct:  MMUPHin::adjust_batch on the counts, keeping the group columns as covariates.
set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(if (length(here)) dirname(normalizePath(here)) else ".", "model_utils.R"))

option_list = list(
  make_option(c("-t", "--task"), type="character", default=NULL, help="diagnose | correct"),
  make_option(c("-i", "--input"), type="character", default=NULL, help="diagnose: comma-separated distance matrices (rule beta_div); correct: feature table tsv (features x samples)"),
  make_option(c("-d", "--distances"), type="character", default=NULL, help="diagnose: comma-separated distance names, in the order of -i"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file"),
  make_option(c("-b", "--batch"), type="character", default=NULL, help="Batch column of the mapping file (config key batch: column)"),
  make_option(c("-g", "--group"), type="character", default=NULL, help="Comma-separated group columns (config key group)"),
  make_option(c("-c", "--correct"), type="logical", default=FALSE, help="diagnose: batch correction is on, so say what it will do (a warning for a CONFOUNDED group or a batch it cannot correct) [default %default]"),
  make_option(c("-p", "--permutations"), type="integer", default=999, help="diagnose: adonis2 permutations [default %default]"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="diagnose: diagnostics tsv; correct: corrected counts tsv"),
  make_option(c("-s", "--svg"), type="character", default=NULL, help="diagnose: comma-separated PCoA plots (svg), in the order of -i"),
  make_option(c("-a", "--mapping_out"), type="character", default=NULL, help="correct: mapping file of the corrected table"),
  make_option(c("-x", "--width"), type="double", default=8, help="SVG width"),
  make_option(c("-y", "--height"), type="double", default=6, help="SVG height")
)
opt = parse_args(OptionParser(option_list=option_list))
if (is.null(opt$task) || !opt$task %in% c("diagnose", "correct")) stop("-t must be diagnose or correct.", call.=FALSE)
if (is.null(opt$input) || is.null(opt$mapping) || is.null(opt$output)) stop("-i, -m and -o are required.", call.=FALSE)

split_arg = function(x) { x = trimws(strsplit(if (is.null(x)) "" else x, ",", fixed = TRUE)[[1]]); x[nzchar(x)] }
bt = function(v) paste0("`", v, "`")   # mapping columns as formula terms
key = function(v) if (v == batch) "batch: column" else "group"

batch = trimws(if (is.null(opt$batch)) "" else opt$batch)
groups = split_arg(opt$group)
if (!nzchar(batch)) stop("No batch column given (config key batch: column).", call.=FALSE)
if (!length(groups)) stop("No group column given (config key group).", call.=FALSE)
if (batch %in% groups) stop("The batch column '", batch, "' is also a group column (config keys batch: column and group).", call.=FALSE)
map = read_mapping(opt$mapping, text = batch)   # as numbers, batches 1.1 and 1.10 would be one batch
for (v in c(batch, groups)) if (!v %in% colnames(map))
  stop("Column '", v, "' is not in the mapping file (config key ", key(v), ").", call.=FALSE)

# Complete cases of `vars` among `ids`, as factors; each needs at least two values
prepare = function(ids, vars) {
  mod = prepare_model(map, ids, paste(bt(vars), collapse = " + "), key = "batch")
  for (v in vars) {
    mod$map[[v]] = droplevels(factor(mod$map[[v]]))
    if (nlevels(mod$map[[v]]) < 2) stop("Column '", v, "' (config key ", key(v), ") has fewer than two values in the samples used.", call.=FALSE)
  }
  mod
}

# group x batch table: Fisher's exact test when an expected count is below 5, else Pearson's chi-square; Cramer's V
association = function(g, b) {
  tb = table(g, b)
  n = sum(tb)
  E = outer(rowSums(tb), colSums(tb)) / n
  v = sqrt(sum((tb - E)^2 / E) / (n * (min(dim(tb)) - 1)))
  if (any(E < 5)) {   # a table too large for the exact algorithm fails fast with the default workspace: Monte Carlo p instead
    ft = tryCatch(list(p = fisher.test(tb)$p.value, test = "Fisher's exact"),
                  error = function(e) list(p = fisher.test(tb, simulate.p.value = TRUE, B = 1e5)$p.value, test = "Fisher's exact (Monte Carlo, B = 100000)"))
    res = data.frame(test = ft$test, statistic = NA, df = NA, p = ft$p)
  } else {
    ct = chisq.test(tb, correct = FALSE)
    res = data.frame(test = "chi-square", statistic = unname(ct$statistic), df = unname(ct$parameter), p = ct$p.value)
  }
  list(table = tb, v = v, row = cbind(res, cramers_v = v, flag = if (v > 0.5) "CONFOUNDED" else "none"))
}

confounded_warning = function(g, v)
  sprintf("%s is CONFOUNDED with %s (Cramer's V = %.2f > 0.5); the batch correction may also remove part of the %s differences (the corrected table is still written).", g, batch, v, g)

# Batches of one sample among the samples that are corrected (mod: prepare())
single_warnings = function(mod) {
  b = mod$map[[batch]]; one = names(which(table(b) == 1))
  sprintf("Batch %s has one sample (%s). The correction cannot tell what comes from the batch from what comes from the sample, so the corrected counts of this sample are not reliable. To leave the sample out, empty its cell in the column '%s' of the mapping file.",
          one, mod$ids[match(one, b)], batch)
}

# The group columns as MMUPHin covariates. MMUPHin needs `~ batch + covariates` to have full rank, and it reports any rank
# deficit as "Covariates and batch are confounded!", even one among the group columns alone (every Env 'sink' sample is a
# SourceSink 'sink'). So the covariates are the linearly independent columns of the groups' design, built the way MMUPHin
# builds it (main effects, treatment contrasts): a column that the columns before it determine adds nothing and is left
# out, which loses no group difference. Only a batch that coincides with group differences stops the correction, whatever
# Cramer's V is. meta: complete cases, as factors. Returns list(cov = covariate columns, notes) or list(error).
correction_plan = function(meta) {
  design = function(vars) model.matrix(as.formula(paste("~ 1 +", paste(bt(vars), collapse = " + "))), meta)
  full_rank = function(X) qr(X)$rank == ncol(X)
  X = design(groups)
  q = qr(X)
  keep = sort(q$pivot[seq_len(q$rank)])   # qr() moves each column that the ones before it determine to the end
  term = attr(X, "assign")
  notes = character()
  for (k in seq_along(groups)[-1]) {
    kept = sum(term[keep] == k)
    if (kept < sum(term == k))
      notes = c(notes, sprintf("%s is %sdetermined by %s, so %s (none of its differences is lost).", groups[k],
                               if (kept) "partly " else "", paste(groups[seq_len(k - 1)], collapse = " and "),
                               if (kept) "only part of it is added as a covariate" else "it adds no covariate to the batch correction"))
  }
  cov = X[, setdiff(keep, 1), drop = FALSE]   # the batch columns stand in for the intercept
  if (!full_rank(cbind(model.matrix(~ b, data.frame(b = meta[[batch]])), cov))) {
    who = groups[vapply(groups, function(g) !full_rank(design(c(batch, g))), logical(1))]
    if (!length(who)) who = groups            # only the group columns taken together
    return(list(error = sprintf("MMUPHin cannot correct: %s and %s are completely confounded (some group differences are exactly batch differences, so the two cannot be separated); no corrected table will be written. Set batch: correct to false.",
                                paste(who, collapse = ", "), batch)))
  }
  list(cov = cov, notes = notes)
}

# An adonis2 table as rows of the output. A term with 0 Df adds nothing to the other term: it gets NA, where vegan prints
# rounding errors (R2 7e-16, F Inf).
tidy_adonis = function(fit, g, dist, model) {
  fit = as.data.frame(fit)
  fit[fit$Df == 0, names(fit) != "Df"] = NA
  data.frame(group = g, distance = dist, model = model, term = gsub("`", "", rownames(fit)), fit, check.names = FALSE, row.names = NULL)
}
# Why the terms `none` (the group, the batch or both) have 0 Df by margin
aliased_note = function(g, none)
  sprintf("# Note: %s and %s are confounded: %s (0 Df by margin, no test).", g, batch,
          if (length(none) == 2) sprintf("every level of %s has a batch of its own, so neither adds anything to the other", g)
          else if (none == batch) sprintf("every level of %s is in one batch only, so %s adds nothing to %s", g, batch, g)
          else sprintf("every batch has one level of %s only, so %s adds nothing to %s", g, g, batch))

pcoa_plot = function(Dm, meta, g, dist, res, file) {
  pc = cmdscale(as.dist(Dm), k = 2, eig = TRUE)
  pct = 100 * pc$eig[1:2] / sum(pc$eig[pc$eig > 0])
  df = data.frame(PCoA1 = pc$points[, 1], PCoA2 = pc$points[, 2], batch = meta[[batch]], group = meta[[g]])
  big = names(which(table(df$batch) >= 4))    # an ellipse needs a few points
  stat = function(model, term) {
    r = res[res$model == model & res$term == term, ]
    if (r$Df == 0) sprintf("no test (confounded with %s)", setdiff(c(g, batch), term)) else sprintf("R2 = %.3f (p = %s)", r$R2, format(r[["Pr(>F)"]], digits = 2))
  }
  both = paste(g, "+", batch)
  sub = sprintf("adonis2, %s alone: %s\n%s by margin: %s %s, %s %s", batch, stat(batch, batch), both, g, stat(both, g), batch, stat(both, batch))
  shaped = nlevels(df$group) <= 6              # the default shape palette has 6 shapes
  p = ggplot(df, aes(PCoA1, PCoA2, colour = batch)) +
    list(if (length(big)) stat_ellipse(data = df[df$batch %in% big, ], aes(group = batch), type = "t", linetype = 2, show.legend = FALSE)) +
    geom_point(if (shaped) aes(shape = group), size = 2.5) +
    labs(title = sprintf("PCoA (%s) coloured by %s", dist, batch), subtitle = sub,
         x = sprintf("PCoA1 (%.1f%%)", pct[1]), y = sprintf("PCoA2 (%.1f%%)", pct[2]), colour = batch) +
    guides(colour = guide_legend(order = 1)) +
    theme_bw()
  if (shaped) p = p + labs(shape = g) + guides(shape = guide_legend(order = 2))
  ggsave(file, p, width = opt$width, height = opt$height)
}

diagnose = function() {
  suppressWarnings(suppressMessages(library(vegan)))
  suppressWarnings(suppressMessages(library(ggplot2)))
  files = split_arg(opt$input); dists = split_arg(opt$distances); svgs = split_arg(opt$svg)
  if (length(dists) != length(files) || length(svgs) != length(files)) stop("-i, -d and -s need one entry per distance.", call.=FALSE)
  D = lapply(files, read_matrix)
  ids = rownames(D[[1]])
  for (k in seq_along(D)) if (!setequal(rownames(D[[k]]), ids)) stop("Distance ", dists[k], " does not hold the same samples as ", dists[1], ".", call.=FALSE)

  header = sprintf("# Batch-effect diagnostics: batch column '%s'; group column(s): %s", batch, paste(groups, collapse = ", "))
  notes = c("# Association: Fisher's exact test when an expected count is below 5, else Pearson's chi-square without continuity correction; Cramer's V from the chi-square statistic; flag CONFOUNDED when V > 0.5.",
            sprintf("# adonis2, %d permutations: model '%s' is the batch alone; model '<group> + %s' tests each term by margin (adjusted for the other).", opt$permutations, batch, batch))
  warn = character(); tables = list(); assoc = list(); fits = list(); conf = numeric()
  for (g in groups) {
    mod = prepare(ids, c(g, batch))
    header = c(header, sub("^# ", paste0("# ", g, ": "), mod$header))
    a = association(mod$map[[g]], mod$map[[batch]])
    tables[[g]] = a$table
    assoc[[g]] = cbind(group = g, a$row)
    if (a$v > 0.5) conf[g] = a$v
    for (k in seq_along(D)) {
      Dk = as.dist(D[[k]][mod$ids, mod$ids])
      alone = adonis2(as.formula(paste("Dk ~", bt(batch))), data = mod$map, by = "terms", permutations = opt$permutations)
      both = adonis2(as.formula(paste("Dk ~", bt(g), "+", bt(batch))), data = mod$map, by = "margin", permutations = opt$permutations)
      res = rbind(tidy_adonis(alone, g, dists[k], batch), tidy_adonis(both, g, dists[k], paste(g, "+", batch)))
      fits[[length(fits) + 1]] = res
      if (g == groups[1]) pcoa_plot(D[[k]][mod$ids, mod$ids], mod$map, g, dists[k], res, svgs[k])
    }
    none = intersect(c(g, batch), res$term[res$Df == 0])   # the same for every distance
    if (length(none)) notes = c(notes, aliased_note(g, none))
  }
  if (isTRUE(opt$correct)) {   # what rule batch_correct_ (run after this, on the same feature table) will do
    plan = tryCatch({ used = prepare(ids, c(groups, batch)); c(correction_plan(used$map), list(single = single_warnings(used))) },
                    error = function(e) list(error = paste("The batch correction will stop:", conditionMessage(e))))
    if (!is.null(plan$error)) warn = plan$error else {
      if (length(plan$notes)) notes = c(notes, paste("# Note:", plan$notes))
      warn = c(vapply(names(conf), function(g) confounded_warning(g, conf[[g]]), "", USE.NAMES = FALSE), plan$single)
    }
  }

  out = function(x, con) write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE)
  con = file(opt$output, "w")
  writeLines(c(header, notes, if (length(warn)) paste("# WARNING:", warn)), con)
  for (g in groups) {
    tb = tables[[g]]
    ct = data.frame(rownames(tb), matrix(tb, nrow(tb), dimnames = dimnames(tb)), check.names = FALSE, row.names = NULL)
    names(ct)[1] = g
    writeLines(sprintf("## contingency: %s x %s", g, batch), con); out(ct, con)
  }
  writeLines("## association", con); out(do.call(rbind, assoc), con)
  writeLines("## adonis2", con); out(do.call(rbind, fits), con)
  close(con)
  for (w in warn) message("WARNING: ", w)
}

# `biom convert --to-tsv` layout: optional comment line(s), "#OTU ID" header, features x samples. The feature names are read
# as text: as numbers, 0001 would be 1.
read_features = function(f) {
  l = readLines(f, warn = FALSE); l = l[!grepl("^# ", l)]
  n = length(strsplit(l[1], "\t", fixed = TRUE)[[1]])
  as.matrix(read.delim(text = l, quote = "", comment.char = "", check.names = FALSE, row.names = 1, colClasses = c("character", rep(NA, n - 1))))
}

correct = function() {
  if (is.null(opt$mapping_out)) stop("-a is required for -t correct.", call.=FALSE)
  suppressWarnings(suppressMessages(library(MMUPHin)))
  X = read_features(opt$input)
  mod = prepare(colnames(X), c(groups, batch))
  if (any(!mod$keep)) message("WARNING: ", sub("^# ", "", mod$header), "; those samples are left out of the corrected table and its mapping file.")
  l = readLines(opt$mapping, warn = FALSE)   # the mapping lines of the corrected samples, copied unchanged, but in UTF-8
  for (i in which(!validUTF8(l))) {          # cell by cell, as read_mapping() does it: the other cells of a line can be in UTF-8
    cells = strsplit(paste0(l[i], "\tend"), "\t", fixed = TRUE, useBytes = TRUE)[[1]]; Encoding(cells) = "unknown"   # "end" keeps the empty cells before it
    l[i] = paste(utf8_text(cells[-length(cells)]), collapse = "\t")
  }
  rows = seq_along(l) > 1 & gsub('^"|"$', "", sub("\t.*$", "", l)) %in% mod$ids
  if (sum(rows) != length(mod$ids)) stop("The mapping file lines do not match the samples one to one (duplicated sample IDs?).", call.=FALSE)
  plan = correction_plan(mod$map)
  if (!is.null(plan$error)) stop(plan$error, call.=FALSE)
  for (n in plan$notes) message("Note: ", n)
  cov = plan$cov; colnames(cov) = paste0("covariate", seq_len(ncol(cov)))   # plain names for MMUPHin's design formula
  data = data.frame(batch = mod$map[[batch]], cov, row.names = mod$ids)
  fit = tryCatch(adjust_batch(feature_abd = X[, mod$ids, drop = FALSE], batch = "batch", covariates = colnames(cov), data = data,
                              control = list(verbose = FALSE, diagnostic_plot = NULL)),
                 error = function(e) stop("MMUPHin::adjust_batch failed (config key batch: correct): ", conditionMessage(e), call.=FALSE))
  for (g in groups) {   # after a successful fit: a batch MMUPHin cannot correct stops above instead
    a = association(mod$map[[g]], mod$map[[batch]])
    if (a$v > 0.5) message("WARNING: ", confounded_warning(g, a$v))
  }
  for (w in single_warnings(mod)) message("WARNING: ", w)
  Y = fit$feature_abd_adj
  if (all(Y == round(Y))) storage.mode(Y) = "integer"   # counts stay counts, written without scientific notation
  write.table(data.frame(`#OTU ID` = rownames(Y), Y, check.names = FALSE), opt$output, sep = "\t", quote = FALSE, row.names = FALSE)
  writeLines(l[seq_along(l) == 1 | startsWith(l, "#") | rows], opt$mapping_out)
}

if (opt$task == "diagnose") diagnose() else correct()
