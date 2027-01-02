#!/usr/local/bin/Rscript --vanilla
# SIAMCAT machine learning: a cross-validated classifier of case vs control samples from the feature table.
# Relative abundances -> abundance filter -> log.std -> data split (blocks stay in one fold) -> train -> predict -> evaluate.
# There is no supervised feature selection: the abundance filter and log.std use no label, and lasso/enet select
# features only while fitting on each training fold.
suppressWarnings(suppressMessages(library(optparse)))
suppressWarnings(suppressMessages(library(SIAMCAT)))

METHODS = c("lasso", "enet", "ridge", "randomForest")
ABUNDANCE_CUTOFF = 0.001  # filter.features(method = "abundance"): keep features whose maximum relative abundance reaches 0.1%
# Samples of each class that every training set must keep. glmnet stops when a subset of its internal 10-fold
# cross-validation has fewer than 2 of a class, which is likely with 3 in a training set. 4 still admits SIAMCAT's own
# minimum (6 per class) with 3 or more stratified folds.
MIN_TRAIN = 4

# Features with these names stand for reads without a match. SIAMCAT leaves them out (filter.features(), rm.unmapped = TRUE).
UNMAPPED = c("UNMAPPED", "-1", "X.1", "unmapped", "Unclassified", "Unassigned", "UNCLASSIFIED", "unclassified", "UNASSIGNED", "unassigned")

blank = function(x) if (is.null(x) || is.na(x)) "" else trimws(x)

# Names for the features inside SIAMCAT, one per feature. phyloseq takes the quotes out of a name and train.model() turns the
# symbols into dots, so two names that differ in a symbol only would become one and stop the run. The models take the
# features in the alphabetical order of their names, so the numbers keep the order that the names of the table would give.
# The names in UNMAPPED stay, because SIAMCAT finds these features by name.
plain_names = function(x) ifelse(x %in% UNMAPPED, x, sprintf("F%07d", order(order(make.names(x), method = "radix"))))

# Feature table, features x samples: the "biom convert --to-tsv" layout (comment line, "#OTU ID" header) or filter_biom's.
# The feature names are read as text: as numbers, 0001 would be 1.
read_features = function(f) {
  l = readLines(f, warn = FALSE)
  l = l[!grepl("^# ", l)]
  n = length(strsplit(l[1], "\t", fixed = TRUE)[[1]])
  as.matrix(read.delim(text = l, quote = "", comment.char = "", check.names = FALSE, row.names = 1, colClasses = c("character", rep(NA, n - 1))))
}

# Samples that enter the model: case or control in `label_col` and, with a block column, a block value.
# Stops with the config key on an unknown column or level. Returns the ids, their label (case or control name) and header lines.
select_samples = function(map, ids, label_col, case, control = "", block = "") {
  need_column = function(col, key) if (!nzchar(col) || !col %in% colnames(map))
    stop("Column '", col, "' is not in the mapping file (config key siamcat: ", key, ").", call. = FALSE)
  need_column(label_col, "label_column")
  if (nzchar(block)) need_column(block, "block_column")
  map = map[as.character(map$SampleID) %in% ids, , drop = FALSE]
  values = as.character(map[[label_col]])
  present = sort(unique(values[!is.na(values)]))
  need_level = function(lv, key) if (!lv %in% present)
    stop("Level '", lv, "' (config key siamcat: ", key, ") is not in column '", label_col, "', which has: ", paste(present, collapse = ", "), ".", call. = FALSE)
  need_level(case, "case")
  control = trimws(strsplit(control, ",", fixed = TRUE)[[1]])
  control = control[nzchar(control)]
  if (!length(control)) control = setdiff(present, case)   # "" = every other level
  for (lv in control) need_level(lv, "control")
  if (case %in% control) stop("Level '", case, "' (config key siamcat: control) is also the case.", call. = FALSE)
  if (!length(control)) stop("Column '", label_col, "' has no level other than the case '", case, "' (config key siamcat: control).", call. = FALSE)

  in_model = !is.na(values) & values %in% c(case, control)
  no_block = if (nzchar(block)) in_model & is.na(map[[block]]) else rep(FALSE, nrow(map))
  keep = in_model & !no_block
  control_name = paste(control, collapse = ",")
  label = setNames(ifelse(values[keep] == case, case, control_name), as.character(map$SampleID[keep]))
  header = sprintf("# %s = %s (case, n = %d) vs %s (control, n = %d)", label_col, case, sum(label == case), control_name, sum(label == control_name))
  if (any(!in_model)) header = c(header, sprintf("# %d left out: another or no value of %s", sum(!in_model), label_col))
  if (any(no_block)) header = c(header, sprintf("# %d dropped: missing %s", sum(no_block), block))
  list(ids = names(label), label = label, case = case, control = control_name, header = header)
}

blocked_by = function(block) if (nzchar(block)) "config keys siamcat: folds, block_column" else "config key siamcat: folds"

# Stop, naming the config keys, when the cross-validation design cannot work for the selected samples (SIAMCAT would stop
# with a bare stopifnot). SIAMCAT needs more than 5 samples per class. Without a block column its split is stratified, so
# every fold needs samples of each class (unless folds >= samples: leave-one-out). With one, whole blocks go to a fold at
# random, unstratified: no block may hold so much of a class that the training set of its fold keeps fewer than MIN_TRAIN
# of it (then no number of folds works), and there must be at least as many blocks as folds.
check_design = function(sel, blocks, block, folds) {
  classes = c(case = sel$case, control = sel$control)
  n = vapply(classes, function(cl) sum(sel$label == cl), integer(1))
  if (any(n <= 5))
    stop(sprintf("SIAMCAT needs more than 5 samples in each class; there are %d case (%s) and %d control (%s) samples (config keys siamcat: label_column, case, control).",
                 n[1], classes[1], n[2], classes[2]), call. = FALSE)
  if (!nzchar(block)) {
    k = which.min(n)
    if (folds > n[k] && folds < sum(n))
      stop(sprintf("folds is %d, but there are only %d %s samples (%s); without block_column the split is stratified and puts samples of each class in every fold (config key siamcat: folds). Use at most %d folds.",
                   folds, n[k], names(classes)[k], classes[k], n[k]), call. = FALSE)
    return(invisible())
  }
  for (k in seq_along(classes)) {
    per_block = table(blocks[sel$label == classes[k]])
    big = which.max(per_block)
    if (n[k] - per_block[big] < MIN_TRAIN)
      stop(sprintf("Value '%s' of block_column '%s' holds %d of the %d %s samples (%s), so the training set of the fold that holds it keeps at most %d of them (%d are needed) and no number of folds works (config key siamcat: block_column). Use a column that identifies subjects, so that each value holds a small part of a class.",
                   names(per_block)[big], block, per_block[big], n[k], names(classes)[k], classes[k], n[k] - per_block[big], MIN_TRAIN), call. = FALSE)
  }
  nb = length(unique(blocks))
  if (nb < folds)
    stop(sprintf("block_column '%s' has %d distinct values among the %d selected samples, fewer than the %d folds; all samples of a value go to one fold, so some folds would be empty (config keys siamcat: block_column, folds). Use at most %d folds.",
                 block, nb, length(blocks), folds, nb), call. = FALSE)
  invisible()
}

# Advice when a training set lacks samples of a class: more folds hold out fewer samples per fold
more_folds = function(block, n_blocks) if (nzchar(block))
  sprintf("With block_column '%s', whole blocks go to a fold at random; use more folds (at most %d, the number of blocks), so that each fold holds out fewer samples, or more samples.", block, n_blocks) else
  "Use more folds, so that each fold holds out fewer samples, or more samples."

# Stop, naming the config keys, when a training set of the split keeps fewer than MIN_TRAIN samples of a class
check_training_sets = function(ds, sel, block, n_blocks) {
  classes = c(case = sel$case, control = sel$control)
  for (r in seq_len(ds$num.resample)) for (f in seq_len(ds$num.folds)) for (k in seq_along(classes)) {
    m = sum(sel$label[ds$training.folds[[r]][[f]]] == classes[k])
    if (m < MIN_TRAIN)
      stop(sprintf("The training set of fold %d (resample %d) keeps only %d %s samples (%s); every training set needs at least %d of each class (%s). %s",
                   f, r, m, classes[k], names(classes)[k], MIN_TRAIN, blocked_by(block), more_folds(block, n_blocks)), call. = FALSE)
  }
  invisible()
}

# SIAMCAT object for the selected samples, filtered, normalised and split for cross-validation, after checking that the
# design suits the samples
build_siamcat = function(counts, map, sel, block = "", folds = 5, resample = 3) {
  set.seed(1234)
  blocks = if (nzchar(block)) map[[block]][match(sel$ids, map$SampleID)]
  check_design(sel, blocks, block, folds)
  feat = prop.table(counts[, sel$ids, drop = FALSE], 2)   # relative abundances
  meta = map[match(sel$ids, map$SampleID), setdiff(colnames(map), "SampleID"), drop = FALSE]
  rownames(meta) = sel$ids
  meta = meta[, colSums(!is.na(meta)) > 0, drop = FALSE]   # an all-NA column breaks the metadata rows of the interpretation plot
  # phyloseq makes the column names syntactic inside siamcat() (subject-ID -> subject.ID). Do it here and find the block
  # column by its position: make.names(block) alone can name another column once duplicates get a suffix.
  syntactic = make.names(colnames(meta), unique = TRUE)
  inseparable = if (nzchar(block)) syntactic[match(block, colnames(meta))]
  colnames(meta) = syntactic
  label = create.label(label = sel$label, case = sel$case, control = sel$control, p.lab = sel$case, n.lab = sel$control, verbose = 0)
  sc = siamcat(feat = feat, label = label, meta = meta, verbose = 0)
  sc = filter.features(sc, filter.method = "abundance", cutoff = ABUNDANCE_CUTOFF, verbose = 0)
  sc = normalize.features(sc, norm.method = "log.std", norm.param = list(log.n0 = 1e-06, sd.min.q = 0.1), verbose = 0)
  n_blocks = length(unique(blocks))
  sc = tryCatch(create.data.split(sc, num.folds = folds, num.resample = resample, inseparable = inseparable, verbose = 0),
    error = function(e) {   # after check_design, a blocked split fails only by chance: all blocks of a class fell into one fold
      if (!nzchar(block) || !grepl("== classes", conditionMessage(e), fixed = TRUE)) stop(e)
      stop(sprintf("SIAMCAT could not split the samples into %d folds: all blocks of a class fell into one fold, so the training set of that fold has none of the class (%s; %s). %s",
                   folds, conditionMessage(e), blocked_by(block), more_folds(block, n_blocks)), call. = FALSE)
    })
  check_training_sets(data_split(sc), sel, block, n_blocks)
  sc
}

# Train one model per fold and resample, predict the held-out samples, evaluate.
# min.nonzero = 0: SIAMCAT 2.14's lambda choice (get.best.glmnet.lambda) indexes the whole lambda path with a position
# among the lambdas that have >= min.nonzero features, so any other value picks a larger lambda than intended, often an
# empty model. With 0 the two coincide. perform.fs stays FALSE (no feature selection outside the model fit).
fit_siamcat = function(sc, method) {
  sc = tryCatch(train.model(sc, method = method, min.nonzero = 0, verbose = 0), error = function(e) {
    if (!grepl("class has 1 or 0 observations", conditionMessage(e), fixed = TRUE)) stop(e)
    # rare after check_training_sets: glmnet's internal folds are drawn at random, unstratified
    stop(sprintf("glmnet stopped because a subset of its internal cross-validation had fewer than 2 samples of a class (%s). The training sets hold too few samples of a class for %s (config keys siamcat: folds, block_column). Use more folds, so that each fold holds out fewer samples, or more samples.",
                 conditionMessage(e), method), call. = FALSE)
  })
  sc = make.predictions(sc, verbose = 0)
  evaluate.predictions(sc, verbose = 0)
}

# AUROC of the mean cross-validated prediction with its 95% CI (DeLong, on SIAMCAT's ROC object), and AUPRC
performance_table = function(sc) {
  ev = eval_data(sc)
  ci = as.numeric(pROC::ci.auc(ev$roc, conf.level = 0.95))
  data.frame(metric = c("AUROC", "AUPRC"), estimate = c(as.numeric(ev$auroc), as.numeric(ev$auprc)),
             ci95_lower = c(ci[1], NA), ci95_upper = c(ci[3], NA))
}

# Sign of a stored lasso/enet/ridge weight that points to the case (label "1"), from the class names of the fitted glmnet
# model: glmnet models the log-odds of the last class and SIAMCAT stores the negated coefficients. The class order is set
# by mlr3learners (currently "-1 1", so a negative weight points to the case), hence it is read, not assumed. NA if unknown.
case_sign = function(classnames) switch(paste(classnames, collapse = " "), "-1 1" = -1, "1 -1" = 1, NA_real_)

# SIAMCAT's feature weights (filtered features), largest mean relative weight first; `direction` names the group a
# lasso/enet/ridge weight points to. randomForest weights are importances, without a direction. `names`: the names of the
# feature table, by plain name.
features_table = function(sc, method, case, control, names = NULL) {
  fw = feature_weights(sc, verbose = 0)
  sign = NA_real_
  if (method != "randomForest") {
    sign = case_sign(models(sc, verbose = 0)[[1]]$model$model$glmnet.fit$classnames)
    if (is.na(sign)) warning("Unknown class order in the glmnet model; the direction column is left empty.", call. = FALSE)
  }
  s = sign * fw$mean.weight
  direction = ifelse(is.na(s) | s == 0, NA_character_, ifelse(s > 0, case, control))
  tb = data.frame(feature = if (is.null(names)) rownames(fw) else unname(names[rownames(fw)]), fw, direction = direction,
                  check.names = FALSE, row.names = NULL)
  tb[order(-abs(tb$mean.rel.weight)), ]
}

open_svg = function(file, width, height) svg(gsub("%", "%%", file, fixed = TRUE), width = width, height = height, family = "sans")   # a single % is a page number to svg()

plot_evaluation = function(sc, file, width, height) {
  open_svg(file, width, height)
  on.exit(dev.off())
  par(mfrow = c(1, 2))   # ROC and precision-recall curves side by side
  model.evaluation.plot(sc, verbose = 0)
  invisible()
}

# The interpretation plot cannot be drawn when too few features are used by most models (SIAMCAT stops); then the
# file says why instead, and the log gets a warning. `names`: the names of the feature table, by plain name. The plot has their
# last two ranks: a whole lineage runs over the last panel and off the page before the genus.
plot_interpretation = function(sc, file, width, height, method, names = NULL) {
  draw = model.interpretation.plot
  # SIAMCAT labels the rows of the heatmap with the row names of this matrix. Only its plot function gets the names of the
  # table: the weights are found by the names that the models know.
  if (!is.null(names)) {
    labels = setNames(short_names(names), names(names))
    environment(draw) = list2env(list(get.norm_feat.matrix = function(siamcat) {
      feat = get.norm_feat.matrix(siamcat)
      rownames(feat) = labels[rownames(feat)]
      feat
    }), parent = environment(draw))
  }
  open_svg(file, width, height)
  problem = tryCatch({
    withCallingHandlers(
      draw(sc, prompt = FALSE, verbose = 0,
           consens.thres = if (method == "randomForest") 0.01 else 0.5),  # RF: minimum median relative importance
      message = function(m) invokeRestart("muffleMessage"),   # "not plotting to a pdf-file" notice
      warning = function(w) if (grepl("^Restricting amount of features", conditionMessage(w))) invokeRestart("muffleWarning"))
    NULL
  }, error = conditionMessage)
  dev.off()
  if (!is.null(problem)) {
    message("WARNING: no interpretation plot: ", problem)
    open_svg(file, width, height)
    plot.new()
    text(0.5, 0.5, paste("SIAMCAT could not draw the interpretation plot:", problem, sep = "\n"))
    dev.off()
  }
  invisible()
}

# Run `expr`, then list each distinct warning once with its count (R alone prints "There were 50 or more warnings")
with_warning_summary = function(expr) {
  seen = character()
  on.exit(for (m in unique(seen)) message("Warning (", sum(seen == m), "x): ", m))
  withCallingHandlers(expr, warning = function(w) { seen <<- c(seen, conditionMessage(w)); invokeRestart("muffleWarning") })
}

write_table = function(tb, file, header = character()) {
  con = file(file, "w")
  on.exit(close(con))
  writeLines(header, con)
  write.table(tb, con, sep = "\t", quote = FALSE, row.names = FALSE)
}

main = function(args) {
  option_list = list(
    make_option(c("-i", "--input"), type = "character", default = NULL, help = "Feature table (tsv, features x samples)"),
    make_option(c("-m", "--mapping"), type = "character", default = NULL, help = "Mapping file"),
    make_option(c("-l", "--label"), type = "character", default = NULL, help = "Mapping column with the classes"),
    make_option(c("-c", "--case"), type = "character", default = "", help = "Level of --label treated as case"),
    make_option(c("-n", "--control"), type = "character", default = "", help = "Control level(s), comma-separated; empty = every other level"),
    make_option(c("-t", "--method"), type = "character", default = "lasso", help = "lasso | enet | ridge | randomForest [default %default]"),
    make_option(c("-k", "--folds"), type = "integer", default = 5, help = "Cross-validation folds [default %default]"),
    make_option(c("-r", "--resample"), type = "integer", default = 3, help = "Cross-validation repeats [default %default]"),
    make_option(c("-b", "--block"), type = "character", default = "", help = "Mapping column whose samples stay in one fold (e.g. subject_ID); empty = none"),
    make_option(c("-o", "--performance"), type = "character", default = NULL, help = "Output: performance (tsv)"),
    make_option(c("-f", "--features"), type = "character", default = NULL, help = "Output: feature weights (tsv)"),
    make_option(c("-e", "--eval"), type = "character", default = NULL, help = "Output: ROC and precision-recall curves (svg)"),
    make_option(c("-p", "--interpretation"), type = "character", default = NULL, help = "Output: model interpretation plot (svg)"),
    make_option("--color", type = "character", default = "", help = "Ending of the colour columns, which the interpretation plot leaves out; empty = none"),
    make_option(c("-x", "--width"), type = "double", default = 16, help = "SVG width"),
    make_option(c("-y", "--height"), type = "double", default = 8, help = "SVG height")
  )
  opt = parse_args(OptionParser(option_list = option_list), args = args)
  if (any(vapply(opt[c("input", "mapping", "label", "performance", "features", "eval", "interpretation")], is.null, logical(1))))
    stop("-i, -m, -l, -o, -f, -e and -p are required.", call. = FALSE)
  if (!opt$method %in% METHODS) stop("method must be one of ", paste(METHODS, collapse = ", "), " (config key siamcat: method), got '", opt$method, "'.", call. = FALSE)
  if (is.na(opt$folds) || opt$folds < 2 || is.na(opt$resample) || opt$resample < 1)
    stop("folds must be at least 2 and resample at least 1 (config keys siamcat: folds, resample).", call. = FALSE)
  label = blank(opt$label)
  block = blank(opt$block)

  counts = read_features(opt$input)
  map = read_mapping(opt$mapping, text = c(label, block))   # as numbers, level 01 would be 1, and subjects 1.1 and 1.10 the same
  if (nzchar(block) && block %in% names(map)) map[[block]] = trimmed_names(map[[block]])   # "p7" and "p7 " are one subject
  if (nzchar(opt$color)) map = map[, !endsWith(names(map), opt$color) | names(map) %in% c("SampleID", label, block), drop = FALSE]
  first = function(x) paste(c(head(x, 5), if (length(x) > 5) "..."), collapse = ", ")
  absent = setdiff(colnames(counts), map$SampleID)
  if (length(absent) == ncol(counts))
    stop("None of the samples of the feature table (", first(absent), ") is in the first column of the mapping file (", first(map$SampleID), ").", call. = FALSE)

  # From here on the features and samples have names that SIAMCAT leaves as they are; the outputs get the names of the table.
  # phyloseq renames samples when they are called 1, 2, 3 and so on.
  features = setNames(rownames(counts), plain_names(rownames(counts)))
  dimnames(counts) = list(names(features), paste0("s", colnames(counts)))
  map$SampleID = paste0("s", map$SampleID)
  empty = colSums(counts) == 0
  sel = select_samples(map, colnames(counts)[!empty], label, blank(opt$case), blank(opt$control), block)
  header = c(sprintf("# SIAMCAT %s model", opt$method), sel$header)
  if (length(absent)) header = c(header, sprintf("# %d left out: not in the mapping file (%s)", length(absent), first(absent)))
  if (any(empty)) header = c(header, sprintf("# %d left out: zero counts", sum(empty)))

  # built before the fit: passed lazily, its errors would surface inside train.model's S4 dispatch, wrapped in R's
  # "error in evaluating the argument" text
  sc = build_siamcat(counts, map, sel, block, opt$folds, opt$resample)
  sc = fit_siamcat(sc, opt$method)
  perf = performance_table(sc)
  unmapped = intersect(features, UNMAPPED)
  header = c(header,
    if (length(unmapped)) sprintf("# features left out as unmapped reads (SIAMCAT's default): %s", paste(unmapped, collapse = ", ")),
    sprintf("# features: %d of %d kept by the abundance filter (maximum relative abundance >= %g); log.std normalisation",
            nrow(get.filt_feat.matrix(sc)), nrow(counts) - length(unmapped), ABUNDANCE_CUTOFF),
    sprintf("# cross-validation: %d folds x %d resamples; blocks: %s", opt$folds, opt$resample,
            if (nzchar(block)) paste(block, "(all samples of a block in the same fold)") else "none"),
    "# AUROC and AUPRC of the mean cross-validated prediction; 95% CI by DeLong (pROC::ci.auc), which treats samples as independent")
  write_table(perf, opt$performance, header)
  write_table(features_table(sc, opt$method, sel$case, sel$control, features), opt$features)
  plot_evaluation(sc, opt$eval, opt$width, opt$height)
  plot_interpretation(sc, opt$interpretation, opt$width, opt$height, opt$method, features)
  message(sprintf("SIAMCAT %s, %s: AUROC %.3f (95%% CI %.3f-%.3f), AUPRC %.3f", opt$method, label,
                  perf$estimate[1], perf$ci95_lower[1], perf$ci95_upper[1], perf$estimate[2]))
}

if (sys.nframe() == 0L) {
  here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  source(file.path(if (length(here)) dirname(normalizePath(here)) else ".", "model_utils.R"))   # read_mapping()
  with_warning_summary(main(commandArgs(trailingOnly = TRUE)))
}
