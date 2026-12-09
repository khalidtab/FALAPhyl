# Task 10: SIAMCAT machine learning (siamcat.R)
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))
.libPaths(c(test_lib, .libPaths()))

tsv    <- file.path(root, "tests", "data", "test.tsv")
mapf   <- file.path(root, "tests", "data", "test.txt")
script <- file.path(root, "workflow", "scripts", "siamcat.R")
tmp    <- tempfile("siamcat"); dir.create(tmp)

# The script's functions, loaded without running its command line (main() only runs under Rscript)
sc_env <- new.env()
source(file.path(root, "workflow", "scripts", "model_utils.R"), local = sc_env)
source(script, local = sc_env)
map    <- sc_env$read_mapping(mapf)
counts <- sc_env$read_features(tsv)
subj   <- setNames(map$subject_ID, map$SampleID)

# 1. Sample selection: B vs A, blocks by subject; an empty control means every other level
sel <- sc_env$select_samples(map, colnames(counts), "condition", "B", "A", "subject_ID")
expect(length(sel$ids) == 40 && sum(sel$label == "B") == 20 && sum(sel$label == "A") == 20, "B vs A should keep 20 + 20 samples")
rest <- sc_env$select_samples(map, colnames(counts), "condition", "B", "", "")
expect(rest$control == "A,C" && sum(rest$label == "A,C") == 40, "control '' should pool every other level (A and C)")
na_map <- map; na_map$subject_ID[na_map$SampleID %in% c("S01", "S02")] <- NA
na_sel <- sc_env$select_samples(na_map, colnames(counts), "condition", "B", "A", "subject_ID")
expect(length(na_sel$ids) == 38, "samples with no block value must be dropped")
expect(any(grepl("# 2 dropped: missing subject_ID", na_sel$header, fixed = TRUE)), "the dropped samples must be reported")
expect(any(grepl("# 20 left out: another or no value of condition", sel$header, fixed = TRUE)), "the C samples must be reported as left out")

# 2. Bad config values stop with a message naming the value and the config key
err <- function(...) tryCatch({ sc_env$select_samples(map, colnames(counts), ...); "" }, error = conditionMessage)
e <- err("condition", "Z", "A", "")
expect(grepl("'Z'", e) && grepl("siamcat: case", e), paste("unknown case level must name it and the key:", e))
e <- err("condition", "B", "A,Q", "")
expect(grepl("'Q'", e) && grepl("siamcat: control", e), paste("unknown control level must name it and the key:", e))
e <- err("condition", "B", "B", "")
expect(grepl("siamcat: control", e), paste("case listed as control must fail:", e))
e <- err("condition", "B", "A", "not_a_block")
expect(grepl("not_a_block", e) && grepl("siamcat: block_column", e), paste("missing block column must name it and the key:", e))

# 3. Blocked data split: no subject in both the training and the test set of any fold of any resample
sc <- suppressMessages(suppressWarnings(sc_env$build_siamcat(counts, map, sel, block = "subject_ID", folds = 5, resample = 3)))
ds <- SIAMCAT::data_split(sc)
expect(ds$num.resample == 3 && ds$num.folds == 5, "data split should have 3 resamples x 5 folds")
shared_subjects <- function(ds) {
  unlist(lapply(seq_len(ds$num.resample), function(r) lapply(seq_len(ds$num.folds), function(f)
    intersect(subj[ds$training.folds[[r]][[f]]], subj[ds$test.folds[[r]][[f]]]))))
}
for (r in seq_len(ds$num.resample)) {
  te <- unlist(ds$test.folds[[r]])
  expect(setequal(te, sel$ids) && !anyDuplicated(te), paste("resample", r, "must put each sample in exactly one test fold"))
}
leak <- shared_subjects(ds)
expect(length(leak) == 0, paste("subjects in both training and test:", paste(unique(leak), collapse = ", ")))
# ...and the same check does find shared subjects when the split is not blocked (so the check above can fail)
ds0 <- SIAMCAT::data_split(suppressMessages(suppressWarnings(sc_env$build_siamcat(counts, map, sel, block = "", folds = 5, resample = 3))))
expect(length(shared_subjects(ds0)) > 0, "an unblocked split should put some subject on both sides")

# 3b. A block column whose name is not a syntactic R name (QIIME 2 style "subject-ID", or with a space). phyloseq renames
#     such columns inside siamcat() (subject-ID -> subject.ID). A decoy column "subject.ID" (the batch, 2 values) comes
#     first, so the block column must be found by its position, not by make.names() of its name.
for (bn in c("subject-ID", "subject ID")) {
  map_d <- data.frame(map[1], subject.ID = map$batch, map[-1], check.names = FALSE)
  names(map_d)[names(map_d) == "subject_ID"] <- bn
  sel_d <- sc_env$select_samples(map_d, colnames(counts), "condition", "B", "A", bn)
  ds_d <- tryCatch(SIAMCAT::data_split(suppressMessages(suppressWarnings(
    sc_env$build_siamcat(counts, map_d, sel_d, block = bn, folds = 5, resample = 3)))), error = conditionMessage)
  expect(is.list(ds_d), paste0("block column '", bn, "' failed: ", ds_d))
  expect(length(shared_subjects(ds_d)) == 0, paste0("block column '", bn, "': subjects in both training and test"))
  expect(identical(ds_d, ds), paste0("block column '", bn, "' must give the same split as subject_ID"))
}

# 4. Fit (lasso): every fold model keeps features (guards the SIAMCAT lambda-selection workaround) and B vs A separates
fit <- suppressMessages(suppressWarnings(sc_env$fit_siamcat(sc, "lasso")))
expect(all(colSums(SIAMCAT::weight_matrix(fit, verbose = 0) != 0) > 0), "a lasso fold model has no features")
expect(as.numeric(SIAMCAT::eval_data(fit)$auroc) > 0.7, "in-process AUROC for B vs A should exceed 0.7")
# The sign that points to the case comes from the class order of the fitted glmnet model (set by mlr3learners):
# glmnet models the last class and SIAMCAT stores the negated coefficients
expect(identical(sc_env$case_sign(c("-1", "1")), -1) && identical(sc_env$case_sign(c("1", "-1")), 1) && is.na(sc_env$case_sign(NULL)),
       "case_sign must turn glmnet's class order into the sign of a weight that points to the case")
ft <- sc_env$features_table(fit, "lasso", "B", "A")
real_case_sign <- sc_env$case_sign
sc_env$case_sign <- function(classnames) -real_case_sign(classnames)   # as if the model had the other class order
ft_flip <- sc_env$features_table(fit, "lasso", "B", "A")
sc_env$case_sign <- real_case_sign
used <- ft$mean.weight != 0
expect(any(used) && all(ft_flip$direction[used] == ifelse(ft$direction[used] == "B", "A", "B")), "direction must follow the class order of the model")

# 5. Command line: B vs A, lasso, blocked by subject; all four outputs
out <- function(f) file.path(tmp, f)
args <- c("-i", shQuote(tsv), "-m", shQuote(mapf), "-l", "condition", "-c", "B", "-n", "A", "-t", "lasso",
          "-k", "5", "-r", "3", "-b", "subject_ID", "-o", shQuote(out("perf.tsv")), "-f", shQuote(out("feat.tsv")),
          "-e", shQuote(out("eval.svg")), "-p", shQuote(out("interp.svg")), "-x", "16", "-y", "8")
r <- run_script(script, args)
expect(r$status == 0, paste("siamcat.R failed:", paste(tail(r$stderr, 15), collapse = "\n")))
perf_lines <- readLines(out("perf.tsv"), warn = FALSE)
perf <- read.delim(out("perf.tsv"), comment.char = "#", check.names = FALSE)
expect(identical(colnames(perf), c("metric", "estimate", "ci95_lower", "ci95_upper")), "performance columns are wrong")
expect("AUROC" %in% perf$metric, "performance file has no AUROC row")
au <- perf[perf$metric == "AUROC", ]
expect(au$estimate > 0.7, paste("AUROC for B vs A should exceed 0.7, got", au$estimate))
expect(au$ci95_lower <= au$estimate && au$estimate <= au$ci95_upper && au$ci95_lower >= 0 && au$ci95_upper <= 1, "AUROC 95% CI is not around the estimate")
ap <- perf$estimate[perf$metric == "AUPRC"]
expect(length(ap) == 1 && ap > 0 && ap <= 1, "performance file needs an AUPRC in (0, 1]")
expect(any(grepl("B (case, n = 20) vs A (control, n = 20)", perf_lines, fixed = TRUE)), "header must give case/control and their n")
expect(any(grepl("blocks: subject_ID", perf_lines, fixed = TRUE)), "header must name the block column")

feat <- read.delim(out("feat.tsv"), check.names = FALSE)
expect(identical(colnames(feat), c("feature", "mean.weight", "median.weight", "sd.weight", "mean.rel.weight",
                                   "median.rel.weight", "sd.rel.weight", "percentage", "direction")), "features columns are wrong")
expect(nrow(feat) > 10 && !anyDuplicated(feat$feature) && all(feat$feature %in% rownames(counts)), "features file must list the filtered features once, by their input names")
# features 1-10 are enriched in B: where the model uses them, the weight must point to the case
enriched <- feat[grepl("g__Genus([1-9]|10)$", feat$feature) & feat$mean.weight != 0, ]
expect(nrow(enriched) >= 3 && all(enriched$direction == "B"), "enriched features should have direction B (the case)")
for (s in c("eval.svg", "interp.svg")) expect(file.exists(out(s)) && file.size(out(s)) > 20000, paste(s, "missing or too small"))
expect(!any(grepl("no interpretation plot", r$stderr)), "the interpretation plot should be drawn")

# 6. A label column that is not in the mapping file stops the command line with the column and the key.
#    Empty control and block are passed as the rule passes them (--opt=, since Snakemake leaves "" unquoted).
r <- run_script(script, c("-i", shQuote(tsv), "-m", shQuote(mapf), "-l", "not_a_col", "--case=B", "--control=", "--block=",
                          "-o", shQuote(out("x.tsv")), "-f", shQuote(out("x_feat.tsv")), "-e", shQuote(out("x.svg")), "-p", shQuote(out("x2.svg"))))
expect(r$status != 0, "an unknown label column should fail")
expect(any(grepl("not_a_col", r$stderr)) && any(grepl("siamcat: label_column", r$stderr)), "error must name the column and siamcat: label_column")
expect(!file.exists(out("x.tsv")), "no output on error")

# 7. When SIAMCAT cannot draw the interpretation plot, the file says why and the log gets a warning
sc_env$model.interpretation.plot <- function(...) stop("No features were selected for plotting!")
msgs <- character()
withCallingHandlers(sc_env$plot_interpretation(fit, out("fallback.svg"), 8, 6, "lasso"),
                    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
rm("model.interpretation.plot", envir = sc_env)
expect(file.exists(out("fallback.svg")) && file.size(out("fallback.svg")) > 0, "a fallback interpretation svg must be written")
expect(any(grepl("WARNING: no interpretation plot: No features were selected", msgs, fixed = TRUE)), "the fallback must be logged")

# 8. Command line with an empty control (all other levels) and no block; a sample with zero counts is left out
zero_tsv <- out("zero.tsv")
zc <- counts; zc[, "S01"] <- 0   # S01 is an A sample
write.table(cbind(`#OTU ID` = rownames(zc), zc), zero_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
r <- run_script(script, c("-i", shQuote(zero_tsv), "-m", shQuote(mapf), "-l", "condition", "--case=B", "--control=", "--block=",
                          "-k", "3", "-r", "1", "-o", shQuote(out("z.tsv")), "-f", shQuote(out("z_feat.tsv")),
                          "-e", shQuote(out("z.svg")), "-p", shQuote(out("z2.svg"))))
expect(r$status == 0, paste("run with an empty control failed:", paste(tail(r$stderr, 15), collapse = "\n")))
zl <- readLines(out("z.tsv"), warn = FALSE)
expect(any(grepl("B (case, n = 20) vs A,C (control, n = 39)", zl, fixed = TRUE)), "empty control should pool A and C, without the zero-count sample")
expect(any(grepl("# 1 left out: zero counts", zl, fixed = TRUE)), "the zero-count sample must be reported")
expect(any(grepl("blocks: none", zl, fixed = TRUE)), "an empty block must mean no blocks")

# 9. Cross-validation designs the samples cannot support stop before SIAMCAT or glmnet do, with the config keys
design_err <- function(ids, block, folds, resample = 1) {
  s <- sc_env$select_samples(map, ids, "condition", "B", "A", block)
  tryCatch({ suppressMessages(suppressWarnings(sc_env$build_siamcat(counts, map, s, block, folds, resample))); "" }, error = conditionMessage)
}
a_ids <- sprintf("S%02d", 1:20)
ab_ids <- sprintf("S%02d", 1:40)
small <- c(a_ids, sprintf("S%02d", 21:26))   # 20 A + 6 B; each B subject also has an A sample
e <- design_err(c(a_ids, sprintf("S%02d", 21:25)), "", 5)
expect(grepl("more than 5 samples", e) && grepl("siamcat: label_column, case, control", e), paste("5 case samples must stop with the keys:", e))
e <- design_err(small, "", 10)
expect(grepl("at most 6 folds", e) && grepl("siamcat: folds", e), paste("unblocked, more folds than case samples must stop:", e))
e <- design_err(ab_ids, "batch", 5)   # batch has 2 values
expect(grepl("'batch' has 2 distinct values", e) && grepl("siamcat: block_column, folds", e) && grepl("at most 2 folds", e),
       paste("fewer blocks than folds must stop:", e))
e <- design_err(ab_ids, "condition", 2)   # the label column as block: each class is one block
expect(grepl("no number of folds", e) && grepl("siamcat: block_column", e), paste("a block holding a whole class must stop:", e))
e <- design_err(small, "subject_ID", 3)   # the review's repro: SIAMCAT's unstratified blocked split leaves 6/3/3 B samples
expect(grepl("only [0-3] B samples", e) && grepl("siamcat: folds, block_column", e) && grepl("more folds", e),
       paste("a training set with 3 case samples must stop:", e))
expect(design_err(small, "subject_ID", 5, 3) == "", "6 blocked case samples with 5 folds x 3 should pass (each training set keeps 4 or more)")
e <- design_err(small, "", 2)   # stratified halves of 6 B samples
expect(grepl("only [0-3] B samples", e) && grepl("siamcat: folds", e), paste("unblocked 2 folds of 6 case samples must stop:", e))
# ...and on the command line (the review's repro with block_column: batch): a plain error line with the keys, no output
r <- run_script(script, c("-i", shQuote(tsv), "-m", shQuote(mapf), "-l", "condition", "--case=B", "--control=A", "--block=batch",
                          "-o", shQuote(out("b.tsv")), "-f", shQuote(out("b_feat.tsv")), "-e", shQuote(out("b.svg")), "-p", shQuote(out("b2.svg"))))
expect(r$status != 0 && any(grepl("^Error: block_column 'batch' has 2 distinct values", r$stderr)) && !file.exists(out("b.tsv")),
       paste("blocks < folds must stop the command line with a plain error and no output:", paste(r$stderr, collapse = "\n")))
# SIAMCAT's own split failure (a class whose few blocks all fell into one fold) and glmnet's are rethrown with the keys
sc_env$create.data.split <- function(...) stop("all(sort(unique(label[foldid != f])) == classes) is not TRUE")
e <- design_err(ab_ids, "subject_ID", 5)
rm("create.data.split", envir = sc_env)
expect(grepl("siamcat: folds, block_column", e) && grepl("is not TRUE", e), paste("a failed blocked split must name the keys:", e))
sc_env$train.model <- function(...) stop("one multinomial or binomial class has 1 or 0 observations; not allowed")
e <- tryCatch({ sc_env$fit_siamcat(sc, "lasso"); "" }, error = conditionMessage)
sc_env$train.model <- function(...) stop("unrelated failure")
e2 <- tryCatch({ sc_env$fit_siamcat(sc, "lasso"); "" }, error = conditionMessage)
rm("train.model", envir = sc_env)
expect(grepl("siamcat: folds", e) && grepl("1 or 0 observations", e), paste("glmnet's small-class error must name the keys:", e))
expect(identical(e2, "unrelated failure"), paste("other training errors must pass unchanged:", e2))

unlink(tmp, recursive = TRUE)
