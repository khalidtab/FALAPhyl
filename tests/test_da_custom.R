# Task 2: custom DA methods run inside DAtest (workflow/scripts/da_custom_methods.R)
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))
.libPaths(c(test_lib, .libPaths()))
suppressMessages(library(DAtest))
set.seed(1234)

scripts <- file.path(root, "workflow", "scripts")
source(file.path(scripts, "da_custom_methods.R"))

# Two-group subset of the fixture (A vs B), features x samples, real taxonomy strings as row names
counts <- read.delim(file.path(root, "tests", "data", "test.tsv"), skip = 1, check.names = FALSE, row.names = 1)
map <- read.delim(file.path(root, "tests", "data", "test.txt"), check.names = FALSE)
colnames(map)[1] <- "SampleID"
map <- map[map$condition %in% c("A", "B"), ]
ct <- as.matrix(counts[, map$SampleID])
pred <- factor(map$condition)
subj <- factor(map$subject_ID)
enriched <- rownames(ct)[1:10]
cols <- c("Feature", "pval", "pval.adj", "Method", "logFC")

new_codes <- c("abc2", "lin", "ma3a", "ma3p", "zic", "adxs")
expect(all(c(new_codes, "CPLM", "ZICP", "ZSCP", "ZACP") %in% names(falaphyl_custom_methods)),
       "falaphyl_custom_methods is missing a code")

# 1. Output contract for every new code (Review Focus 4)
res <- list()
for (code in new_codes) {
  # ZicoSeq (GUniFrac 1.9) prints two notes with cat() even with verbose = FALSE: capture.output keeps the test quiet. It
  # takes only printed output; errors, warnings and messages still go through. Only zic is wrapped: R reports the "stack
  # imbalance" of a namespace load (SparseArray, loaded by ma3a) once more for every wrapper it happens in.
  if (code == "zic") capture.output(r <- falaphyl_custom_methods[[code]](ct, pred)) else r <- falaphyl_custom_methods[[code]](ct, pred)
  res[[code]] <- r
  expect(is.data.frame(r), paste(code, "did not return a data.frame"))
  expect(identical(colnames(r), cols), paste(code, "columns are", paste(colnames(r), collapse = ",")))
  expect(nrow(r) == nrow(ct), paste(code, "returned", nrow(r), "rows, expected", nrow(ct)))
  expect(setequal(r$Feature, rownames(ct)), paste(code, "Feature names do not match the input row names"))
  expect(all(!is.na(r$pval) & r$pval >= 0 & r$pval <= 1), paste(code, "pval outside [0, 1]"))
  expect(all(!is.na(r$pval.adj) & r$pval.adj >= 0 & r$pval.adj <= 1), paste(code, "pval.adj outside [0, 1]"))
}

# 1b. methods whose failures would show up as all p = 1 actually tested something
for (code in c("zic", "adxs", "ma3p")) {
  expect(any(res[[code]]$pval < 1), paste(code, "returned p = 1 for every feature"))
}

# 2. Power on the planted signal: features 1-10 are enriched 4x in B
for (code in c("lin", "ma3a")) {
  r <- res[[code]]
  hits <- sum(r$pval.adj[match(enriched, r$Feature)] < 0.05)
  expect(hits >= 5, paste(code, "found only", hits, "of 10 enriched features at pval.adj < 0.05"))
}
# ANCOM-BC2 with the required settings is conservative on this fixture (BH q of features 1-10 is
# 0.004-0.08, and the sensitivity analysis fails 7 of them), so its signal is checked on raw p-values,
# and its pval.adj mapping (q, set to 1 when passed_ss is FALSE) is checked against ancombc2() itself.
r <- res$abc2
hits <- sum(r$pval[match(enriched, r$Feature)] < 0.05)
expect(hits >= 5, paste("abc2 found only", hits, "of 10 enriched features at pval < 0.05"))
x <- .da_prep(ct, pred)
fit <- suppressWarnings(suppressMessages(ANCOMBC::ancombc2(data = x$counts, taxa_are_rows = TRUE, meta_data = x$meta,
  fix_formula = "predictor", p_adj_method = "BH", pseudo_sens = TRUE, prv_cut = 0, lib_cut = 0,
  struc_zero = FALSE, n_cl = 1, verbose = FALSE)))$res
i <- match(x$safe, fit$taxon)
expected_q <- ifelse(fit$passed_ss_predictorB[i], fit$q_predictorB[i], 1)
expect(isTRUE(all.equal(r$pval, fit$p_predictorB[i])), "abc2 pval is not ANCOM-BC2's p_predictorB")
expect(isTRUE(all.equal(r$pval.adj, expected_q)), "abc2 pval.adj is not q_ with passed_ss == FALSE set to 1")
expect(any(!fit$passed_ss_predictorB & fit$q_predictorB < 0.05), "fixture should exercise the passed_ss rule")

# 3. Paired variant (random effect / strata) keeps the contract
r <- falaphyl_custom_methods$lin(ct, pred, paired = subj)
expect(nrow(r) == nrow(ct) && identical(colnames(r), cols), "lin with paired broke the output contract")
expect(sum(r$pval.adj[1:10] < 0.05) >= 5, "paired lin lost the planted signal")

# 4. Usable as DAtest's FUN for zzz
td <- testDA(ct, predictor = pred, tests = "zzz", args = list(zzz = list(FUN = falaphyl_custom_methods$lin)),
             R = 2, effectSize = 4, cores = 1, verbose = FALSE)
expect("AUC" %in% colnames(td$table), "testDA(zzz = lin) has no AUC column")
expect(nrow(td$table) == 2, "testDA(zzz = lin) should report 2 runs")

# 5. Dispatchers
d <- run_custom_DA(as.data.frame(ct), pred, "lin")
expect(nrow(d) == nrow(ct) && all(cols %in% colnames(d)), "run_custom_DA(lin) output contract")
s <- run_custom_testDA(as.data.frame(ct), pred, "lin", effectSize = 4)
expect(identical(colnames(s), c("Method", "AUC", "FPR", "FDR", "Power", "Run")),
       paste("run_custom_testDA columns:", paste(colnames(s), collapse = ",")))
expect(nrow(s) == 20 && all(s$AUC >= 0 & s$AUC <= 1), "run_custom_testDA should give 20 runs with AUC in [0, 1]")
expect(all(s$Method == "LinDA (lin)"), "run_custom_testDA Method should be the method's own label")
# same basis as the built-ins: it is DAtest's own testDA()$table
set.seed(99); ref_t <- testDA(as.data.frame(ct), predictor = pred, tests = "zzz",
  args = list(zzz = list(FUN = falaphyl_custom_methods$lin)), cores = 1, effectSize = 4, verbose = FALSE)$table
set.seed(99); s2 <- run_custom_testDA(as.data.frame(ct), pred, "lin", effectSize = 4)
expect(isTRUE(all.equal(as.data.frame(ref_t), s2, check.attributes = FALSE)), "run_custom_testDA is not testDA()$table")

# 6. Scripts end to end, on files written the way pairwise_biom.R writes them
tmp <- tempfile("dacustom"); dir.create(tmp)
tsv <- file.path(tmp, "A!B.tsv"); txt <- file.path(tmp, "A!B.txt")
write.table(t(ct), tsv, quote = FALSE, sep = "\t", col.names = NA)
write.table(map[, -1], txt, quote = FALSE, sep = "\t", row.names = FALSE)
da_args <- function(test, out, extra = character()) c("-i", shQuote(tsv), "-m", shQuote(txt), "-c", "condition",
  "-s", "0", "-r", "0", "-a", "0", "-t", test, "-o", shQuote(out), extra)

# 6a. a custom code through DA_test.R
out <- file.path(tmp, "lin.tsv")
r <- run_script(file.path(scripts, "DA_test.R"), da_args("lin", out))
expect(r$status == 0, paste("DA_test.R -t lin failed:", paste(tail(r$stderr, 5), collapse = " ")))
o <- read.delim(out, check.names = FALSE)
expect(nrow(o) == nrow(ct) && all(cols %in% colnames(o)), "DA_test.R -t lin output contract")

# 6b. a built-in code is unchanged: DA_test.R -t wil equals DA.wil on the same table
out <- file.path(tmp, "wil.tsv")
r <- run_script(file.path(scripts, "DA_test.R"), da_args("wil", out))
expect(r$status == 0, paste("DA_test.R -t wil failed:", paste(tail(r$stderr, 5), collapse = " ")))
o <- read.delim(out, check.names = FALSE)
ref <- DA.wil(as.data.frame(ct), predictor = pred)
expect(identical(colnames(o), colnames(ref)), "built-in wil output columns changed")
expect(isTRUE(all.equal(o$pval, ref$pval[match(o$Feature, ref$Feature)])), "built-in wil p-values changed")

# 6c. a paired custom code through DApair_test.R
out <- file.path(tmp, "lin_paired.tsv")
r <- run_script(file.path(scripts, "DApair_test.R"), da_args("lin", out, c("-u", "subject_ID")))
expect(r$status == 0, paste("DApair_test.R -t lin failed:", paste(tail(r$stderr, 5), collapse = " ")))
expect(nrow(read.delim(out, check.names = FALSE)) == nrow(ct), "DApair_test.R -t lin output rows")

# 6d. effect-size table for a custom code has the columns DA_plot.R reads
out <- file.path(tmp, "lin_es.tsv")
r <- run_script(file.path(scripts, "DA_effectsize.R"), da_args("lin", out, c("-e", "4", "-p", shQuote(paste0(tmp, "/")))))
expect(r$status == 0, paste("DA_effectsize.R -t lin failed:", paste(tail(r$stderr, 5), collapse = " ")))
o <- read.delim(out, check.names = FALSE)
expect(all(c("Method", "AUC", "FDR", "Power", "Run") %in% colnames(o)), "DA_effectsize.R -t lin columns")
expect(nrow(o) == 20, "DA_effectsize.R -t lin should give 20 runs")

# 6e. abc is gone and says so
r <- run_script(file.path(scripts, "DA_test.R"), da_args("abc", file.path(tmp, "abc.tsv")))
expect(r$status != 0, "abc should stop the run")
expect(any(grepl("abc was replaced by abc2 (ANCOM-BC2)", r$stderr, fixed = TRUE)), "abc error message missing")
r <- run_script(file.path(scripts, "DA_effectsize.R"), da_args("abc", file.path(tmp, "abc_es.tsv"), c("-e", "4")))
expect(r$status != 0 && any(grepl("abc was replaced by abc2 (ANCOM-BC2)", r$stderr, fixed = TRUE)),
       "abc must also stop DA_effectsize.R")

# 7. The Tweedieverse codes moved unchanged: CPLM still keeps the contract
if (requireNamespace("Tweedieverse", quietly = TRUE)) {
  rel <- apply(ct, 2, function(x) x / sum(x))
  r <- falaphyl_custom_methods$CPLM(rel, pred)
  expect(nrow(r) == nrow(ct) && identical(colnames(r), cols), "CPLM output contract")
  expect(all(r$Method == "CPLM"), "CPLM Method label changed")
}

# capture_run() returns the value (or the error text) and the messages (stderr) of `expr`.
capture_run <- function(expr) {
  msgs <- character()
  value <- tryCatch(withCallingHandlers(expr, message = function(m) {
    msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") }),
    error = function(e) structure(list(conditionMessage(e)), class = "captured_error"))
  err <- if (inherits(value, "captured_error")) value[[1]] else NULL
  list(value = if (is.null(err)) value else NULL, error = err, messages = msgs)
}

# 8-9. Tweedieverse failure handling, with Tweedieverse::Tweedieverse swapped for a fake.
with_fake_tweedie <- function(fake, expr) {
  ns <- asNamespace("Tweedieverse")
  orig <- get("Tweedieverse", envir = ns)
  unlockBinding("Tweedieverse", ns); assign("Tweedieverse", fake, envir = ns)
  on.exit({ assign("Tweedieverse", orig, envir = ns); lockBinding("Tweedieverse", ns) }, add = TRUE)
  capture_run(expr)
}
write_results <- function(output, features) {
  write.table(data.frame(feature = features, pval = rep(0.5, length(features)), coef = rep(0, length(features))),
              file.path(output, "all_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
if (requireNamespace("Tweedieverse", quietly = TRUE)) {
  CPLM <- falaphyl_custom_methods$CPLM

  # 8a. a paired fit that errors falls back to unpaired, with a WARNING and a labelled Method
  fake_calls <- 0
  r <- with_fake_tweedie(function(input_features, input_metadata, output, random_effects = NULL, ...) {
    fake_calls <<- fake_calls + 1
    if (!is.null(random_effects)) stop("simulated random-effect failure")
    write_results(output, rownames(input_features))
  }, CPLM(ct, pred, paired = subj))
  expect(is.null(r$error), paste("fallback should succeed:", r$error))
  expect(fake_calls == 2, "paired failure should trigger exactly one unpaired refit")
  expect(all(r$value$Method == "CPLM (unpaired fallback)"), "fallback Method label missing")
  expect(any(grepl("^WARNING: .*simulated random-effect failure", r$messages)), "fallback WARNING should carry the real error")
  expect(nrow(r$value) == nrow(ct), "fallback output rows")

  # 8b. a failing unpaired fit stops with the real Tweedieverse error
  r <- with_fake_tweedie(function(...) stop("simulated total failure"), CPLM(ct, pred))
  expect(grepl("Tweedieverse CPLM failed: simulated total failure", r$error, fixed = TRUE),
         paste("stop() should surface the Tweedieverse error, got:", r$error))

  # 9a. (M5) no error raised and no all_results.tsv written
  r <- with_fake_tweedie(function(...) invisible(NULL), CPLM(ct, pred))
  expect(grepl("Tweedieverse CPLM failed: no all_results.tsv was written", r$error, fixed = TRUE),
         paste("missing results file branch, got:", r$error))

  # 9b. (M1, M5) a header-only all_results.tsv is a failure, not an empty success
  r <- with_fake_tweedie(function(input_features, input_metadata, output, ...) write_results(output, character()),
                         CPLM(ct, pred))
  expect(grepl("Tweedieverse CPLM failed: Tweedieverse returned no results (every feature failed)", r$error, fixed = TRUE),
         paste("0-row branch, got:", r$error))

  # 9c. (M1) ... so a 0-row paired fit triggers the unpaired fallback
  r <- with_fake_tweedie(function(input_features, input_metadata, output, random_effects = NULL, ...)
    write_results(output, if (is.null(random_effects)) rownames(input_features) else character()),
    CPLM(ct, pred, paired = subj))
  expect(is.null(r$error), paste("0-row paired fit should fall back, got:", r$error))
  expect(all(r$value$Method == "CPLM (unpaired fallback)"), "0-row paired fit: fallback label missing")
  expect(any(grepl("WARNING: .*\\(Tweedieverse returned no results \\(every feature failed\\)\\)", r$messages)),
         "0-row paired fit: WARNING should give the reason")

  # 9d. (M3) a bare stop() gets a reason that says where to look, never a dangling "failed: "
  r <- with_fake_tweedie(function(...) stop(), CPLM(ct, pred))
  expect(grepl("Tweedieverse CPLM failed: no error message (see Tweedieverse log above)", r$error, fixed = TRUE),
         paste("empty error message, got:", r$error))
  r <- with_fake_tweedie(function(input_features, input_metadata, output, random_effects = NULL, ...) {
    if (!is.null(random_effects)) stop()
    write_results(output, rownames(input_features))
  }, CPLM(ct, pred, paired = subj))
  expect(any(grepl("failed (no error message (see Tweedieverse log above))", r$messages, fixed = TRUE)),
         "empty paired error: WARNING should say where to look")

  # 9e. (M4, M5) an unreadable all_results.tsv, one without feature/pval columns and one with no rows
  #     are failures that give the reason; an error Tweedieverse also raised is added to each of them.
  writers <- list(
    unreadable = function(output) file.create(file.path(output, "all_results.tsv")),  # empty: read.delim fails
    bad_columns = function(output) write.table(data.frame(taxon = "F1", p = 0.5), file.path(output, "all_results.tsv"),
                                               sep = "\t", quote = FALSE, row.names = FALSE),
    no_rows = function(output) write_results(output, character()))
  reasons <- c(unreadable = "could not read all_results.tsv: ",
               bad_columns = "all_results.tsv has an unexpected structure (no feature and pval columns)",
               no_rows = "Tweedieverse returned no results (every feature failed)")
  also <- "; it also raised: simulated late error"
  for (w in names(writers)) {
    r <- with_fake_tweedie(function(input_features, input_metadata, output, ...) writers[[w]](output), CPLM(ct, pred))
    expect(isTRUE(startsWith(r$error, paste0("Tweedieverse CPLM failed: ", reasons[[w]]))) && !grepl("also raised", r$error),
           paste0(w, ": got ", r$error))
    r <- with_fake_tweedie(function(input_features, input_metadata, output, ...) {
      writers[[w]](output); stop("simulated late error") }, CPLM(ct, pred))
    expect(isTRUE(startsWith(r$error, paste0("Tweedieverse CPLM failed: ", reasons[[w]]))) && endsWith(r$error, also),
           paste0(w, " with an error raised as well: got ", r$error))
  }
  # ... and a paired fit failing this way falls back, with the whole reason in the WARNING
  r <- with_fake_tweedie(function(input_features, input_metadata, output, random_effects = NULL, ...) {
    if (is.null(random_effects)) return(write_results(output, rownames(input_features)))
    writers$unreadable(output); stop("simulated late error")
  }, CPLM(ct, pred, paired = subj))
  expect(is.null(r$error) && all(r$value$Method == "CPLM (unpaired fallback)"),
         paste("unreadable paired fit should fall back, got:", r$error))
  expect(any(grepl("failed \\(could not read all_results\\.tsv: .*; it also raised: simulated late error\\); refitting", r$messages)),
         paste("unreadable paired fit: the WARNING should carry the reason and the error, got:", paste(r$messages, collapse = " ")))
}

# 10. A custom method that fails in some spike-in runs does not abort the effect-size job: kru runs
#     alongside it (testDA keeps kru when zzz is among the tests), DAtest drops the failed runs, and the
#     method's own error is in stderr. Failing in every run stops with the method's name and its error.
fake_script <- file.path(tmp, "fake_spikein.R")
writeLines(c(
  'a <- commandArgs(trailingOnly = TRUE)',
  'mode <- a[1]; out <- a[2]',
  'source(file.path(a[3], "da_custom_methods.R"))',
  'counts <- read.delim(a[4], skip = 1, check.names = FALSE, row.names = 1)',
  'map <- read.delim(a[5], check.names = FALSE); colnames(map)[1] <- "SampleID"',
  'map <- map[map$condition %in% c("A", "B"), ]',
  'ct <- as.data.frame(as.matrix(counts[, map$SampleID])); pred <- factor(map$condition)',
  'calls <- 0',
  'falaphyl_custom_methods$fake <- function(count_table, predictor, paired = NULL, covars = NULL) {',
  '  calls <<- calls + 1',
  '  if (mode == "broken" || calls %% 4 == 0) stop("fake method exploded on call ", calls)',
  '  p <- apply(count_table, 1, function(v) suppressWarnings(wilcox.test(v ~ predictor, exact = FALSE)$p.value))',
  '  data.frame(Feature = rownames(count_table), pval = p, pval.adj = p.adjust(p, "BH"),',
  '             Method = "Fake (fake)", logFC = NA)',
  '}',
  'set.seed(1234)',
  'tab <- run_custom_testDA(ct, pred, "fake", effectSize = 4)',
  'write.table(tab, out, sep = "\\t", quote = FALSE, row.names = FALSE)'), fake_script)
run_fake <- function(mode, out) run_script(fake_script, c(mode, shQuote(out), shQuote(scripts),
  shQuote(file.path(root, "tests", "data", "test.tsv")), shQuote(file.path(root, "tests", "data", "test.txt"))))

out <- file.path(tmp, "fake_flaky.tsv")
r <- run_fake("flaky", out)
expect(r$status == 0, paste("a method failing in some runs aborted the job:", paste(tail(r$stderr, 5), collapse = " ")))
o <- read.delim(out, check.names = FALSE)
expect(identical(colnames(o), c("Method", "AUC", "FPR", "FDR", "Power", "Run")), "flaky: output columns changed")
expect(all(o$Method == "Fake (fake)"), "flaky: the table must hold only the custom method (no kru rows)")
expect(identical(sort(setdiff(1:20, o$Run)), c(4L, 8L, 12L, 16L, 20L)), "flaky: exactly the failed runs should be dropped")
expect(any(grepl("fake method exploded on call 4", r$stderr, fixed = TRUE)), "flaky: the method's own error must be in stderr")

r <- run_fake("broken", file.path(tmp, "fake_broken.tsv"))
expect(r$status != 0, "a method failing in every run must stop the job")
expect(any(grepl("fake failed in all 20 spike-in runs", r$stderr, fixed = TRUE)) &&
       any(grepl("fake method exploded on call 1", r$stderr, fixed = TRUE)),
       paste("broken: stop() must name the method and its error, got:", paste(tail(r$stderr, 3), collapse = " ")))
expect(!file.exists(file.path(tmp, "fake_broken.tsv")), "broken: no output table")

# 11. run_custom_testDA in this process, on a private copy of da_custom_methods.R with fake methods added
custom_module <- function(...) {
  env <- new.env(parent = globalenv())
  sys.source(file.path(scripts, "da_custom_methods.R"), envir = env)
  fakes <- list(...)
  for (code in names(fakes)) env$falaphyl_custom_methods[[code]] <- fakes[[code]]
  env
}
wilcox_p <- function(count_table, predictor)
  apply(count_table, 1, function(v) suppressWarnings(wilcox.test(v ~ predictor, exact = FALSE)$p.value))
fake_result <- function(count_table, p, method)
  data.frame(Feature = rownames(count_table), pval = p, pval.adj = p.adjust(p, "BH"), Method = method, logFC = NA)
df_ct <- as.data.frame(ct)
spikein_cols <- c("Method", "AUC", "FPR", "FDR", "Power", "Run")

# 11a. (M5) output without a pval column: every run is reported with the reason, then the job stops
m <- custom_module(nocols = function(count_table, predictor, paired = NULL, covars = NULL)
  data.frame(Feature = rownames(count_table), p = 0.5, Method = "No pval (nocols)"))
r <- capture_run(m$run_custom_testDA(df_ct, pred, "nocols", effectSize = 4))
expect(identical(r$error, "nocols failed in all 20 spike-in runs; first error: output lacks the pval, Feature and Method columns"),
       paste("missing columns, got:", r$error))
expect(sum(grepl("WARNING: nocols failed in spike-in run [0-9]+ \\(output lacks the pval, Feature and Method columns\\)",
                 r$messages)) == 20, "missing columns: every failed run needs a WARNING with the reason")

# 11b. (M5) a method that stops with an empty message still gets a reason
m <- custom_module(silent = function(count_table, predictor, paired = NULL, covars = NULL) stop())
r <- capture_run(m$run_custom_testDA(df_ct, pred, "silent", effectSize = 4))
expect(identical(r$error, "silent failed in all 20 spike-in runs; first error: no error message (see the log above)"),
       paste("empty error message, got:", r$error))
expect(any(grepl("WARNING: silent failed in spike-in run 1 (no error message (see the log above))", r$messages, fixed = TRUE)),
       "empty error message: the WARNING should say where to look")

# 11c. (M3) a method labelled like kru would let kru's rows through the row filter, so it must stop
m <- custom_module(krulike = function(count_table, predictor, paired = NULL, covars = NULL)
  fake_result(count_table, wilcox_p(count_table, predictor), "Kruskal-Wallis (kru)"))
r <- capture_run(m$run_custom_testDA(df_ct, pred, "krulike", effectSize = 4))
expect(!is.null(r$error) && grepl("krulike", r$error, fixed = TRUE) && grepl("Kruskal-Wallis (kru)", r$error, fixed = TRUE),
       paste("a method labelled 'Kruskal-Wallis (kru)' must stop the job, got:",
             if (is.null(r$error)) paste(nrow(r$value), "rows") else r$error))

# 11d. (M5) paired: the subject factor reaches the method in every run, and the table is testDA()$table
seen <- new.env()
pfake <- function(count_table, predictor, paired = NULL, covars = NULL) {
  seen$paired <- c(seen$paired, list(paired))
  fake_result(count_table, wilcox_p(count_table, predictor), "Paired fake (pfake)")
}
m <- custom_module(pfake = pfake)
seen$paired <- list()
set.seed(5); r <- capture_run(m$run_custom_testDA(df_ct, pred, "pfake", effectSize = 4, paired = subj))
expect(is.null(r$error), paste("paired run_custom_testDA failed:", r$error))
expect(identical(colnames(r$value), spikein_cols) && nrow(r$value) == 20 && all(r$value$Method == "Paired fake (pfake)"),
       "paired run_custom_testDA: 20 runs, only the method's own rows")
expect(length(seen$paired) == 20 &&
       all(vapply(seen$paired, function(p) identical(as.character(p), as.character(subj)), logical(1))),
       "paired run_custom_testDA: the subject factor must reach the method in every spike-in run")
set.seed(5); ref <- testDA(df_ct, predictor = pred, paired = subj, tests = "zzz", args = list(zzz = list(FUN = pfake)),
                           cores = 1, effectSize = 4, verbose = FALSE)$table
expect(isTRUE(all.equal(as.data.frame(ref), r$value, check.attributes = FALSE)), "paired run_custom_testDA is not testDA()$table")

# 11e. (M5) a method that draws random numbers: under the same seed, run_custom_testDA equals
#      testDA(tests = "zzz")$table row for row, so running kru alongside does not shift the stream
rnd <- function(count_table, predictor, paired = NULL, covars = NULL) {
  p <- runif(nrow(count_table))
  p[sample(nrow(count_table), 10)] <- 1e-4
  fake_result(count_table, p, "Random fake (rnd)")
}
zzz_table <- function(seed, FUN) {
  set.seed(seed)
  as.data.frame(testDA(df_ct, predictor = pred, tests = "zzz", args = list(zzz = list(FUN = FUN)),
                       cores = 1, effectSize = 4, verbose = FALSE)$table)
}
ref <- zzz_table(11, rnd)
m <- custom_module(rnd = rnd)
set.seed(11); r <- capture_run(m$run_custom_testDA(df_ct, pred, "rnd", effectSize = 4))
expect(is.null(r$error) && identical(colnames(r$value), spikein_cols) &&
       isTRUE(all.equal(ref, r$value, check.attributes = FALSE)),
       "with a method that draws random numbers, run_custom_testDA must equal testDA(tests = \"zzz\")$table")
# the comparison does see a shift: one extra draw per call changes the table
expect(!isTRUE(all.equal(ref, zzz_table(11, function(...) { runif(1); rnd(...) }), check.attributes = FALSE)),
       "the random fake should be sensitive to a shifted random-number stream")

unlink(tmp, recursive = TRUE)
