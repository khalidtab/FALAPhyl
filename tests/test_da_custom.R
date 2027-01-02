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

new_codes <- c("abc2", "abc2r", "lin", "ma3a", "ma3p", "zic", "adxs")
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
# The table on the real data also says which group has more of the taxon (column ordering), as DAtest's tables do: the sign of
# logFC in words, at the end of the table. The taxon with the smallest p shows that the words are right.
share <- sweep(ct, 2, colSums(ct), "/")
for (code in c("lin", "ma3a", "ma3p", "zic", "adxs", "CPLM")) {
  capture.output(d <- run_custom_DA(as.data.frame(ct), pred, code))
  want <- rep(NA_character_, nrow(d)); want[which(d$logFC > 1e-8)] <- "B>A"; want[which(d$logFC < -1e-8)] <- "A>B"
  expect(identical(colnames(d), c(cols, "ordering")) && identical(d$ordering, want),
         paste("5: the column ordering of", code, "- columns", paste(colnames(d), collapse = ",")))
  if (code == "zic") { expect(all(is.na(d$ordering)), "5: zic has no fold change, so no ordering"); next }
  if (code == "ma3p") {   # for a taxon that as many samples of A as of B have, logFC is 0 up to rounding (about 1e-15): no group has more of it
    n <- t(apply(ct[d$Feature, ] > 0, 1, tapply, pred, sum)); same <- n[, "A"] == n[, "B"]
    expect(any(same & !is.na(d$logFC)) && all(is.na(d$ordering[same])) && all(d$ordering[!same] == ifelse(n[!same, "B"] > n[!same, "A"], "B>A", "A>B")),
           paste("5: ordering of ma3p must follow the number of samples that have the taxon;", sum(!is.na(d$ordering[same])), "taxa with the same number in both groups have a direction"))
  }
  top <- d$Feature[which.min(d$pval)]
  more <- if (code == "ma3p") tapply(ct[top, ] > 0, pred, mean) else tapply(share[top, ], pred, mean)
  expect(d$ordering[d$Feature == top] == if (more[["B"]] > more[["A"]]) "B>A" else "A>B", paste("5: ordering of", code, "for", top, "against its means", paste(signif(more, 3), collapse = " and ")))
}
turned <- run_custom_DA(as.data.frame(ct), factor(pred, levels = c("B", "A")), "lin"); d <- run_custom_DA(as.data.frame(ct), pred, "lin")
expect(isTRUE(all.equal(turned$logFC, -d$logFC)) && identical(turned$ordering, d$ordering) && !is.null(d$ordering), "5: with B as the first level logFC has the other sign, and ordering says the same")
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
write.table(map, txt, quote = FALSE, sep = "\t", row.names = FALSE)   # sample IDs first, as pairwise_biom.R writes it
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
expect(paste0("Paired design of A!B (subject column subject_ID): 40 of 40 samples, from the 20 of 20 subjects with samples ",
              "in both A and B; one sample per subject in each group.") %in% r$stderr, "DApair_test.R -t lin should print the paired design")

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
  # a group with a double quote in its name: the same results (the fits draw random numbers, hence the seed). Tweedieverse writes
  # the name as it is into the table that .da_tweedie() reads
  set.seed(7); r <- falaphyl_custom_methods$CPLM(rel, pred); set.seed(7); q <- falaphyl_custom_methods$CPLM(rel, factor(pred, labels = c("A", "B 6\" tube")))
  expect(identical(q, r), paste("CPLM with a double quote in the name of a group:", sum(is.na(q$logFC)), "of", nrow(q), "features have no logFC"))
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

  # 8. FALAPhyl fits ZICP, ZSCP and ZACP itself with glmmTMB, and with pairs CPLM too (subject as random effect), because
  #    Tweedieverse's own fits of them fail. Tweedieverse fits CPLM without pairs, also when CPLM's paired fit fails.
  rel <- apply(ct, 2, function(x) x / sum(x))
  with_binding <- function(name, value, env, expr) {   # swaps a binding for the time of expr, then puts it back
    locked <- bindingIsLocked(name, env); old <- get(name, envir = env)
    if (locked) unlockBinding(name, env)
    assign(name, value, envir = env)
    on.exit({ assign(name, old, envir = env); if (locked) lockBinding(name, env) }, add = TRUE)
    expr
  }
  tw_env <- environment(.da_tweedie)                    # where da_custom_methods.R defines .tweedie_glmmTMB
  tw_ns <- asNamespace("Tweedieverse")
  fake_calls <- 0
  fake_tw <- function(input_features, input_metadata, output, ...) {
    fake_calls <<- fake_calls + 1
    write_results(output, rownames(input_features))
  }
  paired_fails <- function(reason) function(x, base_model) list(table = NULL, error = reason)
  fallback_warning <- function(reason) paste0("WARNING: the paired CPLM fit (glmmTMB, subject as random effect) failed (",
    reason, "); refitting with Tweedieverse without the random effect. Method is labelled 'CPLM (unpaired fallback)'.\n")

  # 8a. a paired fit that fails falls back to one unpaired Tweedieverse fit, with a WARNING and a labelled Method
  r <- capture_run(with_binding(".tweedie_glmmTMB", paired_fails("simulated glmmTMB failure"), tw_env,
                                with_binding("Tweedieverse", fake_tw, tw_ns, CPLM(rel, pred, paired = subj))))
  expect(is.null(r$error) && fake_calls == 1, paste("a failed paired fit should be refitted once, unpaired:", r$error))
  expect(nrow(r$value) == nrow(ct) && all(r$value$Method == "CPLM (unpaired fallback)"), "fallback rows and Method label")
  expect(fallback_warning("simulated glmmTMB failure") %in% r$messages, "the fallback WARNING should carry the reason")
  # 8c. an unforeseen error in the paired fit falls back too, with a reason even when its message is empty
  for (case in list(list(function(x, base_model) stop(), "unexpected error: no error message"),
                    list(function(x, base_model) stop("boom"), "unexpected error: boom"))) {
    r <- capture_run(with_binding(".tweedie_glmmTMB", case[[1]], tw_env,
                                  with_binding("Tweedieverse", fake_tw, tw_ns, CPLM(rel, pred, paired = subj))))
    expect(is.null(r$error) && fallback_warning(case[[2]]) %in% r$messages, paste("unforeseen paired error:", case[[2]]))
  }
  # 8d. when the unpaired refit fails as well, the job stops with both reasons
  r <- capture_run(with_binding(".tweedie_glmmTMB", paired_fails("simulated glmmTMB failure"), tw_env,
                                with_binding("Tweedieverse", function(...) stop("simulated total failure"), tw_ns,
                                             CPLM(rel, pred, paired = subj))))
  expect(identical(r$error, paste0("Tweedieverse CPLM failed: simulated total failure (the paired fit had failed first: ",
                                   "simulated glmmTMB failure)")), paste("both fits failing, got:", r$error))
  if (requireNamespace("glmmTMB", quietly = TRUE)) {
    gl_ns <- asNamespace("glmmTMB")
    small <- rel[1:12, ]
    orig <- glmmTMB::glmmTMB
    # The per-feature fits, recorded: glmmTMB::glmmTMB is swapped for a wrapper that fits as usual and keeps, for each
    # call with a control argument (the per-feature fits; the probe that names the parameters has none), the model and
    # zero-inflation formulas, the parameter names, their bounds, the fitted Tweedie power, the share of zeros, the BIC
    # and the Wald p-value of predictorB.
    fits <- list()
    recorder <- function(...) {
      fit <- orig(...)
      a <- list(...)
      if (!is.null(a$control)) {
        cf <- tryCatch(coef(summary(fit))$cond, error = function(e) NULL)
        fits[[length(fits) + 1]] <<- list(formula = paste(deparse(a[[1]]), collapse = " "), zi = paste(deparse(a$ziformula), collapse = " "),
          par = names(fit$fit$par), lower = a$control$optArgs$lower, upper = a$control$optArgs$upper,
          power = 1 + stats::plogis(unname(fit$fit$par[names(fit$fit$par) == "psi"])), zeros = mean(a$data$expr == 0),
          bic = tryCatch(stats::BIC(fit), error = function(e) NA_real_),
          p = if (is.null(cf) || !"predictorB" %in% rownames(cf)) NA_real_ else cf["predictorB", "Pr(>|z|)"])
      }
      fit
    }
    # recorded(expr) runs expr with the recorder; with identity = TRUE, Tweedieverse's median comparison is replaced by
    # the identity, so the p-values the method returns are the Wald p-values of the fits it kept.
    identity_mc <- function(x, ...) data.frame(taxon = x$taxon, coef_median = x$effect_size, pval_median = x$pval)
    recorded <- function(expr, identity = TRUE) {
      fits <<- list()
      r <- capture_run(with_binding("glmmTMB", recorder, gl_ns,
                                    if (identity) with_binding("median_comparison_tweedie", identity_mc, tw_ns, expr) else expr))
      c(r, list(fits = fits))
    }
    # A fit is the paired model: the subject as random effect, Tweedieverse's offset, the given zero-inflation formula,
    # and the Tweedie power bounded to [1.01, 1.99] (psi = qlogis(power - 1)), with every other parameter free.
    paired_model <- function(f, zi) {
      psi <- f$par == "psi"
      grepl("(1 | paired)", f$formula, fixed = TRUE) && grepl("offset(log(offset))", f$formula, fixed = TRUE) && identical(f$zi, zi) &&
        sum(psi) == 1 && length(f$lower) == length(f$par) && length(f$upper) == length(f$par) &&
        isTRUE(all.equal(c(f$lower[psi], f$upper[psi]), stats::qlogis(c(0.01, 0.99)))) &&
        all(f$lower[!psi] == -Inf) && all(f$upper[!psi] == Inf) && f$power >= 1.01 - 1e-8 && f$power <= 1.99 + 1e-8
    }
    # 8e. the real paired fit: every feature, the contract, the planted signal, no fallback, and every feature fitted
    #     as the paired model without zero inflation
    r <- recorded(CPLM(rel, pred, paired = subj), identity = FALSE)
    expect(is.null(r$error) && nrow(r$value) == nrow(ct) && identical(colnames(r$value), cols) && all(r$value$Method == "CPLM") &&
           !any(grepl("WARNING", r$messages, fixed = TRUE)), paste("paired CPLM:", r$error, paste(r$messages, collapse = " ")))
    hits <- sum(r$value$pval.adj[match(enriched, r$value$Feature)] < 0.05)
    expect(hits >= 8, paste("paired CPLM found only", hits, "of 10 enriched features at pval.adj < 0.05"))
    expect(length(r$fits) == nrow(ct) && all(vapply(r$fits, paired_model, logical(1), zi = "~0")),
           paste("paired CPLM: every feature must be fitted with (1 | paired), the offset, no zero inflation and the power bounded;",
                 length(r$fits), "fits recorded"))
    # 8f. ZICP, ZSCP and ZACP, on features with no zeros, with zeros in 2.5%, 35% and 45% of the samples, and feature 1
    #     with every third sample set to zero (zero-inflated, so ZACP keeps the zero-inflated fit for it). ZICP fits the
    #     features that have zeros with zero inflation, ZSCP those with over 30% zeros, and ZACP fits both and keeps the one
    #     with the lower BIC (an NA BIC loses); each returns the Wald p-value of the fit it kept.
    zi1 <- rel[1, ]; zi1[seq(1, ncol(rel), 3)] <- 0
    zset <- rbind(rel[c(1:3, 16, 109), ], zi1 = zi1)
    zeros <- unname(rowMeans(zset == 0))
    for (code in c("ZICP", "ZSCP", "ZACP")) {
      r <- recorded(falaphyl_custom_methods[[code]](zset, pred, paired = subj))
      expect(is.null(r$error) && nrow(r$value) == nrow(zset) && all(r$value$Method == code) && !any(grepl("WARNING", r$messages, fixed = TRUE)),
             paste("paired", code, ":", r$error, paste(r$messages, collapse = " ")))
      zi <- vapply(r$fits, `[[`, "", "zi")
      want <- switch(code, ZICP = ifelse(zeros > 0, "~1", "~0"), ZSCP = ifelse(zeros > 0.3, "~1", "~0"), ZACP = rep(c("~0", "~1"), nrow(zset)))
      expect(identical(zi, want) && all(mapply(paired_model, r$fits, zi)), paste("paired", code, "fits:", paste(zi, collapse = " ")))
      kept <- seq_along(r$fits)
      if (code == "ZACP") {
        kept <- vapply(seq_len(nrow(zset)), function(k) {
          w <- which.min(c(r$fits[[2 * k - 1]]$bic, r$fits[[2 * k]]$bic))
          if (length(w) == 1 && w == 2) 2L * k else 2L * k - 1L
        }, integer(1))
        expect(identical(zi[kept], c(rep("~0", 5), "~1")), paste("paired ZACP kept:", paste(zi[kept], collapse = " ")))
      }
      p_kept <- vapply(r$fits[kept], `[[`, 0, "p")
      got <- r$value$pval[match(rownames(zset), r$value$Feature)]
      expect(!anyNA(p_kept) && isTRUE(max(abs(got - p_kept)) < 1e-12),
             paste("paired", code, "p-values:", paste(signif(got, 4), collapse = " "), "but the kept fits give", paste(signif(p_kept, 4), collapse = " ")))
    }
    # 8g. glmmTMB and median-comparison failures fall back, each with its reason in the WARNING
    reason_of <- function(name, value, env = gl_ns) {
      r <- capture_run(with_binding(name, value, env, with_binding("Tweedieverse", fake_tw, tw_ns, CPLM(small, pred, paired = subj))))
      w <- sub("\n$", "", grep("^WARNING: the paired CPLM fit", r$messages, value = TRUE))
      sub("^WARNING: the paired CPLM fit \\(glmmTMB, subject as random effect\\) failed \\((.*)\\); refitting with Tweedieverse .*$", "\\1", w)
    }
    expect(identical(reason_of("glmmTMB", function(...) stop("simulated setup failure")),
                     "glmmTMB could not set up the model: simulated setup failure"), "glmmTMB setup failure")
    expect(identical(reason_of("glmmTMB", function(..., control) if (!missing(control)) stop("simulated fit failure") else orig(...)),
                     "the mixed model failed for every feature"), "every per-feature fit failing")   # the probe has no control
    expect(identical(glmmTMB::glmmTMB, orig) && bindingIsLocked("glmmTMB", gl_ns), "the swapped glmmTMB must be restored and locked")
    expect(identical(reason_of("fitTMB", function(obj, doOptim = TRUE, ...) list(par = c(beta = 0))),
                     paste0("glmmTMB ", utils::packageVersion("glmmTMB"), " has no Tweedie power parameter named 'psi'")), "no psi")
    expect(identical(reason_of("median_comparison_tweedie", function(...) stop("simulated"), tw_ns),
                     "Tweedieverse's median comparison failed: simulated"), "median comparison failing")
    expect(identical(reason_of("median_comparison_tweedie", function(...) data.frame(), tw_ns),
                     "Tweedieverse's median comparison did not return coef_median and pval_median for each feature in order"),
           "median comparison output")
    # a feature that glmmTMB cannot fit keeps p = 1 without a fold change, and the log names it; a feature that no sample has
    # keeps p = 1 too, but glmmTMB never got it, so the log must not name it there
    odd <- rbind(rel[c(1:9, 60, 72, 88), ], absent = 0); cannot <- rownames(odd)[c(10, 12)]
    no_fit <- function(...) {
      a <- list(...)
      if (!is.null(a$control) && any(colSums(t(odd[cannot, ]) != a$data$expr) == 0)) stop("simulated fit failure")
      orig(...)
    }
    r <- capture_run(with_binding("glmmTMB", no_fit, gl_ns, CPLM(odd, pred, paired = subj)))
    expect(is.null(r$error) && identical(r$value$Feature[is.na(r$value$logFC)], c(cannot, "absent")) && all(r$value$pval[is.na(r$value$logFC)] == 1),
           paste("features that cannot be fitted:", r$error, paste(r$value$Feature[is.na(r$value$logFC)], collapse = ", ")))
    expect(paste0("WARNING: CPLM: 2 of 12 taxa not tested (p = 1), because their glmmTMB fit failed or has no standard error: ", paste(cannot, collapse = ", "), "\n") %in% r$messages,
           paste("the log must name the features that cannot be fitted:", paste(r$messages, collapse = " ")))
    # 8h. known answer: paired CPLM's p-values for features 72 and 88 (with the identity median comparison) are those of
    #     a direct glmmTMB fit with the subject as random effect, which differ from those of a fit without it. Both
    #     fitted Tweedie powers (1.80 and 1.84) are inside the bounds, so the bounded fit finds the same optimum.
    two <- rel[c(72, 88), ]
    md <- data.frame(predictor = as.character(pred), paired = subj, offset = colSums(two))  # Tweedieverse's offset
    wald <- function(f, fml) coef(summary(suppressWarnings(glmmTMB::glmmTMB(fml, data = cbind(expr = two[f, ], md),
                                                                            family = glmmTMB::tweedie(link = "log")))))$cond["predictorB", "Pr(>|z|)"]
    direct <- vapply(rownames(two), wald, 0, fml = expr ~ predictor + offset(log(offset)) + (1 | paired))
    unpaired <- vapply(rownames(two), wald, 0, fml = expr ~ predictor + offset(log(offset)))
    r <- recorded(CPLM(two, pred, paired = subj))
    got <- r$value$pval[match(rownames(two), r$value$Feature)]
    expect(min(abs(direct - unpaired)) > 0.05 && is.null(r$error) && isTRUE(max(abs(got - direct)) < 1e-4),
           paste("paired CPLM, features 72 and 88: p", paste(signif(got, 6), collapse = " "), "but the direct paired fit gives",
                 paste(signif(direct, 6), collapse = " "), "and the unpaired fit", paste(signif(unpaired, 6), collapse = " ")))
    # 8i. without pairs: ZICP, ZSCP and ZACP are the same fits without the subject, and their label names glmmTMB.
    #     Tweedieverse, whose zero-inflated fits need a function that the package cplm no longer has, is not called.
    no_tweedieverse <- function(...) stop("Tweedieverse must not be called")
    plain_model <- function(f, zi) !grepl("paired", f$formula) && paired_model(modifyList(f, list(formula = paste(f$formula, "+ (1 | paired)"))), zi)
    for (code in c("ZICP", "ZSCP", "ZACP")) {
      r <- with_binding("Tweedieverse", no_tweedieverse, tw_ns, recorded(falaphyl_custom_methods[[code]](zset, pred)))
      expect(is.null(r$error) && nrow(r$value) == nrow(zset) && identical(colnames(r$value), cols) && all(r$value$Method == paste(code, "(glmmTMB)")) &&
             !length(grep("WARNING", r$messages)), paste("unpaired", code, ":", r$error, paste(r$messages, collapse = " ")))
      zi <- vapply(r$fits, `[[`, "", "zi")
      want <- switch(code, ZICP = ifelse(zeros > 0, "~1", "~0"), ZSCP = ifelse(zeros > 0.3, "~1", "~0"), ZACP = rep(c("~0", "~1"), nrow(zset)))
      expect(identical(zi, want) && all(mapply(plain_model, r$fits, zi)), paste("unpaired", code, "fits:", paste(zi, collapse = " ")))
    }
    # ZICP gives a feature without zero inflation the result of the fit without it, which is ZSCP's: the features that every sample
    # has, and features whose zeros are no more than the model expects (2, 45 and 106; with the subject 2, 42 and 49). Fitted with
    # zero inflation, such a feature can have no standard error, and it got p = 1 without a fold change.
    as_zscp <- function(tab, what, ...) {
      r <- lapply(c("ZICP", "ZSCP"), function(code) recorded(falaphyl_custom_methods[[code]](tab, pred, ...))$value[c("Feature", "pval", "logFC")])
      lost <- is.na(r[[1]]$logFC) & !is.na(r[[2]]$logFC)
      expect(nrow(r[[1]]) == nrow(tab) && !any(lost), paste("ZICP gave no result for", what, "-", paste0(sub("^.*; ", "", r[[1]]$Feature[lost]), ": p = ",
             signif(r[[1]]$pval[lost], 3), ", without zero inflation ", signif(r[[2]]$pval[lost], 3), collapse = "; ")))
      expect(identical(r[[1]], r[[2]]), paste("ZICP must give the result of the fit without zero inflation for", what))
    }
    with_rest <- function(j) rbind(rel[j, ], rest = colSums(rel[-j, ]))            # the offsets of the whole table
    as_zscp(rel[rowSums(rel == 0) == 0, ], "features that every sample has")
    as_zscp(with_rest(c(1, 2, 45, 106)), "features with no more zeros than the model expects")
    as_zscp(with_rest(c(1, 2, 42, 49)), "features with no more zeros than the model expects, with the subject", paired = subj)
    # known answer: features 60 and 111 have a zero in one sample only, so ZSCP gives the p-values of a direct glmmTMB fit without
    # zero inflation. Their fitted Tweedie powers are inside the bounds (features 72 and 88 reach them without the subject).
    two <- rel[c(60, 111), ]; md$offset <- colSums(two)
    direct <- vapply(rownames(two), wald, 0, fml = expr ~ predictor + offset(log(offset)))
    with_subject <- vapply(rownames(two), wald, 0, fml = expr ~ predictor + offset(log(offset)) + (1 | paired))
    r <- with_binding("Tweedieverse", no_tweedieverse, tw_ns, recorded(falaphyl_custom_methods$ZSCP(two, pred)))
    got <- r$value$pval[match(rownames(two), r$value$Feature)]
    expect(max(abs(direct - with_subject)) > 0.01 && is.null(r$error) && isTRUE(max(abs(got - direct)) < 1e-4),
           paste("unpaired ZSCP, features 60 and 111: p", paste(signif(got, 6), collapse = " "), "but the direct fit gives",
                 paste(signif(direct, 6), collapse = " "), "and the fit with the subject", paste(signif(with_subject, 6), collapse = " "), r$error))
    # their paired fit failing: refitted with glmmTMB without the subject, not with Tweedieverse
    no_pairs <- function(...) if (grepl("(1 | paired)", paste(deparse(list(...)[[1]]), collapse = " "), fixed = TRUE)) stop("simulated setup failure") else orig(...)
    r <- capture_run(with_binding("Tweedieverse", no_tweedieverse, tw_ns, with_binding("glmmTMB", no_pairs, gl_ns, falaphyl_custom_methods$ZICP(zset, pred, paired = subj))))
    expect(is.null(r$error) && all(r$value$Method == "ZICP (unpaired fallback)") && min(r$value$pval) < 1 &&
           paste0("WARNING: the paired ZICP fit (glmmTMB, subject as random effect) failed (glmmTMB could not set up the model: simulated setup failure); ",
                  "refitting with glmmTMB without the random effect. Method is labelled 'ZICP (unpaired fallback)'.\n") %in% r$messages,
           paste("ZICP's paired fit failing:", r$error, paste(r$messages, collapse = " ")))
    r <- capture_run(with_binding("glmmTMB", function(...) stop("simulated setup failure"), gl_ns, falaphyl_custom_methods$ZACP(zset, pred)))
    expect(identical(r$error, "glmmTMB ZACP failed: glmmTMB could not set up the model: simulated setup failure"), paste("unpaired ZACP failing:", r$error))
    # the spike-in, on 30 taxa of which six have more than 30% zeros
    few <- ct[c(1:24, 109:114), ]; few[25:30, seq(1, ncol(few), 2)] <- 0
    for (code in c("ZICP", "ZSCP", "ZACP")) {
      r <- capture_run(run_custom_testDA(few, pred, code, effectSize = 4, R = 2))
      expect(is.null(r$error) && nrow(r$value) == 2 && all(r$value$Method == paste(code, "(glmmTMB)")) && !length(grep("WARNING", r$messages)),
             paste("spike-in of unpaired", code, ":", r$error, paste(r$messages, collapse = " ")))
    }
  }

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


  # 9d. (M3) a bare stop() gets a reason that says where to look, never a dangling "failed: "
  r <- with_fake_tweedie(function(...) stop(), CPLM(ct, pred))
  expect(grepl("Tweedieverse CPLM failed: no error message (see Tweedieverse log above)", r$error, fixed = TRUE),
         paste("empty error message, got:", r$error))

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
}

# 10. A custom method that fails in some spike-in runs does not abort the effect-size job: kru runs
#     alongside it (testDA keeps kru when zzz is among the tests), DAtest drops the failed runs, and the
#     method's own error is in stderr. Failing in every run stops run_custom_testDA() with the method's name and its error (the job then leaves the method out: part 15).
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
expect(r$status != 0, "a method failing in every run must stop run_custom_testDA()")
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

# 11a. (M5) output without a pval column: every run is reported with the reason, then run_custom_testDA() stops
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
       paste("a method labelled 'Kruskal-Wallis (kru)' must stop run_custom_testDA(), got:",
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

# 11f. run_custom_testDA passes R (paired_DA_runs) to testDA
m <- custom_module(pfake = pfake)
seen$paired <- list()
set.seed(5); r <- capture_run(m$run_custom_testDA(df_ct, pred, "pfake", effectSize = 4, paired = subj, R = 2))
expect(is.null(r$error) && nrow(r$value) == 2 && identical(as.integer(r$value$Run), 1:2) && length(seen$paired) == 2 &&
       all(vapply(seen$paired, function(p) identical(as.character(p), as.character(subj)), logical(1))),
       paste("run_custom_testDA(R = 2) should give 2 spike-in runs, each with the subject factor:", r$error))

# 12. Taxa that few samples have, as an ASV table has them: the fixture's first 30 taxa and four more, which are found in one
#     sample, in some samples of B, in the two samples of one subject, and in the four samples with the fewest reads.
shallow <- map$subject_ID %in% c("subj05", "subj06")
st <- ct[1:30, ]
st[, shallow] <- ceiling(st[, shallow] * 400 / rep(colSums(st[, shallow]), each = nrow(st)))
found_in <- function(samples, reads) replace(numeric(ncol(st)), samples, reads)
sparse <- c("OneSample", "OneGroup", "OneSubject", "Shallow")
st <- rbind(st, OneSample = found_in(which(pred == "A")[8], 900),
            OneGroup = found_in(which(pred == "B")[7:17], c(40, 85, 120, 60, 200, 45, 77, 150, 33, 90, 310)),
            OneSubject = found_in(which(subj == "subj03"), c(500, 340)), Shallow = found_in(which(shallow), c(90, 60, 75, 110)))
expect(all(colSums(st)[shallow] < 1000) && all(colSums(st)[!shallow] > 1000), "12: the four shallow samples must be the ones under 1000 reads")

# 12a. zic: ZicoSeq cuts the highest 3% of a taxon's proportions and stops when nothing is left of a taxon (of 40 samples,
#      one that has it). Such a taxon gets p = 1 and is named; the others get ZicoSeq's p without it.
for (paired_fit in c(FALSE, TRUE)) {
  s12 <- if (paired_fit) subj
  capture.output({ set.seed(1); r <- capture_run(falaphyl_custom_methods$zic(st, pred, paired = s12))
                   set.seed(1); ref <- falaphyl_custom_methods$zic(st[rownames(st) != "OneSample", ], pred, paired = s12) })
  expect(is.null(r$error), paste("12a: zic must not stop on a taxon found in one sample:", r$error))
  expect(identical(r$value$Feature, rownames(st)) && r$value["OneSample", "pval"] == 1 && r$value["OneSample", "pval.adj"] == 1 &&
         identical(r$value[ref$Feature, "pval"], ref$pval) && identical(r$value[ref$Feature, "pval.adj"], ref$pval.adj) && any(ref$pval < 0.05),
         "12a: zic must give p = 1 to the taxon found in one sample, and ZicoSeq's p to the others")
  expect("WARNING: zic: 1 of 34 taxa not tested (p = 1), because too few samples have them for ZicoSeq: OneSample\n" %in% r$messages,
         paste("12a: zic must name the taxon it cannot test:", paste(r$messages, collapse = " ")))
  capture.output(r <- capture_run(run_custom_testDA(as.data.frame(st), pred, "zic", effectSize = 4, paired = s12, R = 2)))
  expect(is.null(r$error) && nrow(r$value) == 2, paste("12a: zic must finish its spike-in runs:", r$error))
}
# a table whose taxa are each found in one sample, and one with a sample that has reads of such a taxon only
one_each <- diag(40) * 50; dimnames(one_each) <- list(paste0("T", 1:40), colnames(st))
r <- capture_run(falaphyl_custom_methods$zic(one_each, pred))
expect(is.null(r$error) && nrow(r$value) == 40 && all(r$value$pval == 1), paste("12a: no taxon can be tested:", r$error))
only <- st; only[, 8] <- 0; only["OneSample", 8] <- 900
capture.output(r <- capture_run(falaphyl_custom_methods$zic(only, pred)))
expect(is.null(r$error) && any(r$value$pval < 0.05), paste("12a: a sample with reads of a taxon that is left out only:", r$error))
expect(paste0("WARNING: zic: 1 of 40 samples left out, because they have no reads of the tested taxa: ", colnames(st)[8], "\n") %in% r$messages,
       paste("12a: zic must name the sample it leaves out:", paste(r$messages, collapse = " ")))

# 12b. paired abc2: taxa without reads in the samples of the fit. ANCOM-BC2 leaves out samples below lib_cut, and FALAPhyl
#      the samples without a value of a covariate; the taxon found only there gets p = 1 and a note, and the job goes on.
#      ANCOMBC 2.16.0, as the pipeline has it, when this computer has it.
abc2_lib <- find_lib("FALAPHYL_ANCOMBC_LIB", "test-rlib-ancombc")
tsv12 <- file.path(tmp, "sparse", "A!B.tsv"); dir.create(dirname(tsv12))
write.table(t(st), tsv12, quote = FALSE, sep = "\t", col.names = NA)
map12 <- map; map12$age <- ifelse(map12$subject_ID == "subj03", NA, match(map12$subject_ID, sort(unique(map12$subject_ID))) + 40)
write.table(map12, sub("tsv$", "txt", tsv12), quote = FALSE, sep = "\t", row.names = FALSE)
abc2_paired <- function(script, settings, extra = character()) {
  out <- file.path(tmp, "sparse", "out.tsv"); unlink(out)
  r <- run_script(file.path(scripts, script), c("-i", shQuote(tsv12), "-m", shQuote(sub("tsv$", "txt", tsv12)), "-c", "condition", "-s", "0", "-r", "0", "-a", "0",
    "-u", "subject_ID", "-t", "abc2", "-o", shQuote(out), paste0("--abc2=", shQuote(settings)), paste0("--abc2_mapping=", shQuote(sub("tsv$", "txt", tsv12))), extra), first_libs = abc2_lib)
  c(r, list(table = if (file.exists(out)) read.delim(out, check.names = FALSE)))
}
for (case in list(list("Shallow", '{"lib_cut": 1000}'), list("OneSubject", '{"covariates": "age"}'))) {
  r <- abc2_paired("DApair_test.R", case[[2]])
  expect(r$status == 0, paste("12b: paired abc2 with", case[[2]], "stopped:", paste(tail(r$stderr, 3), collapse = " ")))
  row <- r$table[r$table$Feature == case[[1]], ]
  expect(setequal(r$table$Feature, rownames(st)) && !anyNA(r$table$pval) && row$pval == 1 && any(r$table$pval < 0.05) &&
         grepl("no reads in the samples of this fit", row$note, fixed = TRUE),
         paste("12b: paired abc2 with", case[[2]], ": every taxon, and p = 1 with a note for", case[[1]], ":", row$pval, row$note))
  r <- abc2_paired("DApair_effectsize.R", case[[2]], c("-e", "4", "--runs", "2"))
  expect(r$status == 0 && nrow(r$table) == 2, paste("12b: the spike-in runs of paired abc2 with", case[[2]], ":", paste(tail(r$stderr, 3), collapse = " ")))
}

# 12c. Every method that FALAPhyl adds, unpaired and paired, on the table with the four sparse taxa: a p-value for every taxon
#      on the real data (never a small one for the taxon that one sample has), and both of two spike-in runs. In a process of
#      its own, for ANCOMBC 2.16.0 (about 2 minutes).
all_script <- file.path(tmp, "all_methods.R"); all_in <- file.path(tmp, "all_in.rds"); all_out <- file.path(tmp, "all_out.rds")
saveRDS(list(st = as.data.frame(st), pred = pred, subj = subj), all_in)
writeLines(c('a <- commandArgs(TRUE); suppressMessages(library(DAtest)); for (f in c("da_custom_methods.R", "model_utils.R", "ancombc2_formula.R")) source(file.path(a[1], f))',
  'x <- readRDS(a[2]); out <- list(); run <- function(e) tryCatch(suppressWarnings(suppressMessages(e)), error = conditionMessage)',
  'for (code in names(falaphyl_custom_methods)) for (design in c("unpaired", "paired")) {',
  '  s <- if (design == "paired") x$subj; set.seed(1234)',
  '  capture.output({ real <- run(run_custom_DA(x$st, x$pred, code, paired = s)); spike <- run(run_custom_testDA(x$st, x$pred, code, effectSize = 4, paired = s, R = 2)) })',
  '  out[[paste(design, code)]] <- list(real = real, spike = spike)', '}', 'saveRDS(out, a[3])'), all_script)
r <- run_script(all_script, shQuote(c(scripts, all_in, all_out)), first_libs = abc2_lib)
expect(r$status == 0, paste("12c: the added methods on sparse taxa:", paste(tail(r$stderr, 3), collapse = " ")))
sparse_runs <- readRDS(all_out)
expect(length(sparse_runs) == 2 * length(falaphyl_custom_methods), "12c: every added method, unpaired and paired")
for (k in names(sparse_runs)) {
  v <- sparse_runs[[k]]$real; s <- sparse_runs[[k]]$spike
  expect(is.data.frame(v) && setequal(v$Feature, rownames(st)) && !anyNA(v$pval) && !any(grepl("fallback", v$Method)),
         paste("12c:", k, "on the real data:", if (is.data.frame(v)) paste(nrow(v), "rows,", sum(is.na(v$pval)), "without p,", v$Method[1]) else v))
  expect(v$pval[v$Feature == "OneSample"] > 0.3, paste("12c:", k, "- p of the taxon that one sample has:", signif(v$pval[v$Feature == "OneSample"], 3)))
  expect(is.data.frame(s) && nrow(s) == 2 && all(s$AUC >= 0 & s$AUC <= 1), paste("12c:", k, "in the spike-in runs:", if (is.data.frame(s)) paste(nrow(s), "of 2 runs") else s))
}

# 13. Paired ma3p, with one sample per subject in each group. A taxon that is found in the second sample of a subject and not
#     in the first, or the other way round, in every subject whose samples differ: the subject as random effect gives
#     p-values near 1 (or, with few such subjects, far too small ones), the subject as fixed effect gives usable ones.
of_A <- which(pred == "A"); of_B <- which(pred == "B"); of_B <- of_B[match(subj[of_A], subj[of_B])]   # pairs: of_A[i] and of_B[i]
found_in <- function(...) { v <- setNames(numeric(ncol(ct)), colnames(ct)); v[c(...)] <- 50; v }
pr <- rbind(ct[1:40, ], AllGain = found_in(of_B), SevenGain = found_in(of_B[1:7], of_A[8:20], of_B[8:20]), FourLose = found_in(of_A[1:4], of_A[6:20], of_B[6:20]))
r <- capture_run(run_custom_DA(as.data.frame(pr), pred, "ma3p", paired = subj))
p <- setNames(r$value$pval, r$value$Feature)
expect(is.null(r$error) && p[["AllGain"]] < 1e-4 && p[["SevenGain"]] < 0.05 && p[["FourLose"]] > 0.1,
       paste("13: paired ma3p on taxa gained by 20 and 7 subjects, and lost by 4: p", paste(signif(p[c("AllGain", "SevenGain", "FourLose")], 3), collapse = " "), r$error))
# MaAsLin 3's notes on its fits are in the log, with the taxa: here the taxa that every sample has, which have no prevalence model
everywhere <- rownames(pr)[rowSums(pr == 0) == 0]
note <- grep("All logistic values are the same", r$messages, value = TRUE)
expect(length(note) == 1 && grepl(sprintf("ma3p: MaAsLin 3's note on %d of %d taxa", length(everywhere), nrow(pr)), note, fixed = TRUE) && grepl(everywhere[1], note, fixed = TRUE) &&
       !length(grep("small_random_effects", r$messages)), paste("13: MaAsLin 3's notes in the log:", paste(r$messages, collapse = " | ")))
# Taxa found in the same samples have the same prevalence p-value, to the last digit: the AUC of the spike-ins ranks them
twins <- rbind(pr[c(1:30, which(rowSums(pr == 0) %in% 5:30)), ], t(vapply(1:6, function(k) found_in(of_A[1:12], of_B[3:9]) * k, numeric(ncol(ct))))); rownames(twins) <- paste0("t", seq_len(nrow(twins)))
r <- falaphyl_custom_methods$ma3p(twins, pred)
expect(length(unique(tail(r$pval, 6))) == 1 && tail(r$pval, 1) < 1 && identical(r$pval, signif(r$pval, 10)), paste("13: ma3p's p-values of taxa found in the same samples:", paste(format(tail(r$pval, 6), digits = 17), collapse = " ")))

# 14. lin when samples differ in reads. LinDA puts a small number in place of every zero: 0.5 when the groups have about the same reads, else one in
#     proportion to the sample's reads (imputation). 0.5 is a larger share of a sample with few reads, so rare taxa would seem more common in the group
#     with fewer reads. MicrobiomeStat 1.4 prints which of the two a table needs, and then always adds 0.5. lin must do what it prints.
no_difference <- function(taxa, reads) {   # counts of samples that differ by chance only
  level <- rnorm(taxa, 0, 2)
  y <- sapply(reads, function(n) rmultinom(1, n, exp(level + rnorm(taxa, 0, 1.3)) * rbinom(taxa, 1, 0.75)))
  dimnames(y) <- list(paste0("t", 1:taxa), paste0("s", seq_along(reads)))
  y[rowSums(y) > 0, ]
}
linda_itself <- function(y, g, s, ...) {   # the package's p-values, and what it prints about the zeros
  meta <- data.frame(g = g, row.names = colnames(y)); if (!is.null(s)) meta$s <- s
  said <- capture.output(r <- capture_run(suppressWarnings(MicrobiomeStat::linda(y, meta, if (is.null(s)) "~g" else "~g + (1|s)", ...))))
  list(p = .min_bonferroni(sapply(r$value$output, function(o) o$pvalue)), imputes = any(grepl("^Imputation", c(said, r$messages))))
}
set.seed(14)
AB <- factor(rep(c("A", "B"), each = 15)); reads <- seq(12000, 30000, length.out = 15); spread <- exp(seq(log(1000), log(50000), length.out = 15))
own <- cbind(diag(floor(reads / 2)), matrix(0, 15, 15)); rownames(own) <- paste0("own", 1:15)
tables <- list(
  "the same reads in A and B" = list(no_difference(300, c(reads, reads)), AB),
  "a third of the reads in A" = list(no_difference(300, c(reads / 3, reads)), AB),
  "a third of the reads in C only" = list(no_difference(300, c(reads, reads, reads / 3)), factor(rep(c("A", "B", "C"), each = 15))),
  # the subjects differ so much in reads that only the model with the subject sees the difference within them
  "pairs, fewer reads in A" = list(no_difference(60, c(0.6 * spread, spread)), AB, factor(rep(1:15, 2))),
  # half of the reads of each sample in A are of a taxon that only this sample has. LinDA cuts each taxon's highest 3% before it looks at the reads, so A has fewer
  "as many reads in A, half of them cut" = list(rbind(no_difference(300, c(reads / 2, reads)), own), AB))
for (k in names(tables)) {
  y <- tables[[k]][[1]]; g <- tables[[k]][[2]]; s <- if (length(tables[[k]]) == 3) tables[[k]][[3]]
  package <- linda_itself(y, g, s)
  expect(package$imputes == (k != "the same reads in A and B"), paste0("14: ", k, ": the package says ", if (!package$imputes) "not ", "to impute, so the table does not test what it should"))
  want <- if (package$imputes) linda_itself(y, g, s, adaptive = FALSE, zero.handling = "imputation")$p else package$p
  r <- run_custom_DA(as.data.frame(y), g, "lin", paired = s)
  expect(identical(r$Feature, rownames(y)) && identical(r$pval, want),
         sprintf("14: %s: lin must give the p-values of linda() %s; %d of %d differ, by up to %.2g", k, if (package$imputes) "with imputation" else "as it is", sum(r$pval != want), nrow(y), max(abs(r$pval - want))))
  if (k == "a third of the reads in A") {
    half <- p.adjust(linda_itself(y, g, s, adaptive = FALSE, zero.handling = "pseudo-count")$p, "BH")
    expect(sum(half < 0.05) >= 10 && !any(r$pval.adj < 0.05), sprintf("14: %s and no difference: %d taxa with pval.adj < 0.05 from lin, %d when 0.5 is added", k, sum(r$pval.adj < 0.05), sum(half < 0.05)))
  }
}
# samples with the very same reads (here one each): the test of the reads has no p-value, and linda() itself stops
expect(identical(suppressWarnings(.lin_zeros(.da_prep(matrix(1, 1, 4), c("A", "A", "B", "B")))), "pseudo-count"), "14: samples with the same reads need no imputation")

# 15. DAtest's own methods in the spike-in step: run_datest_testDA(). Each method is scored in a job of its own. Alone, a method that
#     fails in one run stops testDA() ("task 7 failed"), so a companion that always works runs beside it, and its rows are taken out again.
quiet <- function(expr) { capture.output(r <- capture_run(suppressWarnings(expr))); r }
unscored <- function(expr) quiet(tryCatch({ expr; NULL }, error = identity))$value   # the error itself, with its class
with_da <- function(name, f, expr) {   # another function in place of DAtest's for the time of expr
  ns <- asNamespace("DAtest"); old <- get(name, envir = ns); unlockBinding(name, ns); assign(name, f, envir = ns)
  on.exit({ assign(name, old, envir = ns); lockBinding(name, ns) })
  force(expr)
}
# 15a. the table of a method that works is testDA()'s own, also when it draws random numbers (sam, per, adx) or gives two rows a run (adx)
for (x in list(list("ttt", NULL), list("msf", NULL), list("sam", NULL), list("adx", NULL), list("per", NULL), list("ds2x", NULL), list("erq2", NULL), list("lli", subj), list("sam", subj))) {
  set.seed(15); want <- quiet(testDA(df_ct, predictor = pred, paired = x[[2]], tests = c("kru", x[[1]]), effectSize = 4, R = 3, cores = 1))$value
  set.seed(15); got <- quiet(run_datest_testDA(df_ct, pred, x[[1]], 4, paired = x[[2]], R = 3))
  what <- paste0("15a: ", x[[1]], if (!is.null(x[[2]])) " with pairs")
  expect(is.null(got$error) && identical(colnames(got$value$table), spikein_cols) && nrow(got$value$table) == (if (x[[1]] == "adx") 6 else 3) &&
         isTRUE(all.equal(as.data.frame(want$table), got$value$table, check.attributes = FALSE)), paste(what, "must give testDA()'s own table:", got$error))
  expect(isTRUE(all.equal(want$results, got$value$results)) && !any(grepl("WARNING", got$messages)), paste(what, "must give testDA()'s own results, without a WARNING"))
}
#      With the effect size 1 nothing is spiked, so the score is minus the FDR. testDA() gives only the first method of each run a power (0), and
#      without a power there is no score: here every method has the power 0, also sam and adx (the companion is the first then) and the added ones
for (code in c("wil", "sam", "adx", "lin")) {
  set.seed(15); got <- quiet(if (code == "lin") run_custom_testDA(df_ct, pred, code, 1, R = 3) else run_datest_testDA(df_ct, pred, code, 1, R = 3))$value
  if (code == "lin") expect(nrow(got) == 3 && all(got$Power == 0), paste("15a: lin with the effect size 1: the power is", paste(got$Power, collapse = ", "))) else {
    set.seed(15); want <- as.data.frame(quiet(testDA(df_ct, predictor = pred, tests = code, effectSize = 1, R = 3, cores = 1))$value$table)
    expect(isTRUE(all.equal(want[-5], got$table[-5], check.attributes = FALSE)) && all(got$table$Power == 0) && all(want$Power[!duplicated(want$Run)] == 0),
           paste("15a:", code, "with the effect size 1: the power is", paste(got$table$Power, collapse = ", "), "and testDA()'s", paste(want$Power, collapse = ", ")))
  }
}
#      samr's own sort, which SAMseq (sam) uses, never ends when several numbers are the same in single precision, as these twelve. In a run of sam it
#      is a matter of chance, so the job of one method could keep the whole ranking waiting. R's rank() takes its place, and gives the same ranks
ranks_of <- function() get("rankcol", envir = asNamespace("samr"))
ranks_child <- file.path(tmp, "ranks.R")   # in a process of its own: here run_datest_testDA() has put the new function in place already
writeLines(c(sprintf("source(%s)", deparse(file.path(scripts, "da_custom_methods.R"))), "f <- function() get(\"rankcol\", envir = asNamespace(\"samr\"))", "set.seed(1); x <- matrix(rpois(4000, 50) + runif(4000), 40)",
  "old <- f()(x); da_repair_sam(); cat(\"SAME\", identical(old, f()(x)), identical(f()(x[1, , drop = FALSE]), matrix(1L, 1, 100)), \"\\n\")"), ranks_child)
r <- run_script(ranks_child, character()); expect(r$status == 0 && "SAME TRUE TRUE " %in% r$stdout, paste("15a: the ranks of samr's sort and of R:", paste(c(r$stdout, tail(r$stderr, 2)), collapse = " | ")))
expect(identical(ranks_of()(cbind(1 + 1:12 * 1e-9, 12:1)), cbind(1:12, 12:1)), "15a: numbers that are the same in single precision must get their ranks")
e <- tryCatch(ranks_of()(cbind(c(1, NaN))), error = identity)   # the numbers of a sample whose sequencing depth samr estimates as 0
expect(inherits(e, "error") && grepl("sequencing depth", conditionMessage(e), fixed = TRUE), "15a: numbers that are missing must stop sam, as in samr")
for (f in c("DA_test.R", "DApair_test.R")) expect(any(grepl("da_repair_sam()", readLines(file.path(scripts, f)), fixed = TRUE)), paste("15a:", f, "must put R's rank() in the place of samr's sort too"))
# 15b. ds2x, ere2 and erq2 need a taxon that every sample has. Their own errors do not say so ("offsets must be finite values")
gaps <- df_ct; for (i in seq_len(nrow(gaps))) gaps[i, 1 + i %% ncol(gaps)] <- 0
for (code in c("ds2x", "ere2", "erq2")) {
  e <- unscored(run_datest_testDA(gaps, pred, code, 4, R = 2))
  expect(inherits(e, "da_unscored") && identical(conditionMessage(e), paste(code, "needs at least one taxon that every sample has, and the spike-in tables have none")), paste("15b:", conditionMessage(e)))
}
r <- quiet(run_datest_testDA(gaps, pred, "erq2", 4, R = 2))
expect(sum(grepl("WARNING: erq2 failed in spike-in run [12] \\(offsets must be finite values\\); DAtest drops this run[.]", r$messages)) == 2, paste("15b: each run that failed must be in the log, with the method's own error:", paste(r$messages, collapse = " | ")))
#      That reason only when it is the reason: with taxa in every sample, another error is given as it is
e <- with_da("DA.erq2", function(...) stop("an odd failure"), unscored(run_datest_testDA(df_ct, pred, "erq2", 4, R = 2)))
expect(any(rowSums(df_ct == 0) == 0) && inherits(e, "da_unscored") && identical(conditionMessage(e), "erq2 failed in all 2 spike-in runs; first error: an odd failure"), paste("15b: another error of erq2:", conditionMessage(e)))
# 15c. a method that fails in some runs is scored on the others, as DAtest itself does when several methods run together
set.seed(15); whole <- quiet(run_datest_testDA(df_ct, pred, "wil", 4, R = 5))$value$table
calls <- 0; real_wil <- DAtest::DA.wil
set.seed(15); r <- with_da("DA.wil", function(...) { calls <<- calls + 1; if (calls %in% c(2, 5)) stop("odd failure ", calls); real_wil(...) }, quiet(run_datest_testDA(df_ct, pred, "wil", 4, R = 5)))
expect(is.null(r$error) && calls == 5 && isTRUE(all.equal(r$value$table, whole[c(1, 3, 4), ], check.attributes = FALSE)), paste("15c: the runs that worked must be scored as ever:", r$error))
for (text in c("odd failure", "cannot allocate vector of size 2.0 Gb")) {   # a fault of the computer stops the job, also in a single run
  calls <- 0
  e <- with_da("DA.wil", function(...) { calls <<- calls + 1; if (calls == 2) stop(text); real_wil(...) }, unscored(run_datest_testDA(df_ct, pred, "wil", 4, R = 3)))
  expect(identical(is.null(e), text == "odd failure") && !inherits(e, "da_unscored"), paste("15c:", text, "in one run"))
}
expect(any(grepl("WARNING: wil failed in spike-in run 2 (odd failure 2); DAtest drops this run.", r$messages, fixed = TRUE)) && any(grepl("WARNING: wil failed in 2 of 5 spike-in runs; the table has 3 runs.", r$messages, fixed = TRUE)),
       paste("15c: the log must say which runs failed:", paste(r$messages, collapse = " | ")))
#      a run that gives neither a table nor an error is missing too, and the log says so
calls <- 0; r <- with_da("DA.wil", function(...) { calls <<- calls + 1; if (calls == 2) NULL else real_wil(...) }, quiet(run_datest_testDA(df_ct, pred, "wil", 4, R = 3)))
expect(is.null(r$error) && nrow(r$value$table) == 2 && any(grepl("WARNING: wil failed in 1 of 3 spike-in runs; the table has 2 runs.", r$messages, fixed = TRUE)),
       paste("15c: a run without a result:", r$error, paste(r$messages, collapse = " | ")))
# 15d. a method that fails in every run is left out of the ranking, with its first error. When the computer is the reason (memory, disk, a
#      missing package), the job stops instead, so that Snakemake tries it again. The same for the methods that FALAPhyl adds
broken <- function(text) function(...) stop(text)
by_added <- function(text) { m <- custom_module(odd = broken(text)); unscored(m$run_custom_testDA(df_ct, pred, "odd", effectSize = 4, R = 3)) }
by_datest <- function(text) with_da("DA.wil", broken(text), unscored(run_datest_testDA(df_ct, pred, "wil", 4, R = 3)))
for (x in list(list(by_datest, "wil"), list(by_added, "odd"))) {
  e <- x[[1]]("an odd failure")
  expect(inherits(e, "da_unscored") && identical(conditionMessage(e), paste(x[[2]], "failed in all 3 spike-in runs; first error: an odd failure")), paste("15d:", conditionMessage(e)))
  for (text in c("cannot allocate vector of size 2.0 Gb", "std::bad_alloc", "write failed: No space left on device", "cannot open the connection", "cannot fork, possible reason: Cannot allocate memory", "there is no package called 'glmmTMB'")) {
    e <- x[[1]](text)
    expect(inherits(e, "error") && !inherits(e, "da_unscored") && grepl(text, conditionMessage(e), fixed = TRUE), paste("15d: a fault of the computer must stop the job:", text))
  }
}
#      R and the packages have more words for such faults. An error of the method itself is none of them
faults <- c("vector memory limit of 16.0 Gb reached, see mem.maxVSize()", "'R_Calloc' could not allocate memory (8000000000 of 8 bytes)", "'R_Realloc' could not re-allocate memory (8000000000 bytes)",
            "arma::memory::acquire(): out of memory", "Memory allocation fail in function 'MakeADFunObject'", "C stack usage  7971092 is too close to the limit", "error writing to connection",
            "limma package required", "limma and statmod packages required", "glmmTMB ZICP failed: glmmTMB is not installed", "namespace 'rlang' 1.0.0 is being loaded, but >= 1.1.0 is required",
            "lazy-load database '/opt/conda/lib/R/library/limma/R/limma.rdb' is corrupt", "unable to load shared object '/opt/conda/lib/R/library/limma/libs/limma.so'")
own <- c("offsets must be finite values", "every gene contains at least one zero, cannot compute log geometric means", "system is computationally singular", "contrasts can be applied only to factors with 2 or more levels",
         "evaluation nested too deeply: infinite recursion / options(expressions=)?", "NA/NaN/Inf in foreign function call (arg 1)", "needs at least one taxon that every sample has, and the spike-in tables have none")
expect(all(.machine_fault(faults)), paste("15d: not seen as a fault of the computer:", paste(faults[!.machine_fault(faults)], collapse = " | ")))
expect(!any(.machine_fault(own)), paste("15d: taken for a fault of the computer:", paste(own[.machine_fault(own)], collapse = " | ")))
#      also when only a later run has it, and when the message of the error is not one line of text
later <- function() { n <- 0; function(...) { n <<- n + 1; stop(if (n == 3) "cannot allocate vector of size 2.0 Gb" else "an odd failure") } }
parts <- function(text) function(...) stop(structure(class = c("odd", "error", "condition"), list(message = text, call = NULL)))
for (e in list(with_da("DA.wil", later(), unscored(run_datest_testDA(df_ct, pred, "wil", 4, R = 3))), { m <- custom_module(odd = later()); unscored(m$run_custom_testDA(df_ct, pred, "odd", effectSize = 4, R = 3)) },
               with_da("DA.wil", parts(c("the fit failed:", "cannot allocate vector of size 2.0 Gb")), unscored(run_datest_testDA(df_ct, pred, "wil", 4, R = 3)))))
  expect(inherits(e, "error") && !inherits(e, "da_unscored") && grepl("cannot allocate", conditionMessage(e), fixed = TRUE), paste("15d: a fault of the computer behind another message:", conditionMessage(e)))
for (x in list(list(c("the fit", "failed"), "the fit failed"), list("caf\xe9 failed", "caf? failed"), list(character(), "no error message (see the log above)"))) {
  e <- with_da("DA.wil", parts(x[[1]]), unscored(run_datest_testDA(df_ct, pred, "wil", 4, R = 2)))
  expect(inherits(e, "da_unscored") && identical(conditionMessage(e), paste("wil failed in all 2 spike-in runs; first error:", x[[2]])), paste("15d: an error whose message is not one line of text:", conditionMessage(e)))
}
# 15e. znb and zpo fit the zeros of a table, and DAtest leaves them out without any. Codes that DAtest leaves out whatever the table are a mistake in the list
full <- df_ct + 1
for (code in c("znb", "zpo")) {
  e <- unscored(run_datest_testDA(full, pred, code, 4, R = 2))
  expect(inherits(e, "da_unscored") && identical(conditionMessage(e), paste(code, "needs a table with zeros, and this one has none")), paste("15e:", conditionMessage(e)))
}
e <- unscored(run_datest_testDA(df_ct, pred, "kru", 4, R = 2))
expect(inherits(e, "error") && !inherits(e, "da_unscored") && grepl("No tests to run", conditionMessage(e), fixed = TRUE), paste("15e: kru with two groups:", conditionMessage(e)))
for (x in list(c("abc", "abc was replaced by abc2"), c("nosuch", "'nosuch' is not a method code"), c("anova", "'anova' is not a method code"), c("zzz", "'zzz' is not a method code"))) {   # DAtest has functions DA.anova and DA.zzz
  e <- unscored(run_datest_testDA(df_ct, pred, x[1], 4))
  expect(inherits(e, "error") && !inherits(e, "da_unscored") && grepl(x[2], conditionMessage(e), fixed = TRUE), paste("15e: a code that does not exist:", conditionMessage(e)))
}
e <- unscored(run_datest_testDA(df_ct, pred, "msf", 4, paired = subj, R = 2))   # msf has no paired version: with pairs, its score would not be one of paired data
expect(inherits(e, "error") && grepl("No tests to run", conditionMessage(e), fixed = TRUE), paste("15e: msf with pairs:", if (is.null(e)) "a table of scores" else conditionMessage(e)))
# 15f. DA_effectsize.R: the job of a method that is left out ends without an error, and its file has one row without numbers and the reason
write.table(data.frame(SampleID = colnames(gaps), t(gaps), check.names = FALSE), file.path(tmp, "gaps.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
spike <- function(code, out) run_script(file.path(scripts, "DA_effectsize.R"), replace(da_args(code, out, c("-e", "4", "-p", shQuote(paste0(tmp, "/")))), 2, shQuote(file.path(tmp, "gaps.tsv"))))
out <- file.path(tmp, "erq2_es.tsv"); r <- spike("erq2", out); o <- if (file.exists(out)) read.delim(out, check.names = FALSE) else data.frame()
expect(r$status == 0 && identical(colnames(o), c(spikein_cols, "left_out")) && nrow(o) == 1 && o$Method == "erq2" && all(is.na(o[spikein_cols[-1]])) && o$left_out == "needs at least one taxon that every sample has, and the spike-in tables have none",
       paste("15f: the file of erq2:", paste(names(o), unlist(o), collapse = ", "), paste(tail(r$stderr, 3), collapse = " | ")))
expect("NOTE: erq2 is left out of the ranking: needs at least one taxon that every sample has, and the spike-in tables have none." %in% r$stderr, paste("15f: the log of erq2:", paste(tail(r$stderr, 3), collapse = " | ")))
out <- file.path(tmp, "wil_es.tsv"); r <- spike("wil", out); o <- if (file.exists(out)) read.delim(out, check.names = FALSE) else data.frame()
expect(r$status == 0 && identical(colnames(o), spikein_cols) && nrow(o) == 20, paste("15f: wil on the same table:", paste(tail(r$stderr, 3), collapse = " | ")))
#      a method that FALAPhyl adds is left out in the same way: here abc2, whose covariate leaves one sample in a group
rare <- map; rare$dose <- ifelse(pred == "B" | cumsum(pred == "A") == 1, seq_len(nrow(map)), NA); rare_file <- file.path(tmp, "rare.txt")
write.table(rare, rare_file, quote = FALSE, sep = "\t", row.names = FALSE, na = "NA"); out <- file.path(tmp, "abc2_es.tsv")
r <- run_script(file.path(scripts, "DA_effectsize.R"), da_args("abc2", out, c("-e", "4", "-p", shQuote(paste0(tmp, "/")), paste0("--abc2=", shQuote('{"covariates": "dose", "pseudo_sens": false}')), paste0("--abc2_mapping=", shQuote(rare_file)))), first_libs = abc2_lib)
o <- if (file.exists(out)) read.delim(out, check.names = FALSE) else data.frame()
expect(r$status == 0 && nrow(o) == 1 && identical(colnames(o), c(spikein_cols, "left_out")) && grepl("^after leaving out samples with missing covariates, .* abc2 needs at least 2 in each group", o$left_out),
       paste("15f: the file of abc2:", paste(names(o), unlist(o), collapse = ", "), paste(tail(r$stderr, 3), collapse = " | ")))
#      a reason of several lines with tabs and double quotes stays one cell of the table, or the plots of all methods would stop
out <- file.path(tmp, "lines_es.tsv"); call <- file.path(tmp, "lines.R")
writeLines(c(sprintf("source(%s)", deparse(file.path(scripts, "da_custom_methods.R"))), sprintf("da_scored(\"odd\", %s, stop_unscored(\"odd: the \\\"first\\\" line\\n  the second\\tline.\"))", deparse(out)), "stop(\"not left out\")"), call)
r <- run_script(call, character()); o <- if (file.exists(out)) readLines(out) else ""
expect(r$status == 0 && length(o) == 2 && identical(o[2], "odd\tNA\tNA\tNA\tNA\tNA\tthe 'first' line the second line"), paste("15f: a reason of several lines:", paste(o, collapse = " / "), paste(tail(r$stderr, 3), collapse = " | ")))

unlink(tmp, recursive = TRUE)
