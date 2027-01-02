# Task 12: ANCOM-BC2. Part 0: what Task 12 needs from the shared formula validator, through abc2_formula()
# (ancombc2_formula.R). Part 1: abc2 and abc2r in DAtest with the settings of config key abc2 (da_custom_methods.R), in
# this process with the test library's ANCOMBC. Part 2: the ancombc2 module: its scripts (ancombc2_fit.R,
# ancombc2_output.R, ancombc2_check.R) in child processes, and its functions (ancombc2_utils.R) in this process, with a
# library that has ANCOMBC 2.16.0 or later (FALAPHYL_ANCOMBC_LIB, else ~/.local/share/falaphyl/test-rlib-ancombc);
# skipped without one. Part 3: the rules (ancombc2.smk), with snakemake -n.
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))
ancombc_lib <- find_lib("FALAPHYL_ANCOMBC_LIB", "test-rlib-ancombc")
v216 <- tryCatch(utils::packageVersion("ANCOMBC", lib.loc = c(ancombc_lib, test_lib)) >= "2.16.0", error = function(e) FALSE)
# Part 1 runs with ANCOMBC 2.16.0, as FALAPhyl's DAtest environment has it, when a library has it; abc2 also runs with older
# versions (conservative: false then stops)
.libPaths(c(if (isTRUE(v216)) ancombc_lib, test_lib, .libPaths()))
suppressMessages(library(DAtest))
scripts <- file.path(root, "workflow", "scripts")
source(file.path(scripts, "da_custom_methods.R"))
source(file.path(scripts, "model_utils.R"))
source(file.path(scripts, "ancombc2_formula.R"))
tmp <- tempfile("ancombc2"); dir.create(tmp)
err_of <- function(expr) tryCatch({ expr; "" }, error = function(e) conditionMessage(e))
quiet <- function(expr) suppressWarnings(suppressMessages(expr))

tsv <- file.path(root, "tests", "data", "test.tsv")
mapf <- file.path(root, "tests", "data", "test.txt")
counts <- read.delim(tsv, skip = 1, check.names = FALSE, row.names = 1)
map <- read_mapping(mapf)
ab <- map[map$condition %in% c("A", "B"), ]
ct <- as.matrix(counts[, ab$SampleID])
pred <- factor(ab$condition)
cols <- c("Feature", "pval", "pval.adj", "Method", "logFC")
details <- c("se", "W", "q", "diff", "passed_ss", "diff_robust", "structural_zero", "note")
all_cols <- c(cols, details, "ordering")   # a table on the real data with two groups

# ---- 0. What Task 12 needs from the shared validator (validate_formula() in model_utils.R), through abc2_formula() ----
# abc2_formula() (ancombc2_formula.R) is Task 12's only caller of the validator: a difference of names is adapted there.
# Where Task 12 refuses a term anyway (offset(), intercept removal, random effects outside rand_formula), the validator
# may report the term or refuse it with a message that ends in " (<where>)."; either() accepts both and returns which.
w <- "config key ancombc2 (analysis 'x'): fix_formula"
v <- abc2_formula("age * condition + smoking", map, "ancombc2_fix", w)
expect(identical(sort(v$vars), c("age", "condition", "smoking")) && identical(map$SampleID[!v$keep], c("S02", "S06", "S60")) &&
       isTRUE(v$intercept) && !length(v$bars) && !length(v$offsets) && nzchar(v$fixed) &&
       identical(v$terms$label, c("age", "condition", "smoking", "age:condition")) &&
       identical(v$terms$vars, c("age", "condition", "smoking", "age,condition")) && identical(as.integer(v$terms$order), c(1L, 1L, 1L, 2L)) && is.character(v$notes) &&
       identical(colnames(v$mm), c("(Intercept)", "age", "conditionB", "conditionC", "smokingyes", "age:conditionB", "age:conditionC")) &&
       identical(as.integer(attr(v$mm, "assign")), c(0L, 1L, 2L, 2L, 3L, 4L, 4L)) && nrow(v$mm) == 57 &&
       isTRUE(all.equal(unname(v$mm[, "age"]), as.numeric(map$age[v$keep]))),
       "0: abc2_formula: vars, keep, intercept, fixed, terms, mm (model.matrix()'s values, nothing centred) and its assign attribute")
map2 <- map; map2$condition <- factor(map2$condition, levels = c("B", "A", "C")); map2$smk <- ifelse(map2$smoking == "yes", "Yes", "no")
expect(identical(colnames(abc2_formula("age * condition + smk", map2, "ancombc2_fix", w)$mm),
                 c("(Intercept)", "age", "conditionA", "conditionC", "smkYes", "age:conditionA", "age:conditionC")),
       "0: a factor keeps its levels (B, the reference, first) and a character column's levels are in the order of README Model formulas (no before Yes)")
expect(identical(colnames(abc2_formula("age * condition + smk", map2, "ancombc2_fix", w, refs = c(smk = "Yes", condition = "C"))$mm),
                 c("(Intercept)", "age", "conditionA", "conditionC", "smkno", "age:conditionA", "age:conditionC")),
       "0: refs (config key reference_levels) puts a text column's level first; a column that is already a factor keeps its levels")
v <- abc2_formula("scale(age, scale = FALSE) + poly(age, 2) + relevel(factor(smoking), ref = \"yes\")", map, "ancombc2_fix", w)
expect(identical(colnames(v$mm)[-1], c("scale(age, scale = FALSE)", "poly(age, 2)1", "poly(age, 2)2", "relevel(factor(smoking), ref = \"yes\")no")) &&
       abs(mean(v$mm[, 2])) < 1e-12, "0: function terms are computed on the complete cases, with R's column names")
v <- abc2_formula("splines::ns(age, 3) + condition", map, "ancombc2_fix", w)
expect(identical(colnames(v$mm), c("(Intercept)", paste0("splines::ns(age, 3)", 1:3), "conditionB", "conditionC")),
       paste("0: a namespaced call (splines::ns):", paste(colnames(v$mm), collapse = ", ")))
r <- abc2_formula("(1 | subject_ID) + (age || condition)", map, "ancombc2_rand", "config key ancombc2 (analysis 'x'): rand_formula")
expect(length(r$bars) == 2 && identical(r$bars[[1]]$text, "(1 | subject_ID)") && identical(r$bars[[1]]$group_vars, "subject_ID") &&
       !r$bars[[1]]$double && isTRUE(r$bars[[2]]$double) && identical(r$bars[[2]]$lhs_vars, "age") && identical(r$bars[[2]]$group, "condition") &&
       !nzchar(r$fixed) && identical(sort(r$vars), c("age", "condition", "subject_ID")), "0: the random-effect terms of rand_formula")
either <- function(rhs, consumer, reported) {
  v <- NULL
  e <- err_of(v <- abc2_formula(rhs, map, consumer, "W"))
  if (nzchar(e)) { expect(endsWith(e, " (W)."), paste0("0: ", rhs, " (", consumer, "): a refusal must end in ' (<where>).': ", e)); return("refused") }
  expect(reported(v), paste0("0: ", rhs, " (", consumer, "): reported wrongly"))
  "reported"
}
off <- c(either("age + offset(log(age))", "ancombc2_fix", function(v) identical(v$offsets, "offset(log(age))")),
         either("age + offset(log(age))", "abc2_covariates", function(v) identical(v$offsets, "offset(log(age))")))
icpt <- c(either("0 + age + condition", "ancombc2_fix", function(v) !v$intercept && identical(trimws(v$removed), "0")),
          either("0 + age", "abc2_covariates", function(v) !v$intercept && identical(trimws(v$removed), "0")))
bars <- c(either("condition + (1 | subject_ID)", "ancombc2_fix", function(v) length(v$bars) == 1 && identical(v$bars[[1]]$text, "(1 | subject_ID)")),
          either("age + (1 | subject_ID)", "abc2_covariates", function(v) length(v$bars) == 1 && identical(v$bars[[1]]$text, "(1 | subject_ID)")))
names(off) <- names(icpt) <- names(bars) <- c("fix", "cov")
for (bad in c("nosuch + age", "age + .", "y ~ age", "age +", "s(age)"))
  expect(endsWith(err_of(abc2_formula(bad, map, "ancombc2_fix", "W")), " (W)."), paste("0:", bad, "must be refused with a message that ends in ' (<where>).'"))
# The contract's four properties that Task 12 relies on (rationale section 6), against the validator itself: (1) a bar's
# text, lhs and group are R code that parses back, a non-syntactic name in backticks; (2) so is fixed; (3) removed has
# one element per token, in the order written; (4) non-ASCII text, which read_mapping() leaves in the native encoding,
# stops nothing, in a column the formula uses or not
m3 <- map; m3[["run-batch"]] <- map$batch; m3[["smoking status"]] <- map$smoking
ja <- rawToChar(as.raw(c(0x6a, 0xc3, 0xa4))); m3$note <- c(ja, rep("x", nrow(map) - 1)); m3$smk3 <- ifelse(map$smoking == "yes", ja, "no")
rb <- validate_formula("(1 | `run-batch`) + (0 + age | subject_ID)", m3, ABC2_CONSUMERS[["ancombc2_rand"]], "W")$bars
fx <- validate_formula("`smoking status` + condition", m3, ABC2_CONSUMERS[["ancombc2_fix"]], "W")$fixed
rm2 <- vapply(c("ancombc2_fix", "abc2_covariates"), function(k) paste(sub("^\\+\\s*", "", trimws(validate_formula("0 + age - 1", map, ABC2_CONSUMERS[[k]], "W")$removed)), collapse = "|"), "")
u8 <- tryCatch(colnames(validate_formula("age + smk3", m3, ABC2_CONSUMERS[["ancombc2_fix"]], "W")$mm), error = function(e) conditionMessage(e))
expect(identical(vapply(rb, function(b) paste(b$text, b$lhs, b$group, sep = " ; "), ""), c("(1 | `run-batch`) ; 1 ; `run-batch`", "(0 + age | subject_ID) ; 0 + age ; subject_ID")) &&
       identical(str2lang(rb[[1]]$group), as.name("run-batch")) && identical(str2lang(rb[[1]]$text), quote((1 | `run-batch`))) &&
       identical(all.vars(str2lang(fx)), c("smoking status", "condition")) && identical(unname(rm2), c("0|- 1", "0|- 1")) &&
       identical(u8, c("(Intercept)", "age", "smk3no")),
       paste("0: the contract's properties 1 to 4:", paste(c(vapply(rb, `[[`, "", "text"), fx, rm2, u8), collapse = " | ")))
# Task 12's own refusal of a term the validator reported, else the validator's refusal (which ends in where)
refused <- function(e, how, text, where) if (how == "reported") grepl(text, e, fixed = TRUE) && endsWith(e, paste0("(", where, ").")) else endsWith(e, paste0("(", where, ")."))
# tests/test_model_formula.R (Task 11d's tests of the validator) runs a copy of this part 0 with the real adapter, so that a
# change of the validator that breaks Task 12 fails there in a second: the copy must stay this part 0
blk <- function(f) { l <- readLines(file.path(root, "tests", f)); l[grep("^# ---- 0. What Task 12 needs", l)[1]:grep("^refused <- function", l)[1]] }
expect(identical(blk("test_model_formula.R"), blk("test_ancombc2.R")), "0: the copy of part 0 in tests/test_model_formula.R differs from this part 0")

# 1a. settings: the defaults without --abc2; a given key replaces only itself
expect(identical(abc2_options(""), .abc2_defaults), "1a: abc2_options('') is not the defaults")
o <- abc2_options('{"p_adj_method": "holm", "em_control": {"tol": 1e-05, "max_iter": 50}}')
expect(o$p_adj_method == "holm" && o$em_control$max_iter == 50 && o$prv_cut == 0 && isTRUE(o$pseudo_sens), "1a: abc2_options merge")

# 1b. the diff table: the five DAtest columns, then ANCOM-BC2's, then ordering (the group with more of the taxon); abc2r = abc2
# with p = 1 where passed_ss is FALSE
r2 <- quiet(run_custom_DA(ct, pred, "abc2"))
r2r <- quiet(run_custom_DA(ct, pred, "abc2r"))
expect(identical(colnames(r2), all_cols) && identical(colnames(r2r), all_cols),
       paste("1b: diff table columns are", paste(colnames(r2), collapse = ",")))
fail_ss <- !is.na(r2$passed_ss) & !r2$passed_ss
expect(any(fail_ss), "1b: the fixture should have taxa that fail the sensitivity analysis")
# where passed_ss is FALSE, pval.adj is 1 and the q column keeps ANCOM-BC2's q (falaphyl.yaml, abc2: pseudo_sens); elsewhere
# pval.adj is q
kq <- !fail_ss & !is.na(r2$q)
expect(all(r2$pval.adj[fail_ss] == 1) && any(r2$q[fail_ss] < 1) && isTRUE(all.equal(r2$pval.adj[kq], r2$q[kq])),
       paste("1b: pval.adj and q where passed_ss is FALSE:", paste(signif(r2$q[fail_ss], 3), collapse = ", ")))
expect(all(r2r$pval[fail_ss] == 1) && isTRUE(all.equal(r2r$pval[!fail_ss], r2$pval[!fail_ss])) &&
       isTRUE(all.equal(r2r$pval.adj, r2$pval.adj)), "1b: abc2r pval is abc2's with p = 1 where passed_ss is FALSE")
expect(identical(unique(r2r$Method), "ANCOM-BC2 robust (abc2r)") && identical(unique(r2$Method), "ANCOM-BC2 (abc2)"), "1b: Method labels")
# diff and diff_robust are ancombc2()'s own: diff_robust is FALSE for a taxon with diff TRUE that fails the sensitivity analysis
x <- .da_prep(ct, pred)
fit <- quiet(ANCOMBC::ancombc2(data = x$counts, taxa_are_rows = TRUE, meta_data = x$meta, fix_formula = "predictor",
  p_adj_method = "BH", prv_cut = 0, lib_cut = 0, n_cl = 1, verbose = FALSE))$res
i <- match(x$safe, fit$taxon)
expect(any(r2$diff & !r2$diff_robust) && identical(r2$diff, fit$diff_predictorB[i]) && identical(r2$diff_robust, fit$diff_robust_predictorB[i]),
       paste("1b: diff and diff_robust are not ancombc2()'s own:", sum(r2$diff), "and", sum(r2$diff_robust), "TRUE, not", sum(fit$diff_predictorB), "and", sum(fit$diff_robust_predictorB)))
# the predictor's levels set ANCOM-BC2's reference: B first gives A - B. With two groups of 20 and no covariate (or only
# factor covariates split alike between the groups, as smoking is) only the sign changes. With groups of different sizes (20 A, the first 12 B), a numeric covariate (age) or a factor split
# unevenly between the groups (fimb: y in 25% of A and 75% of B), p, q and the size of logFC change too: ANCOMBC 2.16.0's
# sandwich variance (.sandwich_vcov()) puts 0.1 in every entry of a sample's term where the taxon has no reads, which does
# not change with the coding of the columns as the other terms do. So abc2_job() has abc2 and abc2r fit two groups in the
# order they have without config key reference_levels (DA_test.R and DApair_test.R put the key's level first) and turn the
# signs of logFC and W when the key makes the other group the reference; everything else is that fit's own (README, abc2)
r2ba <- quiet(run_custom_DA(ct, factor(ab$condition, levels = c("B", "A")), "abc2"))
expect(isTRUE(all.equal(r2ba$logFC, -r2$logFC, tolerance = 1e-6)) && isTRUE(all.equal(r2ba$pval, r2$pval, tolerance = 1e-6)),
       paste("1b: abc2's logFC follows the predictor's levels (B, A): max |logFC + logFC(A, B)|", signif(max(abs(r2ba$logFC + r2$logFC), na.rm = TRUE), 3)))
mfi <- file.path(tmp, "fimb.txt"); mf <- read.delim(mapf, check.names = FALSE); nf <- as.integer(sub("S", "", mf[[1]]))
mf$fimb <- ifelse(mf$condition == "A", ifelse(nf %% 4 == 0, "y", "x"), ifelse(nf %% 4 != 0, "y", "x"))
write.table(mf, mfi, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
refj <- function(lv, keep = rep(TRUE, nrow(ab)), cv = "") quiet(abc2_job("abc2", sprintf('{"covariates": "%s"}', cv), mfi, ct[, keep],
                                                                         factor(ab$condition[keep], levels = lv), as.list(colnames(ct)[keep]), "condition", "A!B"))
fitj <- function(j, lv = levels(j$vec)) quiet(run_custom_DA(j$df, factor(as.character(j$vec), levels = lv), "abc2", covars = j$covars, options = j$options))
k12 <- ab$condition == "A" | seq_len(nrow(ab)) %in% which(ab$condition == "B")[1:12]
des <- list(d20 = list(), d12 = list(keep = k12), age = list(cv = "age"), fimb = list(cv = "fimb"))
jab <- lapply(des, function(d) do.call(refj, c(list(c("A", "B")), d))); rab <- lapply(jab, fitj)
# ANCOM-BC2 itself with B as its reference (run_custom_DA() fits in the predictor's order)
rdb <- lapply(jab, fitj, lv = c("B", "A"))
rfd <- vapply(names(des), function(k) c(p = max(abs(rab[[k]]$pval - rdb[[k]]$pval)), q = max(abs(rab[[k]]$q - rdb[[k]]$q), na.rm = TRUE),
                                        lfc = max(abs(rab[[k]]$logFC + rdb[[k]]$logFC)[is.finite(rab[[k]]$logFC)], na.rm = TRUE),
                                        sgn = mean(sign(rab[[k]]$logFC) == -sign(rdb[[k]]$logFC), na.rm = TRUE)), c(p = 0, q = 0, lfc = 0, sgn = 0))
expect(rfd["p", "d20"] < 1e-6 && all(rfd["p", -1] > 1e-3) && all(rfd["lfc", -1] > 1e-4) && all(rfd["sgn", ] > 0.95),
       paste("1b: ANCOM-BC2 with A or with B as its reference (max |dp|, max |dq|, max |logFC + logFC|, share of opposite signs):",
             paste(colnames(rfd), apply(signif(rfd, 3), 2, paste, collapse = " "), collapse = "; ")))
# abc2 through abc2_job() with B first (the key's reference): the fit with A first, with logFC and W turned
own <- c("Feature", "pval", "pval.adj", "Method", "se", "q", "diff", "passed_ss", "diff_robust", "structural_zero", "note", "ordering")
rba <- lapply(lapply(des, function(d) do.call(refj, c(list(c("B", "A")), d))), fitj)
bad <- names(des)[!vapply(names(des), function(k) identical(colnames(rba[[k]]), all_cols) && identical(rba[[k]][own], rab[[k]][own]) &&
                                                  identical(rba[[k]]$logFC, -rab[[k]]$logFC) && identical(rba[[k]]$W, -rab[[k]]$W), NA)]
expect(!length(bad), paste("1b: abc2 with B first through abc2_job() is not the fit with A first with logFC and W turned:", paste(bad, collapse = ", ")))
# abc2_job() says so in the log, once; it says nothing when the key's reference is the first group without the key (or
# when there is no key: abc2_job() gets the same levels then)
turned <- paste0("abc2: NOTE: A!B is fitted with A as ANCOM-BC2's reference, as without config key reference_levels, so the key does not change the p-values ",
                 "(ANCOM-BC2 gives other p-values with B as its reference). Only the signs of logFC and W are turned: they compare A with B, the key's reference.")
logs_of <- function(lv, code = "abc2") { m <- character()
  withCallingHandlers(suppressWarnings(abc2_job(code, "", mfi, ct, factor(ab$condition, levels = lv), as.list(colnames(ct)), "condition", "A!B")),
                      message = function(e) { m <<- c(m, conditionMessage(e)); invokeRestart("muffleMessage") })
  m }
mba <- logs_of(c("B", "A")); mab <- logs_of(c("A", "B")); mbr <- logs_of(c("B", "A"), "abc2r")
expect(identical(mba, paste0(turned, "\n")) && !length(mab) && identical(mbr, sub("^abc2:", "abc2r:", mba)),
       paste("1b: abc2_job()'s log line on the order of the fit:", paste(c(mba, "|", mab, "|", mbr), collapse = " ")))
# DA_test.R (rule testDA_abc2) and DApair_test.R (testDApair_abc2) with config key reference_levels (Task 11e): with B, the
# table without the key with logFC and W turned, and the column reference (B) at the end, and abc2_job()'s line once in
# the log; with A, the table without the key and reference A, and no such line (age as covariate, with which ANCOM-BC2
# itself would change p with its reference). The column ordering names the group with more of the taxon: the same with B.
bab <- file.path(tmp, "A!B")
write.table(t(ct), paste0(bab, ".tsv"), sep = "\t", quote = FALSE, col.names = NA)
write.table(data.frame(condition = ab$condition, subject_ID = ab$subject_ID, row.names = ab$SampleID), paste0(bab, ".txt"), sep = "\t", quote = FALSE, col.names = NA)
runref <- function(script, key, extra = character()) {
  o <- file.path(tmp, paste0("abc2_ref_", sub("\\.R$", "", script), key, ".tsv"))
  r <- run_script(file.path(scripts, script), c("-i", shQuote(paste0(bab, ".tsv")), "-m", shQuote(paste0(bab, ".txt")), "-c", "condition", "-s", "0", "-r", "0", "-a", "0",
                                                "-t", "abc2", "-o", shQuote(o), "--abc2='{\"covariates\": \"age\"}'", paste0("--abc2_mapping=", shQuote(mapf)), extra,
                                                if (nzchar(key)) c(sprintf("--reference_levels='condition=%s&'", key), paste0("--reference_map=", shQuote(mapf)))),
                  first_libs = if (isTRUE(v216)) ancombc_lib)
  list(t = if (r$status == 0) utils::read.delim(o, check.names = FALSE) else NULL, err = r$stderr) }
nt <- setdiff(all_cols, c("logFC", "W"))
bad <- unlist(lapply(list(c("DA_test.R"), c("DApair_test.R", "-u", "subject_ID")), function(s) {
  t0 <- runref(s[1], "", s[-1]); tA <- runref(s[1], "A", s[-1]); tB <- runref(s[1], "B", s[-1])
  if (is.null(t0$t) || is.null(tA$t) || is.null(tB$t)) return(paste(s[1], "failed:", paste(utils::tail(c(t0$err, tA$err, tB$err), 3), collapse = " ")))
  ok <- identical(colnames(t0$t), all_cols) && identical(colnames(tA$t), c(all_cols, "reference")) && identical(colnames(tB$t), colnames(tA$t)) &&
        all(tA$t$reference == "A") && all(tB$t$reference == "B") && identical(tA$t[all_cols], t0$t) && identical(tB$t[nt], t0$t[nt]) &&
        identical(t0$t$ordering, ifelse(t0$t$logFC > 0, "B>A", "A>B")) &&
        identical(tB$t$logFC, -t0$t$logFC) && identical(tB$t$W, -t0$t$W) && sum(t0$t$pval < 0.05) > 0 &&
        sum(tB$err == turned) == 1 && !any(grepl("is fitted with", c(t0$err, tA$err), fixed = TRUE))
  if (!ok) paste(s[1], ": max |dp|", signif(max(abs(tB$t$pval - t0$t$pval)), 3), "; abc2_job()'s line", sum(tB$err == turned), "time(s) with B,",
                 sum(grepl("is fitted with", c(t0$err, tA$err), fixed = TRUE)), "without the key or with A;", paste(utils::tail(tB$err, 3), collapse = " ")) }))
expect(!length(bad), paste("1b: testDA_abc2's and testDApair_abc2's tables with reference_levels:", paste(bad, collapse = " || ")))

# 1c. settings reach ancombc2(): abc2 with p_adj_method holm and prv_cut 0.58 equals ancombc2() called with them (3
# features of A and B are in fewer than 58% of their samples)
o <- abc2_options('{"p_adj_method": "holm", "prv_cut": 0.58}')
r <- quiet(run_custom_DA(ct, pred, "abc2", options = o))
x <- .da_prep(ct, pred)
fit <- quiet(ANCOMBC::ancombc2(data = x$counts, taxa_are_rows = TRUE, meta_data = x$meta, fix_formula = "predictor",
  p_adj_method = "holm", pseudo_sens = TRUE, prv_cut = 0.58, lib_cut = 0, struc_zero = FALSE, n_cl = 1, verbose = FALSE))$res
i <- match(x$safe, fit$taxon)
expect(sum(is.na(i)) == 3 && all(r$pval[is.na(i)] == 1) && all(r$note[is.na(i)] == "not tested (prv_cut, lib_cut or structural zero)"),
       "1c: taxa below prv_cut get p = 1 and a note")
k <- !is.na(i)
expect(isTRUE(all.equal(r$pval[k], fit$p_predictorB[i[k]])) && isTRUE(all.equal(r$q[k], fit$q_predictorB[i[k]])),
       "1c: abc2 with p_adj_method holm, prv_cut 0.58 is not ancombc2() with them")

# 1d. covariates: one numeric vector per model-matrix column, named cov1_, cov2_, ...; samples with a missing value
# left out; refusals
cv <- abc2_covariates("age + smoking", mapf, as.list(ab$SampleID), "condition", "A!B")
expect(identical(names(cv$covars), c("cov1_", "cov2_")) && identical(unname(cv$labels), c("age", "smokingyes")) &&
       identical(ab$SampleID[!cv$keep], c("S02", "S06")), "1d: abc2_covariates")
expect(grepl("abc2's covariates cannot use condition, the column DAtest compares", err_of(abc2_covariates("age * condition", mapf, as.list(ab$SampleID), "condition", "A!B")), fixed = TRUE),
       "1d: a covariate built from the compared column is refused")
ms <- file.path(tmp, "signs.txt"); writeLines(sub("\tcondition\t", "\tcon-dition\t", readLines(mapf), fixed = TRUE), ms)   # the DA scripts know this column by R's spelling, con.dition
expect(identical(tryCatch(abc2_covariates("age + smoking", ms, as.list(ab$SampleID), "con.dition", "A!B"), error = conditionMessage), cv), "1d: the compared column in R's spelling")
expect(refused(err_of(abc2_covariates("age + (1 | subject_ID)", mapf, as.list(ab$SampleID), "condition", "A!B")), bars[["cov"]],
               "'(1 | subject_ID)' is a random effect, which abc2's covariates cannot hold", "config key abc2: covariates"), "1d: a random effect is refused")
expect(refused(err_of(abc2_covariates("age + offset(log(age))", mapf, as.list(ab$SampleID), "condition", "A!B")), off[["cov"]],
               "offset(log(age)) cannot be used: ANCOM-BC2 has no offset", "config key abc2: covariates"), "1d: offset() is refused")
expect(refused(err_of(abc2_covariates("0 + age", mapf, as.list(ab$SampleID), "condition", "A!B")), icpt[["cov"]],
               "'0' removes the intercept, which abc2's test of condition needs", "config key abc2: covariates"), "1d: removing the intercept is refused")
expect(refused(err_of(abc2_covariates("0 + age - 1", mapf, as.list(ab$SampleID), "condition", "A!B")), icpt[["cov"]],
               "'0' and '- 1' remove the intercept, which abc2's test of condition needs; remove them", "config key abc2: covariates"),
       "1d: two tokens that remove the intercept are named together")
# a covariate column that the comparison's samples cannot separate is left out of that comparison's fits, with a WARNING
# that says why, in the user's terms (constcol is z only in C, dose is 10 in C and 5 elsewhere, wave and bnum are 2 in C
# and 1 elsewhere, site is s2 in C and s1 elsewhere, age4 is above 100 only in C):
# - one value in the comparison's samples: the term leaves before anything is computed from it, so factor(), relevel(),
#   scale() or I() of such a variable, or a function of covariates with one value there (I(age4 > 100)), do not stop the
#   job, and nor does a term whose other factors form a term of the formula (dose:age, constcol:age, factor(bnum):age with
#   age); alone, such a term keeps its varying columns (dose:age is 5 * age; constcol:smoking and factor(bnum):age are
#   named as the full data's columns, constcolk and factor(bnum)1);
# - what gives the compared column by itself, first on each term's own samples, then on those of the terms that stay: a
#   term, a factor whose own values give it (constcol in A!C: k in A, z in C; vis, 1 in A and 2 in B, in dose:vis;
#   clinic: A at c1, B at c2 or c3) or a column that does (visit in I(visit * age)), with every term that contains it
#   (clinic:age) or is built from it; only then the covariates with a part in the shortest combination of the terms'
#   orthonormal bases that gives it (w = age + 3 * [B] with age; a + b and b + c - d), of R's variables (a:age and b:age)
#   and of the columns (I(a * age) and I(b * age)); a clinic-level attribute that does not give it (treat, region) stays;
# - what holds the compared column times a covariate (age_B, age in B and 0 elsewhere, with age; (age + bmi) in B and 0
#   in A, with age and bmi): they leave in any order, coding and naming of the levels, and the comparison is tested as
#   without them;
# - a combination of other covariates (I(2 * age) with age), of which the one with values in the most samples stays;
# - the samples: decided on those that have the columns of the terms that stay, again on more samples once a term with
#   missing values has left (a term that left is not tried again), so a covariate that left removes no sample.
mc <- file.path(tmp, "constcol.txt"); m0 <- read.delim(mapf, check.names = FALSE); n0 <- as.integer(sub("S", "", m0[[1]]))
m0$constcol <- ifelse(m0$condition == "C", "z", "k"); m0$dose <- ifelse(m0$condition == "C", 10, 5)
m0$wave <- m0$bnum <- ifelse(m0$condition == "C", 2, 1); m0$site <- ifelse(m0$condition == "C", "s2", "s1"); m0$vis <- match(m0$condition, c("A", "B", "C"))
m0$age4 <- m0$age + ifelse(m0$condition == "C", 50, 0)
m0$clinic <- ifelse(m0$condition == "A", "c1", ifelse(n0 %% 2 == 0, "c2", "c3")); m0$clinic2 <- sub("c3", "a3", m0$clinic); m0$w <- m0$age + 3 * (m0$condition == "B")
m0$a <- as.numeric(m0$condition == "B" & n0 %% 2 == 0); m0$b <- as.numeric(m0$condition == "B") - m0$a; m0$d <- round(sin(n0), 3)
m0$c <- m0$a + m0$d + ifelse(m0$condition == "C", round(cos(n0), 3), 0)
m0$region <- ifelse(m0$clinic == "c2", "R2", "R1"); m0$site5 <- paste0(m0$region, "-", n0 %% 3)
m0$clin <- ifelse(m0$condition == "A", ifelse(n0 %% 2 == 0, "c1", "c2"), c("c3", "c4", "c5")[n0 %% 3 + 1]); m0$clin_r <- sub("c5", "a5", m0$clin)
m0$treat <- ifelse(m0$clin %in% c("c3", "c4"), 10, 0); m0$site3 <- ifelse(m0$condition == "C", "s2", ifelse(n0 %% 2 == 0, "s1", "s3"))
m0$site4 <- ifelse(is.na(m0$age) | (m0$condition == "C" & n0 %% 2 == 0), "s9", m0$site3); m0$site6 <- ifelse(is.na(m0$age), "s9", m0$site3); m0$constage <- ifelse(is.na(m0$age), NA, ifelse(m0$condition == "C", 2, 1))
m0$age_B <- m0$age * (m0$condition == "B"); m0$smk_B <- as.numeric(m0$smoking == "yes" & m0$condition == "B")
m0$smk2 <- ifelse(n0 %in% 21:24, NA, m0$smoking); m0$agec <- ifelse(n0 %in% 21:24, NA, m0$age); m0$aged <- ifelse(n0 %in% 25:28, NA, m0$age)
m0$clinicX <- ifelse(m0$condition == "A" | n0 %in% 21:24, "c1", "c2"); m0$xmiss <- ifelse(n0 %in% 21:24, NA, 1)
m0$wmiss <- ifelse(n0 %in% 21:24, NA, m0$w); m0$agefull <- ifelse(is.na(m0$age), 40, m0$age)
isA <- m0$condition == "A"; isB <- m0$condition == "B"
m0$clinicY <- ifelse(n0 == 1, NA, m0$clinicX); m0$clinicM <- ifelse(n0 == 30, NA, m0$clinic); m0$clinM <- ifelse(n0 == 30, NA, m0$clin)
m0$bmi <- round(22 + 3 * cos(n0 * 0.7) + 0.05 * n0, 2); m0$s_B <- (m0$age + m0$bmi) * isB; m0$c_B <- (m0$age + 10 * (m0$smoking == "yes")) * isB
m0$sa_B <- m0$age * (m0$smoking == "yes") * isB; m0$lage_B <- log(m0$age) * isB; m0$age50_B <- (m0$age - 50) * isB; m0$age_0 <- m0$age - mean(m0$age, na.rm = TRUE)
m0$agesq_B <- m0$age^2 * isB; m0$vage <- m0$age * m0$vis; m0$dur <- ifelse(isB, round(abs(sin(n0 * 1.3)) * 10, 1), 0)
m0$doseA <- ifelse(isA, round(2 + abs(cos(n0)), 2), 0); m0$clinic3 <- ifelse(isA, ifelse(n0 %% 3 == 0, "c2", "c1"), ifelse(n0 %% 3 == 0, "c3", "c1"))
m0$fa <- ifelse(n0 %% 2 == 0, "p", "q"); m0$fb <- ifelse(isB & !(n0 %in% 21:24), ifelse(m0$fa == "p", "q", "p"), m0$fa)   # (fa, fb): one group each, but in S21-S24
m0$fab <- as.numeric(m0$fa == "p" & m0$fb == "q")                                           # one of fa:fb's combinations, of B only
write.table(m0, mc, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
ac <- map[map$condition %in% c("A", "C"), ]
cov_ab <- function(f) tryCatch(abc2_covariates(f, mc, as.list(ab$SampleID), "condition", "A!B"), error = function(e) list(warnings = paste("ERROR:", conditionMessage(e))))
shown <- function(cv) paste(c(cv$labels, cv$warnings), collapse = " | ")
one_value <- list(c("constcol * age", "constcol", "k", "constcol, constcol:age"), c("dose * age", "dose", "5", "dose, dose:age"),
                  c("factor(wave) + age", "wave", "1", "factor(wave)"), c("as.factor(wave) + age", "wave", "1", "as.factor(wave)"),
                  c("factor(wave) * age", "wave", "1", "factor(wave), factor(wave):age"), c("factor(site) + age", "site", "s1", "factor(site)"),
                  c("relevel(factor(constcol), ref = 'k') + age", "constcol", "k", "relevel(factor(constcol), ref = \"k\")"),
                  c("scale(dose) + age", "dose", "5", "scale(dose)"), c("I(dose > 7) + age", "dose", "5", "I(dose > 7)"),
                  c("I(age4 > 100) + age", "I(age4 > 100)", "FALSE", "I(age4 > 100)"),
                  c("factor(bnum):age + age", "bnum", "1", "factor(bnum):age"))
bad <- unlist(lapply(one_value, function(k) {
  cv <- cov_ab(k[1])
  ok <- identical(cv$warnings, sprintf("covariate %s has one value in the samples of A!B (%s), so it adjusts nothing there; left out of this comparison's fits: %s.", k[2], k[3], k[4])) &&
        identical(unname(cv$labels), "age") && isTRUE(all.equal(cv$covars$cov1_, as.numeric(ab$age[cv$keep])))
  if (!ok) paste(k[1], "->", shown(cv))
}))
cv0 <- cov_ab("constcol")
jm <- character(); j <- withCallingHandlers(abc2_job("abc2", '{"covariates": "constcol"}', mc, ct, pred, as.list(colnames(ct)), "condition", "A!B"),
                                            message = function(m) { jm <<- c(jm, conditionMessage(m)); invokeRestart("muffleMessage") })
expect(!length(bad) && is.null(cv0$covars) && length(cv0$warnings) == 1 && is.null(j$covars) && identical(j$df, ct) &&
       any(startsWith(jm, "WARNING: abc2: covariate constcol has one value in the samples of A!B (k)")),
       paste("1d: a variable with one value in the comparison's samples, alone, in factor(), relevel(), scale() or I(), or with age; I() with one value:", paste(c(bad, jm), collapse = " || ")))
cb <- cov_ab("factor(bnum):age"); cs <- cov_ab("constcol:smoking"); cd <- cov_ab("dose:age"); ci <- abc2_covariates("age + I(2 * age)", mapf, as.list(ab$SampleID), "condition", "A!B")
expect(identical(unname(cb$labels), "factor(bnum)1:age") && !length(cb$warnings) && isTRUE(all.equal(cb$covars$cov1_, as.numeric(ab$age[cb$keep]))) &&
       identical(unname(cs$labels), "constcolk:smokingno") &&
       identical(cs$warnings, "covariate constcolk:smokingyes is a combination of other covariates in the samples of A!B; left out of this comparison's fits.") &&
       identical(unname(cd$labels), "dose:age") && !length(cd$warnings) && isTRUE(all.equal(cd$covars$cov1_, 5 * as.numeric(ab$age[cd$keep]))) &&
       identical(unname(ci$labels), "age") && identical(ci$warnings, "covariate I(2 * age) is a combination of other covariates in the samples of A!B; left out of this comparison's fits."),
       paste("1d: a term with a factor of one value keeps its varying columns; a combination of covariates:", shown(cb), shown(cs), shown(cd), shown(ci), sep = " || "))
pergroup <- function(w, cmp = "A!B") sprintf("covariate %s has one value per group in the samples of %s, so it cannot be separated from the comparison; left out of this comparison's fits.", w, cmp)
contains <- function(f, t) sprintf("covariate %s contains %s, so it is left out of this comparison's fits too.", t, f)
cvc <- abc2_covariates("constcol + age", mc, as.list(ac$SampleID), "condition", "A!C"); cdv <- cov_ab("dose:vis + age")
expect(identical(cvc$warnings, pergroup("constcol", "A!C")) && identical(unname(cvc$labels), "age") && identical(unname(cdv$labels), "age") &&
       identical(cdv$warnings, c(pergroup("vis"), contains("vis", "dose:vis"))),
       paste("1d: a covariate with one value per group:", shown(cvc), shown(cdv), sep = " || "))
gives <- function(w) { s <- length(w) > 1
  sprintf("covariate%s %s %s the compared column condition in the samples of A!B (a combination of %s columns and the intercept equals it), so %s cannot be separated from the comparison; left out of this comparison's fits.",
          if (s) "s" else "", paste(w, collapse = ", "), if (s) "together give" else "gives", if (s) "their" else "its", if (s) "they" else "it") }
# a line decided on fewer samples than the fit uses names them (w and age have no value at S02 and S06; without them the
# fit has all 40 samples)
on_s <- function(txt, k, cols) sub("in the samples of A!B", sprintf("in the %d samples of A!B that have a value in %s", k, cols), txt, fixed = TRUE)
gv <- list(list("clinic", gives("clinic"), NULL), list("clinic2", gives("clinic2"), NULL), list("clinic + age", gives("clinic"), "age"),
           list("w + age", on_s(gives(c("w", "age")), 38, "w, age"), NULL), list("age + w", on_s(gives(c("age", "w")), 38, "age, w"), NULL),
           list("a + b + c + d", gives(c("a", "b", "c", "d")), NULL), list("d + c + a + b", gives(c("d", "c", "a", "b")), NULL))
bad <- unlist(lapply(gv, function(k) { cv <- cov_ab(k[[1]]); if (!identical(cv$warnings, k[[2]]) || !identical(unname(cv$labels), as.character(k[[3]]))) paste(k[[1]], "->", shown(cv)) }))
expect(!length(bad), paste("1d: covariates that give the compared column leave whole, in any order:", paste(bad, collapse = " || ")))
# every term that contains a factor whose values give the compared column leaves with it. leak(cv, x): whether the kept
# design holds the compared column times the column x (g * x in the span of the intercept, g, x and the kept columns but
# not in that of the intercept, g and x; x = age, a text x by each level's indicator), so that x's effect could differ
# between the groups and the comparison would be tested at one value of x. It sees x only: the rules do not see a nonlinear
# function of a covariate in one group and constant in the other (age^2 in B with age), nor a product carried by a column
# that itself varies within both groups (vage, age in A and 2 * age in B, with age); see leakW() below
gab <- as.numeric(ab$condition == "B")
leak <- function(cv, x = "age") { if (is.null(cv$keep)) return(TRUE); v <- m0[[x]][match(ab$SampleID, m0[[1]])][cv$keep]; g <- gab[cv$keep]; r <- function(M) qr(M, tol = 1e-7)$rank
  K <- cbind(1, g, do.call(cbind, c(list(), cv$covars)))
  any(vapply(if (is.numeric(v)) list(v) else lapply(sort(unique(stats::na.omit(v))), function(l) as.numeric(v == l)), function(z) {
    y <- g * z; ok <- !is.na(y); B <- cbind(K, z)[ok, , drop = FALSE]
    r(cbind(B, y[ok])) == r(B) && r(cbind(1, g, z)[ok, , drop = FALSE]) < r(cbind(B[, 1:2], z[ok], y[ok])) }, NA)) }
# leakW(cv): whether the kept design holds the compared column times a direction c of the span of the kept columns that
# vary within both groups (net of the intercept and g): c with h * c in the kept design, beyond the c with one value in A
# plus those with one value in B, for h the indicator of A or of B
leakW <- function(cv) {
  if (!length(cv$covars)) return(0)
  g <- gab[cv$keep]; Kc <- do.call(cbind, cv$covars); qk <- qr(cbind(1, g, Kc), tol = 1e-7)
  vb <- vapply(seq_len(ncol(Kc)), function(j) all(tapply(Kc[, j], g, function(z) length(unique(z)) > 1)), NA)
  if (!any(vb)) return(0)
  Wr <- qr.resid(qr(cbind(1, g)), Kc[, vb, drop = FALSE]); sv <- svd(Wr); Wb <- sv$u[, sv$d > 1e-7 * max(sqrt(colSums(Kc[, vb, drop = FALSE]^2))), drop = FALSE]
  if (!ncol(Wb)) return(0)
  nul <- function(M) { v <- svd(M, nu = 0, nv = ncol(M)); d <- c(v$d, rep(0, ncol(M) - length(v$d))); v$v[, d <= 1e-7, drop = FALSE] }
  max(vapply(list(g, 1 - g), function(h) { N <- nul(qr.resid(qk, h * Wb)); if (!ncol(N)) return(0)
    C <- do.call(cbind, lapply(c(0, 1), function(l) { Z <- Wb[g == l, , drop = FALSE] %*% N; N %*% nul(Z - rep(colMeans(Z), each = nrow(Z))) }))
    ncol(N) - if (ncol(C)) qr(C, tol = 1e-7)$rank else 0 }, 0))
}
iv <- list(list("clinic * age", c(gives("clinic"), contains("clinic", "clinic:age"))), list("clinic:age + age", c(gives("clinic"), contains("clinic", "clinic:age"))),
           list("visit * age", c(pergroup("visit"), contains("visit", "visit:age"))), list("vis * age", c(pergroup("vis"), contains("vis", "vis:age"))))
bad <- unlist(lapply(iv, function(k) { cv <- cov_ab(k[[1]]); if (!identical(cv$warnings, k[[2]]) || !identical(unname(cv$labels), "age") || leak(cv) || leakW(cv) > 0) paste(k[[1]], "->", shown(cv)) }))
cbc <- abc2_covariates("factor(bnum):age", mc, as.list(ac$SampleID), "condition", "A!C")
expect(!length(bad) && is.null(cbc$covars) && all(cbc$keep) &&
       identical(cbc$warnings, c(sub("the samples of A!C", "the 37 samples of A!C that have a value in age", pergroup("factor(bnum)", "A!C"), fixed = TRUE), contains("factor(bnum)", "factor(bnum):age"))),
       paste("1d: the terms that contain a factor that gives the compared column leave with it:", paste(c(bad, shown(cbc)), collapse = " || ")))
# ... and the terms that contain a covariate with a part in the combination (w:smoking with w), in any order
cws <- list(cov_ab("w * smoking + age"), cov_ab("age + w * smoking"))
expect(identical(unname(cws[[1]]$labels), "smokingyes") && identical(cws[[1]]$warnings, c(on_s(gives(c("w", "age")), 38, "w, age"), contains("w", "w:smoking"))) &&
       identical(unname(cws[[2]]$labels), "smokingyes") && identical(cws[[2]]$warnings, c(on_s(gives(c("age", "w")), 38, "age, w"), contains("w", "w:smoking"))) &&
       all(vapply(cws, function(cv) sum(cv$keep) == nrow(ab), NA)),
       paste("1d: a term that contains a covariate that leaves leaves with it:", shown(cws[[1]]), shown(cws[[2]]), sep = " || "))
# what leaves depends on spans only: the order of the terms, a factor's coding (C()), the names and order of its levels
# (clin_r, clinic2, relevel()) and units (I(treat / 10)) change nothing (clin: c1, c2 in A, c3, c4, c5 in B; treat: 10
# at c3 and c4, else 0; region: R2 at c2, else R1; site5: two or three per region)
span_eq <- function(a, b) { if (!identical(a$keep, b$keep)) return(FALSE)
  A <- cbind(1, gab[a$keep], do.call(cbind, c(list(), a$covars))); B <- cbind(1, gab[b$keep], do.call(cbind, c(list(), b$covars)))
  r <- function(M) qr(M, tol = 1e-7)$rank; r(A) == r(B) && r(cbind(A, B)) == r(A) }
inv <- list(c("clin + treat", "clin_r + treat", "treat + clin_r", "relevel(factor(clin), ref = 'c5') + treat", "C(factor(clin), helmert) + I(treat / 10)"),
            c("clinic + region", "clinic2 + region", "region + clinic2", "relevel(factor(clinic), ref = 'c3') + relevel(factor(region), ref = 'R2')"),
            c("clinic + region / site5", "region / site5 + clinic", "C(factor(clinic), sum) + relevel(factor(region), ref = 'R2') / site5", "clinic2 + region / relevel(factor(site5), ref = 'R1-2')"),
            c("clinic * age", "age * clinic", "relevel(factor(clinic), ref = 'c2') * age", "C(factor(clinic), sum) * scale(age)", "clinic2 * I(age / 10)"),
            c("visit * age", "factor(visit) * age", "relevel(factor(visit), ref = '2') * age", "I(visit * 7) * age"),
            c("clinic * smoking + age", "smoking * clinic + age", "relevel(factor(smoking), ref = 'yes') * relevel(factor(clinic), ref = 'c3') + age"))
bad <- unlist(lapply(inv, function(k) { cv <- lapply(k, cov_ab); ok <- vapply(cv, span_eq, NA, b = cv[[1]]) & !vapply(cv, leak, NA) & vapply(cv, leakW, 0) == 0
  if (!all(ok)) paste(k[!ok], "->", vapply(cv[!ok], shown, ""), collapse = " || ") }))
# a clinic gives the compared column by itself and leaves first; an attribute of the clinics that does not give it (treat,
# region, and region / site5 with site5 nested in region) stays, with every sample (region:site5's impossible pairs, such as
# regionR2:site5R1-1, are columns of 0s and leave with the QR)
ct1 <- cov_ab("clin + treat"); ct2 <- cov_ab("clin_r + treat")
cns <- list(cov_ab("clinic + region / site5"), cov_ab("region / site5 + clinic"))
expect(!length(bad) && identical(unname(ct1$labels), "treat") && all(ct1$keep) && identical(ct1$warnings, gives("clin")) &&
       identical(unname(ct2$labels), "treat") && identical(ct2$warnings, gives("clin_r")) &&
       all(vapply(cns, function(cv) all(cv$keep) && identical(cv$labels, cns[[1]]$labels) && identical(cv$warnings, cns[[1]]$warnings) && "regionR2" %in% cv$labels &&
                                   cv$warnings[1] == gives("clinic") && !any(grepl("cannot be separated", cv$warnings[-1])), NA)),
       paste("1d: what leaves does not depend on order, coding, level names or units:", paste(c(bad, shown(ct1), shown(ct2), vapply(cns, shown, "")), collapse = " || ")))
# a term built from a column that gives the compared column, alone or with others, leaves (I(visit * age), poly(); I(dose
# * age) on A!C; I(clinic == 'c2'):age and I(clinic == 'c3'):age, clinic giving it by itself; I(a * age) and I(b * age),
# a + b being the compared column), as do the terms that contain one of R's variables that give it together (a:age and
# b:age) and a term that holds the compared column times another covariate (age_B with age, also when age leaves with w;
# smk_B, 1 for the smokers of B, with smoking; sa_B, the age of the smokers of B, with smoking * age; lage_B, log(age) in B,
# with log(age):bmi): no term that stays lets age's or smoking's effect differ between the groups. The WARNING says that the
# comparison would be tested at one value of age, not which: it is 0 with age_B, 50 with age50_B (age - 50 in B), and not 0
# for age_0 (age minus its mean) with age_B. A term with a number in it (smoking:age) has values, not levels
colpg <- function(m, cmp = "A!B") sprintf("column %s has one value per group in the samples of %s, so it cannot be separated from the comparison; every covariate built from it is left out of this comparison's fits.", m, cmp)
holds <- function(t, x, at) sprintf("covariate %s holds the compared column condition times %s in the samples of A!B, so the comparison would be tested %s; left out of this comparison's fits.", t, x, at)
colab <- "columns a, b together give the compared column condition in the samples of A!B (a combination of them and the intercept equals it), so they cannot be separated from the comparison; every covariate built from them is left out of this comparison's fits."
colgv <- function(m) sprintf("column %s gives the compared column condition in the samples of A!B (each of its values is in one group), so it cannot be separated from the comparison; every covariate built from it is left out of this comparison's fits.", m)
ic <- c('I(clinic == "c2")', 'I(clinic == "c3")')
pv <- list(list("age + I(visit * age)", "age", c(colpg("visit"), contains("visit", "I(visit * age)"))),
           list("poly(I(visit * age), 1) + age", "age", c(colpg("visit"), contains("visit", "poly(I(visit * age), 1)"))),
           list("a:age + b:age + age", "age", c(gives(c("a", "b")), contains("a", "a:age"), contains("b", "age:b"))),
           list("I(clinic == 'c2'):age + I(clinic == 'c3'):age + age", "age", c(colgv("clinic"), contains("clinic", paste0(ic[1], ":age")), contains("clinic", paste0("age:", ic[2])))),
           list("I(a * age) + I(b * age) + age", "age", c(colab, contains("a", "I(a * age)"), contains("b", "I(b * age)"))),
           list("age + age_B", "age", holds("age_B", "age", "at a fixed value of age")), list("age_B + age", "age", holds("age_B", "age", "at a fixed value of age")),
           list("age + age50_B", "age", holds("age50_B", "age", "at a fixed value of age")), list("age_0 + age_B", "age_0", holds("age_B", "age_0", "at a fixed value of age_0")),
           list("smoking + smk_B", "smokingyes", holds("smk_B", "smoking", "at one level of smoking")),
           list("smoking * age + sa_B", c("smokingyes", "age", "smokingyes:age"), holds("sa_B", "smoking:age", "at a fixed value of smoking:age")),
           list("log(age):bmi + lage_B", "log(age):bmi", holds("lage_B", "log(age)", "at a fixed value of log(age)")),
           list("w + age + age_B", character(), c(on_s(gives(c("w", "age")), 38, "w, age"), on_s(holds("age_B", "age", "at a fixed value of age"), 38, "age_B"))))
bad <- unlist(lapply(pv, function(k) { cv <- cov_ab(k[[1]])
  if (!identical(cv$warnings, k[[3]]) || !identical(unname(cv$labels), k[[2]]) || leak(cv) || leak(cv, "smoking") || leakW(cv) > 0) paste(k[[1]], "->", shown(cv)) }))
cda <- abc2_covariates("age + I(dose * age)", mc, as.list(ac$SampleID), "condition", "A!C")
expect(!length(bad) && identical(unname(cda$labels), "age") && identical(cda$warnings, c(colpg("dose", "A!C"), contains("dose", "I(dose * age)"))),
       paste("1d: terms built from columns that give the compared column, or that hold it times another covariate, leave:", paste(c(bad, shown(cda)), collapse = " || ")))
# the samples (smk2 and agec: smoking and age without S21-S24; aged: age without S25-S28; xmiss: 1, without S21-S24;
# clinicX: c1 in A and at S21-S24, else c2; wmiss: w without S21-S24; agefull: age, 40 where age is missing): of
# covariates that are combinations of one another, the one with values in the most samples stays (of two with as many,
# the one with values in the earlier samples), in any order, and a line decided on fewer samples than the fit uses names
# them; xmiss leaves on its own samples (one value there), so clinicX is decided on every sample; wmiss and agefull give
# the compared column together on the samples that have wmiss and leave there (a term that left is not tried again)
comb <- function(t, on = "the samples of A!B") sprintf("covariate %s is a combination of other covariates in %s; left out of this comparison's fits.", t, on)
s_sm <- list(cov_ab("smoking + smk2"), cov_ab("smk2 + smoking")); s_ag <- list(cov_ab("age + agec"), cov_ab("agec + age"))
s_ad <- list(cov_ab("agec + aged"), cov_ab("aged + agec")); s_cx <- cov_ab("clinicX + xmiss"); s_wm <- cov_ab("wmiss + agefull")
xm36 <- "covariate xmiss has one value in the 36 samples of A!B that have a value in xmiss (1), so it adjusts nothing there; left out of this comparison's fits: xmiss."
expect(all(vapply(s_sm, function(cv) identical(unname(cv$labels), "smokingyes") && all(cv$keep) && identical(cv$warnings, comb("smk2", "the 36 samples of A!B that have a value in smk2")), NA)) &&
       all(vapply(s_ag, function(cv) identical(unname(cv$labels), "age") && identical(cv$keep, !is.na(ab$age)) &&
                                   identical(cv$warnings, comb("agec", "the 34 samples of A!B that have a value in agec")), NA)) &&
       all(vapply(s_ad, function(cv) identical(unname(cv$labels), "aged") && identical(cv$keep, s_ad[[1]]$keep) && sum(cv$keep) == 34 &&
                                   identical(cv$warnings, comb("agec", "the 30 samples of A!B that have a value in aged")), NA)) &&
       identical(unname(s_cx$labels), "clinicXc2") && all(s_cx$keep) && identical(s_cx$warnings, xm36) &&
       is.null(s_wm$covars) && all(s_wm$keep) && identical(s_wm$warnings, on_s(gives(c("wmiss", "agefull")), 34, "wmiss")),
       paste("1d: the samples of a comparison:", paste(vapply(c(s_sm, s_ag, s_ad, list(s_cx, s_wm)), function(cv) paste(sum(cv$keep), shown(cv)), ""), collapse = " || ")))
# what leaves is decided on each term's own samples first, then on those of the terms that stay, and a term that left is
# not tried again (clinicY: clinicX without S01; clinicM and clinM: clinic and clin without S30): xmiss leaves on its own
# samples, so clinicY, which has one value per group only on the samples that have xmiss, stays, on its 39 samples; a
# clinic leaves on its own samples, so clinicM + region keeps region on every sample, as clinic + region does, and clinM +
# treat keeps treat, as clin + treat does; in clinic * age + age_B, clinic and clinic:age leave first and age stays (age_B
# then holds the compared column times age), each reason once; age + vage stays (vage, age in A and 2 * age in B, varies
# within both groups: what it holds is the README's limit of the rule)
r3 <- lapply(c(cy1 = "clinicY + xmiss", cy2 = "xmiss + clinicY", cm1 = "clinicM + region", cm2 = "region + clinicM", cr = "clinic + region",
               ct = "clin + treat", cmt = "clinM + treat", cab = "clinic * age + age_B", vg = "age + vage"), cov_ab)
expect(all(vapply(r3[c("cy1", "cy2")], function(cv) identical(unname(cv$labels), "clinicYc2") && identical(cv$keep, ab$SampleID != "S01") && identical(cv$warnings, xm36), NA)) &&
       all(vapply(r3[c("cm1", "cm2")], function(cv) identical(unname(cv$labels), "regionR2") && span_eq(cv, r3$cr) &&
                                                  identical(cv$warnings, on_s(gives("clinicM"), 39, "clinicM")), NA)) && all(r3$cr$keep) &&
       identical(unname(r3$cmt$labels), "treat") && span_eq(r3$cmt, r3$ct) && identical(r3$cmt$warnings, on_s(gives("clinM"), 39, "clinM")) &&
       identical(unname(r3$cab$labels), "age") && identical(r3$cab$keep, !is.na(ab$age)) &&
       identical(r3$cab$warnings, c(gives("clinic"), contains("clinic", "clinic:age"), holds("age_B", "age", "at a fixed value of age"))) &&
       identical(unname(r3$vg$labels), c("age", "vage")) && !length(r3$vg$warnings),
       paste("1d: decided on each term's own samples first, then on those of the terms that stay:", paste(names(r3), vapply(r3, function(cv) paste(sum(cv$keep), shown(cv)), ""), collapse = " || ")))
# a term that gives the compared column only on the samples of the terms that stay (fa:fb, whose combinations of levels
# are each in one group without S21-S24, where agec has no value) leaves there, before any combination is sought, with
# the term that contains it (fa:fb:age) but not with fab, one of its combinations, which stays; a term that gives the
# compared column on its own samples leaves on them (clinicM: 39 samples, not the 33 it shares with agec); a term with
# one value leaves alone when the term that contains it is not held by another (dose + dose:age keeps dose:age); a
# reason that two terms share is given once (vis in vis + dose:vis, A!C); .abc2_basis() takes a term's columns net of
# the intercept and of its margins
cfb <- lapply(c("fa:fb + fa:fb:age + agec", "agec + fa:fb:age + fa:fb"), cov_ab)
cfa <- lapply(c("fa:fb + fab + agec", "fab + agec + fa:fb"), cov_ab); cma <- lapply(c("clinicM + agec", "agec + clinicM"), cov_ab)
cdd <- lapply(c("dose + dose:age", "dose:age + dose"), cov_ab)
gfb <- "covariate fa:fb gives the compared column condition in the samples of A!B (a combination of its columns and the intercept equals it), so it cannot be separated from the comparison; left out of this comparison's fits."
cvd <- abc2_covariates("vis + dose:vis", mc, as.list(ac$SampleID), "condition", "A!C")
Xb <- cbind(age = c(1, 2, 3, 4, 5, 6), smk = c(0, 1, 0, 1, 1, 0)); Xb <- cbind(Xb, agesmk = Xb[, 1] * Xb[, 2])
bb <- .abc2_basis(Xb, 1:3, list("age", "smk", c("age", "smk")), 1:3, 3)
expect(all(vapply(cfb, function(cv) identical(unname(cv$labels), "agec") && sum(cv$keep) == 34 && identical(cv$warnings, c(gfb, contains("fa:fb", "fa:fb:age"))), NA)) &&
       all(vapply(cfa, function(cv) identical(unname(cv$labels), c("fab", "agec")) && sum(cv$keep) == 34 && identical(cv$warnings, gfb), NA)) &&
       all(vapply(cma, function(cv) identical(unname(cv$labels), "agec") && sum(cv$keep) == 34 && identical(cv$warnings, on_s(gives("clinicM"), 39, "clinicM")), NA)) &&
       all(vapply(cdd, function(cv) identical(unname(cv$labels), "dose:age") && sum(cv$keep) == 38 &&
                    identical(cv$warnings, "covariate dose has one value in the samples of A!B (5), so it adjusts nothing there; left out of this comparison's fits: dose."), NA)) &&
       identical(cvd$warnings, c(pergroup("vis", "A!C"), pergroup("dose", "A!C"), contains("vis and dose", "vis:dose"))) && !length(cvd$labels) &&
       ncol(bb) == 1 && max(abs(crossprod(bb, cbind(1, Xb[, 1:2])))) < 1e-8,
       paste("1d: a term that gives the compared column on the samples of the terms that stay; one line per reason; .abc2_basis():",
             paste(vapply(c(cfb, cfa, cma, cdd), function(cv) paste(sum(cv$keep), shown(cv)), ""), collapse = " || "), "||", shown(cvd), "||", ncol(bb)))
# what holds the compared column times a covariate leaves by spans: (age + bmi) in B and 0 in A, with age and bmi, and
# (age + 10 * smoker) in B, with age and smoking, in any order, coding and units; a duration that is 0 in A, a column of A
# next to one of B (dur + doseA) and a clinic with c1 in both groups, c2 in A only and c3 in B only (also clinic3 * age)
# stay; what the rule does not see stays too, without a WARNING: age^2 in B and 0 in A with age, and vage with age. Next
# to such a clinic, the WARNING names the same covariates (what has one value in a group changes nothing there)
prd <- function(t, xs) sprintf("covariate %s holds the compared column condition times a combination of %s in the samples of A!B, so the comparison would be tested at a fixed value of that combination; left out of this comparison's fits.", t, xs)
r2l <- list(list(c("age + bmi + s_B", "s_B + I(bmi / 10) + scale(age)", "bmi + s_B + age"), prd("s_B", "age and bmi")),
            list(c("age + smoking + c_B", "C(factor(smoking), sum) + I(age * 2) + c_B", "c_B + relevel(factor(smoking), ref = 'yes') + age"), prd("c_B", "age and smoking")))
bad <- unlist(lapply(r2l, function(k) { cv <- lapply(k[[1]], cov_ab)
  ok <- vapply(cv, function(z) span_eq(z, cv[[1]]) && length(z$labels) == 2 && identical(z$warnings, k[[2]]) && leakW(z) == 0, NA)
  if (!all(ok)) paste(k[[1]][!ok], "->", vapply(cv[!ok], shown, ""), collapse = " || ") }))
r2c <- list(list(c("clinic3 + age + age_B", "age + age_B + clinic3", "clinic3 * age + age_B"), holds("age_B", "age", "at a fixed value of age")),
            list("clinic3 + age + bmi + s_B", prd("s_B", "age and bmi")))
bad <- c(bad, unlist(lapply(r2c, function(k) { cv <- lapply(k[[1]], cov_ab)
  ok <- vapply(cv, function(z) is.list(z) && identical(z$warnings, k[[2]]) && !any(grepl("_B", z$labels)) && any(startsWith(z$labels, "clinic3")) && leakW(z) == 0, NA)
  if (!all(ok)) paste(k[[1]][!ok], "->", vapply(cv[!ok], function(z) if (is.list(z)) shown(z) else z, ""), collapse = " || ") })))
st <- c("age + dur", "dur + doseA", "clinic3", "clinic3 * age", "age + agesq_B", "age + vage")
bad <- c(bad, unlist(lapply(st, function(f) { cv <- cov_ab(f)
  if (length(cv$warnings) || is.null(cv$covars) || leakW(cv) > 0) paste(f, "->", shown(cv)) })))
expect(!length(bad), paste("1d: what holds the compared column times a covariate, by spans:", paste(bad, collapse = " || ")))
expect(identical(err_of(abc2_covariates("age", mc, as.list(map$SampleID), "condition", "A!B!C")),
                 "abc2's covariates are decided for the two groups of a comparison, and the samples of A!B!C have 3 groups in condition: A, B, C (config key abc2: covariates)."),
       "1d: abc2_covariates() refuses the samples of three groups")
# rv5-stats e3's random designs (seed 7; 10 here): the samples and the kept span do not change with the order, coding, level
# names or units of the terms, and no kept design holds the compared column times a covariate (leakW)
set.seed(7); rf <- file.path(tmp, "random.txt"); bad <- character()
fam <- list(list(c("x", "I(v * x)"), c("I(x * v)", "scale(x)"), c("I(v * x / 10)", "I(x / 10)")),
            list(c("fa:x", "fb:x", "x"), c("x", "x:fb", "x:fa"), c("I(x / 10)", "fa:I(x / 10)", "fb:I(x / 10)")),
            list(c("x", "y", "xB"), c("xB", "y", "x"), c("scale(x)", "I(y * 2)", "xB"), c("I(x / 10)", "y", "xB50")),
            list(c("x", "y", "sxy"), c("sxy", "y", "x"), c("scale(x)", "I(y / 2)", "sxy")),
            list(c("x", "h", "sxh"), c("sxh", "relevel(factor(h), ref = 'w')", "x"), c("C(factor(h), sum)", "I(x / 10)", "sxh")),
            list(c("x", "xm"), c("xm", "x"), c("I(xm / 10)", "scale(x)")),
            list(c("xm", "y", "ym", "h"), c("h", "ym", "y", "xm"), c("I(ym * 3)", "relevel(factor(h), ref = 'w')", "xm", "I(y / 4)")),
            list(c("xm * h", "y"), c("y", "h * xm"), c("relevel(factor(h), ref = 'w') * I(xm / 10)", "scale(y)")))
for (r in 1:10) {
  m3 <- m0; x <- round(rnorm(nrow(m3), 50, 10), 1); if (runif(1) < 0.3) x <- x + 7 * isB
  m3$x <- x; m3$y <- round(rnorm(nrow(m3), 20, 4), 2); m3$h <- sample(c("u", "v", "w"), nrow(m3), TRUE)
  m3$v <- ifelse(isA, sample(c(1, 2), 1), ifelse(isB, sample(c(3, 5), 1), 9)); m3$fa <- as.numeric(isB & runif(nrow(m3)) < 0.5); m3$fb <- as.numeric(isB) - m3$fa
  m3$xm <- x; m3$xm[sample(which(isA | isB), sample(2:6, 1))] <- NA; m3$ym <- m3$y; m3$ym[sample(which(isA | isB), 3)] <- NA
  m3$xB <- x * isB; m3$xB50 <- (x - 50) * isB; m3$sxy <- (x + m3$y) * isB; m3$sxh <- (x + 3 * (m3$h == "u")) * isB
  write.table(m3, rf, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  for (fl in fam) {
    cvs <- lapply(fl, function(trm) tryCatch(abc2_covariates(paste(trm, collapse = " + "), rf, as.list(ab$SampleID), "condition", "A!B"), error = function(e) list(err = conditionMessage(e))))
    if (any(vapply(cvs, function(z) !is.null(z$err), NA)) || !all(vapply(cvs, span_eq, NA, b = cvs[[1]])) || any(vapply(cvs, leakW, 0) > 0))
      bad <- c(bad, paste0("design ", r, ": ", paste(vapply(seq_along(fl), function(i) paste(paste(fl[[i]], collapse = " + "), "->", sum(cvs[[i]]$keep), shown(cvs[[i]])), ""), collapse = " ## ")))
  }
}
expect(!length(bad), paste("1d: random designs:", paste(utils::head(bad, 3), collapse = " || ")))
# a relevel() whose level is not among the comparison's samples compares its other levels with the first of them there
# (NOTE; site3 is s2 only in C; site4 is s9 in A only where age is missing, and in C); site6, s9 only where age is
# missing, cannot be computed on the mapping file's complete cases, so the validator refuses it as it does for every
# consumer; a basis that depends on the data is computed on every sample of the mapping file that has its columns
# (ns()'s knots are the full data's)
cr <- cov_ab("relevel(factor(site3), ref = 's2') + age"); cr4 <- cov_ab("relevel(factor(site4), ref = 's9') + age"); cr6 <- cov_ab("relevel(factor(site6), ref = 's9') + age")
rl <- "NOTE: the reference level '%s' of relevel(factor(%s), ref = \"%s\") is not among the samples of A!B%s, so its first level there, s1, is the reference in this comparison's fits."
cn <- cov_ab("ns(age, 3) + smoking"); hasage <- !is.na(m0$age); nsf <- splines::ns(m0$age[hasage], 3)[match(ab$SampleID[cn$keep], m0[[1]][hasage]), ]
expect(identical(unname(cr$labels), c("relevel(factor(site3), ref = \"s2\")s3", "age")) && !length(cr$warnings) && identical(cr$notes, sprintf(rl, "s2", "site3", "s2", "")) &&
       identical(unname(cr4$labels), c("relevel(factor(site4), ref = \"s9\")s3", "age")) &&
       identical(cr4$notes, sprintf(rl, "s9", "site4", "s9", "; its 2 samples were left out for missing values in age")) &&
       identical(cr6$warnings, "ERROR: The term 'relevel(factor(site6), ref = \"s9\")' could not be computed: 'ref' must be an existing level (config key abc2: covariates).") &&
       isTRUE(all.equal(unname(do.call(cbind, cn$covars[1:3])), unname(nsf[, 1:3]))),
       paste("1d: relevel() without its level in the comparison; ns() from the full data:", shown(cr), cr$notes, shown(cr4), cr4$notes, shown(cr6), shown(cn), sep = " || "))
# abc2 runs with them, with the WARNING, and fits as without them: clinic, w + age and age + w as without covariates,
# factor(wave) + age as age alone; on A!C, constcol + age as age alone
fit <- function(cov, cct = ct, cpred = pred, cmp = "A!B") {
  msgs <- character()
  j <- withCallingHandlers(abc2_job("abc2", sprintf('{"covariates": "%s", "pseudo_sens": false}', cov), mc, cct, cpred, as.list(colnames(cct)), "condition", cmp),
                           message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  list(r = tryCatch(quiet(run_custom_DA(j$df, j$vec, "abc2", covars = j$covars, options = j$options)), error = function(e) conditionMessage(e)),
       n = ncol(j$df), labels = unname(unlist(j$options$cov_labels)), warn = grep("^WARNING: abc2: covariate", msgs, value = TRUE))
}
same <- function(x, y) is.data.frame(x$r) && is.data.frame(y$r) && x$n == y$n && isTRUE(all.equal(x$r$pval, y$r$pval)) && isTRUE(all.equal(x$r$logFC, y$r$logFC))
f0 <- fit(""); fk <- fit("clinic"); fwa <- fit("w + age"); faw <- fit("age + w"); fa <- fit("age"); fv <- fit("factor(wave) + age")
fca <- fit("clinic * age"); fva <- fit("visit * age"); fct <- fit("clin + treat"); fcr <- fit("clin_r + treat"); fcg <- fit("clinic2 + region")
ftr <- fit("treat"); frg <- fit("region")
fws <- fit("w + age + smoking"); fcs <- fit("constage + smoking"); fsm <- fit("smoking")
fiv <- fit("age + I(visit * age)"); fab <- fit("age + age_B"); fs2 <- fit("smoking + smk2")
expect(same(fca, fa) && same(fva, fa) && same(fct, ftr) && same(fcr, ftr) && same(fcg, frg) && same(fws, fsm) && same(fcs, fsm) && fws$n == ncol(ct) &&
       same(fiv, fa) && same(fab, fa) && same(fs2, fsm) && fs2$n == ncol(ct),
       paste("1d: abc2 with clinic * age, visit * age, age + I(visit * age) and age + age_B as with age; clin + treat and clin_r + treat as with treat,",
             "clinic2 + region as with region; w + age + smoking, constage + smoking and smoking + smk2 as smoking, on every sample:", fws$n, fs2$n,
             paste(c(fca$warn, fws$warn, fiv$warn, fs2$warn), collapse = " | ")))
expect(same(fk, f0) && same(fwa, f0) && same(faw, f0) && same(fv, fa) && identical(fv$labels, "age") && any(f0$r$pval < 0.05) &&
       identical(fk$warn, paste0("WARNING: abc2: ", gives("clinic"), "\n")) &&
       identical(fv$warn, "WARNING: abc2: covariate wave has one value in the samples of A!B (1), so it adjusts nothing there; left out of this comparison's fits: factor(wave).\n"),
       paste("1d: abc2 on A!B with clinic, w + age, age + w, factor(wave) + age:", paste(c(if (is.character(fv$r)) fv$r, fk$warn, fwa$warn, fv$warn), collapse = " | ")))
ctc <- as.matrix(counts[, ac$SampleID]); predc <- factor(ac$condition)
fc <- fit("constcol + age", ctc, predc, "A!C"); fca <- fit("age", ctc, predc, "A!C")
expect(same(fc, fca) && identical(fc$labels, "age") && any(fc$r$pval < 0.05) &&
       any(startsWith(fc$warn, "WARNING: abc2: covariate constcol has one value per group in the samples of A!C")),
       paste("1d: abc2 on A!C with constcol + age:", if (is.character(fc$r)) fc$r else paste(fc$warn, collapse = " | ")))
expect(identical(err_of(abc2_covariates("1", mapf, as.list(ab$SampleID), "condition", "A!B")),
                 "covariates \"1\" has no covariate; leave covariates out to fit abc2 without covariates (config key abc2: covariates)."), "1d: covariates \"1\" is refused")
# values with non-ASCII characters, as read_mapping() reads them (left in the native encoding), sort in byte order
mu8 <- file.path(tmp, "utf8.txt"); l <- readLines(mapf); hd <- strsplit(l[1], "\t")[[1]]; ja <- rawToChar(as.raw(c(0x6a, 0xc3, 0xa4)))
for (i in 2:length(l)) { f <- strsplit(l[i], "\t")[[1]]; if (identical(f[match("smoking", hd)], "yes")) { f[match("smoking", hd)] <- ja; l[i] <- paste(f, collapse = "\t") } }
writeLines(l, mu8, useBytes = TRUE)
cv <- tryCatch(abc2_covariates("smoking + age", mu8, as.list(ab$SampleID), "condition", "A!B"), error = function(e) conditionMessage(e))
expect(is.list(cv) && identical(unname(cv$labels), c("smokingno", "age")), paste("1d: a covariate with a non-ASCII value:", if (is.list(cv)) paste(cv$labels, collapse = ", ") else cv))
# a column whose name has non-ASCII characters, as read_mapping() reads it (in the native encoding), written first gives
# the labels and samples of the formula with it written last (größe = 2 * age + 1, so 38 samples), in this process's
# locale, in the C locale and in a UTF-8 locale (R 4.5's radix sort stops on such a name unless it sorts bytes; how R
# writes the name in a label depends on the locale), and abc2_job() fits with it
gr <- rawToChar(as.raw(c(0x67, 0x72, 0xc3, 0xb6, 0xc3, 0x9f, 0x65)))
mgr <- file.path(tmp, "groesse.txt"); l <- readLines(mapf); ia <- match("age", strsplit(l[1], "\t")[[1]])
gv <- vapply(strsplit(l[-1], "\t"), function(f) { a <- suppressWarnings(as.numeric(f[ia])); if (is.na(a)) "" else format(2 * a + 1) }, "")
writeLines(c(paste0(l[1], "\t", gr), paste0(l[-1], "\t", gv)), mgr, useBytes = TRUE)
# per formula: the number of labels, whether smokingyes is one of them, the samples, the number of WARNINGs, the labels' bytes
grs <- function(cv) if (!is.list(cv)) paste("ERROR:", cv) else paste(length(cv$labels), "smokingyes" %in% cv$labels, sum(cv$keep), paste(as.integer(cv$keep), collapse = ""),
  length(cv$warnings), paste(sort(vapply(cv$labels, function(s) paste(charToRaw(s), collapse = ""), "")), collapse = ","))
grf <- function(m, s) vapply(c(paste0("`", gr, "` + smoking"), paste0("smoking + `", gr, "`")), function(f)
  grs(tryCatch(abc2_covariates(f, m, as.list(s), "condition", "A!B"), error = function(e) conditionMessage(e))), "", USE.NAMES = FALSE)
gcs <- file.path(tmp, "groesse.R")
writeLines(c("a <- commandArgs(TRUE)", "for (f in c('da_custom_methods.R', 'model_utils.R', 'ancombc2_formula.R')) source(file.path(a[1], f))",
             "gr <- rawToChar(as.raw(c(0x67, 0x72, 0xc3, 0xb6, 0xc3, 0x9f, 0x65))); m <- read_mapping(a[2])",
             paste("grs <-", paste(deparse(grs, width.cutoff = 500L), collapse = " ")), paste("grf <-", paste(deparse(grf, width.cutoff = 500L), collapse = " ")),
             "cat(grf(a[2], m$SampleID[m$condition %in% c('A', 'B')]), sep = '\\n')"), gcs)
gall <- c(list(grf(mgr, ab$SampleID)), lapply(c("C", if (nzchar(utf8_locale)) utf8_locale), function(lc)
  suppressWarnings(system2("Rscript", c("--vanilla", shQuote(gcs), shQuote(scripts), shQuote(mgr)), stdout = TRUE, stderr = TRUE, env = c(r_libs_env(), paste0("LC_ALL=", lc))))))
expect(length(gall) == 2 + nzchar(utf8_locale) && all(vapply(gall, function(z) length(z) == 2 && identical(z[1], z[2]) &&
         startsWith(z[1], paste("2 TRUE 38", paste(as.integer(!is.na(ab$age)), collapse = ""), "0 ")), NA)),
       paste("1d: a column with a non-ASCII name written first, in this locale, the C locale and", utf8_locale, ":", paste(unlist(gall), collapse = " || ")))
# ... and names it in byte order when a covariate holds the compared column times it (gB: größe in B, 0 in A)
mgb <- file.path(tmp, "groesse_b.txt"); ic <- match("condition", strsplit(l[1], "\t")[[1]])
gbv <- vapply(seq_along(gv), function(i) if (!nzchar(gv[i])) "" else if (strsplit(l[i + 1], "\t")[[1]][ic] == "B") gv[i] else "0", "")
writeLines(c(paste0(l[1], "\t", gr, "\tgB"), paste0(l[-1], "\t", gv, "\t", gbv)), mgb, useBytes = TRUE)
cgb <- tryCatch(abc2_covariates(paste0("`", gr, "` + smoking + gB"), mgb, as.list(ab$SampleID), "condition", "A!B"), error = function(e) conditionMessage(e))
expect(is.list(cgb) && length(cgb$labels) == 2 && sum(cgb$keep) == 38 &&
       identical(cgb$warnings, sprintf("covariate gB holds the compared column condition times %s in the samples of A!B, so the comparison would be tested at a fixed value of %s; left out of this comparison's fits.", gr, gr)),
       paste("1d: a product named by a column with a non-ASCII name:", if (is.list(cgb)) shown(cgb) else cgb))
# ... and a group whose name has non-ASCII characters, first among the samples (A\u00e4 for A), is ordered in byte order
mgv <- file.path(tmp, "groups_utf8.txt"); mv <- read.delim(mapf, check.names = FALSE, colClasses = "character"); aae <- paste0("A", rawToChar(as.raw(c(0xc3, 0xa4))))
mv$condition[mv$condition == "A"] <- aae; write.table(mv, mgv, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
cgv <- tryCatch(abc2_covariates("age + smoking", mgv, as.list(ab$SampleID), "condition", paste0(aae, "!B")), error = function(e) conditionMessage(e))
e3g <- err_of(abc2_covariates("age", mgv, as.list(map$SampleID), "condition", paste0(aae, "!B!C")))
expect(is.list(cgv) && identical(unname(cgv$labels), c("age", "smokingyes")) && sum(cgv$keep) == 38 && !length(cgv$warnings) &&
       identical(e3g, sprintf("abc2's covariates are decided for the two groups of a comparison, and the samples of %s!B!C have 3 groups in condition: %s, B, C (config key abc2: covariates).", aae, aae)),
       paste("1d: a group with a non-ASCII name:", if (is.list(cgv)) shown(cgv) else cgv, "|", e3g))
# abc2_job() gets the formula from --abc2's JSON, which jsonlite marks UTF-8: in a UTF-8 locale, as the pipeline has (in the C
# locale R cannot write a UTF-8 name in the native encoding, for any formula)
jg <- paste0('{"covariates": "`', gr, '` + smoking"}'); Encoding(jg) <- "UTF-8"
olc <- Sys.getlocale("LC_CTYPE"); if (nzchar(utf8_locale)) Sys.setlocale("LC_CTYPE", utf8_locale)
fgr <- tryCatch({ j <- quiet(abc2_job("abc2", jg, mgr, ct, pred, as.list(colnames(ct)), "condition", "A!B"))
                  list(n = ncol(j$df), labels = unname(unlist(j$options$cov_labels)), r = quiet(run_custom_DA(j$df, j$vec, "abc2", covars = j$covars, options = j$options))) },
                error = function(e) conditionMessage(e), finally = Sys.setlocale("LC_CTYPE", olc))
expect(is.list(fgr) && fgr$n == 38 && length(fgr$labels) == 2 && is.data.frame(fgr$r) && nrow(fgr$r) == nrow(ct),
       paste("1d: abc2_job() with a non-ASCII column name written first:", if (is.list(fgr)) fgr$n else fgr))
pair_units <- list(c("S01", "S02"), "S03")         # paired_diff sums a subject's samples in a group: values must agree
expect(grepl("abc2's covariate age differs between S01, S02", err_of(abc2_covariates("age", mapf, pair_units, "condition", "A!B")), fixed = TRUE),
       "1d: a covariate that differs within a summed unit is refused")

# 1e. abc2 with covariates equals ancombc2() with them in fix_formula; abc2_job leaves out samples with a missing value
j <- quiet(abc2_job("abc2", '{"covariates": "age + smoking"}', mapf, ct, pred, as.list(colnames(ct)), "condition", "A!B"))
expect(ncol(j$df) == ncol(ct) - 2 && length(j$vec) == ncol(ct) - 2 && length(j$covars) == 2, "1e: abc2_job")
r <- quiet(run_custom_DA(j$df, j$vec, "abc2", covars = j$covars, options = j$options))
x <- .da_prep(j$df, j$vec)
meta <- x$meta; meta$predictor <- factor(paste0("L", as.integer(meta$predictor), "_")); meta$cov1_ <- j$covars$cov1_; meta$cov2_ <- j$covars$cov2_
fit <- quiet(ANCOMBC::ancombc2(data = x$counts, taxa_are_rows = TRUE, meta_data = meta, fix_formula = "cov1_ + cov2_ + predictor",
  p_adj_method = "BH", pseudo_sens = TRUE, prv_cut = 0, lib_cut = 0, struc_zero = FALSE, n_cl = 1, verbose = FALSE))$res
i <- match(x$safe, fit$taxon)
expect(isTRUE(all.equal(r$pval, fit$p_predictorL2_[i])), "1e: abc2 with covariates is not ancombc2() with them")
# so a categorical covariate reaches ancombc2() as 0/1 columns: with feat102 read in non-smokers only, abc2 tests it,
# where ancombc2() given smoking as the factor fits nothing for it (lfc NA, p = 1; README, abc2)
ctz <- ct; ctz["feat102", ab$SampleID[ab$smoking %in% "yes"]] <- 0
jz <- quiet(abc2_job("abc2", '{"covariates": "age + smoking", "pseudo_sens": false}', mapf, ctz, pred, as.list(colnames(ctz)), "condition", "A!B"))
rz <- quiet(run_custom_DA(jz$df, jz$vec, "abc2", covars = jz$covars, options = jz$options))
mz <- data.frame(age = ab$age, smoking = factor(ab$smoking), condition = factor(ab$condition), row.names = ab$SampleID)[colnames(jz$df), ]
fz <- quiet(ANCOMBC::ancombc2(data = jz$df, taxa_are_rows = TRUE, meta_data = mz, fix_formula = "age + smoking + condition", p_adj_method = "BH",
  pseudo_sens = FALSE, prv_cut = 0, lib_cut = 0, struc_zero = FALSE, n_cl = 1, verbose = FALSE))$res
z1 <- rz[rz$Feature == "feat102", ]; z2 <- fz[fz$taxon == "feat102", ]
expect(nrow(z1) == 1 && z1$pval < 1 && !is.na(z1$logFC) && z1$note == "" && nrow(z2) == 1 && z2$p_conditionB == 1 && is.na(z2$lfc_conditionB),
       paste("1e: feat102 with no reads in the smokers, abc2:", z1$pval, z1$logFC, z1$note, "| ancombc2() given smoking as the factor:", z2$p_conditionB, z2$lfc_conditionB))
expect(identical(abc2_job("lin", '{"covariates": "age"}', mapf, ct, pred, as.list(colnames(ct)), "condition", "A!B")$df, ct),
       "1e: abc2_job leaves other codes alone")

# 1f. struc_zero: a taxon with no reads in B is declared differentially abundant (p = 0, logFC -Inf); without
# struc_zero its coefficient cannot be estimated (pseudo = 0) and it gets p = 1 with a note
ct0 <- ct; ct0[1, pred == "B"] <- 0
r <- quiet(run_custom_DA(ct0, pred, "abc2", options = abc2_options('{"struc_zero": true}')))
expect(r$pval[1] == 0 && r$logFC[1] == -Inf && r$structural_zero[1] == "B" &&
       r$note[1] == "structural zero in B: declared differentially abundant (ANCOM-BC2)", paste("1f: struc_zero:", r$note[1]))
r <- quiet(run_custom_DA(ct0, pred, "abc2"))
expect(r$pval[1] == 1 && r$pval.adj[1] == 1 && r$note[1] == "not estimable: no reads in one group or in a covariate's level",
       paste("1f: not estimable:", r$note[1]))

# 1g. DAtest's spike-in with covariates: testDA gets covars and scores abc2r's runs
td <- quiet(run_custom_testDA(j$df, j$vec, "abc2r", effectSize = 4, R = 2, covars = j$covars, options = j$options))
expect(nrow(td) == 2 && all(c("AUC", "FPR", "FDR", "Power") %in% colnames(td)) && all(td$Method == "ANCOM-BC2 robust (abc2r)"),
       "1g: run_custom_testDA with covariates")

# 1h. what DAtest measures: abc2r's p depends on the sensitivity analysis, so its spike-in runs keep it; abc2's skip it
trc <- new.env(); trc$ps <- logical()
invisible(suppressMessages(trace("ancombc2", where = asNamespace("ANCOMBC"), print = FALSE,
  tracer = substitute(R(pseudo_sens), list(R = function(ps) trc$ps <- c(trc$ps, ps))))))
seen <- vapply(list(c("abc2", "FALSE"), c("abc2", "TRUE"), c("abc2r", "TRUE")), function(z) {
  trc$ps <- logical(); quiet(.custom_fun(z[1], abc2_options(""), spikein = as.logical(z[2]))(ct, pred)); trc$ps[1] }, logical(1))
invisible(suppressMessages(untrace("ancombc2", where = asNamespace("ANCOMBC"))))
expect(identical(seen, c(TRUE, FALSE, TRUE)), paste("1h: pseudo_sens reaching ancombc2() (abc2, abc2 spike-in, abc2r spike-in):", paste(seen, collapse = ", ")))

# 1i. conservative, pseudo and lib_cut reach ancombc2(); a taxon whose only B reads are in a sample that lib_cut drops is
# not estimable
x <- .da_prep(ct, pred)
meta <- x$meta; meta$predictor <- factor(paste0("L", as.integer(meta$predictor), "_"))
direct <- function(...) quiet(ANCOMBC::ancombc2(data = x$counts, taxa_are_rows = TRUE, meta_data = meta, fix_formula = "predictor", p_adj_method = "BH",
                                               pseudo_sens = TRUE, prv_cut = 0, n_cl = 1, verbose = FALSE, ...))$res
i <- match(x$safe, direct()$taxon)
if (isTRUE(v216)) {
  rF <- quiet(run_custom_DA(ct, pred, "abc2", options = abc2_options('{"conservative": false}')))
  dF <- direct(conservative = FALSE)
  expect(identical(rF$passed_ss, dF$passed_ss_predictorL2_[i]) && sum(rF$passed_ss != r2$passed_ss, na.rm = TRUE) > 0,
         "1i: abc2 with conservative: false is not ancombc2() with conservative = FALSE (or the fixture shows no difference)")
} else {
  expect(grepl("conservative: false needs ANCOMBC 2.16.0 or later", err_of(quiet(run_custom_DA(ct, pred, "abc2", options = abc2_options('{"conservative": false}')))), fixed = TRUE),
         "1i: conservative: false on an older ANCOMBC")
}
r1 <- quiet(run_custom_DA(ct, pred, "abc2", options = abc2_options('{"pseudo": 1}')))
expect(isTRUE(all.equal(r1$pval, direct(pseudo = 1)$p_predictorL2_[i])) && !isTRUE(all.equal(r1$pval, r2$pval)), "1i: abc2 with pseudo: 1 is not ancombc2() with pseudo = 1")
bs <- ab$SampleID[pred == "B"]; libs <- colSums(ct); sB <- bs[which.min(libs[bs])]
ctl <- ct; ctl[41, setdiff(bs, sB)] <- 0; ctl[41, sB] <- max(ctl[41, sB], 30)
cut <- unname(colSums(ctl)[sB]) + 1
r <- quiet(run_custom_DA(ctl, pred, "abc2", options = abc2_options(sprintf('{"lib_cut": %d}', cut))))
expect(r$pval[41] == 1 && is.na(r$logFC[41]) && r$note[41] == "not estimable: no reads in one group or in a covariate's level",
       paste("1i: lib_cut leaves the taxon's only B reads out:", r$pval[41], r$note[41]))

# 1j. paired: a feature in one sample per subject cannot be fitted with the subject random intercept (lme4); ANCOM-BC2
# reports p = 1 for it, and the note says why
subj <- factor(ab$subject_ID)
ctp <- ct; ctp[50, ] <- 0
for (k in seq_along(levels(subj))) { j <- which(subj == levels(subj)[k] & pred == (if (k <= 10) "A" else "B")); ctp[50, j[1]] <- 50 }
r <- quiet(run_custom_DA(ctp, pred, "abc2", paired = subj))
expect(r$pval[50] == 1 && is.na(r$logFC[50]) && startsWith(r$note[50], "lme4 cannot fit the subject random intercept on its non-zero samples (number of levels of each grouping factor"),
       paste("1j: paired, a feature lme4 cannot fit:", r$pval[50], r$note[50]))

# 1k. ANCOM-BC2's errors in the user's names. abc2_covariates leaves out a covariate that copies the compared column (vis
# is 1 in A, 2 in B: one value per group); given to the method directly, ANCOM-BC2 stops on it
mv <- file.path(tmp, "visits.txt"); m0 <- read.delim(mapf, check.names = FALSE)
m0$vis <- match(m0$condition, c("A", "B", "C")); write.table(m0, mv, sep = "\t", quote = FALSE, row.names = FALSE)
j <- quiet(abc2_job("abc2", '{"covariates": "vis"}', mv, ct, pred, as.list(colnames(ct)), "condition", "A!B"))
jv <- quiet(abc2_job("abc2", '{"covariates": "age"}', mv, ct, pred, as.list(colnames(ct)), "condition", "A!B"))
jv$covars$cov1_ <- as.numeric(jv$vec == "B"); jv$options$cov_labels <- c(cov1_ = "vis")
e <- err_of(quiet(run_custom_DA(jv$df, jv$vec, "abc2", covars = jv$covars, options = jv$options)))
expect(is.null(j$covars) && startsWith(e, "abc2 (ANCOM-BC2): Estimation failed") && grepl("predictorB", e, fixed = TRUE) && !grepl("predictorL2_", e, fixed = TRUE), paste("1k:", e))

# 1l. more than two levels (no rule runs this): the global test; without pairing its p is the upper-tail Wald F test
# P(F(2, dof) > W / 2), with pairing the likelihood-ratio test against "1 + (1 | paired)"
ct3 <- as.matrix(counts[, map$SampleID]); pred3 <- factor(map$condition)
r3 <- quiet(run_custom_DA(ct3, pred3, "abc2"))
x3 <- .da_prep(ct3, pred3); meta3 <- x3$meta; meta3$predictor <- factor(paste0("L", as.integer(meta3$predictor), "_")); meta3[["1"]] <- 1
d3 <- quiet(ANCOMBC::ancombc2(data = x3$counts, taxa_are_rows = TRUE, meta_data = meta3, fix_formula = "1 + predictor", group = "predictor", global = TRUE,
                             p_adj_method = "BH", pseudo_sens = TRUE, prv_cut = 0, n_cl = 1, verbose = FALSE))
g3 <- d3$res_global
pu <- stats::pf(g3$W / 2, 2, rowSums(!is.na(d3$bias_correct_log_table[g3$taxon, ])) - 3, lower.tail = FALSE)
expect(isTRUE(all.equal(r3$pval, pu[match(x3$safe, g3$taxon)])), "1l: three levels, unpaired: p is not P(F(2, dof) > W / 2)")
r3r <- quiet(run_custom_DA(ct3, pred3, "abc2r")); s3 <- quiet(.abc2_method(FALSE, abc2_options(""), spikein = TRUE)(ct3, pred3))
fail3 <- g3$passed_ss[match(x3$safe, g3$taxon)] %in% FALSE
expect(any(fail3) && all(r3r$pval[fail3] == 1) && isTRUE(all.equal(r3r$pval[!fail3], r3$pval[!fail3])) && all(r3$pval.adj[fail3] == 1) &&
       isTRUE(all.equal(s3$pval, r3$pval)), "1l: three levels: abc2r's p = 1 where passed_ss is FALSE, and abc2's spike-in runs (without the sensitivity analysis) give abc2's p")
trc$fix <- NULL                     # paired: only the formula is checked (the call stops right after it is recorded)
invisible(suppressMessages(trace("ancombc2", where = asNamespace("ANCOMBC"), print = FALSE,
  tracer = substitute({ R(fix_formula, rand_formula); stop("recorded") }, list(R = function(f, r) trc$fix <- c(f, r))))))
e <- err_of(quiet(run_custom_DA(ct3, pred3, "abc2", paired = factor(map$subject_ID))))
invisible(suppressMessages(untrace("ancombc2", where = asNamespace("ANCOMBC"))))
expect(identical(trc$fix, c("1 + predictor", "(1|paired)")) && e == "abc2 (ANCOM-BC2): recorded",
       paste("1l: three levels, paired: the formulas given to ancombc2():", paste(trc$fix, collapse = ", "), e))

# 1m. lme_control is used by the paired fits only: a key that lmerControl() does not have stops them, with its arguments;
# the unpaired fits do not build it
ot <- abc2_options('{"lme_control": {"optimiser": "Nelder_Mead"}}')
e <- err_of(quiet(run_custom_DA(ct, pred, "abc2", paired = subj, options = ot)))
ru <- quiet(run_custom_DA(ct, pred, "abc2", options = ot))
expect(startsWith(e, "abc2: lme_control: unused argument (optimiser = \"Nelder_Mead\"); its keys are the arguments of lme4::lmerControl(): optimizer, ") &&
       endsWith(e, " (config key abc2: lme_control).") && identical(ru$pval, r2$pval), paste("1m: lme_control with an unknown key:", e))

# 1n. paired with covariates: where lmer leaves out a covariate column (the 3rd feature has no reads in the smokers), the
# predictor keeps its own degrees of freedom (ANCOMBC places them by position, abc2_dof_by_name() by name): its p is
# that of an lmerTest fit of the feature's bias-corrected values, written here and read by name
jp <- quiet(abc2_job("abc2", '{"covariates": "smoking", "pseudo_sens": false}', mapf, ct, pred, as.list(colnames(ct)), "condition", "A!B", subject = subj))
ctq <- jp$df; ctq[3, ab$smoking[match(colnames(ctq), ab$SampleID)] %in% "yes"] <- 0
cap <- new.env()
invisible(suppressMessages(trace("ancombc2", where = asNamespace("ANCOMBC"), print = FALSE,
  tracer = substitute(assign("meta", meta_data, envir = E), list(E = cap)), exit = substitute(assign("fit", returnValue(), envir = E), list(E = cap)))))
rp <- tryCatch(quiet(run_custom_DA(ctq, jp$vec, "abc2", paired = jp$subject, covars = jp$covars, options = jp$options)), error = function(e) conditionMessage(e))
invisible(suppressMessages(untrace("ancombc2", where = asNamespace("ANCOMBC"))))
st <- .da_prep(ctq, jp$vec, jp$subject)$safe[3]; bct <- cap$fit$bias_correct_log_table
o <- suppressMessages(lmerTest::lmer(y_crt ~ cov1_ + predictor + (1 | paired), data = data.frame(y_crt = unlist(bct[st, ]), cap$meta[colnames(bct), , drop = FALSE])))
df_o <- summary(o)$coefficients[, "df"]
expect(is.data.frame(rp) && !"cov1_" %in% names(df_o) && abs(df_o[["predictorL2_"]] - df_o[["(Intercept)"]]) > 1 && rp$note[3] == "" &&
       isTRUE(all.equal(rp$pval[3], 2 * stats::pt(abs(rp$W[3]), df_o[["predictorL2_"]], lower.tail = FALSE))),
       paste("1n: paired, a covariate column lmer leaves out:", if (is.data.frame(rp)) paste(rp$pval[3], rp$note[3]) else rp))

# 1o. paired with a covariate: a feature that lme4 can set up but not fit (three samples and three coefficients). ANCOM-BC2 has
# no estimate for it and reports p = q = 1. The note says so, and q, diff and passed_ss are NA. 30 features, to be quick
jo <- quiet(abc2_job("abc2", '{"covariates": "smoking"}', mapf, ct[31:60, ], pred, as.list(colnames(ct)), "condition", "A!B", subject = subj))
cto <- jo$df; cto[21, ] <- 0; cto[21, c("S04", "S10", "S30")] <- 20      # S10 and S30 are one subject
r <- quiet(run_custom_DA(cto, jo$vec, "abc2", paired = jo$subject, covars = jo$covars, options = jo$options))
expect(r$pval[21] == 1 && r$pval.adj[21] == 1 && all(is.na(r[21, c("logFC", "se", "W", "ordering")])) && r$note[21] == "ANCOM-BC2 has no estimate for the taxon; p set to 1" &&
       all(is.na(r[21, c("q", "diff", "passed_ss", "diff_robust")])), paste("1o: paired, a feature lme4 can set up but not fit:", paste(names(r), r[21, ], sep = " = ", collapse = ", ")))
expect(all(r$note[-21] == "") && !anyNA(r[-21, c("logFC", "se", "W", "q", "diff", "passed_ss", "diff_robust")]), "1o: and the other features keep their results")

# ---- 2. The module's scripts ----
if (!isTRUE(v216)) {
  skip("test_ancombc2.R part 2 (the ancombc2 module)", "an R library with ANCOMBC 2.16.0 or later", "FALAPHYL_ANCOMBC_LIB")
} else {
  defaults <- list(fix_formula = "", rand_formula = "", group = "", levels = list(), tax_level = "feature", p_adj_method = "holm",
    alpha = 0.05, prv_cut = 0.1, lib_cut = 0, s0_perc = 0.05, pseudo = 0, pseudo_sens = TRUE, conservative = TRUE,
    struc_zero = FALSE, neg_lb = FALSE, global = FALSE, pairwise = FALSE, dunnet = FALSE, trend = FALSE, n_cl = 1,
    verbose = TRUE, iter_control = list(tol = 0.01, max_iter = 20, verbose = FALSE), em_control = list(tol = 1e-5, max_iter = 100),
    lme_control = setNames(list(), character()), mdfdr_control = list(fwer_ctrl_method = "holm", B = 100),
    trend_control = list(B = 100, contrasts = setNames(list(), character())), null_permutations = 0, null_variable = "",
    compare_conservative = FALSE)
  settings <- function(...) { s <- defaults; a <- list(...); for (k in names(a)) s[[k]] <- a[[k]]; jsonlite::toJSON(s, auto_unbox = TRUE, digits = NA) }
  fit_script <- file.path(scripts, "ancombc2_fit.R")
  run_fit <- function(s, prefix, taxonomy = "", libs = ancombc_lib, input = tsv, extra = character()) {
    r <- run_script(fit_script, c("-i", shQuote(input), "-m", shQuote(mapf), paste0("--taxonomy=", shQuote(taxonomy)),
                                  paste0("--settings=", shQuote(s)), "--threads=1", paste0("--prefix=", shQuote(file.path(tmp, prefix))), extra), libs)
    r$log <- c(r$stdout, r$stderr)
    r
  }
  out <- function(prefix, what) file.path(tmp, paste0(prefix, "–", what))
  read_out <- function(prefix, what) read.delim(out(prefix, what), check.names = FALSE, quote = "", stringsAsFactors = FALSE)
  failed <- function(what, r) paste(what, "failed:", paste(tail(r$stderr, 6), collapse = " | "))
  # the module's functions in this process (ANCOMBC 2.16.0 is loaded: part 1 ran with it)
  source(file.path(scripts, "ancombc2_utils.R"))
  sl <- function(...) {        # the settings as ancombc2_fit.R reads them
    s <- jsonlite::fromJSON(settings(...), simplifyVector = FALSE)
    for (k in names(s)) if (is.list(s[[k]]) && !length(s[[k]]) && !k %in% c("levels", "lme_control")) s[[k]] <- list()
    s
  }
  cnt0 <- abc2m_read_counts(tsv)
  notax <- abc2m_read_taxonomy("", rownames(cnt0))
  fe <- rownames(cnt0)
  run_mod <- function(s, cnt = cnt0) { p <- abc2m_prepare(cnt, map, notax, s); f <- quiet(abc2m_fit(p, s, 1, quiet = TRUE)); list(p = p, f = f, tb = abc2m_tables(p, s, f), s = s) }
  # ancombc2() called directly on the data the module gave it, and its tables in the user's names
  direct_call <- function(m, ...) { set.seed(1234); quiet(ANCOMBC::ancombc2(data = m$f$data, aggregate_data = m$f$aggregate_data, taxa_are_rows = TRUE,
    meta_data = m$p$meta, fix_formula = m$p$fix, rand_formula = if (nzchar(m$p$rand)) m$p$rand, group = if (nzchar(m$p$group)) "g1_",
    p_adj_method = "holm", n_cl = 1, verbose = FALSE, ...)) }
  as_user <- function(d, m) { d$taxon <- abc2m_lookup(d$taxon, m$p$names_map); names(d) <- abc2m_translate(names(d), m$p$tokens); d }
  same_cells <- function(a, b) {   # every non-NA cell of a equals b's, rows matched by taxon
    i <- match(a$taxon, b$taxon)
    all(vapply(setdiff(names(a), "taxon"), function(cl) { k <- !is.na(a[[cl]]) & !(is.character(a[[cl]]) & a[[cl]] == ""); !is.null(b[[cl]]) && isTRUE(all.equal(a[[cl]][k], b[[cl]][i][k])) }, logical(1)))
  }

  # 2a. a fixed-effects fit with every test
  full <- settings(name = "full", fix_formula = "age + smoking + condition", group = "condition", levels = c("A", "B", "C"),
                   global = TRUE, pairwise = TRUE, dunnet = TRUE, trend = TRUE, struc_zero = TRUE,
                   trend_control = list(B = 100, contrasts = list(up = "increasing", peak_B = list(umbrella = "B"))))
  r <- run_fit(full, "full")
  expect(r$status == 0, failed("2a: the fit", r))
  for (f in c("summary.txt", "res.tsv", "samp_frac.tsv", "delta.tsv", "feature_table.tsv", "bias_correct_log_table.tsv", "not_tested.tsv", "fit.rds"))
    expect(file.exists(out("full", f)), paste("2a: no", f))
  res <- read_out("full", "res.tsv")
  coefs <- c("(Intercept)", "age", "smokingyes", "conditionB", "conditionC")
  expect(identical(colnames(res), c("taxon", unlist(lapply(c("lfc", "se", "W", "p", "q", "diff", "passed_ss", "diff_robust"), function(z) paste0(z, "_", coefs))))),
         paste("2a: res columns:", paste(colnames(res), collapse = ",")))
  sm <- readLines(out("full", "summary.txt"))
  expect(sm[1] == "# ANCOM-BC2 (ANCOMBC 2.16.0): analysis full" && "# n = 57 of 60 samples" %in% sm &&
         "# as passed to ancombc2(): fix_formula = \"1 + c1_ + c2_ + g1_\"" %in% sm &&
         "# names: c1_ = age; c2_ = smokingyes; g1_L2_ = conditionB; g1_L3_ = conditionC" %in% sm &&
         "NOTE: 3 sample(s) with a missing value in age are left out: S02, S06, S60." %in% sm &&
         "# group: condition (levels A, B, C; reference A, from levels)" %in% sm, paste("2a: summary:", paste(sm, collapse = " | ")))

  # 2b. the module's tables are ancombc2()'s, called with the user's names (the safe names change nothing)
  child <- file.path(tmp, "direct.R")
  writeLines(c(
    "suppressMessages(library(ANCOMBC))",
    sprintf("counts <- read.delim(%s, skip = 1, check.names = FALSE, row.names = 1)", deparse(tsv)),
    sprintf("map <- read.delim(%s, check.names = FALSE, na.strings = c('NA', ''))", deparse(mapf)),
    "colnames(map)[1] <- 'SampleID'; map <- map[!is.na(map$age), ]; rownames(map) <- map$SampleID",
    "map$condition <- factor(map$condition, levels = c('A', 'B', 'C'))",
    "set.seed(1234)",
    "fit <- suppressWarnings(suppressMessages(ancombc2(data = as.matrix(counts[, map$SampleID]), taxa_are_rows = TRUE, meta_data = map,",
    "  fix_formula = 'age + smoking + condition', p_adj_method = 'holm', group = 'condition', struc_zero = TRUE, global = TRUE, verbose = FALSE)))",
    sprintf("saveRDS(list(res = fit$res, global = fit$res_global), %s)", deparse(file.path(tmp, "direct.rds")))), child)
  d <- run_script(child, first_libs = ancombc_lib)
  expect(d$status == 0, failed("2b: the direct call", d))
  dr <- readRDS(file.path(tmp, "direct.rds"))
  i <- match(res$taxon, dr$res$taxon)
  same <- vapply(c("lfc_", "se_", "p_", "q_"), function(z) isTRUE(all.equal(res[[paste0(z, "conditionB")]], dr$res[[paste0(z, "conditionB")]][i])) &&
                   isTRUE(all.equal(res[[paste0(z, "age")]], dr$res[[paste0(z, "age")]][i])), logical(1))
  expect(all(same), paste("2b: the module's res differs from ancombc2() with the user's names:", paste(names(same)[!same], collapse = ",")))

  # 2c. the plots and every component table; res_global is ancombc2()'s, plus the upper-tail test P(F > W/(k-1))
  o_script <- file.path(scripts, "ancombc2_output.R")
  r <- run_script(o_script, c("-i", shQuote(out("full", "fit.rds")), "--plots", paste0("--waterfall=", shQuote(out("full", "waterfall.svg"))),
                              paste0("--heatmap=", shQuote(out("full", "heatmap–res.svg")))), ancombc_lib)
  expect(r$status == 0 && file.size(out("full", "waterfall.svg")) > 1000 && file.size(out("full", "heatmap–res.svg")) > 1000, failed("2c: plots", r))
  for (cmp in c("res_global", "res_pair", "res_dunn", "res_trend", "zero_ind", "ss_tab")) {
    r <- run_script(o_script, c("-i", shQuote(out("full", "fit.rds")), paste0("--component=", cmp), paste0("--table=", shQuote(out("full", paste0(cmp, ".tsv")))),
                                if (startsWith(cmp, "res_")) paste0("--heatmap=", shQuote(out("full", paste0("heatmap–", cmp, ".svg"))))), ancombc_lib)
    expect(r$status == 0 && file.exists(out("full", paste0(cmp, ".tsv"))), failed(paste("2c:", cmp), r))
  }
  # each test's heatmap draws its significant taxa (an empty plot says "no taxon with q <= alpha")
  n_called <- vapply(c("res_global", "res_pair", "res_dunn", "res_trend"), function(cmp) {
    hm <- out("full", paste0("heatmap–", cmp, ".svg")); svg <- paste(readLines(hm, warn = FALSE), collapse = "\n")
    tb <- read_out("full", paste0(cmp, ".tsv")); dc <- grep("^diff_", names(tb), value = TRUE); dc <- dc[!grepl("^diff_(robust|upper)", dc)]
    called <- tb$taxon[vapply(seq_len(nrow(tb)), function(i) any(unlist(tb[i, dc]) %in% TRUE), NA)]
    ok <- file.size(hm) > 1000 && (if (length(called)) any(vapply(called, function(t) grepl(t, svg, fixed = TRUE), NA)) else grepl("no taxon with q", svg, fixed = TRUE))
    if (ok) length(called) else -1L
  }, 1L)
  expect(all(n_called >= 0) && sum(n_called > 0) >= 3, paste("2c: heatmaps of the tests (taxa called, -1 = wrong):", paste(names(n_called), n_called, collapse = ", ")))
  gl <- read_out("full", "res_global.tsv")
  expect(isTRUE(all.equal(gl$p_val, dr$global$p_val[match(gl$taxon, dr$global$taxon)])), "2c: res_global p_val is not ancombc2()'s")
  expect(identical(colnames(gl), c("taxon", "W", "p_val", "q_val", "diff_abn", "passed_ss", "diff_robust_abn", "p_val_upper", "q_val_upper",
                                   "diff_abn_upper", "passed_ss_upper", "diff_robust_upper")), paste("2c: res_global columns:", paste(colnames(gl), collapse = ",")))
  # p_val_upper = P(F(2, dof) > W / 2), dof = the taxon's samples with a value minus the design's rank on them, computed
  # here from the written tables and the mapping file
  bct <- read_out("full", "bias_correct_log_table.tsv"); rownames(bct) <- bct$taxon; bct <- as.matrix(bct[, -1])
  mk <- map[match(colnames(bct), map$SampleID), ]; mk$condition <- factor(mk$condition, levels = c("A", "B", "C"))
  X <- stats::model.matrix(~ age + smoking + condition, mk)
  dof <- vapply(gl$taxon, function(t) { k <- !is.na(bct[t, ]); sum(k) - qr(X[k, , drop = FALSE])$rank }, 1)
  expect(nrow(gl) > 100 && !anyNA(gl$p_val_upper) && isTRUE(all.equal(gl$p_val_upper, unname(stats::pf(gl$W / 2, 2, dof, lower.tail = FALSE)))) &&
         isTRUE(all.equal(gl$q_val_upper, stats::p.adjust(gl$p_val_upper, "holm"))) && identical(gl$diff_abn_upper, gl$q_val_upper <= 0.05),
         "2c: res_global p_val_upper is not P(F(2, dof) > W / 2), or q_val_upper not its holm adjustment")
  rp <- read_out("full", "res_pair.tsv")
  pc <- c("conditionB", "conditionC", "conditionC_conditionB")
  expect(all(c(paste0("p_upper_", pc), paste0("q_upper_", pc), paste0("diff_upper_", pc), paste0("passed_ss_upper_", pc), paste0("diff_robust_upper_", pc)) %in% colnames(rp)),
         paste("2c: res_pair upper-tail columns:", paste(colnames(rp), collapse = ",")))
  expect(identical(colnames(read_out("full", "zero_ind.tsv")), c("taxon", paste0("structural_zero (condition = ", c("A", "B", "C"), ")"))), "2c: zero_ind columns")
  expect(identical(colnames(read_out("full", "res_trend.tsv")), c("taxon", "lfc_conditionB", "lfc_conditionC", "se_conditionB", "se_conditionC", "W",
                    "p_val", "q_val", "diff_abn", "passed_ss", "diff_robust_abn", "patterns_consistent")), "2c: res_trend columns")

  # 2d. refusals, before any fit
  r <- run_fit(settings(name = "bad", fix_formula = "age + smoking", group = "condition"), "bad")
  expect(r$status != 0 && any(grepl("group condition must be a term of its own in fix_formula (age + smoking), e.g. fix_formula: \"age + smoking + condition\" (config key ancombc2 (analysis 'bad'): group).", r$log, fixed = TRUE)),
         failed("2d: group not in fix_formula", r))
  e <- err_of(abc2m_prepare(cnt0, map, notax, sl(name = "bad", fix_formula = "condition + (1 | subject_ID)")))
  expect(refused(e, bars[["fix"]], "'(1 | subject_ID)' is a random effect; put random effects in rand_formula, e.g. rand_formula: \"(1 | subject_ID)\"",
                 "config key ancombc2 (analysis 'bad'): fix_formula"), paste("2d: bars in fix_formula:", e))
  r <- run_fit(settings(name = "bad", fix_formula = "condition", group = "condition", levels = c("A", "B"), global = TRUE), "bad")
  expect(r$status != 0 && any(grepl("the global test needs 3 or more levels of condition; it has 2 (A, B)", r$log, fixed = TRUE)), failed("2d: global with 2 levels", r))
  r <- run_fit(settings(name = "bad", fix_formula = "condition", group = "condition", lib_cut = 40000), "bad")
  expect(r$status != 0 && any(grepl("of condition have fewer than 2 samples left after lib_cut 40000 (a sample's reads in the features that pass prv_cut, as ANCOM-BC2 counts them); ANCOM-BC2 needs at least 2 per level. Lower lib_cut, or leave the level out with levels (config key ancombc2 (analysis 'bad'): lib_cut).", r$log, fixed = TRUE)),
         failed("2d: a level left with fewer than 2 samples by lib_cut", r))
  e <- err_of(abc2m_prepare(cnt0, map, notax, sl(name = "bad", fix_formula = "age + condition", group = "age")))
  expect(grepl("group age is numeric; ANCOM-BC2 compares the levels of a categorical column. List its values under levels (e.g. levels: [", e, fixed = TRUE), paste("2d: numeric group:", e))
  wb <- "config key ancombc2 (analysis 'bad'): fix_formula"
  expect(refused(err_of(abc2m_prepare(cnt0, map, notax, sl(name = "bad", fix_formula = "condition + offset(log(age))"))), off[["fix"]],
                 "offset(log(age)) cannot be used: ANCOM-BC2 has no offset", wb), "2d: offset() in fix_formula")
  expect(refused(err_of(abc2m_prepare(cnt0, map, notax, sl(name = "bad", fix_formula = "0 + age + condition"))), icpt[["fix"]],
                 "'0' removes the intercept, which ANCOM-BC2's bias correction needs", wb), "2d: removing the intercept")
  expect(refused(err_of(abc2m_prepare(cnt0, map, notax, sl(name = "bad", fix_formula = "0 + age + condition - 1"))), icpt[["fix"]],
                 "'0' and '- 1' remove the intercept, which ANCOM-BC2's bias correction needs; remove them", wb), "2d: two tokens that remove the intercept")
  e <- err_of(abc2m_prepare(cnt0, map, notax, sl(name = "bad", fix_formula = "age + condition", group = "condition", levels = list("A"))))
  expect(e == "group condition has 1 level left (A); ANCOM-BC2 needs 2 or more (config key ancombc2 (analysis 'bad'): group).", paste("2d: one level left:", e))
  e <- err_of(abc2m_prepare(cnt0[, 0, drop = FALSE], map, notax, sl(name = "bad", fix_formula = "age + condition", group = "condition")))
  expect(startsWith(e, "No sample of the feature table is in the mapping file"), paste("2d: no sample in the mapping file:", e))
  sb <- sl(name = "bad", fix_formula = "condition", group = "condition", pseudo_sens = FALSE); sb$lme_control <- list(optimiser = "Nelder_Mead")
  e <- err_of(abc2m_fit(abc2m_prepare(cnt0, map, notax, sb), sb, 1, quiet = TRUE))
  expect(startsWith(e, "lme_control: unused argument (optimiser = \"Nelder_Mead\"); its keys are the arguments of lme4::lmerControl(): optimizer, ") &&
         endsWith(e, " (config key ancombc2 (analysis 'bad'): lme_control)."), paste("2d: lme_control with an unknown key:", e))
  # rand_formula that lme4 cannot fit on any taxon stops with lme4's reason, in the user's names; (1 || g), which lme4
  # 2.0.1 cannot expand, is the same model as (1 | g) and is passed as such
  sb <- sl(name = "bad", fix_formula = "condition", rand_formula = "(1 + condition | subject_ID)", group = "condition", pseudo_sens = FALSE)
  e <- err_of(quiet(abc2m_fit(abc2m_prepare(cnt0, map, notax, sb), sb, 1, quiet = TRUE)))
  expect(startsWith(e, "rand_formula cannot be fitted by lme4 on any feature's non-zero samples (lme4: number of observations (=60) <= number of random effects (=60) for term (1 + condition | subject_ID)") &&
         endsWith(e, "(config key ancombc2 (analysis 'bad'): rand_formula)."), paste("2d: rand_formula that lme4 cannot fit:", e))
  pd <- abc2m_prepare(cnt0, map, notax, sl(name = "dbl", fix_formula = "condition", rand_formula = "(1 || subject_ID)", group = "condition"))
  expect(pd$rand == "(1 | b1_)" && "NOTE: rand_formula: (1 || subject_ID) has only an intercept, so it is the same model as (1 | subject_ID), which is what ancombc2() gets (lme4 2.0.1 cannot expand an intercept-only ||)." %in% pd$notes,
         paste("2d: (1 || subject_ID):", pd$rand))
  # names with spaces or symbols, written in backticks; values in any encoding (as read_mapping() reads them), in byte order
  mb <- map; mb[["smoking status"]] <- mb$smoking; mb[["run-batch"]] <- rep(c("r1", "r2", "r3"), length.out = nrow(mb))
  sp <- sl(name = "sp", fix_formula = "age + `smoking status` + condition", group = "smoking status", pseudo_sens = FALSE)
  pp <- abc2m_prepare(cnt0, mb, notax, sp)
  fp <- quiet(abc2m_fit(pp, sp, 1, quiet = TRUE)); tp <- abc2m_tables(pp, sp, fp)
  e <- err_of(abc2m_prepare(cnt0, mb, notax, sl(name = "bad", fix_formula = "age + age:`smoking status`", group = "smoking status")))
  pr <- abc2m_prepare(cnt0, mb, notax, sl(name = "rb", fix_formula = "condition", rand_formula = "(1 | subject_ID) + (1 | `run-batch`)", group = "condition"))
  expect(pp$fix == "1 + c1_ + c2_ + c3_ + g1_" && identical(pp$levels, c("no", "yes")) && identical(pp$c_labels, c("age", "conditionB", "conditionC")) &&
         "lfc_smoking statusyes" %in% names(tp$res) && pr$rand == "(1 | b1_) + (1 | b2_)" &&
         e == "group smoking status must be a term of its own in fix_formula (age + age:`smoking status`), e.g. fix_formula: \"age + age:`smoking status` + `smoking status`\" (config key ancombc2 (analysis 'bad'): group).",
         paste("2d: names with a space or a hyphen:", pp$fix, pr$rand, e))
  # ANCOM-BC2 warns for every group of two levels that the tests of three or more levels are switched off: the module stops when
  # one of them is asked for (above), so without them its summary does not repeat that warning
  expect(!any(grepl("3 categories", c(fp$warnings, abc2m_summary(pp, sp, fp, tp)), fixed = TRUE)),
         paste("2d: ANCOM-BC2's warning on a group of two levels:", paste(fp$warnings, collapse = " | ")))
  # names in byte order whatever the collation (ruling R1): the random effect's grouping levels, the heatmap's columns
  # and rows, the waterfall's panels and bars (en_US.UTF-8 collates _r3 < r1 < R2; bytes give R2 < _r3 < r1)
  oc <- Sys.getlocale("LC_COLLATE"); if (!nzchar(suppressWarnings(Sys.setlocale("LC_COLLATE", "en_US.UTF-8")))) invisible(suppressWarnings(Sys.setlocale("LC_COLLATE", "C.UTF-8")))
  mb[["batch2"]] <- rep(c("r1", "R2", "_r3"), length.out = nrow(mb))
  pb2 <- abc2m_prepare(cnt0, mb, notax, sl(name = "rb2", fix_formula = "condition", rand_formula = "(1 | batch2)", group = "condition"))
  tb2 <- data.frame(taxon = c("t1", "t2"), lfc_r1 = c(1, -1), diff_r1 = TRUE, se_r1 = 0.1, lfc_R2 = c(-2, 2), diff_R2 = TRUE, se_R2 = 0.1,
                    lfc__r3 = c(3, -3), diff__r3 = TRUE, se__r3 = 0.1, check.names = FALSE)
  hm2 <- abc2m_heatmap(list(res = tb2), "res", list(group = ""), list(name = "b", alpha = 0.05)); wf2 <- abc2m_waterfall(list(res = tb2), list(name = "b", alpha = 0.05))
  invisible(Sys.setlocale("LC_COLLATE", oc))
  expect(identical(levels(pb2$meta$b1_), c("R2", "_r3", "r1")) && identical(levels(hm2$data$column), c("R2", "_r3", "r1")) &&
         identical(levels(hm2$data$taxon), c("t2", "t1")) && identical(levels(wf2$data$coefficient), c("R2", "_r3", "r1")) &&
         identical(sub("\r.*", "", levels(wf2$data$key)), rep(c("R2", "_r3", "r1"), each = 2)) && identical(sub("^.*\r", "", levels(wf2$data$key)), c("t2", "t1", "t1", "t2", "t1", "t2")),
         paste("2d: byte order of the random effect's levels and the plots:", paste(levels(pb2$meta$b1_), collapse = " "), "|", paste(levels(hm2$data$column), collapse = " "),
               "|", paste(levels(hm2$data$taxon), collapse = " "), "|", paste(levels(wf2$data$key), collapse = " ")))
  # the waterfall's turned names stay inside the picture, also the name of the first bar: where each name starts, from the
  # place of its end and the length of the text that the SVG gives
  tw <- data.frame(taxon = sprintf("k__Bacteria; p__Firmicutes; c__Bacilli; o__Lactobacillales; f__Family%d; g__Genus%d", 1:12, 1:12), lfc_g1 = 12:1, diff_g1 = TRUE, se_g1 = 0.1,
                   passed_ss_g1 = FALSE, lfc_g2 = 1:12, diff_g2 = rep(c(TRUE, FALSE), 6), se_g2 = 0.1, passed_ss_g2 = TRUE)
  wsvg <- file.path(tmp, "waterfall.svg"); abc2m_save_svg(abc2m_waterfall(list(res = tw), list(name = "b", alpha = 0.05)), wsvg, 16, 8)
  nm <- grep("rotate(-60)", readLines(wsvg), value = TRUE, fixed = TRUE)
  starts <- as.numeric(sub(".*translate\\(([0-9.]+),.*", "\\1", nm)) - as.numeric(sub(".*textLength='([0-9.]+)px'.*", "\\1", nm)) * cos(pi / 3)
  expect(length(starts) == 18 && all(starts > 0), paste("2d: the waterfall's names start inside the picture:", paste(round(starts), collapse = " ")))
  mu8 <- file.path(tmp, "utf8_group.txt"); l <- readLines(mapf); hd <- strsplit(l[1], "\t")[[1]]; ua <- rawToChar(as.raw(c(0x47, 0x72, 0x75, 0x70, 0x70, 0x65, 0x2d, 0xc3, 0xa4)))
  for (i in 2:length(l)) { f <- strsplit(l[i], "\t")[[1]]; if (identical(f[match("condition", hd)], "A")) { f[match("condition", hd)] <- ua; l[i] <- paste(f, collapse = "\t") } }
  writeLines(l, mu8, useBytes = TRUE)
  pu8 <- tryCatch(abc2m_prepare(cnt0, read_mapping(mu8), notax, sl(name = "u8", fix_formula = "age + condition", group = "condition")), error = function(e) conditionMessage(e))
  expect(is.list(pu8) && identical(lapply(pu8$levels, charToRaw), lapply(c("B", "C", ua), charToRaw)), paste("2d: a group whose first sample's value is not ASCII:", if (is.list(pu8)) paste(pu8$levels, collapse = ", ") else pu8))
  # 2d. the group's reference (Task 11e, config key reference_levels): levels wins, with a NOTE; levels: [] takes the key's
  # level first (NOTE), else the order of README "Model formulas" (healthy before Periodontitis); a reference that no
  # sample analysed has stops (R1, with the samples left out for missing values), for levels too; the fit script reads it
  mhp <- map; mhp$condition <- ifelse(map$condition == "A", "healthy", "Periodontitis")
  shp <- function(...) sl(name = "hp", fix_formula = "age + condition", group = "condition", ...)
  ph1 <- abc2m_prepare(cnt0, mhp, notax, shp()); ph2 <- abc2m_prepare(cnt0, mhp, notax, shp(), refs = c(condition = "Periodontitis"))
  ph3 <- abc2m_prepare(cnt0, mhp, notax, shp(levels = list("healthy", "Periodontitis")), refs = c(condition = "Periodontitis"))
  ph4 <- abc2m_prepare(cnt0, mhp, notax, shp(levels = list("healthy", "Periodontitis")), refs = c(condition = "gingivitis"))
  wins <- "NOTE: levels (config key ancombc2 (analysis 'hp')) puts healthy first, and this analysis uses it; config key reference_levels names %s for condition."
  expect(identical(ph1$levels, c("healthy", "Periodontitis")) && identical(ph1$tokens[["g1_L2_"]], "conditionPeriodontitis") && identical(ph1$ref_from, "order") &&
         identical(ph2$levels, c("Periodontitis", "healthy")) && identical(ph2$tokens[["g1_L2_"]], "conditionhealthy") && identical(ph2$ref_from, "reference_levels") &&
         "NOTE: the reference level of condition is Periodontitis (config key reference_levels)." %in% ph2$notes &&
         identical(ph3$levels, c("healthy", "Periodontitis")) && sprintf(wins, "Periodontitis") %in% ph3$notes && identical(ph3$ref_from, "levels") &&
         identical(ph4$levels, c("healthy", "Periodontitis")) && sprintf(wins, "gingivitis") %in% ph4$notes,
         paste("2d: the group's reference from levels, reference_levels or the order:", paste(c(ph1$levels, "|", ph2$levels, ph2$notes, "|", ph3$notes, "|", ph4$notes), collapse = " ")))
  mtf <- map; mtf$smk <- map$smoking == "yes"
  ptf <- abc2m_prepare(cnt0, mtf, notax, sl(name = "tf", fix_formula = "age + smk", group = "smk"), refs = c(smk = "true"))
  mr <- map; mr$grp <- ifelse(is.na(map$age), "R", ifelse(map$condition == "A", "x", "y"))
  e1 <- err_of(abc2m_prepare(cnt0, mr, notax, sl(name = "r1", fix_formula = "age + grp", group = "grp"), refs = c(grp = "R")))
  e2 <- err_of(abc2m_prepare(cnt0, mr, notax, sl(name = "r2", fix_formula = "age + grp", group = "grp", levels = list("R", "x", "y"))))
  e3 <- err_of(abc2m_prepare(cnt0, mhp, notax, shp(), refs = c(condition = "gingivitis")))
  expect(identical(ptf$levels, c("TRUE", "FALSE")) && identical(ptf$tokens[["g1_L2_"]], "smkFALSE") &&
         grepl("The reference level 'R' of column 'grp' (config key reference_levels) is not among its values in the 57 samples analysed: x, y; its 3 samples were left out for missing values in age (config key ancombc2 (analysis 'r1'): group).", e1, fixed = TRUE) &&
         identical(e2, "the reference level 'R' of grp (the first of levels) has no sample among the 57 samples analysed; its 3 samples were left out for missing values in age; list another level first (config key ancombc2 (analysis 'r2'): levels).") &&
         grepl("The reference level 'gingivitis' of column 'condition' (config key reference_levels) is not among its values in the 60 samples of analysis 'hp': healthy, Periodontitis (config key ancombc2 (analysis 'hp'): group).", e3, fixed = TRUE),
         paste("2d: a TRUE/FALSE group with the key true; a reference without samples:", paste(c(ptf$levels, e1, e2, e3), collapse = " | ")))
  # levels take a number as YAML gives it (ancombc2.smk's str(): 1 is "1", 1.0 is "1.0") and each must be one of the
  # group's values (README, ruling R6); reference_levels instead refuses unquoted numbers (Task 11e)
  pv1 <- abc2m_prepare(cnt0, map, notax, sl(name = "vn", fix_formula = "visit", group = "visit", levels = list("2", "1")))
  ev1 <- err_of(abc2m_prepare(cnt0, map, notax, sl(name = "vn", fix_formula = "visit", group = "visit", levels = list("1.0", "2"))))
  # codes such as 010 in the mapping file are read as numbers: the message says so and gives the text to write
  mz <- map; mz$code <- c(A = 10, B = 20, C = 30)[as.character(mz$condition)]
  ev2 <- err_of(abc2m_prepare(cnt0, mz, notax, sl(name = "vn", fix_formula = "code", group = "code", levels = list("010", "020", "40"))))
  ev3 <- err_of(abc2m_prepare(cnt0, mz, notax, sl(name = "vn", fix_formula = "code", group = "code", levels = list("10", "40"))))
  expect(identical(pv1$levels, c("2", "1")) &&
         identical(ev1, "level(s) '1.0' of visit are not in the mapping file (its values: 1, 2, 3). The column is read as numbers, so write 1 for '1.0' (config key ancombc2 (analysis 'vn'): levels).") &&
         identical(ev2, "level(s) '010', '020' and '40' of code are not in the mapping file (its values: 10, 20, 30). The column is read as numbers, so write 10 for '010' and 20 for '020' (config key ancombc2 (analysis 'vn'): levels).") &&
         identical(ev3, "level(s) '40' of code are not in the mapping file (its values: 10, 20, 30) (config key ancombc2 (analysis 'vn'): levels)."),
         paste("2d: numeric levels as YAML gives them:", paste(pv1$levels, collapse = ", "), "|", ev1, "|", ev2, "|", ev3))
  r <- run_fit(settings(name = "rl", fix_formula = "smoking + condition", group = "condition"), "rl", extra = "--reference_levels='condition=C&smoking=yes&'")
  sm <- if (r$status == 0) readLines(out("rl", "summary.txt")) else r$log
  expect(r$status == 0 && "# group: condition (levels C, A, B; reference C, from reference_levels)" %in% sm &&
         "# names: c1_ = smokingno; g1_L2_ = conditionA; g1_L3_ = conditionB" %in% sm && "NOTE: the reference level of condition is C (config key reference_levels)." %in% sm &&
         "# NOTE: the reference level of smoking is yes (config key reference_levels)." %in% sm,
         paste("2d: ancombc2_fit.R --reference_levels:", paste(grep("group|names|NOTE", sm, value = TRUE), collapse = " | ")))
  chk <- readLines(file.path(scripts, "ancombc2_check.R")); fitl <- readLines(fit_script)
  expect(identical(grep("abc2m_prepare(", c(chk, fitl), fixed = TRUE), grep("abc2m_prepare\\(.*refs = reference_levels_arg\\(opt\\$reference_levels\\)\\)", c(chk, fitl))) &&
         length(grep("abc2m_prepare(", c(chk, fitl), fixed = TRUE)) == 3 && grepl("--reference_levels", chk[grep("option_list", chk) + 1], fixed = TRUE),
         "2d: ancombc2_fit.R and both checks of ancombc2_check.R prepare with config key reference_levels")
  # fix_formula's columns must be separable on the samples analysed (visit is 1, 2, 3 where condition is A, B, C): refused
  # before the fit, in the user's names; on the samples that lib_cut keeps too (lib_cut 10 leaves out the smokers here)
  r <- run_fit(settings(name = "bad", fix_formula = "age * visit + condition", group = "condition"), "bad")
  expect(r$status != 0 && any(grepl(paste("fix_formula cannot be estimated on the 57 samples analysed: conditionC is a combination of the intercept, visit and conditionB.",
                                          "ANCOM-BC2 needs every column of fix_formula to be separable from the others; leave out the term or the samples that cause this",
                                          "(config key ancombc2 (analysis 'bad'): fix_formula)."), r$stderr, fixed = TRUE)), failed("2d: a collinear formula", r))
  # the patients as a fixed effect next to the diagnosis: a long message, and R cuts the text of a stop at 1,000 letters. It names
  # twelve columns of each combination, and the advice and the config key at its end are there
  many <- data.frame(`#SampleID` = sprintf("P%03d", 1:120), patient = sprintf("patient_of_the_second_study_%03d", rep(1:60, each = 2)), diagnosis = rep(c("healthy", "gingivitis", "periodontitis"), each = 2), check.names = FALSE)
  write.table(many, file.path(tmp, "many.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
  reads <- rbind(c("#OTU ID", many[[1]]), cbind(paste0("t", 1:20), matrix(20 + (7 * 1:2400) %% 31, 20))); write.table(reads, file.path(tmp, "many.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  r <- run_script(fit_script, c("-i", shQuote(file.path(tmp, "many.tsv")), "-m", shQuote(file.path(tmp, "many.txt")), "--taxonomy=", paste0("--settings=", shQuote(settings(name = "many", fix_formula = "diagnosis + patient", group = "diagnosis"))),
                                "--threads=1", paste0("--prefix=", shQuote(file.path(tmp, "many")))), ancombc_lib)
  e <- grep("cannot be estimated on the 120 samples", r$stderr, value = TRUE, fixed = TRUE)
  expect(r$status != 0 && length(e) == 1 && nchar(e) > 1000 && grepl("study_026 and 10 more; patientpatient_of_the_second_study_060 is a combination of ", e, fixed = TRUE) &&
         endsWith(e, "leave out the term or the samples that cause this (config key ancombc2 (analysis 'many'): fix_formula)."), paste("2d: a long message:", paste(c(nchar(e), substring(e, pmax(1, nchar(e) - 200)), tail(r$stderr, 2)), collapse = " | ")))
  cl <- cnt0; smk <- map$SampleID[map$smoking %in% "yes"]; cl[, smk] <- 0; cl[1, smk] <- 1
  sc <- sl(name = "lc", fix_formula = "smoking + condition", group = "condition", lib_cut = 10, prv_cut = 0)
  e <- err_of(quiet(abc2m_fit(abc2m_prepare(cl, map, notax, sc), sc, 1, quiet = TRUE)))
  expect(identical(e, paste0("fix_formula cannot be estimated on the ", sum(!map$smoking %in% "yes" & !is.na(map$smoking)), " samples that lib_cut 10 keeps: smokingyes has one value in them. ",
                             "ANCOM-BC2 needs every column of fix_formula to be separable from the others; lower lib_cut, or leave out the term (config key ancombc2 (analysis 'lc'): fix_formula).")),
         paste("2d: fix_formula on the samples lib_cut keeps:", e))
  # an error of ANCOM-BC2 in the user's names (a design changed after the module's check: c2_, smokingyes, copies conditionC)
  st2 <- sl(name = "tr", fix_formula = "age + smoking + condition", group = "condition", pseudo_sens = FALSE)
  pt2 <- abc2m_prepare(cnt0, map, notax, st2); pt2$meta$c2_ <- as.numeric(pt2$meta$g1_ == "L3_")
  e <- err_of(quiet(abc2m_fit(pt2, st2, 1, quiet = TRUE)))
  expect(startsWith(e, "ANCOM-BC2 (analysis 'tr'): Estimation failed for the following covariates:\nconditionC\n") && !grepl("g1_", e, fixed = TRUE),
         paste("2d: ANCOM-BC2's error in the user's names:", e))
  if (tryCatch(utils::packageVersion("ANCOMBC", lib.loc = test_lib) < "2.16.0", error = function(e) FALSE)) {
    r <- run_fit(full, "old", libs = character())     # the test library's ANCOMBC (2.12.1 when this was written)
    expect(r$status != 0 && any(grepl("The ancombc2 module needs ANCOMBC 2.16.0 or later; this environment has", r$log, fixed = TRUE)), failed("2d: version guard", r))
  } else skip("test_ancombc2.R part 2d (the module stops with an older ANCOMBC)", "a test library with ANCOMBC before 2.16.0", "FALAPHYL_TEST_LIB")

  # 2e. the checks: null permutations (free: no rand_formula) and conservative TRUE vs FALSE
  chk <- settings(name = "chk", fix_formula = "age + smoking + condition", group = "condition", global = TRUE, null_permutations = 2, compare_conservative = TRUE)
  c_script <- file.path(scripts, "ancombc2_check.R")
  r <- run_script(c_script, c("--null", "-i", shQuote(tsv), "-m", shQuote(mapf), "--taxonomy=", paste0("--settings=", shQuote(chk)), "--threads=1",
                              paste0("--table=", shQuote(out("chk", "null.tsv"))), paste0("--plot=", shQuote(out("chk", "null.svg")))), ancombc_lib)
  expect(r$status == 0, failed("2e: null check", r))
  nl <- read_out("chk", "null.tsv")
  expect(identical(colnames(nl), c("permutation", "test", "taxa", "structural_zero", "p_below_alpha", "diff", "diff_robust", "share_p_below_alpha")) &&
         identical(nl$test[nl$permutation == "all"], c("conditionB", "conditionC", "global", "global (upper tail)")) &&
         all(nl$taxa[nl$permutation == "all"] == 240) && all(nl$structural_zero == 0) && any(grepl("null check: 2 permutations of condition (free)", r$stderr, fixed = TRUE)),
         paste("2e: null table:", paste(nl$test, collapse = ",")))
  # null.tsv's "all" rows and null.svg's panels keep the tests in abc2m_null_rows()'s order (the coefficients, then the
  # global tests) whatever the collation (ruling R1): a group Group with levels a, b, A gives Groupb and GroupA, which C
  # collates GroupA < Groupb < global and en_US.UTF-8 global < GroupA < Groupb
  ntst <- c("Groupb", "GroupA", "global", "global (upper tail)")
  nrw <- lapply(1:2, function(r) data.frame(permutation = r, test = ntst, taxa = 10L, structural_zero = 0L, p_below_alpha = c(1L, 0L, 2L, r), diff = 0L,
                                            diff_robust = 0L, stringsAsFactors = FALSE))
  npv <- setNames(lapply(seq_along(ntst), function(i) seq(0.01, 0.99, length.out = 10 * i)), ntst)
  nord <- function(lc) {
    oc <- Sys.getlocale("LC_COLLATE"); on.exit(invisible(Sys.setlocale("LC_COLLATE", oc)))
    if (!nzchar(suppressWarnings(Sys.setlocale("LC_COLLATE", lc)))) return(NULL)
    tb <- abc2m_null_table(nrw)$table; lay <- ggplot2::ggplot_build(abc2m_null_plot(npv, "t"))$layout$layout
    c(lc = lc, sorted = paste(sort(ntst), collapse = "|"), all = paste(tb$test[tb$permutation == "all"], collapse = "|"),
      panels = paste(as.character(lay$test[order(lay$PANEL)]), collapse = "|"))
  }
  expect(identical(abc2m_null_plot(npv, "t")$labels$y, "p-values"), "2e: null.svg counts the p-values of all permutations together, not the taxa")
  no <- do.call(rbind, lapply(c("C", "en_US.UTF-8", "C.UTF-8"), nord))
  expect(nrow(no) >= 2 && all(no[, c("all", "panels")] == paste(ntst, collapse = "|")) && any(no[, "sorted"] != paste(ntst, collapse = "|")),
         paste("2e: the order of the tests in null.tsv's all rows and null.svg's panels:", paste(apply(no, 1, paste, collapse = " "), collapse = " ; ")))
  # the permutations: free ones move the labels and keep the group sizes; with (1 | subject_ID) a column that varies within
  # every subject moves within subjects, a subject-level column moves with its subject, and a mix of the two stops
  p0 <- abc2m_prepare(cnt0, map, notax, sl(name = "chk", fix_formula = "age + smoking + condition", group = "condition"))
  d <- abc2m_null_design(p0, sl(name = "chk", fix_formula = "age + smoking + condition", group = "condition"))
  pm <- abc2m_null_perms(d, 3)
  expect(d$scheme == "free" && all(vapply(pm, function(z) !identical(z, d$vals) && identical(sort(z), sort(d$vals)), logical(1))), "2e: free permutations")
  sw <- sl(name = "w", fix_formula = "smoking + condition", rand_formula = "(1 | subject_ID)", group = "condition")
  pw <- abc2m_prepare(cnt0, map, notax, sw); d <- abc2m_null_design(pw, sw); pm <- abc2m_null_perms(d, 3)
  subj_of <- pw$map$subject_ID
  expect(d$scheme == "within" && all(vapply(pm, function(z) !identical(z, d$vals) &&
         all(tapply(seq_along(z), subj_of, function(j) identical(sort(z[j]), sort(d$vals[j])))), logical(1))), "2e: within-subject permutations")
  sw$null_variable <- "smoking"
  d <- abc2m_null_design(pw, sw); pm <- abc2m_null_perms(d, 3)
  lab <- function(z) tapply(z, subj_of, function(u) paste(unique(u), collapse = "+"))
  expect(d$scheme == "whole" && all(vapply(pm, function(z) !identical(z, d$vals) && !any(grepl("+", lab(z), fixed = TRUE)) &&
         identical(sort(unname(lab(z))), sort(unname(lab(d$vals)))), logical(1))), "2e: whole-subject permutations")
  mm2 <- map; mm2$mix <- ifelse(mm2$subject_ID %in% unique(mm2$subject_ID)[1:10], as.character(mm2$condition), "A")
  sx <- sl(name = "x", fix_formula = "mix + condition", rand_formula = "(1 | subject_ID)", group = "condition", null_variable = "mix")
  px <- abc2m_prepare(cnt0, mm2, notax, sx)
  expect(grepl("mix is constant within some groups of subject_ID (the random effect's grouping column) and varies within others", err_of(abc2m_null_design(px, sx)), fixed = TRUE),
         "2e: a column constant within some subjects and varying within others stops the null check")
  # a structural zero under permuted labels is a call: for a coefficient when the taxon is one in that level or in the
  # reference but not both, for the global test when it is one in some levels but not all
  ptab <- list(group = "condition", levels = c("A", "B", "C"))
  tb0 <- list(res = data.frame(taxon = c("t1", "t2"), p_conditionB = c(0.01, 0.5), p_conditionC = c(0.2, 0.03), diff_conditionB = c(TRUE, FALSE),
                               diff_conditionC = c(FALSE, TRUE), diff_robust_conditionB = c(TRUE, FALSE), diff_robust_conditionC = c(FALSE, FALSE)),
              zero_ind = data.frame(taxon = c("t1", "t2", "t3", "t4", "t5"), A = c(FALSE, FALSE, TRUE, FALSE, FALSE), B = c(FALSE, FALSE, FALSE, TRUE, TRUE),
                                    C = c(FALSE, FALSE, FALSE, TRUE, FALSE)),
              res_global = data.frame(taxon = c("t1", "t2"), p_val = c(0.01, 0.02), diff_abn = c(TRUE, FALSE), diff_robust_abn = c(TRUE, FALSE)))
  nr <- abc2m_null_rows(tb0, ptab, list(alpha = 0.05), "condition", 1)$rows
  expect(identical(nr$structural_zero, c(3L, 2L, 3L)) && identical(nr$taxa, c(5L, 5L, 5L)) && identical(nr$p_below_alpha, c(4L, 3L, 5L)) &&
         identical(nr$diff, c(4L, 3L, 4L)) && identical(nr$diff_robust, c(4L, 2L, 4L)), paste("2e: structural zeros in the null table:", paste(capture.output(print(nr)), collapse = " | ")))
  # the upper-tail row: its diff_robust is NA when the module's diff_robust_upper is (no sensitivity analysis, or refits
  # that could not be matched), not the count of the structural zeros
  tb0$res_global$p_val_upper <- c(0.005, 0.5); tb0$res_global$diff_abn_upper <- c(TRUE, FALSE); tb0$res_global$diff_robust_upper <- c(NA, NA)
  nu <- abc2m_null_rows(tb0, ptab, list(alpha = 0.05), "condition", 1)$rows
  expect(identical(nu$test, c("conditionB", "conditionC", "global", "global (upper tail)")) && identical(nu$diff_robust, c(4L, 2L, 4L, NA)) &&
         identical(nu$diff[4], 4L) && identical(nu$p_below_alpha[4], 4L), paste("2e: the upper-tail row's diff_robust:", paste(capture.output(print(nu)), collapse = " | ")))
  r <- run_script(c_script, c("--conservative", "-i", shQuote(tsv), "-m", shQuote(mapf), "--taxonomy=", paste0("--settings=", shQuote(chk)), "--threads=1",
                              paste0("--table=", shQuote(out("chk", "conservative.tsv")))), ancombc_lib)
  cs <- read_out("chk", "conservative.tsv")
  expect(r$status == 0 && identical(cs$test, c("age", "smokingyes", "conditionB", "conditionC", "global", "global (upper tail)")), failed("2e: conservative", r))
  up_n <- vapply(c(TRUE, FALSE), function(cv) sum(run_mod(sl(name = "chk", fix_formula = "age + smoking + condition", group = "condition", global = TRUE,
                                                             conservative = cv))$tb$res_global$diff_robust_upper %in% TRUE), 1)
  expect(identical(as.numeric(cs[cs$test == "global (upper tail)", c("diff_robust_conservative_TRUE", "diff_robust_conservative_FALSE")]), up_n),
         paste("2e: conservative.tsv's upper-tail row:", paste(cs[nrow(cs), ], collapse = ","), "; the module's own tables:", paste(up_n, collapse = ",")))
  # the counts are those of ancombc2() called directly, with conservative TRUE and with FALSE
  cnts <- vapply(c(TRUE, FALSE), function(cv) {
    d <- direct_call(list(p = p0, f = list(data = p0$data, aggregate_data = NULL)), global = TRUE, conservative = cv, prv_cut = 0.1)
    c(vapply(c("c1_", "c2_", "g1_L2_", "g1_L3_"), function(z) sum(d$res[[paste0("diff_robust_", z)]]), 1), global = sum(d$res_global$diff_robust_abn))
  }, numeric(5))
  c5 <- cs[cs$test != "global (upper tail)", ]
  expect(identical(as.numeric(c5$diff_robust_conservative_TRUE), unname(cnts[, 1])) && identical(as.numeric(c5$diff_robust_conservative_FALSE), unname(cnts[, 2])) &&
         any(cnts[, 1] != cnts[, 2]), paste("2e: conservative counts", paste(c5$diff_robust_conservative_TRUE, collapse = ","), "/", paste(c5$diff_robust_conservative_FALSE, collapse = ","),
                                              "; direct", paste(cnts, collapse = ",")))

  # 2f. a random intercept, at genus level (names from the feature IDs: 20 genera, the other 100 features Unassigned)
  r <- run_fit(settings(name = "gm", fix_formula = "condition", rand_formula = "(1 | subject_ID)", group = "condition", tax_level = "genus", global = TRUE), "gm")
  expect(r$status == 0, failed("2f: genus, random intercept", r))
  gm <- read_out("gm", "res.tsv")
  sm <- readLines(out("gm", "summary.txt"))
  expect(nrow(gm) == 21 && "Unassigned" %in% gm$taxon && "# as passed to ancombc2(): fix_formula = \"1 + g1_\", rand_formula = \"(1 | b1_)\"" %in% sm &&
         "NOTE: 100 of 120 features have no genus name; they are summed into the taxon 'Unassigned'." %in% sm &&
         any(startsWith(sm, "NOTE: with rand_formula the global test, and so the screen of the pairwise test, is ANCOM-BC2's likelihood-ratio test")),
         paste("2f:", nrow(gm), "taxa;", paste(sm, collapse = " | ")))
  # subjects called 1.1 and 1.10 are two subjects: as numbers they would be one. Everything is as with the names subj01 to subj20
  x <- read.delim(mapf, check.names = FALSE, colClasses = "character"); u <- sort(unique(x$subject_ID)); dots <- file.path(tmp, "dots.txt")
  x$subject_ID <- sort(sprintf("1.%d", seq_along(u)), method = "radix")[match(x$subject_ID, u)]; write.table(x, dots, sep = "\t", quote = FALSE, row.names = FALSE)
  s0 <- settings(name = "gm", fix_formula = "condition", rand_formula = "(1 | subject_ID)", group = "condition", tax_level = "genus", global = TRUE)
  r <- run_fit(s0, "gd", extra = c("-m", shQuote(dots)))
  lines <- function(p, f) grep("^# fit: ", tryCatch(readLines(out(p, f)), error = function(e) "none"), invert = TRUE, value = TRUE)   # without the seconds that the fit took
  other <- Filter(function(f) !identical(lines("gm", f), lines("gd", f)), c("summary.txt", "res.tsv", "samp_frac.tsv", "delta.tsv", "not_tested.tsv"))
  expect(r$status == 0 && !length(other), paste("2f: subjects 1.1 and 1.10 are two subjects; other results in", paste(other, collapse = ", "), failed("", r)))
  # the same taxa from a taxonomy file in the rule's format (biom convert --to-tsv --header-key taxonomy), with plain feature IDs
  ids <- sprintf("ASV%03d", seq_along(fe))
  plain <- file.path(tmp, "plain.tsv"); taxf <- file.path(tmp, "taxonomy.tsv")
  body <- cbind(`#OTU ID` = ids, as.data.frame(cnt0, check.names = FALSE))
  writeLines("# Constructed from biom file", plain); suppressWarnings(write.table(body, plain, sep = "\t", quote = FALSE, row.names = FALSE, append = TRUE))
  writeLines("# Constructed from biom file", taxf)
  suppressWarnings(write.table(cbind(body, taxonomy = ifelse(grepl("^k__", fe), fe, "None")), taxf, sep = "\t", quote = FALSE, row.names = FALSE, append = TRUE))
  r <- run_fit(settings(name = "gt", fix_formula = "condition", rand_formula = "(1 | subject_ID)", group = "condition", tax_level = "genus", global = TRUE), "gt",
               taxonomy = taxf, input = plain)
  gt <- if (r$status == 0) read_out("gt", "res.tsv") else NULL
  expect(r$status == 0 && identical(gt$taxon, gm$taxon) && isTRUE(all.equal(gt[, -1], gm[, -1])), failed("2f: genus names from a taxonomy file", r))
  # the rule's taxonomy file (ancombc2_taxonomy.py, in the biom environment) from an HDF5 biom whose taxonomy is a list
  # and missing for 100 features, and from a JSON biom whose taxonomy is one text (biom convert --header-key taxonomy
  # stops on the first and splits the second into characters)
  # a python with the package biom: the variable's, else the one next to the program biom
  biom_py <- find_program("FALAPHYL_BIOM_PYTHON", file.path(dirname(find_program("FALAPHYL_BIOM", "biom")), "python"))
  if (!nzchar(biom_py)) {
    skip("test_ancombc2.R 2f (the taxonomy of biom files)", "a python with the package biom", "FALAPHYL_BIOM_PYTHON")
  } else {
    gen <- file.path(tmp, "mkbiom.py")
    writeLines(c("import sys, numpy as np", "from biom import Table", "from biom.util import biom_open",
                 "rows = [l.rstrip('\\n').split('\\t') for l in open(sys.argv[1]) if not l.startswith('# ')]",
                 "lin = [r[0] for r in rows[1:]]; ids = ['ASV%03d' % (i + 1) for i in range(len(lin))]",
                 "data = np.array([[float(x) for x in r[1:]] for r in rows[1:]])",
                 "parts = [[p.strip() for p in t.split(';')] if t.startswith('k__') else None for t in lin]",
                 "with biom_open(sys.argv[2], 'w') as f: Table(data, ids, rows[0][1:], observation_metadata=[{'taxonomy': p} for p in parts]).to_hdf5(f, 'test')",
                 "open(sys.argv[3], 'w').write(Table(data, ids, rows[0][1:], observation_metadata=[{'taxonomy': '; '.join(p) if p else ''} for p in parts]).to_json('test'))"), gen)
    h5 <- file.path(tmp, "partial.biom"); js <- file.path(tmp, "string.biom")
    g <- suppressWarnings(system2(biom_py, c("-I", shQuote(gen), shQuote(tsv), shQuote(h5), shQuote(js)), stdout = TRUE, stderr = TRUE))
    want <- ifelse(grepl("^k__", fe), fe, "")
    for (b in c(h5, js)) {
      tf <- paste0(b, ".tsv")
      o <- suppressWarnings(system2(biom_py, c("-I", shQuote(file.path(scripts, "ancombc2_taxonomy.py")), shQuote(b), shQuote(tf)), stdout = TRUE, stderr = TRUE))
      got <- if (file.exists(tf)) abc2m_read_taxonomy(tf, ids) else NULL
      expect(is.null(attr(g, "status")) && is.null(attr(o, "status")) && identical(unname(got), want) && identical(readLines(tf, n = 1), "#OTU ID\ttaxonomy"),
             paste("2f: the taxonomy of", basename(b), ":", paste(c(g, o), collapse = " | ")))
    }
  }

  # 2g. full formulas: an interaction with the group, and a function term. The module equals ancombc2() given the same
  # model in the package's own syntax: "age * condition + smoking" as written, and "scale(age, scale = FALSE) * condition
  # + smoking" (the centring the NOTE suggests) as a centred column agec. Cells the module set to NA are not compared.
  # smoking reaches ancombc2() as the 0/1 column smokingyes; given the factor itself, ancombc2() differs when a taxon's
  # samples with reads all have one value of it, which no taxon of the fixture has (the last check of 2g).
  writeLines(c(
    "suppressMessages(library(ANCOMBC))",
    sprintf("counts <- read.delim(%s, skip = 1, check.names = FALSE, row.names = 1)", deparse(tsv)),
    sprintf("map <- read.delim(%s, check.names = FALSE, na.strings = c('NA', ''))", deparse(mapf)),
    "colnames(map)[1] <- 'SampleID'; map <- map[!is.na(map$age), ]; rownames(map) <- map$SampleID",
    "map$condition <- factor(map$condition, levels = c('A', 'B', 'C')); map$agec <- map$age - mean(map$age)",
    "one <- function(f) { set.seed(1234); fit <- suppressWarnings(suppressMessages(ancombc2(data = as.matrix(counts[, map$SampleID]), taxa_are_rows = TRUE,",
    "  meta_data = map, fix_formula = f, p_adj_method = 'holm', group = 'condition', global = TRUE, verbose = FALSE))); list(res = fit$res, global = fit$res_global) }",
    sprintf("saveRDS(list(ix = one('age * condition + smoking'), cx = one('agec * condition + smoking')), %s)", deparse(file.path(tmp, "direct2.rds")))), child)
  d <- run_script(child, first_libs = ancombc_lib)
  expect(d$status == 0, failed("2g: the direct calls", d))
  dr2 <- readRDS(file.path(tmp, "direct2.rds"))
  same_as <- function(prefix, direct, rename = identity) {
    m <- read_out(prefix, "res.tsv"); i <- match(m$taxon, direct$res$taxon)
    ok <- vapply(setdiff(colnames(m), "taxon"), function(cl) {
      dcol <- direct$res[[rename(cl)]]; k <- !is.na(m[[cl]])
      !is.null(dcol) && isTRUE(all.equal(m[[cl]][k], dcol[i][k]))
    }, logical(1))
    g <- readRDS(out(prefix, "fit.rds"))$tables$res_global; k <- !is.na(g$p_val)
    c(ok, res_global = isTRUE(all.equal(g$p_val[k], direct$global$p_val[match(g$taxon, direct$global$taxon)][k])))
  }
  r <- run_fit(settings(name = "ix", fix_formula = "age * condition + smoking", group = "condition", global = TRUE), "ix")
  expect(r$status == 0, failed("2g: age * condition + smoking", r))
  ok <- same_as("ix", dr2$ix)
  expect(all(ok) && length(ok) == 57, paste("2g: age * condition + smoking differs from ancombc2():", paste(names(ok)[!ok], collapse = ",")))
  expect(any(grepl("NOTE: age is numeric and enters the interaction age:condition uncentred", readLines(out("ix", "summary.txt")), fixed = TRUE)),
         "2g: no NOTE on the uncentred age in age:condition")
  r <- run_fit(settings(name = "cx", fix_formula = "scale(age, scale = FALSE) * condition + smoking", group = "condition", global = TRUE), "cx")
  expect(r$status == 0, failed("2g: scale(age, scale = FALSE) * condition + smoking", r))
  ok <- same_as("cx", dr2$cx, function(cl) gsub("scale(age, scale = FALSE)", "agec", cl, fixed = TRUE))
  expect(all(ok) && length(ok) == 57, paste("2g: scale(age, scale = FALSE) * condition + smoking differs from ancombc2() with a centred column:", paste(names(ok)[!ok], collapse = ",")))
  expect(!any(grepl("interaction", readLines(out("cx", "summary.txt")), fixed = TRUE)), "2g: a NOTE on the centred scale(age, scale = FALSE) in an interaction")
  # the NOTE judges each part of an interaction by its values: no NOTE for poly() (centred), no scale() advice for a
  # function or basis term, and a categorical part interacting with the group names the reference level
  int_notes <- function(f) grep("interact", abc2m_prepare(cnt0, map, notax, sl(name = "n", fix_formula = f, group = "condition"))$notes, value = TRUE)
  n1 <- int_notes("poly(age, 2) * condition"); n2 <- int_notes("log(age) * condition"); n3 <- int_notes("splines::ns(age, 3) * condition"); n4 <- int_notes("smoking * condition")
  # with config key reference_levels for smoking (Task 11e note item 5): its level, also without smoking's main effect,
  # where the NOTE takes smoking's order from reference_order() as the validator does
  int_key <- function(f) grep("interact", abc2m_prepare(cnt0, map, notax, sl(name = "n", fix_formula = f, group = "condition"), refs = c(smoking = "yes"))$notes, value = TRUE)
  n5 <- int_key("smoking * condition"); n6 <- int_key("condition + condition:smoking")
  expect(length(n5) == 1 && grepl("compare the levels of condition at smoking = yes (the reference level of smoking)", n5, fixed = TRUE) &&
         length(n6) == 1 && grepl("compare the levels of condition at smoking = yes (the reference level of smoking)", n6, fixed = TRUE),
         paste("2g: interaction NOTEs with config key reference_levels:", paste(c(n5, n6), collapse = " | ")))
  expect(!length(n1) && length(n2) == 1 && grepl("at log(age) = 0", n2, fixed = TRUE) && !grepl("scale(", n2, fixed = TRUE) &&
         length(n3) == 1 && grepl("where every column of splines::ns(age, 3) is 0", n3, fixed = TRUE) && !grepl("scale(", n3, fixed = TRUE) &&
         length(n4) == 1 && grepl("compare the levels of condition at smoking = no (the reference level of smoking)", n4, fixed = TRUE),
         paste("2g: interaction NOTEs:", paste(c(n1, n2, n3, n4), collapse = " | ")))
  # every term but the group reaches ancombc2() as numeric columns, a categorical covariate as 0/1 columns: with feat102
  # read in non-smokers only, the module equals ancombc2() given smokingyes as a 0/1 column, while ancombc2() given smoking
  # as the factor fits nothing for feat102 (lm stops on a one-level factor: every lfc NA, every p 1), moves the other taxa
  # a little through the bias it estimates from every taxon it fits, and stops with trend = TRUE where the call with the
  # 0/1 column runs (README, not_tested.tsv)
  cnf <- cnt0; cnf["feat102", map$SampleID[map$smoking %in% "yes"]] <- 0
  mfa <- run_mod(sl(name = "fac", fix_formula = "age + smoking + condition", group = "condition", levels = c("A", "B", "C"), pseudo_sens = FALSE), cnf)
  rfa <- mfa$tb$res
  mtf <- data.frame(age = map$age, smoking = factor(map$smoking), condition = factor(map$condition, levels = c("A", "B", "C")), row.names = map$SampleID)[mfa$p$samples, ]
  ctf <- cnf[, mfa$p$samples]; ctf <- ctf[rowSums(ctf) > 0, ]
  user_call <- function(meta, f, ...) { set.seed(1234); quiet(ANCOMBC::ancombc2(data = ctf, taxa_are_rows = TRUE, meta_data = meta, fix_formula = f, group = "condition",
                                                                               p_adj_method = "holm", prv_cut = 0.1, pseudo_sens = FALSE, n_cl = 1, verbose = FALSE, ...)) }
  mt01 <- mtf; mt01$smoking <- as.numeric(mtf$smoking == "yes"); names(mt01)[names(mt01) == "smoking"] <- "smokingyes"
  d01 <- user_call(mt01, "age + smokingyes + condition")$res
  dfa <- user_call(mtf, "age + smoking + condition")$res
  tco <- list(contrast = list(matrix(c(1, 0, -1, 1), 2, byrow = TRUE)), node = list(2), solver = "ECOS", B = 10)
  etr <- err_of(user_call(mtf, "age + smoking + condition", trend = TRUE, trend_control = tco))
  etr01 <- err_of(user_call(mt01, "age + smokingyes + condition", trend = TRUE, trend_control = tco))
  f102 <- function(d, pre) unlist(d[d$taxon == "feat102", grep(paste0("^", pre, "_"), names(d))])
  oth <- setdiff(rfa$taxon, "feat102"); io <- match(oth, rfa$taxon); jo <- match(oth, dfa$taxon)
  dmx <- vapply(c("lfc_conditionB", "q_conditionB", "p_conditionB"), function(cl) max(abs(rfa[[cl]][io] - dfa[[cl]][jo]), na.rm = TRUE), 1)
  calls <- sum(vapply(grep("^diff_", names(rfa), value = TRUE), function(cl) sum(rfa[[cl]][io] != dfa[[cl]][jo], na.rm = TRUE), 1))
  expect(identical(sort(names(rfa)), sort(names(d01))) && same_cells(rfa, d01) && identical(names(which(is.na(f102(rfa, "p")))), "p_smokingyes") &&
         all(f102(dfa, "p") == 1) && all(is.na(f102(dfa, "lfc"))) && all(dmx > 0) && dmx[["lfc_conditionB"]] < 0.01 && dmx[["q_conditionB"]] < 0.05 &&
         calls == 0 && nzchar(etr) && !nzchar(etr01),
         paste("2g: a categorical covariate as 0/1 columns, against ancombc2() given the factor: feat102", paste(names(f102(rfa, "p")), signif(f102(rfa, "p"), 3), collapse = " "),
               "| ancombc2():", paste(signif(f102(dfa, "p"), 3), collapse = " "), "| other taxa max |d|", paste(names(dmx), signif(dmx, 3), collapse = " "),
               "| calls changed", calls, "| trend with the factor:", etr, "| with the 0/1 column:", etr01))

  # 2h. NA where ANCOM-BC2's numbers do not hold, compared with ancombc2() called directly on the data the module gave it.
  # Fixture edits: the 5th feature has no reads in C, the 6th none in A (the reference), the 7th none in the smokers.
  cnt <- cnt0
  cnt[fe[5], map$SampleID[map$condition == "C"]] <- 0
  cnt[fe[6], map$SampleID[map$condition == "A"]] <- 0
  cnt[fe[7], map$SampleID[map$smoking %in% "yes"]] <- 0
  vig <- list(up = list(rows = list(c(1, 0), c(-1, 1)), node = 2), down = list(rows = list(c(-1, 0), c(1, -1)), node = 2), peak_B = list(rows = list(c(1, 0), c(1, -1)), node = 1))
  sm <- sl(name = "m", fix_formula = "age + smoking + condition", group = "condition", levels = c("A", "B", "C"), global = TRUE, pairwise = TRUE, dunnet = TRUE,
           trend = TRUE, pseudo_sens = FALSE, trend_control = list(B = 100, contrasts = vig))
  m <- run_mod(sm, cnt)
  d <- direct_call(m, prv_cut = 0.1, pseudo_sens = FALSE, global = TRUE, pairwise = TRUE, dunnet = TRUE, trend = TRUE,       # the vignette's matrices
                   trend_control = list(contrast = list(matrix(c(1, -1, 0, 1), 2), matrix(c(-1, 1, 0, -1), 2), matrix(c(1, 1, 0, -1), 2)), node = list(2, 2, 1), B = 100))
  res <- m$tb$res
  na_coef <- function(t, cf) all(is.na(unlist(res[res$taxon == t, paste0(c("lfc_", "se_", "W_", "p_", "q_", "diff_"), cf)])))
  masked <- function(t, cfs) all(vapply(coefs, function(cf) na_coef(t, cf) == (cf %in% cfs), logical(1)))
  expect(masked(fe[5], "conditionC") && masked(fe[6], c("(Intercept)", "conditionB", "conditionC")) && masked(fe[7], "smokingyes") &&
         sum(is.na(res[, -1])) == 30, "2h: the NA cells of res")
  expect(same_cells(res, as_user(d$res, m)), "2h: res's other cells differ from ancombc2()")
  nt <- m$tb$not_tested
  expect(identical(sort(paste(nt$taxon, nt$coefficient)), sort(paste(fe[c(5, 6, 6, 6, 7)], c("conditionC", "(Intercept)", "conditionB", "conditionC", "smokingyes")))) &&
         all(nt$reason == "not estimable from the taxon's non-zero samples (set to NA)"), "2h: not_tested rows")
  for (cmp in c("res_global", "res_pair", "res_dunn", "res_trend")) {
    mt <- m$tb[[cmp]]; num <- vapply(mt, function(z) is.numeric(z) || is.logical(z), logical(1))
    row_na <- function(t) all(is.na(unlist(mt[mt$taxon == t, num])))
    dt <- as_user(d[[cmp]], m)
    expect(row_na(fe[5]) && row_na(fe[6]) && !row_na(fe[7]) && sum(apply(is.na(mt[, num]), 1, all)) == 2 &&
           same_cells(mt[, intersect(names(mt), names(dt))], dt), paste("2h:", cmp, "rows"))
  }
  # res_trend: patterns_consistent from the taxon's own (unconstrained) estimates in res
  rt <- m$tb$res_trend; b <- res[match(rt$taxon, res$taxon), c("lfc_conditionB", "lfc_conditionC")]
  want <- vapply(seq_len(nrow(b)), function(i) {
    x <- unlist(b[i, ]); if (anyNA(x)) return("")
    y <- c(up = x[[1]] >= 0 && x[[2]] - x[[1]] >= 0, down = -x[[1]] >= 0 && x[[1]] - x[[2]] >= 0, peak_B = x[[1]] >= 0 && x[[1]] - x[[2]] >= 0)
    paste(names(y)[y], collapse = ", ")
  }, "")
  expect(identical(rt$patterns_consistent, want), "2h: res_trend patterns_consistent is not computed from res's estimates")
  # the trend matrices of increasing, decreasing and umbrella, for 3 and for 4 levels
  tc3 <- abc2m_trend_control(list(trend = TRUE, levels_used = c("A", "B", "C"), name = "t", trend_control = list(B = 100, contrasts = list(up = "increasing", down = "decreasing", peak = list(umbrella = "B")))), 3)
  tc4 <- abc2m_trend_control(list(trend = TRUE, levels_used = c("a", "b", "c", "d"), name = "t", trend_control = list(B = 100, contrasts = list(peak = list(umbrella = "c")))), 4)
  expect(identical(unname(tc3$contrast), list(matrix(c(1, -1, 0, 1), 2), matrix(c(-1, 1, 0, -1), 2), matrix(c(1, 1, 0, -1), 2))) && identical(unlist(unname(tc3$node)), c(2, 2, 1)) &&
         identical(tc4$contrast[[1]], matrix(c(1, -1, 0, 0, 1, 1, 0, 0, -1), 3)) && tc4$node[[1]] == 2, "2h: abc2m_trend_control's matrices and nodes")
  # sparse taxa and the trend test. ANCOM-BC2's trend test stops on a taxon without an estimate of one of the group's
  # coefficients. The module sets the taxon's row of res_trend to NA, lists the taxon in not_tested, and adjusts the q_val
  # of the other taxa without it. The last feature has reads in C only. The one before has reads in one sample of each
  # level, too few to tell the group from the covariates, so it also stops the test with struc_zero: true.
  # struc_zero: true leaves the last feature out of the tests (it has no reads in A and B) but not out of the bias
  # estimate, so the other taxa must get the same W, p and q in both runs. Two things keep the runs comparable: s0_perc is 0
  # (that quantile is taken over the taxa tested), and by_row() lets the test draw its null values row by row (it draws
  # one matrix for all taxa, column by column, so a taxon's draws would depend on the number of taxa).
  trend_ok <- function(m, no_test, method) {
    r <- m$tb$res_trend; k <- r$taxon %in% no_test; q <- stats::p.adjust(r$p_val[!k], method)
    sum(k) == length(no_test) && all(is.na(r[k, -1])) && !anyNA(r[!k, -1]) && isTRUE(all.equal(r$q_val[!k], q)) && identical(r$diff_abn[!k], r$q_val[!k] <= 0.05) &&
      (is.null(r$passed_ss) || identical(r$diff_robust_abn[!k], r$diff_abn[!k] & r$passed_ss[!k])) && all(no_test %in% m$tb$not_tested$taxon)
  }
  by_row <- function(expr) {
    im <- parent.env(asNamespace("ANCOMBC")); unlockBinding("rnorm", im)
    on.exit({ assign("rnorm", stats::rnorm, envir = im); lockBinding("rnorm", im) })
    assign("rnorm", function(n, ...) { z <- stats::rnorm(n, ...); if (n %% 2) z else as.vector(matrix(z, ncol = 2, byrow = TRUE)) }, envir = im)
    expr
  }
  cs <- cnt0; cs[fe[120], map$SampleID[map$condition != "C"]] <- 0; cs[fe[119], ] <- 0; cs[fe[119], c("S10", "S31", "S52")] <- 20
  cs <- cs[c(1:40, 101:120), ]          # 60 features, to be quick
  sp <- function(sz) sl(name = "sp", fix_formula = "age + smoking + condition", group = "condition", levels = c("A", "B", "C"), global = TRUE, trend = TRUE,
                        p_adj_method = "BH", prv_cut = 0, s0_perc = 0, struc_zero = sz, trend_control = list(B = 100, contrasts = vig))
  e <- err_of(by_row({ m1 <- run_mod(sp(FALSE), cs); m2 <- run_mod(sp(TRUE), cs) }))
  expect(e == "", paste("2h: trend with a taxon in one level only:", e))
  a <- m1$tb$res_trend; b <- m2$tb$res_trend; cl <- c("lfc_conditionB", "lfc_conditionC", "se_conditionB", "se_conditionC", "W", "p_val", "q_val", "diff_abn")
  expect(trend_ok(m1, fe[119:120], "BH") && trend_ok(m2, fe[119], "BH") && identical(b$taxon, a$taxon[-60]) && isTRUE(all.equal(a[-60, cl], b[, cl])) &&
         any(a$q_val != stats::p.adjust(replace(a$p_val, is.na(a$p_val), 1), "BH"), na.rm = TRUE) && any(a$diff_robust_abn, na.rm = TRUE) && !all(a$diff_robust_abn, na.rm = TRUE),
         "2h: trend, NA for the taxa without an estimate, and the others' q_val adjusted without them")
  expect(any(grepl("NOTE: res_trend: 2 taxa without an estimate of one of the group's coefficients are NA", abc2m_summary(m1$p, m1$s, m1$f, m1$tb), fixed = TRUE)) &&
         !any(grepl("without an estimate", abc2m_summary(m$p, m$s, m$f, m$tb), fixed = TRUE)), "2h: trend, the summary names the taxa without a test")
  # without rand_formula, a taxon in one level of the group only (here A, the reference): one row in not_tested with the
  # true reason, NA in every table, and no word about lme4 in the summary
  c1 <- cnt0[1:30, ]; c1[fe[3], map$SampleID[map$condition != "A"]] <- 0
  mo <- run_mod(sl(name = "one", fix_formula = "age + condition", group = "condition", levels = c("A", "B"), prv_cut = 0, pseudo_sens = FALSE), c1)
  nt <- mo$tb$not_tested; no <- grep("lme4|rand_formula on", abc2m_summary(mo$p, mo$s, mo$f, mo$tb), value = TRUE)
  expect(length(no) == 0 && identical(paste(nt$taxon, nt$coefficient, nt$reason), paste(fe[3], "all not estimable from the taxon's non-zero samples (set to NA)")) &&
         identical(mo$tb$res$taxon[apply(is.na(mo$tb$res[, -1]), 1, all)], fe[3]) && sum(is.na(mo$tb$res)) == ncol(mo$tb$res) - 1,
         paste("2h: a taxon in one level only, without rand_formula:", paste(c(no, nt$taxon, nt$coefficient, nt$reason), collapse = " | ")))
  # the null check refits with trend too: a feature with reads in one sample is in one level whatever the permutation
  body <- cbind(`#OTU ID` = fe, as.data.frame(cnt0, check.names = FALSE)); body[8, -1] <- 0; body[8, "S30"] <- 50
  onef <- file.path(tmp, "one_sample.tsv"); writeLines("# Constructed from biom file", onef)
  suppressWarnings(write.table(body, onef, sep = "\t", quote = FALSE, row.names = FALSE, append = TRUE))
  r <- run_script(c_script, c("--null", "-i", shQuote(onef), "-m", shQuote(mapf), "--taxonomy=", "--threads=1", paste0("--settings=", shQuote(settings(name = "one",
    fix_formula = "condition", group = "condition", trend = TRUE, prv_cut = 0, pseudo_sens = FALSE, null_permutations = 1, trend_control = list(B = 10, contrasts = list(up = "increasing"))))),
    paste0("--table=", shQuote(out("one", "null.tsv"))), paste0("--plot=", shQuote(out("one", "null.svg")))), ancombc_lib)
  expect(r$status == 0 && file.exists(out("one", "null.tsv")), failed("2h: the null check with trend and a taxon in one sample", r))
  # with lib_cut: a taxon whose only C reads (or only reads in the reference level A) are in a sample that lib_cut drops
  lc <- function(f, lev, keep_s) {
    c1 <- cnt0; ss <- map$SampleID[map$condition == lev]; c1[f, setdiff(ss, keep_s)] <- 0; c1[f, keep_s] <- max(c1[f, keep_s], 30)
    m1 <- run_mod(sl(name = "lc", fix_formula = "age + condition", group = "condition", lib_cut = unname(colSums(c1)[keep_s]) + 1, prv_cut = 0, pseudo_sens = FALSE), c1)
    structure(m1$tb$not_tested[m1$tb$not_tested$taxon == f, "coefficient"], summary = abc2m_summary(m1$p, m1$s, m1$f, m1$tb))
  }
  a <- lc(fe[40], "C", "S48"); b <- lc(fe[41], "A", "S14")
  expect(identical(as.vector(a), "conditionC") && identical(as.vector(b), c("(Intercept)", "conditionB", "conditionC")),
         "2h: the rank check must use the samples ancombc2() kept")
  expect(any(grepl("leaves out 2 sample(s) whose reads in the features that pass prv_cut are below it: S14, S48.", attr(a, "summary"), fixed = TRUE)),
         paste("2h: the summary names the samples lib_cut leaves out:", paste(grep("lib_cut", attr(a, "summary"), value = TRUE), collapse = " | ")))
  # with rand_formula: a feature in one sample per subject, which lme4 cannot fit: NA everywhere and in not_tested
  cu <- cnt0; cu[fe[50], ] <- 0; cu[fe[50], c(sprintf("S%02d", 1:7), sprintf("S%02d", 28:34), sprintf("S%02d", 55:60))] <- 50
  mu <- run_mod(sl(name = "mx", fix_formula = "condition", rand_formula = "(1 | subject_ID)", group = "condition", global = TRUE, prv_cut = 0, pseudo_sens = FALSE), cu)
  du <- direct_call(mu, prv_cut = 0, pseudo_sens = FALSE, global = TRUE)
  nt <- mu$tb$not_tested
  expect(all(is.na(unlist(mu$tb$res[mu$tb$res$taxon == fe[50], -1]))) && all(is.na(unlist(mu$tb$res_global[mu$tb$res_global$taxon == fe[50], -1]))) &&
         nrow(nt) == 1 && nt$taxon == fe[50] && startsWith(nt$reason, "lme4 cannot fit rand_formula on the taxon's non-zero samples (lme4: number of levels of each grouping factor must be < number of observations (problems: subject_ID))") &&
         same_cells(mu$tb$res, as_user(du$res, mu)) && du$res$p_g1_L2_[du$res$taxon == "F50"] == 1 &&
         any(grepl("NOTE: 1 taxon that lme4 cannot fit with rand_formula on its non-zero samples is NA in every table", abc2m_summary(mu$p, mu$s, mu$f, mu$tb), fixed = TRUE)),
         "2h: a taxon lme4 cannot fit")
  # the same taxon next to two that lme4 can set up but not fit (as many samples as coefficients that they can estimate; the
  # second has no reads in C, so its conditionC could not be estimated anyway). ANCOM-BC2 gives all three p = 1. They are NA
  # in every table, with and without the trend test, and have one row each in not_tested; the other taxa keep the package's
  # numbers. 30 features, to be quick
  st30 <- function(...) sl(name = "sr", rand_formula = "(1 | subject_ID)", group = "condition", prv_cut = 0, pseudo_sens = FALSE, ...)
  rows_na <- function(d) { num <- vapply(d, function(z) is.numeric(z) || is.logical(z), NA); d$taxon[apply(is.na(d[, num, drop = FALSE]), 1, all)] }
  cu[fe[51:52], ] <- 0; cu[fe[51], c("S10", "S30", "S50", "S04")] <- 20; cu[fe[52], c("S10", "S30", "S04")] <- 20
  for (tr in c(TRUE, FALSE)) {
    e <- err_of(mu <- run_mod(st30(fix_formula = "smoking + condition", global = TRUE, pairwise = TRUE, dunnet = TRUE, trend = tr,
                                   trend_control = if (tr) list(B = 100, contrasts = vig) else defaults$trend_control), cu[31:60, ]))
    expect(e == "", paste("2h: taxa lme4 cannot fit, trend", tr, ":", e))
    raw <- as_user(mu$f$fit$res, mu); no <- raw$taxon %in% fe[50:52]; nt <- mu$tb$not_tested
    tabs <- intersect(names(mu$tb), c("res", "res_global", "res_pair", "res_dunn", "res_trend"))
    expect(all(is.na(raw$lfc_conditionB[no])) && all(raw$p_conditionB[no] == 1) && length(tabs) == 4 + tr &&
           all(vapply(tabs, function(t) identical(sort(rows_na(mu$tb[[t]])), fe[50:52]), NA)) && same_cells(mu$tb$res, raw),
           paste("2h: taxa lme4 cannot fit, NA in every table, trend", tr, ":", paste(tabs, vapply(tabs, function(t) paste(rows_na(mu$tb[[t]]), collapse = "+"), ""), collapse = ", ")))
    expect(identical(sort(paste(nt$taxon, nt$coefficient)), paste(fe[50:52], "all")) && startsWith(nt$reason[nt$taxon == fe[50]], "lme4 cannot fit rand_formula") &&
           all(nt$reason[nt$taxon %in% fe[51:52]] == "ANCOM-BC2 has no estimate for the taxon (set to NA)"),
           paste("2h: taxa lme4 cannot fit, one row each in not_tested, trend", tr, ":", paste(nt$taxon, nt$coefficient, nt$reason, collapse = "; ")))
    expect(any(grepl("NOTE: 3 taxa that lme4 cannot fit with rand_formula on their non-zero samples are NA in every table", abc2m_summary(mu$p, mu$s, mu$f, mu$tb), fixed = TRUE)),
           "2h: taxa lme4 cannot fit, the summary names them")
    if (tr) expect(trend_ok(mu, fe[50:52], "holm"), "2h: taxa lme4 cannot fit, the trend test's q_val")
  }
  # a taxon with reads only in samples that lib_cut leaves out: no sample at all is left for its lme4 fit. With
  # struc_zero: true it is a structural zero (no reads in B), but it is still in the table that the bias is estimated from,
  # so its order there is looked up with lme4 too
  cl <- cnt0[31:60, ]; few <- c("S03", "S14", "S48"); cl[, few] <- 1; cl[fe[41], ] <- 0; cl[fe[41], few] <- 1
  for (sz in c(FALSE, TRUE)) {
    e <- err_of(ml <- run_mod(st30(fix_formula = "condition", lib_cut = 100, struc_zero = sz, global = TRUE), cl))
    expect(e == "", paste("2h: rand_formula with a taxon only in samples below lib_cut, struc_zero", sz, ":", e))
    nt <- ml$tb$not_tested; nt <- nt[nt$taxon == fe[41], ]; r <- ml$tb$res
    expect(nrow(nt) == 1 && nt$coefficient == "all" && startsWith(nt$reason, if (sz) "structural zero: (condition = B)" else "lme4 cannot fit rand_formula on the taxon's non-zero samples (lme4: 0 (non-NA) cases)") &&
           nrow(r) == 30 - sz && all(is.na(r[r$taxon == fe[41], -1])) && !anyNA(r[r$taxon != fe[41], -1]),
           paste("2h: rand_formula with a taxon only in samples below lib_cut, struc_zero", sz, ": the tables:", paste(nt$reason, collapse = "; ")))
  }
  # with rand_formula: lmer leaves out a column that a taxon's non-zero samples cannot estimate, and ANCOMBC 2.16.0 places
  # the degrees of freedom of each taxon's fit by position (ancombc_bias_correct.R, line 553); abc2_dof_by_name() places
  # them by name. Only the coefficients that cannot be estimated are NA; the others keep their numbers, with their own
  # degrees of freedom: those of lmerTest fits of the taxa's bias-corrected values, written here and read by name. The
  # 20th feature's non-zero samples have smokingyes equal to batchrun2 (batch between smoking and the group), the 10th
  # has no reads in C, the 11th none in B, the 12th none in the smokers, the 15th none in the non-smokers (so neither its
  # intercept nor smokingyes can be estimated).
  cr <- cnt0
  cr[fe[20], map$SampleID[(map$smoking %in% "yes" & map$batch != "run2") | (map$smoking %in% "no" & map$batch != "run1")]] <- 0
  cr[fe[10], map$SampleID[map$condition == "C"]] <- 0
  cr[fe[11], map$SampleID[map$condition == "B"]] <- 0
  cr[fe[12], map$SampleID[map$smoking %in% "yes"]] <- 0
  cr[fe[15], map$SampleID[map$smoking %in% "no"]] <- 0
  sr <- sl(name = "rk", fix_formula = "smoking + age + batch + condition", rand_formula = "(1 | subject_ID)", group = "condition", levels = c("A", "B", "C"),
           global = TRUE, pairwise = TRUE, trend = TRUE, pseudo_sens = FALSE, trend_control = list(B = 100, contrasts = list(up = "increasing")))
  used <- new.env()        # the degrees of freedom of res's p, as ANCOM-BC2's pairwise test receives them
  invisible(suppressMessages(trace(".ancombc_pair", where = asNamespace("ANCOMBC"), print = FALSE, tracer = substitute(assign("dof", dof, envir = E), list(E = used)))))
  mr <- run_mod(sr, cr)
  invisible(suppressMessages(untrace(".ancombc_pair", where = asNamespace("ANCOMBC"))))
  dr3 <- direct_call(mr, prv_cut = 0.1, pseudo_sens = FALSE, global = TRUE, pairwise = TRUE, trend = TRUE, trend_control = mr$f$trend[c("contrast", "node", "B")])
  coefs_r <- c("(Intercept)", "smokingyes", "age", "batchrun2", "conditionB", "conditionC")
  bc <- mr$f$fit$bias_correct_log_table; mt <- mr$p$meta[colnames(bc), , drop = FALSE]
  X <- stats::model.matrix(stats::as.formula(paste("~", mr$p$fix)), mt)
  lose <- rownames(bc)[vapply(rownames(bc), function(t) qr(X[!is.na(unlist(bc[t, ])), , drop = FALSE])$rank < ncol(X), NA)]
  user <- abc2m_lookup(lose, mr$p$names_map)
  df_name <- t(vapply(lose, function(t) {
    o <- suppressMessages(lmerTest::lmer(stats::as.formula(paste("y_crt ~", mr$p$fix, "+", mr$p$rand)), data = data.frame(y_crt = unlist(bc[t, ]), mt)))
    unname(summary(o)$coefficients[, "df"][colnames(X)])
  }, numeric(ncol(X))))
  df_name[is.na(df_name)] <- 999           # a column lmer leaves out: the package's own placeholder (its lfc and W are 0)
  expect(identical(sort(user), sort(fe[c(10, 11, 12, 15, 20)])) && sum(df_name == 999) == 5 && mr$f$dof_runs == 1 &&
         isTRUE(all.equal(unname(used$dof[lose, ]), unname(df_name))), "2h: rand_formula, ANCOM-BC2 gets lmer's degrees of freedom by name")
  res <- mr$tb$res; du <- as_user(dr3$res, mr)
  na_set <- function(t) coefs_r[vapply(coefs_r, function(cf) all(is.na(unlist(res[res$taxon == t, paste0(c("lfc_", "se_", "W_", "p_", "q_", "diff_"), cf)]))), NA)]
  nt <- mr$tb$not_tested
  expect(identical(na_set(fe[20]), c("smokingyes", "batchrun2")) && identical(na_set(fe[10]), "conditionC") && identical(na_set(fe[11]), "conditionB") &&
         identical(na_set(fe[12]), "smokingyes") && identical(na_set(fe[15]), c("(Intercept)", "smokingyes")) && sum(is.na(res[, -1])) == 7 * 6 &&
         nrow(nt) == 7 && all(nt$reason == "not estimable from the taxon's non-zero samples (set to NA)"),
         paste("2h: rand_formula, NA only where a coefficient cannot be estimated:", paste(nt$taxon, nt$coefficient, collapse = "; ")))
  M <- function(d, pre) as.matrix(d[match(res$taxon, d$taxon), paste0(pre, coefs_r)])
  W <- M(du, "W_"); po <- M(du, "p_"); i5 <- match(user, res$taxon)
  po[i5, ] <- 2 * stats::pt(abs(W[i5, ]), df_name, lower.tail = FALSE)     # the other taxa's degrees of freedom are the same either way
  k <- !is.na(M(res, "p_"))
  expect(isTRUE(all.equal(M(res, "p_")[k], po[k])) && isTRUE(all.equal(M(res, "q_")[k], apply(po, 2, stats::p.adjust, method = "holm")[k])) &&
         isTRUE(all.equal(M(res, "W_")[k], W[k])) && isTRUE(all.equal(M(res, "lfc_")[k], M(du, "lfc_")[k])) && isTRUE(all.equal(M(res, "se_")[k], M(du, "se_")[k])) &&
         !isTRUE(all.equal(po[i5, ], M(du, "p_")[i5, ])), "2h: rand_formula, p and q from each coefficient's own degrees of freedom")
  # res_global (the likelihood-ratio test) and res_trend use no degrees of freedom: they are the package's, NA only for
  # the taxa whose group coefficients cannot be estimated; res_pair's p uses res's degrees of freedom (the third
  # comparison gets the first's, as in ANCOMBC 2.16.0), screened with the likelihood-ratio test's BH
  for (cmp in c("res_global", "res_trend")) {
    mt2 <- mr$tb[[cmp]]; dt <- as_user(dr3[[cmp]], mr)
    expect(identical(sort(rows_na(mt2)), sort(fe[10:11])) && same_cells(mt2[, intersect(names(mt2), names(dt))], dt), paste("2h: rand_formula,", cmp))
  }
  rp <- mr$tb$res_pair; dp <- as_user(dr3$res_pair, mr); pc <- c("conditionB", "conditionC", "conditionC_conditionB")
  scr <- stats::p.adjust(dr3$res_global$p_val, method = "BH") <= 0.05; scr[is.na(scr)] <- FALSE
  scr <- scr[match(res$taxon, as_user(dr3$res_global, mr)$taxon)]
  Wp <- as.matrix(dp[match(res$taxon, dp$taxon), paste0("W_", pc)]); pp <- as.matrix(dp[match(res$taxon, dp$taxon), paste0("p_", pc)])
  dfg <- used$dof[match(res$taxon, abc2m_lookup(rownames(used$dof), mr$p$names_map)), c("g1_L2_", "g1_L3_", "g1_L2_")]
  for (i in i5) { x <- 2 * stats::pt(abs(Wp[i, ]), dfg[i, ], lower.tail = FALSE) * scr[i]; x[x == 0 | is.na(x)] <- 1; pp[i, ] <- x }
  qp <- t(apply(pp, 1, function(x) stats::p.adjust(x, method = "holm", n = length(x) * nrow(pp) / sum(scr))))
  mp <- function(pre) as.matrix(rp[match(res$taxon, rp$taxon), paste0(pre, pc)]); kp <- !is.na(mp("p_"))
  expect(identical(sort(rows_na(rp)), sort(fe[10:11])) && isTRUE(all.equal(mp("p_")[kp], pp[kp])) && isTRUE(all.equal(mp("q_")[kp], qp[kp])),
         "2h: rand_formula, res_pair")
  # s0_perc reaches ancombc2()
  m5 <- run_mod(sl(name = "s0", fix_formula = "condition", group = "condition", s0_perc = 0.5, pseudo_sens = FALSE))
  expect(isTRUE(all.equal(m5$tb$res$W_conditionB, as_user(direct_call(m5, prv_cut = 0.1, pseudo_sens = FALSE, s0_perc = 0.5)$res, m5)$W_conditionB)) &&
         !isTRUE(all.equal(m5$tb$res$W_conditionB, as_user(direct_call(m5, prv_cut = 0.1, pseudo_sens = FALSE)$res, m5)$W_conditionB)), "2h: s0_perc")

  # 2i. the upper-tail pairwise test and the upper-tail sensitivity analysis (fixed effects). The pairwise recomputation
  # with the package's own screen gives back the package's res_pair; passed_ss_upper is the agreement of q_val_upper over
  # the main fit and fits at pseudo 0.1, 0.5 and 1 (conservative TRUE), and the package's rule with ss_tab (FALSE).
  su <- sl(name = "u", fix_formula = "age + smoking + condition", group = "condition", global = TRUE, pairwise = TRUE)
  mu <- run_mod(su)
  fit <- mu$f$fit
  mmx <- stats::model.matrix(stats::as.formula(paste("~", mu$p$fix)), mu$p$meta[colnames(fit$bias_correct_log_table), ])
  u <- abc2m_upper_run(fit, mmx, 2, su, screen_p = fit$res_global$p_val)
  rpk <- fit$res_pair[match(u$taxon, fit$res_pair$taxon), ]
  expect(isTRUE(all.equal(unname(u$pair_p), unname(as.matrix(rpk[, grep("^p_", names(rpk))])))) && isTRUE(all.equal(unname(u$pair_q), unname(as.matrix(rpk[, grep("^q_", names(rpk))])))),
         "2i: the pairwise recomputation with ANCOM-BC2's screen does not give back its res_pair")
  gq <- mu$tb$res_global
  refits <- lapply(c(0.1, 0.5, 1), function(ps) { s1 <- su; s1$pseudo <- ps; s1$pseudo_sens <- FALSE; run_mod(s1)$tb })     # explicit fits
  refit_q <- sapply(refits, function(tb) tb$res_global$q_val_upper[match(gq$taxon, tb$res_global$taxon)])
  agree_at <- function(m, al) { a <- rowMeans(m > al); a == 0 | a == 1 }
  agree <- agree_at(cbind(gq$q_val_upper, refit_q), 0.05)
  expect(identical(gq$passed_ss_upper, agree) && identical(gq$diff_robust_upper, gq$diff_abn_upper & agree) && any(gq$passed_ss_upper != gq$passed_ss),
         "2i: passed_ss_upper (conservative TRUE)")
  # the runs trace() captured: the main fit and 3 refits, each refit's upper-tail q that of the explicit fit at its pseudo-count
  rq <- sapply(mu$f$runs[-1], function(r) { u <- abc2m_upper_run(r, mmx, 2, su); u$q[match(gq$taxon, abc2m_lookup(u$taxon, mu$p$names_map))] })
  expect(length(mu$f$runs) == 4 && identical(unname(rq), unname(refit_q)), paste("2i: the captured runs:", length(mu$f$runs)))
  # res_pair's passed_ss_upper_<comparison>: the agreement of q_upper_<comparison> over the main fit and the explicit refits
  rpu <- mu$tb$res_pair
  ok <- vapply(pc, function(j) {
    a <- agree_at(cbind(rpu[[paste0("q_upper_", j)]], sapply(refits, function(tb) tb$res_pair[[paste0("q_upper_", j)]][match(rpu$taxon, tb$res_pair$taxon)])), 0.05)
    identical(rpu[[paste0("passed_ss_upper_", j)]], a) && identical(rpu[[paste0("diff_robust_upper_", j)]], rpu[[paste0("diff_upper_", j)]] & a)
  }, NA)
  expect(all(ok) && any(rpu$passed_ss_upper_conditionB != rpu$passed_ss_conditionB), paste("2i: res_pair passed_ss_upper_ (conservative TRUE):", paste(pc, ok, collapse = ", ")))
  # at alpha 0.2 the refit at pseudo 1 decides a flag; the runs in another order give the same flags (the main fit is the
  # run whose q_val are the fit's); a missing or an extra run, or 4 runs whose q do not give back ANCOM-BC2's own
  # passed_ss (the refit at pseudo 1 with every q_val set to 1, or with every pairwise q set to 1), leave the flags NA,
  # with a NOTE
  sa <- su; sa$alpha <- 0.2
  ma <- run_mod(sa); ga <- ma$tb$res_global
  expect(identical(ga$passed_ss_upper, agree_at(cbind(ga$q_val_upper, refit_q[match(ga$taxon, gq$taxon), ]), 0.2)) &&
         !identical(ga$passed_ss_upper, agree_at(cbind(ga$q_val_upper, refit_q[match(ga$taxon, gq$taxon), 1:2]), 0.2)), "2i: passed_ss_upper at alpha 0.2")
  fr <- ma$f; fr$runs <- fr$runs[c(2, 3, 4, 1)]
  expect(identical(abc2m_tables(ma$p, sa, fr)$res_global$passed_ss_upper, ga$passed_ss_upper), "2i: the runs in another order")
  rb <- ma$f$runs; rb[[4]]$res_global$q_val <- rep(1, length(rb[[4]]$res_global$q_val))
  rq <- ma$f$runs; qc <- grep("^q_", names(rq[[4]]$res_pair), value = TRUE); rq[[4]]$res_pair[qc] <- lapply(qc, function(z) rep(1, nrow(rq[[4]]$res_pair)))
  for (rr in list(ma$f$runs[1:3], ma$f$runs[c(1, 2, 3, 4, 2)], rb, rq)) {
    f3 <- ma$f; f3$runs <- rr
    t3 <- abc2m_tables(ma$p, sa, f3); s3 <- abc2m_summary(ma$p, sa, f3, t3)
    na_all <- function(d, cl) all(is.na(unlist(d[grep(cl, names(d))])))
    expect(na_all(t3$res_global, "^(passed_ss_upper|diff_robust_upper)$") && na_all(t3$res_pair, "^(passed_ss_upper_|diff_robust_upper_)") &&
           sprintf("NOTE: the refits of the sensitivity analysis could not be matched to ANCOM-BC2's own passed_ss (%d runs recorded), so passed_ss_upper and diff_robust_upper are NA.", length(rr)) %in% s3,
           paste("2i:", length(rr), "runs recorded"))
  }
  # the recomputation's edge rows: a W that is NA counts as p = 1 in the screen's BH; a p_val that no dof reproduces (to a
  # relative 1e-6, also below 1e-8) leaves the row NA, in res_pair too
  fx <- fit; u0 <- abc2m_upper_run(fit, mmx, 2, su); ix <- which.min(u0$p); inas <- order(-u0$p)[1:40]
  fx$res_global$W[inas] <- NA; fx$res_global$p_val[ix] <- fx$res_global$p_val[ix] * (1 + 1e-4)
  ux <- abc2m_upper_run(fx, mmx, 2, su)
  bh <- function(p) sum(stats::p.adjust(p, method = "BH") <= 0.05)
  expect(fit$res_global$p_val[ix] < 1e-5 && identical(ux$unmatched, fit$res_global$taxon[ix]) && sum(is.na(ux$p)) == 41 && all(is.na(ux$pair_p[ix, ])) &&
         sum(apply(is.na(ux$pair_p), 1, all)) == 1 && ux$screened == bh(ifelse(is.na(ux$p), 1, ux$p)) && ux$screened != bh(ux$p[!is.na(ux$p)]),
         paste("2i: the recomputation's NA and unmatched rows:", ux$screened, "screened;", length(ux$unmatched), "unmatched"))
  su$conservative <- FALSE
  mf <- run_mod(su)
  gf <- mf$tb$res_global; ssg <- mf$tb$ss_tab$ss_global[match(gf$taxon, mf$tb$ss_tab$taxon)]
  expect(identical(gf$passed_ss_upper, (ssg == 0 & gf$p_val_upper <= 0.05) | (ssg == 1 & gf$p_val_upper > 0.05)), "2i: passed_ss_upper (conservative FALSE)")
  # res_pair (conservative FALSE): ANCOM-BC2's rule with that comparison's ss_pair column (not ss_global)
  gp <- mf$tb$res_pair; st <- mf$tb$ss_tab
  ok <- vapply(pc, function(j) {
    sv <- st[[paste0("ss_tab_pair.ss_pair_", j)]][match(gp$taxon, st$taxon)]; pm <- gp[[paste0("p_upper_", j)]]
    sg <- st$ss_global[match(gp$taxon, st$taxon)]
    identical(gp[[paste0("passed_ss_upper_", j)]], (sv == 0 & pm <= 0.05) | (sv == 1 & pm > 0.05)) && !identical(sv, sg)
  }, NA)
  expect(all(ok), paste("2i: res_pair passed_ss_upper_ (conservative FALSE):", paste(pc, ok, collapse = ", ")))
  # the summary's NOTEs with conservative: false: the group term passed last, and res_trend's passed_ss
  tbf <- mf$tb; tbf$res_trend <- data.frame(taxon = character()); smf <- abc2m_summary(mf$p, mf$s, mf$f, tbf)
  tbu <- mu$tb; tbu$res_trend <- data.frame(taxon = character()); smu <- abc2m_summary(mu$p, mu$s, mu$f, tbu)
  expect(any(startsWith(smf, "NOTE: the group's term is passed to ancombc2() last; with conservative: false the refits' global test")) &&
         any(grepl("with conservative: false it is ANCOM-BC2's ss_tab rule applied to ss_global and the trend test's own p_val.", smf, fixed = TRUE)) &&
         any(grepl("with conservative: true it is the global test's flag.", smu, fixed = TRUE)) && !any(grepl("group's term is passed", smu, fixed = TRUE)),
         "2i: the summary's NOTEs on the group term and on res_trend's passed_ss")
  sm2 <- abc2m_summary(mu$p, mu$s, mu$f, mu$tb)
  expect(any(grepl("NOTE: res_pair: with fixed effects ANCOM-BC2 screens with its two-sided global p (see res_global): 10 taxa pass.", sm2, fixed = TRUE)) &&
         any(grepl("screen with the upper-tail p instead: 2 taxa pass.", sm2, fixed = TRUE)) &&
         any(grepl("at n = comparisons x taxa / R, where R is the number of taxa that pass the screen.", sm2, fixed = TRUE)), paste("2i: summary:", paste(grep("res_pair", sm2, value = TRUE), collapse = " | ")))
}

# ---- 3. The rules ----
smk <- find_program("FALAPHYL_SNAKEMAKE", "snakemake")
if (!nzchar(smk)) {
  skip("test_ancombc2.R part 3 (the rules)", "snakemake", "FALAPHYL_SNAKEMAKE")
} else {
  wd <- file.path(tmp, "rules"); dir.create(file.path(wd, "data"), recursive = TRUE)
  invisible(file.symlink(file.path(root, "workflow"), file.path(wd, "workflow")))
  invisible(file.copy(file.path(root, "data", "falaphyl.yaml"), file.path(wd, "data")))
  invisible(file.copy(mapf, file.path(wd, "data", "test.txt")))
  invisible(file.create(file.path(wd, "data", "test.biom")))   # a dry run needs the inputs only to exist
  dry <- function(targets, overlay = character(), base = file.path(root, "tests", "falaphyl_test.yaml")) {
    cfg <- shQuote(base)
    if (length(overlay)) { f <- tempfile("overlay", wd, ".yaml"); writeLines(overlay, f); cfg <- paste(cfg, shQuote(f)) }
    if (nzchar(utf8_locale)) {          # the targets have en dashes (helpers.R, run_script)
      old <- Sys.getlocale("LC_CTYPE"); on.exit(Sys.setlocale("LC_CTYPE", old), add = TRUE); Sys.setlocale("LC_CTYPE", utf8_locale)
    }
    out <- suppressWarnings(system(sprintf("cd %s && %s -s workflow/snakefile -n -p --cores 1 %s --configfile %s 2>&1",
                                           shQuote(wd), shQuote(smk), targets, cfg), intern = TRUE))
    list(status = if (is.null(attr(out, "status"))) 0 else attr(out, "status"), out = out)
  }
  count <- function(r, rule) { l <- grep(paste0("^", rule, "\\s+[0-9]+$"), r$out, value = TRUE); if (length(l)) as.integer(sub(".*\\s", "", l[1])) else 0L }
  # 3a. the test config's two analyses
  r <- dry("ancombc2")
  expect(r$status == 0 && count(r, "ancombc2_fit") == 2 && count(r, "ancombc2_test") == 5 && count(r, "ancombc2_table") == 3 &&
         count(r, "ancombc2_taxonomy") == 1 && count(r, "ancombc2_null") == 1 && count(r, "ancombc2_conservative") == 1,
         paste("3a: ancombc2 dry run:", paste(tail(r$out, 25), collapse = " | ")))
  # the fit (and so its tables and plots) does not get the checks' settings, so changing them reruns only the checks
  fit_cmd <- grep("ancombc2_fit.R", r$out, value = TRUE, fixed = TRUE); chk_cmd <- grep("ancombc2_check.R", r$out, value = TRUE, fixed = TRUE)
  null_cmd <- grep("--null", chk_cmd, value = TRUE, fixed = TRUE); cons_cmd <- grep("--conservative", chk_cmd, value = TRUE, fixed = TRUE)
  expect(length(fit_cmd) == 2 && length(null_cmd) == 1 && length(cons_cmd) == 1 && !any(grepl("null_permutations|null_variable|compare_conservative", c(fit_cmd, cons_cmd))) &&
         grepl("\"null_permutations\": 2", null_cmd, fixed = TRUE) && !grepl("compare_conservative", null_cmd, fixed = TRUE) && any(grepl("\"name\": \"full\"", fit_cmd, fixed = TRUE)),
         paste("3a: the settings of the fit and of the checks:", paste(c(fit_cmd, chk_cmd), collapse = " | ")))
  # 3b. off by default: the shipped config's empty list schedules no fit
  r <- dry("ancombc2", base = file.path(wd, "data", "falaphyl.yaml"))
  expect(r$status == 0 && count(r, "ancombc2_fit") == 0, paste("3b: shipped config:", paste(tail(r$out, 8), collapse = " | ")))
  # 3c. refusals at parse time
  gr <- rawToChar(as.raw(c(0x67, 0x72, 0xc3, 0xb6, 0xc3, 0x9f, 0x65)))       # a name with letters beyond a-z
  for (case in list(
      list("ancombc2: [{name: x, fix_formula: \"y ~ condition\"}]", "Config key ancombc2 (analysis 'x'): fix_formula: give only the right-hand side of the formula, without '~' or a response"),
      list("ancombc2: [{name: x, fix_formula: condition, rank: genus}]", "Config key ancombc2 (analysis 'x'): unknown setting 'rank' (use tax_level)."),
      list("ancombc2: [{name: x, fix_formula: condition, em_control: {tolerance: 0.1}}]", "Config key ancombc2 (analysis 'x'): em_control: unknown setting 'tolerance'. Its settings are: tol, max_iter."),
      list("abc2: {covariate: age}", "Config key abc2: unknown setting 'covariate'. The settings are: covariates, p_adj_method, alpha, "),
      list("ancombc2: [{name: x, fix_formula: condition, group: condition, reference: B}]",
           "Config key ancombc2 (analysis 'x'): unknown setting 'reference' (list the group's levels under levels, reference first, or set reference_levels: {<group>: <value>})."),
      list("ancombc2: [{name: x, fix_formula: condition, global: true}]", "Config key ancombc2 (analysis 'x'): global needs group"),
      list("ancombc2: [{name: x, fix_formula: condition, em_control: {tol: 1e-5}}]", "em_control: tol must be a number above 0, not \"1e-5\" (YAML reads a number such as 1e-5 as text: write 0.00001 or 1.0e-5)."),
      list("abc2: {fix_formula: \"age + condition\"}", "Config key abc2: fix_formula is not available in DAtest (abc2 always tests the column DAtest compares (config key group); adjust for other columns with covariates)."),
      list(c("abc2: {pseudo_sens: false}", "DA_tests: [abc2r]", "paired_DA_tests: [wil]"), "Config key abc2: DA_tests lists abc2r, which is abc2 with p set to 1 for taxa that fail the sensitivity analysis, so it needs pseudo_sens: true."),
      list("abc2: {pseudo_sens: false}", "Config key abc2: DA_tests and paired_DA_tests list abc2r, which is abc2"),   # the test config's lists
      list("ancombc2: [{name: x, fix_formula: smoking, group: smoking, levels: [no, yes]}]", "Config key ancombc2 (analysis 'x'): levels [false, true]: YAML reads yes, no, true, false, on and off without quotes as true or false; quote the values, e.g. levels: [\"no\", \"yes\"]."),
      list("ancombc2: [{name: x, fix_formula: condition, group: condition, levels: [A, B, C], trend: true, trend_control: {contrasts: {p: {umbrella: yes}}}}]",
           "Config key ancombc2 (analysis 'x'): trend_control: contrast 'p' peaks at true: YAML reads yes, no, true, false, on and off without quotes as true or false; quote the level, e.g. {umbrella: \"yes\"}."),
      list("ancombc2: [{name: x, fix_formula: condition, s0_perc: 2}]", "Config key ancombc2 (analysis 'x'): s0_perc must be a number of at least 0 and at most 1, not 2."),
      list("ancombc2: [{name: x, fix_formula: condition, pseudo: -1}]", "Config key ancombc2 (analysis 'x'): pseudo must be a number of at least 0, not -1."),
      list("abc2: {s0_perc: 1.5}", "Config key abc2: s0_perc must be a number of at least 0 and at most 1, not 1.5."),
      list("ancombc2: [{name: x, fix_formula: condition, lib_cut: .inf}]", "Config key ancombc2 (analysis 'x'): lib_cut must be a number of at least 0, not Infinity."),
      list("abc2: {em_control: {tol: .inf}}", "Config key abc2: em_control: tol must be a number above 0, not Infinity."),
      list("abc2: {lme_control: {boundary.tol: .nan}}",
           "Config key abc2: lme_control must be a block of lme4::lmerControl() arguments with single values, e.g. lme_control: {optimizer: Nelder_Mead}, not {\"boundary.tol\": NaN}."),
      list("ancombc2: [{name: x, fix_formula: condition, group: condition, levels: [A, B, C], trend: true, trend_control: {contrasts: {p: {rows: [[1, 0], [-1, .inf]], node: 1}}}}]",
           "and node between 1 and the number of rows; it is {\"rows\": [[1, 0], [-1, Infinity]], \"node\": 1}."),
      list(paste0("ancombc2: [{name: ", gr, ", fix_formula: condition}]"),
           paste0("Config key ancombc2: analysis name \"", gr, "\" may only contain the letters A-Z and a-z, digits, '_', '.' and '-', and must start with a letter, a digit or '_' (it becomes part of file names).")),
      list("ancombc2: [{name: 2024, fix_formula: condition}]", "Config key ancombc2: YAML read an analysis name as the number 2024 (it reads 12:30 as 750 and 010 as 8, for example); write the name in double quotes, e.g. name: \"run1\"."),
      list("ancombc2: [{name: 12:30, fix_formula: condition}]", "Config key ancombc2: YAML read an analysis name as the number 750 (it reads 12:30 as 750 and 010 as 8, for example); write the name in double quotes, e.g. name: \"run1\"."),
      list("ancombc2: [{name: yes, fix_formula: condition}]", "Config key ancombc2: YAML read an analysis name as true (it reads yes, no, on, off, true and false without quotes as true or false); write the name in double quotes, e.g. name: \"yes\"."),
      list("ancombc2: [{fix_formula: condition}]", "Config key ancombc2: each analysis needs a name, e.g. name: main."),
      list("ancombc2: [{name: \"\", fix_formula: condition}]", "Config key ancombc2: each analysis needs a name, e.g. name: main."),
      list("ancombc2: [{name: 2024-12-15, fix_formula: condition}]", "Config key ancombc2: YAML read an analysis name as the date 2024-12-15; write it in double quotes, e.g. name: \"2024-12-15\"."),
      list("ancombc2: [{name: x, fix_formula: 2024-12-15}]", "Config key ancombc2 (analysis 'x'): fix_formula \"2024-12-15\" was read by YAML as a date; write the formula in double quotes, e.g. fix_formula: \"age + smoking + condition\"."),
      list("ancombc2: [{name: x, fix_formula: condition, group: 2024-12-15}]", "Config key ancombc2 (analysis 'x'): group must be one mapping-file column name (or \"\"), not \"2024-12-15\"."),
      list("ancombc2: [{name: x, fix_formula: condition, em_control: 5}]", "Config key ancombc2 (analysis 'x'): em_control must be a block such as em_control: {tol: 0.00001, max_iter: 100}, not 5."),
      list("abc2: {iter_control: 5}", "Config key abc2: iter_control must be a block such as iter_control: {tol: 0.01, max_iter: 20, verbose: false}, not 5."),
      list("ancombc2: [{name: x, fix_formula: condition, lme_control: {2024-12-15: 1}}]",
           "Config key ancombc2 (analysis 'x'): lme_control must be a block of lme4::lmerControl() arguments with single values, e.g. lme_control: {optimizer: Nelder_Mead}, not {\"2024-12-15\": 1}."),
      list("ancombc2: [{name: x, fix_formula: condition, group: condition, levels: [A, B, C], trend: true, trend_control: {contrasts: {2024-12-15: increasing}}}]",
           "Config key ancombc2 (analysis 'x'): trend_control: YAML read the contrast name \"2024-12-15\" as a date; write it in double quotes, e.g. \"up\": increasing."),
      list("ancombc2: [{name: x, fix_formula: condition, group: condition, levels: [A, B, C], trend: true, trend_control: {contrasts: {1: increasing}}}]",
           "Config key ancombc2 (analysis 'x'): trend_control: YAML read the contrast name 1 as a number; write it in double quotes, e.g. \"up\": increasing."),
      list("ancombc2: [{name: x, fix_formula: visit, group: visit, levels: [2024-12-01, 2024-12-15, 2024-12-31], trend: true, trend_control: {contrasts: {p: {umbrella: 2024-12-20}}}}]",
           "Config key ancombc2 (analysis 'x'): trend_control: contrast 'p' peaks at '2024-12-20', which is not in levels (2024-12-01, 2024-12-15, 2024-12-31)."))) {
    r <- dry("ancombc2", case[[1]])
    expect(r$status != 0 && any(grepl(case[[2]], r$out, fixed = TRUE)), paste("3c: should stop with", case[[2]], ":", paste(tail(r$out, 4), collapse = " | ")))
  }
  # numbers in levels as YAML gives them (1.0 stays 1.0, which the fit then checks against the group's values: 2d)
  r <- dry("ancombc2", "ancombc2: [{name: x, fix_formula: visit, group: visit, levels: [2, 1.0]}]")
  fit_cmd <- grep("ancombc2_fit.R", r$out, value = TRUE, fixed = TRUE)
  expect(r$status == 0 && length(fit_cmd) == 1 && grepl("\"levels\": [\"2\", \"1.0\"]", fit_cmd, fixed = TRUE),
         paste("3c: numeric levels reach the fit as YAML gives them:", paste(c(fit_cmd, tail(r$out, 3)), collapse = " | ")))
  # several spaces and line ends in a formula become one space, but the name of a column stays as it is: Word puts a no-break space before a question mark in French
  nb <- rawToChar(as.raw(c(0xc2, 0xa0)))
  r <- dry("ancombc2", paste0("ancombc2: [{name: x, fix_formula: \"condition  +\\n `Tabac", nb, "?` + `two  spaces`\"}]"))
  fit_cmd <- grep("ancombc2_fit.R", r$out, value = TRUE, fixed = TRUE)
  expect(r$status == 0 && length(fit_cmd) == 1 && grepl("\"fix_formula\": \"condition + `Tabac\\u00a0?` + `two  spaces`\"", fit_cmd, fixed = TRUE),
         paste("3c: spaces in the names of a formula:", paste(c(fit_cmd, tail(r$out, 3)), collapse = " | ")))
  # a level that YAML reads as a date is the mapping file's text, in levels and in umbrella alike
  r <- dry("ancombc2", "ancombc2: [{name: x, fix_formula: visit, group: visit, levels: [2024-12-01, 2024-12-15, 2024-12-31], trend: true, trend_control: {contrasts: {p: {umbrella: 2024-12-15}}}}]")
  fit_cmd <- grep("ancombc2_fit.R", r$out, value = TRUE, fixed = TRUE)
  expect(r$status == 0 && length(fit_cmd) == 1 && grepl("\"umbrella\": \"2024-12-15\"", fit_cmd, fixed = TRUE) &&
         grepl("\"levels\": [\"2024-12-01\", \"2024-12-15\", \"2024-12-31\"]", fit_cmd, fixed = TRUE),
         paste("3c: a date in levels and umbrella:", paste(c(fit_cmd, tail(r$out, 4)), collapse = " | ")))
  # the example a refusal gives is valid YAML for the setting
  r <- dry("ancombc2", "ancombc2: [{name: x, fix_formula: condition, em_control: {tol: 0.00001, max_iter: 100}, iter_control: {tol: 0.01, max_iter: 20, verbose: false}}]")
  expect(r$status == 0 && count(r, "ancombc2_fit") == 1, paste("3c: the refusals' example blocks:", paste(tail(r$out, 4), collapse = " | ")))
  # 3d. abc2 and abc2r run in their own rules (ruleorder), with the settings, on makeBiomForEffectSize's copies of the
  # comparisons (EffectSize–...), which Snakemake keeps, as testDApair does; other codes in the shared rules, unchanged
  cmp <- "data/tmp/diff/%s–test–condition–minAbd0.001minR5minS2–%s/A!B.%s"
  for (code in c("abc2", "abc2r", "wil")) for (ext in c("tsv", "txt")) {
    f <- file.path(wd, sprintf(cmp, if (code == "wil") "DAtest" else "EffectSize", code, ext))
    dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE); file.create(f)
  }
  target <- function(code) shQuote(sprintf("data/diff/test–condition–minAbd0.001minR5minS2/diff–A!B–%s.tsv", code))
  r <- dry(paste(target("abc2"), target("abc2r"), target("wil")), "abc2: {covariates: \"age + smoking\"}")
  rules_smk <- readLines(file.path(root, "workflow", "rules", "ancombc2.smk"))
  expect(any(grepl("d = checkpoints.makeBiomForEffectSize.get(sample=wildcards.sample, group=wildcards.group,", rules_smk, fixed = TRUE)) &&
         !any(grepl("checkpoints.makeBiomForDAtest", rules_smk, fixed = TRUE)), "3d: abc2's diff jobs list makeBiomForEffectSize's comparisons")
  expect(r$status == 0 && count(r, "testDA_abc2") == 2 && count(r, "testDA") == 1 &&
         sum(grepl("DA_test.R -i 'data/tmp/diff/EffectSize–test–condition–minAbd0.001minR5minS2–abc2", r$out, fixed = TRUE)) == 2 &&
         sum(grepl("--abc2='{\"alpha\": 0.05, \"conservative\": true, \"covariates\": \"age + smoking\",", r$out, fixed = TRUE)) == 2 &&
         sum(grepl("--abc2_mapping=data/test.txt", r$out, fixed = TRUE)) == 2,
         paste("3d: abc2 routing:", paste(grep("rule |abc2|total", r$out, value = TRUE), collapse = " | ")))
  # 3f. config key reference_levels (Task 11e): the module's fit and both checks get the listed columns of the group and of
  # both formulas, the same in each; abc2's rule copies pass it as their originals do: each copy's command is its
  # original's, with the same quotes, plus --abc2 and --abc2_mapping (so the effect-size copies have no --reference_levels)
  r <- dry("ancombc2", "reference_levels: {condition: B, smoking: \"yes\", visit: \"2\"}")
  rl <- function(v) sum(grepl(sprintf("--reference_levels='%s' > ", v), r$out, fixed = TRUE))
  expect(r$status == 0 && rl("condition=B&smoking=yes&") == 3 && rl("condition=B&") == 1 &&
         sum(grepl("ancombc2_(fit|check).R .*--reference_levels=", r$out)) == 4,
         paste("3f: the module's rules pass reference_levels:", paste(grep("reference_levels", r$out, value = TRUE), collapse = " | ")))
  cmd <- function(file, rule) {
    l <- readLines(file.path(root, "workflow", "rules", file)); i <- grep(paste0("^rule ", rule, ":"), l)
    trimws(l[i + grep("Rscript --vanilla", l[(i + 1):length(l)])[1]])
  }
  pairs <- list(c("DAtest.smk", "testDA", "testDA_abc2"), c("DAtest.smk", "EffSizePowerTest", "EffSizePowerTest_abc2"),
                c("DAtest_pair.smk", "testDApair", "testDApair_abc2"), c("DAtest_pair.smk", "EffSizePowerTestPaired", "EffSizePowerTestPaired_abc2"))
  own <- " --abc2={params.abc2:q} --abc2_mapping=data/{wildcards.sample:q}.txt"
  bad <- unlist(lapply(pairs, function(k) { o <- cmd(k[1], k[2]); oc <- cmd("ancombc2.smk", k[3])
    if (!grepl(own, oc, fixed = TRUE) || sub(own, "", oc, fixed = TRUE) != o) paste(k[3], ":", oc, "against", k[2], ":", o) }))
  expect(!length(bad) && grepl("--reference_levels", cmd("ancombc2.smk", "testDA_abc2"), fixed = TRUE) && !grepl("--reference_levels", cmd("ancombc2.smk", "EffSizePowerTest_abc2"), fixed = TRUE),
         paste("3f: abc2's rule copies run their originals' commands:", paste(bad, collapse = " || ")))
  # 3e. the report caption is valid reStructuredText: rendered as Snakemake 7.32.4 renders a caption (Jinja2, then
  # docutils' publish_parts with the HTML writer), it has no system message, and p_upper_ and " *" display as written
  py <- file.path(dirname(smk), "python")
  pyf <- file.path(tmp, "caption.py")
  writeLines(c("import sys, types",
               "try:",
               "    import jinja2, docutils.core",
               "except ImportError:",
               "    sys.exit(3)",
               "w = types.SimpleNamespace(analysis='full', sample='test')",
               "t = jinja2.Environment().from_string(open(sys.argv[1], encoding='utf-8').read()).render(snakemake=types.SimpleNamespace(wildcards=w))",
               "sys.stdout.write(docutils.core.publish_parts(t, writer_name='html')['body'])"), pyf)
  cap <- if (file.exists(py)) suppressWarnings(system2(py, c(shQuote(pyf), shQuote(file.path(root, "workflow", "report", "ancombc2.rst"))), stdout = TRUE, stderr = FALSE)) else structure(character(), status = 3L)
  if (identical(attr(cap, "status"), 3L)) {
    skip("test_ancombc2.R 3e (the report caption)", "a python with jinja2 and docutils next to snakemake", "FALAPHYL_SNAKEMAKE")
  } else {
    capt <- paste(cap, collapse = "\n")
    expect(is.null(attr(cap, "status")) && !grepl("system-message", capt, fixed = TRUE) && grepl("ANCOM-BC2 analysis &quot;full&quot; of test", capt, fixed = TRUE) &&
           grepl("(p_upper_, q_upper_, diff_upper_, passed_ss_upper_, diff_robust_upper_)", capt, fixed = TRUE) && grepl("with &quot; *&quot; after a taxon", capt, fixed = TRUE),
           paste("3e: the report caption:", substr(capt, 1, 300)))
  }
}

unlink(tmp, recursive = TRUE)
