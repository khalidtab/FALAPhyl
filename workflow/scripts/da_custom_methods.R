# Differential-abundance methods that FALAPhyl runs inside DAtest (as DAtest "zzz" methods), and the spike-in step that scores
# these and DAtest's own methods.
#
# Sourced by DA_test.R, DA_effectsize.R, DApair_test.R, DApair_effectsize.R, DApaired_test.R
# and testDA_subject.R, and by DA_plot.R and DA_dunn.R. DApair_design.R sources it too, in the
# checkpoint makeBiomForEffectSizePaired, which runs on R 3.6.3 (the phyloseq_vegan_tidyverse environment):
# this file must parse there, so no native pipe, backslash lambda or raw string (see da_paired.R's header;
# tests/test_da_paired.R part 4a checks it).
#
# falaphyl_custom_methods: named list of functions with DAtest's FUN signature
#   function(count_table, predictor, paired = NULL, covars = NULL)
# count_table is features x samples. Each returns data.frame(Feature, pval, pval.adj, Method, logFC)
# with exactly nrow(count_table) rows, in the input row order. Features a method drops or cannot
# test get pval = 1 and pval.adj = 1.
#
# run_custom_DA(df, vec, code, paired, covars, options)              -> the per-feature table for one method
# run_custom_testDA(df, vec, code, effectSize, paired, R, covars, options) -> AUC/FPR/FDR/Power per spike-in run (R runs)
# run_datest_testDA(df, vec, code, effectSize, paired, R)           -> the same for one of DAtest's own methods, as testDA()'s list
# covars: DAtest's covariates (abc2 and abc2r use them); options: abc2_options() (abc2 and abc2r only).
#
# Method packages are loaded only when their method runs, so built-in-only runs do not need them.

.tweedie_codes <- c("CPLM", "ZICP", "ZSCP", "ZACP")
.removed_codes <- c(abc = "abc was replaced by abc2 (ANCOM-BC2)")
.kru_label <- "Kruskal-Wallis (kru)"  # DAtest's Method label for kru, which runs alongside custom methods

# Config key reference_levels (Task 11e) for the group column of one comparison: list(vec, listed). When
# --reference_levels (`encoded`) lists `column`, its level must be a value of the column in the analysis' mapping file
# `map_file` (read as the DA scripts read mapping files), else the job stops (`where` ends the message); vec, the
# comparison's groups (a factor), then gets it first, or keeps its order in a comparison of two other levels, as
# without the key. model_utils.R is sourced only then: without the key nothing else happens.
da_reference <- function(vec, column, encoded, map_file, scripts_dir, where = "diff") {
  if (is.null(encoded) || !nzchar(encoded)) return(list(vec = vec, listed = FALSE))
  source(file.path(scripts_dir, "model_utils.R"))
  refs <- reference_levels_arg(encoded)
  if (!column %in% names(refs)) return(list(vec = vec, listed = FALSE))
  full <- utils::read.csv(map_file, sep = "\t", check.names = FALSE, na.strings = c("", "NA"))   # typed as the DA scripts type them; blank cells missing
  if (!column %in% colnames(full)) colnames(full) <- make.names(colnames(full), unique = TRUE)   # `group` can give the column in R's spelling, as the split file has it
  if (!column %in% colnames(full)) stop("Config key reference_levels names column '", column, "', which is not in the mapping file ", map_file, ".", call. = FALSE)
  ref <- reference_order(full[[column]], column, refs, where, within = paste("the mapping file", map_file))[1]
  if (ref %in% levels(vec)) vec <- factor(as.character(vec), levels = c(ref, setdiff(levels(vec), ref)))
  message("Reference level of ", column, " (config key reference_levels): ", ref,
          if (levels(vec)[1] != ref) paste0("; this comparison does not include it, so the effects are relative to ", levels(vec)[1]) else "")
  list(vec = vec, listed = TRUE)
}

# A DA table of a column listed in reference_levels gets the column `reference`: the level its effects are relative to.
da_name_reference <- function(tab, ref) {
  if (ref$listed) tab$reference <- rep(levels(ref$vec)[1], nrow(tab))
  tab
}

# DAtest's adx gives ALDEx2 the group as text, which ALDEx2 sorts itself, but labels `ordering` with the factor's levels:
# when the factor's first level (a reference level) is not the first in sort order, the signs are turned to the factor's.
da_adx_sign <- function(res, vec) {
  lv <- levels(vec)
  if (length(lv) != 2 || levels(factor(as.character(vec)))[1] == lv[1]) return(res)
  for (k in intersect(c("diff.btw", "effect"), colnames(res))) res[[k]] <- -res[[k]]
  if ("ordering" %in% colnames(res)) res$ordering <- ifelse(is.na(res$effect) | res$effect == 0, NA,
                                                            ifelse(res$effect > 0, paste0(lv[2], ">", lv[1]), paste0(lv[1], ">", lv[2])))
  res
}

# SAMseq (sam) ranks the samples of each taxon with a sort of its own, which compares partly in single precision. It never ends when
# some of the numbers are the same in single precision only (samr 3.0.1), and the job would run forever. R's rank() gives the same ranks.
da_repair_sam <- function() {
  if (!requireNamespace("samr", quietly = TRUE) || !exists("rankcol", envir = asNamespace("samr"), inherits = FALSE)) return(invisible(FALSE))
  ns <- asNamespace("samr")
  unlockBinding("rankcol", ns)
  assign("rankcol", function(x) {
    if (!all(is.finite(x))) stop("SAMseq estimates a sequencing depth of 0 for a sample of this table, so it cannot rank the samples", call. = FALSE)
    matrix(as.integer(apply(x, 2, rank, ties.method = "first")), nrow(x), ncol(x))
  }, envir = ns)
  lockBinding("rankcol", ns)
  invisible(TRUE)
}

# Stop on DA codes that FALAPhyl no longer supports.
check_da_method <- function(code) {
  if (code %in% names(.removed_codes)) stop(.removed_codes[[code]], call. = FALSE)
  invisible(TRUE)
}

# ---- Methods that cannot be scored ---------------------------------------------------------------------------------------
# DAtest ranks the methods that work on a table and leaves out the others. FALAPhyl scores each method in a job of its own, so
# the job of a method that cannot be scored ends without an error, and its file has one row without numbers and the reason in
# the column left_out. DA_plot.R and DA_dunn.R leave the method out of the ranking and name it.

# The error of a method that cannot be scored on this table or design. A fault of the computer or of the installation says
# nothing about the method: it stays an ordinary error, so that Snakemake tries the job again (--retries).
.machine_fault <- function(msg) grepl(paste0("cannot allocate|could not (re-)?allocate|allocation fail|bad_alloc|out of memory|memory exhausted|memory limit of|stack usage|cannot fork|",
                                             "no space left|disk quota|input/output error|cannot open|writing to connection|",
                                             "there is no package called|packages? required|is not installed|is being loaded, but|unable to load shared object|lazy-load database"), msg, ignore.case = TRUE)
stop_unscored <- function(...) {
  msg <- paste0(...)
  stop(structure(class = c(if (!.machine_fault(msg)) "da_unscored", "error", "condition"), list(message = msg, call = NULL)))
}

# The message of an error as one line of text, whatever the package made of it
.error_text <- function(e) {
  msg <- trimws(gsub("[[:space:]]+", " ", paste(iconv(as.character(conditionMessage(e)), sub = "?"), collapse = " ")))
  if (nzchar(msg)) msg else "no error message (see the log above)"
}

# The value of expr. When the method cannot be scored (stop_unscored()), its file is written and the job ends here.
da_scored <- function(code, output, expr) tryCatch(expr, da_unscored = function(e) {
  reason <- gsub("\"", "'", trimws(gsub("[[:space:]]+", " ", conditionMessage(e))), fixed = TRUE)   # one line, and no double quotes in the table
  reason <- sub(paste0("^", code, ":? "), "", sub("\\.$", "", reason))   # the method's name stands before the reason
  message("NOTE: ", code, " is left out of the ranking: ", reason, ".")
  tab <- data.frame(Method = code, AUC = NA, FPR = NA, FDR = NA, Power = NA, Run = NA, left_out = reason, stringsAsFactors = FALSE)
  utils::write.table(tab, output, sep = "\t", quote = FALSE, row.names = FALSE)
  quit(save = "no", status = 0)
})

# The methods that the table of the ranking (AUC_FDR_Power.txt) has with a reason in left_out, as lines of text: the method, the
# comparisons and the reason. NULL when there is none.
da_left_out_lines <- function(tab) {
  if (!"left_out" %in% colnames(tab)) return(NULL)
  tab <- unique(as.data.frame(tab)[!is.na(tab$left_out), c("test_type", "comparison", "left_out")])
  if (!nrow(tab)) return(NULL)
  key <- paste(tab$test_type, tab$left_out, sep = "\n")
  c("Left out of the ranking, because they could not be scored:",
    vapply(unique(key), function(k) paste0("  ", tab$test_type[key == k][1], " in ", paste(tab$comparison[key == k], collapse = ", "), ": ", tab$left_out[key == k][1]), "", USE.NAMES = FALSE))
}

# Shared input preparation. Feature and sample names are replaced by safe ids (F1.., S1..) so that
# packages which rewrite names (make.names, formula parsing) cannot break the mapping back.
.da_prep <- function(count_table, predictor, paired = NULL) {
  m <- as.matrix(count_table)
  storage.mode(m) <- "numeric"
  features <- rownames(m)
  if (is.null(features)) features <- as.character(seq_len(nrow(m)))
  safe <- paste0("F", seq_len(nrow(m)))
  samples <- paste0("S", seq_len(ncol(m)))
  dimnames(m) <- list(safe, samples)
  predictor <- droplevels(as.factor(predictor))
  # sample_id keeps meta two columns wide: ANCOMBC's sanity check drops a one-column data.frame
  meta <- data.frame(predictor = predictor, sample_id = samples, row.names = samples)
  if (!is.null(paired)) meta$paired <- droplevels(as.factor(paired))
  list(counts = m, meta = meta, features = features, safe = safe,
       nlev = nlevels(predictor), paired = !is.null(paired))
}

# Shared output builder: aligns a method's per-feature results (keyed by safe id) to the input rows.
.da_result <- function(x, ids, pval, pval.adj, logFC, method) {
  i <- match(x$safe, as.character(ids))
  pick <- function(v) if (is.null(v)) rep(NA_real_, length(i)) else as.numeric(v)[i]
  p <- pick(pval); q <- pick(pval.adj)
  p[is.na(p)] <- 1; q[is.na(q)] <- 1
  out <- data.frame(Feature = x$features, pval = pmin(pmax(p, 0), 1), pval.adj = pmin(pmax(q, 0), 1),
                    Method = method, logFC = pick(logFC), stringsAsFactors = FALSE)
  rownames(out) <- out$Feature
  out
}

# For predictors with more than two levels, methods that only report per-contrast p-values are
# combined per feature as min(p) * number of contrasts (Bonferroni), then BH-adjusted.
.min_bonferroni <- function(pmat) {
  pmat <- as.matrix(pmat)
  pmin(apply(pmat, 1, function(r) if (all(is.na(r))) NA_real_ else min(r, na.rm = TRUE)) * ncol(pmat), 1)
}

# ---- abc2 / abc2r: ANCOM-BC2 (Task 12) ----------------------------------------------------------------------------------
# The settings of config key abc2 (ancombc2() arguments of the same names). Without the block, and in the scripts no
# rule runs (DApaired_test.R, testDA_subject.R), abc2 runs with these, its settings before Task 12 (conservative TRUE is
# that same algorithm in ANCOMBC 2.16.0). abc2r is the same fit with p set to 1 for taxa that fail the pseudo-count
# sensitivity analysis (passed_ss FALSE), so that DAtest's spike-in scores show the filter on (abc2r) and off (abc2).
.abc2_defaults <- list(covariates = "", p_adj_method = "BH", alpha = 0.05, prv_cut = 0, lib_cut = 0, s0_perc = 0.05,
                       pseudo = 0, pseudo_sens = TRUE, conservative = TRUE, struc_zero = FALSE, neg_lb = FALSE,
                       iter_control = list(tol = 0.01, max_iter = 20, verbose = FALSE),
                       em_control = list(tol = 1e-5, max_iter = 100), lme_control = list())

# The rule's --abc2 text (JSON of config key abc2, with every setting) as a list; the defaults when it is empty
abc2_options <- function(json = "") {
  o <- .abc2_defaults
  if (is.null(json) || !nzchar(json)) return(o)
  given <- jsonlite::fromJSON(json, simplifyVector = FALSE)
  for (k in names(given)) o[[k]] <- given[[k]]
  o
}

# Covariates of abc2 (config key abc2: covariates), as DAtest's covars: one numeric vector per model-matrix column
# (intercept dropped), named cov1_, cov2_, ... (testDA() assigns each covariate as a variable of its own frame, so a
# covariate called data, predictor or R would overwrite testDA's own). units: one vector of sample IDs per column of the
# count table (several when paired_diff summed a subject's samples in a group). Values come from the full mapping file,
# matched by sample ID (the comparison's {A}!{B}.txt has rewritten column names).
# Each of R's variables of the formula (age, factor(visit), relevel(site, ref = "s2"), ns(age, 3), I(age > 60)) is
# computed once, on every sample of the full mapping file that has its columns, text as factors in the order of README
# "Model formulas": so a relevel() whose level is not among a comparison's samples still computes (that comparison's
# fits compare its other levels with the first of them there, with a NOTE), and a basis that depends on the data (ns(),
# bs(), poly(), scale()) has the same knots, centre and scale in every comparison. The columns are R's coding of the
# formula on the comparison's samples; there, a variable of one value that is not one finite number per sample (a
# one-level factor, TRUE/FALSE) is a column of 1s, named as R names the full data's column (constcolk), so constcol:age
# is age there, as dose:age is 5 * age with dose 5 throughout.
# What the comparison's samples cannot separate is left out of its fits, each with a WARNING in the user's terms. A term
# leaves only with all its columns and with the terms that contain all its factors (R's variables; of a term that has
# one value, those whose other factors form a term that holds their columns), and is not tried again. In this order:
# a. each term on its own complete cases among the comparison's samples (those that have its columns): a term each of
#    whose factors has one value there adjusts nothing (factor(visit) with visit constant; I(age > 60) with no sample over
#    60), and a term whose columns and the intercept give the compared column cannot be separated from it (clinic when
#    each clinic saw one of the groups; visit, 1 in one group and 2 in the other; named by its factor whose own values
#    give it, if one does: vis in dose:vis);
# then on the samples that have the columns of every term that stays, and again among the terms that stay on more
# samples whenever a term with missing values leaves, until the samples do not change (they only grow):
# b. a term whose factors have one value there, or whose other factors form a term that holds its columns there
#    (constcol:age with age); then what gives the compared column by itself, with every term that contains or is built
#    from it: a term, one of R's variables of the terms (clinic in clinic:age), a mapping-file column of the terms (visit
#    in I(visit * age)); only then what gives it together (.abc2_confounded(): the parts in the shortest combination of
#    orthonormal bases that equals it): the terms, each as a basis of what its columns add to the intercept and to its
#    margins in the formula (for clinic:age, to clinic and age; w = age + 3 * [B] with age), then R's variables, each as a
#    basis of its columns net of the intercept (a:age and b:age when a + b is the compared column), then the mapping-file
#    columns, numbers as they are and text by its levels (I(a * age) and I(b * age));
# c. what holds the compared column times a covariate, by spans: W is the span, net of the intercept and the compared
#    column, of the terms that stay, their R's variables and the mapping-file columns of the terms decided on these
#    samples (numbers as they are, text by its levels), each that varies within each group. For each group's indicator
#    h, N holds the directions c of W for which h * c is in the span of the intercept, the compared column and the
#    columns of the terms that stay, and C those of N with one value in the first group plus those with one value in the
#    second. A direction of N beyond C lets c's effect differ between the groups, so that the comparison would be tested
#    at one value of c, where the column that holds h * c is 0 (age_B, age in one group and 0 in the other, with age: at
#    age 0; age - 50 in one group and 0 in the other, with age: at age 50; (age + bmi) in one group, with age and bmi):
#    with what the intercept, the compared column and W hold taken out of h * c and of each term's basis, the terms in the
#    shortest combination that gives h * c leave, again until none does. A direction of C is the exception below. This
#    does not see a nonlinear function of a covariate in one group and constant in the other (age^2 in one group and 0 in
#    the other, with age), nor a product carried by a column that itself varies within both groups (age times a number
#    of the group, with age): columns derived from the compared column do not belong in abc2's covariates;
# then a pivoted QR (the intercept and the compared column first; tolerance 1e-7, as lm and lme4) leaves out each column
# that has one value or is a combination of other covariate columns; the columns of the term with values in the most of
# the comparison's samples come first and stay (of terms with as many, the one with values in the earlier samples, then
# the first written).
# Neither a term's coding, the names and order of its levels, its units nor the order of the terms changes the samples
# analysed or the span of the columns fitted (of covariates that are combinations of one another on the same samples,
# the first written stays). The comparison is fitted as with the formula without the terms that left. A covariate with
# one value in one of the groups is kept (a disease duration that is 0 in the controls, or age_B without age): the
# comparison is then at that value in the other group. Each reason gives one WARNING line; a line decided without some
# of the samples that the fit uses names the samples it was decided on.
# The samples of more than two groups (DAtest compares two), or a design for which these rules do not hold (R's
# variables of the formula that a term cannot be built from), stop the job with a message that ends in (config key abc2:
# covariates). Needs
# model_utils.R (read_mapping, formula_levels, reference_value, reference_left_out and the shared formula validator) and
# ancombc2_formula.R (abc2_formula()), which the DA scripts source for abc2 and abc2r.
abc2_covariates <- function(formula, mapping_file, units, group_col, comparison) {
  where <- "config key abc2: covariates"
  n <- length(units)
  none <- function(keep = rep(TRUE, n), header = "", notes = character(), warnings = character())
    list(keep = keep, covars = NULL, labels = character(), header = header, notes = notes, warnings = warnings)
  if (is.null(formula) || !nzchar(formula)) return(none())
  map <- read_mapping(mapping_file)
  if (!group_col %in% colnames(map)) group_col <- colnames(map)[match(group_col, make.names(colnames(map), unique = TRUE))]   # the DA scripts know a column such as run-batch by R's spelling, run.batch
  v0 <- abc2_formula(formula, map, "abc2_covariates", where)
  if (length(v0$bars)) stop("'", v0$bars[[1]]$text, "' is a random effect, which abc2's covariates cannot hold: in paired_diff abc2 adds the subject ",
                            "random intercept itself (config key subjectID); other random effects need the ancombc2 module's rand_formula (", where, ").", call. = FALSE)
  if (length(v0$offsets)) stop(v0$offsets[1], " cannot be used: ANCOM-BC2 has no offset (", where, ").", call. = FALSE)
  if (!v0$intercept) stop(abc2_removed(v0), " the intercept, which abc2's test of ", group_col, " needs; remove ", if (length(v0$removed) > 1) "them" else "it", " (", where, ").", call. = FALSE)
  if (is.null(v0$mm) || ncol(v0$mm) < 2)
    stop("covariates \"", formula, "\" has no covariate; leave covariates out to fit abc2 without covariates (", where, ").", call. = FALSE)
  if (group_col %in% v0$vars) {
    terms <- v0$terms$label[vapply(strsplit(v0$terms$vars, ","), function(z) group_col %in% z, logical(1))]
    stop("abc2's covariates cannot use ", group_col, ", the column DAtest compares: abc2 always tests ", group_col, " itself, and a term ",
         "built from it would change what its coefficient means (the spike-in has one true effect, of ", group_col, " alone). Remove '",
         paste(terms, collapse = "', '"), "' from covariates; interactions with ", group_col, " can be fitted in the ancombc2 module (", where, ").", call. = FALSE)
  }
  ids <- unlist(units)
  absent <- setdiff(ids, map$SampleID)
  if (length(absent)) stop("Samples of ", comparison, " are not in the mapping file ", mapping_file, ": ", paste(utils::head(absent, 5), collapse = ", "), call. = FALSE)
  gval <- vapply(units, function(u) as.character(map[[group_col]][match(u[1], map$SampleID)]), "")
  glev <- unique(gval[!is.na(gval)])
  if (length(glev) > 2) {
    gb <- glev; Encoding(gb) <- "bytes"
    stop("abc2's covariates are decided for the two groups of a comparison, and the samples of ", comparison, " have ", length(glev), " groups in ",
         group_col, ": ", paste(glev[order(gb, method = "radix")], collapse = ", "), " (", where, ").", call. = FALSE)
  }
  um <- data.frame(SampleID = vapply(units, paste, "", collapse = "+"), stringsAsFactors = FALSE)
  for (v in v0$vars) {
    vals <- lapply(units, function(u) unique(map[[v]][match(u, map$SampleID)]))
    multi <- which(lengths(vals) > 1)
    if (length(multi)) {
      j <- multi[1]
      stop_unscored("abc2's covariate ", v, " differs between ", paste(units[[j]], collapse = ", "), ", the samples that paired_diff sums into one sample ",
                    "(values ", paste(vals[[j]], collapse = ", "), "). abc2 cannot give the summed sample one value: use covariates that are constant ",
                    "within each subject and group, or remove the extra samples (", where, ").")
    }
    um[[v]] <- vapply(vals, function(z) if (is.na(z[1])) NA_character_ else as.character(z[1]), "")
    if (is.numeric(map[[v]])) um[[v]] <- as.numeric(um[[v]])
  }
  labs <- v0$terms$label
  tt <- stats::terms(stats::as.formula(paste("~", v0$fixed)))
  fac <- attr(tt, "factors")
  adapt <- function(what) stop("validate_formula() in model_utils.R gave ", what, ", which are not R's terms of '", v0$fixed, "' (",
                                paste(colnames(fac), collapse = ", "), "); abc2_covariates() in da_custom_methods.R must be adapted (", where, ").", call. = FALSE)
  if (!identical(colnames(fac), labs)) adapt(paste("the terms", paste(labs, collapse = ", ")))
  ex <- rownames(fac)
  fs <- lapply(labs, function(l) ex[fac[, l] > 0])                      # each term's factors
  cols_of <- function(e) intersect(all.vars(str2lang(e)), v0$vars)      # the mapping-file columns of a variable (not sum in C(x, sum))
  tv <- lapply(fs, function(f) unique(unlist(lapply(f, cols_of))))       # each term's columns
  # R's variables, computed on every sample of the full mapping file that has their columns; each unit takes its first
  # sample's value (paired_diff's summed samples agree, checked above)
  env <- formula_env()
  full <- map
  for (k in v0$vars) if (is.character(full[[k]])) full[[k]] <- factor(full[[k]], levels = formula_levels(full[[k]]))
  row1 <- match(vapply(units, `[`, "", 1), map$SampleID)
  uval <- lapply(ex, function(e) {
    ok <- if (length(cols_of(e))) stats::complete.cases(full[, cols_of(e), drop = FALSE]) else rep(TRUE, nrow(full))
    x <- tryCatch(eval(str2lang(e), full[ok, , drop = FALSE], env), error = function(err)
      stop("The covariate ", e, " could not be computed on the mapping file's samples: ", conditionMessage(err), " (", where, ").", call. = FALSE))
    if (is.character(x)) x <- factor(x, levels = formula_levels(x))
    if (NROW(x) != sum(ok)) stop("The covariate ", e, " gives ", NROW(x), " values for the mapping file's ", sum(ok), " samples that have its columns; abc2 ",
                                 "needs one per sample (", where, ").", call. = FALSE)
    out <- if (is.matrix(x)) matrix(NA_real_, nrow(map), ncol(x), dimnames = list(NULL, colnames(x)))
           else if (is.factor(x)) factor(rep(NA, nrow(map)), levels = levels(x)) else rep(x[1][NA], nrow(map))
    if (is.matrix(x)) out[ok, ] <- x else out[ok] <- x
    if (is.matrix(x)) out[row1, , drop = FALSE] else out[row1]
  })
  names(uval) <- ex
  # the formula with each variable as a column of its own (abc2v1_, ...), which keeps R's order and its coding of each term
  safe <- paste0("abc2v", seq_along(ex), "_")
  swap <- lapply(ex, str2lang)
  subst <- function(e) {
    for (k in seq_along(swap)) if (identical(e, swap[[k]])) return(as.name(safe[k]))
    if (is.call(e) && is.name(e[[1]]) && as.character(e[[1]]) %in% c("+", "-", "*", "/", ":", "^", "%in%", "(")) {
      for (i in seq_along(e)[-1]) if (!(identical(e[[1]], as.name("^")) && i == 3)) e[[i]] <- subst(e[[i]])
    }
    e
  }
  sf <- stats::as.formula(paste("~", paste(deparse(subst(str2lang(v0$fixed)), width.cutoff = 500L, backtick = TRUE), collapse = " ")), env = env)
  # the model matrix on the units `rows`; `ones`: variables that no remaining term uses (they may be missing there)
  build <- function(rows, ones = character()) {
    d <- data.frame(abc2row_ = seq_along(rows))
    ph <- stats::setNames(ex, ex)
    for (i in seq_along(ex)) {
      x <- uval[[i]]
      x <- if (is.matrix(x)) x[rows, , drop = FALSE] else x[rows]
      if (is.factor(x)) x <- droplevels(x)
      one <- ex[i] %in% ones || nrow(unique(as.data.frame(x))) == 1
      if (one && !(ex[i] %in% ones) && is.numeric(x) && is.null(dim(x)) && all(is.finite(x))) one <- FALSE
      if (one) {
        if (!(ex[i] %in% ones) && (is.factor(x) || is.logical(x))) ph[[ex[i]]] <- paste0(ex[i], as.character(x[1]))
        x <- rep(1, length(rows))
      }
      d[[safe[i]]] <- x
    }
    mf <- stats::model.frame(sf, d, na.action = stats::na.pass)
    m <- stats::model.matrix(attr(mf, "terms"), mf)
    back <- function(s, to) { for (i in seq_along(ex)) s <- gsub(safe[i], to[[i]], s, fixed = TRUE); s }
    if (!identical(back(attr(attr(mf, "terms"), "term.labels"), ex), labs)) adapt(paste("terms that R codes as", paste(back(attr(attr(mf, "terms"), "term.labels"), ex), collapse = ", ")))
    keep <- colnames(m) != "(Intercept)"
    X <- m[, keep, drop = FALSE]
    colnames(X) <- back(colnames(X), ph)
    list(X = X, term = attr(m, "assign")[keep])
  }
  s_ <- function(k, one, more) if (k > 1) more else one
  and_ <- function(x) if (length(x) < 2) x else paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
  IN <- "\001IN\001"                                     # "the samples of <comparison>", or which of them (see below)
  notes <- v0$notes
  ccv <- function(v) if (length(v)) stats::complete.cases(um[, v, drop = FALSE]) else rep(TRUE, n)
  ccn <- vapply(tv, function(v) sum(ccv(v)), 0)          # the comparison's samples where each term has values, and which
  cck <- vapply(tv, function(v) paste(ifelse(ccv(v), "0", "1"), collapse = ""), "")
  cen <- function(M) M - rep(colMeans(M), each = nrow(M))
  numv <- function(e) { x <- uval[[e]]; !is.factor(x) && !is.logical(x) }
  contains <- function(t, of) sprintf("covariate %s contains %s, so it is left out of this comparison's fits too.", labs[t], paste(unique(of), collapse = " and "))
  holders <- function(t, S) S[vapply(S, function(s) s != t && all(fs[[t]] %in% fs[[s]]), NA)]   # the terms of S that contain all of t's factors
  # what the units `rows` give: the compared column, R's variables and the mapping-file columns there, and the tests
  bsort <- function(x) { b <- x; Encoding(b) <- "bytes"; x[order(b, method = "radix")] }   # byte order (R's radix sort stops on native non-ASCII text)
  on <- function(rows) {
    g <- factor(gval[rows], levels = bsort(unique(gval[rows])))
    Gd <- if (nlevels(g) > 1) stats::model.matrix(~ g)[, -1, drop = FALSE] else matrix(0, sum(rows), 0)
    G <- cen(Gd)
    Q <- if (ncol(G)) qr.Q(qr(G))[, seq_len(qr(G)$rank), drop = FALSE] else G        # the compared column, centred, orthonormal
    inside <- function(M) {                                        # does a direction of the compared column lie in span(1, M)?
      M <- as.matrix(M); if (!ncol(M) || !ncol(Q)) return(FALSE)
      s <- svd(cen(M)); k <- s$d > 1e-7 * max(sqrt(colSums(M^2)), 1e-300)
      if (!any(k)) return(FALSE)
      any(svd(Q - s$u[, k, drop = FALSE] %*% crossprod(s$u[, k, drop = FALSE], Q))$d <= 1e-7)
    }
    cols <- function(e) { x <- uval[[e]]; x <- if (is.matrix(x)) x[rows, , drop = FALSE] else x[rows]
      if (!is.factor(x) && !is.logical(x)) return(as.matrix(x))
      z <- droplevels(factor(x)); if (nlevels(z) < 2) matrix(1, length(z), 1) else stats::model.matrix(~ 0 + z, data.frame(z = z)) }
    colm <- function(m) { x <- um[[m]][rows]                       # a mapping-file column: its values, or one column per level
      if (is.numeric(x)) return(as.matrix(x))
      z <- droplevels(factor(x)); if (nlevels(z) < 2) matrix(1, length(z), 1) else stats::model.matrix(~ 0 + z, data.frame(z = z)) }
    pergroup <- function(M) all(vapply(split(as.data.frame(as.matrix(M)), g), function(z) nrow(unique(z)) == 1, NA))
    msg <- function(w, M) if (pergroup(M))
      sprintf("covariate %s has one value per group in %s, so it cannot be separated from the comparison; left out of this comparison's fits.", w, IN)
      else sprintf("covariate %s gives the compared column %s in %s (a combination of its columns and the intercept equals it), so it cannot be separated from the comparison; left out of this comparison's fits.",
                   w, group_col, IN)
    colmsg <- function(m) if (pergroup(colm(m)))
      sprintf("column %s has one value per group in %s, so it cannot be separated from the comparison; every covariate built from it is left out of this comparison's fits.", m, IN)
      else sprintf("column %s gives the compared column %s in %s (each of its values is in one group), so it cannot be separated from the comparison; every covariate built from it is left out of this comparison's fits.", m, group_col, IN)
    # the variables of `vs` with one value there: list(who, val) of each (its mapping-file columns, or the variable itself)
    one <- function(vs) {
      ur <- um[rows, , drop = FALSE]
      o <- lapply(vs, function(e) {
        cs <- cols_of(e)
        x <- uval[[e]]; x <- if (is.matrix(x)) x[rows, , drop = FALSE] else x[rows]
        if (length(cs) && all(vapply(cs, function(z) length(unique(ur[[z]])) == 1, NA))) return(list(who = cs, val = vapply(cs, function(z) as.character(ur[[z]][1]), "")))
        if (nrow(unique(as.data.frame(x))) != 1) return(NULL)
        list(who = e, val = paste(vapply(as.data.frame(x)[1, , drop = FALSE], function(z) as.character(z), ""), collapse = ", "))
      })
      names(o) <- vs
      o
    }
    onemsg <- function(ov, terms) {
      who <- unlist(lapply(ov, `[[`, "who")); val <- unlist(lapply(ov, `[[`, "val"))
      val <- val[!duplicated(who)]; who <- who[!duplicated(who)]
      sprintf("covariate%s %s %s one value in %s (%s), so %s nothing there; left out of this comparison's fits: %s.",
              s_(length(who), "", "s"), paste(who, collapse = ", "), s_(length(who), "has", "have"), IN,
              paste(val, collapse = ", "), s_(length(who), "it adjusts", "they adjust"), paste(labs[terms], collapse = ", "))
    }
    list(g = g, Gd = Gd, Q = Q, inside = inside, cols = cols, colm = colm, pergroup = pergroup, msg = msg, colmsg = colmsg, one = one, onemsg = onemsg)
  }
  # WARNING lines: the text (with IN), its terms, the samples it was decided on and the columns that set them
  W <- list()
  addw <- function(terms, text, rows, def) W[[length(W) + 1]] <<- list(terms = terms, text = text, rows = rows, def = def)
  # a. each term on its own complete cases: a term each of whose factors has one value there leaves with the terms that
  # contain all its factors and whose other factors form a term that holds their columns (round 5's step 1: constcol:age
  # with age; without age it is age there, and stays); a term that gives the compared column there leaves with every
  # term that contains all its factors (named by its factor whose own values give it, if one does)
  rk <- function(M) qr(M, tol = 1e-7, LAPACK = FALSE)$rank
  rowsA <- lapply(tv, ccv)
  oneA <- givA <- rep(FALSE, length(labs)); ova <- vector("list", length(labs)); nameA <- vector("list", length(labs))
  for (t in seq_along(labs)) {
    rt <- rowsA[[t]]
    if (!any(rt)) next
    z <- on(rt)
    ov <- z$one(fs[[t]])
    if (all(!vapply(ov, is.null, NA))) { oneA[t] <- TRUE; ova[[t]] <- ov; next }
    if (nlevels(z$g) < 2) next
    b <- build(which(rt), setdiff(ex, fs[[t]]))
    if (z$inside(b$X[, b$term == t, drop = FALSE])) {
      givA[t] <- TRUE
      nameA[[t]] <- fs[[t]][vapply(fs[[t]], function(e) z$inside(z$cols(e)), NA)]
    }
  }
  step1 <- function(s) {                                 # round 5's step 1 for a term with one value in some of its factors
    rs <- rowsA[[s]]; z <- on(rs); f1 <- !vapply(z$one(fs[[s]]), is.null, NA)
    if (all(f1)) return(TRUE)
    if (!any(f1)) return(FALSE)
    r <- which(vapply(seq_along(labs), function(q) setequal(fs[[q]], fs[[s]][!f1]), NA))
    if (length(r) != 1) return(FALSE)
    b <- build(which(rs), setdiff(ex, fs[[s]]))
    XR <- cbind(1, b$X[, b$term == r, drop = FALSE])
    rk(cbind(XR, b$X[, b$term == s, drop = FALSE])) == rk(XR)
  }
  holdA <- lapply(seq_along(labs), function(t) if (oneA[t]) Filter(function(s) !oneA[s] && !givA[s] && step1(s), holders(t, seq_along(labs)))
                                               else if (givA[t]) holders(t, seq_along(labs)) else integer())
  for (r in unique(lapply(which(oneA), function(t) rowsA[[t]]))) {           # one line per set of samples
    p <- which(oneA)[vapply(which(oneA), function(t) identical(rowsA[[t]], r), NA)]
    hold <- setdiff(unique(unlist(holdA[p])), which(oneA))
    addw(sort(c(p, hold)), on(r)$onemsg(do.call(c, ova[p]), sort(c(p, hold))), r, unique(unlist(tv[p])))
  }
  for (t in which(givA)) {
    z <- on(rowsA[[t]])
    if (length(nameA[[t]])) {
      for (e in nameA[[t]]) addw(t, z$msg(e, z$cols(e)), rowsA[[t]], tv[[t]])
      if (!labs[t] %in% nameA[[t]]) addw(t, contains(t, nameA[[t]]), rowsA[[t]], tv[[t]])
    } else {
      b <- build(which(rowsA[[t]]), setdiff(ex, fs[[t]]))
      addw(t, z$msg(labs[t], b$X[, b$term == t, drop = FALSE]), rowsA[[t]], tv[[t]])
    }
  }
  leftA <- unique(c(which(oneA | givA), unlist(holdA)))
  for (t in setdiff(unlist(holdA[givA]), c(which(oneA | givA), unlist(holdA[oneA])))) {
    by <- which(givA)[vapply(which(givA), function(s) t %in% holdA[[s]], NA)]
    addw(t, contains(t, unlist(lapply(by, function(s) if (length(nameA[[s]])) nameA[[s]] else labs[s]))), rowsA[[t]], tv[[t]])
  }
  # b. and c. among the terms E (each has values in every sample of `rows`), decided on those samples: the kept terms K,
  # the kept columns of X, and the WARNINGs
  decide <- function(rows, E) {
    if (!length(E)) return(list(K = integer(), kept = integer(), X = NULL))
    def <- unique(unlist(tv[E]))
    add <- function(terms, text) addw(terms, text, rows, def)
    b <- build(which(rows), setdiff(ex, unlist(fs[E])))
    X <- b$X; cov_term <- b$term
    z <- on(rows); g <- z$g; Gd <- z$Gd; Q <- z$Q; inside <- z$inside; cols <- z$cols; colm <- z$colm
    left <- integer()
    # b. step 1: a term whose factors have one value there, or whose other factors form a term that holds its columns
    ov <- z$one(unique(unlist(fs[E])))
    f1 <- !vapply(ov, is.null, NA)
    allc <- E[vapply(E, function(t) {
      f <- fs[[t]]
      if (all(f1[f])) return(TRUE)
      if (!any(f1[f])) return(FALSE)
      r <- E[vapply(E, function(s) setequal(fs[[s]], f[!f1[f]]), NA)]
      if (length(r) != 1) return(FALSE)
      XR <- cbind(1, X[, cov_term == r, drop = FALSE])
      rk(cbind(XR, X[, cov_term == t, drop = FALSE])) == rk(XR)
    }, NA)]
    if (length(allc)) {
      add(allc, z$onemsg(ov[unique(unlist(lapply(fs[allc], function(f) f[f1[f]])))], allc))
      left <- allc
    }
    live <- setdiff(E, left)
    if (length(live) && nlevels(g) > 1) {
      # b. what gives the compared column by itself: a term, or one of R's variables of the terms (named, with the terms
      # that contain it), then a mapping-file column of the terms (with the terms built from it)
      fl <- unique(unlist(fs[live]))
      fg <- fl[vapply(fl, function(e) inside(cols(e)), NA)]
      byf <- live[vapply(live, function(t) any(fs[[t]] %in% fg), NA)]
      tg <- setdiff(live[vapply(live, function(t) inside(X[, cov_term == t, drop = FALSE]), NA)], byf)
      for (e in fg) add(byf[vapply(byf, function(t) e %in% fs[[t]], NA)], z$msg(e, cols(e)))
      for (t in tg) add(t, z$msg(labs[t], X[, cov_term == t, drop = FALSE]))
      core <- c(byf, tg)
      close <- setdiff(unique(unlist(lapply(tg, holders, S = live))), core)
      for (t in c(setdiff(byf, live[labs[live] %in% fg]), close))
        add(t, contains(t, c(fg[fg %in% fs[[t]]], labs[tg[vapply(tg, function(s) s != t && all(fs[[s]] %in% fs[[t]]), NA)]])))
      live <- setdiff(live, c(core, close)); left <- c(left, core, close)
      if (length(live)) {
        ml <- unique(unlist(tv[live]))
        mg1 <- ml[vapply(ml, function(m) inside(colm(m)), NA)]
        if (length(mg1)) {
          bc <- live[vapply(live, function(t) any(tv[[t]] %in% mg1), NA)]
          for (m in mg1) add(bc[vapply(bc, function(t) m %in% tv[[t]], NA)], z$colmsg(m))
          for (t in setdiff(bc, live[labs[live] %in% mg1])) add(t, contains(t, mg1[mg1 %in% tv[[t]]]))
          live <- setdiff(live, bc); left <- c(left, bc)
        }
      }
      # b. what gives it together: the shortest combination of the terms' bases, then of R's variables, then of the
      # mapping-file columns, each among what stays
      if (length(live)) {
        L1 <- as.integer(.abc2_confounded(lapply(stats::setNames(live, live), function(t) .abc2_basis(X, cov_term, fs, live, t)), Q))
        if (length(L1)) {
          w <- labs[L1]
          mg <- setdiff(live[vapply(live, function(s) any(vapply(L1, function(t) s != t && all(fs[[s]] %in% fs[[t]]), NA)), NA)], L1)   # their margins
          add(L1, sprintf("covariate%s %s %s the compared column %s in %s (a combination of %s columns%s and the intercept equals it), so %s cannot be separated from the comparison; left out of this comparison's fits.",
                          s_(length(w), "", "s"), paste(w, collapse = ", "), s_(length(w), "gives", "together give"), group_col, IN,
                          s_(length(w), "its", "their"), if (length(mg)) paste(",", s_(length(mg), "its margin", "the margins"), paste(labs[mg], collapse = ", ")) else "",
                          s_(length(w), "it", "they")))
          cl <- setdiff(unique(unlist(lapply(L1, holders, S = live))), L1)
          for (t in cl) add(t, contains(t, labs[L1[vapply(L1, function(s) s != t && all(fs[[s]] %in% fs[[t]]), NA)]]))
          live <- setdiff(live, c(L1, cl)); left <- c(left, L1, cl)
        }
      }
      if (length(live)) {
        fl <- unique(unlist(fs[live]))
        Fv <- .abc2_confounded(lapply(stats::setNames(fl, fl), function(e) .abc2_orth(cen(cols(e)), cols(e))), Q)
        if (length(Fv)) {
          bv <- live[vapply(live, function(t) any(fs[[t]] %in% Fv), NA)]
          add(bv, sprintf("covariate%s %s %s the compared column %s in %s (a combination of %s columns and the intercept equals it), so %s cannot be separated from the comparison; left out of this comparison's fits.",
                          s_(length(Fv), "", "s"), paste(Fv, collapse = ", "), s_(length(Fv), "gives", "together give"), group_col, IN,
                          s_(length(Fv), "its", "their"), s_(length(Fv), "it", "they")))
          for (t in setdiff(bv, live[labs[live] %in% Fv])) add(t, contains(t, Fv[Fv %in% fs[[t]]]))
          live <- setdiff(live, bv); left <- c(left, bv)
        }
      }
      if (length(live)) {
        ml <- unique(unlist(tv[live]))
        Mc <- .abc2_confounded(lapply(stats::setNames(ml, ml), function(m) .abc2_orth(cen(colm(m)), colm(m))), Q)
        if (length(Mc)) {
          bc <- live[vapply(live, function(t) any(tv[[t]] %in% Mc), NA)]
          add(bc, sprintf("column%s %s %s the compared column %s in %s (a combination of %s and the intercept equals it), so %s cannot be separated from the comparison; every covariate built from %s is left out of this comparison's fits.",
                          s_(length(Mc), "", "s"), paste(Mc, collapse = ", "), s_(length(Mc), "gives", "together give"), group_col, IN, s_(length(Mc), "it", "them"),
                          s_(length(Mc), "it", "they"), s_(length(Mc), "it", "them")))
          for (t in setdiff(bc, live[labs[live] %in% Mc])) add(t, contains(t, Mc[Mc %in% tv[[t]]]))
          live <- setdiff(live, bc); left <- c(left, bc)
        }
      }
      # c. what holds the compared column times a covariate (see above), until no term leaves
      repeat {
        hs <- .abc2_products(live, E, X, cov_term, fs, tv, g, Gd, cols, colm, labs, um, numv)
        done <- integer()
        for (h in hs) {
          w <- setdiff(h$terms, done); if (!length(w)) next
          add(w, sprintf("covariate%s %s %s the compared column %s times %s in %s, so the comparison would be tested %s; left out of this comparison's fits.",
                         s_(length(w), "", "s"), paste(labs[w], collapse = ", "), s_(length(w), "holds", "together hold"), group_col,
                         if (length(h$names) == 1) h$names else paste("a combination of", and_(h$names)), IN,
                         if (length(h$names) > 1) "at a fixed value of that combination" else paste(if (h$num) "at a fixed value of" else "at one level of", h$names)))
          done <- c(done, w)
        }
        if (!length(done)) break
        cl <- setdiff(unique(unlist(lapply(done, holders, S = live))), done)
        for (t in cl) add(t, contains(t, labs[done[vapply(done, function(s) s != t && all(fs[[s]] %in% fs[[t]]), NA)]]))
        live <- setdiff(live, c(done, cl)); left <- c(left, done, cl)
      }
    }
    # the pivoted QR (the intercept and the compared column first; tolerance 1e-7, as lm and lme4): each column that has
    # one value or is a combination of other covariate columns leaves; of columns that are combinations of one another,
    # those of the term with values in the most of the comparison's samples come first and stay (of terms with as many,
    # the one with values in the earlier samples, then the first written), so that the comparison keeps as many samples
    # as it can, whatever the order of the terms
    S3 <- setdiff(E, left)
    X0 <- if (nlevels(g) > 1) stats::model.matrix(~ g) else matrix(1, length(g), 1)      # the intercept and the compared column
    rest <- which(cov_term %in% S3)
    rest <- rest[order(-ccn[cov_term[rest]], cck[cov_term[rest]], rest, method = "radix")]
    q <- qr(cbind(X0, X[, rest, drop = FALSE]), tol = 1e-7, LAPACK = FALSE)
    out <- sort(rest[setdiff(seq_along(rest), q$pivot[seq_len(q$rank)] - ncol(X0))])
    if (length(out)) {
      flat <- vapply(out, function(j) diff(range(X[, j])) == 0, NA)
      # what was left out, in the user's terms: a term all of whose columns left for the same reason, else the columns
      named <- function(k) unlist(lapply(unique(cov_term[k]), function(t) {
        cj <- intersect(which(cov_term == t), rest)
        if (all(cj %in% k)) labs[t] else colnames(X)[intersect(cj, k)]
      }))
      if (any(flat)) {
        who <- colnames(X)[out[flat]]
        add(unique(cov_term[out[flat]]), sprintf("covariate%s %s %s one value in %s (%s), so %s nothing there; left out of this comparison's fits: %s.",
                                                 s_(length(who), "", "s"), paste(who, collapse = ", "), s_(length(who), "has", "have"), IN,
                                                 paste(format(X[1, out[flat]]), collapse = ", "), s_(length(who), "it adjusts", "they adjust"), paste(named(out[flat]), collapse = ", ")))
      }
      if (any(!flat)) {
        w <- named(out[!flat])
        add(unique(cov_term[out[!flat]]), sprintf("covariate%s %s %s a combination of other covariates in %s; left out of this comparison's fits.",
                                                  s_(length(w), "", "s"), paste(w, collapse = ", "), s_(length(w), "is", "are"), IN))
      }
    }
    whole <- S3[vapply(S3, function(t) all(which(cov_term == t) %in% out), NA)]           # terms all of whose columns left
    list(K = setdiff(S3, whole), kept = sort(setdiff(rest, out)), X = X)
  }
  # each line once, as decided; one decided without some of the samples that the fit uses names the samples it was decided
  # on: by the columns whose missing values left out some of the samples where its covariates have values, else by its
  # covariates' columns
  lines <- function(rows) unique(vapply(W, function(w) {
    if (!any(rows & !w$rows)) return(sub(IN, paste("the samples of", comparison), w$text, fixed = TRUE))
    own <- unique(unlist(tv[w$terms])); tr <- ccv(own)
    extra <- if (any(tr & !w$rows)) w$def[vapply(w$def, function(x) anyNA(um[[x]][tr]), NA)] else own[vapply(own, function(x) anyNA(um[[x]][rows]), NA)]
    sub(IN, if (length(extra)) sprintf("the %d samples of %s that have a value in %s", sum(w$rows), comparison, paste(extra, collapse = ", "))
            else sprintf("the %d samples of %s", sum(w$rows), comparison), w$text, fixed = TRUE)
  }, ""))
  # b. and c. on the samples that have the columns of the terms that stay, again among the terms that stay whenever the
  # samples grow (a term with missing values left), until they do not change
  E <- setdiff(seq_along(labs), leftA)
  rows <- ccv(unique(unlist(tv[E])))
  if (!any(rows)) {                 # no sample of the comparison has every covariate that stays: abc2_job() stops
    lab <- setdiff(colnames(v0$mm), "(Intercept)")
    nm <- paste0("cov", seq_along(lab), "_")
    cs <- unique(unlist(tv[E]))
    return(list(keep = rows, covars = stats::setNames(lapply(lab, function(z) numeric()), nm), labels = stats::setNames(lab, nm),
                header = sprintf("# n = 0 (%d dropped: missing %s)", n, paste(cs[vapply(cs, function(x) anyNA(um[[x]]), NA)], collapse = ", ")),
                notes = notes, warnings = if (length(W)) lines(rep(TRUE, n)) else character()))
  }
  repeat {
    d <- decide(rows, E)
    E <- d$K
    rows_new <- ccv(unique(unlist(tv[E])))
    if (identical(rows_new, rows)) break
    rows <- rows_new
  }
  warnings <- if (length(W)) lines(rows) else character()
  S <- d$K
  used <- unique(unlist(tv[S]))
  miss <- used[vapply(used, function(x) anyNA(um[[x]]), NA)]
  header <- if (any(!rows)) sprintf("# n = %d (%d dropped: missing %s)", sum(rows), sum(!rows), paste(miss, collapse = ", ")) else sprintf("# n = %d", n)
  # a relevel() whose level is not among the samples analysed: the first of its levels there is the reference
  for (e in ex[vapply(ex, function(e) is.call(str2lang(e)) && identical(fml_head(str2lang(e)), "relevel") && any(vapply(fs[S], function(f) e %in% f, NA)), NA)]) {
    a <- as.list(str2lang(e))[-1]
    ref <- if (!is.null(a$ref)) a$ref else if (length(a) > 1) a[[2]] else next
    x <- uval[[e]]
    if (!is.factor(x) || !is.na(reference_value(x[rows], as.character(ref)))) next
    notes <- c(notes, sprintf("NOTE: the reference level '%s' of %s is not among the samples of %s%s, so its first level there, %s, is the reference in this comparison's fits.",
                              as.character(ref), e, comparison, reference_left_out(x, as.character(ref), rows, um[, v0$vars, drop = FALSE]), levels(droplevels(x[rows]))[1]))
  }
  if (!length(d$kept)) return(none(keep = rows, header = header, notes = unique(notes), warnings = warnings))
  X <- d$X
  covars <- lapply(d$kept, function(j) as.numeric(X[, j]))
  names(covars) <- paste0("cov", seq_along(d$kept), "_")
  list(keep = rows, covars = covars, labels = stats::setNames(colnames(X)[d$kept], names(covars)), header = header, notes = unique(notes), warnings = warnings)
}

# Step c of abc2_covariates(): the terms of `live` that hold the compared column times a covariate, as list(terms,
# names, num) per group's indicator h, by spans (coding, level names, units and order do not change them). W: the span,
# net of the intercept and the compared column (g, its non-reference columns Gd), of the anchors: the terms of `live`,
# their R's variables and the mapping-file columns of the terms E, each that varies within each group. N: the directions
# c of W with h * c in the span of the intercept, g and the columns of `live`; C: those of N with one value in a group,
# summed over the groups. For the directions of N beyond C (the complement of C in N), the terms in the shortest
# combination of the terms' bases (.abc2_basis()) that gives h * c, both net of the intercept, g and W. names: the
# smallest set of anchors that makes up those directions plus some of C's, which change nothing there (h * c is in the
# span of the intercept, g and W for c in C) (mapping-file columns, else R's variables, else terms; of sets as small,
# the first in byte order of the names). num: whether there is one name and it has values and not levels: a number, or a
# term with a number in it (smoking:age).
.abc2_products <- function(live, E, X, cov_term, fs, tv, g, Gd, cols, colm, labs, um, numv, tol = 1e-7) {
  if (!length(live) || nlevels(g) < 2) return(list())
  an <- list(); kind <- character(); nm <- character(); num <- logical()
  add <- function(M, k, name, isnum) {
    M <- as.matrix(M)
    if (all(vapply(split(seq_len(nrow(M)), g), function(i) nrow(unique(M[i, , drop = FALSE])) > 1, NA))) {
      an[[length(an) + 1]] <<- M; kind <<- c(kind, k); nm <<- c(nm, name); num <<- c(num, isnum)
    }
  }
  for (t in live) add(X[, cov_term == t, drop = FALSE], "term", labs[t], any(vapply(fs[[t]], numv, NA)))
  for (e in unique(unlist(fs[live]))) add(cols(e), "var", e, numv(e))
  for (m in unique(unlist(tv[E]))) add(colm(m), "col", m, is.numeric(um[[m]]))
  if (!length(an)) return(list())
  q1g <- qr(cbind(1, Gd), tol = tol, LAPACK = FALSE)
  W0 <- do.call(cbind, an)
  Wb <- .abc2_orth(qr.resid(q1g, W0), W0)
  if (!ncol(Wb)) return(list())
  qS <- qr(cbind(1, Gd, X[, cov_term %in% live, drop = FALSE]), tol = tol, LAPACK = FALSE)
  qW <- qr(cbind(1, Gd, Wb), tol = tol, LAPACK = FALSE)
  nul <- function(M) { s <- svd(M, nu = 0, nv = ncol(M)); d <- c(s$d, rep(0, ncol(M) - length(s$d))); s$v[, d <= tol, drop = FALSE] }
  within <- function(cv, s, WC) {                                # do the anchors s make up the directions cv, up to WC?
    M <- do.call(cbind, an[s]); B <- .abc2_orth(cbind(qr.resid(q1g, M), WC), M)
    max(abs(cv - B %*% crossprod(B, cv))) <= 1e-6
  }
  name_of <- function(cv, WC) {                                 # mapping-file columns, else with R's variables, else with terms
    kk <- match(kind, c("col", "var", "term"))
    for (k in 1:3) {
      ii <- which(kk <= k)
      if (!length(ii) || !within(cv, ii, WC)) next
      b <- nm[ii]; Encoding(b) <- "bytes"
      o <- ii[order(kk[ii], b, method = "radix")]
      o <- o[!duplicated(nm[o])]
      if (length(o) <= 12) for (size in seq_along(o)) for (s in if (length(o) == 1) list(o) else utils::combn(o, size, simplify = FALSE))
        if (within(cv, s, WC)) return(list(names = nm[s], num = length(s) == 1 && num[s]))
      return(list(names = nm[o], num = FALSE))
    }
    list(names = unique(nm), num = FALSE)
  }
  H <- stats::model.matrix(~ 0 + g)
  out <- list()
  for (j in seq_len(ncol(H))) {
    h <- H[, j]
    N <- nul(qr.resid(qS, h * Wb))
    if (!ncol(N)) next
    C <- do.call(cbind, lapply(levels(g), function(l) { Z <- Wb[g == l, , drop = FALSE] %*% N; N %*% nul(Z - rep(colMeans(Z), each = nrow(Z))) }))
    Cb <- if (ncol(C)) .abc2_orth(C) else C
    comp <- .abc2_orth(N - Cb %*% crossprod(Cb, N), N)
    if (!ncol(comp)) next
    cv <- Wb %*% comp
    D <- .abc2_orth(qr.resid(qW, h * cv), h * cv)
    if (!ncol(D)) next
    bas <- lapply(stats::setNames(live, live), function(t) { B <- .abc2_basis(X, cov_term, fs, live, t); .abc2_orth(qr.resid(qW, B), B) })
    sup <- as.integer(.abc2_confounded(bas, D))
    if (length(sup)) out[[length(out) + 1]] <- c(list(terms = sup), name_of(cv, Wb %*% Cb))   # c: cv plus any direction of C
  }
  out
}

# The orthonormal basis of what term t's columns of X add to the intercept and to its margins among the terms S (those
# whose factors fs are all among t's): coding, level names and units do not change it (the span of a factor's columns
# with the intercept, or of an interaction's columns with its margins, is the same for every coding).
.abc2_basis <- function(X, cov_term, fs, S, t, tol = 1e-7) {
  Xt <- X[, cov_term == t, drop = FALSE]
  mg <- S[vapply(S, function(s) s != t && all(fs[[s]] %in% fs[[t]]), NA)]
  R <- qr.resid(qr(cbind(1, X[, cov_term %in% mg, drop = FALSE]), tol = tol, LAPACK = FALSE), Xt)
  s <- svd(R)
  s$u[, s$d > tol * max(sqrt(colSums(Xt^2)), 1e-300), drop = FALSE]
}

# The blocks (names of Bs: one orthonormal basis each, of a term (.abc2_basis()), one of R's variables or a mapping-file
# column) with a part in the shortest combination of the bases that equals a direction of Q (orthonormal: the compared
# column(s), centred, or their product with a covariate net of what the intercept, the compared column and the covariate
# hold): the minimum-norm solution, from the SVD; a block takes part when its part of the solution is not 0.
# character() when no direction of Q is in their span.
.abc2_confounded <- function(Bs, Q, tol = 1e-7) {
  Bs <- Bs[vapply(Bs, ncol, 1L) > 0]
  if (!length(Bs) || !ncol(Q)) return(character())
  owner <- rep(names(Bs), vapply(Bs, ncol, 1L))
  s <- svd(do.call(cbind, Bs))
  r <- sum(s$d > tol * s$d[1])
  U <- s$u[, seq_len(r), drop = FALSE]
  e <- svd(Q - U %*% crossprod(U, Q))                    # what of the compared column lies outside the terms' span
  A <- Q %*% e$v[, e$d <= tol, drop = FALSE]             # what lies inside it
  if (!ncol(A)) return(character())
  C <- s$v[, seq_len(r), drop = FALSE] %*% (crossprod(U, A) / s$d[seq_len(r)])
  w <- vapply(split(rowSums(C^2), factor(owner, levels = names(Bs))), sum, 0)
  names(w)[sqrt(w) > 1e-8 * sqrt(max(w))]
}

# An orthonormal basis of the columns of M: the left singular vectors whose singular value is above tol times the largest
# column norm of ref (M before it was centred or projected, so that a column that centring or the projection removes
# counts as none)
.abc2_orth <- function(M, ref = M, tol = 1e-7) {
  M <- as.matrix(M); if (!ncol(M)) return(M)
  s <- svd(M)
  s$u[, s$d > tol * max(sqrt(colSums(as.matrix(ref)^2)), 1e-300), drop = FALSE]
}

# abc2's settings and covariates for one DA job (the rules testDA_abc2, EffSizePowerTest_abc2, testDApair_abc2 and
# EffSizePowerTestPaired_abc2 pass --abc2 and --abc2_mapping). Samples with a missing covariate are left out of df, vec
# and subject. Other codes, or no --abc2: everything unchanged and the defaults.
# Two groups are fitted in the order they have without config key reference_levels (as.factor's, which DA_test.R and
# DApair_test.R give vec before they put the key's level first): ANCOMBC 2.16.0's p-values, and so its q-values, depend on
# which group is its reference (.sandwich_vcov() puts 0.1 where a sample has no reads of a taxon). When the key makes the
# other group the reference, abc2 turns the signs of logFC and W (option turn) and the table's column reference names it;
# everything else is that fit's own. With more than two groups the fit keeps the key's reference.
abc2_job <- function(code, json, mapping_file, df, vec, units, group_col, comparison, subject = NULL) {
  out <- list(df = df, vec = vec, subject = subject, covars = NULL, options = NULL)
  if (!code %in% c("abc2", "abc2r")) return(out)
  o <- abc2_options(json)
  usual <- factor(as.character(vec))
  if (nlevels(vec) == 2 && levels(usual)[1] != levels(vec)[1]) {
    message(code, ": NOTE: ", comparison, " is fitted with ", levels(usual)[1], " as ANCOM-BC2's reference, as without config key reference_levels, so the key ",
            "does not change the p-values (ANCOM-BC2 gives other p-values with ", levels(vec)[1], " as its reference). Only the signs of logFC and W are turned: ",
            "they compare ", levels(vec)[2], " with ", levels(vec)[1], ", the key's reference.")
    o$turn <- TRUE
    vec <- usual
    out$vec <- vec
  }
  out$options <- o
  if (!nzchar(o$covariates)) return(out)
  cv <- abc2_covariates(o$covariates, mapping_file, units, group_col, comparison)
  for (w in cv$warnings) message("WARNING: abc2: ", w)
  if (is.null(cv$covars)) return(out)
  message("abc2: covariates ", o$covariates, ": ", paste(names(cv$labels), "=", cv$labels, collapse = ", "))
  for (l in cv$notes) message("abc2: ", sub("^# ", "", l))
  if (any(!cv$keep)) {
    message("WARNING: abc2: ", sum(!cv$keep), " of ", length(cv$keep), " samples of ", comparison, " have no value in a covariate and are left out ",
            "of every abc2 fit of this comparison (real data and spike-ins): ", paste(colnames(df)[!cv$keep], collapse = ", "), ".")
    out$df <- df[, cv$keep, drop = FALSE]
    out$vec <- droplevels(vec[cv$keep])
    if (!is.null(subject)) out$subject <- droplevels(subject[cv$keep])
    small <- table(out$vec)
    small <- small[small < 2]
    if (length(small) || nlevels(out$vec) < 2)
      stop_unscored("abc2: after leaving out samples with missing covariates, ", comparison, " has ", if (length(small)) paste(small, "sample(s) of", names(small), collapse = " and ") else "one group",
                    "; abc2 needs at least 2 in each group (config key abc2: covariates).")
  }
  out$covars <- cv$covars
  out$options$cov_labels <- cv$labels          # cov1_ = age, ...: for ANCOM-BC2's messages
  out
}

# Row order for ancombc2() with the subject random intercept and pseudo = 0 (zeros are missing values): ANCOMBC 2.16.0
# stops when its first row cannot be fitted (trial fit) or when the last new pattern of missing values cannot be fitted
# ("subscript out of bounds"). The most prevalent fittable row goes first, the rows lme4 cannot fit next, the other
# fittable rows last; when every other fittable row repeats the first row's pattern, the rows that cannot be fitted are
# left out (drop). why: lme4's message for each row it cannot fit (named by row). Base R and lme4 only.
.abc2_row_order <- function(counts, meta, fix, ctrl) {
  nz <- counts != 0
  pat <- apply(nz, 1, function(z) paste(as.integer(z), collapse = ""))
  up <- unique(pat)
  msg <- vapply(up, function(u) {
    use <- as.logical(as.integer(strsplit(u, "")[[1]]))
    if (!any(use)) return("no reads in the samples of this fit")
    d <- meta[use, , drop = FALSE]
    d$y <- 0
    tryCatch({ lme4::lFormula(stats::as.formula(paste("y ~", fix, "+ (1 | paired)")), data = d, control = ctrl); "" },
             error = function(e) conditionMessage(e))
  }, "")
  ok <- !nzchar(msg[pat])
  why <- stats::setNames(unname(msg[pat][!ok]), rownames(counts)[!ok])
  if (!any(ok)) return(list(order = seq_len(nrow(counts)), drop = integer(), why = why))
  prev <- rowSums(nz)
  by_prev <- order(-prev, seq_len(nrow(counts)))
  fit_rows <- by_prev[ok[by_prev]]
  bad <- by_prev[!ok[by_prev]]
  first <- fit_rows[1]
  later <- fit_rows[-1]
  if (length(bad) && !any(pat[later] != pat[first])) return(list(order = c(first, later), drop = bad, why = why))
  list(order = c(first, bad, later), drop = integer(), why = why)
}

# TRUE where the predictor's coefficient cannot be estimated from the taxon's non-zero samples (pseudo = 0): it is in
# the null space of the design on those samples, or a QR with lme4's tolerance pivots it out (lmer leaves it out). With
# the subject random intercept the other coefficients' degrees of freedom are placed by name (abc2_dof_by_name() in
# ancombc2_formula.R), so a covariate column lmer leaves out does not affect the predictor's p. counts and meta: the
# samples ancombc2() kept (lib_cut drops some).
.abc2_not_estimable <- function(counts, meta, fix, coef) {
  X <- stats::model.matrix(stats::as.formula(paste("~", fix)), meta)
  vapply(seq_len(nrow(counts)), function(i) {
    Xi <- X[counts[i, ] != 0, , drop = FALSE]
    if (!nrow(Xi)) return(TRUE)
    q <- qr(Xi, tol = 1e-7, LAPACK = FALSE)
    if (q$rank == ncol(X)) return(FALSE)
    if (coef %in% colnames(X)[q$pivot[-seq_len(q$rank)]]) return(TRUE)
    sv <- svd(Xi, nu = 0, nv = ncol(X))
    r <- sum(sv$d > max(dim(Xi)) * max(sv$d) * 1e-8)
    r < ncol(X) && any(abs(sv$v[match(coef, colnames(X)), (r + 1):ncol(X)]) > 1e-8)
  }, logical(1))
}

.abc2_method <- function(robust = FALSE, options = NULL, spikein = FALSE) {
  o <- if (is.null(options)) .abc2_defaults else options
  label <- if (robust) "ANCOM-BC2 robust (abc2r)" else "ANCOM-BC2 (abc2)"
  function(count_table, predictor, paired = NULL, covars = NULL) {
    x <- .da_prep(count_table, predictor, paired)
    lev <- levels(x$meta$predictor)
    meta <- x$meta
    # safe level names: a level such as "freq_high" would put "q_" in a coefficient name (ANCOMBC 2.16.0 then mixes up columns)
    meta$predictor <- factor(paste0("L", as.integer(meta$predictor), "_"), levels = paste0("L", seq_along(lev), "_"))
    cov_names <- character()
    if (length(covars)) {
      cov_names <- paste0("cov", seq_along(covars), "_")
      for (j in seq_along(covars)) meta[[cov_names[j]]] <- as.numeric(covars[[j]])
    }
    two <- x$nlev == 2
    # more than two levels (no rule runs this): the global test, whose reduced model drops "+ predictor", so the
    # formula starts with "1 +" (ANCOM-BC2 wants each of its words to be a column, hence the column "1")
    fix <- paste(c(if (!two) "1", cov_names, "predictor"), collapse = " + ")
    if (!two) meta[["1"]] <- 1
    # ANCOM-BC2's own names back to the user's, in its warnings and errors
    labels <- c(stats::setNames(paste0("predictor", lev), paste0("predictorL", seq_along(lev), "_")), unlist(o$cov_labels))
    tr <- function(m) { for (k in names(labels)) m <- gsub(k, labels[[k]], m, fixed = TRUE); m }
    counts <- x$counts
    ctrl <- if (!x$paired) lme4::lmerControl() else tryCatch(do.call(lme4::lmerControl, o$lme_control), error = function(e) {   # used by paired fits only
      m <- conditionMessage(e)
      stop("abc2: lme_control: ", m, if (grepl("unused argument", m, fixed = TRUE)) paste0("; its keys are the arguments of lme4::lmerControl(): ",
           paste(names(formals(lme4::lmerControl)), collapse = ", ")), " (config key abc2: lme_control).", call. = FALSE)
    })
    dropped <- character()
    why <- character()
    if (x$paired && o$pseudo == 0) {
      # by the samples that ancombc2() keeps: those with at least lib_cut reads of the taxa that prv_cut keeps
      kept <- colSums(counts[rowSums(counts != 0) / ncol(counts) >= o$prv_cut, , drop = FALSE]) >= o$lib_cut
      ord <- .abc2_row_order(counts[, kept, drop = FALSE], meta[kept, , drop = FALSE], fix, ctrl)
      dropped <- rownames(counts)[ord$drop]
      why <- ord$why
      counts <- counts[ord$order, , drop = FALSE]
    }
    # abc2's spike-in p-values do not depend on the sensitivity analysis (DAtest scores raw p and its own BH), so the
    # spike-in runs of abc2 skip it; abc2r's p does depend on it
    sens <- isTRUE(o$pseudo_sens) && !(spikein && !robust)
    args <- list(data = counts, taxa_are_rows = TRUE, meta_data = meta, fix_formula = fix,
                 rand_formula = if (x$paired) "(1|paired)" else NULL, p_adj_method = o$p_adj_method, pseudo = o$pseudo,
                 pseudo_sens = sens, prv_cut = o$prv_cut, lib_cut = o$lib_cut, s0_perc = o$s0_perc,
                 group = if (isTRUE(o$struc_zero) || !two) "predictor" else NULL, struc_zero = isTRUE(o$struc_zero),
                 neg_lb = isTRUE(o$neg_lb), alpha = o$alpha, global = !two, n_cl = 1, verbose = FALSE,
                 iter_control = list(tol = o$iter_control$tol, max_iter = o$iter_control$max_iter, verbose = isTRUE(o$iter_control$verbose)),
                 em_control = list(tol = o$em_control$tol, max_iter = o$em_control$max_iter), lme_control = ctrl)
    if ("conservative" %in% names(formals(ANCOMBC::ancombc2))) {
      args$conservative <- isTRUE(o$conservative)
    } else if (!isTRUE(o$conservative)) {
      stop("abc2: conservative: false needs ANCOMBC 2.16.0 or later; this environment has ANCOMBC ", utils::packageVersion("ANCOMBC"),
           ". Rebuild FALAPhyl's DAtest environment, or set conservative: true (config key abc2).", call. = FALSE)
    }
    warns <- character()
    if (x$paired) {                 # each coefficient's own degrees of freedom (ANCOMBC places them by position)
      dof_off <- abc2_dof_by_name()
      on.exit(dof_off(), add = TRUE)
    }
    fit <- tryCatch(withCallingHandlers(suppressMessages(do.call(ANCOMBC::ancombc2, args)), warning = function(w) {
      m <- conditionMessage(w)
      if (!grepl("< 3 categories", m, fixed = TRUE) && !grepl("was built under R version", m, fixed = TRUE)) warns <<- c(warns, m)
      invokeRestart("muffleWarning")
    }), error = function(e) stop("abc2 (ANCOM-BC2): ", tr(conditionMessage(e)), call. = FALSE))
    if (x$paired && dof_off() < 1)
      stop("abc2 (ANCOM-BC2): FALAPhyl's repair of the degrees of freedom with the subject random intercept did not run ",
           "(is tracing switched off with tracingState(FALSE)?), so the p-values would not be right.", call. = FALSE)
    if (length(warns) && !spikein) message("WARNING: abc2 (ANCOM-BC2): ", paste(unique(tr(warns)), collapse = " | "))
    if (!two) {
      r <- fit$res_global
      miss <- setdiff(c("taxon", "W", "p_val", if (sens) "passed_ss"), colnames(r))
      if (length(miss)) stop("abc2: ancombc2() res_global lacks ", paste(miss, collapse = ", "), " (ANCOMBC ",
                             as.character(utils::packageVersion("ANCOMBC")), ")", call. = FALSE)
      pg <- r$p_val
      if (!x$paired) {
        # fixed effects: ANCOM-BC2's p_val is two-sided, W referred to F(k, dof) without dividing by k; the Wald F test is
        # P(F(k, dof) > W / k), dof = the taxon's non-zero samples minus the design's rank there (rows where that dof does
        # not give back the package's p_val keep its p_val). See the ancombc2 module (ancombc2_utils.R abc2m_upper_run).
        k <- x$nlev - 1
        bc <- fit$bias_correct_log_table[r$taxon, , drop = FALSE]
        X <- stats::model.matrix(stats::as.formula(paste("~", fix)), meta[colnames(bc), , drop = FALSE])
        dof <- vapply(seq_len(nrow(bc)), function(i) { w <- !is.na(bc[i, ]); if (!any(w)) NA_real_ else sum(w) - qr(X[w, , drop = FALSE])$rank }, 1)
        ok <- !is.na(r$W) & !is.na(dof) & dof > 0 & abs(2 * pmin(stats::pf(r$W, k, dof), stats::pf(r$W, k, dof, lower.tail = FALSE)) - r$p_val) <= 1e-6 * r$p_val
        pg[ok] <- stats::pf(r$W[ok] / k, k, dof[ok], lower.tail = FALSE)
      }
      q <- stats::p.adjust(pg, method = o$p_adj_method)
      if (sens) {                     # as with two levels: pval.adj = 1 for a taxon that fails the sensitivity analysis, and abc2r's p = 1
        fail_ss <- !is.na(r$passed_ss) & !r$passed_ss
        q[fail_ss] <- 1
        if (robust) pg[fail_ss] <- 1
      }
      return(.da_result(x, r$taxon, pg, q, NULL, label))
    }
    r <- fit$res
    cf <- "predictorL2_"
    wanted <- paste0(c("p_", "q_", "lfc_", "se_", "W_", "diff_"), cf)
    if (!all(wanted %in% colnames(r))) {
      stop("abc2: ancombc2() result lacks the column(s) ", paste(setdiff(wanted, colnames(r)), collapse = ", "),
           " (ANCOMBC ", as.character(utils::packageVersion("ANCOMBC")), "); columns are: ",
           paste(colnames(r), collapse = ", "), call. = FALSE)
    }
    i <- match(x$safe, r$taxon)
    pick <- function(col) if (col %in% colnames(r)) r[[col]][i] else rep(NA, length(i))
    p <- pick(paste0("p_", cf)); q <- pick(paste0("q_", cf)); lfc <- pick(paste0("lfc_", cf))
    ss <- pick(paste0("passed_ss_", cf)); dif <- pick(paste0("diff_", cf))
    note <- rep("", length(i))
    note[is.na(i)] <- "not tested (prv_cut, lib_cut or structural zero)"
    tested <- !is.na(i)
    if (o$pseudo == 0 && any(tested)) {
      kept <- colnames(fit$feature_table)          # the samples ancombc2() kept (lib_cut)
      ne <- rep(FALSE, length(i))
      ne[tested] <- .abc2_not_estimable(counts[x$safe[tested], kept, drop = FALSE], meta[kept, , drop = FALSE], fix, cf)
      if (any(ne)) {
        p[ne] <- NA; q[ne] <- NA; lfc[ne] <- NA; dif[ne] <- NA; ss[ne] <- NA
        note[ne] <- "not estimable: no reads in one group or in a covariate's level"
      }
    }
    # rows lme4 cannot fit that ANCOM-BC2 was given (a row order let it run): it reports p = 1 for them
    unfit <- intersect(names(why), setdiff(x$safe[tested], dropped))
    if (length(unfit)) {
      u <- match(unfit, x$safe)
      p[u] <- NA; q[u] <- NA; lfc[u] <- NA; dif[u] <- NA; ss[u] <- NA
      note[u] <- paste0("lme4 cannot fit the subject random intercept on its non-zero samples (", why[unfit], "); p set to 1")
    }
    if (length(dropped)) note[match(dropped, x$safe)] <- paste0("cannot be fitted with the subject random intercept (lme4: ", why[dropped], "); left out so that ANCOMBC 2.16.0 runs")
    # rows that lme4 can set up but not fit (few samples and covariates): ANCOM-BC2 has no estimate and reports p = 1 for them
    lost <- tested & is.na(lfc) & !nzchar(note)
    q[lost] <- NA; dif[lost] <- NA; ss[lost] <- NA
    note[lost] <- "ANCOM-BC2 has no estimate for the taxon; p set to 1"
    sz <- rep(NA_character_, length(i))
    if (isTRUE(o$struc_zero) && !is.null(fit$zero_ind)) {
      z <- fit$zero_ind[match(x$safe, fit$zero_ind$taxon), -1, drop = FALSE]
      a1 <- z[[1]] %in% TRUE; a2 <- z[[2]] %in% TRUE
      sz <- ifelse(a1 & a2, paste(lev, collapse = " and "), ifelse(a1, lev[1], ifelse(a2, lev[2], "")))
      one <- xor(a1, a2)
      # ANCOM-BC2 declares a taxon absent from one group differentially abundant (ancombc2 help, Details)
      p[one] <- 0; q[one] <- 0; dif[one] <- TRUE; ss[one] <- NA
      lfc[one & a1] <- Inf; lfc[one & a2] <- -Inf
      note[one] <- paste0("structural zero in ", ifelse(a1[one], lev[1], lev[2]), ": declared differentially abundant (ANCOM-BC2)")
      note[a1 & a2] <- "structural zero in both groups"
    }
    adj <- q
    adj[!is.na(ss) & !ss] <- 1
    pv <- p
    if (robust) pv[!is.na(ss) & !ss] <- 1
    sgn <- if (isTRUE(o$turn)) -1 else 1           # abc2_job(): config key reference_levels makes the other group the reference
    out <- .da_result(x, x$safe, pv, adj, sgn * lfc, label)
    attr(out, "details") <- data.frame(se = pick(paste0("se_", cf)), W = sgn * pick(paste0("W_", cf)), q = q, diff = dif, passed_ss = ss,
                                       diff_robust = dif & (is.na(ss) | ss), structural_zero = sz, note = note,
                                       stringsAsFactors = FALSE)
    out
  }
}
.da_abc2 <- .abc2_method(FALSE)

# ---- lin: LinDA (MicrobiomeStat) -------------------------------------------------------------
# What goes in place of the zeros: 0.5, or a number in proportion to the sample's reads (imputation) when the reads differ
# between the groups (p <= 0.1). 0.5 is a larger share of a sample with few reads, so rare taxa would seem more common in the
# group with fewer reads. linda() 1.4 makes this test and then always adds 0.5: it sets "Imputation" and looks for
# "imputation" (corrected in the authors' version 1.5.1, which is not on CRAN). So the same test is made here, on the reads
# that are left when each taxon's highest 3% are cut, as linda() does first, and linda() gets the answer by name.
.lin_zeros <- function(x) {
  reads <- colSums(x$counts)
  share <- t(t(x$counts) / reads)
  share <- pmin(share, apply(share, 1, stats::quantile, 0.97))
  x$meta$logN <- log(colSums(round(t(t(share) * reads))))
  fit <- if (x$paired) lmerTest::lmer(logN ~ predictor + (1 | paired), x$meta) else stats::lm(logN ~ predictor, x$meta)
  p <- stats::coef(summary(fit))[-1, "Pr(>|t|)"]
  if (isTRUE(any(p <= 0.1))) "imputation" else "pseudo-count"   # no p-value when all samples have the very same reads
}
.da_lin <- function(count_table, predictor, paired = NULL, covars = NULL) {
  x <- .da_prep(count_table, predictor, paired)
  fit <- suppressWarnings(suppressMessages(MicrobiomeStat::linda(
    feature.dat = x$counts, meta.dat = x$meta,
    formula = if (x$paired) "~predictor + (1|paired)" else "~predictor",
    feature.dat.type = "count", prev.filter = 0, adaptive = FALSE, zero.handling = .lin_zeros(x), verbose = FALSE)))
  outs <- fit$output
  ids <- rownames(outs[[1]])
  if (length(outs) == 1) {
    return(.da_result(x, ids, outs[[1]]$pvalue, outs[[1]]$padj, outs[[1]]$log2FoldChange, "LinDA (lin)"))
  }
  p <- .min_bonferroni(sapply(outs, function(o) o[ids, "pvalue"]))
  .da_result(x, ids, p, p.adjust(p, "BH"), NULL, "LinDA (lin)")
}

# ---- ma3a / ma3p: MaAsLin3 abundance and prevalence models -------------------------------------
.da_maaslin3 <- function(model) {
  label <- if (model == "abundance") "MaAsLin3 abundance (ma3a)" else "MaAsLin3 prevalence (ma3p)"
  function(count_table, predictor, paired = NULL, covars = NULL) {
    x <- .da_prep(count_table, predictor, paired)
    out_dir <- tempfile("maaslin3_")
    on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
    meta <- x$meta
    meta$predictor <- as.character(meta$predictor)
    # small_random_effects: with one sample per subject in each group, a random intercept in the prevalence (logistic) model
    # gives p-values near 1, or far too small ones, to taxa that all the subjects gain (or all lose). The subject is then a
    # fixed effect in this model, as MaAsLin 3 advises for fewer than 4 samples per subject; the abundance model keeps the
    # random intercept.
    fit <- suppressWarnings(suppressMessages(maaslin3::maaslin3(
      input_data = as.data.frame(t(x$counts)), input_metadata = meta, output = out_dir,
      fixed_effects = "predictor", reference = paste0("predictor,", levels(x$meta$predictor)[1]),
      random_effects = if (x$paired) "paired" else NULL, small_random_effects = x$paired,
      min_abundance = 0, min_prevalence = 0, plot_summary_plot = FALSE, plot_associations = FALSE,
      save_models = FALSE, cores = 1, verbosity = "ERROR")))
    r <- fit[[paste0("fit_data_", model)]]$results
    r <- r[r$metadata == "predictor", ]
    # Taxa found in the same samples have the same prevalence p-value but for the last digits, which differ between computers
    # and which the AUC of the spike-ins would rank
    if (model == "prevalence") r$pval_individual <- signif(r$pval_individual, 10)
    if (x$nlev == 2) {
      out <- .da_result(x, r$feature, r$pval_individual, r$qval_individual, r$coef, label)
    } else {
      pm <- tapply(r$pval_individual, list(r$feature, r$value), function(v) v[1])
      p <- .min_bonferroni(pm)
      out <- .da_result(x, rownames(pm), p, p.adjust(p, "BH"), NULL, label)
    }
    # MaAsLin 3's own notes on its fits, for the log (run_custom_DA): one line per note, with the taxa
    noted <- split(x$features[match(r$feature, x$safe)], gsub("\\s+", " ", trimws(r$error)))
    attr(out, "notes") <- vapply(names(noted), function(n) {
      taxa <- unique(noted[[n]])
      paste0(if (model == "abundance") "ma3a" else "ma3p", ": MaAsLin 3's note on ", length(taxa), " of ", nrow(out), " taxa: ", n, " (",
             paste(utils::head(taxa, 10), collapse = ", "), if (length(taxa) > 10) paste(" and", length(taxa) - 10, "more"), ")")
    }, "")
    out
  }
}

# ---- zic: ZicoSeq (GUniFrac) -----------------------------------------------------------------
.da_zic <- function(count_table, predictor, paired = NULL, covars = NULL) {
  x <- .da_prep(count_table, predictor, paired)
  # ZicoSeq stops when a taxon has the same count in every sample, also when this is so only after it has cut the highest
  # 3% of the taxon's proportions (outlier.pct), as for a taxon found in one of 40 samples. Such taxa are left out, and
  # so is a sample that has reads of these taxa only.
  test <- rep(TRUE, nrow(x$counts)); use <- rep(TRUE, ncol(x$counts))
  repeat {
    y <- x$counts[test, use, drop = FALSE]
    depth <- colSums(y)
    if (any(depth == 0)) { use[use] <- depth > 0; next }
    flat <- apply(y, 1, function(v) { q <- v / depth; w <- round(pmin(q, stats::quantile(q, 0.97)) * depth); all(v == v[1]) || all(w == w[1]) })
    if (!any(flat)) break
    test[test] <- !flat
  }
  if (!all(test)) {
    left_out <- x$features[!test]
    message("WARNING: zic: ", length(left_out), " of ", length(test), " taxa not tested (p = 1), because too few samples have them for ZicoSeq: ",
            paste(utils::head(left_out, 10), collapse = ", "), if (length(left_out) > 10) paste(" and", length(left_out) - 10, "more"))
  }
  if (!any(test)) return(.da_result(x, character(), NULL, NULL, NULL, "ZicoSeq (zic)"))
  if (!all(use)) {
    empty <- colnames(count_table)[!use]
    message("WARNING: zic: ", length(empty), " of ", length(use), " samples left out, because they have no reads of the tested taxa: ",
            paste(utils::head(empty, 10), collapse = ", "), if (length(empty) > 10) paste(" and", length(empty) - 10, "more"))
  }
  fit <- suppressWarnings(suppressMessages(GUniFrac::ZicoSeq(
    meta.dat = x$meta[use, , drop = FALSE], feature.dat = x$counts[test, use, drop = FALSE], grp.name = "predictor", feature.dat.type = "count",
    prev.filter = 0, perm.no = 99, strata = if (x$paired) "paired" else NULL,
    verbose = FALSE, return.feature.dat = FALSE)))
  ids <- names(fit$p.raw)
  # ZicoSeq's coefficients are on its link scale (sqrt of proportions), not a log fold change
  .da_result(x, ids, fit$p.raw, fit$p.adj.fdr, NULL, "ZicoSeq (zic)")
}

# ---- adxs: ALDEx2 with a scale model (gamma = 0.5) -------------------------------------------
.da_adxs <- function(count_table, predictor, paired = NULL, covars = NULL) {
  x <- .da_prep(count_table, predictor, paired)
  counts <- round(x$counts)
  conds <- as.character(x$meta$predictor)
  paired_test <- FALSE
  if (x$paired && x$nlev == 2) {
    # ALDEx2's paired t-test pairs samples by position within each condition
    tab <- table(x$meta$paired, x$meta$predictor)
    if (all(tab == 1)) {
      ord <- order(factor(conds), x$meta$paired)   # the sorted text, as ALDEx2 orders it: the same columns whatever level is first
      counts <- counts[, ord]; conds <- conds[ord]; paired_test <- TRUE
    } else {
      warning("adxs: paired test needs one sample per subject in each group; running unpaired")
    }
  }
  two <- x$nlev == 2
  # ALDEx2's built-in scale model (scalar gamma) only handles two groups; with more groups the same
  # uncertainty (gamma = 0.5, no shift between groups) is given as an explicit scale matrix.
  gamma <- if (two) 0.5 else
    ALDEx2::aldex.makeScaleMatrix(gamma = 0.5, mu = rep(1, length(conds)), conditions = conds, mc.samples = 128)
  fit <- suppressWarnings(suppressMessages(ALDEx2::aldex(
    counts, conds, mc.samples = 128, test = if (two) "t" else "kw", effect = two,
    paired.test = paired_test, gamma = gamma, verbose = FALSE)))
  if (two && levels(factor(conds))[1] != levels(x$meta$predictor)[1]) fit$diff.btw <- -fit$diff.btw   # ALDEx2 sorts the text itself (Task 11e)
  if (two) {
    .da_result(x, rownames(fit), fit$we.ep, fit$we.eBH, fit$diff.btw, "ALDEx2 scale model (adxs)")
  } else {
    .da_result(x, rownames(fit), fit$kw.ep, fit$kw.eBH, NULL, "ALDEx2 scale model (adxs)")
  }
}

# ---- CPLM / ZICP / ZSCP / ZACP: Tweedieverse models (input is relative abundance) ---------------
# Tweedieverse fits unpaired CPLM. The other fits are done here with glmmTMB, because Tweedieverse 5b45cd7 cannot do them:
# - Unpaired ZICP, ZSCP and ZACP: its zero-inflated fits call zcpglm(), which the R package cplm no longer has. Every ZICP
#   and ZACP run fails, and ZSCP gives no p-value for a feature with more than 30% zeros.
# - Paired fits (subject as random intercept): its fit.CPLM/ZICP/ZSCP/ZACP rebuild the mixed-model formula from all.vars()
#   (fit_CPLM.R:54-56), which turns the offset(log(offset)) term into a plain covariate called "offset", and the results
#   step then stops at `if (x == y)` (fit_CPLM.R:227).
# This fits the model Tweedieverse means to fit, per feature, with (1 | paired) only when there are pairs:
#   glmmTMB(expr ~ predictor + offset(log(offset)) + (1 | paired), family = tweedie(link = "log"))
# with zero inflation ~0 (CPLM), ~1 (ZICP), ~1 only above 30% zeros (ZSCP), or the lower-BIC fit of the
# two (ZACP). Then a Wald test per predictor level, BH, and Tweedieverse's median comparison, with
# Tweedieverse 5b45cd7's defaults. The Tweedie power is held in [1.01, 1.99], the range cpglm uses in
# Tweedieverse's fit. Never raises: a failure returns list(table = NULL, error = <reason>).
.tweedie_bound_p <- c(1.01, 1.99)
.tweedie_glmmTMB <- function(x, base_model) {
  fail <- function(reason) list(table = NULL, error = reason)
  if (!requireNamespace("glmmTMB", quietly = TRUE)) return(fail("glmmTMB is not installed"))
  if (utils::packageVersion("glmmTMB") < "1.1.5") {
    return(fail("glmmTMB >= 1.1.5 is needed (it names the Tweedie power 'psi')"))
  }
  if (!is.function(get0("median_comparison_tweedie", envir = asNamespace("Tweedieverse"), inherits = FALSE))) {
    return(fail(paste0("Tweedieverse ", utils::packageVersion("Tweedieverse"), " has no median_comparison_tweedie()")))
  }
  feats <- t(x$counts)                                            # samples x features
  feats <- feats[, colSums(feats > 0) > 0, drop = FALSE]          # Tweedieverse's filters at the thresholds
  feats <- feats[, apply(feats, 2, stats::sd) > 0, drop = FALSE]  # FALAPhyl passes (abd, prev, var = 0)
  if (ncol(feats) == 0) return(fail("no feature varies across samples"))
  md <- data.frame(predictor = as.character(x$meta$predictor),
                   offset = rowSums(feats))                       # Tweedieverse's default offset
  if (x$paired) md$paired <- x$meta$paired
  fml <- if (x$paired) expr ~ predictor + offset(log(offset)) + (1 | paired) else expr ~ predictor + offset(log(offset))
  probe <- tryCatch(glmmTMB::fitTMB(glmmTMB::glmmTMB(fml, data = cbind(expr = feats[, 1], md),
                                                     family = glmmTMB::tweedie(link = "log"), doFit = FALSE),
                                    doOptim = FALSE), error = function(e) e)
  if (inherits(probe, "error")) return(fail(paste("glmmTMB could not set up the model:", conditionMessage(probe))))
  if (sum(names(probe$par) == "psi") != 1) {
    return(fail(paste0("glmmTMB ", utils::packageVersion("glmmTMB"), " has no Tweedie power parameter named 'psi'")))
  }
  fit_one <- function(dat, zi) {
    tryCatch({
      fam <- glmmTMB::tweedie(link = "log")
      obj <- glmmTMB::fitTMB(glmmTMB::glmmTMB(fml, data = dat, family = fam, ziformula = zi, doFit = FALSE),
                             doOptim = FALSE)
      is_psi <- names(obj$par) == "psi"                           # power = 1 + plogis(psi)
      ctrl <- glmmTMB::glmmTMBControl(optArgs = list(
        lower = ifelse(is_psi, stats::qlogis(.tweedie_bound_p[1] - 1), -Inf),
        upper = ifelse(is_psi, stats::qlogis(.tweedie_bound_p[2] - 1), Inf)))
      suppressWarnings(glmmTMB::glmmTMB(fml, data = dat, family = fam, ziformula = zi, control = ctrl))
    }, error = function(e) NULL)
  }
  # The fit with zero inflation, for ZICP and ZSCP. A feature can have none (a share of extra zeros below 1e-4): its zeros
  # are no more than the model expects, or it has no zeros. The parameter then runs to minus infinity, and the fit can have
  # no standard error, so no p-value. Such a feature is fitted without zero inflation, which is the same model.
  fit_zi <- function(dat) {
    if (all(dat$expr > 0)) return(fit_one(dat, ~0))
    fit <- fit_one(dat, ~1)
    if (!is.null(fit) && isTRUE(stats::plogis(glmmTMB::fixef(fit)$zi[[1]]) < 1e-4)) fit_one(dat, ~0) else fit
  }
  rows <- lapply(colnames(feats), function(j) {
    dat <- cbind(expr = feats[, j], md)
    fit <- switch(base_model,
      CPLM = fit_one(dat, ~0),
      ZICP = fit_zi(dat),
      ZSCP = if (mean(dat$expr == 0) <= 0.3) fit_one(dat, ~0) else fit_zi(dat),
      ZACP = {
        a <- fit_one(dat, ~0); b <- fit_one(dat, ~1)
        # as Tweedieverse: a failed fit loses, else which.min(BIC), so an NA BIC loses too
        w <- if (is.null(a) || is.null(b)) integer(0) else which.min(c(stats::BIC(a), stats::BIC(b)))
        if (is.null(a) || (length(w) == 1 && w == 2)) b else a
      })
    if (is.null(fit)) return(NULL)
    cf <- tryCatch(suppressWarnings(coef(summary(fit))$cond), error = function(e) NULL)
    if (is.null(cf)) return(NULL)
    cf <- cf[startsWith(rownames(cf), "predictor"), , drop = FALSE]
    data.frame(feature = j, metadata = "predictor", value = sub("^predictor", "", rownames(cf)),
               coef = cf[, 1], stderr = cf[, 2], pval = cf[, 4], stringsAsFactors = FALSE)
  })
  tab <- do.call(rbind, rows)
  if (is.null(tab)) return(fail(paste("the", if (x$paired) "mixed model" else "model", "failed for every feature")))
  tab$qval <- stats::p.adjust(tab$pval, method = "BH")
  tab <- tab[!is.na(tab$qval), , drop = FALSE]
  if (nrow(tab) == 0) return(fail("no feature gave a p-value"))
  left_out <- x$features[x$safe %in% setdiff(colnames(feats), tab$feature)]   # .da_result() gives them p = 1
  if (length(left_out)) {
    message("WARNING: ", base_model, ": ", length(left_out), " of ", ncol(feats), " taxa not tested (p = 1), because their glmmTMB fit failed or has no standard error: ",
            paste(utils::head(left_out, 10), collapse = ", "), if (length(left_out) > 10) paste(" and", length(left_out) - 10, "more"))
  }
  tab <- tab[order(tab$qval), , drop = FALSE]
  mc <- tryCatch(Tweedieverse::median_comparison_tweedie(
    data.frame(taxon = tab$feature, metadata = tab$metadata, effect_size = tab$coef, stderr = tab$stderr,
               pval = tab$pval, qval = tab$qval),
    p_cutoff = 0.95, subtract_median = FALSE, n_sims = 10000, median_threshold = 0), error = function(e) e)
  if (inherits(mc, "error")) return(fail(paste("Tweedieverse's median comparison failed:", conditionMessage(mc))))
  if (!is.data.frame(mc) || nrow(mc) != nrow(tab) || !all(c("coef_median", "pval_median") %in% names(mc)) ||
      !identical(as.character(mc$taxon), as.character(tab$feature))) {
    return(fail("Tweedieverse's median comparison did not return coef_median and pval_median for each feature in order"))
  }
  tab$coef <- mc$coef_median
  tab$pval <- mc$pval_median
  tab$qval <- stats::p.adjust(tab$pval, method = "BH")
  list(table = tab[order(tab$qval), , drop = FALSE], error = NULL)
}

.da_tweedie <- function(base_model) {
  function(count_table, predictor, paired = NULL, covars = NULL) {
    x <- .da_prep(count_table, predictor, paired)
    predictor_df <- data.frame(metadata = as.character(x$meta$predictor), row.names = rownames(x$meta))
    # One Tweedieverse run in a fresh temp folder. Returns list(table, error): table is NULL when the
    # run failed, and error is then a non-empty reason.
    run_once <- function(metadata) {
      output_dir <- tempfile(paste0("tweedieverse_", base_model, "_"))
      dir.create(output_dir, recursive = TRUE)
      on.exit(unlink(output_dir, recursive = TRUE), add = TRUE)
      args <- list(input_features = as.data.frame(x$counts), input_metadata = metadata,
                   output = output_dir, base_model = base_model,
                   abd_threshold = 0, prev_threshold = 0.0, var_threshold = 0, entropy_threshold = 0)
      err <- NULL
      tryCatch(do.call(Tweedieverse::Tweedieverse, args),
               error = function(e) err <<- conditionMessage(e))
      if (!is.null(err) && !nzchar(trimws(err))) err <- "no error message (see Tweedieverse log above)"
      fail <- function(reason) list(table = NULL, error = reason)
      # A problem with all_results.tsv; an error Tweedieverse also raised is added to the reason.
      fail_results <- function(reason) fail(if (is.null(err)) reason else paste0(reason, "; it also raised: ", err))
      results_file <- file.path(output_dir, "all_results.tsv")
      if (!file.exists(results_file)) return(fail(if (is.null(err)) "no all_results.tsv was written" else err))
      tab <- tryCatch(utils::read.delim(results_file, quote = "", check.names = FALSE, stringsAsFactors = FALSE),
                      error = function(e) e)
      if (inherits(tab, "error")) return(fail_results(paste("could not read all_results.tsv:", conditionMessage(tab))))
      if (!all(c("feature", "pval") %in% colnames(tab))) {
        return(fail_results("all_results.tsv has an unexpected structure (no feature and pval columns)"))
      }
      if (nrow(tab) == 0) return(fail_results("Tweedieverse returned no results (every feature failed)"))
      list(table = tab, error = err)
    }
    run_glmmTMB <- function(x) tryCatch(.tweedie_glmmTMB(x, base_model),   # an unforeseen error is a failure with a reason too
                                        error = function(e) list(table = NULL, error = paste0("unexpected error: ",
                                          if (nzchar(trimws(conditionMessage(e)))) conditionMessage(e) else "no error message")))
    fitter <- if (base_model == "CPLM") "Tweedieverse" else "glmmTMB"     # of the fit without pairs
    run_unpaired <- function() {
      if (fitter == "Tweedieverse") return(run_once(predictor_df))
      x$paired <- FALSE
      run_glmmTMB(x)
    }
    label <- base_model
    paired_error <- NULL
    if (x$paired) {
      print(paste("Running", base_model, "with the subject as random effect (glmmTMB)"))
      run <- run_glmmTMB(x)
      if (is.null(run$table)) {
        paired_error <- run$error
        message("WARNING: the paired ", base_model, " fit (glmmTMB, subject as random effect) failed (",
                paired_error, "); refitting with ", fitter, " without the random effect. Method is labelled '",
                base_model, " (unpaired fallback)'.")
        label <- paste0(base_model, " (unpaired fallback)")
        run <- run_unpaired()
      }
    } else {
      print(paste("Running", fitter, base_model))
      if (fitter == "glmmTMB") label <- paste0(base_model, " (glmmTMB)")
      run <- run_unpaired()
    }
    if (is.null(run$table)) {
      stop(fitter, " ", base_model, " failed: ", run$error,
           if (!is.null(paired_error)) paste0(" (the paired fit had failed first: ", paired_error, ")"),
           call. = FALSE)
    }
    myTable <- run$table
    # all_results.tsv is ordered by q-value; the first row per feature is kept
    myTable <- myTable[!duplicated(myTable$feature), ]
    lfc <- if ("coef" %in% colnames(myTable)) myTable$coef else NULL
    if (!is.null(lfc) && x$nlev == 2 && "value" %in% colnames(myTable))   # the level of each coefficient: Tweedieverse and glmmTMB
      lfc <- ifelse(myTable$value == levels(x$meta$predictor)[1], -lfc, lfc)   # sort the text themselves (Task 11e)
    out <- .da_result(x, myTable$feature, myTable$pval, NULL, lfc, label)
    # features without a result stay at pval = 1; FDR over all features as before
    out$pval.adj <- p.adjust(out$pval, method = "fdr")
    out
  }
}

falaphyl_custom_methods <- list(
  abc2 = .da_abc2,
  abc2r = .abc2_method(TRUE),
  lin  = .da_lin,
  ma3a = .da_maaslin3("abundance"),
  ma3p = .da_maaslin3("prevalence"),
  zic  = .da_zic,
  adxs = .da_adxs,
  CPLM = .da_tweedie("CPLM"),
  ZICP = .da_tweedie("ZICP"),
  ZSCP = .da_tweedie("ZSCP"),
  ZACP = .da_tweedie("ZACP")
)

# Tweedieverse codes work on relative abundances; the others on counts.
.custom_input <- function(df, code) {
  if (code %in% .tweedie_codes) {
    print("Creating relative abundances of the samples.")
    return(apply(df, 2, function(x) x / sum(x)))
  }
  df
}

# The method of a code; abc2 and abc2r with the settings of config key abc2 (options: abc2_options()).
.custom_fun <- function(code, options = NULL, spikein = FALSE) {
  if (code %in% c("abc2", "abc2r")) return(.abc2_method(code == "abc2r", options, spikein))
  falaphyl_custom_methods[[code]]
}

# Run one custom method on the real data (the "diff" output table). abc2 and abc2r add their columns after the five
# DAtest columns (se, W, q, diff, passed_ss, diff_robust, structural_zero, note). The last column, ordering, says which of
# the two groups has more of the taxon, as DAtest's own tables do ("B>A"): the sign of logFC, NA without one. A logFC below
# 1e-8 is rounding noise and has no direction: ma3p gives about 1e-15 when as many samples of both groups have the taxon.
run_custom_DA <- function(df, vec, code, paired = NULL, covars = NULL, options = NULL) {
  check_da_method(code)
  if (!code %in% names(falaphyl_custom_methods)) stop("Unknown custom DA method: ", code, call. = FALSE)
  print(paste0("Running ", code))
  res <- .custom_fun(code, options)(.custom_input(df, code), vec, paired, covars)
  if (!all(c("pval", "Feature", "Method") %in% colnames(res))) {
    stop("The following columns has to be present in output: pval, Feature and Method")
  }
  for (l in attr(res, "notes")) message(l)
  attr(res, "notes") <- NULL
  details <- attr(res, "details")
  if (!is.null(details)) { attr(res, "details") <- NULL; res <- cbind(res, details) }
  lv <- levels(droplevels(as.factor(vec)))
  if (length(lv) == 2) {
    if (isTRUE(options$turn)) lv <- rev(lv)   # abc2_job(): the signs are turned to the level that reference_levels names
    res$ordering <- NA_character_
    res$ordering[which(res$logFC > 1e-8)] <- paste0(lv[2], ">", lv[1])
    res$ordering[which(res$logFC < -1e-8)] <- paste0(lv[1], ">", lv[2])
  }
  res
}

# Spike-in evaluation of one custom method with DAtest::testDA (the effect-size output table).
# The table is DAtest's own testDA()$table (Method, AUC, FPR, FDR, Power, Run), computed exactly as
# for the built-in methods: pROC AUC on raw p-values, FPR as the share of non-spiked features with
# raw p <= 0.05, FDR and Power at pval.adj <= 0.1, where pval.adj is the BH adjustment DA.zzz applies
# to every zzz method.
#
# kru runs alongside the custom method. testDA() skips its pruneTests() step when "zzz" is among the
# tests, so kru stays even for a two-level predictor (every pairwise comparison FALAPhyl makes).
# DAtest turns an error in one run of one test into a NULL result and drops it, but a run with no
# surviving test at all makes testDA itself abort ("task N failed - non-numeric argument to binary
# operator"). With kru present, a run where the custom method failed simply has no row for it. The kru
# rows are then removed, so the output holds only the custom method. Each failure is reported on
# stderr with the method's own error, since DAtest discards it.
#
# cores = 1 is required, so never pass a `cores` argument through. It keeps every call of the method
# in this R process, where the wrapper's `<<-` updates land: the failure reports, and `labels`, the
# method's own Method labels, which decide the rows that are kept. Under a parallel backend those
# updates would happen in the workers: failures would go unreported, `labels` would stay empty, and
# every row would be dropped (the method would then be left out with "failed in all 0 spike-in runs").
run_custom_testDA <- function(df, vec, code, effectSize, paired = NULL, R = 20, covars = NULL, options = NULL) {
  check_da_method(code)
  if (!code %in% names(falaphyl_custom_methods)) stop("Unknown custom DA method: ", code, call. = FALSE)
  fun <- .custom_fun(code, options, spikein = TRUE)
  calls <- 0
  errors <- character()
  labels <- character()
  logged <- function(count_table, predictor, paired = NULL, covars = NULL) {
    calls <<- calls + 1
    tryCatch({
      r <- fun(count_table, predictor, paired, covars)
      if (!all(c("pval", "Feature", "Method") %in% colnames(r))) {
        stop("output lacks the pval, Feature and Method columns")
      }
      labels <<- union(labels, as.character(r$Method[1]))
      r
    }, error = function(e) {
      msg <- .error_text(e)
      errors <<- c(errors, msg)
      # leading newline: DAtest's progress bar leaves the cursor mid-line
      message("\nWARNING: ", code, " failed in spike-in run ", calls, " (", msg, "); DAtest drops this run.")
      stop(e)
    })
  }
  res <- DAtest::testDA(data = .custom_input(df, code), predictor = vec, paired = paired, covars = covars,
                        tests = c("kru", "zzz"), args = list(zzz = list(FUN = logged)),
                        relative = !(code %in% .tweedie_codes), cores = 1, effectSize = effectSize, R = R)
  # The method's rows are told apart from kru's by their Method label alone
  if (.kru_label %in% labels) {
    stop(code, " labels its results '", .kru_label, "', which is DAtest's own label for kru (run alongside it), ",
         "so its rows can't be told apart from kru's. Give the method another Method label.", call. = FALSE)
  }
  tab <- as.data.frame(res$table)
  tab <- tab[tab$Method %in% labels, , drop = FALSE]
  if (nrow(tab) == 0) {
    fault <- errors[.machine_fault(errors)]   # in any of the runs: the job is tried again
    stop_unscored(code, " failed in all ", calls, " spike-in runs; ", if (!length(fault)) "first ", "error: ", c(fault, errors, "unknown (no error was caught)")[1])
  }
  if (effectSize == 1) tab$Power <- 0   # see run_datest_testDA()
  if (length(errors)) {
    message("WARNING: ", code, " failed in ", length(errors), " of ", calls,
            " spike-in runs; the table has ", nrow(tab), " runs.")
  }
  rownames(tab) <- NULL
  tab
}

# Spike-in evaluation of one of DAtest's own methods: the list that testDA() gives, its table and results with this method only.
# The numbers are those of testDA(df, vec, paired, tests = code, effectSize, R, cores = 1). Three things differ:
#  - testDA() stops when a run has no method that works ("task 7 failed"), so a method that runs alone may not fail in a single
#    run. A companion runs beside it, which gives every taxon p = 1 and draws no random numbers; its rows are taken out again.
#  - DAtest does not show the errors of its methods. A copy of testDA() finds the method in an environment of its own, where a
#    wrapper sends each error to the log. testDA() then drops the run, as it does for every method.
#  - With the effect size 1 nothing is spiked, so there is nothing to find. testDA() gives the first method of a run the power 0 and
#    the others none, which takes away their scores. Here every method has the power 0.
# cores = 1 is required, as in run_custom_testDA().
# erq2, ere2 and ds2x normalize the samples with the taxa that every sample has. Without such a taxon they stop ("offsets must be
# finite values", "every gene contains at least one zero").
.needs_full_taxon <- c("ds2x", "ere2", "erq2")
run_datest_testDA <- function(df, vec, code, effectSize, paired = NULL, R = 20) {
  check_da_method(code)
  ns <- asNamespace("DAtest")
  fun <- paste0("DA.", code)
  # DAtest's own list of its methods. mva has to be asked for, and DA.anova, DA.zzz and the like are no methods
  if (!code %in% c(eval(formals(DAtest::testDA)$tests), "mva")) stop("'", code, "' is not a method code of DAtest.", call. = FALSE)
  # testDA() leaves out the codes that do not suit the design, the table or the installed packages, but not with a companion
  suits <- function(zeros) length(get("pruneTests", envir = ns)(code, vec, paired, NULL, TRUE, FALSE, zeros)) > 0
  m <- as.matrix(df)
  if (!suits(any(m[rowSums(m) > 0, ] == 0))) {
    if (suits(TRUE)) stop_unscored(code, " needs a table with zeros, and this one has none")
    stop("No tests to run! DAtest does not score ", code, " on this comparison, or its R package is not installed.", call. = FALSE)
  }
  if (code == "sam") da_repair_sam()
  calls <- 0
  errors <- character()
  gaps <- logical()   # for each run that failed: TRUE when its table has no taxon that every sample has
  env <- new.env(parent = ns)
  env[[fun]] <- function(...) {
    calls <<- calls + 1
    tryCatch(get(fun, envir = ns)(...), error = function(e) {
      msg <- .error_text(e)
      errors <<- c(errors, msg)
      gaps <<- c(gaps, !any(rowSums(..1 == 0) == 0))
      message("\nWARNING: ", code, " failed in spike-in run ", calls, " (", msg, "); DAtest drops this run.")
      stop(e)
    })
  }
  companion <- "companion of the method"
  always <- function(count_table, predictor, paired = NULL, covars = NULL) data.frame(Feature = rownames(count_table), pval = 1, Method = companion, stringsAsFactors = FALSE)
  spike <- DAtest::testDA
  environment(spike) <- env
  res <- spike(df, predictor = vec, paired = paired, tests = c(code, "zzz"), args = list(zzz = list(FUN = always)),
               cores = 1, effectSize = effectSize, R = R)
  fault <- errors[.machine_fault(errors)]
  if (length(fault)) stop(code, " failed in ", length(errors), " of ", calls, " spike-in runs: ", fault[1], call. = FALSE)
  tab <- as.data.frame(res$table)
  tab <- tab[tab$Method != companion, , drop = FALSE]
  if (!nrow(tab)) {
    if (code %in% .needs_full_taxon && length(gaps) && all(gaps)) stop_unscored(code, " needs at least one taxon that every sample has, and the spike-in tables have none")
    stop_unscored(code, " failed in all ", calls, " spike-in runs; first error: ", if (length(errors)) errors[1] else "unknown (no error was caught)")
  }
  if (effectSize == 1) tab$Power <- 0
  worked <- length(unique(tab$Run))
  if (worked < calls) message("WARNING: ", code, " failed in ", calls - worked, " of ", calls, " spike-in runs; the table has ", worked, " runs.")
  rownames(tab) <- NULL
  res$table <- tab
  res$results <- lapply(res$results, function(r) r[names(r) != "zzz"])
  res
}
