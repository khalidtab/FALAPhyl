# ANCOM-BC2 (Task 12): the one door of the ancombc2 module and of abc2 to the shared formula validator,
# validate_formula() in model_utils.R. Base R only. Sourced after model_utils.R by ancombc2_fit.R and ancombc2_check.R,
# and, for the codes abc2 and abc2r only, by DA_test.R, DA_effectsize.R, DApair_test.R and DApair_effectsize.R.
#
# abc2_formula(rhs, map, consumer, where, refs) gives the module and abc2 the validator's result in the shape they use:
#   vars       every mapping-file column the formula uses
#   keep       TRUE for the complete cases over vars (one per row of map)
#   header     the "# n = ..." line
#   intercept  FALSE when the formula removes the intercept; removed: the tokens that remove it
#   offsets    each offset() term as written
#   bars       one list(text, lhs, group, double, lhs_vars, group_vars) per random-effect term
#   fixed      the fixed part as text ("" when there is none)
#   terms      data.frame(label, order, vars) in R's order; vars are the columns a term uses, joined by commas
#   mm         model.matrix() of the fixed part on map[keep, ] (nothing centred), R's column names, with its "assign" attribute
#   notes      the validator's NOTE lines
#   references the listed columns (refs) whose levels the model takes with the key's level first, and that level
# consumer is "ancombc2_fix" (fix_formula), "ancombc2_rand" (rand_formula) or "abc2_covariates" (abc2's covariates);
# where ends every refusal: " (<where>)." The validator's refusals pass through unchanged. '.' is refused here, before
# the validator sees it, whatever the validator does with it. refs: config key reference_levels (reference_levels_arg())
# for the formula's columns; the validator gives each text column the formula uses the levels of README "Model formulas",
# with the key's level first for a listed column (Task 11e), and a column that is already a factor keeps its levels (the
# module orders the group itself; abc2's group is DAtest's predictor, which DA_test.R and DApair_test.R order).
#
# If the validator names its consumers or its result's parts differently, this file is where that is adapted (the
# consumer names in ABC2_CONSUMERS, the parts below); nothing else in Task 12 calls validate_formula().
#
# abc2_dof_by_name() (at the end) is the module's and abc2's other shared piece: the repair of the degrees of freedom of
# ANCOMBC's mixed models.
ABC2_CONSUMERS <- c(ancombc2_fix = "ancombc2_fix", ancombc2_rand = "ancombc2_rand", abc2_covariates = "abc2_covariates")

# The tokens that removed the intercept, for a refusal: "'0' removes", or "'0' and '- 1' remove" (a leading "+ " dropped)
abc2_removed <- function(v) paste0("'", paste(sub("^\\+\\s*", "", trimws(v$removed)), collapse = "' and '"), "'", if (length(v$removed) > 1) " remove" else " removes")

abc2_formula <- function(rhs, map, consumer, where, refs = character()) {
  e <- if (is.character(rhs) && length(rhs) == 1 && !is.na(rhs)) tryCatch(str2lang(rhs), error = function(err) NULL) else NULL
  if (!is.null(e) && "." %in% all.vars(e))
    stop("'.' stands for every other column of the mapping file, which also holds sample IDs and free text; ",
         "list the columns instead (", where, ").", call. = FALSE)
  v <- validate_formula(rhs, map, ABC2_CONSUMERS[[consumer]], where, refs = refs)
  need <- c("vars", "keep", "header", "intercept", "removed", "offsets", "bars", "fixed", "terms", "mm", "notes", "references")
  miss <- setdiff(need, names(v))
  if (length(miss)) stop("validate_formula() in model_utils.R gave no ", paste(miss, collapse = ", "),
                         "; abc2_formula() in ancombc2_formula.R must adapt its result (", where, ").", call. = FALSE)
  v <- v[need]
  if (is.null(v$offsets)) v$offsets <- character()
  if (is.null(v$notes)) v$notes <- character()
  if (is.null(v$bars)) v$bars <- list()
  v$terms <- as.data.frame(v$terms, stringsAsFactors = FALSE)
  if (!all(c("label", "vars") %in% names(v$terms)))
    stop("validate_formula() in model_utils.R gave terms without label and vars; abc2_formula() in ancombc2_formula.R ",
         "must adapt its result (", where, ").", call. = FALSE)
  if (is.list(v$terms$vars)) v$terms$vars <- vapply(v$terms$vars, paste, "", collapse = ",")
  if (is.null(v$terms$order)) {          # R's term order: 2 for a:b (an I(a:b) is order 1)
    tt <- if (nzchar(v$fixed)) stats::terms(stats::as.formula(paste("~", v$fixed))) else NULL
    v$terms$order <- if (is.null(tt)) rep(1L, nrow(v$terms)) else attr(tt, "order")[match(v$terms$label, attr(tt, "term.labels"))]
  }
  if (!is.null(v$mm) && is.null(attr(v$mm, "assign")))
    stop("validate_formula() in model_utils.R gave a model matrix without its assign attribute; abc2_formula() in ",
         "ancombc2_formula.R must adapt its result (", where, ").", call. = FALSE)
  v
}

# ANCOMBC (2.12.1 to 2.16.0) gives the fixed effects of each taxon's mixed model their degrees of freedom by position:
# .iter_remle rbinds the df column of each taxon's lmerTest summary ('dof = do.call("rbind", dof)'). When lmer leaves out
# a column (one that its QR pivots out on the taxon's non-zero samples, or a level absent from them), that taxon's row is
# shorter, rbind recycles it (R warns "number of columns of result is not a multiple of vector length"), and every
# coefficient after the column left out gets the degrees of freedom of another one, the last that of the intercept.
# abc2_dof_by_name() switches on a repair (trace() of .iter_remle): just before that rbind, each taxon's degrees of
# freedom are placed by coefficient name, so every test that uses them (the coefficients' p, the pairwise and
# Dunnett-type tests, and the refits of the sensitivity analysis) uses each coefficient's own. A column lmer left out gets
# 999, the value ANCOMBC itself gives a taxon that lmer cannot fit: such a column cannot be estimated (the module and
# abc2 set it to NA), its W is 0 and so its p is 1 with any value, and NA would make rt() warn "NAs produced" in the
# Dunnett-type test. Returns a function that switches the repair off (once) and returns how many times it ran. Stops if
# ANCOMBC no longer has that rbind.
abc2_dof_by_name <- function() {
  ns <- asNamespace("ANCOMBC")
  target <- str2lang('dof = do.call("rbind", dof)')
  find <- function(e, path) {
    if (identical(e, target)) return(list(path))
    if (!is.call(e)) return(list())
    do.call(c, c(list(list()), lapply(seq_along(e)[-1], function(i) find(e[[i]], c(path, i)))))
  }
  at <- find(body(get(".iter_remle", envir = ns)), integer())
  if (length(at) != 1)
    stop("ANCOMBC ", utils::packageVersion("ANCOMBC"), " no longer builds the degrees of freedom of its mixed models with ",
         "'dof = do.call(\"rbind\", dof)' in .iter_remle, so FALAPhyl cannot place them by coefficient name; ",
         "abc2_dof_by_name() in ancombc2_formula.R must be updated.", call. = FALSE)
  runs <- 0L
  by_name <- function(dof, fix_eff) {
    runs <<- runs + 1L
    lapply(dof, function(d) {
      if (is.null(names(d))) return(d)               # rep(999, ...): a taxon lmer could not fit
      o <- rep(999, length(fix_eff))
      j <- match(names(d), fix_eff)
      o[j[!is.na(j)]] <- d[!is.na(j)]
      o
    })
  }
  invisible(suppressMessages(trace(".iter_remle", where = ns, at = at, print = FALSE,
                                   tracer = substitute(dof <- BY_NAME(dof, fix_eff), list(BY_NAME = by_name)))))
  on <- TRUE
  function() {
    if (on) invisible(suppressMessages(untrace(".iter_remle", where = ns)))
    on <<- FALSE
    runs
  }
}
