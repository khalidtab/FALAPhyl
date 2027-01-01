# Task 11d: the shared formula validator in workflow/scripts/model_utils.R (parse_formula(), validate_formula(), the
# vegan helpers), without running any analysis. Part 0 is Task 12's contract: its adapter abc2_formula()
# (workflow/scripts/ancombc2_formula.R, sourced) and a copy of its part 0 (tests/test_ancombc2.R, which checks that the
# copy is identical), so that a change of the validator that breaks Task 12 fails here.
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))
mu <- file.path(root, "workflow", "scripts", "model_utils.R")
source(mu)
map <- read_mapping(file.path(root, "tests", "data", "test.txt"))
err_of <- function(expr) tryCatch({ expr; "" }, error = function(e) conditionMessage(e))

# ---- Task 12's adapter (Task 12's file) -------------------------------------------------------------------------
source(file.path(root, "workflow", "scripts", "ancombc2_formula.R"))

# ---- Task 12 part 0, a copy of tests/test_ancombc2.R part 0 ------------------------------------------------------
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

# ---- 1. refusals: each names what is wrong and ends in " (<where>)." -----------------------------------------------------
refuse <- function(rhs, consumer, text, m = map) {
  e <- err_of(validate_formula(rhs, m, consumer, "W"))
  expect(grepl(text, e, fixed = TRUE) && endsWith(e, " (W)."), sprintf("1: %s (%s) must stop with \"%s\"; got: %s", rhs, consumer, text, e))
}
refuse("condition + .", "adonis2", "'.' would stand for every other column of the mapping file, sample IDs, colours and free text included, which no model can use. List the columns instead, e.g. `")
refuse("condition + 2", "alpha", "The number 2 cannot be a term of a formula; only 1 (keep the intercept) and 0 or - 1 (remove it) can")
refuse("condition + s(age)", "alpha", "s(age) is a smooth term of mgcv, which lm and lmer cannot fit; use a spline basis such as splines::ns(age, 3), or poly(age, 2)")
refuse("condition + offset(age)", "adonis2", "offset(age) has no effect in adonis2, dbRDA, RDA or CCA (vegan ignores offsets); remove it from the formula")
refuse("condition + offset(age)", "maaslin3", "offset(age) cannot be used in a clinical_association formula: MaAsLin 3 adds the same offset to its abundance model (log2 scale) and its prevalence model (log-odds scale)")
refuse("condition + (1 | subject_ID)", "dbrda", "'(1 | subject_ID)' is a random effect (lme4 syntax), which adonis2 and the constrained ordinations cannot fit. For repeated measures set blocks: subject_ID instead")
# (fix round 3) blocks takes one mapping column: the hint names the grouping only when it is one, as the parse-time scan
# does (test_beta_models.R, section 10), and gives a backticked column as it is written under blocks
blocks_one <- "For repeated measures set blocks instead, which takes one mapping column: e.g. a column that combines subject_ID and batch, made in the mapping file"
refuse("condition + (1 | subject_ID + batch)", "adonis2", paste0("'(1 | subject_ID + batch)' is a random effect (lme4 syntax), which adonis2 and the constrained ordinations cannot fit. ", blocks_one, " (W)."))
refuse("condition + 1 | subject_ID:batch", "dbrda", paste0("'condition + 1 | subject_ID:batch' is a random effect (lme4 syntax), which adonis2 and the constrained ordinations cannot fit. ", blocks_one,
                                                           "; for the logical 'or' of two conditions write I(condition + 1 | subject_ID:batch) (W)."))
refuse("condition + log(1 + (1 | factor(visit)))", "cca", paste("'(1 | factor(visit))' is a random effect (lme4 syntax), which adonis2 and the constrained ordinations cannot fit.",
                                                                 "For repeated measures set blocks instead, which takes one mapping column: e.g. a column made from visit in the mapping file (W)."))
m_sp <- map; names(m_sp)[names(m_sp) == "subject_ID"] <- "subject ID"
refuse("condition + (1 | `subject ID`)", "rda", "For repeated measures set blocks: subject ID instead (W).", m = m_sp)
refuse("condition + strata(subject_ID)", "alpha", "strata(subject_ID) has no single meaning in lm or lmer: for a random intercept write (1 | subject_ID); for a test within each subject_ID (fixed subject_ID effects) add subject_ID as a term")
refuse("condition + cluster(subject_ID)", "alpha", "cluster(subject_ID) asks for cluster-robust standard errors, which lm and lmer do not give; for repeated measures write (1 | subject_ID)")
refuse("condition + foo(age)", "adonis2", "foo() cannot be used in a model formula: only functions of base R, stats and splines can")
refuse("condition + eval(age)", "adonis2", "eval() cannot be used in a model formula: it does more than compute a value from the columns")
refuse("condition + pi", "alpha", "pi is a constant of base R, not a column of the mapping file, so it cannot be a term of its own; use it inside I(), e.g. I(2 * pi * x)")
refuse("condition + nosuch", "maaslin3", "Column 'nosuch' is not in the mapping file")
refuse("condition * Condition(age)", "adonis2", "Condition() must be a term of its own (added with +), not part of 'condition * Condition(age)'")
refuse("condition + I(Condition(age))", "adonis2", "Condition() cannot be used in a model formula: only functions of base R, stats and splines can")
refuse("condition + log(1 + (1 | subject_ID))", "alpha", "The random effect '(1 | subject_ID)' must be a term of its own (added with +), not part of 'log(1 + (1 | subject_ID))'")
refuse("group(age)", "maaslin3", "group(age) needs a categorical column (text, TRUE/FALSE or factor); 'age' is numeric. Write group(factor(age)) to treat its values as levels")
refuse("age - 1", "maaslin3", "'- 1' removes the intercept, and MaAsLin 3 cannot fit a model without one: every feature would come back 'rank deficient'. Remove '- 1' from the formula")
refuse("strata(subject_ID) + strata(batch)", "maaslin3", "MaAsLin 3 takes one strata() term at most, and none next to random effects")
refuse("condition + (1 | subject_ID) + (1 | subject_ID)", "alpha", "'(1 | subject_ID)' is given twice, which splits the variance of subject_ID between two random intercepts arbitrarily; keep one")
refuse("condition + (1 | subject_ID/smoking)", "alpha", "'(1 | subject_ID/smoking)' gives random intercepts to subject_ID and subject_ID:smoking, which group the samples alike")
held <- "The random effect '(1 | %1$s)' cannot be estimated: the fixed terms already hold every difference between the levels of %1$s (through %2$s). %3$s (W)."
for (x in list(c("condition + subject_ID + (1 | subject_ID)", "subject_ID", "subject_ID", "Remove subject_ID from the fixed terms, or remove the random effect"), c("condition + factor(visit) + (1 | visit)", "visit", "condition, factor(visit)", "Remove visit from the fixed terms, or remove the random effect"),
               c("condition + (1 | condition_color)", "condition_color", "condition", "Remove the random effect"))) refuse(x[1], "alpha", sprintf(held, x[2], x[3], x[4]))   # it names no term that is not there
refuse("condition + (1 | neg_control)", "alpha", "The random effect '(1 | neg_control)' cannot be estimated: neg_control has only one level ('no') among the 60 samples used")
refuse("condition + neg_control", "adonis2", "Column 'neg_control' has only one level ('no') among the 60 samples used, so it cannot be a model term")
for (consumer in c("alpha", "maaslin3")) {   # in a random slope too: R would stop with 'contrasts can be applied only to factors with 2 or more levels'
  refuse("condition + (neg_control | subject_ID)", consumer, "Column 'neg_control' has only one level ('no') among the 60 samples used, so it cannot be a model term")
  refuse("condition + (0 + single | subject_ID)", consumer, "Column 'single' has only one level ('TRUE') among the 60 samples used, so it cannot be a model term", m = transform(map, single = TRUE))
}
refuse("condition + log(age - 40)", "alpha", "'log(age - 40)' (column 'age') is not a finite number for")
refuse("condition + Condition(age)", "ancombc2_fix", "Condition(age) is vegan's partial-model term")
refuse("`\\x6cog`(age) + condition", "adonis2", "`\\x6cog`(...) names a function with an escape; write the function's name without escapes, e.g. log(age)")
refuse("\"\\x6cog\"(age) + condition", "maaslin3", "names a function with an escape")
e <- err_of(v <- validate_formula("(condition + smoking)^1", map, "adonis2", "W"))   # the exponent is not an intercept token: R's own reading
expect(if (nzchar(e)) startsWith(e, "The formula '(condition + smoking)^1' is not a valid model formula: invalid power in formula") else identical(v$terms$label, c("condition", "smoking")),
       paste("1: (a + b)^1 is read as R reads it:", e))
refuse("condition + Error(subject_ID/visit)", "alpha", "Error(subject_ID/visit) must hold one column of the mapping file; with one sample per subject_ID and visit, write Error(subject_ID), which is the same model")
refuse("probing_depth + (0 + dummy(smoking, \"yes\") | subject_ID)", "alpha", "dummy() cannot be used in a model formula: only functions of base R, stats and splines can; for the same 0/1 column write as.numeric(smoking == \"yes\")")
for (g in c("'subject_ID'", "smoking:'subject_ID'", "smoking:'patient no'")) refuse(sprintf("condition + (1 | %s)", g), "alpha", "gives 1 value for the 60 samples used; a grouping must give one label per sample")   # in quotes it is a text, not a column
refuse("condition + (1 | subject_ID + batch)", "alpha", "'(1 | subject_ID + batch)' groups the samples by 'subject_ID + batch', which is not a grouping; for a random effect of each, write (1 | subject_ID) + (1 | batch)")
refuse("condition + age + Condition(age)", "alpha", "age is both a term of the formula and inside Condition(); write it once: as a term to test it, or inside Condition() to adjust for it without a test")
refuse("condition * age + Condition(age)", "maaslin3", "age is both a term of the formula and inside Condition()")
refuse("condition + Condition(1)", "alpha", "Condition(1) holds no column; write the covariates inside it, e.g. Condition(age)")
refuse("condition + Condition(age, smoking)", "dbrda", "Condition(age, smoking) must hold one expression of columns, e.g. Condition(age + smoking)")
refuse("condition + Condition(age:(0 + smoking))", "dbrda", "'0' inside 'Condition(age:(0 + smoking))' adds or removes the intercept, which a Condition() term cannot do")
refuse("condition + SampleID", "adonis2", "The model has 60 independent columns (the intercept included) for the 60 samples used, which leaves no residual degrees of freedom, so no term can be tested")
refuse("condition + probing_depth > 4", "alpha", "not meaningful for factors; R reads all of 'condition + probing_depth > 4' as one term, because '>' binds more loosely than + and -: write, e.g., condition + I(probing_depth > 4)")   # in a UTF-8 locale R quotes '+' with typographic quotes
expect(grepl("Only 0 of the 60 samples have a value in every column of the model", err_of(validate_formula("condition + allNA", transform(map, allNA = NA), "alpha", "W")), fixed = TRUE),
       "1: an all-NA column (M39)")

# ---- 2. what each consumer makes of the special terms, the NOTE and WARNING lines -------------------------------------
v <- validate_formula("condition + age^2 - smoking", map, "adonis2", "W")
expect(identical(v$terms$label, c("condition", "age")) &&
       "# WARNING: age^2 in a formula means age (crossing a term with itself adds nothing), so it was fitted as age; for the square write I(age^2), or poly(age, 2)." %in% v$notes &&
       "# NOTE: '- smoking' removes nothing: the formula has no term smoking." %in% v$notes, "2: age^2 and a '- term' that removes nothing")
v <- validate_formula("condition + Condition(age + smoking)", map, "alpha", "W")
expect(identical(v$covariates, c("age", "smoking")) && identical(v$terms$label, c("condition", "age", "smoking")) &&
       any(startsWith(v$notes, "# NOTE: Condition(age + smoking) is fitted as covariates (age + smoking)")), "2: Condition() in alpha: covariates with a NOTE")
v <- validate_formula("condition + Condition(age + smoking)", map, "dbrda", "W")
expect(identical(v$conditions, "Condition(age + smoking)") && identical(v$fixed, "condition") && identical(colnames(v$Z), c("age", "smokingyes")) && nrow(v$Z) == 57,
       "2: Condition() in vegan: the conditions and their columns Z on the complete cases")
v <- validate_formula("condition + Error(subject_ID)", map, "alpha", "W")
expect(length(v$bars) == 1 && identical(v$bars[[1]]$text, "(1 | subject_ID)") && identical(v$bars[[1]]$source, "Error(subject_ID)") &&
       any(startsWith(v$notes, "# NOTE: Error(subject_ID) is fitted as the random intercept (1 | subject_ID)")), "2: Error() in alpha is (1 | g)")
v <- validate_formula("condition + strata(subject_ID) + group(smoking)", map, "adonis2", "W")
expect(identical(v$blocks_from[[1]]$column, "subject_ID") && identical(v$fixed, "condition + factor(smoking)") &&
       any(startsWith(v$notes, "# NOTE: strata(subject_ID) is read as blocks: subject_ID")) &&
       any(startsWith(v$notes, "# NOTE: group(smoking) is MaAsLin 3's syntax; here it is fitted as factor(smoking)")), "2: strata() and group() in vegan")
v <- validate_formula("C(condition, contr.sum) + I(2 * pi * age) + splines::ns(probing_depth, 2)", map, "adonis2", "W")
expect(identical(sort(v$vars), c("age", "condition", "probing_depth")) && identical(v$constants, "pi") && identical(v$contrasts, "contr.sum") &&
       identical(v$terms$class, c("factor function", "function", "function")), "2: C()'s contrast and pi are not columns")
v <- validate_formula("(1 | subject_ID) + (age || condition)", map, "maaslin3", "W")
eb <- expand_double_bars(v$bars)
expect(identical(vapply(eb, `[[`, "", "text"), c("(1 | subject_ID)", "(1 | condition)", "(0 + age | condition)")), "2: (age || condition) is (1 | condition) + (0 + age | condition)")
v <- validate_formula("condition + Condition(age - 1)", map, "alpha", "W")
expect(isTRUE(v$intercept) && identical(v$covariates, "age") && identical(v$terms$label, c("condition", "age")) &&
       any(startsWith(v$notes, "# NOTE: '- 1' inside Condition(age - 1) has no effect: Condition() terms are always fitted together with the intercept")),
       "2: an intercept token inside Condition() is dropped with a NOTE, and does not remove the model's intercept")
for (f in c("0 + age + 1", "age - 1 + 1")) {
  v <- validate_formula(f, map, "alpha", "W")
  expect(isTRUE(v$intercept) && identical(colnames(v$mm), c("(Intercept)", "age")), paste("2: a later + 1 brings the intercept back, as in R:", f))
}
v <- validate_formula("condition + Condition(0 + age)", map, "dbrda", "W")
expect(identical(v$conditions, "Condition(age)") && identical(colnames(v$Z), "age"), "2: Condition(0 + age) is Condition(age) in vegan too")
v <- validate_formula("(condition + smoking)^2", map, "adonis2", "W")
expect(identical(v$terms$label, c("condition", "smoking", "condition:smoking")) && !length(v$notes), "2: (a + b)^2 is a + b + a:b, with no NOTE")
v <- validate_formula("probing_depth + I(2 * probing_depth) + condition", map, "alpha", "W")
expect(identical(v$aliased, "I(2 * probing_depth)") &&
       "# NOTE: I(2 * probing_depth) is a combination of other columns of the model (aliased), so it adds nothing to the fit and gets no test of its own." %in% v$notes,
       "2: an aliased column gets a NOTE")
for (rb in c("(age | subject_ID)", "(0 + age | subject_ID)", "(age || subject_ID)")) {
  v <- validate_formula(paste("condition + age +", rb), map, "alpha", "W")
  want <- if (rb == "(age | subject_ID)") "(random-slope columns are never centred)" else "where centring changes the fit"
  expect(identical(unname(v$centres$why["age"]), "slope") && grepl(want, v$centres$notes[["age"]], fixed = TRUE), paste("2: the slope NOTE of", rb))
}

# ---- 3. the data: level order, factors, centring ---------------------------------------------------------------------
expect(identical(formula_levels(c("b", "B", "a", "A", "ab", "aB", "Ab", "10", "9")), c("10", "9", "a", "A", "ab", "aB", "Ab", "b", "B")),
       "3: formula_levels(): letters without case, then lower case first, the same on every machine")
expect(identical(formula_levels(c("ab", "a-b", "a b", "9", "_x", "<30", "30-50", ">50", NA)), c("_x", "<30", ">50", "30-50", "9", "a b", "a-b", "ab")),
       "3: formula_levels(): spaces and punctuation before digits, in ICU's order, as the image's R sorts them")
m2 <- map; m2$flag <- m2$smoking == "yes"; m2$condition <- factor(m2$condition, levels = c("B", "A", "C"))
v <- validate_formula("condition + flag", m2, "alpha", "W")
expect(identical(levels(v$frame$condition), c("B", "A", "C")) && is.logical(v$frame$flag) && identical(colnames(v$mm), c("(Intercept)", "conditionA", "conditionC", "flagTRUE")),
       "3: a factor keeps its levels; TRUE/FALSE stays logical, and model.matrix() codes it flagTRUE, as a factor")
v <- validate_formula("I(as.numeric(flag) * probing_depth) + ifelse(flag, age, 0) + I(probing_depth * !flag)", m2, "adonis2", "W")
k <- v$keep
expect(isTRUE(all.equal(unname(v$mm[, 2]), as.numeric(m2$flag[k]) * m2$probing_depth[k])) && isTRUE(all.equal(unname(v$mm[, 3]), ifelse(m2$flag[k], m2$age[k], 0))) &&
       isTRUE(all.equal(unname(v$mm[, 4]), m2$probing_depth[k] * !m2$flag[k])), "3: functions of a TRUE/FALSE column see TRUE and FALSE (as.numeric(): 1 and 0)")
refuse("!flag + condition", "alpha", "R reads all of '!flag + condition' as one term, because '!' binds more loosely than + and -: write, e.g., I(!flag) + condition", m2)
refuse("relevel(flag, ref = \"TRUE\") + condition", "maaslin3", "'relevel' only for (unordered) factors; flag is TRUE/FALSE (fitted as a factor, but a function in the formula sees TRUE and FALSE), and relevel() needs a factor: write relevel(factor(flag), ref = \"TRUE\")", m2)
refuse("condition * relevel(age, \"40\")", "adonis2", "age is numeric, and relevel() needs a factor: write relevel(factor(age), \"40\")")
v <- validate_formula("relevel(factor(flag), ref = \"TRUE\") + condition", m2, "alpha", "W")
expect(identical(colnames(v$mm)[2], "relevel(factor(flag), ref = \"TRUE\")FALSE"), "3: relevel(factor(flag), ref = \"TRUE\") makes TRUE the reference")
v <- validate_formula("condition * age + probing_depth + (0 + probing_depth | subject_ID)", map, "alpha", "W")
expect(identical(names(v$centres$centres), "age") && identical(unname(v$centres$why["probing_depth"]), "slope"), "3: a random-slope column is never centred (C7)")
v <- validate_formula("condition + age + log(age)", map, "alpha", "W")
expect(!length(v$centres$centres) && identical(unname(v$centres$why["age"]), "inside"), "3: a column also used inside a function is not centred")
v <- validate_formula("condition + age + log(age):condition", map, "alpha", "W")
expect(!length(v$centres$centres) && identical(unname(v$centres$notes), "# NOTE: age is not centred, because it is also used in condition:log(age), which would change with it; its effects are at age = 0."),
       paste("3: the NOTE names the terms that use the column inside a function:", paste(v$centres$notes, collapse = " | ")))
v <- validate_formula("age + age:condition", map, "alpha", "W")
expect(!length(v$centres$centres) && identical(unname(v$centres$why["age"]), "span"), "3: centring age would change age + age:condition (no main effect of condition)")

# ---- 4. the vegan helpers ---------------------------------------------------------------------------------------------
v <- validate_formula("condition + probing_depth + Condition(visit)", map, "dbrda", "W")
pd <- partial_design(v$fixed, v$frame, v$Z)
expect(identical(pd$dropped, "conditionC") && identical(names(pd$data), c("T1", "T2", "ZZ")) && identical(unname(pd$tlabels), c("condition", "probing_depth")) &&
       identical(pd$rhs, "T1 + T2 + Condition(ZZ)") && identical(pd$scope, c("T1", "T2")), "4: partial_design() leaves out the column aliased with the conditions")
expect(any(grepl("conditionC is, given Condition(visit), a combination of the other columns of the model", partial_notes(pd, v$conditions), fixed = TRUE)), "4: the NOTE of the column left out")
b <- rep(1:20, each = 3); x <- b + rep(c(-0.1, 0, 0.1), 20)
expect(abs(between_share(x, b) - 0.99) < 0.01 && abs(between_share(rep(c(1, 2, 3), 20), b)) < 1e-12, "4: between_share() of a mostly-between and a within-only column")
wc_line <- paste("# WARNING: the within-block p-values are NA: Condition(visit) varies within the blocks of subject_ID, and with permutations within blocks vegan's test of a partial",
                 "model then rejects far too often when the blocks differ and a term is related to it within them. Add subject_ID to Condition() to test within blocks.")
expect(identical(within_condition_line(v$frame, v$Z, v$frame$subject_ID, "subject_ID", v$conditions), wc_line), "4: Condition(visit) varies within subjects: the WARNING line, which names Condition(visit)")
v2 <- validate_formula("condition + Condition(smoking)", map, "dbrda", "W")
expect(is.null(within_condition_line(v2$frame, v2$Z, v2$frame$subject_ID, "subject_ID", v2$conditions)), "4: Condition(smoking) is constant within subjects: no WARNING")
# a column that varies little within the blocks, compared with its size, is not constant: the age at each visit (years, 0.2
# apart), and the time of sampling in seconds since 1970 (1.7e9, visits a minute apart). Only rounding errors are ignored
m5 <- map; m5$age_visit <- m5$age + 0.2 * (m5$visit - 1); m5$taken <- 1.7e9 + 60 * m5$visit
v5 <- validate_formula("condition + Condition(age_visit)", m5, "dbrda", "W")
expect(identical(within_condition_line(v5$frame, v5$Z, v5$frame$subject_ID, "subject_ID", v5$conditions), gsub("Condition(visit)", "Condition(age_visit)", wc_line, fixed = TRUE)),
       "4: Condition(age_visit) varies within subjects by 0.4 years: the WARNING")
expect(identical(term_schemes(m5, "taken + smoking", m5$subject_ID), c(taken = "within", smoking = "whole")), "4: a time that varies within subjects by two minutes in 1.7e9 seconds is permuted within them")
# Crosscheck item 18: a within-block term that also varies between blocks, next to another within-block term, earlier or
# later (vegan divides by the full model's residual under every by). The share is that of the part of the term its test
# uses: its columns after the Condition() columns and, by margin, all the other columns; by terms, those of the terms
# before it; by onedf, each column after the columns before it, with a verdict for each row (fix round 1). A term of q
# columns is taken as a whole (the share of its columns taken together, the same for every coding). Thresholds: 0.3 (a
# NOTE) and 0.5 (NA and a WARNING) for one column in blocks of 3 samples, divided by q^(1/3) and multiplied by
# (3 / m)^(2/3), m the mean size of the block a sample is in (fix round 1)
s <- as.integer(factor(map$subject_ID)); m4 <- map
m4$x6 <- (s %% 7) + rep(c(-1.2, 0, 1.2), 20) * c(1, 0.6)[s %% 2 + 1]                  # share 0.79; its within part follows w's: 0.99 after w
m4$x4 <- (s %% 5) * 0.7 + rep(c(-1.1, 0.2, 0.9), 20)                                    # share 0.40; 0.97 after w
m4$w <- rep(c(-1, 0, 1), 20) + (s %% 3) * 0.01                                          # within blocks only
m4$f <- ifelse(s %% 2 == 0, "a", "b"); m4$f[seq(3, 60, by = 12)] <- "c"                 # 2 columns, share 0.44 taken together after w (fb alone 0.72)
lv <- c("a", "b", "c"); sw <- seq(1, 60, by = 3); sg <- seq(2, 60, by = 6)
m4$h <- lv[s %% 3 + 1]; m4$h[sw] <- lv[(s[sw] + seq_along(sw)) %% 3 + 1]               # share 0.32 after w; its largest column share 0.29 to 0.38 by coding
m4$g <- lv[s %% 3 + 1]; m4$g[sg] <- lv[(s[sg] + 1) %% 3 + 1]                           # share 0.51 after w; its largest column share 0.49 to 0.58 by coding
m4$z7 <- s %% 7                                                                          # the subject-level part of x6
m4$k6 <- ifelse((s %% 5 == 0 & s != 20) | (s == 20 & map$visit == 1), "L6", paste0("L", (s + map$visit) %% 5 + 1))   # L6: 3 whole subjects and 1 sample of a 4th; 0 taken together after w, k6L6 0.51 after the columns before it
m4$pair <- paste0("p", (s + 1) %/% 2)                                                     # blocks of 6 samples: pairs of subjects
m4$x25 <- (as.integer(factor(m4$pair)) %% 5) * 0.4 + rep(c(-1, 0.4, 0.6, -0.2, 1.1, -0.9), 10)   # share 0.25 between the pairs (0.26 after w)
item18 <- function(rhs, by, consumer = "adonis2", blocks = "subject_ID", mp = m4) {
  v <- validate_formula(rhs, mp, consumer, "W"); bb <- block_vector(v$frame, blocks); sch <- term_schemes(v$frame, v$fixed, bb)
  between_lines(v$frame, v$fixed, bb, sch, by, blocks, names(sch), character(), v$Z)
}
expect(abs(between_share(m4$x6, map$subject_ID) - 0.786) < 0.001 && abs(between_share(m4$x4, map$subject_ID) - 0.401) < 0.001, "4: the shares of the item-18 columns")
r <- item18("x6 + w", "terms")
expect(identical(r$na, "x6") && length(r$lines) == 1 && startsWith(r$lines, "# WARNING: x6 has no p-value (NA): an estimated 79% of its variance lies between the blocks of subject_ID, and next to another term that varies within blocks (w) its test by terms"),
       "4: item 18, x6 + w by terms: written first, its test uses x6 itself")
for (a in list(c("w + x6", "terms"), c("x6 + w", "margin"), c("w + x6", "margin"))) {
  r <- item18(a[1], a[2])
  expect(identical(r$na, "x6") && length(r$lines) == 1 &&
         startsWith(r$lines, sprintf("# WARNING: x6 has no p-value (NA): an estimated 99%% of its variance after w lies between the blocks of subject_ID, and next to another term that varies within blocks (w) its test by %s", a[2])),
         paste("4: item 18,", a[1], "by", a[2], "(the other term earlier or later): the part of x6 its test uses, after w"))
}
# (fix round 1, finding 3) x4's within part follows w's: written first, by terms, its test uses x4 itself (40%: a NOTE);
# by margin, the part of x4 left after w, 97% of which lies between subjects (NA). 28acf7c gave the NOTE under both.
r1 <- item18("x4 + w", "terms"); r2 <- item18("x4 + w", "margin")
expect(!length(r1$na) && length(r1$lines) == 1 && identical(r2$na, "x4") && length(r2$lines) == 1 &&
       startsWith(r1$lines, "# NOTE: x4 varies between the blocks of subject_ID as well as within them (an estimated 40% of its variance lies between blocks), so its within-block test by terms can reject up to about three times as often as it should (0.08 to 0.17 at the 0.05 level in simulations with blocks of 2 to 6 samples)") &&
       startsWith(r2$lines, "# WARNING: x4 has no p-value (NA): an estimated 97% of its variance after w lies between the blocks of subject_ID"),
       "4: item 18, x4 + w: 40% of x4 by terms (a NOTE), 97% of what is left of it after w by margin (NA)")
r <- item18("w + f", "margin")
expect(identical(r$na, "f") && grepl("an estimated 44% of the variance of its 2 columns taken together after w lies between the blocks of subject_ID (NA from 40% for a term of 2 columns, from 50% for one column in blocks of 3 samples)", r$lines, fixed = TRUE),
       "4: item 18, a factor counts its columns taken together, against the thresholds of 2 columns")
for (h in c("h", "relevel(h, ref = \"b\")", "C(h, contr.sum)", "C(h, contr.helmert)")) {
  r <- item18(paste("w +", h), "margin")
  expect(!length(r$na) && length(r$lines) == 1 && startsWith(r$lines, sprintf("# NOTE: %s varies between the blocks of subject_ID as well as within them (an estimated 32%% of the variance of its 2 columns taken together after w lies between blocks; this NOTE from 24%% for a term of 2 columns, from 30%% for one column in blocks of 3 samples), so its within-block test by margin can reject up to about three times as often as it should (0.08 to 0.17 at the 0.05 level in simulations with blocks of 2 to 6 samples)", h)),
         paste("4: item 18, the same NOTE for every coding of a factor:", h))
}
for (g in c("g", "relevel(g, ref = \"b\")", "C(g, contr.sum)")) {
  r <- item18(paste("w +", g), "margin")
  expect(identical(r$na, g) && grepl("an estimated 51% of the variance of its 2 columns taken together after w", r$lines, fixed = TRUE), paste("4: item 18, NA for every coding of a factor:", g))
}
r <- item18("w + poly(x6, 2)", "terms")
expect(identical(r$na, "poly(x6, 2)"), "4: item 18, a basis of several columns")
r <- item18("x6", "terms")
expect(!length(r$na) && !length(r$lines), "4: item 18 needs another within-block term")
r <- item18("w + x6 + Condition(subject_ID)", "terms", "dbrda")
expect(!length(r$na) && !length(r$lines), "4: item 18: nothing when the conditions hold the blocks")
r <- item18("w + x6 + Condition(z7)", "terms", "dbrda")
expect(!length(r$na) && !length(r$lines), "4: item 18: shares are taken after the Condition() columns: z7 holds the part of x6 between blocks (79% without it)")
# (fix round 1, finding 5) by onedf, each column is a row of the table with a verdict of its own: k6, taken together, is
# 0% between subjects after w (no line by margin), but its column k6L6, after the columns before it, 51% (NA for that
# row only; 28acf7c judged the rows by the term: no line). One L6 sample lies in a subject with other levels: were every
# L6 sample in such whole subjects, beta_models.R would make all of k6 NA before item 18 (11c's check of levels held
# only by blocks with no other level), as it does for f (between_lines() alone gives NA for fb only)
r1 <- item18("w + k6", "margin"); r2 <- item18("w + k6", "onedf"); r3 <- item18("w + f", "onedf")
expect(!length(r1$lines) && identical(r2$na, "k6L6") && length(r2$lines) == 1 && identical(r3$na, "fb") && length(r3$lines) == 1 &&
       startsWith(r2$lines, "# WARNING: k6L6 (a column of k6) has no p-value (NA): an estimated 51% of its variance after w, k6L2, k6L3, k6L4 and k6L5 lies between the blocks of subject_ID, and next to another term that varies within blocks (w) its test by onedf") &&
       grepl("Add Condition(subject_ID) to the formula to test the part of k6 that varies within blocks.", r2$lines, fixed = TRUE) &&
       startsWith(r3$lines, "# WARNING: fb (a column of f) has no p-value (NA): an estimated 72% of its variance after w lies between"),
       "4: item 18 by onedf: a verdict for each column, given the columns before it")
r <- item18("w + h", "onedf")
expect(!length(r$na) && length(r$lines) == 1 && startsWith(r$lines, "# NOTE: hc (a column of h) varies between the blocks of subject_ID as well as within them (an estimated 35% of its variance after w and hb lies between blocks), so its within-block test by onedf can reject up to about five times as often as it should (0.06 to 0.27 at the 0.05 level in simulations of the columns of factors tested by onedf)"),
       "4: item 18 by onedf: the NOTE of a column quotes the simulations of factors' columns")
# (fix round 1, finding 4) a term in larger blocks reaches the same error at a lower share: with blocks of 6 samples the
# thresholds are 0.3 and 0.5 times (3/6)^(2/3), 19% and 31%, so x25, 26% between the pairs of subjects after w, gets a NOTE (28acf7c: nothing)
r <- item18("w + x25", "margin", blocks = "pair")
expect(!length(r$na) && length(r$lines) == 1 && grepl("(an estimated 26% of its variance after w lies between blocks; this NOTE from 19% for one column in blocks of 6 samples, from 30% for one column in blocks of 3 samples)", r$lines, fixed = TRUE),
       "4: item 18, blocks of 6 samples: a NOTE from 19%")
mu6 <- m4[-c(1, 2, 25), ]                                                                   # 3 subjects of 2 samples and 17 of 3: m = 165 / 57 = 2.89
r <- item18("w + x4", "margin", mp = mu6)
expect(identical(r$na, "x4") && grepl("(NA from 51% for one column in blocks of 2.9 samples on average, from 50% for one column in blocks of 3 samples)", r$lines, fixed = TRUE),
       "4: item 18, blocks of unequal size: the thresholds for their mean size, weighted by sample")
# (fix round 4) by onedf, a numeric term in the NOTE band quotes the simulations of one column (three times, 0.08 to
# 0.17), not those of factors' columns; an interaction is not judged, as the rule covers main effects (x6:z7, 97%
# between subjects after w, gets no line); between_share() is the one-way ANOVA intraclass correlation, whose n0 weighs
# blocks of unequal size (2, 2 and 10 samples: 0.766; the mean block size in its place would give 0.688)
r <- item18("x4 + w", "onedf")
expect(!length(r$na) && length(r$lines) == 1 && startsWith(r$lines, "# NOTE: x4 varies between the blocks of subject_ID as well as within them (an estimated 40% of its variance lies between blocks), so its within-block test by onedf can reject up to about three times as often as it should (0.08 to 0.17 at the 0.05 level in simulations with blocks of 2 to 6 samples)"),
       "4: item 18 by onedf: a numeric term quotes the simulations of one column")
for (by in c("margin", "terms", "onedf")) {
  r <- item18("w + x6:z7", by)
  expect(!length(r$na) && !length(r$lines), paste("4: item 18 judges main effects only: no line for the interaction x6:z7 by", by))
}
b3 <- rep(c("a", "b", "c"), c(2, 2, 10)); x3 <- c(1.0, 1.4, 3.1, 2.5, 0.2, 0.9, 1.6, -0.4, 0.5, 1.2, 0.1, 0.8, -0.2, 1.1)
n3 <- c(2, 2, 10); m3 <- tapply(x3, b3, mean); msb <- sum(n3 * (m3 - mean(x3))^2) / 2; msw <- sum((x3 - m3[b3])^2) / 11
sb <- (msb - msw) / ((14 - sum(n3^2) / 14) / 2)
expect(abs(between_share(x3, b3) - sb / (sb + msw)) < 1e-12 && abs(between_share(x3, b3) - 0.766) < 0.001,
       "4: between_share() on blocks of 2, 2 and 10 samples is the one-way ANOVA intraclass correlation")
# (fix round 4) item 19: the overall test within blocks of a model whose columns hold a part that is constant within
# every block, although no term is (condition + condition:smoking), tests only the part that varies within blocks: its
# NOTE names the subject-level variables of the other part (smoking, not condition); nothing for a model without such a
# part (probing_depth + probing_depth:age: '<' for '<=' in the rank test would name age) or when the conditions hold it
parts19 <- function(rhs, consumer = "adonis2") { v <- validate_formula(rhs, map, consumer, "W"); overall_parts(v$frame, v$fixed, block_vector(v$frame, "subject_ID"), v$Z) }
expect(identical(parts19("condition + condition:smoking"), "smoking") && !length(parts19("probing_depth + probing_depth:age")) &&
       !length(parts19("condition + age:condition + Condition(age)", "dbrda")) && !length(overall_parts(map, "condition + condition:smoking", NULL)) &&
       identical(overall_note("subject_ID", c("condition", "condition:smoking"), character(), "smoking"),
                 paste("# NOTE: the overall test, with permutations within blocks of subject_ID, tests only the part of the model that varies within blocks, given its",
                       "subject-level part (smoking): permutations within blocks never move a subject-level part.")),
       "4: item 19: the subject-level part of the overall test, and its NOTE")
# (fix round 4) vegan_terms(): a term whose top call binds more loosely than ':' (a comparison, !, &, |, %%) goes to
# vegan as I((...)), whose label adonis2 can parse again; back() writes the labels as R writes them (age > 50), also in
# an interaction; other terms, %in% and calls are left as they are
vt <- vegan_terms("(age > 50) * condition + (visit %% 2) + log(age) + (smoking == \"yes\"):condition + visit %in% condition")
expect(identical(vt$rhs, "I((age > 50)) * condition + I((visit%%2)) + log(age) + I((smoking == \"yes\")):condition + visit %in% condition") &&
       identical(vt$back(c("I((age > 50)):condition", "I((visit%%2))", "log(age)")), c("age > 50:condition", "visit%%2", "log(age)")) &&
       identical(vegan_terms("age > 50")$rhs, "I((age > 50))") && identical(vegan_terms("")$rhs, "") && identical(vegan_terms("condition + age")$rhs, "condition + age"),
       "4: vegan_terms() wraps the loose terms in I() and back() restores R's labels")

# ---- 5. model_utils.R stays a library: definitions only, base R 4.3.3, prepare_model() untouched -----------------------
ex <- parse(mu, keep.source = FALSE)
expect(all(vapply(ex, function(e) is.call(e) && as.character(e[[1]]) %in% c("<-", "=") && is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function")), logical(1))),
       "5: model_utils.R holds only function definitions at the top level")
# R cuts the text of a stop at 1,000 letters, and the config key stands at its end. So a message on a long formula must be whole
long <- tempfile(fileext = ".R"); writeLines(c(sprintf("source(%s)", deparse(mu)), 'fml_stop("config key x: formula", strrep("long ", 400), "end")'), long); r <- run_script(long)
expect(r$status != 0 && any(endsWith(r$stderr, "long end (config key x: formula).")), paste("5: the end of a long message on a formula is cut off:", paste(substring(r$stderr, pmax(1, nchar(r$stderr) - 60)), collapse = " | ")))
fn <- function(f) { e <- parse(f, keep.source = FALSE)     # the names a file defines at its top level
  unlist(lapply(e, function(x) if (is.call(x) && as.character(x[[1]]) %in% c("<-", "=") && is.call(x[[3]]) && identical(x[[3]][[1]], as.name("function"))) as.character(x[[2]]))) }
users <- Filter(function(f) any(grepl("model_utils.R", readLines(f), fixed = TRUE)), setdiff(list.files(file.path(root, "workflow", "scripts"), "\\.R$", full.names = TRUE), mu))
clash <- unlist(lapply(users, function(f) { k <- intersect(fn(f), fn(mu)); if (length(k)) paste0(basename(f), ": ", k) }))
expect(length(users) >= 6 && !length(clash), paste("5: a script that sources model_utils.R defines a function of the same name, which sourcing replaces:", paste(clash, collapse = ", ")))
src <- readLines(mu); tok <- utils::getParseData(parse(mu, keep.source = TRUE))
expect(!any(tok$token == "SYMBOL_FUNCTION_CALL" & tok$text %in% c("library", "require", "requireNamespace")) && !any(tok$token == "PIPE") &&
       !any(tok$token == "'\\\\'") && !any(tok$token == "SPECIAL" & tok$text == "%||%"),
       "5: no library() at source time, and nothing that R 4.3.3 cannot parse (%||%, |>, \\(x))")
pm <- src[seq(grep("^# Validate the model against the mapping file", src), length.out = 21)]   # prepare_model() and its comment (read_mapping(): test_reading.R)
expect(startsWith(digest_sha256 <- tryCatch(system2("shasum", c("-a", "256"), input = pm, stdout = TRUE), error = function(e) ""), "3585ea5ad201f1ae") ||
       !nzchar(Sys.which("shasum")), "5: prepare_model() in model_utils.R is byte-identical to master's")
