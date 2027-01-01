#!/usr/local/bin/Rscript --vanilla
# Linear mixed model (lmerTest::lmer) of one alpha diversity metric, or a linear model (lm) when the model has no random
# effect. The formula is any formula of base R and lme4 (random effects in brackets, e.g. (1 | subject_ID)), checked by
# validate_formula() in model_utils.R; the random key adds a random intercept to it. Writes the Type III ANOVA, the
# fixed-effect coefficients with 95% CI, emmeans Tukey contrasts for the factor terms, the variance components and a
# Shapiro-Wilk test of the residuals.
set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))
suppressWarnings(suppressMessages(library(lmerTest)))
suppressWarnings(suppressMessages(library(emmeans)))
suppressWarnings(suppressMessages(library(splines)))   # ns() and bs() in formulas
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(if (length(here)) dirname(normalizePath(here)) else ".", "model_utils.R"))

option_list = list(
  make_option("--reference_levels", type="character", default="", help="Config key reference_levels for the columns of the formula, as the rule passes it: URL-encoded <column>=<level> pairs, each followed by '&' [default none]"),
  make_option(c("-i", "--input"), type="character", default=NULL, help="Alpha diversity file from rule alpha_div_calc (Samples, then the metric)"),
  make_option("--counts", type="character", default="", help="Feature table (data/tsv/{sample}.tsv); its samples without reads are left out [default none]"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file"),
  make_option(c("-f", "--formula"), type="character", default=NULL, help="Right-hand side of the model, e.g. 'condition * visit + (1 | subject_ID)': any formula of base R and lme4 (write --formula=... when it starts with '-')"),
  make_option(c("-r", "--random"), type="character", default="", help="Mapping column for a random intercept, added to the formula as (1 | column), e.g. subject_ID; empty = none"),
  make_option(c("-n", "--name"), type="character", default="", help="Model name (used in messages)"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Output text file")
)
opt = parse_args(OptionParser(option_list=option_list))
if (is.null(opt$input) || is.null(opt$mapping) || is.null(opt$output)) stop("-i, -m and -o are required.", call.=FALSE)
key = paste0("config key alpha_models", if (nzchar(opt$name)) paste0(" (model '", opt$name, "')"))
fail = function(msg, k) stop(msg, " (", key, ": ", k, ").", call.=FALSE)
if (is.null(opt$formula) || !nzchar(trimws(opt$formula))) fail("No model formula given", "formula")
random = trimws(opt$random)
where = paste0(key, ": formula")

map = read_mapping(opt$mapping, groups = group_columns(opt$formula, random))   # as numbers, the subjects 1.1 and 1.10 would be one
if (nzchar(random) && !random %in% colnames(map)) fail(paste0("Column '", random, "' is not in the mapping file"), "random")
pf = parse_formula(opt$formula, colnames(map), "alpha", where, map)   # stops on what the text alone shows is wrong
own = setdiff(if (nzchar(pf$fixed)) attr(fml_terms(pf$fixed), "term.labels") else character(), pf$covariates)   # the tested terms
if (!pf$intercept && !length(own)) {   # no intercept and no tested term: no coefficient to estimate (an offset's is fixed at 1), or none to report
  rest = c(if (length(pf$covariates)) sprintf("Condition(%s)", paste(pf$covariates, collapse = " + ")), pf$offsets, vapply(pf$bars, `[[`, "", "source"))
  eg = if (length(rest)) paste(rest, collapse = " + ") else "condition + age"; rm_tok = paste(pf$removed, collapse = "' and '")
  fail(if (length(pf$covariates))
         sprintf("The formula '%s' removes the intercept and has no tested term (the Condition() covariates are not tested), so the coefficient table would be empty; remove '%s', e.g. %s", opt$formula, rm_tok, eg)
       else sprintf("The formula '%s' removes the intercept and has no other fixed term%s, so the model has nothing to estimate; remove '%s', e.g. %s",
                    opt$formula, if (length(pf$offsets)) " (the coefficient of an offset is fixed at 1)" else "", rm_tok, eg), "formula")
}
rhs = opt$formula
if (nzchar(random)) {   # the random key is a random intercept, added to the formula
  dup = Filter(function(b) b$has_int && random %in% b$groups, pf$bars)
  if (length(dup)) fail(sprintf("random: %s and '%s' in the formula both give %s a random intercept, which splits its variance between them arbitrarily; keep one",
                                random, dup[[1]]$source, random), "random")
  e0 = str2lang(pf$rhs)   # a formula whose top operator binds more loosely than + (age > 50, !x) is put in brackets, so + does not join it
  loose = is.call(e0) && is.name(e0[[1]]) && as.character(e0[[1]]) %in% c("<", ">", "<=", ">=", "==", "!=", "!", "&", "&&")
  rhs = sprintf(if (loose) "(%s) + (1 | `%s`)" else "%s + (1 | `%s`)", pf$rhs, random)
}

# Alpha files made before alpha_generate.R kept the table's sample IDs hold them as make.names() rewrites them ("P-01" ->
# "P.01", "1A" -> "X1A"). Map those back to the mapping-file IDs when that is unambiguous.
restore_ids = function(ids, map_ids) {
  syn = make.names(map_ids)
  uniq = !(duplicated(syn) | duplicated(syn, fromLast = TRUE))
  hit = !(ids %in% map_ids) & ids %in% syn[uniq]
  ids[hit] = map_ids[uniq][match(ids[hit], syn[uniq])]
  ids
}
alpha = read.delim(opt$input, check.names = FALSE, stringsAsFactors = FALSE, colClasses = c(Samples = "character"))
metric = colnames(alpha)[2]
ids = restore_ids(as.character(alpha[[1]]), map$SampleID)
y = setNames(alpha[[2]], ids)
empty = intersect(ids, empty_samples(opt$counts))   # samples without reads: Observed and Shannon 0, InvSimpson Inf
y = y[!ids %in% empty]; ids = names(y)
bad = !is.finite(y)   # lm/lmer would drop NaN silently or fail on Inf

# prepare_model() keeps the samples with a value in every model column and stops when fewer than 3 are left, without
# saying why: name the columns whose missing values cause it (unknown sample IDs are left to prepare_model to report)
cols = unique(c(pf$vars, random[nzchar(random)]))
if (length(cols) && all(ids %in% map$SampleID)) {
  rows = map[match(ids[!bad], map$SampleID), cols, drop = FALSE]
  n_ok = sum(complete.cases(rows))
  if (n_ok < 3) {
    nmiss = colSums(is.na(rows))
    gaps = cols[nmiss > 0]
    if (!length(gaps)) stop(sprintf("Only %d sample(s)%s have a finite %s value; at least 3 are needed.", nrow(rows), if (length(empty)) " with reads" else "", metric), call.=FALSE)
    fail(sprintf("Only %d of the %d samples%s have a value in every column of the model (at least 3 are needed). Missing values: %s",
                 n_ok, nrow(rows), if (length(empty)) " with reads" else "", paste(sprintf("'%s' in %s", gaps, ifelse(nmiss[gaps] == nrow(rows), sprintf("all %d samples", nrow(rows)),
                                                                     nmiss[gaps])), collapse = ", ")),
         paste(unique(ifelse(gaps == random, "random", "formula")), collapse = "/"))
  }
  if (nzchar(random)) {   # the random key's own checks, with their own texts, before validate_formula() checks the formula
    g = factor(rows[complete.cases(rows), random])
    if (nlevels(g) < 2)
      fail(sprintf("The random-effect column '%s' has only one level ('%s') among the %d samples used, so it cannot be a random effect; set random: \"\" for a model without one",
                   random, levels(g), n_ok), "random")
    if (nlevels(g) >= n_ok)
      fail(sprintf("The random-effect column '%s' has a different value for each of the %d samples used, so its random intercept cannot be told apart from the residual; with one sample per %s, set random: \"\" (an ordinary linear model)",
                   random, n_ok, random), "random")
  }
}

# The complete cases of the model's columns; text columns become factors, levels in formula_levels() order. TRUE/FALSE
# columns stay logical (functions of them see TRUE and FALSE); lm, lmer and emmeans code a bare one as a factor, so it
# gets sum-to-zero contrasts in the lm Type III tests and pairwise contrasts of its own
v = validate_formula(rhs, formula_samples(map, ids[!bad]), "alpha", where, refs = reference_levels_arg(opt$reference_levels), empty = empty)   # Task 11e: config key reference_levels
logged = metric %in% c("Observed", "Chao1")
label = if (logged) sprintf("log1p(%s)", metric) else metric
d = v$frame
d$.alpha = unname(if (logged) log1p(y[rownames(d)]) else y[rownames(d)])
env = formula_env()

# Warnings and messages of the fits (convergence, singular fit, emmeans notes) go to the output header, and to the log
# at once, so that they are not lost if a later step fails. Each is written once; `about` says which part of the output a
# note belongs to. One is left out because it is not true: "variable '`arm-group`' is not a factor", for a column whose name
# needs backticks. For an lmer fit, emmeans has base R look for the column under its name with the backticks, which no
# column has; the contrasts are right (for lm, emmeans hides the message itself)
notes = character()
add_note = function(txt) if (!txt %in% notes) { notes <<- c(notes, txt); cat(txt, "\n", sep = "", file = stderr()) }
one_line = function(x) gsub("\\s*\n\\s*", " ", trimws(x))
keep_notes = function(expr, about = "") withCallingHandlers(expr,
  warning = function(w) {
    if (!grepl("^variable '`.*`' is not a factor$", conditionMessage(w))) add_note(paste0("WARNING: ", one_line(conditionMessage(w)), about))
    invokeRestart("muffleWarning")
  },
  message = function(m) { add_note(paste0(sub("^(NOTE: )?", "NOTE: ", one_line(conditionMessage(m))), about)); invokeRestart("muffleMessage") })

# Variables that emmeans and lmer cannot take as written become columns of d (.v1., .v2., ...), and back() restores
# their text in every output: text constants (relevel(smoking, ref = "yes")), a '|' (lme4 would read I(a | b) as a random
# effect), a name that is also an object of base R, stats or splines (the constants T and F, a column named pi or log:
# emmeans looks such names up itself and fails), factors made by a function other than factor(x) or ordered(x) of a
# column x (C(condition, contr.sum), cut(age, 3), factor(age > 50)), and computed TRUE/FALSE values (I(age > 50),
# age > 50), which become factors with levels FALSE and TRUE, as a TRUE/FALSE column is fitted: emmeans would otherwise
# set the variable the comparison is made from to its mean (age at its mean, so the comparison is TRUE, or FALSE, on every
# row of its grid), so it would get no contrasts of its own, and a factor in an interaction with it would be compared on
# that side only, not averaged over both. emmeans takes factor(x) of a column as a factor of x, but factor(age > 50) too
# as a factor of age, with a contrast for every pair of ages. The fit does not change; emmeans then takes a computed
# numeric term at its own mean (mean(log(x)), not log(mean(x))), which matters only for the contrasts of a factor that
# interacts with it.
coerced = function(e) is.call(e) && deparse(e[[1]]) %in% c("factor", "as.factor", "ordered", "as.ordered") && length(e) >= 2 && is.name(e[[2]]) && length(all.vars(e)) == 1
has_str = function(e) is.character(e) || (is.call(e) && any(vapply(as.list(e)[-1], function(a) !missing(a) && has_str(a), logical(1))))
has_bar = function(e) is.call(e) && (fml_is_call(e, c("|", "||")) || any(vapply(as.list(e)[-1], function(a) !missing(a) && has_bar(a), logical(1))))
arg_names = function(e) if (is.name(e)) as.character(e) else if (is.call(e) && !fml_is_call(e, c("::", ":::")))   # names, not functions
  unlist(lapply(as.list(e)[-1], function(a) if (!missing(a)) arg_names(a)))
r_object = function(x) nzchar(x) && any(vapply(list(baseenv(), asNamespace("stats"), asNamespace("splines")), function(ns) exists(x, envir = ns, inherits = FALSE), logical(1)))
has_tf = function(e) any(vapply(unique(arg_names(e)), r_object, logical(1)))
cmp = list()
for (ex in as.list(attr(terms(v$formula), "variables"))[-1]) {
  if (is.name(ex) && !has_tf(ex)) next
  val = eval(ex, d, env)
  if (!(has_str(ex) || has_bar(ex) || has_tf(ex) || is.logical(val) || (is.factor(val) && !coerced(ex)))) next
  if (is.logical(val)) val = factor(val, levels = c(FALSE, TRUE)[c(FALSE, TRUE) %in% val])
  if (inherits(val, "AsIs")) class(val) = setdiff(class(val), "AsIs")
  k = sprintf(".v%d.", length(cmp) + 1); d[[k]] = val; cmp[[k]] = ex
}
back = function(x) { for (k in names(cmp)) x = gsub(k, fml_dep(cmp[[k]]), x, fixed = TRUE); x }
swap = function(e) {
  for (k in names(cmp)) if (identical(e, cmp[[k]])) return(as.name(k))
  if (is.call(e)) for (i in seq_along(e)[-1]) e[[i]] = swap(e[[i]])
  e
}
covs = unname(vapply(v$covariates, function(cv) back(fml_dep(swap(str2lang(cv)))), ""))   # the Condition() covariates as they are fitted
fit_rhs = paste(c(if (nzchar(v$fixed)) fml_dep(swap(str2lang(v$fixed))), v$offsets), collapse = " + ")
if (!nzchar(fit_rhs)) fit_rhs = "1"                       # intercept only (the random effects, if any, follow)
if (!v$intercept) fit_rhs = paste(fit_rhs, "- 1")
# A grouping that is not a column (factor(subj_num), age > 50) becomes a column of d (.g1., ...), as lme4 evaluates
# groupings in its model frame, where only the formula's variables are; back() restores its text. So does a column whose
# name lme4 cannot read
bars = vapply(v$bars, function(b) {
  e = str2lang(b$text); fix = function(g) {
    if (is.name(g) && (fml_dep(g) == as.character(g) || !(b$double || grepl(":", g, fixed = TRUE)))) return(g)   # lme4 loses the backticks of (x || `patient no`), and splits `Patient: ID` at its colon
    if (fml_is_call(g, c("/", ":")) && length(g) == 3) { g[[2]] = fix(g[[2]]); g[[3]] = fix(g[[3]]); return(g) }
    k = sprintf(".g%d.", length(cmp) + 1); val = eval(g, d, env); d[[k]] <<- factor(as.character(val), levels = formula_levels(val)); cmp[[k]] <<- g; as.name(k)
  }
  e[[2]][[3]] = fix(e[[2]][[3]]); fml_dep(e)
}, "")
fml = as.formula(paste(".alpha ~", fit_rhs), env = env)
fml_mixed = as.formula(paste(".alpha ~", paste(c(fit_rhs, bars), collapse = " + ")), env = env)
fx_shown = paste(c(if (nzchar(v$fixed)) v$fixed, v$offsets), collapse = " + ")
shown = paste(c(if (nzchar(fx_shown)) fx_shown else "1", if (!v$intercept) "- 1", if (length(bars)) paste("+", paste(back(bars), collapse = " + "))), collapse = " ")
tt = terms(fml)
vexpr = as.list(attr(tt, "variables"))[-(1:2)]
vcols = lapply(vexpr, all.vars)
model_frame = function() suppressWarnings(model.frame(fml, data = d, na.action = na.pass))[-1]
mf = model_frame()
is_cat = vapply(mf, function(x) is.factor(x) || is.logical(x) || is.character(x), logical(1))

# Numeric columns used as they are in the formula are centred at their mean. The intercept and the main effects of the
# terms they interact with (Type III tests and coefficients) are then at the mean covariate value, where emmeans takes the
# pairwise contrasts, and not at 0, which can be far outside the data (age 0). Slopes, interaction tests, the contrasts and
# the fit itself do not change. centre_columns() (in validate_formula) leaves out the columns that centring would change
# the model of: those also used inside an expression (log(age)), in an offset or in a random effect, and every column of
# a formula without intercept; the warnings below cover them.
centres = v$centres$centres
centred = names(centres)
for (x in centred) {
  d[[x]] = d[[x]] - centres[[x]]
  for (k in names(cmp)) if (startsWith(k, ".v") && identical(cmp[[k]], as.name(x))) d[[k]] = d[[k]] - centres[[x]]   # its copy, for a column named like an R object; .g1. holds groups, not numbers
}

# A numeric term of an interaction that is still not centred, e.g. log(age): the main effects of its partners are at 0 of
# it; a partner without a main effect in the model (age + age:condition) has its effect forced to 0 there
fac = attr(tt, "factors"); ord = attr(tt, "order"); labs = attr(tt, "term.labels")
if (any(ord > 1)) {
  mf = model_frame()
  for (i in which(vapply(mf, is.numeric, logical(1)))) {
    x = as.matrix(mf[[i]])
    inter = which(ord > 1 & fac[i + 1, ] > 0)   # row 1 of fac is the response
    partners = setdiff(rownames(fac)[rowSums(fac[, inter, drop = FALSE] > 0) > 0], rownames(fac)[i + 1])
    pm = partners[partners %in% labs]; pn = setdiff(partners, labs)   # partners with and without a main effect
    it_x = paste(colnames(fac)[inter], collapse = ", "); nm = names(mf)[i]; at = if (ncol(x) > 1) sprintf("where every column of %s is 0", nm) else sprintf("at %s = 0", nm)
    no_main = if (length(pn)) sprintf("%s %s no main effect in the model, so %s effect is forced to be 0 %s", and_list(pn), if (length(pn) > 1) "have" else "has", if (length(pn) > 1) "their" else "its", at)
    if (length(inter) && ncol(x) > 1) {   # a basis (poly(), ns()): no single value of its variable makes every column 0
      add_note(if (length(pm)) sprintf("WARNING: %s has %d columns and is in an interaction (%s), so the main effects of %s are tested and estimated where every column of %s is 0, which is not the mean of %s (for poly() it is no value of %s at all)%s; the interaction tests do not depend on it, and the pairwise contrasts are at the mean of %s.",
                                       nm, ncol(x), it_x, paste(pm, collapse = ", "), nm, paste(vcols[[i]], collapse = ", "), paste(vcols[[i]], collapse = ", "),
                                       if (length(pn)) paste0("; ", no_main) else "", paste(vcols[[i]], collapse = ", "))
               else sprintf("WARNING: %s has %d columns and is in an interaction (%s): %s; add %s as a term unless that is intended.", nm, ncol(x), it_x, no_main, and_list(pn)))
      next
    }
    if (!length(inter) || all(abs(colMeans(x)) <= 1e-6 * apply(x, 2, sd))) next
    rng = if (ncol(x) == 1) sprintf(" (observed range %.4g to %.4g, mean %.4g)", min(x), max(x), mean(x)) else ""
    add_note(if (length(pm)) sprintf("WARNING: %s is in an interaction (%s) but is not centred, so the main effects of %s are tested and estimated at %s = 0%s, not at its mean%s. Write scale(%s, scale = FALSE) in the formula to put them at its mean.",
                                     nm, it_x, paste(pm, collapse = ", "), nm, rng, if (length(pn)) paste0("; ", no_main) else "", nm)
             else sprintf("WARNING: %s is in an interaction (%s) and is not centred: %s%s; add %s as a term unless that is intended.", nm, it_x, no_main, rng, and_list(pn)))
  }
}

# Pairwise contrasts for every factor of a tested term (not of the Condition() covariates): text and TRUE/FALSE columns,
# columns made factors in the formula (factor(visit)) and the factors computed above
tested = labs[!back(labs) %in% covs]
used = if (length(labs)) rownames(fac)[rowSums(fac[, tested, drop = FALSE] > 0) > 0] else character()
factors = unique(as.character(unlist(lapply(which(is_cat), function(i) if (rownames(fac)[i + 1] %in% used && (is.name(vexpr[[i]]) || coerced(vexpr[[i]]))) vcols[[i]]))))
X = model.matrix(fml, data = d)
term_of = setNames(c("(Intercept)", labs)[attr(X, "assign") + 1], colnames(X))

# Config key reference_levels (Task 11e): lmerTest's Satterthwaite denominator df of a term with 2 or more df depend
# on the coding of its factors, not only on the model, so in a formula that keeps the intercept the Type III tests come
# from the same model fitted with the listed columns in their usual order (formula_levels()): the tests without the
# key. With '- 1' the fit with the key's levels is kept, with a NOTE: a factor's test is then taken at the other
# factors' reference levels (the NOTE of '- 1' names them), so it changes with the key (ruling 9), and the tests of
# the other terms can change too: their df, and which column is aliased (README "Reference levels").
type3_fit = function(fit) {
  f0 = v$frame; listed = intersect(names(v$references), colnames(f0))
  for (x in listed) if (is.factor(f0[[x]])) f0[[x]] = factor(as.character(f0[[x]]), levels = formula_levels(f0[[x]]))
  moved = Filter(function(x) !identical(f0[[x]], v$frame[[x]]), listed)
  if (!length(moved)) return(fit)
  if (!v$intercept) {
    tok = paste(sprintf("'%s'", v$removed), collapse = " and ")   # the tokens that remove the intercept, as the NOTE of '- 1' names them
    add_note(sprintf("NOTE: the Type III tests are those of the fit with the reference levels of config key reference_levels: with %s, the test of a factor can be taken at the other factors' reference levels (see the NOTE on %s), and the Satterthwaite denominator df of a term with 2 or more df (and which column is aliased, if one is) depend on which level is the reference, so the tests can differ from those without the key.",
                     tok, tok))
    return(fit)
  }
  d0 = d; for (x in moved) d0[[x]] = f0[[x]]
  for (k in names(cmp)) if (any(all.vars(cmp[[k]]) %in% moved)) {   # the computed variables and groupings of those columns, made as above
    val = eval(cmp[[k]], f0, env)
    if (startsWith(k, ".g")) val = factor(as.character(val), levels = formula_levels(val)) else {
      if (is.logical(val)) val = factor(val, levels = c(FALSE, TRUE)[c(FALSE, TRUE) %in% val])
      if (inherits(val, "AsIs")) class(val) = setdiff(class(val), "AsIs")
    }
    d0[[k]] = val
  }
  got = character()
  fit0 = tryCatch(withCallingHandlers(lmerTest::lmer(fml_mixed, data = d0),
           warning = function(w) { got <<- c(got, paste("WARNING:", one_line(conditionMessage(w)))); invokeRestart("muffleWarning") },
           message = function(m) { got <<- c(got, sub("^(NOTE: )?", "NOTE: ", one_line(conditionMessage(m)))); invokeRestart("muffleMessage") }),
           error = function(e) e)
  if (!inherits(fit0, "lmerModLmerTest")) {
    add_note(sprintf("NOTE: the Type III tests are those of the fit with the reference levels of config key reference_levels, so the Satterthwaite denominator df of a term with 2 or more df can differ from those without the key: the same model with the levels in their usual order could not be fitted (%s).",
                     if (inherits(fit0, "error")) one_line(conditionMessage(fit0)) else "lmerTest computed no Satterthwaite df"))
    return(fit)
  }
  for (g in setdiff(got, notes)) add_note(sub("^(WARNING|NOTE): ", "\\1 (the fit for the Type III tests): ", g))
  add_note("NOTE: the Type III tests are taken from the same model fitted with the levels in their usual order, as without config key reference_levels, because the Satterthwaite denominator df of a term with 2 or more df depend on which level is the reference.")
  fit0
}

if (length(bars)) {
  fit = random_effect_errors(keep_notes(lmerTest::lmer(fml_mixed, data = d)), v$bars, where)
  if (!inherits(fit, "lmerModLmerTest")) stop("lmerTest could not compute Satterthwaite degrees of freedom for this model (see the notes above).", call.=FALSE)
  a = keep_notes(anova(type3_fit(fit), type = "III", ddf = "Satterthwaite"))
  aov = data.frame(Term = rownames(a), a, check.names = FALSE)
  vc = as.data.frame(VarCorr(fit))
  cv = !is.na(vc$var2)   # the correlations of random effects in the same brackets
  varcomp = data.frame(Group = back(vc$grp), Name = ifelse(is.na(vc$var1), "", ifelse(cv, paste(vc$var1, vc$var2, sep = ", "), vc$var1)),
                       Variance = ifelse(cv, NA, vc$vcov), Std.Dev. = ifelse(cv, NA, vc$sdcor), check.names = FALSE)
  if (any(cv)) varcomp$Corr = ifelse(cv, vc$sdcor, NA)
  model = sprintf("# model: lmerTest::lmer(%s ~ %s), REML; %s", label, shown, paste(sprintf("%s: %d groups", back(names(ngrps(fit))), ngrps(fit)), collapse = ", "))
  titles = c(aov = "Type III ANOVA (Satterthwaite's method for the denominator df)", df = "Satterthwaite df", emm = "; Satterthwaite df")
} else {
  fit = keep_notes(lm(fml, data = d))
  # Type III: each term dropped from the full model refitted with sum-to-zero contrasts for every factor (text, TRUE/FALSE
  # and factor(x) terms alike), so that a main effect involved in an interaction is not tested at the reference level of
  # the other factor (treatment coding). Contrasts set in the formula (C(condition, contr.treatment)) are replaced too,
  # unless they keep fewer columns than levels minus one (C(f, poly, 1)), which would change the model.
  sum_coded = function(expr) { op = options(contrasts = c("contr.sum", "contr.poly")); on.exit(options(op)); expr }
  sum_d = d
  for (k in names(cmp)) { ct = attr(sum_d[[k]], "contrasts")
    if (is.factor(sum_d[[k]]) && (is.character(ct) || (is.matrix(ct) && ncol(ct) == nlevels(sum_d[[k]]) - 1))) attr(sum_d[[k]], "contrasts") = NULL }
  sum_fit = sum_coded(lm(fml, data = sum_d))
  dr = if (length(labs)) keep_notes(drop1(sum_fit, scope = labs, test = "F"))[-1, , drop = FALSE]
  # drop1() refits each model without a term with lm.fit(), which ignores the offset when no column is left (a '- 1'
  # model of one term, e.g. condition + offset(log(age)) - 1): its residuals are then the response itself. That model is
  # the offset alone, so its residual sum of squares is that of the response minus the offset
  if (length(labs) == 1 && all(attr(model.matrix(sum_fit), "assign") == 1)) {
    off0 = model.offset(model.frame(sum_fit)); if (is.null(off0)) off0 = 0
    rss = deviance(sum_fit); rdf = df.residual(sum_fit)
    dr[["Sum of Sq"]] = sum((model.response(model.frame(sum_fit)) - off0)^2) - rss
    dr[["F value"]] = (dr[["Sum of Sq"]] / dr$Df) / (rss / rdf); dr[["Pr(>F)"]] = pf(dr[["F value"]], dr$Df, rdf, lower.tail = FALSE)
  }
  aov = if (length(labs)) data.frame(Term = rownames(dr), `Sum Sq` = dr[["Sum of Sq"]], `Mean Sq` = dr[["Sum of Sq"]] / dr$Df, NumDF = dr$Df,
                                     DenDF = df.residual(sum_fit), `F value` = dr[["F value"]], `Pr(>F)` = dr[["Pr(>F)"]], check.names = FALSE)
        else data.frame(Term = character(), check.names = FALSE)
  varcomp = data.frame(Group = "Residual", Name = "", Variance = sigma(fit)^2, Std.Dev. = sigma(fit), check.names = FALSE)
  model = sprintf("# model: lm(%s ~ %s) (no random effect)", label, shown)
  titles = c(aov = "Type III ANOVA (F tests, each term dropped from the full model with sum-to-zero contrasts)", df = "residual df", emm = "")
}

cf = as.data.frame(coef(keep_notes(summary(fit))), check.names = FALSE)
if (is.null(cf$df)) cf$df = df.residual(fit)
coefs = data.frame(Term = rownames(cf), cf[, c("Estimate", "Std. Error", "df", "t value", "Pr(>|t|)")], check.names = FALSE)
coefs = coefs[!back(unname(term_of[coefs$Term])) %in% covs, , drop = FALSE]   # Condition(): not tested
aov = aov[!back(aov$Term) %in% covs, , drop = FALSE]
aov$Term = back(aov$Term); coefs$Term = back(coefs$Term)
half = qt(0.975, coefs$df) * coefs[["Std. Error"]]
coefs[["2.5 %"]] = coefs$Estimate - half
coefs[["97.5 %"]] = coefs$Estimate + half

# Config key reference_levels (Task 11e): in a factor of one listed column whose first level is the column's reference
# (the column itself, factor(visit), relevel(condition, ref = "C") naming the key's level), the pairs with the reference
# read other - reference, as its coefficients do; its other pairs, every other factor, and every factor without the key
# keep emmeans' first - second. The reversed pairs are taken from emmeans' revpairwise, matched by their coefficients.
ref_first = function(f) length(v$references) > 0 && isTRUE(tryCatch({
  x = if (f %in% names(cmp)) all.vars(cmp[[f]]) else f
  length(x) == 1 && x %in% names(v$references) && identical(levels(factor(d[[f]]))[1], unname(v$references[[x]]))
}, error = function(e) FALSE))
ref_pairs = function(p, q) {   # p: pairs(), first - second; q: the same pairs reversed. The pairs with the first level come from q
  cp = coef(p); cq = coef(q); cp = as.matrix(cp[grepl("^c\\.", names(cp))]); cq = as.matrix(cq[grepl("^c\\.", names(cq))])
  a = as.data.frame(p); b = as.data.frame(q); a$contrast = as.character(a$contrast); b$contrast = as.character(b$contrast)
  for (j in which(cp[1, ] != 0)) a[j, ] = b[which(colSums(abs(cq + cp[, j])) == 0)[1], ]
  a
}
pairwise = lapply(setNames(factors, back(factors)), function(f) tryCatch(keep_notes({   # one factor's failure (e.g. a nested design emmeans cannot grid) does not stop the others
  em = emmeans(fit, specs = f, lmer.df = "satterthwaite"); p = pairs(em, adjust = "tukey")
  if (ref_first(f)) ref_pairs(p, suppressWarnings(suppressMessages(pairs(em, adjust = "tukey", reverse = TRUE)))) else as.data.frame(p)
}, about = sprintf(" (pairwise contrasts of %s)", back(f))), error = function(e) { add_note(sprintf("NOTE: no pairwise contrasts of %s: emmeans could not compute them: %s", back(f), one_line(conditionMessage(e)))); NULL }))
pairwise = Filter(Negate(is.null), pairwise)

res = residuals(fit)
sw = tryCatch(shapiro.test(res), error = function(e) { add_note(paste("NOTE: Shapiro-Wilk not computed:", conditionMessage(e))); NULL })
diagnostics = data.frame(Test = "Shapiro-Wilk", Statistic = if (is.null(sw)) NA else unname(sw$statistic),
                         p.value = if (is.null(sw)) NA else sw$p.value, n = length(res))

# Where a term of order 1 is when its columns are 0 (an interaction's value follows from those of its parts): a factor at
# its reference level (averaged over its levels when C() or ordered() codes it so), a centred column at its mean, any
# other numeric term at 0
level_at_zero = function(i) {   # the level of factor term i whose columns are 0, NA when there is none
  z = rowSums(abs(v$mm[, attr(v$mm, "assign") == i, drop = FALSE])) == 0
  if (any(z)) as.character(eval(str2lang(v$terms$label[i]), v$frame, env)[z][1]) else NA_character_
}
at_zero = function(i) {
  l = v$terms$label[i]; e = str2lang(l); X = v$mm[, attr(v$mm, "assign") == i, drop = FALSE]
  if (v$terms$class[i] %in% c("factor", "factor function")) {
    lv = level_at_zero(i); if (is.na(lv)) sprintf("%s averaged over its levels", l) else sprintf("%s = %s", l, lv)
  } else if (is.name(e) && as.character(e) %in% centred) sprintf("%s at its mean (%.6g)", l, centres[[as.character(e)]])
  else if (ncol(X) > 1) sprintf("every column of %s at 0", l) else sprintf("%s = 0", l)
}
off = if (length(v$offsets)) paste(vapply(v$offsets, function(o) fml_dep(str2lang(o)[[2]]), ""), collapse = " + ")
of_off = if (is.null(off)) "" else sprintf(" (of %s minus %s)", label, off)   # with an offset, what the fitted values are of
noint = if (!v$intercept) {   # R's meaning of '- 1' (vegan's models always keep the intercept; lm and lmer do not)
  stopifnot(length(v$removed) > 0)   # parse_formula() records each token that removes the intercept
  rm_txt = paste(sprintf("'%s'", v$removed), collapse = " and ")
  is_fac = v$terms$order == 1 & v$terms$class %in% c("factor", "factor function")
  i1 = which(is_fac)[1]; f1 = v$terms$label[i1]
  fl = attr(stats::terms(v$formula), "factors")   # the variables (rows) of each term (columns)
  hi = v$terms$label[v$terms$order > 1]
  term_cols = function(labs) v$mm[, attr(v$mm, "assign") %in% match(labs, v$terms$label), drop = FALSE]
  value = function(x) eval(str2lang(x), v$frame, env)   # x: a variable of the formula, as terms() writes it
  is_cat = function(x) { val = value(x); is.factor(val) || is.character(val) || is.logical(val) }
  first_level = function(x) { val = value(x); if (is.logical(val)) "FALSE" else levels(droplevels(factor(val)))[1] }
  spans = function(X) ncol(X) > 0 && qr(cbind(1, X), tol = 1e-7)$rank == qr(X, tol = 1e-7)$rank   # columns that hold the intercept
  # x (a factor, or an interaction of factors) holds the intercept, and so do the columns of the other terms
  # (condition:smoking + batch - 1): the fit is the same as with the intercept, and one column or more is aliased (the
  # validator's NOTE names them). x's coefficients are its fitted values where the other columns left in the fit are 0. lm's Type III
  # test of x is the one it gets with the intercept, as the model without x still holds it: whether x's levels differ.
  # lmerTest's asks whether its coefficients are all 0. Both were checked against direct fits (the report of fix round 4).
  # NULL when the other terms do not hold the intercept, or when a column of x is the aliased one
  shared = function(x, per, of) {
    others = setdiff(v$terms$label, x)
    if (!spans(term_cols(others)) || any(colnames(term_cols(x)) %in% v$aliased)) return(NULL)
    hold = Filter(function(t) spans(term_cols(t)), others); na = length(v$aliased)
    sprintf("# NOTE: %s removes the intercept, as in R: %s is then coded with one column per %s, but the columns of %s hold the intercept as well, so the fit is the same as with it, and %s. The coefficients of %s are the fitted values%s of %s where the other columns left in the fit are 0, not differences from a reference level, and its test %s.",
            rm_txt, x, per, if (length(hold)) and_list(hold) else "the other terms",
            if (na > 1) sprintf("%d columns are aliased (see the NOTE on them)", na) else "one column is aliased (see the NOTE on it)", x, of_off, of,
            if (length(bars)) "asks whether these values are all 0, not whether they differ" else sprintf("is the one it gets with the intercept: whether %s differ, not whether they are all 0", of))
  }
  if (v$intercept_span && !is.na(f1)) {
    # f1 holds the intercept. Its coefficients are its fitted values where the columns of every other term are 0: each
    # term of order 1 where at_zero() puts it, and a variable that is only part of interactions with f1 (condition +
    # condition:smoking) where its columns in them are 0. Its Type III test asks whether such values are all 0, with the
    # other factors where that test takes them: lm's (each term dropped from the refit with sum-to-zero contrasts)
    # averages every other factor over its levels; lmerTest's, built with treatment contrasts, takes every other factor at
    # its first level. When f1 interacts with factors of order 1, it asks two things at once: whether the mean of f1's values
    # there is 0, and whether the differences between f1's levels, averaged over the levels of those factors, are 0. These
    # were checked against direct fits of lm and lmer.
    lead = sprintf("# NOTE: %s removes the intercept, as in R: %s is then coded with one column per level, so its coefficients are", rm_txt, f1)
    sh = shared(f1, "level", "its levels")
    f_others = setdiff(which(v$terms$order == 1), i1)
    loose = setdiff(rownames(fl)[rowSums(fl[, hi, drop = FALSE] > 0) > 0], v$terms$label[v$terms$order == 1])   # only part of interactions
    terms_of = function(x) colnames(fl)[fl[x, ] > 0]
    with_f1_only = vapply(loose, function(x) all(vapply(terms_of(x), function(t) sum(fl[, t] > 0) == 2 && fl[f1, t] > 0, logical(1))), logical(1))
    if (!is.null(sh)) sh
    else if (!length(f_others) && !length(loose)) sprintf("%s the means%s of its levels, not differences from a reference level, and its test asks whether those means are all 0, not whether they differ.", lead, of_off)
    else if (!all(with_f1_only))   # e.g. condition + smoking:age - 1: where each engine's test takes the other terms is not worked out here
      sprintf("%s the fitted values%s of its levels where the columns of every other term are 0, not differences from a reference level, and its test asks whether fitted values of its levels are all 0 (with the other terms where the test puts them, which can differ from those), not whether they differ.", lead, of_off)
    else {
      loose_level = function(x) {   # in f1:x, f1 has a column per level and x its contrasts: the level of x whose contrasts are 0
        z = rowSums(abs(term_cols(terms_of(x)))) == 0
        if (any(z)) as.character(value(x)[z][1]) else NA_character_
      }
      loose_at = function(x) {
        if (is_cat(x)) { lv = loose_level(x); if (is.na(lv)) sprintf("%s averaged over its levels", x) else sprintf("%s = %s", x, lv) }
        else if (is.name(str2lang(x)) && x %in% centred) sprintf("%s at its mean (%.6g)", x, centres[[x]])
        else if (NCOL(value(x)) > 1) sprintf("every column of %s at 0", x) else sprintf("%s = 0", x)
      }
      f_facs = v$terms$label[f_others[is_fac[f_others]]]; l_facs = Filter(is_cat, loose)
      ofac = data.frame(name = c(f_facs, l_facs), zero = unname(c(vapply(f_others[is_fac[f_others]], level_at_zero, ""), vapply(l_facs, loose_level, ""))),
                        first = unname(vapply(c(f_facs, l_facs), first_level, "")), inter = c(vapply(f_facs, function(l) any(fl[f1, ] > 0 & fl[l, ] > 0), logical(1), USE.NAMES = FALSE), rep(FALSE, length(l_facs))),
                        stringsAsFactors = FALSE)   # the other factors: where their columns are 0 (NA: averaged), first level, whether f1 interacts with them
      test_at = if (length(bars)) {
        moved = is.na(ofac$zero) | ofac$zero != ofac$first
        sprintf("%s at its first level (%s)", ofac$name, ofac$first)[moved]
      } else {
        moved = ofac$name[!is.na(ofac$zero)]
        if (length(moved)) sprintf("%s averaged over %s levels", and_list(moved), if (length(moved) > 1) "their" else "its")
      }
      with_at = if (length(test_at)) paste0(", with ", and_list(test_at), ",") else ""
      asks = if (length(bars) && any(ofac$inter)) sprintf("the mean of these values%s is 0 and the differences between them, averaged over the levels of %s, are 0, not only whether they differ", with_at, and_list(ofac$name[ofac$inter]))
             else sprintf("these values%s are all 0, not whether they differ", with_at)
      sprintf("%s the fitted values%s of its levels with %s, not differences from a reference level, and its test asks whether %s.",
              lead, of_off, and_list(c(vapply(f_others, at_zero, ""), vapply(loose, loose_at, ""))), asks)
    }
  } else if (v$intercept_span) {   # a term of order 2 or more holds the intercept (condition:smoking - 1): the fit is the same
    h = Filter(function(t) spans(term_cols(t)), hi)[1]
    sh = if (!is.na(h)) shared(h, "combination of levels", "those combinations")
    if (!is.na(h) && all(vapply(rownames(fl)[fl[, h] > 0], is_cat, logical(1))) && !is.null(sh)) sh
    else if (!is.na(h) && all(vapply(rownames(fl)[fl[, h] > 0], is_cat, logical(1))))
      sprintf("# NOTE: %s removes the intercept, as in R: %s is then coded with one column per combination of levels, so the fit is the same, but its coefficients are the fitted values%s of those combinations%s, not differences from a reference level, and its test asks whether they are all 0, not whether they differ.",
              rm_txt, h, of_off, if (nrow(v$terms) == 1) "" else if (all(v$terms$order[v$terms$label != h] == 1)) paste(" with", and_list(vapply(which(v$terms$label != h), at_zero, "")))
                                 else " where the columns of every other term are 0")
    else sprintf("# NOTE: %s removes the intercept, as in R, but the columns of the formula's terms still hold it, so the fit is the same; the coefficients and the tests of the terms that hold it change their meaning.", rm_txt)
  } else sprintf("# NOTE: %s removes the intercept, as in R: the model%s is forced through 0 where every numeric term is 0, which changes every estimate and test.",
                 rm_txt, if (is.null(off)) "" else sprintf(" of %s minus %s", label, off))
}
# A model without a tested term keeps its intercept (the refusal at the top). The intercept is the mean of the response,
# of the response minus the offset when there is one, and with Condition() covariates the fitted value where their
# columns are 0 (at_zero())
int_only = if (!length(tested)) {
  of_y = if (is.null(off)) label else sprintf("%s minus %s", label, off)
  rand = if (length(bars)) ", and the variance components show how its variance splits between the random effects and the residual" else ""
  if (!nrow(v$terms)) sprintf("# NOTE: the formula has no tested term, so the model is fitted with the intercept only%s: the coefficient table gives the mean of %s%s.",
                              if (is.null(off)) "" else sprintf(" and the offset %s", off), of_y, rand)
  else {
    at = vapply(which(v$terms$order == 1), at_zero, "")
    sprintf("# NOTE: the formula has no tested term, so the model is fitted with the intercept only, after the Condition() covariates (%s)%s: the intercept is the fitted value of %s with %s%s.",
            and_list(covs), if (is.null(off)) "" else sprintf(" and the offset %s", off), of_y, and_list(at), rand)
  }
}
header = c(sprintf("# alpha_lmm model '%s': %s", opt$name, metric),
           v$header,
           if (any(bad)) sprintf("# also left out: %d sample%s with a non-finite %s value (%s)", sum(bad), if (sum(bad) > 1) "s" else "",
                                 metric, paste(names(y)[bad], collapse = ", ")),
           if (logged) sprintf("# response: log1p(%s): Observed and Chao1 are modelled on log1p, i.e. log(1 + x); estimates, CIs and contrasts are on that scale", metric)
           else sprintf("# response: %s (untransformed)", metric),
           model,
           v$notes,
           v$centres$notes,
           noint,
           int_only,
           if (length(centred)) sprintf("# numeric covariates centred at their mean before fitting: %s; the intercept and the main effects of terms that interact with them are at these values, where the pairwise contrasts are; slopes and interaction tests do not change",
                                        paste(sprintf("%s (%.6g)", centred, centres), collapse = ", ")),
           if (length(notes)) paste("#", back(notes)))

round_num = function(tb) { num = vapply(tb, is.numeric, logical(1)); tb[num] = lapply(tb[num], signif, 6); tb }
# The alpha target's clean-up (rule alpha_div) deletes empty folders under data/alpha_div/, possibly the one made for this job
dir.create(dirname(opt$output), recursive = TRUE, showWarnings = FALSE)
con = file(opt$output, "w")
writeLines(header, con)
put = function(title, tb = NULL) {
  writeLines(c("", paste("##", title)), con)
  if (!is.null(tb)) write.table(round_num(tb), con, sep = "\t", quote = FALSE, row.names = FALSE)
}
if (nrow(aov)) put(titles[["aov"]], aov) else put(sprintf("%s: none (the formula has no tested term)", titles[["aov"]]))
put(sprintf("Fixed-effect coefficients (95%% CI: estimate +/- t(0.975, df) x SE, %s)", titles[["df"]]), coefs)
for (v in names(pairwise)) put(sprintf("Pairwise contrasts: %s (emmeans, Tukey-adjusted p-values%s)", v, titles[["emm"]]), pairwise[[v]])
if (!length(pairwise)) put(if (length(factors)) "Pairwise contrasts: none (emmeans could not compute them; see the NOTE above)" else "Pairwise contrasts: none (no factor terms in the formula)")
put("Random effects (variance components)", varcomp)
put("Residual diagnostics (Shapiro-Wilk test of the residuals for normality)", diagnostics)
close(con)
