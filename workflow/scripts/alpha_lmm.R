#!/usr/local/bin/Rscript --vanilla
# Linear mixed model (lmerTest::lmer, random intercept) of one alpha diversity metric, or a linear model (lm) when no
# random effect is given. Writes the Type III ANOVA, the fixed-effect coefficients with 95% CI, emmeans Tukey contrasts
# for the factor terms, the variance components and a Shapiro-Wilk test of the residuals.
set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))
suppressWarnings(suppressMessages(library(lmerTest)))
suppressWarnings(suppressMessages(library(emmeans)))
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(if (length(here)) dirname(normalizePath(here)) else ".", "model_utils.R"))

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="Alpha diversity file from rule alpha_div_calc (Samples, then the metric)"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file"),
  make_option(c("-f", "--formula"), type="character", default=NULL, help="Right-hand side of the fixed effects, e.g. 'condition + age'"),
  make_option(c("-r", "--random"), type="character", default="", help="Mapping column for a random intercept, e.g. subject_ID; empty = lm"),
  make_option(c("-n", "--name"), type="character", default="", help="Model name (used in messages)"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Output text file")
)
opt = parse_args(OptionParser(option_list=option_list))
if (is.null(opt$input) || is.null(opt$mapping) || is.null(opt$output)) stop("-i, -m and -o are required.", call.=FALSE)
key = paste0("config key alpha_models", if (nzchar(opt$name)) paste0(" (model '", opt$name, "')"))
fail = function(msg, k) stop(msg, " (", key, ": ", k, ").", call.=FALSE)
if (is.null(opt$formula) || !nzchar(trimws(opt$formula))) fail("No model formula given", "formula")
if (!length(attr(terms(as.formula(paste("~", opt$formula))), "term.labels")))
  fail(sprintf("The formula '%s' has no terms to test, e.g. condition + age", opt$formula), "formula")
random = trimws(opt$random)

map = read_mapping(opt$mapping)
for (k in c("formula", "random")) {
  absent = setdiff(if (k == "formula") model_vars(opt$formula) else random[nzchar(random)], colnames(map))
  if (length(absent)) fail(paste0("Column '", paste(absent, collapse="', '"), "' is not in the mapping file"), k)
}

# phyloseq::estimate_richness() passes Observed, Chao1 and ACE through data.frame(), which rewrites non-syntactic sample
# IDs with make.names() ("P-01" -> "P.01", "1A" -> "X1A"). Map those back to the mapping-file IDs when that is unambiguous.
restore_ids = function(ids, map_ids) {
  syn = make.names(map_ids)
  uniq = !(duplicated(syn) | duplicated(syn, fromLast = TRUE))
  hit = !(ids %in% map_ids) & ids %in% syn[uniq]
  ids[hit] = map_ids[uniq][match(ids[hit], syn[uniq])]
  ids
}
alpha = read.delim(opt$input, check.names = FALSE, stringsAsFactors = FALSE)
metric = colnames(alpha)[2]
ids = restore_ids(as.character(alpha[[1]]), map$SampleID)
y = setNames(alpha[[2]], ids)
bad = !is.finite(y)   # e.g. InvSimpson of an empty sample is Inf; lm/lmer would otherwise drop NaN silently or fail on Inf

# prepare_model() keeps the samples with a value in every model column and stops when fewer than 3 are left, without
# saying why: name the columns whose missing values cause it (unknown sample IDs are left to prepare_model to report)
cols = unique(c(model_vars(opt$formula), random[nzchar(random)]))
if (length(cols) && all(ids %in% map$SampleID)) {
  rows = map[match(ids[!bad], map$SampleID), cols, drop = FALSE]
  n_ok = sum(complete.cases(rows))
  if (n_ok < 3) {
    nmiss = colSums(is.na(rows))
    gaps = cols[nmiss > 0]
    if (!length(gaps)) stop(sprintf("Only %d sample(s) have a finite %s value; at least 3 are needed.", nrow(rows), metric), call.=FALSE)
    fail(sprintf("Only %d of the %d samples have a value in every column of the model (at least 3 are needed). Missing values: %s",
                 n_ok, nrow(rows), paste(sprintf("'%s' in %s", gaps, ifelse(nmiss[gaps] == nrow(rows), sprintf("all %d samples", nrow(rows)),
                                                                     nmiss[gaps])), collapse = ", ")),
         paste(unique(ifelse(gaps == random, "random", "formula")), collapse = "/"))
  }
}

mod = prepare_model(map, ids[!bad], opt$formula, blocks = random, name = opt$name, key = "alpha_models")
logged = metric %in% c("Observed", "Chao1")
label = if (logged) sprintf("log1p(%s)", metric) else metric
d = mod$map
# read.delim reads TRUE/FALSE columns as logical: make them factors like the text columns, so that they get sum-to-zero
# contrasts in the lm Type III tests and pairwise contrasts of their own
d[] = lapply(d, function(x) if (is.logical(x)) factor(x) else x)
d = droplevels(d)
d$.alpha = unname(if (logged) log1p(y[mod$ids]) else y[mod$ids])
fixed = paste(".alpha ~", opt$formula)
fml = as.formula(fixed)

# Warnings and messages of the fits (convergence, singular fit, emmeans notes) go to the output header, and to the log
# at once, so that they are not lost if a later step fails
notes = character()
add_note = function(txt) { notes <<- c(notes, txt); cat(txt, "\n", sep = "", file = stderr()) }
one_line = function(x) gsub("\\s*\n\\s*", " ", trimws(x))
keep_notes = function(expr) withCallingHandlers(expr,
  warning = function(w) { add_note(paste("WARNING:", one_line(conditionMessage(w)))); invokeRestart("muffleWarning") },
  message = function(m) { add_note(sub("^(NOTE: )?", "NOTE: ", one_line(conditionMessage(m)))); invokeRestart("muffleMessage") })

# The fixed-effect variables as the model sees them: mapping columns (condition) or expressions of them (factor(visit),
# log(age)). Column i of model_frame() is the expression vexpr[[i]], which uses the mapping columns vcols[[i]].
tt = terms(fml)
vexpr = as.list(attr(tt, "variables"))[-(1:2)]
vcols = lapply(vexpr, all.vars)
model_frame = function() suppressWarnings(model.frame(fml, data = d, na.action = na.pass))[-1]   # e.g. NaNs of log(): checked below
mf = model_frame()
is_cat = vapply(mf, function(x) is.factor(x) || is.logical(x) || is.character(x), logical(1))
term_name = function(i) if (is.name(vexpr[[i]])) sprintf("Column '%s'", vcols[[i]]) else
  sprintf("'%s' (column '%s')", names(mf)[i], paste(vcols[[i]], collapse = "', '"))
# Designs that lm/lmer would reject with an error naming neither the column nor the config key
for (i in seq_along(mf)) {
  x = mf[[i]]
  if (is_cat[i] && length(unique(x)) < 2)
    fail(sprintf("%s has only one level ('%s') among the %d samples used, so it cannot be a model term", term_name(i),
                 as.character(unique(x)), nrow(d)), "formula")
  if (is.numeric(x) && any(!is.finite(x)))   # e.g. log(0); lm/lmer would drop NaN silently or fail on Inf
    fail(sprintf("%s is not a finite number for %d of the %d samples used", term_name(i), sum(!is.finite(x)), nrow(d)), "formula")
  if (is.numeric(x) && NCOL(x) == 1 && length(unique(x)) < 2)
    fail(sprintf("%s has the same value (%s) in all %d samples used, so its effect cannot be estimated", term_name(i), format(x[1]), nrow(d)), "formula")
}
if (nzchar(random)) {
  g = factor(d[[random]])
  if (nlevels(g) < 2)
    fail(sprintf("The random-effect column '%s' has only one level ('%s') among the %d samples used, so it cannot be a random effect; set random: \"\" for a model without one",
                 random, levels(g), nrow(d)), "random")
  if (nlevels(g) >= nrow(d))
    fail(sprintf("The random-effect column '%s' has a different value for each of the %d samples used, so its random intercept cannot be told apart from the residual; with one sample per %s, set random: \"\" (an ordinary linear model)",
                 random, nrow(d), random), "random")
}

# Numeric columns used as they are in the formula are centred at their mean. The intercept and the main effects of the
# terms they interact with (Type III tests and coefficients) are then at the mean covariate value, where emmeans takes the
# pairwise contrasts, and not at 0, which can be far outside the data (age 0). Slopes, interaction tests, the contrasts and
# the fit itself do not change. Columns also used inside an expression (log(age)) and the random-effect column are left as
# they are; the warning below covers them.
bare = vapply(vexpr, is.name, logical(1))
centred = setdiff(as.character(unlist(vcols[bare])), c(as.character(unlist(vcols[!bare])), random))
centred = centred[vapply(centred, function(v) is.numeric(d[[v]]), logical(1))]
centres = vapply(centred, function(v) mean(d[[v]]), numeric(1))
for (v in centred) d[[v]] = d[[v]] - centres[[v]]

# A numeric term of an interaction that is still not centred, e.g. log(age): the main effects of its partners are at 0 of it
fac = attr(tt, "factors"); ord = attr(tt, "order")
if (any(ord > 1)) {
  mf = model_frame()
  for (i in which(vapply(mf, is.numeric, logical(1)))) {
    x = as.matrix(mf[[i]])
    inter = which(ord > 1 & fac[i + 1, ] > 0)   # row 1 of fac is the response
    if (!length(inter) || all(abs(colMeans(x)) <= 1e-6 * apply(x, 2, sd))) next
    partners = setdiff(rownames(fac)[rowSums(fac[, inter, drop = FALSE] > 0) > 0], rownames(fac)[i + 1])
    add_note(sprintf("WARNING: %s is in an interaction (%s) but is not centred, so the main effects of %s are tested and estimated at %s = 0%s, not at its mean. Write scale(%s, scale = FALSE) in the formula to put them at its mean.",
                     names(mf)[i], paste(colnames(fac)[inter], collapse = ", "), paste(partners, collapse = ", "), names(mf)[i],
                     if (ncol(x) == 1) sprintf(" (observed range %.4g to %.4g, mean %.4g)", min(x), max(x), mean(x)) else "", names(mf)[i]))
  }
}

# Pairwise contrasts for every factor term: text and TRUE/FALSE columns, and columns made factors in the formula (factor(visit))
coerced = function(e) is.call(e) && deparse(e[[1]]) %in% c("factor", "as.factor", "ordered", "as.ordered") && length(all.vars(e)) == 1
factors = unique(as.character(unlist(lapply(which(is_cat), function(i) if (is.name(vexpr[[i]]) || coerced(vexpr[[i]])) vcols[[i]]))))

if (nzchar(random)) {
  fit = keep_notes(lmerTest::lmer(as.formula(paste0(fixed, " + (1 | `", random, "`)")), data = d))
  if (!inherits(fit, "lmerModLmerTest")) stop("lmerTest could not compute Satterthwaite degrees of freedom for this model (see the notes above).", call.=FALSE)
  a = keep_notes(anova(fit, type = "III", ddf = "Satterthwaite"))
  aov = data.frame(Term = rownames(a), a, check.names = FALSE)
  vc = as.data.frame(VarCorr(fit))
  varcomp = data.frame(Group = vc$grp, Name = ifelse(is.na(vc$var1), "", vc$var1), Variance = vc$vcov, Std.Dev. = vc$sdcor, check.names = FALSE)
  model = sprintf("# model: lmerTest::lmer(%s ~ %s + (1 | %s)), REML; %s: %d groups", label, opt$formula, random, random, ngrps(fit)[[1]])
  titles = c(aov = "Type III ANOVA (Satterthwaite's method for the denominator df)", df = "Satterthwaite df", emm = "; Satterthwaite df")
} else {
  fit = keep_notes(lm(fml, data = d))
  # Type III: each term dropped from the full model refitted with sum-to-zero contrasts for every factor (text, TRUE/FALSE
  # and factor(x) terms alike), so that a main effect involved in an interaction is not tested at the reference level of
  # the other factor (treatment coding)
  sum_coded = function(expr) { op = options(contrasts = c("contr.sum", "contr.poly")); on.exit(options(op)); expr }
  sum_fit = sum_coded(lm(fml, data = d))
  dr = keep_notes(drop1(sum_fit, scope = ~ ., test = "F"))[-1, , drop = FALSE]
  aov = data.frame(Term = rownames(dr), `Sum Sq` = dr[["Sum of Sq"]], `Mean Sq` = dr[["Sum of Sq"]] / dr$Df, NumDF = dr$Df,
                   DenDF = df.residual(sum_fit), `F value` = dr[["F value"]], `Pr(>F)` = dr[["Pr(>F)"]], check.names = FALSE)
  varcomp = data.frame(Group = "Residual", Name = "", Variance = sigma(fit)^2, Std.Dev. = sigma(fit), check.names = FALSE)
  model = sprintf("# model: lm(%s ~ %s) (no random effect)", label, opt$formula)
  titles = c(aov = "Type III ANOVA (F tests, each term dropped from the full model with sum-to-zero contrasts)", df = "residual df", emm = "")
}

cf = as.data.frame(coef(summary(fit)), check.names = FALSE)
if (is.null(cf$df)) cf$df = df.residual(fit)
coefs = data.frame(Term = rownames(cf), cf[, c("Estimate", "Std. Error", "df", "t value", "Pr(>|t|)")], check.names = FALSE)
half = qt(0.975, coefs$df) * coefs[["Std. Error"]]
coefs[["2.5 %"]] = coefs$Estimate - half
coefs[["97.5 %"]] = coefs$Estimate + half

pairwise = lapply(setNames(factors, factors), function(v)
  as.data.frame(keep_notes(pairs(emmeans(fit, specs = v, lmer.df = "satterthwaite"), adjust = "tukey"))))

res = residuals(fit)
sw = tryCatch(shapiro.test(res), error = function(e) { add_note(paste("NOTE: Shapiro-Wilk not computed:", conditionMessage(e))); NULL })
diagnostics = data.frame(Test = "Shapiro-Wilk", Statistic = if (is.null(sw)) NA else unname(sw$statistic),
                         p.value = if (is.null(sw)) NA else sw$p.value, n = length(res))

header = c(sprintf("# alpha_lmm model '%s': %s", opt$name, metric),
           mod$header,
           if (any(bad)) sprintf("# also left out: %d sample%s with a non-finite %s value (%s)", sum(bad), if (sum(bad) > 1) "s" else "",
                                 metric, paste(names(y)[bad], collapse = ", ")),
           if (logged) sprintf("# response: log1p(%s): Observed and Chao1 are modelled on log1p, i.e. log(1 + x); estimates, CIs and contrasts are on that scale", metric)
           else sprintf("# response: %s (untransformed)", metric),
           model,
           if (length(centred)) sprintf("# numeric covariates centred at their mean before fitting: %s; the intercept and the main effects of terms that interact with them are at these values, where the pairwise contrasts are; slopes and interaction tests do not change",
                                        paste(sprintf("%s (%.6g)", centred, centres), collapse = ", ")),
           if (length(notes)) paste("#", notes))

round_num = function(tb) { num = vapply(tb, is.numeric, logical(1)); tb[num] = lapply(tb[num], signif, 6); tb }
# The alpha target's clean-up (rule alpha_div) deletes empty folders under data/alpha_div/, possibly the one made for this job
dir.create(dirname(opt$output), recursive = TRUE, showWarnings = FALSE)
con = file(opt$output, "w")
writeLines(header, con)
put = function(title, tb = NULL) {
  writeLines(c("", paste("##", title)), con)
  if (!is.null(tb)) write.table(round_num(tb), con, sep = "\t", quote = FALSE, row.names = FALSE)
}
put(titles[["aov"]], aov)
put(sprintf("Fixed-effect coefficients (95%% CI: estimate +/- t(0.975, df) x SE, %s)", titles[["df"]]), coefs)
for (v in names(pairwise)) put(sprintf("Pairwise contrasts: %s (emmeans, Tukey-adjusted p-values%s)", v, titles[["emm"]]), pairwise[[v]])
if (!length(pairwise)) put("Pairwise contrasts: none (no factor terms in the formula)")
put("Random effects (variance components)", varcomp)
put("Residual diagnostics (Shapiro-Wilk test of the residuals for normality)", diagnostics)
close(con)
