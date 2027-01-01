#!/usr/local/bin/Rscript --vanilla
# Taxon association with one clinical variable (MaAsLin 3; TSS normalization, LOG transform), adjusted for the terms of
# a model formula (transforms, interactions, also with the variable, random intercepts and slopes, strata(), group(),
# ordered()), or for the covariates and random intercept of the legacy keys, which are read as that formula. Writes the
# variable's abundance and prevalence associations (its main effect, and each interaction with it as a term of its own)
# and a coefficient plot of the main-effect features with q < 0.25.
set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))
suppressWarnings(suppressMessages(library(maaslin3)))
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(splines)))   # ns() and bs() in formulas
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(if (length(here)) dirname(normalizePath(here)) else ".", "model_utils.R"))

option_list = list(
  make_option("--reference_levels", type="character", default="", help="Config key reference_levels for the columns of the model, as the rule passes it: URL-encoded <column>=<level> pairs, each followed by '&' [default none]"),
  make_option(c("-i", "--input"), type="character", default=NULL, help="Feature table, features x samples (data/tsv/{sample}.tsv)"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file; the first column is the sample ID"),
  make_option(c("-v", "--variable"), type="character", default=NULL, help="Clinical variable (a mapping column)"),
  make_option(c("-c", "--covariates"), type="character", default="", help="Comma-separated covariate columns [default none]"),
  make_option(c("-f", "--formula"), type="character", default="", help="Right-hand side of the covariates' model formula, e.g. \"age + smoking + (1 | subject_ID)\"; replaces --covariates and --random_effect [default none]"),
  make_option(c("-r", "--random_effect"), type="character", default="", help="Mapping column for a random intercept, e.g. subject_ID [default none]"),
  make_option(c("-p", "--min_prevalence"), type="double", default=0.1, help="Keep features present in more than this fraction of samples [default %default]"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Output table of associations (tsv)"),
  make_option(c("-s", "--svg"), type="character", default=NULL, help="Output coefficient plot (svg)"),
  make_option(c("-x", "--width"), type="double", default=16, help="SVG width [default %default]"),
  make_option(c("-y", "--height"), type="double", default=8, help="SVG height [default %default]")
)
opt = parse_args(OptionParser(option_list=option_list))
if (is.null(opt$input) || is.null(opt$mapping) || is.null(opt$output) || is.null(opt$svg)) stop("-i, -m, -o and -s are required.", call.=FALSE)
key = function(k) paste0("config key clinical_association: ", k)
arg = function(x) if (is.null(x) || is.na(x)) "" else trimws(x)
variable = arg(opt$variable)
random = arg(opt$random_effect)
covariates = setdiff(unique(trimws(strsplit(arg(opt$covariates), ",", fixed=TRUE)[[1]])), c("", variable))
form = arg(opt$formula)
if (!nzchar(variable)) stop("No clinical variable given (", key("variables"), ").", call.=FALSE)
if (is.na(opt$min_prevalence) || opt$min_prevalence < 0 || opt$min_prevalence >= 1)
  stop("min_prevalence must be at least 0 and below 1 (", key("min_prevalence"), "), got ", opt$min_prevalence, ".", call.=FALSE)
if (nzchar(form) && (length(covariates) || nzchar(random)))
  stop("Set either formula, or covariates and random_effect, not both; e.g. formula: \"age + smoking + (1 | subject_ID)\" (", key("formula"), ").", call.=FALSE)
legacy = !nzchar(form)

# ---- inputs ------------------------------------------------------------------
read_features = function(f) {  # `biom convert --to-tsv` layout: optional "# ..." comment line, "#OTU ID" header, features x samples
  l = readLines(f, warn=FALSE)
  read.delim(text = l[!grepl("^# ", l)], quote = "", comment.char = "", check.names = FALSE, row.names = 1)
}
counts = read_features(opt$input)
empty = colnames(counts)[colSums(counts) == 0]        # samples without reads: MaAsLin 3 would take every feature as absent from them
counts = counts[, !colnames(counts) %in% empty, drop = FALSE]
map = read_mapping(opt$mapping, id = NULL)   # the ID column keeps the file's name, which messages use

checks = list(list("variables", variable))
if (legacy) checks = c(checks, list(list("covariates", covariates), list("random_effect", random[nzchar(random)])))
for (k in checks) {
  absent = setdiff(k[[2]], colnames(map))
  if (length(absent)) stop("Column '", paste(absent, collapse="', '"), "' is not in the mapping file ", opt$mapping, " (", key(k[[1]]), ").", call.=FALSE)
}
if (nzchar(random) && random %in% c(variable, covariates))
  stop("'", random, "' cannot be both the random effect and a variable or covariate (", key("random_effect"), ").", call.=FALSE)

unknown = setdiff(colnames(counts), map[[1]])
if (length(unknown)) stop("Samples not found in the mapping file: ", paste(head(unknown, 5), collapse=", "), call.=FALSE)
one_row_each(colnames(counts), map[[1]])

# ---- the model formula ------------------------------------------------------------
# The legacy keys are the formula `a` + `b` + (1 | `g`). The model of the variable is <variable> + <formula>; the
# variable may also appear in the formula as a bare term (the same term), in an interaction, in a random slope, or as
# factor(v), group(v) or ordered(v), which then stands for the variable (M45).
if (legacy) form = paste(c(sprintf("`%s`", covariates), if (nzchar(random)) sprintf("(1 | `%s`)", random)), collapse = " + ")
where = key(if (legacy) "covariates/random_effect" else "formula")
vq = fml_dep(as.name(variable))                       # the variable as R writes it in a formula
P = if (nzchar(form)) parse_formula(form, colnames(map), "maaslin3", where, map)
m45 = function(txt) stop(sprintf("The clinical variable %s is used inside '%s' in the formula. The variable is always added as a term of its own; it can be part of an interaction or of a random slope, or be written as factor(%s), group(%s) or ordered(%s), but not inside another function, special term or random-effect grouping. Remove '%s', or add a mapping column for the transformed variable and list that column under variables (%s).",
                             variable, txt, vq, vq, vq, txt, where), call. = FALSE)
uses = function(txt) variable %in% all.vars(str2lang(txt))
vform = vq; vkind = "bare"                            # the variable's term: vq, factor(v), group(v) or ordered(v)
if (!is.null(P)) {
  if (nzchar(P$fixed)) for (r in rownames(attr(fml_terms(P$fixed), "factors"))) if (uses(r) && r != vq) {
    e = str2lang(r)
    if (is.call(e) && deparse(e[[1]]) %in% c("factor", "as.factor") && length(e) == 2 && identical(e[[2]], as.name(variable)) && vkind %in% c("bare", "factor")) { vform = r; vkind = "factor" }
    else m45(r)
  }
  if (vkind == "factor" && nzchar(P$fixed) && vq %in% rownames(attr(fml_terms(P$fixed), "factors"))) m45(vform)
  for (cv in P$covariates) if (uses(cv)) m45(sprintf("Condition(%s)", cv))
  for (b in P$bars) {
    if (variable %in% b$group_vars) m45(b$source)
    if (length(b$lhs_vars)) for (r in rownames(attr(fml_terms(b$lhs), "factors"))) if (uses(r) && (r != vq || vkind == "factor")) m45(b$text)
  }
  for (x in P$specials) if (variable %in% x$vars) {
    if (x$name %in% c("group", "ordered") && identical(x$inner, vq) && vkind == "bare") { vform = x$text; vkind = x$name }
    else m45(x$text)
  }
}
# A formula whose top operator binds more loosely than + (age > 50, !x) is put in brackets, so that + does not join it
loose = !is.null(P) && { e0 = str2lang(P$rhs); is.call(e0) && is.name(e0[[1]]) && as.character(e0[[1]]) %in% c("<", ">", "<=", ">=", "==", "!=", "!", "&", "&&") }
full = if (vkind %in% c("group", "ordered")) form else paste(c(vform, if (nzchar(form)) (if (loose) sprintf("(%s)", P$rhs) else form)), collapse = " + ")
Pv = parse_formula(full, colnames(map), "maaslin3", where, map)

used = unique(c(variable, Pv$vars))
md = map[match(colnames(counts), map[[1]]), used, drop=FALSE]
for (l in stray_text(md, own_columns(Pv))) message(sub("^# ", "", l))   # before the text columns become factors

# complete cases only; say how many samples were dropped and why
ok = complete.cases(md)
miss = used[vapply(used, function(v) anyNA(md[[v]]), logical(1))]
message(n_line(sum(ok), sum(!ok), miss, empty))
md_all = md                                           # every sample, for the stop of a reference level whose samples were left out
md = md[ok, , drop=FALSE]
counts = counts[, ok, drop=FALSE]
if (nrow(md) < 3) stop("Fewer than 3 samples have values for ", paste(used, collapse=", "), ".", call.=FALSE)
# Text columns become factors (reference = first level in formula_levels() order, the same on every machine); TRUE/FALSE
# columns stay logical, so that functions of them (as.numeric(), ifelse()) see TRUE and FALSE. Numeric columns stay
# numeric, also when they are a random-effect or strata() grouping: each grouping gets a factor column of its own below
# (R<k>_), so that a column used as a grouping and outside it keeps its meaning there (a numeric visit is a slope in
# visit + (1 | subject_ID/visit), as in lm and lmer). as_grouping() gives the levels of a grouping: a factor keeps its
# own, numbers are in numeric order, as factor() and 0671b00 put them, and other values in formula_levels() order.
# lme4's last digits depend on the order of a grouping's levels.
as_grouping = function(x) if (is.factor(x)) droplevels(x) else if (is.numeric(x)) factor(x) else factor(as.character(x), levels = formula_levels(x))
# Config key reference_levels (Task 11e): a listed text column that the model uses other than only as a grouping, and
# not inside ordered(), C() or a function that reads the order of its levels (as.numeric() ...), gets its reference
# level first (reference_in_formula()), then as_grouping()'s order; a column used only inside relevel() keeps the usual
# order. Numeric and TRUE/FALSE columns stay as they are (the validator writes their NOTE, or stops), and each
# grouping's own column (R<k>_, below) keeps as_grouping()'s order whatever the key names: the key affects no grouping
# (ruling 3). The level must be a value in these samples (ruling 4).
refs = reference_levels_arg(opt$reference_levels)
rif = reference_in_formula(Pv, refs, md); eff = rif$refs; ord = eff[!names(eff) %in% rif$own]
if (vkind == "bare" && variable %in% names(eff) && is.logical(md[[variable]]) && identical(reference_value(md[[variable]], eff[[variable]]), "TRUE"))
  stop("Column '", variable, "' is TRUE/FALSE, and a TRUE/FALSE clinical variable gets FALSE as its reference level, so the reference level TRUE that config key reference_levels names for it cannot apply: recode the column as text (e.g. no/yes) to choose its reference (", key("variables"), ").", call.=FALSE)
for (v in names(eff)) reference_order(md[[v]], v, eff, where, why = reference_left_out(md_all[[v]], eff[[v]], ok, md_all))
for (v in used) if (is.character(md[[v]])) md[[v]] = if (!v %in% names(ord)) as_grouping(md[[v]]) else
  factor(as.character(md[[v]]), levels = union(reference_order(md[[v]], v, ord, where)[1], levels(as_grouping(md[[v]]))))
md = droplevels(md)
for (v in c(variable, if (legacy) covariates))
  if (length(unique(md[[v]])) < 2)
    stop("Column '", v, "' has fewer than 2 distinct values in the ", nrow(md), " samples analysed (", key(if (v == variable) "variables" else "covariates"), ").", call.=FALSE)
if (legacy && nzchar(random) && length(unique(md[[random]])) == nrow(md))
  stop("Random effect '", random, "' has one sample per level; a random intercept needs repeated samples (", key("random_effect"), ").", call.=FALSE)
if (!any(rowSums(counts > 0) > ncol(counts) * opt$min_prevalence))  # maaslin3's own prevalence filter
  stop("No feature is present in more than ", opt$min_prevalence * 100, "% of the ", ncol(counts), " samples (", key("min_prevalence"), ").", call.=FALSE)

V = validate_formula(full, md, "maaslin3", where, refs = refs)      # M13m, M14, M20-M24, M41, M48 ...
notes = c(V$notes, V$centres$notes)
if (!V$intercept) {                                    # a factor holds the intercept (else validate_formula stopped: M13m)
  stopifnot(length(V$removed) > 0)                     # parse_formula() records each token that removes the intercept
  f1 = V$terms$label[V$terms$order == 1 & V$terms$class %in% c("factor", "factor function")][1]
  notes = c(notes, sprintf("# NOTE: %s was removed: MaAsLin 3 needs an intercept, and %s already holds it, so the fitted model is the same.",
                           paste(sprintf("'%s'", V$removed), collapse = " and "), if (is.na(f1)) "the formula" else f1))
}

# ---- safe columns: MaAsLin 3 sees only plain names, computed here -----------------------
# V1_ the variable, C<k>_ bare columns, K<k>_ computed expressions (a basis gives K<k>a_, K<k>b_, ...), R<k>_ groupings
# (random effects and strata(), each a factor column of its own, apart from any other use of the same column).
# MaAsLin 3 1.2.0 would take functions of its own z-scores (log(age) of z-scores is NaN), read I(a | b) as a random
# effect, lose the value of a backticked name and fail on ns() and ||. Numeric columns are z-scored here (standardize =
# FALSE below), centred at their mean only where validate_formula() allows it (V$centres: never in a random slope, an
# offset or inside a function, and only while the model keeps its span, C7); the others, and computed numeric terms, are
# divided by their SD only, so that the model is the one written.
# The `_` ends every name, so that no name begins another (C1_ and C12_), as MaAsLin 3 assigns rows by prefix.
env = formula_env(); fr = V$frame
sid = paste0("S", seq_len(ncol(counts)))
meta = data.frame(row.names = sid); info = list(); safe = character(); gsafe = character(); nk = c(C = 0, K = 0, R = 0)
centrable = names(V$centres$centres)
add = function(txt, prefix = NULL, as_factor = FALSE) {  # the safe name of the variable expression `txt`
  if (!is.na(safe[txt])) return(safe[[txt]])
  e = str2lang(txt); x = eval(e, fr, env)
  if (as_factor && !is.factor(x)) x = factor(x)          # group() and ordered() of a numeric column: its values are levels
  if (is.null(prefix)) prefix = if (identical(txt, vform) || (vkind != "factor" && identical(txt, vq))) "V" else if (is.name(e)) "C" else "K"
  nm = if (prefix == "V") "V1_" else { nk[[prefix]] <<- nk[[prefix]] + 1; sprintf("%s%d_", prefix, nk[[prefix]]) }
  if (is.logical(x)) x = factor(x, levels = c(FALSE, TRUE)[c(FALSE, TRUE) %in% x])
  if (is.character(x)) x = factor(x, levels = formula_levels(x))
  if (inherits(x, "AsIs")) class(x) = setdiff(class(x), "AsIs")
  if (is.factor(x)) {
    x = droplevels(x); attr(x, "levels") = make.unique(gsub("[\t\r\n]+", " ", levels(x)))   # a level in two lines, as Excel writes it, would cut the rows of our table, and fit_m3() misreads a double quote before a tab
    meta[[nm]] <<- unname(x); info[[nm]] <<- list(kind = "factor", text = txt, ref = levels(x)[1], levels = levels(x))
  } else if (NCOL(x) > 1) {
    cn = paste0(sub("_$", "", nm), c(letters, LETTERS)[seq_len(ncol(x))], "_")
    for (j in seq_len(ncol(x))) { meta[[cn[j]]] <<- unname(x[, j]); info[[cn[j]]] <<- list(kind = "basis", text = txt, j = j) }
    nm = sprintf("(%s)", paste(cn, collapse = " + "))
  } else {
    x = as.vector(x); s = stats::sd(x)
    if (!is.finite(s) || s == 0) stop(sprintf("%s has the same value (%s) in all %d samples used, so its effect cannot be estimated (%s).",
                                             if (is.name(e)) sprintf("Column '%s'", txt) else sprintf("'%s'", txt), format(x[1]), length(x), where), call. = FALSE)
    centre = is.name(e) && as.character(e) %in% centrable   # txt has the backticks of a name such as `age yrs`; centrable has none
    meta[[nm]] <<- if (centre) as.vector(scale(x)) else x / s   # scale(): MaAsLin 3's own z-scores, to the last bit
    info[[nm]] <<- list(kind = "numeric", text = txt, sd = s, centred = centre)
  }
  safe[txt] <<- nm
  nm
}
fr_g = fr                                              # Task 11e: the groupings see each listed column in as_grouping()'s order (ruling 3)
for (v in intersect(names(ord), colnames(fr_g))) if (is.factor(fr_g[[v]])) fr_g[[v]] = as_grouping(as.character(fr_g[[v]]))
grouping = function(g) {                               # the R<k>_ factor of a grouping as written (subject_ID, subject_ID:visit, factor(visit))
  if (is.na(gsafe[g])) {
    parts = lapply(grouping_parts(g), function(p) eval(p, fr_g, env))
    nk[["R"]] <<- nk[["R"]] + 1; nm = sprintf("R%d_", nk[["R"]])
    meta[[nm]] <<- if (length(parts) == 1) as_grouping(parts[[1]]) else interaction(lapply(parts, as_grouping), drop = TRUE, sep = ":")
    gsafe[g] <<- nm
  }
  gsafe[[g]]
}
tt = stats::terms(V$formula); fac = attr(tt, "factors"); labs = attr(tt, "term.labels")
vrow = if (vkind %in% c("bare", "factor")) vform else NA_character_
if (!is.na(vrow) && !vrow %in% labs)
  stop(sprintf("The formula removes the term of clinical variable %s, which is always a term of its own; remove '- %s' from the formula (%s).", variable, vrow, where), call. = FALSE)
fixed_safe = vapply(labs, function(l) paste(vapply(rownames(fac)[fac[, l] > 0], add, ""), collapse = ":"), "")
spec_safe = vapply(Pv$specials, function(x) {
  if (x$name == "strata") return(sprintf("strata(%s)", grouping(x$inner)))
  sprintf("%s(%s)", x$name, add(x$inner, as_factor = TRUE))
}, "")
bars = expand_double_bars(V$bars)                      # MaAsLin 3 cannot read ||
rgroup = list()                                       # R<k>_ -> the grouping as written
bar_safe = unlist(lapply(bars, function(b) {
  tl = fml_terms(b$lhs); l2 = attr(tl, "term.labels"); f2 = attr(tl, "factors")
  lhs = paste(c(if (attr(tl, "intercept") == 1) "1" else "0", vapply(l2, function(l) paste(vapply(rownames(f2)[f2[, l] > 0], add, ""), collapse = ":"), "")), collapse = " + ")
  vapply(b$groups, function(g) { nm = grouping(g); rgroup[[nm]] <<- g; sprintf("(%s | %s)", lhs, nm) }, "")
}))
for (r in names(rgroup)) if (nlevels(meta[[r]]) >= nrow(meta))   # a random intercept needs groups with two or more samples
  stop(sprintf("The random-effect grouping '%s' has a different value for each of the %d samples used, so its random effect cannot be told apart from the residual; remove the random effect (%s).",
               rgroup[[r]], nrow(meta), where), call. = FALSE)
safe_formula = paste("~", paste(c(fixed_safe, spec_safe, bar_safe), collapse = " + "))
fixed_formula = paste("~", paste(c(fixed_safe, spec_safe), collapse = " + "))

# The reported columns: the variable's main effect and every interaction with it, matched by name (MaAsLin 3's `name`
# is the column of the model matrix) and mapped to their term as written through `assign`. A basis such as poly(age, 2) is
# one term as written, but one for each of its columns here (K1a_, K1b_), so the terms are matched by their variables
tS = stats::terms(stats::as.formula(paste("~", if (length(fixed_safe)) paste(fixed_safe, collapse = " + ") else "1"))); facS = attr(tS, "factors")
mmS = stats::model.matrix(tS, meta)
as_written = vapply(seq_along(attr(tS, "term.labels")), function(j) {
  vars = vapply(rownames(facS)[facS[, j] > 0], function(n) info[[n]]$text, "")
  which(vapply(labs, function(l) setequal(rownames(fac)[fac[, l] > 0], vars), logical(1)))
}, integer(1))
asg = c(0L, as_written)[attr(mmS, "assign") + 1]
vterms = if (is.na(vrow)) integer() else which(fac[vrow, ] > 0)
report = setNames(labs[asg[asg %in% vterms]], colnames(mmS)[asg %in% vterms])
main_label = if (is.na(vrow)) vform else labs[vterms[1]]
if (vkind == "group") report = c(V1_ = vform)
if (vkind == "ordered") report = setNames(rep(vform, nlevels(meta$V1_) - 1), paste0("V1_", levels(meta$V1_)[-1]))
alias_v = intersect(colnames(V$mm)[attr(V$mm, "assign") %in% vterms], V$aliased)
if (length(alias_v))
  stop(sprintf("The terms of clinical variable %s are aliased with other terms of the formula (%s): MaAsLin 3 cannot estimate them. Remove the terms of the formula that repeat %s (%s).",
               variable, paste(alias_v, collapse = ", "), variable, where), call. = FALSE)
for (n in notes) message(sub("^# ", "", n))

# ---- small random-effect groups ------------------------------------------------------
# Fewer than 4 samples per group on average in a random-effect grouping: a logistic random intercept then inflates
# prevalence coefficients and deflates their p-values. As MaAsLin 3 advises (small_random_effects), the prevalence model
# uses the groupings as fixed effects instead; the abundance model keeps the random effects. A reported column that is
# constant within every group of a grouping is collinear with those fixed effects, so it has no prevalence estimate
# (maaslin3 would still report an arbitrary coefficient for it, which is removed below). MaAsLin 3 1.2.0 stops on
# small_random_effects with two or more random-effect terms, so those get two runs (the second as small_random_effects
# would fit the prevalence model for one term).
per_group = vapply(names(rgroup), function(r) nrow(md) / nlevels(meta[[r]]), numeric(1))
small_groups = any(per_group < 4)
two_runs = small_groups && length(bar_safe) > 1
between_only = list()   # reported column -> the groupings within which it does not vary
groups_txt = paste(unlist(rgroup), collapse = " and ")
if (small_groups) {
  slope = unique(unlist(lapply(bars, `[[`, "lhs_vars")))   # the variables of the random slopes, which the prevalence model does not have
  no_slope = if (length(slope)) sprintf("; the prevalence model has no random slope of %s", paste(slope, collapse = ", ")) else ""
  if (!two_runs) {
    b1 = bars[[1]]
    message(sprintf("Random effect %s: %.1f samples per group on average (fewer than 4), so the prevalence model uses %s as a fixed effect (MaAsLin 3 small_random_effects); the abundance model keeps the random %s%s.",
                    rgroup[[1]], per_group[[1]], rgroup[[1]], if (length(slope)) sprintf("effect '%s'", b1$source) else "intercept", no_slope))
  } else
    message(sprintf("MaAsLin 3 1.2.0 cannot use small_random_effects with more than one random-effect term, so the prevalence model was fitted in a second MaAsLin 3 run with %s as %s, as small_random_effects does for one; the abundance rows come from the first run, with the random effects%s. The flag 'Prevalence association possibly induced by stronger abundance association' on a prevalence row comes from the second run: MaAsLin 3 sets it from an abundance re-fit of that run, which has %s as %s too.",
                    groups_txt, if (length(rgroup) > 1) "fixed effects" else "a fixed effect", no_slope, groups_txt, if (length(rgroup) > 1) "fixed effects" else "a fixed effect"))
  for (cc in names(report)) {
    x = if (cc %in% colnames(mmS)) mmS[, cc] else if (cc == "V1_") as.integer(meta$V1_) else as.integer(meta$V1_ == sub("^V1_", "", cc))
    g = Filter(function(r) !any(tapply(x, meta[[r]], function(z) length(unique(z)) > 1)), names(rgroup))
    if (length(g)) between_only[[cc]] = unlist(rgroup[g])
  }
}

# ---- MaAsLin 3 -----------------------------------------------------------------
# Safe names: maaslin3 builds formulas from column names and rewrites feature names (taxonomy strings, spaces).
feat = rownames(counts)
fid = paste0("F", seq_along(feat))
dat = as.data.frame(t(as.matrix(counts)))
dimnames(dat) = list(sid, fid)
n_singular = 0
fit_m3 = function(formula, small) {
  out_dir = tempfile("maaslin3_")  # fresh output folder per run; maaslin3's own plots are off
  tryCatch({
    withCallingHandlers(
      maaslin3(input_data = dat, input_metadata = meta, output = out_dir, formula = formula, small_random_effects = small, standardize = FALSE,
               min_prevalence = opt$min_prevalence, normalization = "TSS", transform = "LOG",
               plot_summary_plot = FALSE, plot_associations = FALSE, save_models = FALSE, cores = 1, verbosity = "WARN"),
      message = function(m) if (grepl("boundary (singular) fit", conditionMessage(m), fixed=TRUE)) { n_singular <<- n_singular + 1; invokeRestart("muffleMessage") },
      warning = function(w) if (grepl("has moved to the reformulas package", conditionMessage(w), fixed=TRUE)) invokeRestart("muffleWarning"))  # lme4 2.x notice (findbars, nobars), not actionable here
    # MaAsLin 3 writes the level 6" tube as "6\" tube", which R reads only as "6"" tube". Not before a tab: a level can end in a backslash.
    # As bytes, so that an accent stays as it is in every locale
    results_file = file.path(out_dir, "all_results.tsv")
    writeLines(gsub('\\\\"(?!\t)', '""', readLines(results_file), perl = TRUE, useBytes = TRUE), results_file, useBytes = TRUE)
    read.delim(results_file, check.names = FALSE, stringsAsFactors = FALSE,
               colClasses = c(feature = "character", value = "character", error = "character"))
  }, finally = unlink(out_dir, recursive = TRUE))
}
if (!two_runs) {
  res = fit_m3(safe_formula, small_groups)
} else {
  res = fit_m3(safe_formula, FALSE)
  res = res[res$model == "abundance", , drop = FALSE]
  r_all = names(rgroup); finest = Filter(function(r) !any(vapply(setdiff(r_all, r), function(q)       # a grouping nested in another adds no column
    length(unique(paste(meta[[r]], meta[[q]]))) == nlevels(meta[[q]]) && nlevels(meta[[q]]) > nlevels(meta[[r]]), logical(1))), r_all)
  set.seed(1234)
  res2 = fit_m3(paste(fixed_formula, "+", paste(finest, collapse = " + ")), FALSE)
  res = rbind(res, res2[res2$model == "prevalence", , drop = FALSE])
}
if (n_singular > 0) message(sprintf("lme4: %d models had a singular fit (random-effect variance estimated as 0).", n_singular))

res = res[res$name %in% names(report), , drop=FALSE]
res$term = unname(report[res$name])
for (cc in names(between_only)) {
  no_prev = res$model == "prevalence" & res$name == cc
  res[no_prev, c("coef", "stderr", "pval_individual", "qval_individual")] = NA
  res$error[no_prev] = sprintf("Not estimable: %s does not vary within %s groups, which the prevalence model includes as a fixed effect (fewer than 4 samples per group)",
                               if (report[[cc]] == main_label) variable else report[[cc]], paste(between_only[[cc]], collapse = " and "))
}
for (tm in unique(report[names(between_only)])) {
  cc = intersect(names(between_only)[report[names(between_only)] == tm], names(report)); v1 = info$V1_
  lv = if (tm == main_label && !is.null(v1) && v1$kind == "factor") paste0(" (", paste(sub("^V1_", "", cc), "vs", v1$ref, collapse = ", "), ")") else ""
  message(sprintf("%s%s does not vary within %s groups, so it has no prevalence estimate (MaAsLin 3 advises one sample per group, or group means, for such variables).",
                  if (tm == main_label) variable else tm, lv, paste(unique(unlist(between_only[cc])), collapse = " and ")))
}
# q-values within each term, over its abundance and prevalence rows that MaAsLin 3 tested (those with a
# qval_individual). maaslin3's own qval_individual pools every term of the model, covariates included, and those
# covariate rows are not reported here. For the main effect this is the variable's own family, as before.
qval = rep(NA_real_, nrow(res))
for (tm in unique(res$term)) { k = res$term == tm & !is.na(res$qval_individual); qval[k] = p.adjust(res$pval_individual[k], method = "BH") }

# contrast: what each row compares. A main effect in a model with interactions is at the reference level (factors) or
# the mean (centred numeric columns) of its partners; an interaction row names the variable's part, then each partner.
# In condition + condition:age, without age as a term of its own, R gives each level its own effect of age (a 2 in facS),
# the first level too. Such a row compares no levels: it is the effect within its level.
partners = unique(unlist(lapply(labs[vterms[-1]], function(l) setdiff(rownames(fac)[fac[, l] > 0], vrow))))
piece = function(p) { s = names(info)[vapply(names(info), function(n) startsWith(p, n), logical(1))]; s = s[which.max(nchar(s))]; list(s = s, level = substring(p, nchar(s) + 1)) }
part_txt = function(p, own, term = 0) {
  d = info[[p$s]]
  if (term && d$kind == "factor" && facS[p$s, term] == 2) return(if (own) paste("within", p$level) else sprintf("%s = %s", d$text, p$level))
  if (own) return(if (d$kind == "factor") paste(p$level, "vs", d$ref) else sprintf("per SD (%s)", signif(d$sd, 3)))
  if (d$kind == "factor") sprintf("%s (%s vs %s)", d$text, p$level, d$ref)
  else if (d$kind == "numeric") sprintf("%s (per SD, %s)", d$text, signif(d$sd, 3)) else sprintf("%s (basis column %d)", d$text, d$j)
}
at_txt = if (length(partners)) paste0(" at ", paste(vapply(partners, function(r) { s = safe[[r]]
  d = info[[if (startsWith(s, "(")) sub("^\\((\\S+).*$", "\\1", s) else s]]
  if (d$kind == "factor") sprintf("%s = %s (reference)", r, d$ref) else if (d$kind == "basis") sprintf("every column of %s = 0", r)
  else if (d$centred) sprintf("%s = mean", r) else sprintf("%s = 0", r) }, ""), collapse = " and ")) else ""
contrast = vapply(seq_len(nrow(res)), function(i) {
  nm = res$name[i]
  if (vkind == "group") return(sprintf("joint test of %s", paste(levels(meta$V1_), collapse = ", ")))
  if (vkind == "ordered") { lv = levels(meta$V1_); k = match(sub("^V1_", "", nm), lv); return(paste(lv[k], "vs", lv[k - 1])) }
  ps = lapply(strsplit(nm, ":(?=(V1|[CK][0-9]+)[a-zA-Z]?_)", perl = TRUE)[[1]], piece)   # at the columns of an interaction (V1_, C1_, K1a_), not at the colon in a level (1:40)
  own = vapply(ps, function(p) p$s == "V1_", logical(1))
  if (length(ps) == 1) return(paste0(part_txt(ps[[1]], TRUE), at_txt))
  term = attr(mmS, "assign")[match(nm, colnames(mmS))]
  paste0(part_txt(ps[[which(own)[1]]], TRUE, term), ", by ", paste(vapply(ps[!own], part_txt, "", own = FALSE, term = term), collapse = " and "))
}, "")
out = data.frame(Feature = feat[match(res$feature, fid)], model = res$model, coef = res$coef, stderr = res$stderr,
                 pval = res$pval_individual, qval = qval, N = res$N, N_not_zero = res$N_not_zero,
                 contrast = contrast, error = gsub("\\s+", " ", trimws(res$error)), term = res$term, check.names = FALSE, stringsAsFactors = FALSE)
term_rank = match(out$term, unique(c(main_label, labs[vterms])))
out = out[order(match(out$model, c("abundance", "prevalence")), term_rank, out$qval, out$pval), , drop=FALSE]
write.table(out, opt$output, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
# Rows that MaAsLin 3 flagged in the error column (for example "Prevalence association possibly induced by stronger
# abundance association") keep their q-value in the table, but are not counted as associations and not plotted.
flagged = !is.na(out$error)
feats = function(k) unique(out$Feature[k & !is.na(k)])   # features, not rows (a factor has a row per level)
for (tm in unique(c(main_label, labs[vterms]))) for (m in c("abundance", "prevalence")) {
  in_m = out$model == m & out$term == tm
  q25 = feats(in_m & !flagged & out$qval < 0.25)
  n_flagged = length(setdiff(feats(in_m & flagged & out$qval < 0.25), q25))
  message(sprintf("%s, %s model: %d features tested; associations with q < 0.1: %d, with q < 0.25: %d%s", if (tm == main_label) variable else tm, m,
                  length(feats(in_m & !is.na(out$qval))), length(feats(in_m & !flagged & out$qval < 0.1)), length(q25),
                  if (n_flagged) sprintf(" (%d more with q < 0.25 left out: flagged by MaAsLin 3, see the error column)", n_flagged) else ""))
}

# ---- coefficient plot of the main-effect features with q < 0.25 --------------------------------
short_names = function(x) {  # last two named ranks of a taxonomy string, unique
  lab = vapply(strsplit(x, ";", fixed=TRUE), function(r) {
    r = trimws(r); r = r[nzchar(r) & !grepl("^[A-Za-z0-9_]*__$", r)]
    paste(tail(r, 2), collapse = "; ")
  }, character(1))
  lab[!nzchar(lab)] = x[!nzchar(lab)]
  make.unique(lab, sep = " #")
}
model_txt = sprintf("%s ~ %s%s  |  %s%s", "feature", Pv$rhs,
                    if (small_groups) sprintf("; prevalence: %s as %s", groups_txt, if (length(rgroup) > 1) "fixed effects" else "a fixed effect") else "",
                    n_line(sum(ok), sum(!ok), miss, empty, ids = FALSE), if (any(out$term != main_label)) "  |  interaction rows: see the table" else "")
sig = out[!is.na(out$qval) & out$qval < 0.25 & !flagged & out$term == main_label, , drop=FALSE]
if (nrow(sig) == 0 || vkind == "group") {   # group(): a joint test of the levels, with no coefficient to plot
  p = ggplot() + annotate("text", x = 0, y = 0, size = 5, colour = "#191919",
                          label = if (nrow(sig) == 0) sprintf("No features with q < 0.25 for %s", variable)
                                  else sprintf("%d features with q < 0.25 for %s: joint tests of its levels, which have no coefficient; see the table", length(unique(sig$Feature)), vform)) +
    theme_void() + labs(title = sprintf("%s: MaAsLin 3 associations", variable), subtitle = model_txt) +
    theme(plot.margin = margin(12, 12, 12, 12))
} else {
  best = sig[order(sig$qval), , drop=FALSE]
  best = best[!duplicated(best$Feature), , drop=FALSE]  # each feature's most significant row
  top_n = 25
  if (nrow(best) > top_n) model_txt = sprintf("%s  |  the %d smallest q of %d features", model_txt, top_n, nrow(best))
  best = best[seq_len(min(top_n, nrow(best))), , drop=FALSE]
  sig = sig[sig$Feature %in% best$Feature, , drop=FALSE]
  lab = setNames(short_names(best$Feature), best$Feature)
  sig$label = factor(lab[sig$Feature], levels = lab[best$Feature[order(best$coef)]])
  sig$panel = paste0(sig$model, ": ", sig$contrast)
  tiers = c("q < 0.1", "0.1 <= q < 0.25")  # ASCII only: under a C locale R writes other glyphs as dots
  sig$tier = factor(ifelse(sig$qval < 0.1, tiers[1], tiers[2]), levels = tiers)
  p = ggplot(sig, aes(x = coef, y = label)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "#9c9c9c", linewidth = 0.4) +
    geom_errorbar(aes(xmin = coef - stderr, xmax = coef + stderr), orientation = "y", width = 0.3, linewidth = 0.6, colour = "#257de0") +
    geom_point(aes(fill = tier), shape = 21, size = 3, stroke = 0.9, colour = "#257de0") +
    scale_fill_manual(values = setNames(c("#257de0", "white"), tiers), name = NULL) +
    facet_wrap(~ panel, scales = "free_x") +
    labs(title = sprintf("%s: features with q < 0.25 (MaAsLin 3)", variable), subtitle = model_txt, x = "Coefficient (+/- 1 SE)", y = NULL,
         caption = "abundance: log2 fold change; prevalence: log odds. Numeric terms are per SD (centred at their mean where that keeps the model; see the log); basis columns (poly, ns) are as computed.") +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_line(colour = "#efefef"), legend.position = "top",
          strip.background = element_rect(fill = "#efefef", colour = NA), plot.caption = element_text(colour = "#666666"))
}
ggsave(gsub("%", "%%", opt$svg, fixed = TRUE), plot = p, width = opt$width, height = opt$height)   # a single % is a page number to svglite
