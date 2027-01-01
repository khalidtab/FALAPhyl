#!/usr/local/bin/Rscript --vanilla
# Taxon association with one clinical variable (MaAsLin 3; TSS normalization, LOG transform), adjusted for the terms of
# a model formula (transforms, interactions, also with the variable, random intercepts and slopes, strata(), group(),
# ordered()), or for the covariates and random intercept of the legacy keys, which are read as that formula. Writes the
# variable's abundance and prevalence associations (its main effect, and each interaction with it as a term of its own)
# and a coefficient plot of the main-effect features with q < 0.25.
set.seed(1234)
options(warning.length = 8170)   # R cuts the text of a stop at 1,000 letters, and what to do about it is at its end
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
map = read_mapping(opt$mapping, id = NULL, groups = group_columns(form, random))   # the ID column keeps the file's name, which messages use. As numbers, the subjects 1.1 and 1.10 would be one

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
# A covariate written as group(x) or ordered(x) is fitted as factor(x): the same model, and its own rows are not reported. MaAsLin 3 puts group() and ordered() terms last, and would test
# group(condition) without the terms behind it. (group() of a number stays: the validator stops at it)
as_factor = function(e) {
  if (is.call(e) && identical(e[[1]], as.name("+")) || is.call(e) && identical(e[[1]], as.name("-"))) { for (i in seq_along(e)[-1]) e[[i]] = as_factor(e[[i]]); return(e) }
  if (is.na(fml_special(e, c("group", "ordered"))) || identical(e[[2]], as.name(variable)) || (fml_special(e, "group") %in% "group" && is.numeric(try(eval(e[[2]], map, formula_env()), silent = TRUE)))) e else call("factor", e[[2]])
}
if (any(vapply(P$specials, function(x) x$name != "strata" && !identical(x$inner, vq), NA))) { P$rhs = fml_dep(as_factor(str2lang(P$rhs))); form = P$rhs }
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
V$centres = centre_columns(replace(V, "bars", list(NULL)))   # random slopes have columns of their own here (S<k>_), so the column of one can be centred like any other
notes = V$notes                                        # the notes on columns that are not centred follow below
if (!V$intercept) {                                    # a factor holds the intercept (else validate_formula stopped: M13m)
  stopifnot(length(V$removed) > 0)                     # parse_formula() records each token that removes the intercept
  f1 = V$terms$label[V$terms$order == 1 & V$terms$class %in% c("factor", "factor function")][1]
  notes = c(notes, sprintf("# NOTE: %s was removed: MaAsLin 3 needs an intercept, and %s already holds it, so the fitted model is the same.",
                           paste(sprintf("'%s'", V$removed), collapse = " and "), if (is.na(f1)) "the formula" else f1))
}

# ---- safe columns: MaAsLin 3 sees only plain names, computed here -----------------------
# V1_ the variable, C<k>_ bare columns, K<k>_ computed expressions (a basis gives K<k>a_, K<k>b_, ...), R<k>_ groupings
# (random effects and strata(), each a factor column of its own, apart from any other use of the same column). S<k>_ and
# J<k>_ are columns made from several of them: random slopes, and interactions of covariates (below).
# MaAsLin 3 1.2.0 would take functions of its own z-scores (log(age) of z-scores is NaN), read I(a | b) as a random
# effect, lose the value of a backticked name and fail on ns() and ||. Numeric columns are z-scored here (standardize =
# FALSE below), centred at their mean only where centre_columns() allows it (V$centres: never in an offset or inside a
# function, and only while the model keeps its span, C7); the others, and computed numeric terms, are divided by their SD
# only, so that the model is the one written. For those far from 0, see below.
# The `_` ends every name, so that no name begins another (C1_ and C12_), as MaAsLin 3 assigns rows by prefix.
env = formula_env(); fr = V$frame
sid = paste0("S", seq_len(ncol(counts)))
meta = raw = data.frame(row.names = sid); info = list(); safe = character(); gsafe = character(); nk = c(C = 0, K = 0, R = 0, S = 0)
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
    if (is.ordered(x)) x = factor(x, levels = levels(x), ordered = FALSE)   # as.ordered(stage), cut(ordered_result = TRUE): R would give trends (.L, .Q) instead of levels
    x = droplevels(x); attr(x, "levels") = make.unique(gsub("[\t\r\n]+", " ", levels(x)))   # a level in two lines, as Excel writes it, would cut the rows of our table, and fit_m3() misreads a double quote before a tab
    meta[[nm]] <<- unname(x); info[[nm]] <<- list(kind = "factor", text = txt, ref = levels(x)[1], levels = levels(x))
  } else if (NCOL(x) > 1) {
    cn = paste0(sub("_$", "", nm), c(letters, LETTERS)[seq_len(ncol(x))], "_")
    for (j in seq_len(ncol(x))) { s = stats::sd(x[, j]); if (s <= 1 && s >= 0.01 || s == 0) s = 1   # those of poly(), ns() and bs() go in as computed. One as large as the square of an age, or as small as year / 1000, goes in per SD, else lme4 does not converge; its rows are per unit again, below
      meta[[cn[j]]] <<- raw[[cn[j]]] <<- unname(x[, j]) / s; info[[cn[j]]] <<- list(kind = "basis", text = txt, j = j, sd = s) }
    nm = sprintf("(%s)", paste(cn, collapse = " + "))
  } else {
    x = as.vector(x); s = stats::sd(x)
    if (!is.finite(s) || s == 0) stop(sprintf("%s has the same value (%s) in all %d samples used, so its effect cannot be estimated (%s).",
                                             if (is.name(e)) sprintf("Column '%s'", txt) else sprintf("'%s'", txt), format(x[1]), length(x), where), call. = FALSE)
    centre = is.name(e) && as.character(e) %in% centrable   # txt has the backticks of a name such as `age yrs`; centrable has none
    raw[[nm]] <<- x / s; meta[[nm]] <<- if (centre) as.vector(scale(x)) else x / s   # scale(): MaAsLin 3's own z-scores, to the last bit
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
# Random slopes of numbers have columns of their own (S<k>_). A bracket that holds a random intercept, written or in the levels
# of a factor, is the same model from wherever its numbers are counted. But far from 0 (a temperature, a year), lme4 did not
# find the best fit, and often gave no warning, so these go in centred and without overlap. Without the intercept, as in
# (x || g), each value to count from gives another model. Far from 0, such a slope is one more random intercept, and lme4
# gave warnings from a condition number of about 300 on.
unit = function(X) { X = X[, colSums(X^2) > 0, drop = FALSE]; sweep(X, 2, sqrt(colSums(X^2)), "/") }   # each column of length 1, without those of a combination that no sample has
independent = function(X, tol = 1e-9) {                        # which columns of X do not only repeat others. qr() knows what is left of a column only to about 1e-8 of its length, so it can take the rounding noise of one (a cube of the year) for a column
  k = seq_len(ncol(X)); repeat { Q = qr(X[, k, drop = FALSE], tol = tol); k = k[Q$pivot[seq_len(Q$rank)]]; noise = which(abs(diag(qr.R(Q)))[seq_along(k)] < tol * sqrt(colSums(X[, k, drop = FALSE]^2))); if (!length(noise)) return(k); k = k[-noise[1]] }
}
fitted_columns = function(X, tol = 1e-9) { X = unit(X); X[, independent(X, tol), drop = FALSE] }   # without those that only repeat others
strain = function(X) kappa(fitted_columns(X), exact = TRUE)   # the condition number
bar_safe = unlist(lapply(bars, function(b) {
  tl = fml_terms(b$lhs); l2 = attr(tl, "term.labels"); f2 = attr(tl, "factors")
  lhs = paste(c(if (attr(tl, "intercept") == 1) "1" else "0", vapply(l2, function(l) paste(vapply(rownames(f2)[f2[, l] > 0], add, ""), collapse = ":"), "")), collapse = " + ")
  Z = stats::model.matrix(stats::as.formula(paste("~", lhs)), replace(meta, names(raw), raw))
  if (!all(Z %in% 0:1)) {                               # levels alone (0 and 1) are never far from 0
    k = independent(cbind(1, Z)); one = length(k) == length(independent(Z))
    if (one) Z = qr.Q(qr(cbind(1, Z)[, k, drop = FALSE], tol = 1e-9))[, -1, drop = FALSE] * sqrt(nrow(meta)) else if (strain(cbind(1, Z)) > 300) {
      all_b = Filter(function(x) x$group == b$group, bars); old = unique(vapply(all_b, `[[`, "", "source"))   # one bracket for all slopes of the grouping
      stop(sprintf("The random slope of %1$s in '%2$s' is counted from %1$s = 0, far from the samples, so p-values can be wrong. Write (%3$s | %4$s)%5$s, which is the same model from wherever %1$s is counted (%6$s).", and_list(l2), b$source,
                   paste(unique(unlist(lapply(all_b, function(x) attr(fml_terms(x$lhs), "term.labels")))), collapse = " + "), b$group, if (length(old) > 1) paste(" in place of", and_list(sprintf("'%s'", old))) else "", where), call. = FALSE)
    }
    nm = sprintf("S%d_", nk[["S"]] + seq_len(ncol(Z))); nk[["S"]] <<- nk[["S"]] + ncol(Z)
    meta[nm] <<- as.data.frame(Z); lhs = paste(c(if (one) "1" else "0", nm), collapse = " + ")
  }
  vapply(b$groups, function(g) { nm = grouping(g); rgroup[[nm]] <<- g; sprintf("(%s | %s)", lhs, nm) }, "")
}))
for (r in names(rgroup)) if (nlevels(meta[[r]]) >= nrow(meta))   # a random intercept needs groups with two or more samples
  stop(sprintf("The random-effect grouping '%s' has a different value for each of the %d samples used, so its random effect cannot be told apart from the residual; remove the random effect (%s).",
               rgroup[[r]], nrow(meta), where), call. = FALSE)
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
# A column of the model matrix, as K1_:V1_B, in its parts, in the order of the formula as written: the safe name and the level of each. It is split at the columns (V1_, C1_, K1a_), not at the colon in a level (1:40)
split_name = function(nm) { p = strsplit(nm, ":(?=(V1|[CK][0-9]+)[a-zA-Z]?_)", perl = TRUE)[[1]]; p[order(match(sub("_.*$", "_", p), rownames(facS)))] }
pieces = function(nm) lapply(split_name(nm), function(p) { s = names(info)[startsWith(p, names(info))]; if (length(s)) list(s = s[which.max(nchar(s))], level = substring(p, max(nchar(s)) + 1)) })
as_R = function(nm) paste(vapply(pieces(nm), function(p) paste0(info[[p$s]]$text, if (info[[p$s]]$kind == "basis") info[[p$s]]$j else p$level), ""), collapse = ":")   # its name in lm()
or_list = function(x) paste(c(if (length(x) > 1) paste(head(x, -1), collapse = ", "), tail(x, 1)), collapse = " or ")

# ---- covariates that hold the variable, or a part of it --------------------------------
# R leaves out a covariate that only repeats the variable (the month of each visit), so the variable's rows stay right, but they are not adjusted for it. A covariate that holds a part of the
# variable loses only a column: with clinics that each treat one group, a treatment that only patients get, or the person next to smoking, `B vs A` would be one clinic against another, in
# every feature. Such rows get no number, and when none is left, the job stops. lost(k): the reported rows whose effect the other columns of k hold too. X is centred (the intercept, or the
# groups G, hold the mean) and the tolerance is small, else the square of a year counts as a multiple of the year.
own = if (vkind %in% c("group", "ordered")) vapply(setNames(seq_len(nlevels(meta$V1_) - 1), rep("V1_", nlevels(meta$V1_) - 1)), function(k) as.numeric(as.integer(meta$V1_) > k), numeric(nrow(meta)))   # each level against the one before
X = scale(cbind(mmS, own), scale = FALSE); of = c(asg, rep(-1L, length(own) / nrow(meta)))        # the term of each column; -1: of group(v) or ordered(v)
at = if (vkind == "group") list(which(of == -1L)) else as.list(if (vkind == "ordered") which(of == -1L) else match(names(report), colnames(mmS)))   # the columns of each reported row
rank = function(k, G = NULL) length(independent(cbind(G, X[, k, drop = FALSE])))
lost1 = function(i, k, G = NULL) rank(k, G) - rank(setdiff(k, at[[i]]), G) < length(at[[i]])
lost = function(k, G = NULL) vapply(seq_along(at), lost1, logical(1), k = k, G = G)
covs = setdiff(of, c(0L, -1L, vterms)); its = which(of %in% c(-1L, vterms))
if (is.na(vrow)) for (r in sub("^.* \\| (.*)\\)$", "\\1", grep("^\\(1", bar_safe, value = TRUE))) {   # the random intercepts: the validator does not see group(v) and ordered(v)
  G = stats::model.matrix(~ 0 + g, list(g = meta[[r]])); held = function(k) rank(k, cbind(1, G)) == rank(k, matrix(1, nrow(meta)))
  if (held(which(of != 0L))) {
    through = Filter(function(l) !held(which(!of %in% c(0L, l))), unique(of[of != 0L])); if (!length(through)) through = unique(of[of != 0L]); many = length(through) > 1
    stop(sprintf("The random effect of %1$s cannot be estimated: %2$s already %3$s every difference between the levels of %1$s. Remove the random effect (%4$s).", rgroup[[r]],
                 and_list(ifelse(through == -1L, vform, labs[pmax(through, 1L)])), if (many) "hold" else "holds", where), call. = FALSE)
  }
}
twin = if (!is.na(vrow)) Filter(function(l) { v1 = which(of == vterms[1]); rank(which(of == l)) > 0 && rank(c(v1, which(of == l))) == rank(v1) }, covs)   # not for an interaction whose columns are all 0. MaAsLin 3 puts group(v) and ordered(v) last, and R would leave them out
covs = setdiff(covs, twin); kept = which(!of %in% twin)
repeats = if (!is.na(vrow)) Filter(function(n) { v1 = cbind(1, mmS[, asg == vterms[1], drop = FALSE]); r = function(x) length(independent(x)); r(cbind(v1, stats::model.matrix(stats::as.formula(paste("~", safe[[n]])), meta))) == r(v1) }, setdiff(rownames(fac)[rowSums(fac) > 0], vrow))   # columns that repeat it, also in an interaction only
top = function(l) !any(colSums(fac[fac[, l] > 0, -l, drop = FALSE] > 0) == sum(fac[, l] > 0))   # no larger term holds it: without smoking alone, R gives smoking:drug the columns of smoking too
holders = function(cc, G = NULL) {   # the covariates that hold the effects of these rows: `one`, each of them alone; `sets`, only several of them together (`of`). `out`: those of which any one is enough to take out, if there are such
  one = integer(); sets = list()
  for (i in match(cc, names(report))) {
    h = Filter(function(l) lost1(i, c(its, which(of == l)), G), covs); one = union(one, h); rest = setdiff(kept, which(of %in% h))
    if (!lost1(i, rest, G)) next
    set = setdiff(covs, h); more = Filter(function(l) !lost1(i, setdiff(rest, which(of == l)), G), set); if (any(vapply(more, top, NA))) more = Filter(top, more)
    if (length(more)) for (l in setdiff(set, more)) { k = setdiff(rest, which(of == l)); if (lost1(i, k, G)) { rest = k; set = setdiff(set, l) } }   # one that has no part in it, or that another one makes up for
    sets = c(sets, list(list(of = set, out = more)))
  }
  list(one = sort(one), sets = unique(sets))
}
held_by = function(cc, G = NULL, all = "") {
  h = holders(cc, G); paste(c(if (length(h$one)) and_list(labs[h$one]), vapply(h$sets, function(x) paste0(and_list(labs[x$of]), all), "")), collapse = " and of ")
}
take_out = function(cc, G = NULL) {
  h = holders(cc, G); sets = Filter(function(x) !any((if (length(x$out)) x$out else x$of) %in% h$one), h$sets)
  and_list(c(labs[h$one], unique(vapply(sets, function(x) if (length(x$out) == 1) labs[x$out] else if (length(x$out)) paste("one of", and_list(labs[x$out])) else paste("some of", and_list(labs[x$of])), ""))))
}

# ---- numbers far from 0 ---------------------------------------------------------------
# A number far from 0 for its spread, such as a calendar year, is almost the same number as the intercept, and its square
# almost the same as itself: the model has a large condition number. Above a limit, p-values went wrong, mostly without a
# note, and lm() left columns out in some features. In the mixed logistic model (4 or more samples per group), 4 % of the
# p-values were more than a tenth off from 30 on, against 1 % when the numbers were counted from their mean, and many were
# from 200 on. Elsewhere, some went wrong from 7,000 on. `limit`: from where on the numbers are counted from their mean; the
# same for one with 0 among its values; and from where on the log says that columns are alike.
per_group = vapply(names(rgroup), function(r) nrow(md) / nlevels(meta[[r]]), numeric(1))
small_groups = any(per_group < 4); conditional = any(startsWith(spec_safe, "strata("))
limit = if (length(bar_safe) && !small_groups) c(30, 60, 200) else c(5000, 5000, 5000)
much = strain(cbind(mmS, own)) > limit[1] || ncol(fitted_columns(cbind(mmS, own))) <= rank(seq_along(of))   # or even too much alike to be told apart, unless they are centred, as in X
names_in = function(x) unique(unlist(lapply(x, function(s) all.vars(str2lang(s)))))
term_S = attr(tS, "term.labels"); order_S = attr(tS, "order"); of_S = attr(mmS, "assign"); holds_S = lapply(seq_along(term_S), function(j) rownames(facS)[facS[, j] > 0])
rep_cols = names_in(unlist(safe[repeats])); own_S = vapply(holds_S, function(v) any(c("V1_", rep_cols) %in% v), NA) | as_written %in% twin   # the terms with the variable, or with a covariate that repeats it, as R leaves it out
stays = vapply(holds_S, function(v) any(vapply(holds_S[own_S], function(w) all(v %in% w), NA)), NA)   # stays: these, the terms that they are made of, and those by which R codes them:
for (j in rev(which(order_S > 1))) if (stays[j]) for (n in holds_S[[j]]) if (info[[n]]$kind == "factor" && facS[n, j] == 1) {   # after smoking:year, R gives condition:year no column for the first level of condition, also without year alone
  i = Filter(function(i) all(setdiff(holds_S[[j]], n) %in% holds_S[[i]]), seq_len(j - 1)); if (!any(stays[i] | order_S[i] == 1)) stays = stays | vapply(holds_S, function(v) all(v %in% holds_S[[i[1]]]), NA)
}
joins = !stays & order_S > 1
# Each column as a power of a number: I((age - 50)^2) is the square of age - 50, and so is the second column of poly(age - 50, 2, raw = TRUE). Power 0: factors and other bases
powers = lapply(info, function(d) {
  strip = function(e) repeat if (fml_is_call(e, c("(", "I")) || fml_is_call(e, c("*", "/")) && is.numeric(e[[3]])) e = e[[2]] else if (fml_is_call(e, "*") && is.numeric(e[[2]])) e = e[[3]] else return(e)
  e = strip(str2lang(d$text)); k = as.numeric(d$kind == "numeric")
  if (k && fml_is_call(e, "^") && is.numeric(e[[3]]) && e[[3]] %in% 2:9) { k = e[[3]]; e = strip(e[[2]]) } else
    if (k && fml_is_call(e, "*") && identical(strip(e[[2]]), strip(e[[3]]))) { k = 2; e = strip(e[[2]]) }   # year * year
  if (d$kind == "basis" && fml_is_call(e, "poly")) { x = eval(e[[2]], fr, env); if (is.numeric(x) && is.null(dim(x)) && isTRUE(all.equal(as.vector(x)^d$j, unname(eval(e, fr, env)[, d$j])))) { k = d$j; e = strip(e[[2]]) } }
  list(of = if (k) fml_dep(e) else d$text, k = k)
})
base = vapply(powers, `[[`, "", "of"); power = vapply(powers, `[[`, 0, "k"); kinds = vapply(info, `[[`, "", "kind")
base_txt = vapply(setNames(nm = unique(base)), function(b) c(vapply(info[base == b & power == 1 & kinds == "numeric"], `[[`, "", "text"), b)[[1]], "")   # as it stands in the formula
value = function(b) as.vector(eval(str2lang(b), fr, env)); same_number = function(x, y) isTRUE(abs(stats::cor(x, y)) > 1 - 1e-12)   # age, I(age / 10) and scale(age)
with_v = names_in(term_S[own_S])
for (i in setdiff(with_v[kinds[with_v] == "numeric" & power[with_v] < 2], "V1_")) for (b in unique(base[with_v[power[with_v] > 1]]))   # scale(age) next to I(age^2) is the age too, so it is counted from the same place
  if (b != base[[i]] && same_number(raw[[i]], value(b))) { base[[i]] = b; power[[i]] = 1 }
mean_txt = vapply(names(base_txt), function(b) c(Filter(function(x) is.name(str2lang(x)), vapply(info[base == b & power == 1], `[[`, "", "text")), base_txt[[b]])[[1]], "")   # where age - 50 is at its mean, the age is at its own
by_level = lapply(seq_along(term_S), function(j) { v = holds_S[[j]]; v[facS[v, j] == 2 & kinds[v] == "factor"] })   # the effect of the others within each level of these, as in condition / year
# Is it the same model when a number is counted from elsewhere? (x - m)^3 holds x^2, x and 1 beside x^3, so each of these must
# be in the model too, with the other columns of the term. The terms alone tell: next to a raw year, or when there are three
# ages only, another model can look the same. A term holds its numbers within every level of its factors (`full_S`) if, for each
# factor coded by contrasts (a 1 in facS), the term without it is there too. The same number can have two names: year and
# year - 2018 have another 0, so smoking:year holds smoking:I(year - 2018) only if smoking is there too.
every = seq_along(term_S); numeric_S = names(info)[kinds != "factor"]; origins = unique(base[power > 0]); number = setNames(names(base), names(base)); degree = pmax(power, 1)
for (n in numeric_S) { x = if (power[[n]] > 0) value(base[[n]]) else raw[[n]]; o = Filter(function(b) same_number(x, value(b)), origins); if (length(o)) number[[n]] = o[1] }   # the same number, under one name
zero = number; for (n in numeric_S) { root = function(m) as.numeric(if (power[[m]] > 1) value(base[[m]]) else raw[[m]]); zero[[n]] = c(Filter(function(m) { x = root(n); y = root(m); max(abs(x - y * sum(x * y) / sum(y^2))) < 1e-10 * max(abs(x)) }, numeric_S), n)[1] }   # the first column with the same 0, as year and year / 10
line_in = lapply(info, function(d) {                   # a spline of an age holds the age itself. For the first column of it
  if (d$kind != "basis" || d$j > 1) return(character()); X = scale(as.matrix(raw[names(Filter(function(e) e$kind == "basis" && e$text == d$text, info))]), scale = FALSE)
  Filter(function(b) { x = value(b); max(abs(qr.resid(qr(X), x - mean(x)))) < 1e-8 * stats::sd(x) }, origins)
})
held = if (kinds[["V1_"]] %in% "factor") rep_cols   # functions of the variable: within its levels, they are there too
is_factor = function(v) kinds[v] == "factor" | v %in% held
product = function(v, line = NULL) {                   # the numbers of these columns: the degree of each, and its 0. line: one that a spline holds
  n = factor(c(number[v], line)); d = c(degree[v], rep(1, length(line))); list(degree = c(tapply(d, n, sum)), zero = c(tapply(paste(c(zero[v], rep("spline", length(line))), d), n, function(x) paste(sort(x), collapse = " "))))
}
factors_S = lapply(holds_S, function(v) v[is_factor(v)]); numbers_S = lapply(holds_S, function(v) v[!is_factor(v)])
products_S = lapply(numbers_S, function(v) c(list(product(v)), unlist(lapply(v, function(i) lapply(line_in[[i]], function(b) product(setdiff(v, i), b))), recursive = FALSE)))
full_S = rep(FALSE, length(term_S))
there = function(f, p) !length(f) && !length(p$degree) || any(vapply(every[full_S], function(j) {   # is the product p there, within every level of the factors f? zero NA: from wherever
  g = factors_S[[j]]; all(f %in% c(g, if ("V1_" %in% g) held)) && all(g[kinds[g] != "factor"] %in% f) && any(vapply(products_S[[j]], function(q) setequal(names(p$degree), names(q$degree)) && all(p$degree == q$degree[names(p$degree)]) &&
    lower(f, p, names(which(p$zero != q$zero[names(p$degree)]))), NA)) }, NA))
lower = function(f, p, n) !length(n) || all(apply(expand.grid(lapply(p$degree[n], function(d) 0:d))[-1, , drop = FALSE], 1, function(r) {   # and with each lower power of the numbers n? Then these can be counted from wherever
  p$degree[n] = p$degree[n] - r; p$zero[n] = NA; k = p$degree > 0; there(f, list(degree = p$degree[k], zero = p$zero[k])) }))
without = function(j, n) there(setdiff(factors_S[[j]], n), products_S[[j]][[1]])   # is the term j there without its factor n?
repeat {
  more = vapply(every, function(j) { g = factors_S[[j]]; all(vapply(g[kinds[g] == "factor" & facS[g, j] == 1], function(n) without(j, n), NA)) }, NA)
  if (!any(more & !full_S)) break
  full_S = full_S | more
}
can = function(n, j, whole) all(vapply(j, function(k) {  # may the columns n be counted from elsewhere in the terms j, next to those that are already? whole: as they are, not as powers
  v = holds_S[[k]]; f = factors_S[[k]]; i = v %in% n; if (!any(i)) return(TRUE); if (!whole && any(i & v %in% f & power[v] > 1)) return(FALSE)
  how = ifelse(i, if (whole) 1 else 2, mid[k, v]); one = v[how == 1 | how == 2 & v %in% f]; as_power = number[setdiff(v[how == 2], one)]; x = number[setdiff(v, f)]
  if (own_S[k] && any(number[setdiff(one, f)] %in% x[duplicated(x)])) return(FALSE)   # height:I(height^2) is a cube: no row holds where only the square is at its mean
  all(vapply(Reduce(function(s, x) c(s, lapply(s, c, x)), one, list(NULL)), function(out) {   # x - m holds x and 1, and (x - m)^2 holds x^2, x and 1. So year:temp, with both counted from elsewhere, holds year, temp and 1
    g = setdiff(f, out); p = product(setdiff(v, c(f, out))); b = intersect(names(p$degree), as_power); p$zero[b] = NA
    (!length(out) || there(g, p)) && lower(g, p, b)
  }, NA))
}, NA))
# So above the first limit, the numbers are counted from their mean, wherever that is the same model: in themselves and in
# their powers, (year - mean)^2, or else as a whole, as log(bmi), a square without its number, or a column of a spline. The
# rows then hold at the mean, and `contrast` says so. A number that is near 0 for its spread stays as it is written, as
# I(age - 50) chooses an age, unless a power of it in the same rows is counted from elsewhere. One with 0 among its values,
# as the months since the first visit, comes last, and stays too if the model is below the second limit by then.
term_meta = rep(list(meta), length(term_S)); mid = matrix(rep(vapply(info, function(d) isTRUE(d$centred), NA) + 0, each = length(term_S)), length(term_S), length(info), dimnames = list(NULL, names(info)))   # the columns as each term has them; 1: counted from the mean, 2: as a power of the number counted from its mean
plain = names(info)[vapply(info, function(d) isTRUE(d$centred), NA)]; much = much || !can(plain, every, TRUE)   # centre_columns() goes by the samples. With no winter sample of A, condition:season holds season, so age:season could be centred, but the row of condition:season would change
if (much) {
  meta[plain] = raw[plain]; for (n in plain) info[[n]]$centred = FALSE   # all as written first
  mmS = stats::model.matrix(tS, meta); term_meta = rep(list(meta), length(term_S)); mid[] = 0; own_j = which(stays)
  count = function(n, j, whole = FALSE) {              # counts the columns n from their mean in the terms j, if that is the same model
    if (!can(n, j, whole)) return(FALSE)
    m = meta[n]; d = info[n]
    for (i in n) {
      p = if (whole) 0 else power[[i]]; v = if (p > 1) value(base[[i]]) else raw[[i]]; x = (v - mean(v))^max(p, 1); if (!isTRUE(stats::sd(x) > 0)) return(FALSE)
      if (d[[i]]$kind == "basis" && p > 1) x = x * d[[i]]$sd * sum(raw[[i]] * v^p) / sum(v^(2 * p))   # in the unit of the basis, as poly(year / 10, 2, raw = TRUE)
      if (p > 1) d[[i]]$sd = stats::sd(x)
      m[[i]] = if (p > 1) x / d[[i]]$sd else if (d[[i]]$kind == "numeric") x / stats::sd(x) else x; d[[i]]$centred = TRUE; if (p > 0) d[[i]]$of = base[[i]]
    }
    if (any(j %in% own_j)) { meta[n] <<- m; info[n] <<- d }
    for (k in j) if (any(n %in% holds_S[[k]])) { term_meta[[k]][n] <<- m; mid[k, n] <<- if (whole) 1 else 2; mmS[, of_S == k] <<- stats::model.matrix(tS, term_meta[[k]])[, of_S == k] }
    TRUE
  }
  far = function(n) any(vapply(split(n, base[n]), function(i) strain(cbind(1, as.matrix(raw[i]))), 0) > 10)   # each text alone: next to year - 2018 and its square, a year and its square only repeat these
  levels_too = any(lengths(by_level[own_S]) > 0); family = ifelse(power > 0, number, base)   # all columns of a number, or of a spline
  holds_0 = function(n) power[[n]] > 0 && prod(range(value(base[[n]]))) <= 0
  for (o in unique(family[numeric_S][order(vapply(numeric_S, holds_0, NA))])) { n = numeric_S[family[numeric_S] == o]; if (!far(n)) next
    if (!levels_too && power[[n[1]]] > 0 && !any(power[intersect(n, with_v)] > 1)) n = Filter(function(i) !i %in% with_v || far(i), n)
    powers = !levels_too || can(n, every, FALSE)        # the slopes within the groups of condition / year depend on every power of the year, also on those of the covariates, so there it is all of them or none
    w = intersect(n, with_v); i = if (levels_too && powers) n else w; k = if (levels_too && powers) every[stays | vapply(holds_S, function(v) any(v %in% n), NA)] else own_j
    as_is = length(w) && all(vapply(i, holds_0, NA)) && length(unique(zero[i])) == 1
    if (as_is) for (p in plain) if (!info[[p]]$centred) count(p, every, whole = TRUE)   # the others are at their mean by then
    as_is = as_is && strain(cbind(mmS[, of_S %in% c(0L, k), drop = FALSE], own)) <= limit[2]
    if (powers && !(as_is && levels_too)) for (k in every[!stays]) count(n, k)
    if (as_is) next
    if (!(powers && count(n, own_j)) && length(w) && !((powers || all(power[w] < 2)) && count(w, own_j))) count(w, own_j, whole = TRUE)   # else those of the rows only, all of them or none, as no row holds at two values of a year
    for (b in unique(base[setdiff(n, "V1_")])) { i = setdiff(n[base[n] == b], "V1_"); if (!any(setdiff(i, plain) %in% with_v)) next   # no NOTE on a number that no row holds at, or that centre_columns() centres in any model
      done = Filter(function(d) isTRUE(d$centred), info[i]); txt = function(x) unique(vapply(x, `[[`, "", "text")); as_b = Filter(function(d) !is.null(d$of), done)
      for (x in union(if (length(as_b)) mean_txt[[b]], txt(Filter(function(d) is.null(d$of), done)))) { y = eval(str2lang(x), fr, env); inside = if (length(as_b) && x == mean_txt[[b]]) setdiff(txt(as_b), x)
        notes = c(notes, if (NCOL(y) > 1) sprintf("# NOTE: The columns of %1$s overlap, so each is counted from its mean. It is the same model, and its rows hold at every column of %1$s = mean.", x) else
          sprintf("# NOTE: %1$s %4$s, so it is counted from its mean (%2$s)%3$s. It is the same model, and its rows hold at %1$s = mean.", x,
                  format(round(mean(y), 1 - floor(log10(stats::sd(y)))), digits = 15, scientific = FALSE), if (length(inside)) paste(", also inside", and_list(inside)) else "",
                  if (strain(cbind(1, y)) > 10) "is far from 0 for its spread" else paste(if (length(inside)) "and its powers" else "and other columns", "rise and fall together"))) }
    }
  }
  for (n in plain) if (!info[[n]]$centred) count(n, every, whole = TRUE)
  X = scale(cbind(mmS, own), scale = FALSE)
}
# The numeric covariates and the interactions of covariates then go in as columns that do not overlap. It is the same model,
# and the table has no rows of them. Stay as they are: the terms with the variable, as the rows are named after them, and what
# these are made of. With group(v), interactions always go in like this: MaAsLin 3 tests it by anova(), in the order of the
# terms, and R puts interactions last, so the test would not be adjusted for them.
freed = made_from = character(); apart = integer()    # made_from: J<k>_ -> the column that it was made from
if (much || vkind == "group" && any(order_S > 1)) {
  frees = much & !stays & order_S == 1 & vapply(term_S, function(n) !is.null(info[[n]]) && info[[n]]$kind != "factor", NA)
  k = unlist(lapply(list(!own_S & !frees & !joins, frees, joins), function(z) which(of_S %in% which(z))))
  k = setdiff(k, setdiff(which(of_S %in% which(joins)), independent(X)))   # when only C gets a rescue drug, rescue:smoking repeats a part of condition:smoking, so it is left out, as R does with the formula as written
  k = k[independent(X[, k, drop = FALSE])]              # X is centred, so a year and its powers can be told apart
  new = qr.Q(qr(X[, k, drop = FALSE], tol = 1e-9)) * sqrt(nrow(meta))
  new[abs(new) < 1e-8] = 0                              # in the samples of a rare feature, a column can be 0 but for rounding, which R would take for a covariate
  i = which(of_S[k] %in% which(frees)); freed = colnames(mmS)[k[i]]; meta[freed] = as.data.frame(new[, i, drop = FALSE])
  for (n in setdiff(colnames(mmS)[of_S %in% which(frees)], freed)) meta[[n]] = new[, 1]   # a covariate that only repeats others: as one column twice, R leaves this one out and no other
  j = which(of_S[k] %in% which(joins)); nm = sprintf("J%d_", seq_along(j)); meta[nm] = as.data.frame(new[, j, drop = FALSE]); fixed_safe = c(term_S[!joins], nm); made_from = setNames(colnames(mmS)[k[j]], nm)
  apart = Filter(function(l) rank(seq_along(of)) - rank(which(of != l)) == sum(of == l), setdiff(asg, 0L))   # the terms that are in the fit with all their columns
}
own_note = names(V$centres$notes) == variable; V$centres$notes[own_note] = sub("; its effects are at .*$", ".", V$centres$notes[own_note])   # the rows of a number are slopes, which hold at every value of it
notes = c(notes, V$centres$notes[vapply(names(V$centres$notes), function(n) { s = safe[[fml_dep(as.name(n))]]; !isTRUE(info[[s]]$centred) && !s %in% freed }, NA)])
# Columns that are almost the same for another reason (two measures of one thing) stay so. The job stops when R itself
# (tolerance 1e-7) would leave a column of the variable out. Next to a random effect or strata(), a NOTE names them above the
# third limit, and the job stops from 20 times it on (next to random intercepts, lmer went wrong from about 1e5 on).
fitted = cbind(stats::model.matrix(stats::as.formula(paste("~", paste(c("1", fixed_safe), collapse = " + "))), meta), own)
in_fit = function(x) { key = function(x) vapply(x, function(n) paste(split_name(n), collapse = ":"), ""); i = match(key(x), key(colnames(fitted))); ifelse(is.na(i), x, colnames(fitted)[i]) }   # without three:batch before it, R calls the columns of condition:batch:smoking condition:smoking:batch
copies = in_fit(colnames(mmS)[asg %in% twin])   # of covariates that repeat the variable: every fit leaves them out, with the NOTE below
colnames(mmS) = in_fit(colnames(mmS)); names(report) = in_fit(names(report))
both_random = if (conditional) sub("^strata\\((.*)\\)$", ", with (1 | \\1) in place of strata(\\1)", Filter(function(x) x$name == "strata", Pv$specials)[[1]]$text)   # MaAsLin 3 takes no random effect next to strata()
Q = qr(fitted, tol = 1e-7); alias_v = if (!is.na(vrow)) intersect(names(report), colnames(fitted)[Q$pivot[-seq_len(Q$rank)]]); near = length(alias_v) > 0; now = strain(fitted)
if (near && rank(which(of != 0L)) - rank(which(!of %in% c(0L, vterms))) < sum(of %in% vterms)) {   # it repeats others in earnest
  terms_v = unique(of_S[match(alias_v, colnames(mmS))]); cells = lapply(holds_S[terms_v], function(v) {   # the combinations of levels that no sample has
    v = Filter(function(n) info[[n]]$kind == "factor", v); if (length(v) < 2) return(NULL)
    n = as.data.frame(table(meta[v]), stringsAsFactors = FALSE); apply(n[n$Freq == 0, v, drop = FALSE], 1, function(x) paste(x[1], "with", and_list(x[-1]))) })
  empties = unique(unlist(cells)); out = unique(labs[as_written[terms_v[lengths(cells) > 0]]])
  held = unique(as_written[terms_v]); clears = function(l) { k = which(!of %in% c(0L, l)); v = which(of %in% setdiff(vterms, l)); rank(k) - rank(setdiff(k, v)) == length(v) }   # without the term l, can the samples give all others of the variable?
  enough = Filter(function(l) top(l) && clears(l), c(held, covs)); if (!length(enough)) enough = list(held)
  parts = function(l) info[unlist(holds_S[as_written %in% l])]
  stop(sprintf("The terms of clinical variable %1$s are aliased with other terms of the formula (%2$s): MaAsLin 3 cannot estimate them. %3$s (%4$s).", variable, paste(c(vapply(head(alias_v, 12), as_R, ""), if (length(alias_v) > 12) sprintf("%d more", length(alias_v) - 12)), collapse = ", "),
               if (length(empties)) sprintf("No sample has %s, so take %s out of the formula, or join levels in the mapping file", or_list(c(head(empties, 3), if (length(empties) > 3) sprintf("%d more", length(empties) - 3))), and_list(out))
               else paste0("Take ", or_list(vapply(enough, function(l) and_list(labs[l]), "")), " out of the formula", if (any(vapply(parts(unlist(enough)), `[[`, "", "kind") == "basis")) ", or try fewer degrees of freedom",
                                               if (any(lengths(lapply(parts(intersect(unlist(enough), covs)), `[[`, "levels")) > 4)) paste0(". A covariate that groups the samples, as clinics and persons do, can be a random effect instead, as in (1 | subject_ID)", both_random)), where), call. = FALSE)
}
alike_in = function(view, top, Z = view(fitted), own_k = stays) {   # names them, and what to take out. view(): the columns as the model compares them; own_k: the terms that are in it as written. Those with a large share almost cancel each other. In products, only the numbers are named
  Z = fitted_columns(Z); share = abs(svd(Z, nu = 0)$v[, ncol(Z)])
  part = lapply(colnames(Z), function(n) unlist(lapply(pieces(if (n %in% names(made_from)) made_from[[n]] else n), `[[`, "s"))); main = all(lengths(part[share > 0.01]) < 2); share = rep(share, lengths(part)); part = unlist(part)[share > 0.01]; share = share[share > 0.01]
  numbers = main | kinds[part] != "factor"; if (any(numbers)) { part = part[numbers]; share = share[numbers] }; txt = vapply(info[part], `[[`, "", "text"); alike = unique(txt)
  helps = vapply(alike, function(x) {                    # the others, without all terms with x. The variable itself stays
    left = !vapply(holds_S, function(h) any(vapply(info[h], function(d) d$text == x, NA)), NA); if (x == info$V1_$text) return(FALSE); Y = view(X[, which(of_S %in% which(left & !own_k)), drop = FALSE])
    strain(cbind(view(cbind(mmS, own)[, c(which(of_S %in% c(0L, which(left & own_k))), seq_len(NCOL(X))[-seq_along(of_S)]), drop = FALSE]), qr.Q(qr(Y[, independent(Y), drop = FALSE], tol = 1e-9)))) <= top }, NA)
  alike = alike[helps | vapply(alike, function(x) max(share[txt == x]), 0) > 0.3 * max(share)]; out = setdiff(alike, info$V1_$text); some = "one or more of"; if (any(helps)) { out = names(which(helps)); some = "one of" }
  lacks = unique(unlist(lapply(holds_S, function(h) if (part[[1]] %in% h && length(w <- setdiff(h, part[[1]])) && !any(vapply(holds_S, setequal, NA, w))) paste(vapply(info[w], `[[`, "", "text"), collapse = ":"))))   # smoking in year + year:smoking: with it, the year can be counted from its mean
  one = info[[part[1]]]$text; take = if (length(alike) > 1) any(helps) || !length(lacks) || kinds[[part[1]]] == "basis" else any(helps) && alike != one   # else one number alone is in the way
  list(of = and_list(alike), are = paste0(if (length(alike) < 2) "the columns with ", and_list(alike), " are almost the same numbers"), out = if (take) sprintf("Take %s out", if (length(alike) > 1 && length(out) == length(alike)) paste(some, "them") else if (length(out) > 1) paste(some, and_list(out)) else out)
                                   else if (kinds[[part[1]]] == "basis") "Give it fewer degrees of freedom, or take it out of the interaction"
                                   else if (length(lacks)) sprintf("Add %s too, or take %s out of the interaction", and_list(lacks), one) else "Take it out of the interaction")
}
if (near || (length(bar_safe) || conditional) && now > limit[3]) {
  a = alike_in(identity, limit[3]); say = sprintf("Some columns of this formula are almost the same numbers, so %s: %s. %s (%s).", if (near) "R would leave some of them out" else "its p-values can be wrong next to a random effect or strata()", a$of, a$out, where)
  if (near || now > 20 * limit[3]) stop(say, call. = FALSE)
  notes = c(notes, paste("# NOTE:", say))
}
gone = names(report)[lost(kept)]
one = if (!length(fixed_safe)) "1"                                  # MaAsLin 3 1.2.0 stops at ~ ordered(x) + (1 | g), but not when the intercept is written
safe_formula = paste("~", paste(c(one, fixed_safe, spec_safe, bar_safe), collapse = " + "))
fixed_formula = paste("~", paste(c(one, fixed_safe, spec_safe), collapse = " + "))
told = c(twin, unlist(holders(gone)$one), unlist(lapply(holders(gone)$sets, `[[`, "of")), apart)   # the lines below say what these covariates do, and the last ones are in the fit; the note that they add nothing to it would contradict that
left_out = V$aliased[!attr(V$mm, "assign")[match(V$aliased, colnames(V$mm))] %in% c(told, vterms)]
notes = c(notes[!grepl(" of other columns of the model (aliased), so ", notes, fixed = TRUE)], if (length(left_out)) aliased_columns_note(left_out))
for (n in notes) message(sub("^# ", "", n))
if (length(gone) == length(report) || length(gone) && vkind == "ordered") {   # with ordered(v), MaAsLin 3 gives no row a number as soon as R leaves one of its columns out
  lv = if (is.character(md_all[[variable]])) levels(meta$V1_); rest = setdiff(kept, which(of %in% c(-1L, vterms[1])))   # reference_levels orders text columns only
  others = Filter(function(r) { d = cbind(1, outer(as.character(meta$V1_), setdiff(lv, r), "==")); any(vapply(seq_len(ncol(d))[-1], function(j) rank(rest, d) > rank(rest, d[, -j, drop = FALSE]), NA)) }, lv)
  stop(sprintf("The effect of clinical variable %1$s cannot be told apart from that of %2$s: they hold the same difference between the samples, as when each clinic treats one group only, when only patients get a treatment, or when %1$s does not vary within a person and the person is a covariate too. MaAsLin 3 would leave a column out, and the rows of %1$s would compare something else. Take %3$s out%6$s%4$s (%5$s).",
               variable, held_by(gone, all = " together"), take_out(gone),
               if (length(others)) sprintf(". Some levels of %s can still be compared%s when reference_levels names %s as its reference level", variable, if (is.na(vrow)) sprintf(", with %s in place of %s,", vq, vform) else "",
                                           or_list(others)) else "", where,
               if (any(vapply(holders(gone)$one, function(l) rank(c(its, which(of == l))) == rank(its), NA))) "" else   # one that holds no more than the variable could not be estimated
                 sprintf(", or, if it groups the samples as clinics and persons do, make it a random effect in the key formula%s, as in visit + (1 | clinic) + (1 | subject_ID)", if (conditional) both_random else ", next to any that the model has")), call. = FALSE)
}
if (length(twin)) message(sprintf("NOTE: %1$s only %2$s %3$s, so the rows of %3$s are not adjusted for %4$s.", and_list(labs[twin]), if (length(twin) > 1) "repeat" else "repeats", variable, if (length(twin) > 1) "them" else "it"))

# ---- small random-effect groups ------------------------------------------------------
# Fewer than 4 samples per group on average in a random-effect grouping: a logistic random intercept then inflates
# prevalence coefficients and deflates their p-values. As MaAsLin 3 advises (small_random_effects), the prevalence model
# uses the groupings as fixed effects instead; the abundance model keeps the random effects. A reported column that is
# constant within every group of a grouping is collinear with those fixed effects, so it has no prevalence estimate
# (maaslin3 would still report an arbitrary coefficient for it, which is removed below). MaAsLin 3 1.2.0 stops on
# small_random_effects with two or more random-effect terms, and with a formula that deparse() writes in two lines (more
# than about 60 letters), so those get two runs (the second as small_random_effects would fit the prevalence model).
long_formula = length(deparse(stats::as.formula(paste("expr", fixed_formula)))) > 1
two_runs = small_groups && (length(bar_safe) > 1 || long_formula)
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
    message(sprintf("MaAsLin 3 1.2.0 cannot use small_random_effects with %s, so the prevalence model was fitted in a second MaAsLin 3 run with %s as %s, as small_random_effects does for one; the abundance rows come from the first run, with the random effects%s. The flag 'Prevalence association possibly induced by stronger abundance association' on a prevalence row comes from the second run: MaAsLin 3 sets it from an abundance re-fit of that run, which has %s as %s too.",
                    if (length(bar_safe) > 1) "more than one random-effect term" else "a formula this long",
                    groups_txt, if (length(rgroup) > 1) "fixed effects" else "a fixed effect", no_slope, groups_txt, if (length(rgroup) > 1) "fixed effects" else "a fixed effect"))
  for (cc in names(report)) {
    x = if (cc %in% colnames(mmS)) mmS[, cc] else if (cc == "V1_") as.integer(meta$V1_) else as.integer(meta$V1_ == sub("^V1_", "", cc))
    g = Filter(function(r) !any(tapply(x, meta[[r]], function(z) diff(range(z)) > 1e-8 * diff(range(x)))), names(rgroup))   # poly() gives equal ages values that differ in the last digit
    if (length(g)) between_only[[cc]] = unlist(rgroup[g])
  }
}
# Columns can also be constant within the groups only together: the effects of age within each level (condition +
# condition:age) add up to age, and two kinds of sites that only patients have add up to "patient". MaAsLin 3 then leaves
# one of them out without a word, and the rows of the others compare something else (A with C, for "within A"). So a
# column has a prevalence estimate only if the groups and all other columns together do not give it. strata() compares
# within its groups too.
within = if (small_groups) names(rgroup) else sub("^strata\\((.*)\\)$", "\\1", grep("^strata\\(", spec_safe, value = TRUE)); groups_of = paste(names(gsafe)[match(within, gsafe)], collapse = " and ")
together = beside = crowded = character()   # these reported columns, without `gone`; beside: those that a covariate takes away, as it changes with the variable within the groups (the age at each visit)
if (length(within)) {
  G = do.call(cbind, lapply(within, function(r) stats::model.matrix(~ 0 + g, list(g = meta[[r]]))))
  together = setdiff(names(report)[lost(kept, G)], c(names(between_only), gone)); beside = setdiff(together, names(report)[lost(its, G)])
  # Within the groups, columns can also be almost the same: a square of the year next to the visit, without the year itself. From a condition number of about 560,000 on, clogit() then left one out without a word, and with the
  # groups as fixed effects, glm() went wrong from 20 million on. So from 100,000 on, no row gets a number. Covariates that are alike among themselves (the days, and an age computed from the dates) do no harm: clogit() gets them
  # as columns that do not overlap (in_strata()), and glm() tells them apart, but for those that are the same to about ten digits
  in_groups = function(M) { M = scale(M, scale = FALSE); R = qr.resid(qr(G), M); R[, colSums(R^2) < 1e-18 * colSums(M^2)] = 0; R }
  most = 1e5; crowded = setdiff(names(report), c(names(between_only), gone, together)); Y = in_groups(fitted[, !colnames(fitted) %in% copies, drop = FALSE]); k = colnames(Y) %in% c("V1_", names(report))
  others = function(tol) fitted_columns(Y[, !k, drop = FALSE], tol); by = strain(cbind(Y[, k, drop = FALSE], qr.Q(qr(others(1e-9), tol = 1e-9))))
  if (length(crowded) && by > most) {
    crowd = alike_in(in_groups, most, Y[, k | colnames(Y) %in% colnames(others(1 / by)), drop = FALSE], own_S)
    message(sprintf("NOTE: Within %s groups, some columns of this formula are almost the same numbers: %s. The prevalence model compares samples within these groups only, so its p-values can be wrong, and its rows have no number. %s (%s).", groups_of, crowd$of, crowd$out, where))
  } else crowded = character()
}

# ---- MaAsLin 3 -----------------------------------------------------------------
# Safe names: maaslin3 builds formulas from column names and rewrites feature names (taxonomy strings, spaces).
feat = rownames(counts)
fid = paste0("F", seq_along(feat))
dat = as.data.frame(t(as.matrix(counts)))
dimnames(dat) = list(sid, fid)
n_singular = 0
# MaAsLin 3 fits the abundance model of a feature in the samples that have it. When an effect cannot be told apart from
# the other terms there (condition * smoking, and no non-smoker of B has the feature), R leaves a column out, and each
# column with a share in it gets the number of another comparison (B vs A in smokers, for "at smoking = no"). MaAsLin 3
# 1.2.0 means to drop such fits ("Metadata dropped during fitting (rank deficient)"), but it never notices them.
# only_estimated() takes these numbers out of each fit, before MaAsLin 3 tests the others against the median coefficient.
# The joint test group(v) loses its number when a level that these samples have is one of the columns left out: it would
# compare the others only, under the name of all. A row of ordered(v) is the difference of two columns, and so is its share.
m3 = asNamespace("maaslin3"); wrap_up = "fitting_wrap_up"
if (!all(c("fit_properly", "output", "fit", "dat_sub") %in% names(formals(get0(wrap_up, m3)))))
  stop("MaAsLin 3 ", packageVersion("maaslin3"), " no longer has the function ", wrap_up, "() of version 1.2.0, in which FALAPhyl takes out the abundance rows that a feature's samples cannot give; ",
       "fit_m3() in clinical_association.R must be updated.", call. = FALSE)
if (conditional && !all(c("x", "strata", "control") %in% names(formals(get0("coxph.fit", asNamespace("survival"))))))
  stop("survival ", packageVersion("survival"), " no longer has the function coxph.fit() of version 3.8, in which FALAPhyl counts each column from the mean of its group for strata(); ",
       "fit_m3() in clinical_association.R must be updated.", call. = FALSE)
not_told = "Not estimable: in the samples that have this feature, this effect cannot be told apart from another term of the formula"
fit_m3 = function(formula, small) {
  out_dir = tempfile("maaslin3_")  # fresh output folder per run; maaslin3's own plots are off
  taken = character()
  only_estimated = function(para, fit, feature, d) {   # para: a row per column (coef, SE, p, name); d: all samples, expr is NA where the feature is absent
    if (inherits(fit, c("glm", "glmerMod", "coxph"))) return(para)   # the prevalence model uses all samples
    mixed = inherits(fit, "merMod"); b = if (mixed) lme4::fixef(fit) else coef(fit)
    X = stats::model.matrix(stats::delete.response(stats::terms(if (mixed) formula(fit, fixed.only = TRUE) else formula(fit))), d[!is.na(d$expr), , drop = FALSE])
    X = X[, !colnames(X) %in% copies, drop = FALSE]
    out = !colnames(X) %in% names(b)[!is.na(b)]   # left out: aliased, or of a level that these samples lack. Without the reference level, R takes the next level in its place
    if (!any(out)) return(para)
    X = sweep(X, 2, pmax(apply(abs(X), 2, max), .Machine$double.xmin), "/")
    share = qr.coef(qr(X[, !out, drop = FALSE]), X[, out, drop = FALSE])
    step = if (vkind == "ordered") match(names(report), rownames(share))   # NA: MaAsLin 3 gives none of the rows a number when a level is missing or left out
    if (length(step) > 1 && !anyNA(step)) share[step[-1], ] = share[step[-1], , drop = FALSE] - share[step[-length(step)], , drop = FALSE]
    lost = !is.na(para[[1]]) & para$name %in% intersect(names(report), rownames(share)[apply(is.na(share) | abs(share) > 1e-6, 1, any)])   # with fewer rows of covariates, MaAsLin 3 would draw other random numbers for the tests of all others
    if (vkind == "group") lost = lost | !is.na(para[[3]]) & para$name == "V1_" & any(out & startsWith(colnames(X), "V1_") & colSums(X != 0) > 0)
    para[lost, 1:3] = NA; taken <<- c(taken, paste(feature, para$name[lost]))
    para
  }
  # strata(): clogit() takes exp() of a sum that also holds the differences between the groups. They drop out of its model, but from about 700 on exp() has no number for the sum. Next to the age at each visit, p-values then were
  # missing, or wrong without a note (1e-190 in place of 0.35). Counted from the mean of each group, it is the same model.
  # What is left of a column that is the same in the whole group (one age per person, as poly(age, 2)) is rounding, which coxph.fit() would scale up to a covariate, so it is set to 0. And coxph.fit() leaves out a column that
  # differs from a combination of the others by less than a millionth, so the covariates go in as columns that do not overlap, each in its place. Those that repeat the variable are left out before: else the others would
  # go in as what they hold beside the variable, and its rows would not be adjusted for them.
  # toler.inf turns one warning of coxph.fit() off: "Loglik converged before variable 3; coefficient may be infinite". None is infinite here, as MaAsLin 3 adds samples with and without the feature. The warning only says that one more step
  # would still move a coefficient by more than 1e-9 and 1/30,000 of its size. After the likelihood has come to rest, this happens to one that is 0 (in a taxon that only one visit has) and, in large studies, to that of a level that hardly
  # any sample has (one of 1,800 after antibiotics). The numbers are right then, but MaAsLin 3 gives no row of a feature with a warning a q-value
  in_strata = function(x, g) {
    x[, colnames(x) %in% copies] = 0; x[] = apply(x, 2, function(v) { own = v - stats::ave(v, g); if (sum(own^2) < 1e-18 * sum(v^2)) 0 * v else own })
    k = setdiff(colnames(x), names(report)); Z = fitted_columns(x[, k, drop = FALSE]); x[, k] = 0; x[, colnames(Z)] = qr.Q(qr(Z, tol = 1e-9)); x
  }
  if (conditional) invisible(suppressMessages(trace("coxph.fit", where = asNamespace("survival"), print = FALSE, tracer = substitute({ x <- IN_STRATA(x, strata); control$toler.inf <- 1e99 }, list(IN_STRATA = in_strata)))))
  invisible(suppressMessages(trace(wrap_up, where = m3, print = FALSE, tracer = substitute(if (fit_properly) output$para <- TAKE(output$para, fit, colnames(features)[x], dat_sub), list(TAKE = only_estimated)))))
  tryCatch({
    withCallingHandlers(
      maaslin3(input_data = dat, input_metadata = meta, output = out_dir, formula = formula, small_random_effects = small, standardize = FALSE,
               min_prevalence = opt$min_prevalence, normalization = "TSS", transform = "LOG",
               plot_summary_plot = FALSE, plot_associations = FALSE, save_models = FALSE, cores = 1, verbosity = "WARN"),
      message = function(m) if (grepl("boundary (singular) fit", conditionMessage(m), fixed=TRUE)) { n_singular <<- n_singular + 1; invokeRestart("muffleMessage") }
                            else if (startsWith(conditionMessage(m), "fixed-effect model matrix is rank deficient")) invokeRestart("muffleMessage"),   # for each feature, without its name; the NOTEs say what is left out
      warning = function(w) if (grepl("has moved to the reformulas package", conditionMessage(w), fixed=TRUE)) invokeRestart("muffleWarning"))  # lme4 2.x notice (findbars, nobars), not actionable here
    # MaAsLin 3 writes the level 6" tube as "6\" tube", which R reads only as "6"" tube". Not before a tab: a level can end in a backslash.
    # As bytes, so that an accent stays as it is in every locale
    results_file = file.path(out_dir, "all_results.tsv")
    writeLines(gsub('\\\\"(?!\t)', '""', readLines(results_file), perl = TRUE, useBytes = TRUE), results_file, useBytes = TRUE)
    r = read.delim(results_file, check.names = FALSE, stringsAsFactors = FALSE,
                   colClasses = c(feature = "character", value = "character", error = "character"))
    r$error[r$model == "abundance" & paste(r$feature, r$name) %in% taken] = not_told
    r
  }, finally = { invisible(suppressMessages({ untrace(wrap_up, where = m3); if (conditional) untrace("coxph.fit", where = asNamespace("survival")) })); unlink(out_dir, recursive = TRUE) })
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
per_unit = unname(vapply(res$name, function(nm) prod(vapply(pieces(nm), function(p) if (info[[p$s]]$kind == "basis") info[[p$s]]$sd else 1, 0)), 0)); res$coef = res$coef / per_unit; res$stderr = res$stderr / per_unit
for (cc in names(between_only)) {
  no_prev = res$model == "prevalence" & res$name == cc
  res[no_prev, c("coef", "stderr", "pval_individual", "qval_individual")] = NA
  res$error[no_prev] = sprintf("Not estimable: %s does not vary within %s groups, which the prevalence model includes as a fixed effect (fewer than 4 samples per group)",
                               if (report[[cc]] == main_label) variable else report[[cc]], paste(between_only[[cc]], collapse = " and "))
}
for (tm in unique(report[names(between_only)])) {
  cc = intersect(names(between_only)[report[names(between_only)] == tm], names(report)); v1 = info$V1_
  lv = if (tm == main_label && vkind != "group" && !is.null(v1) && v1$kind == "factor") {
    l = sub("^V1_", "", cc); paste0(" (", paste(l, "vs", if (vkind == "ordered") v1$levels[match(l, v1$levels) - 1] else v1$ref, collapse = ", "), ")")
  } else
    if (length(cc) < sum(report == tm)) sprintf(" (%d of its %d rows per feature)", length(cc), sum(report == tm)) else ""
  message(sprintf("%s%s does not vary within %s groups, so it has no prevalence estimate (MaAsLin 3 advises one sample per group, or group means, for such variables).",
                  if (tm == main_label) variable else tm, lv, paste(unique(unlist(between_only[cc])), collapse = " and ")))
}
for (n in c(together, crowded)) {
  no_prev = res$model == "prevalence" & res$name == n; res[no_prev, c("coef", "stderr", "pval_individual", "qval_individual")] = NA
  res$error[no_prev] = sprintf("Not estimable: the prevalence model compares samples within %1$s groups only, and %2$s", groups_of,
                               if (n %in% crowded) paste("there", crowd$are) else if (n %in% beside) paste("there this effect changes together with", held_by(n, G))
                               else sprintf("this effect is a difference between %s groups", groups_of))
}
for (b in c(FALSE, TRUE)) for (tm in unique(report[setdiff(together, if (!b) beside)])) {
  cols = Filter(function(n) report[[n]] == tm && n %in% beside == b, together); if (!length(cols)) next
  message(sprintf("%s has no prevalence estimate in %d of its %d rows per feature: the prevalence model compares samples within %s groups only, and %s.",
                  if (tm == main_label) variable else tm, length(cols), sum(report == tm), groups_of,
                  if (b) sprintf("there these effects change together with %s. Without %s, these rows have an estimate", held_by(cols, G), take_out(cols, G))
                  else sprintf("these rows are differences between %s groups (MaAsLin 3 advises one sample per group, or group means, for such comparisons)", groups_of)))
}
for (tm in unique(report[gone])) {   # in both models
  cc = gone[report[gone] == tm]; k = res$name %in% cc; res[k, c("coef", "stderr", "pval_individual", "qval_individual")] = NA
  for (n in cc) res$error[res$name == n] = paste("Not estimable: the samples cannot tell this effect apart from that of", held_by(n, all = " together"))
  message(sprintf("%s has no estimate in %d of its %d rows per feature: the samples cannot tell these effects apart from that of %s, as when each clinic treats one group only. Without %s, these rows can have an estimate.",
                  if (tm == main_label) variable else tm, length(cc), sum(report == tm), held_by(cc, all = " together"), take_out(cc)))
}
k = sum(res$error %in% not_told)
if (k) message(sprintf("%d of %d abundance rows have no number: in the samples that have the feature, the comparison cannot be told apart from another term of the formula (see the column error).", k, sum(res$model == "abundance")))
k = sum(res$model == "abundance" & grepl("No data points have the baseline factor level", res$error, fixed = TRUE))   # MaAsLin 3's own note
if (k) message(sprintf("%d of %d abundance rows have no number, because no sample with the feature has the reference level of %s or of a covariate (see the column error). A reference level that more samples have (config key reference_levels) can give more of them one.",
                       k, sum(res$model == "abundance"), variable))
# q-values within each term, over its abundance and prevalence rows that MaAsLin 3 tested (those with a
# qval_individual). maaslin3's own qval_individual pools every term of the model, covariates included, and those
# covariate rows are not reported here. For the main effect this is the variable's own family, as before.
qval = rep(NA_real_, nrow(res))
for (tm in unique(res$term)) { k = res$term == tm & !is.na(res$qval_individual); qval[k] = p.adjust(res$pval_individual[k], method = "BH") }

# contrast: what each row compares. An interaction row names the variable's part, then each partner. A term that larger
# interactions hold too, as the variable itself in condition * age, is at one value of the columns that only these have: the
# reference level (factors), the mean (numeric columns counted from it) or 0. A number next to a higher power of itself, as
# condition:age next to condition:I(age^2), is a slope at that value only.
# In condition + condition:age, without age as a term of its own, R gives each level its own effect of age (a 2 in facS),
# the first level too. Such a row compares no levels: it is the effect within its level.
part_txt = function(p, own, term = 0) {
  d = info[[p$s]]
  if (term && d$kind == "factor" && facS[p$s, term] == 2) return(if (own) paste("within", p$level) else sprintf("%s = %s", d$text, p$level))
  if (own) return(if (d$kind == "factor") paste(p$level, "vs", d$ref) else sprintf("per SD (%s)", signif(d$sd, 3)))
  if (d$kind == "factor") sprintf("%s (%s vs %s)", d$text, p$level, d$ref)
  else if (d$kind == "numeric") sprintf("%s (per SD, %s)", if (is.null(d$of) || power[[p$s]] < 2) d$text else sprintf("(%s - mean)^%d", if (isTRUE(all.equal(stats::sd(value(mean_txt[[d$of]])), stats::sd(value(d$of))))) mean_txt[[d$of]] else d$of, power[[p$s]]), signif(d$sd, 3)) else sprintf("%s (basis column %d)", d$text, d$j)
}
where_txt = function(d) if (!is.null(d$of)) mean_txt[[d$of]] else if (d$kind == "basis") paste("every column of", d$text) else d$text
# Which rows depend on the place that a number is counted from, or on the reference level of a factor? Those that change when
# it is another one, if that is the same model. That is not only so in larger terms of the row: next to year:temp, the slopes
# of I(year / 10) within the groups hold at one temp, and next to the square of a year at one year
Q = qr(fitted_columns(fitted), tol = 1e-9); places = list()
moved = (facS == 2 & kinds[rownames(facS)] == "factor") + 0   # the columns that were moved in each term, 2: as powers. A factor with all its levels in a term (a 2 in facS) has no reference level there
place = function(n, x, j, at, how = 1) {               # with x for the column n in the terms j. at: the text
  if (!length(j)) return(); M = mmS; for (k in j) M[, of_S == k] = stats::model.matrix(tS, replace(term_meta[[k]], n, list(x)))[, of_S == k]
  b = qr.coef(Q, fitted_columns(M)); rows = Filter(function(r) any(abs(b[r, colnames(b) != r]) > 1e-6, na.rm = TRUE), setdiff(intersect(names(report), rownames(b)), gone))
  moved[n, j] <<- how; places <<- c(places, list(list(at = at, n = n, rows = rows)))
}
away = function(x) x + stats::sd(x) + abs(mean(x))     # far enough to be seen next to a number as large as a year
for (n in setdiff(rownames(facS), "V1_")) { d = info[[n]]; j = which(facS[n, ] > 0)
  if (d$kind == "factor") { place(n, factor(meta[[n]], levels = rev(d$levels)), Filter(function(k) facS[n, k] == 1 && without(k, n), j), sprintf("%s = %s (reference)", d$text, d$ref)); next }
  for (z in unique(mid[j, n])) { k = j[mid[j, n] == z]; x = term_meta[[k[1]]][[n]]; to = if (z) "= mean" else "= 0"; p = if (power[[n]] > 1 && z != 1) Filter(function(i) can(n, i, FALSE), k)
    if (length(p)) { y = value(base[[n]]); place(n, away(if (z) y - mean(y) else y)^power[[n]], p, paste((if (z) mean_txt else base_txt)[[base[[n]]]], to), 2) }
    place(n, away(x), Filter(function(i) can(n, i, TRUE), setdiff(k, p)), paste(where_txt(if (z) d else d[c("kind", "text")]), to)) }
}
same = function(n, nm, how = 1) !nm %in% gone && all(moved[n, facS[n, ] > 0] >= how) && !any(vapply(places, function(p) p$n == n && nm %in% p$rows, NA))   # the row nm is the same wherever n is counted from
at_txt = function(j, nm) {                             # j: the term of the row nm
  v = holds_S[[j]]; w = by_level[[j]]                    # within a level of these, terms without them count too
  as_v = c(list(setdiff(v, w)), if ("V1_" %in% v) lapply(rep_cols, function(n) c(n, setdiff(v, c(w, "V1_")))), if (identical(v, "V1_")) holds_S[as_written %in% twin])   # the row's own columns, and the same with a covariate that repeats the variable
  larger = unlist(lapply(every, function(k) lapply(as_v, function(x) if (all(x %in% holds_S[[k]])) { o = setdiff(holds_S[[k]], c(x, v)); setNames(mid[k, o] > 0, o) })), recursive = FALSE); others = logical()   # the other columns of each larger term; TRUE: counted from its mean there
  for (o in larger) if (length(o <- o[!vapply(names(o), same, NA, nm = nm)])) {   # such a term is 0 where one of them is, so it does not need a second place for a number that has one
    second = vapply(names(o), function(n) any(number[names(others)] == number[[n]] & (others != o[[n]] | !others & zero[names(others)] != zero[[n]])), NA); others = c(others, if (all(second)) o else o[!second])
  }
  at = unlist(Map(function(n, z) { d = info[[n]]; if (d$kind == "factor") sprintf("%s = %s (reference)", d$text, d$ref) else paste(where_txt(if (z) d else d[c("kind", "text")]), if (z) "= mean" else "= 0") }, names(others), others))
  slope = lapply(v[power[v] > 0], function(p) {
    z = unlist(lapply(every, function(k) { h = holds_S[[k]]; if (!all(vapply(setdiff(v, c(p, w)), function(q) any(h == q | base[h] == base[[q]] & power[h] > power[[q]]), NA))) return()
      h = setdiff(h[base[h] == base[[p]] & power[h] > power[[p]]], v); mid[k, Filter(function(n) !same(n, nm, 2), h)] == 2 }))   # TRUE: a power of the number counted from its mean
    c(if (any(!z)) paste(base_txt[[base[[p]]]], "= 0"), if (any(z)) paste(mean_txt[[base[[p]]]], "= mean"))
  })
  at = unique(c(at, unlist(slope), unlist(lapply(places, function(p) if (nm %in% p$rows && !p$n %in% c(names(unlist(larger)), v)) p$at)))); if (length(at)) paste0(" at ", paste(at, collapse = " and ")) else ""
}
contrast = vapply(seq_len(nrow(res)), function(i) {
  nm = res$name[i]
  if (vkind == "group") return(sprintf("joint test of %s", paste(levels(meta$V1_), collapse = ", ")))
  if (vkind == "ordered") { lv = levels(meta$V1_); k = match(sub("^V1_", "", nm), lv); return(paste(lv[k], "vs", lv[k - 1])) }
  ps = pieces(nm); own = vapply(ps, function(p) p$s == "V1_", logical(1)); term = attr(mmS, "assign")[match(nm, colnames(mmS))]; at = at_txt(term, nm)
  if (length(ps) == 1) return(paste0(part_txt(ps[[1]], TRUE), at))
  paste0(part_txt(ps[[which(own)[1]]], TRUE, term), ", by ", paste(vapply(ps[!own], part_txt, "", own = FALSE, term = term), collapse = " and "), at)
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
untested = unique(contrast[res$name %in% gone & res$term == main_label]); no_test = all(is.na(out$qval[out$term == main_label]))
model_txt = c(sprintf("feature ~ %s%s", Pv$rhs, if (small_groups) sprintf("; prevalence: %s as %s", groups_txt, if (length(rgroup) > 1) "fixed effects" else "a fixed effect") else ""),
              n_line(sum(ok), sum(!ok), miss, empty, ids = FALSE), if (any(out$term != main_label)) "interaction rows: see the table",
              if (!no_test) c(if (length(untested)) paste("not tested:", paste(untested, collapse = ", ")), if (all(is.na(out$pval[out$term == main_label & out$model == "prevalence"]))) "no prevalence estimates: see the table"))
room = function(size, side = 0) floor((120 * opt$width - 40 - 8.8 * side) / size)   # letters on a line of the plot, next to labels (size 8.8) of so many letters. Each is 0.6 of the font size wide, as a typewriter's: the image has other fonts than a Mac
in_lines = function(parts, size = 11) {
  wide = max(30, room(size)); add_part = function(out, x) { k = length(out); if (nchar(out[k]) + nchar(x) + 5 > wide) c(out, x) else replace(out, k, paste(out[k], x, sep = "  |  ")) }
  paste(Reduce(add_part, unlist(lapply(parts, strwrap, width = wide))), collapse = "\n")
}
sig = out[!is.na(out$qval) & out$qval < 0.25 & !flagged & out$term == main_label, , drop=FALSE]
if (nrow(sig) == 0 || vkind == "group") {   # group(): a joint test of the levels, with no coefficient to plot
  p = ggplot() + annotate("text", x = 0, y = 0, size = 5, colour = "#191919",
                          label = in_lines(if (no_test) sprintf("No estimate for %s in this model, so it was not tested (see the log)", variable)
                                           else if (nrow(sig) == 0) sprintf("No features with q < 0.25 for %s", variable)
                                           else sprintf("%d features with q < 0.25 for %s: joint tests of its levels, which have no coefficient; see the table", length(unique(sig$Feature)), vform), 15)) +
    theme_void() + labs(title = in_lines(sprintf("%s: MaAsLin 3 associations", variable), 13.2), subtitle = in_lines(model_txt)) +
    theme(plot.margin = margin(12, 12, 12, 12))
} else {
  best = sig[order(sig$qval), , drop=FALSE]
  best = best[!duplicated(best$Feature), , drop=FALSE]  # each feature's most significant row
  top_n = 25
  if (nrow(best) > top_n) model_txt = c(model_txt, sprintf("the %d smallest q of %d features", top_n, nrow(best)))
  best = best[seq_len(min(top_n, nrow(best))), , drop=FALSE]
  sig = sig[sig$Feature %in% best$Feature, , drop=FALSE]
  lab = setNames(short_names(best$Feature), best$Feature); side = max(nchar(lab, "bytes"))
  sig$label = factor(lab[sig$Feature], levels = lab[best$Feature[order(best$coef)]])
  sig$panel = paste0(sig$model, ": ", sig$contrast)
  tiers = c("q < 0.1", "0.1 <= q < 0.25")  # ASCII only: under a C locale R writes other glyphs as dots
  sig$tier = factor(ifelse(sig$qval < 0.1, tiers[1], tiers[2]), levels = tiers)
  p = ggplot(sig, aes(x = coef, y = label)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "#9c9c9c", linewidth = 0.4) +
    geom_errorbar(aes(xmin = coef - stderr, xmax = coef + stderr), orientation = "y", width = 0.3, linewidth = 0.6, colour = "#257de0") +
    geom_point(aes(fill = tier), shape = 21, size = 3, stroke = 0.9, colour = "#257de0") +
    scale_fill_manual(values = setNames(c("#257de0", "white"), tiers), name = NULL) +
    facet_wrap(~ panel, scales = "free_x", labeller = label_wrap_gen(max(15, room(9, side) / wrap_dims(length(unique(sig$panel)))[2] - 3))) +
    labs(title = in_lines(sprintf("%s: features with q < 0.25 (MaAsLin 3)", variable), 13.2), subtitle = in_lines(model_txt), x = "Coefficient (+/- 1 SE)", y = NULL,
         caption = in_lines("abundance: log2 fold change; prevalence: log odds. Numeric terms are per SD (centred at their mean where that keeps the model; see the log); basis columns (poly, ns) are not divided by their SD.", 9)) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_line(colour = "#efefef"), legend.position = "top", plot.title.position = "plot",
          strip.background = element_rect(fill = "#efefef", colour = NA), plot.caption = element_text(colour = "#666666"))
}
ggsave(gsub("%", "%%", opt$svg, fixed = TRUE), plot = p, width = opt$width, height = opt$height)   # a single % is a page number to svglite
