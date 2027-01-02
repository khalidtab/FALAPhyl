#!/usr/local/bin/Rscript --vanilla
# Constrained ordination (vegan): dbrda on a distance matrix, rda on CLR counts or PhILR coordinates, cca on counts.
set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))
suppressWarnings(suppressMessages(library(vegan)))
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(splines)))   # ns() and bs() in a formula
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(if (length(here)) dirname(normalizePath(here)) else ".", "model_utils.R"))

option_list = list(
  make_option("--reference_levels", type="character", default="", help="Config key reference_levels for the columns of the formula, as the rule passes it: URL-encoded <column>=<level> pairs, each followed by '&' [default none]"),
  make_option(c("-t", "--type"), type="character", default=NULL, help="dbrda | rda | cca"),
  make_option(c("-i", "--input"), type="character", default=NULL, help="dbrda: distance matrix; rda/cca: feature table tsv (features x samples), or the PhILR coordinates (samples x balances) for rda"),
  make_option("--counts", type="character", default="", help="With a distance matrix or PhILR coordinates as -i: the feature table (data/tsv/{sample}.tsv); its samples without reads are left out [default none]"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file"),
  make_option(c("-f", "--formula"), type="character", default=NULL, help="Right-hand side of the model, e.g. 'condition + age'; give it as --formula=<text> when it starts with '-'"),
  make_option(c("-k", "--blocks"), type="character", default="", help="Mapping column of subjects (blocks) for the permutations; empty = free permutations [default free]"),
  make_option(c("-K", "--blocks_key"), type="character", default="beta_models", help="Where -k came from, for messages: beta_models (the model's own blocks), beta_blocks, or unset (neither is set) [default %default]"),
  make_option(c("-u", "--subject"), type="character", default="", help="Mapping column of subjects (config key subjectID) for the warning on free permutations; empty = no check [default none]"),
  make_option(c("-p", "--permutations"), type="integer", default=999, help="Number of permutations, at least 2 [default %default]"),
  make_option(c("-n", "--name"), type="character", default="", help="Model name (used in messages)"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Output text file"),
  make_option(c("-s", "--svg"), type="character", default=NULL, help="Output triplot (svg)"),
  make_option(c("-x", "--width"), type="double", default=8, help="SVG width"),
  make_option(c("-y", "--height"), type="double", default=6, help="SVG height")
)
opt = parse_args(OptionParser(option_list=option_list))
if (is.null(opt$type) || !opt$type %in% c("dbrda", "rda", "cca")) stop("-t must be dbrda, rda or cca.", call.=FALSE)
if (is.null(opt$input) || is.null(opt$mapping) || is.null(opt$output)) stop("-i, -m and -o are required.", call.=FALSE)
if (is.na(opt$permutations) || opt$permutations < 2) stop("permutations must be a whole number of at least 2 (config key beta_models: permutations).", call.=FALSE)
if (!opt$blocks_key %in% c("beta_models", "beta_blocks", "unset")) stop("-K must be beta_models, beta_blocks or unset, got '", opt$blocks_key, "'.", call.=FALSE)
blocks = if (is.null(opt$blocks) || is.na(opt$blocks)) "" else trimws(opt$blocks)
method = opt$type
notes = character()

# ---- load the response -------------------------------------------------------
first_line = (function(l) l[!grepl("^# ", l)][1])(readLines(opt$input, n = 3, warn = FALSE))
is_coords = grepl("PhILR_coords", basename(opt$input)) || (method != "dbrda" && startsWith(first_line, "\t"))  # coordinates file: blank corner cell
balance_arrows = FALSE   # the arrows of single balances mean something only with a tree of the taxa; philr.R's tree is random
read_features = function(f) {   # `biom convert --to-tsv` layout: comment line(s), "#OTU ID" header, features x samples
  l = readLines(f, warn = FALSE)
  l = l[!grepl("^# ", l)]
  read.delim(text = l, quote = "", comment.char = "", check.names = FALSE, row.names = 1)
}
if (method == "dbrda") {
  Y = read_matrix(opt$input)
  ids = rownames(Y)
} else if (is_coords) {
  if (method == "cca") stop("cca needs counts, not PhILR coordinates.", call.=FALSE)
  Y = read_matrix(opt$input)
  ids = rownames(Y)
} else {
  Y = t(as.matrix(read_features(opt$input)))   # samples x features counts
  ids = rownames(Y)
}
empty = if (method == "dbrda" || is_coords) intersect(ids, empty_samples(opt$counts)) else ids[rowSums(Y) == 0]   # without reads

map0 = read_mapping(opt$mapping, groups = group_columns(opt$formula, c(blocks, opt$subject)))   # as numbers, the subjects 1.1 and 1.10 would be one
blocks = read_model_blocks(map0, blocks, opt$name, opt$blocks_key)   # "" = free permutations
where = paste0("config key beta_models", if (nzchar(opt$name)) paste0(" (model '", opt$name, "')"), ": formula")
v = validate_formula(opt$formula, formula_samples(map0, ids[!ids %in% empty]), method, where, refs = reference_levels_arg(opt$reference_levels), empty = empty)   # the shared validator (model_utils.R)
if (!nzchar(v$fixed)) fml_stop(where, sprintf("The formula '%s' has no terms to test, e.g. condition + age", v$rhs))
bf = formula_blocks(v, blocks, opt$blocks_key, opt$name, where)    # strata(g), Error(g) or cluster(g): the blocks g
blocks = bf$blocks; blocks_key = bf$key
check_block_values(v$frame, blocks, opt$name, blocks_key)
vt = vegan_terms(v$fixed)                       # the constraints: no intercept token, no special; (age > 50) as I((age > 50)), whose
rhs = vt$rhs; back = vt$back                    # label survives vegan's and update()'s rebuilt formulas, and back() writes as age > 50
mod = list(header = v$header, vars = unique(unlist(lapply(model_terms(rhs), term_vars, map = v$frame))))
Y = if (method == "dbrda") as.dist(Y[rownames(v$frame), rownames(v$frame)]) else Y[rownames(v$frame), , drop = FALSE]
map = v$frame

if (method == "rda" && !is_coords) {            # centred log-ratio, pseudocount 0.5
  L = log(Y + 0.5)
  Y = L - rowMeans(L)
  notes = c(notes, "rda on CLR-transformed counts (pseudocount 0.5)")
} else if (method == "rda") {
  notes = c(notes, "rda on PhILR coordinates (euclidean)",
            if (!balance_arrows) "PhILR coordinates come from a random tree: balance arrows are not drawn")
} else if (method == "cca") {
  Y = Y[, colSums(Y) > 0, drop = FALSE]
  notes = c(notes, "CAUTION: cca uses chi-square distances on raw counts and is not designed for compositional data; interpret with caution and compare with the CLR-based rda.")
} else {
  notes = c(notes, "dbrda on the supplied dissimilarity matrix")
}
lhs = if (method == "dbrda") "D" else "Y"
header = c(mod$header, paste("#", notes),
           sprintf("# model: %s ~ %s | method = %s | blocks = %s | permutations = %d", lhs, vegan_rhs(v), method, bf$text, opt$permutations))

# ---- fit ---------------------------------------------------------------------
partial = length(v$conditions) > 0             # Condition(): refitted without the columns the conditions hold (partial_design())
pd = if (partial) partial_design(rhs, map, v$Z, w = if (method == "cca") rowSums(Y) / sum(Y))
fml = as.formula(paste("Y ~", rhs))
fit = if (partial) partial_fit(method, Y, pd) else switch(method, dbrda = dbrda(fml, data = map), rda = rda(fml, data = map), cca = cca(fml, data = map))
nperm = opt$permutations
b = block_vector(map, blocks); sch = term_schemes(map, rhs, b)
if (partial) sch = sch[setdiff(names(sch), pd$empty)]
Zw = if (partial) pd$Z; kw = if (partial) pd$keep
W = names(sch)[sch == "within"]; S = names(sch)[sch == "whole"]
der = derived_terms(map, sch, b)               # subject-level terms whose variables vary within blocks: NA
hid = list(terms = hidden_terms(map, rhs, b, sch, "terms", Zw), margin = hidden_terms(map, rhs, b, sch, "margin", Zw))
P = perm_matrix(nrow(map), b, nperm)
few = !is.null(b) && nrow(P) < 2              # one rearrangement only: no within p-value (vegan_perms)
wz = if (partial) within_condition_line(map, pd$Z, b, blocks, v$conditions)   # conditions that vary within blocks: no valid within-block test
g = if (length(S)) gram(method, Y = if (method != "dbrda") Y, D = if (method == "dbrda") Y)
ent = entangled_terms(sch, der, map)           # shares a variable with a within-block or derived term: NA, by terms and margin
within_why = sprintf("permutations within blocks of %s", blocks); whole_why = sprintf("relabellings of whole blocks of %s", blocks)
plines = character(); notes = c(v$notes, bf$notes, vegan_intercept_note(v, lhs), if (partial) partial_notes(pd, v$conditions))
if (is.null(b)) {
  plines = c(scheme_line("free", P, blocks), floor_line(n_groupings(map, mod$vars, NULL, "free")))
  if (nzchar(blocks)) notes = c(notes, sprintf("# NOTE: every block of %s has one sample, so the permutations are free.", blocks))
  if (blocks_key == "unset") notes = c(notes, free_warning(map, rhs, opt$subject))
} else {
  notes = c(notes, mixed_warnings(map, rhs, b, blocks), scheme_notes(map, b, sch, setdiff(names(sch), c(names(ent), names(der), unlist(hid)))))
  wvars = mod$vars[!vapply(mod$vars, constant_within, logical(1), map = map, b = b)]
  if (length(W) && length(wvars)) plines = c(scheme_line("within", P, blocks, W, all_terms = !length(S)), floor_line(n_groupings(map, wvars, b, "within")))
}
whole_rows = list(); plines_whole = list()   # each subject-level term: its relabellings (shared by terms and margin) and header lines
tab = function(by) {
  a = tryCatch(if (partial && by == "margin") anova(fit, by = by, scope = pd$scope, permutations = vegan_perms(P)) else anova(fit, by = by, permutations = vegan_perms(P)),
               error = function(e) e)
  if (inherits(a, "error")) return(paste("not available:", back(conditionMessage(a))))
  if (partial) rownames(a) = partial_rows(rownames(a), pd)
  h = keep_heading(a); pc = grep("^Pr\\(", colnames(a)); vp = a[[pc]]   # vp: vegan's own p-values
  scheme = rep(if (is.null(b)) "free" else "within", nrow(a))
  if (!is.null(b) && by == "axis" && (length(S) || length(hid$terms))) {
    a[, pc] = NA
    notes <<- c(notes, if (length(S)) sprintf(paste("# WARNING: the p-values by axis are NA: the model has subject-level terms (%s), which permutations",
                                                    "within blocks of %s cannot test, and the axis tests have no whole-block version."), paste(S, collapse = ", "), blocks)
                       else sprintf(paste("# WARNING: the p-values by axis are NA: %s %s a subject-level part, which permutations within blocks of %s",
                                          "cannot test, and the axis tests have no whole-block version."), and_list(hid$terms), if (length(hid$terms) > 1) "hold" else "holds", blocks))
  } else if (few && by == "axis") {
    a[, pc] = NA; notes <<- unique(c(notes, few_line(blocks)))
  } else if (!is.null(wz) && by == "axis") {
    a[, pc] = NA; notes <<- unique(c(notes, wz))
  } else if (!is.null(b) && by %in% c("terms", "margin")) {
    wr = which(rownames(a) %in% W); hr = rownames(a)[wr] %in% hid[[by]]
    if (length(wr) && few) { a[wr, pc] = NA; notes <<- unique(c(notes, few_line(blocks))) }
    else if (length(wr) && !is.null(wz)) { a[wr, pc] = NA; notes <<- unique(c(notes, wz)) }
    else if (length(wr)) { cr = constant_rows(attr(a, "F.perm")[, wr, drop = FALSE], a$F[wr], rownames(a)[wr], within_why, skip = hr)
                           a[wr[cr$dead | hr], pc] = NA
                           notes <<- unique(c(notes, cr$lines, vapply(rownames(a)[wr][hr], hidden_line, "", hid = hid[[by]], blocks = blocks, USE.NAMES = FALSE)))
                           bt = between_lines(map, rhs, b, sch, by, blocks, setdiff(rownames(a)[wr], hid[[by]]), S, Zw, kw)   # item 18
                           a[rownames(a) %in% bt$na, pc] = NA; notes <<- unique(c(notes, bt$lines)) }
    for (t in intersect(S, rownames(a))) {
      scheme[rownames(a) == t] = "whole"
      if (!is.null(der[[t]])) { a[t, pc] = NA; notes <<- unique(c(notes, derived_line(t, der[[t]], blocks))); next }
      if (!is.null(ent[[t]])) { a[t, pc] = NA; notes <<- unique(c(notes, entangled_line(t, ent[[t]], blocks, map))); next }
      tv = term_vars(t, map)
      if (is.null(whole_rows[[t]])) whole_rows[[t]] <<- whole_relabellings(map, tv, b, nperm)   # shared by terms and margin
      wt = whole_test(g, rhs, map, by, t, a[t, "F"], tv, b, nperm, whole_rows[[t]], why = whole_why, Z = Zw, keep = kw)
      a[t, pc] = wt$p; notes <<- unique(c(notes, wt$lines))
      if (!t %in% names(plines_whole)) plines_whole[[t]] <<- c(whole_line(t, tv, map, blocks, wt$R), floor_line(n_groupings(map, tv, b, "whole")))
    }
  }
  if (by == "axis") notes <<- unique(c(notes, axis_note(a[[pc]]), axis_F_note(vp, shown = any(!is.na(a[[pc]])))))
  a[a$Df == 0 & rownames(a) != "Residual", names(a) != "Df"] = NA   # an aliased term: vegan prints rounding errors, F -Inf
  a$Permutation = perm_column(rownames(a), scheme, a[[pc]])
  rownames(a) = back(rownames(a))
  c(h, capture.output(print(as.data.frame(a))))
}
overall = tryCatch({
  a = anova(fit, permutations = vegan_perms(P))
  scheme = rep(if (is.null(b)) "free" else "within", nrow(a))
  if (!is.null(b) && !length(W) && length(der)) {   # a derived term: whole blocks cannot be relabelled
    a[1, "Pr(>F)"] = NA; scheme[1] = "whole"
    notes = c(notes, unlist(Map(derived_line, names(der), der, blocks, overall = TRUE), use.names = FALSE))
  } else if (!is.null(b) && !length(W)) {        # subject-level terms only: whole blocks relabelled
    sv = unique(unlist(lapply(S, term_vars, map = map)))
    wt = whole_test(g, rhs, map, "none", "Model", a[1, "F"], sv, b, nperm, why = whole_why, Z = Zw, keep = kw)
    a[1, "Pr(>F)"] = wt$p; scheme[1] = "whole"; notes = c(notes, wt$lines)
    plines = c(plines, whole_line(and_list(sv), sv, map, blocks, wt$R), floor_line(n_groupings(map, sv, b, "whole")))
  } else if (few) {
    a[1, "Pr(>F)"] = NA; notes = unique(c(notes, few_line(blocks)))
  } else if (!is.null(wz)) {
    a[1, "Pr(>F)"] = NA; notes = unique(c(notes, wz))
  } else if (!is.null(b) && (cr <- constant_rows(attr(a, "F.perm"), a[1, "F"], "Model", within_why))$dead) {   # nothing moves it
    a[1, "Pr(>F)"] = NA; notes = c(notes, cr$lines)
  } else if (!is.null(b)) {                       # vegan's test within blocks: of the within terms, given the subject-level ones
    notes = c(notes, overall_note(blocks, W, S, overall_parts(map, rhs, b, Zw)))
  }
  a$Permutation = perm_column(rownames(a), scheme, a[["Pr(>F)"]])
  capture.output(print(as.data.frame(a)))
}, error = function(e) paste("not available:", back(conditionMessage(e))))
r2 = tryCatch(RsquareAdj(fit), error = function(e) list(r.squared = NA, adj.r.squared = NA))
t_terms = tab("terms"); t_margin = tab("margin"); t_axis = tab("axis")
header = back(c(header, plines, unlist(plines_whole), unique(notes)))
for (h in header[grepl("WARNING", header)]) message(sub("^# ", "", h))
body = c("## anova overall", overall, "", "## anova by terms", t_terms, "", "## anova by margin", t_margin, "", "## anova by axis", t_axis, "",
         "## R2", sprintf("R2 = %s; adjusted R2 = %s", format(r2$r.squared, digits = 4), format(r2$adj.r.squared, digits = 4)))
writeLines(c(header, "", body), opt$output)

# ---- triplot -----------------------------------------------------------------
if (!is.null(opt$svg)) {
  sc = scores(fit, display = c("sites", "bp", if (method != "dbrda") "species"), scaling = 2, choices = 1:2)
  if (!is.list(sc)) sc = list(sites = sc)   # dbrda without an arrow: Condition() holds every term
  sites = as.data.frame(sc$sites); xn = colnames(sites)[1]; yn = colnames(sites)[2]
  colnames(sites) = c("A1", "A2")
  o1 = model_terms(rhs)[attr(stats::terms(stats::as.formula(paste("~", rhs))), "order") == 1]   # colour by the first column of a main effect
  first = c(unlist(lapply(o1, term_vars, map = map)), mod$vars)[1]
  sites$grp = map[[first]]
  if (first %in% names(reference_levels_arg(opt$reference_levels)) && is.factor(sites$grp))   # config key reference_levels (Task 11e): colours and legend in the usual order
    sites$grp = factor(as.character(sites$grp), levels = formula_levels(sites$grp))
  mul = function(arr) {   # the arrows end within the cloud of points, as vegan's ordiArrowMul() does it: on each side of the center, the longest one against the farthest point
    r = c(range(sites$A1) / range(arr[, 1]), range(sites$A2) / range(arr[, 2]))
    r = r[is.finite(r) & r > 0]   # below 0: no arrow points to that side
    if (length(r)) 0.8 * min(r) else 1
  }
  p = ggplot(sites, aes(A1, A2)) + geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
    geom_point(aes(colour = grp), size = 3, alpha = 0.85) + labs(x = xn, y = yn, colour = first, title = paste0(method, ": ", vegan_rhs(v))) + theme_bw()
  if (length(v$references))   # the arrows of a listed column are its columns relative to the reference level, which the plot names
    p = p + labs(subtitle = sprintf("Reference levels (config key reference_levels): %s", paste(names(v$references), v$references, collapse = ", ")))
  bp = sc$biplot
  if (!is.null(bp) && nrow(bp)) {
    bp = as.data.frame(bp[, 1:2, drop = FALSE]); colnames(bp) = c("A1", "A2"); k = mul(as.matrix(bp)); bp = bp * k
    bp$lab = back(if (partial) partial_rows(rownames(bp), pd, columns = TRUE) else rownames(bp))
    p = p + geom_segment(data = bp, aes(x = 0, y = 0, xend = A1, yend = A2), arrow = arrow(length = unit(0.2, "cm")), colour = "firebrick", inherit.aes = FALSE) +
      geom_text(data = bp, aes(A1, A2, label = lab), colour = "firebrick", vjust = -0.5, size = 3, inherit.aes = FALSE)
  }
  if (method != "dbrda" && (!is_coords || balance_arrows) && !is.null(sc$species)) {   # PhILR balances of a random tree have no meaning: no arrows
    sp = as.data.frame(sc$species[, 1:2, drop = FALSE]); colnames(sp) = c("A1", "A2")
    sp$lab = short_names(rownames(sp), 1)   # the last rank, and more where another taxon of the table has the same one: short, as arrows that lie close together have little room
    sp = sp[order(-(sp$A1^2 + sp$A2^2)), , drop = FALSE][seq_len(min(10, nrow(sp))), , drop = FALSE]
    k = mul(as.matrix(sp[1:2])); sp$A1 = sp$A1 * k; sp$A2 = sp$A2 * k
    p = p + geom_segment(data = sp, aes(x = 0, y = 0, xend = A1, yend = A2), arrow = arrow(length = unit(0.15, "cm")), colour = "grey35", inherit.aes = FALSE) +
      geom_text(data = sp, aes(A1, A2, label = lab), colour = "grey35", vjust = 1.2, size = 2.5, inherit.aes = FALSE)
  }
  ggsave(filename = gsub("%", "%%", opt$svg, fixed = TRUE), plot = p, width = opt$width, height = opt$height)   # a single % is a page number to svglite
}
