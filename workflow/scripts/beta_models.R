#!/usr/local/bin/Rscript --vanilla
# Multi-variable PERMANOVA (vegan::adonis2) on a distance matrix.
set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))
suppressWarnings(suppressMessages(library(vegan)))
suppressWarnings(suppressMessages(library(splines)))   # ns() and bs() in a formula: adonis2 evaluates it in its own environment
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(if (length(here)) dirname(normalizePath(here)) else ".", "model_utils.R"))

option_list = list(
  make_option("--reference_levels", type="character", default="", help="Config key reference_levels for the columns of the formula, as the rule passes it: URL-encoded <column>=<level> pairs, each followed by '&' [default none]"),
  make_option(c("-i", "--input"), type="character", default=NULL, help="Distance matrix (tsv, from rule beta_div)"),
  make_option("--counts", type="character", default="", help="Feature table (data/tsv/{sample}.tsv); its samples without reads are left out [default none]"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file"),
  make_option(c("-f", "--formula"), type="character", default=NULL, help="Right-hand side of the model, e.g. 'condition + age'; give it as --formula=<text> when it starts with '-'"),
  make_option(c("-b", "--by"), type="character", default="margin", help="terms | margin | onedf | none [default %default]"),
  make_option(c("-k", "--blocks"), type="character", default="", help="Mapping column of subjects (blocks) for the permutations; empty = free permutations [default free]"),
  make_option(c("-K", "--blocks_key"), type="character", default="beta_models", help="Where -k came from, for messages: beta_models (the model's own blocks), beta_blocks, or unset (neither is set) [default %default]"),
  make_option(c("-u", "--subject"), type="character", default="", help="Mapping column of subjects (config key subjectID) for the warning on free permutations; empty = no check [default none]"),
  make_option(c("-p", "--permutations"), type="integer", default=999, help="Number of permutations, at least 2 [default %default]"),
  make_option(c("-n", "--name"), type="character", default="", help="Model name (used in messages)"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Output text file")
)
opt = parse_args(OptionParser(option_list=option_list))
if (is.null(opt$input) || is.null(opt$mapping) || is.null(opt$output)) stop("-i, -m and -o are required.", call.=FALSE)
if (!opt$by %in% c("terms", "margin", "onedf", "none")) stop("by must be terms, margin, onedf or none (config key beta_models: by), got '", opt$by, "'.", call.=FALSE)
if (is.na(opt$permutations) || opt$permutations < 2) stop("permutations must be a whole number of at least 2 (config key beta_models: permutations).", call.=FALSE)
if (!opt$blocks_key %in% c("beta_models", "beta_blocks", "unset")) stop("-K must be beta_models, beta_blocks or unset, got '", opt$blocks_key, "'.", call.=FALSE)
blocks = if (is.null(opt$blocks) || is.na(opt$blocks)) "" else trimws(opt$blocks)

D = read_matrix(opt$input)
empty = intersect(rownames(D), empty_samples(opt$counts))
map0 = read_mapping(opt$mapping, groups = group_columns(opt$formula, c(blocks, opt$subject)))   # as numbers, the subjects 1.1 and 1.10 would be one
blocks = read_model_blocks(map0, blocks, opt$name, opt$blocks_key)   # "" = free permutations
where = paste0("config key beta_models", if (nzchar(opt$name)) paste0(" (model '", opt$name, "')"), ": formula")
v = validate_formula(opt$formula, formula_samples(map0, rownames(D)[!rownames(D) %in% empty]), "adonis2", where, refs = reference_levels_arg(opt$reference_levels), empty = empty)   # the shared validator (model_utils.R)
if (!nzchar(v$fixed)) fml_stop(where, sprintf("The formula '%s' has no terms to test, e.g. condition + age", v$rhs))
bf = formula_blocks(v, blocks, opt$blocks_key, opt$name, where)    # strata(g), Error(g) or cluster(g): the blocks g
blocks = bf$blocks; blocks_key = bf$key
check_block_values(v$frame, blocks, opt$name, blocks_key)
vt = vegan_terms(v$fixed)                       # the constraints: no intercept token, no special; (age > 50) as I((age > 50)), which
rhs = vt$rhs; back = vt$back                    # adonis2 can rebuild its formula from, and back() writes as age > 50 again
D = as.dist(D[rownames(v$frame), rownames(v$frame)])
map = v$frame; nperm = opt$permutations
mod = list(header = v$header, vars = unique(unlist(lapply(model_terms(rhs), term_vars, map = map))))
# adonis2 looks for the response in data first: a mapping column named D would replace the distances (and fail when it is
# a term), so the distances get a name that no column has; the header still writes D
resp = ".distances"; while (resp %in% colnames(map)) resp = paste0(".", resp)
assign(resp, D)
fml = as.formula(paste(resp, "~", rhs))
partial = length(v$conditions) > 0             # Condition(): a partial db-RDA in adonis2's layout

b = block_vector(map, blocks)                  # NULL: free permutations
pd = if (partial) partial_design(rhs, map, v$Z)
sch = term_schemes(map, rhs, b)                # free / within / whole, per term (from its model-matrix columns)
if (partial) sch = sch[setdiff(names(sch), pd$empty)]
W = names(sch)[sch == "within"]; S = names(sch)[sch == "whole"]
der = derived_terms(map, sch, b)               # subject-level terms whose variables vary within blocks: NA
P = perm_matrix(nrow(map), b, nperm)           # one matrix for the free / within tests
few = !is.null(b) && nrow(P) < 2              # one rearrangement only: no within p-value (vegan_perms)
g = if (length(S)) gram("adonis2", D = D)     # the response, once, for the whole-block tests

by = if (opt$by == "none") NULL else opt$by
# Runs in envs/vegan.yaml (vegan 2.7_5): by = "onedf" needs vegan >= 2.6-4. Do not pass add = before conda-forge has
# vegan >= 2.7-8, which fixed it.
res = if (partial) partial_adonis(partial_fit("adonis2", D, pd), pd, by, vegan_perms(P)) else adonis2(fml, data = map, by = by, permutations = vegan_perms(P))
tb = data.frame(Term = rownames(res), as.data.frame(res), check.names = FALSE, row.names = NULL)
pcol = "Pr(>F)"
Fperm = attr(res, "F.perm")
scheme = rep(if (is.null(b)) "free" else "within", nrow(tb))   # the scheme of each row, for the Permutation column

header = c(mod$header, sprintf("# model: D ~ %s | by = %s | blocks = %s | permutations = %d", vegan_rhs(v), opt$by, bf$text, nperm))
notes = c(v$notes, bf$notes, vegan_intercept_note(v, "D", adonis = TRUE))
if (partial) {
  zc = paste(v$conditions, collapse = " + "); zi = paste(vapply(v$conditions, function(z) fml_dep(str2lang(z)[[2]]), ""), collapse = " + ")
  ss = if (is.null(by)) sprintf("Its Model row tests the terms together, given %s (adonis2 by = \"none\" would test %s with them)", zi, zi)
       else sprintf("Its sums of squares and F for each term equal adonis2's with %s entered first in the formula", zi)
  pv = if (!is.null(b) && length(S)) sprintf("the p-values of the terms that vary within blocks come from vegan's permutation test of a partial model, within blocks, those of the subject-level terms from relabelling whole blocks with %s in every fit", zi)
       else "the p-values come from vegan's permutation test of a partial model"
  notes = c(notes, sprintf("# NOTE: %s makes this a partial model, which adonis2 cannot fit: it was fitted as a partial db-RDA (vegan::dbrda) on the same distances. %s; %s, and %s itself is not tested.",
                           zc, ss, pv, zc),
            partial_notes(pd, v$conditions))
}
within_why = sprintf("permutations within blocks of %s", blocks)
Zw = if (partial) pd$Z                         # the conditions, in every whole-block projection
kw = if (partial) pd$keep
wz = if (partial) within_condition_line(map, pd$Z, b, blocks, v$conditions)   # conditions that vary within blocks: no valid within-block test
nl = if (!is.null(b)) noint_line(rhs, map)     # character(): the intercept tokens were removed above

if (is.null(b)) {
  header = c(header, scheme_line("free", P, blocks), floor_line(n_groupings(map, mod$vars, NULL, "free")))
  if (nzchar(blocks)) notes = c(notes, sprintf("# NOTE: every block of %s has one sample, so the permutations are free.", blocks))
  if (blocks_key == "unset") notes = c(notes, free_warning(map, rhs, opt$subject))
} else if (length(nl)) {
  tb[!tb$Term %in% c("Residual", "Total"), pcol] = NA; notes = c(notes, nl)
} else {
  notes = c(notes, mixed_warnings(map, rhs, b, blocks))
  rterm = row_terms(tb$Term, rhs, map)
  tested = if (is.null(by)) names(sch) else unique(rterm[!is.na(rterm)])
  Wt = intersect(W, tested)
  wvars = mod$vars[!vapply(mod$vars, constant_within, logical(1), map = map, b = b)]
  within_line = if (length(wvars)) c(scheme_line("within", P, blocks, Wt, all_terms = !length(S)), floor_line(n_groupings(map, wvars, b, "within")))
  if (is.null(by)) {                                         # one overall test
    if (length(W)) {                                         # vegan's test within blocks: of the within terms, given any subject-level ones
      header = c(header, within_line)
      cr = if (!few && is.null(wz)) constant_rows(Fperm[, 1, drop = FALSE], tb$F[1], "Model", within_why)
      if (few) { tb[1, pcol] = NA; notes = c(notes, few_line(blocks)) }
      else if (!is.null(wz)) { tb[1, pcol] = NA; notes = c(notes, wz) }
      else if (cr$dead) { tb[1, pcol] = NA; notes = c(notes, cr$lines) }
      else notes = c(notes, overall_note(blocks, W, S, overall_parts(map, rhs, b, Zw)))
    } else if (length(der)) {                                # a derived term: whole blocks cannot be relabelled
      tb[1, pcol] = NA; scheme[1] = "whole"
      notes = c(notes, unlist(Map(derived_line, names(der), der, blocks, overall = TRUE), use.names = FALSE))
    } else {                                                 # subject-level terms only: whole blocks relabelled
      sv = unique(unlist(lapply(S, term_vars, map = map)))
      wt = whole_test(g, rhs, map, "none", "Model", tb$F[1], sv, b, nperm, why = sprintf("relabellings of whole blocks of %s", blocks), Z = Zw, keep = kw)
      tb[1, pcol] = wt$p; scheme[1] = "whole"
      header = c(header, whole_line(and_list(sv), sv, map, blocks, wt$R), floor_line(n_groupings(map, sv, b, "whole")))
      notes = c(notes, wt$lines)
    }
  } else {
    un = which(is.na(rterm) & !tb$Term %in% c("Residual", "Total"))   # a row no term claims never keeps vegan's p
    tb[un, pcol] = NA; notes = c(notes, sprintf("# WARNING: %s is not a column of any term of the formula, so its p-value is NA.", tb$Term[un]))
    hid = hidden_terms(map, rhs, b, sch, opt$by, Zw)       # varies within blocks but holds a subject-level part of its own: NA
    if (length(Wt)) {
      header = c(header, within_line)
      wr = which(rterm %in% Wt); hr = rterm[wr] %in% hid
      if (few) { tb[wr, pcol] = NA; notes = c(notes, few_line(blocks)) }
      else if (!is.null(wz)) { tb[wr, pcol] = NA; notes = c(notes, wz) } else {
        cr = constant_rows(Fperm[, wr, drop = FALSE], tb$F[wr], tb$Term[wr], within_why, skip = hr)
        tb[wr[cr$dead | hr], pcol] = NA
        notes = c(notes, cr$lines, vapply(intersect(Wt, hid), hidden_line, "", hid = hid, blocks = blocks, USE.NAMES = FALSE))
        bt = between_lines(map, rhs, b, sch, opt$by, blocks, setdiff(Wt, hid), S, Zw, kw)   # item 18: varies between blocks too
        tb[which((if (opt$by == "onedf") tb$Term else rterm) %in% bt$na), pcol] = NA; notes = c(notes, bt$lines)   # by onedf, bt$na names columns
      }
    }
    ent = entangled_terms(sch, der, map)                   # shares a variable with a within-block or derived term: NA, under every by
    for (t in intersect(S, tested)) {
      rows = which(rterm == t); scheme[rows] = "whole"
      if (!is.null(der[[t]])) { tb[rows, pcol] = NA; notes = c(notes, derived_line(t, der[[t]], blocks)); next }
      if (!is.null(ent[[t]])) { tb[rows, pcol] = NA; notes = c(notes, entangled_line(t, ent[[t]], blocks, map)); next }
      tv = term_vars(t, map)
      wt = whole_test(g, rhs, map, opt$by, tb$Term[rows], tb$F[rows], tv, b, nperm, why = sprintf("relabellings of whole blocks of %s", blocks), Z = Zw, keep = kw)
      tb[rows, pcol] = wt$p
      header = c(header, whole_line(t, tv, map, blocks, wt$R), floor_line(n_groupings(map, tv, b, "whole")))
      notes = c(notes, wt$lines)
    }
    notes = c(notes, scheme_notes(map, b, sch, setdiff(tested, c(names(ent), names(der), hid))))
  }
}
tb[tb$Df == 0 & !tb$Term %in% c("Residual", "Total"), c("SumOfSqs", "R2", "F", pcol)] = NA   # an aliased term: vegan prints rounding errors, F -Inf
tb$Permutation = perm_column(tb$Term, scheme, tb[[pcol]])
if (partial) {                                 # the conditions' row, first, as adonis2 would print them: not tested
  cz = attr(res, "condition")
  tb = rbind(data.frame(Term = paste(v$conditions, collapse = " + "), Df = cz[["Df"]], SumOfSqs = cz[["SumOfSqs"]], R2 = cz[["SumOfSqs"]] / tb$SumOfSqs[tb$Term == "Total"],
                        F = NA, "Pr(>F)" = NA, Permutation = "none", check.names = FALSE), tb)
}
header = back(c(header, notes)); tb$Term = back(tb$Term)
for (h in header[grepl("WARNING", header)]) message(sub("^# ", "", h))

con = file(opt$output, "w")
writeLines(header, con)
write.table(tb, con, sep="\t", quote=FALSE, row.names=FALSE, na="NA")
close(con)
