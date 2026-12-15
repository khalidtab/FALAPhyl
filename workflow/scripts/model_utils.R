# Helpers shared by beta_models.R and constrained_ordination.R (sourced, not run directly)

# Variables used by a model formula (right-hand side only), e.g. "condition + age" -> c("condition", "age")
model_vars <- function(rhs) all.vars(stats::as.formula(paste("~", rhs)))

# Read the mapping file; first column is the sample ID. Character columns become factors.
read_mapping <- function(file) {
  map <- read.delim(file, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", ""))
  colnames(map)[1] <- "SampleID"
  map
}

# Validate the model against the mapping file, keep complete cases among `ids`.
# Returns list(map = complete-case mapping rows in the order of ids, ids = kept ids, n, dropped, header)
prepare_model <- function(map, ids, rhs, blocks = "", name = "", key = "beta_models") {
  if (is.null(rhs) || !nzchar(trimws(rhs))) stop("No model formula given (config key ", key, ": formula).", call. = FALSE)
  vars <- model_vars(rhs)
  need <- unique(c(vars, if (nzchar(blocks)) blocks))
  where <- paste0("config key ", key, if (nzchar(name)) paste0(" (model '", name, "')"), ": formula/blocks")
  absent <- setdiff(need, colnames(map))
  if (length(absent)) stop("Column '", paste(absent, collapse = "', '"), "' is not in the mapping file (", where, ").", call. = FALSE)
  unknown <- setdiff(ids, map$SampleID)
  if (length(unknown)) stop("Samples not found in the mapping file: ", paste(head(unknown, 5), collapse = ", "), call. = FALSE)
  map <- map[match(ids, map$SampleID), , drop = FALSE]
  rownames(map) <- map$SampleID
  ok <- complete.cases(map[, need, drop = FALSE])
  miss <- need[vapply(need, function(v) any(is.na(map[[v]])), logical(1))]
  header <- if (any(!ok)) sprintf("# n = %d (%d dropped: missing %s)", sum(ok), sum(!ok), paste(miss, collapse = ", ")) else sprintf("# n = %d", sum(ok))
  map <- map[ok, , drop = FALSE]
  for (v in names(map)) if (is.character(map[[v]])) map[[v]] <- factor(map[[v]])
  if (nrow(map) < 3) stop("Fewer than 3 complete samples remain for the model.", call. = FALSE)
  list(map = map, ids = rownames(map), n = nrow(map), vars = vars, header = header, keep = ok)
}


# ---- permutation blocks (Task 11c) --------------------------------------------------------------------------------
# The blocks column of a beta model (-k), as the mapping file spells it: "" for free permutations. Like the peer's
# read_blocks() in beta_test_utils.R, the make.names() spelling of a column name is accepted (subject.ID for "subject ID").
# blocks_key (-K) says which config key gave the column: beta_models (the model's own blocks), beta_blocks, or unset
# (neither is set: free permutations).
blocks_where <- function(blocks_key, name)
  if (identical(blocks_key, "beta_blocks")) "config key beta_blocks" else
    paste0("config key beta_models", if (nzchar(name)) paste0(" (model '", name, "')"), ": blocks")
read_model_blocks <- function(map, blocks, name = "", blocks_key = "beta_models") {
  blocks <- if (is.null(blocks) || is.na(blocks)) "" else trimws(blocks)
  if (!nzchar(blocks) || blocks %in% colnames(map)) return(blocks)
  hit <- colnames(map)[make.names(colnames(map)) == make.names(blocks)]
  if (length(hit) == 1) return(hit)
  stop("Column '", blocks, "' (", blocks_where(blocks_key, name), ") is not in the mapping file.", call. = FALSE)
}
# Every sample the model uses needs a block: one without stops the job (it is not dropped, unlike a missing formula value)
check_block_values <- function(map, blocks, name = "", blocks_key = "beta_models") {
  if (!nzchar(blocks)) return(invisible())
  v <- as.character(map[[blocks]]); empty <- is.na(v) | !nzchar(trimws(v))
  if (any(empty)) stop("Column '", blocks, "' (", blocks_where(blocks_key, name), ") has no value for: ",
                       paste(map$SampleID[empty], collapse = ", "), call. = FALSE)
}
# The blocks part of the "# model:" line: the column (or none) and, unless it is the model's own, where it came from
blocks_text <- function(blocks, blocks_key) {
  if (identical(blocks_key, "unset")) return("none (neither this model's blocks nor beta_blocks is set)")
  paste0(if (nzchar(blocks)) blocks else "none", if (identical(blocks_key, "beta_blocks")) " (config key beta_blocks)")
}
# Term labels of a model formula, as vegan names its rows by terms and margin
model_terms <- function(rhs) attr(stats::terms(stats::as.formula(paste("~", rhs))), "term.labels")
term_vars <- function(t) all.vars(str2lang(t))
term_factors <- function(t) rownames(attr(stats::terms(stats::as.formula(paste("~", t))), "factors"))   # as written: arm, log(age)
# The model matrix as adonis2 builds it: from update(formula, ~ .), which writes an interaction's variables in the order
# they first appear (conditionA:smokingyes for smoking:condition), on the model frame. Its columns are adonis2's rows by
# onedf; its terms come in the order of model_terms().
model_matrix <- function(rhs, map) {
  tt <- stats::terms(stats::as.formula(paste("~", rhs)))
  stats::model.matrix(stats::update(tt, ~ .), stats::model.frame(tt, map))
}
and_list <- function(x) if (length(x) < 2) paste(x) else paste(paste(head(x, -1), collapse = ", "), "and", tail(x, 1))   # "a, b and c"
# TRUE for a variable that is constant within every block
constant_within <- function(map, v, b) all(tapply(as.character(map[[v]]), b, function(x) length(unique(x)) <= 1))

# ---- permutation schemes (names as in the peer's beta_test_utils.R: free, within, whole) ---------------------------
# The blocks as a vector over the samples, or NULL for free permutations. Blocks that all hold one sample restrict
# nothing, so they also give NULL.
block_vector <- function(map, blocks) {
  if (!nzchar(blocks)) return(NULL)
  b <- as.character(map[[blocks]])
  if (all(table(b) == 1)) NULL else b
}

# The scheme of each term, from its model-matrix columns (grouped by the assign attribute, so I(age > 50), poly(age, 2)
# and interaction(arm, visit) are judged by their values, not by their variables): "within" when a column varies within
# at least one block (permutations within blocks move it); "whole" when every column is constant within every block (a
# subject-level term: permutations within blocks cannot change it, so whole blocks are relabelled); "free" without blocks.
term_schemes <- function(map, rhs, b) {
  labs <- model_terms(rhs)
  if (is.null(b)) return(setNames(rep("free", length(labs)), labs))
  mm <- stats::model.matrix(stats::as.formula(paste("~", rhs)), map); a <- attr(mm, "assign")
  cst <- apply(mm, 2, function(x) all(tapply(x, b, function(y) max(y) - min(y) <= 1e-8 * max(1, abs(x)))))   # poly() rounds
  setNames(ifelse(vapply(seq_along(labs), function(i) all(cst[a == i]), logical(1)), "whole", "within"), labs)
}

# Subject-level terms built from a variable that varies within blocks, such as I(pd2 > 3) when pd2 > 3 holds for all or
# none of each subject's samples: permutations within blocks never move them, and whole blocks cannot be relabelled for
# them, as their variables are not constant within the blocks. They get NA. Returns a list: term -> the varying variables.
derived_terms <- function(map, sch, b) {
  out <- list()
  for (t in names(sch)[sch == "whole"]) {
    v <- term_vars(t); v <- v[!vapply(v, constant_within, logical(1), map = map, b = b)]
    if (length(v)) out[[t]] <- v
  }
  out
}
derived_line <- function(term, vars, blocks, overall = FALSE)
  sprintf(paste("# WARNING: %s cannot be tested: it is constant within every block of %s although %s %s not, so permutations within blocks",
                "never move it and whole blocks cannot be relabelled for it; %s. Add it to the mapping file as a column to test it."),
          term, blocks, and_list(vars), if (length(vars) > 1) "are" else "is", if (overall) "the overall test has no p-value (NA)" else "its p-value is NA")

# The subject-level part of a term: its variables that are constant within every block, and its factors as written whose
# columns are (smoking in probing_depth:smoking, log(age) in log(age):visit)
subject_parts <- function(t, map, b) {
  v <- term_vars(t); f <- term_factors(t)
  list(vars = v[vapply(v, constant_within, logical(1), map = map, b = b)],
       factors = f[vapply(f, function(x) term_schemes(map, x, b) == "whole", logical(1))])
}
# Terms that vary within blocks but hold a subject-level part that no other term holds: permutations within blocks never
# move that part, so the term's test is not valid, and it gets NA. The other terms are the earlier ones by terms and
# onedf, all the others by margin. Either of two rules flags a term:
# - marginality: the subject-level part it multiplies (its subject-level factors as written, else its subject-level
#   variables) is not in the span of the other terms' columns. depth:condition without condition spans no block-constant
#   direction, but its column condB:depth is mean(depth) * condB plus a part that varies within blocks, so it carries
#   condition's effect unless depth's mean is 0. By span, not by name: poly(age, 2) or relevel(smoking, "yes") holds the
#   margin of age:visit or smoking:visit, and log(age) does not hold that of age:visit. By terms and onedf the part can
#   be in the span of later terms only (interaction(arm, visit) + arm): rule "order", else "margin";
# - the count: its columns span a direction constant within every block that the other terms' columns do not. The
#   dimension of the block-constant vectors in the span of the columns X is rank(1, X) + (number of blocks) -
#   rank(1, X, block indicators). With the subject-level part in the others' span, or none, this comes from how the samples
#   fall into the blocks (smoking * visit when smoker S3 has both samples at t2 and no other smoker has a t2 sample, or a
#   visit seen only in subjects with one sample), not from a missing term: rule "layout", with the groups of blocks behind it.
# Returns the hidden terms, with attribute "why" (term -> its rule and what hidden_line() needs to say why).
hidden_terms <- function(map, rhs, b, sch, by) {
  W <- names(sch)[sch == "within"]
  if (is.null(b) || !length(W)) return(character())
  mm <- stats::model.matrix(stats::as.formula(paste("~", rhs)), map); a <- attr(mm, "assign"); B <- stats::model.matrix(~ factor(b) - 1)
  rk <- function(X) qr(X)$rank
  X1 <- function(keep) cbind(1, mm[, a %in% keep, drop = FALSE])
  bdim <- function(keep) { X <- X1(keep); rk(X) + ncol(B) - rk(cbind(X, B)) }
  out <- function(keep, S) rk(cbind(X1(keep), S)) > rk(X1(keep))      # some column of S is outside the span of 1 and the terms keep
  why <- list()
  for (i in match(W, names(sch))) {
    t <- names(sch)[i]; rest <- setdiff(seq_along(sch), i)
    o <- if (identical(by, "margin")) rest else seq_len(i - 1)
    p <- subject_parts(t, map, b); sv <- if (length(p$factors)) p$factors else sprintf("`%s`", p$vars)
    S <- if (length(sv)) stats::model.matrix(stats::as.formula(paste("~", paste(sv, collapse = ":"))), map)
    if (length(sv) && out(o, S)) {
      why[[t]] <- list(rule = if (out(rest, S)) "margin" else "order", part = if (length(p$factors)) p$factors else p$vars, by = by)   # as written: log(age)
    } else if ((d <- bdim(c(o, i)) - bdim(o)) > 0) {
      why[[t]] <- list(rule = "layout", groups = layout_groups(t, map, b, X1(o), mm[, a == i, drop = FALSE], d),
                       others = if (!length(o)) "" else if (identical(by, "margin")) "with the other terms, " else "with the terms before it, ")
    }
  }
  structure(as.character(names(why)), why = why)
}
# The groups of samples behind the block-constant part that a term adds by how the samples fall into the blocks: the
# combinations of the term's factors as written, joined into groups whose blocks hold no combination outside the group
# (the connected components of combinations and blocks), so each group's indicator is constant within every block.
# Taken smallest first while their indicators lie in the span of 1, X (the other terms) and Xt (the term) and add to
# that of 1 and X, until they account for the d dimensions the term adds; NULL when they do not (a numeric variable).
layout_groups <- function(t, map, b, X, Xt, d) {
  mf <- stats::model.frame(stats::as.formula(paste("~", t)), map, na.action = stats::na.pass)
  val <- lapply(mf, function(x) if (is.matrix(x)) apply(x, 1, paste, collapse = ",") else as.character(x))
  key <- do.call(paste, c(unname(val), sep = "\r")); uk <- unique(key); grp <- seq_along(uk)
  for (k in unique(b)) { g <- unique(grp[match(key[b == k], uk)]); grp[grp %in% g] <- min(g) }
  sg <- grp[match(key, uk)]; gs <- unique(sg)                       # each sample's group; the groups in the order the samples first show them
  n <- tabulate(match(sg, gs)); nb <- vapply(gs, function(g) length(unique(b[sg == g])), 1)
  rk <- function(M) qr(M)$rank; full <- cbind(X, Xt); rf <- rk(full); M <- X; got <- list()
  for (g in gs[order(n, nb, seq_along(gs))]) {
    v <- as.numeric(sg == g)
    if (rk(cbind(full, v)) == rf && rk(cbind(M, v)) > rk(M)) { M <- cbind(M, v); got[[length(got) + 1]] <- which(grp == g) }
    if (length(got) == d) break
  }
  if (length(got) < d) return(NULL)
  V <- do.call(cbind, unname(lapply(val, `[`, match(uk, key)))); nm <- names(mf)   # each combination's values, a column per factor
  text <- vapply(got, function(j) {
    v <- V[j, , drop = FALSE]
    lab <- if (nrow(v) == 1 || sum(apply(v, 2, function(x) length(unique(x)) > 1)) == 1)   # one combination, or several that differ in one factor
      paste(nm, apply(v, 2, function(x) paste(unique(x), collapse = " or ")), collapse = " and ")
    else paste(apply(v, 1, function(r) paste(nm, r, collapse = " and ")), collapse = ", or ")
    bl <- unique(b[key %in% uk[j]])                                   # its blocks, in the order of the samples
    sprintf("with %s (%s)", lab, if (length(bl) > 10) paste0(paste(head(bl, 10), collapse = ", "), " and ", length(bl) - 10, " more") else paste(bl, collapse = ", "))
  }, "")
  list(text = paste0(paste(head(text, 5), collapse = " or "), if (length(text) > 5) sprintf(" (and %d more such groups)", length(text) - 5)),
       what = if (length(nm) == 1) paste("level of", nm) else paste("combination of", and_list(nm)))
}
# The WARNING line of a term hidden_terms() flagged (hid: its result), by the rule that flagged it
hidden_line <- function(term, hid, blocks) {
  w <- attr(hid, "why")[[term]]
  layout <- "This comes from how the samples fall into the blocks, not from a missing term."
  switch(w$rule,
    margin = sprintf(paste("# WARNING: %s cannot be tested: it holds the subject-level effect of %s, which is not a term of its own, and permutations within",
                           "blocks of %s never move that part, so the test would not be valid; its p-value is NA. Add %s to the formula as a term to test",
                           "the rest within blocks."), term, and_list(w$part), blocks, paste(w$part, collapse = ":")),
    order = sprintf(paste("# WARNING: %s cannot be tested: it holds the subject-level effect of %s, which only later terms of the formula hold (by %s, each",
                          "%s is tested given the %ss before it), and permutations within blocks of %s never move that part, so the test would not be valid;",
                          "its p-value is NA. Put %s before %s in the formula to test the rest within blocks."), term, and_list(w$part), w$by,
                    if (w$by == "onedf") "column" else "term", if (w$by == "onedf") "column" else "term", blocks, paste(w$part, collapse = ":"), term),
    layout = if (is.null(w$groups))
      sprintf(paste("# WARNING: %s cannot be tested: %sits columns span a part that is constant within every block of %s, and permutations within",
                    "blocks never move that part; its p-value is NA. %s"), term, w$others, blocks, layout)
    else sprintf(paste("# WARNING: %s cannot be tested: every sample %s comes from a block of %s that holds no other %s, so that part of %s is constant",
                       "within every block and permutations within blocks never move it; its p-value is NA. %s"), term, w$groups$text, blocks, w$groups$what, term, layout))
}

# The term of each row of an adonis2 / anova table: rows by = "onedf" are the columns of the model matrix as adonis2 fits
# it (model_matrix(): armB, timet1, conditionA:smokingyes), mapped to the terms as written through its assign attribute
# and each term's set of variables (the columns of the terms' factors attribute); other rows are already terms. NA for
# Residual, Total and Model.
row_terms <- function(rows, rhs, map) {
  f <- stats::as.formula(paste("~", rhs)); labs <- model_terms(rhs)
  vset <- function(tt) { fac <- attr(tt, "factors"); vapply(colnames(fac), function(t) paste(sort(rownames(fac)[fac[, t] > 0]), collapse = "\r"), "") }
  fitted <- labs[match(vset(stats::terms(stats::update(f, ~ .))), vset(stats::terms(f)))]   # the written label of each fitted term
  mm <- model_matrix(rhs, map); a <- attr(mm, "assign")
  col_term <- setNames(fitted[a[a > 0]], colnames(mm)[a > 0])
  unname(ifelse(rows %in% labs, rows, col_term[rows]))
}

# Subject-level terms that share a variable with a term that varies within the blocks (arm in arm * visit, arm:sex next
# to arm:visit) or with a derived term (age next to I(age > 50 & pd2 > 3)). Relabelling the term's variables among the
# blocks rebuilds that term too, so its columns are scrambled
# in every relabelled design: such an interaction averages out within each block, so the relabelled numerator never sees
# it while the relabelled denominator does, and the test rejects too often when the interaction is real. These rows get
# NA under every `by` (by margin vegan never lists a main effect that an interaction contains, so only interactions of
# subject-level variables can be hit there). Returns a list: term -> the within-block terms.
entangled_terms <- function(sch, der = list()) {
  S <- setdiff(names(sch)[sch == "whole"], names(der)); W <- c(names(sch)[sch == "within"], names(der))
  out <- list()
  for (s in S) {
    with <- W[vapply(W, function(w) any(term_vars(s) %in% term_vars(w)), logical(1))]
    if (length(with)) out[[s]] <- with
  }
  out
}
entangled_line <- function(term, with, blocks) {
  tv <- term_vars(term); shared <- intersect(tv, unlist(lapply(with, term_vars))); many <- length(with) > 1
  sprintf(paste("# WARNING: %s has no p-value (NA): relabelling %s among the blocks of %s would also scramble %s, which %s %s with %s",
                "within the blocks, so the test would reject too often when %s real. Read the test of %s, or fit the model without",
                "%s for a test of %s."),
          term, and_list(tv), blocks, and_list(with), if (many) "pair" else "pairs", and_list(shared),
          if (many) "variables that vary" else "a variable that varies", if (many) "those interactions are" else "the interaction is",
          and_list(with), if (many) "them" else "it", term)
}

# A WARNING line for a variable that is constant within some blocks of two or more samples and varies within others,
# worded as the peer's mixed_warning(). The variables of the terms: one only in offset() is left out (vegan ignores offsets).
mixed_warnings <- function(map, rhs, b, blocks) {
  if (is.null(b)) return(character())
  n <- table(b); multi <- names(n)[n >= 2]
  out <- character()
  for (v in unique(unlist(lapply(model_terms(rhs), term_vars)))) {
    const <- tapply(as.character(map[[v]]), b, function(x) length(unique(x)) == 1)[multi]
    k <- sum(const)
    if (k > 0 && k < length(multi))
      out <- c(out, sprintf(paste("# WARNING: %s is constant within %d of the %d blocks of %s with two or more samples and varies within the others:",
                                  "permutations within blocks never move its values in the first, so the terms with %s compare them only within the others."),
                            v, k, length(multi), blocks, v))
  }
  out
}

# The overall test of a model with both kinds of terms keeps vegan's p from permutations within blocks: those never move
# a subject-level term, so the test is of the within-block terms given the subject-level ones (an exact identity)
overall_note <- function(blocks, W, S)
  sprintf("# NOTE: the overall test, with permutations within blocks of %s, tests only %s, given %s: permutations within blocks never move a subject-level term.",
          blocks, and_list(W), and_list(S))

# Free permutations with no blocks set at all, while config subjectID (-u) names a mapping column with repeated
# subjects: a term constant within subjects then gets a p-value that is too small. Nothing when the column is absent.
free_warning <- function(map, rhs, subject) {
  subject <- if (is.null(subject) || is.na(subject)) "" else trimws(subject)
  col <- if (nzchar(subject)) tryCatch(read_model_blocks(map, subject), error = function(e) "") else ""
  if (!nzchar(col)) return(character())
  v <- as.character(map[[col]]); blank <- is.na(v) | !nzchar(trimws(v))
  v[blank] <- paste0("\r", map$SampleID[blank])                  # a sample without a subject is its own
  if (all(table(v) == 1)) return(character())
  sch <- term_schemes(map, rhs, v); S <- names(sch)[sch == "whole"]
  if (!length(S)) return(character())
  n <- table(v[!blank]); one <- length(S) == 1
  sprintf(paste("# WARNING: permutations are free, so every sample counts as independent, but %d of the %d subjects in %s (config key subjectID)",
                "have two or more samples and %s %s constant within subjects: %s to come out too small. Set beta_blocks: %s",
                "(or blocks: %s in this model) to test %s by relabelling whole subjects."),
          sum(n >= 2), length(n), col, and_list(S), if (one) "is" else "are",
          if (one) "its p-value is likely" else "their p-values are likely", col, col, if (one) "it" else "them")
}

# ---- counts for the header ---------------------------------------------------------------------------------------
lf <- function(x) sum(lfactorial(x))
# Distinct groupings of the samples that a scheme can reach (no permutation p-value can fall below about 1 / this).
# within: arrangements of the within-varying variables inside each block; whole: relabellings of the blocks' values of
# the relabelled variables; free: arrangements of the model rows. A single factor also loses the swaps of its levels
# with identical counts (as the peer's n_groupings); with several variables the count is an upper bound.
n_groupings <- function(map, vars, b, scheme) {
  key <- do.call(paste, c(lapply(map[vars], as.character), sep = "\r"))
  one_factor <- length(vars) == 1 && (is.factor(map[[vars]]) || is.character(map[[vars]]))
  swaps <- function(sig) lf(table(sig))
  lg <- switch(scheme,
    free = { n <- as.vector(table(key)); lfactorial(length(key)) - lf(n) - if (one_factor) swaps(n) else 0 },
    whole = { first <- !duplicated(b); n <- as.vector(table(key[first])); lfactorial(sum(first)) - lf(n) - if (one_factor) swaps(n) else 0 },
    within = { tb <- table(b, key); lf(rowSums(tb)) - lf(tb) - if (one_factor) swaps(apply(tb, 2, paste, collapse = ",")) else 0 })
  exp(lg)
}
floor_line <- function(g) if (g < 1000) sprintf("# Only %.0f distinct groupings of the samples exist, so no permutation p-value can fall below about 1/%.0f.", round(g), round(g)) else character()
count_text <- function(used, all) if (all) sprintf("all %d possible", used) else sprintf("%d", used)

# Permutation matrix for the free or within scheme (one matrix for every vegan test of a file, as vegan uses one per
# call). Its "all" attribute says whether it holds every possible permutation.
perm_matrix <- function(n, b, nperm) {
  ctrl <- if (is.null(b)) permute::how(nperm = nperm) else permute::how(nperm = nperm, blocks = factor(b))
  P <- suppressMessages(permute::shuffleSet(n, control = ctrl))
  total <- permute::numPerms(n, ctrl) - 1
  structure(P, all = nrow(P) >= total)
}
# vegan needs at least 2 permutations. When the blocks allow one rearrangement besides the observed one (one block of
# two samples, every other block a single sample), vegan runs on that rearrangement twice and the rows it tests get NA
# with few_line(), never a p-value that counts one rearrangement twice
vegan_perms <- function(P) if (nrow(P) < 2) rbind(P, P) else P
few_line <- function(blocks) sprintf(paste("# WARNING: the samples can be rearranged within the blocks of %s in only one way besides the",
                                           "observed one, so the tests with permutations within blocks get no p-value."), blocks)

# The header line of a free or within scheme, with the terms it tests when the model also has whole-block terms
scheme_line <- function(scheme, P, blocks, terms = character(), all_terms = TRUE) {
  cnt <- count_text(nrow(P), isTRUE(attr(P, "all")))
  s <- if (scheme == "free") sprintf("# permutations: %s, free", cnt) else sprintf("# permutations: %s, restricted within blocks of %s", cnt, blocks)
  if (!all_terms && length(terms)) s <- paste0(s, ", for ", paste(terms, collapse = ", "))
  s
}

# ---- whole-block relabelling ---------------------------------------------------------------------------------
# Relabellings of whole blocks for the variables `vars` (constant within every block): each row says which block's
# values each block receives. All distinct relabellings when there are at most nperm (attribute all = TRUE),
# otherwise nperm drawn at random. The observed assignment is left out.
whole_relabellings <- function(map, vars, b, nperm) {
  first <- which(!duplicated(b))
  key <- do.call(paste, c(lapply(map[first, vars, drop = FALSE], as.character), sep = "\r"))
  k <- length(key); cnt <- table(factor(key, levels = unique(key)))
  n_rel <- exp(lfactorial(k) - lf(as.vector(cnt)))
  if (n_rel - 1 <= nperm && k <= 500) {            # enumerate (recursion depth k); otherwise draw at random
    lv <- names(cnt); src <- split(seq_len(k), factor(key, levels = lv)); rows <- list(); cur <- integer(k)
    rec <- function(pos, left) {
      if (pos > k) { rows[[length(rows) + 1]] <<- cur; return(invisible()) }
      for (j in which(left > 0)) { cur[pos] <<- j; l2 <- left; l2[j] <- l2[j] - 1; rec(pos + 1, l2) }
    }
    rec(1, as.vector(cnt))
    R <- t(vapply(rows, function(r) { used <- integer(length(lv)); vapply(r, function(j) { used[j] <<- used[j] + 1L; src[[j]][used[j]] }, 1L) }, integer(k)))
    obs <- apply(R, 1, function(r) all(key[r] == key))
    R <- R[!obs, , drop = FALSE]
    return(structure(R, all = TRUE, blocks_first = first))
  }
  R <- t(replicate(nperm, sample.int(k)))
  structure(R, all = FALSE, blocks_first = first)
}

# The mapping with block i given the values of `vars` from block r[i]
relabel_map <- function(map, vars, b, r, first) {
  idx <- match(b, b[first])                       # block index of each sample
  src <- first[r][idx]                            # a sample of the block whose values each sample receives
  out <- map
  for (v in vars) out[[v]] <- map[[v]][src]
  out
}

whole_line <- function(label, vars, map, blocks, R) {
  what <- if (all(vapply(vars, function(v) is.factor(map[[v]]) || is.character(map[[v]]), logical(1)))) "labels" else "values"
  sprintf("# permutations: %s of the %s %s among the blocks of %s, each keeping its samples together, as %s %s constant within them",
          count_text(nrow(R), isTRUE(attr(R, "all"))), label, what, blocks, label, if (grepl(" and ", label)) "are" else "is")
}

# NOTE lines on the approximate tests: subject-level terms relabelled with other terms in the model, interactions of a
# subject-level variable with a within-block one (within scheme) or with another subject-level one (relabelled jointly)
scheme_notes <- function(map, b, sch, tested) {
  if (is.null(b)) return(character())
  const <- function(v) constant_within(map, v, b)
  tested <- intersect(names(sch), tested)
  S <- tested[sch[tested] == "whole"]; W <- tested[sch[tested] == "within"]
  ord <- vapply(S, function(t) attr(stats::terms(stats::as.formula(paste("~", t))), "order"), 1L)   # I(age * sex) is a main effect
  main_S <- S[ord == 1]; int_S <- S[ord > 1]
  int_W <- W[vapply(W, function(t) length(term_vars(t)) > 1 && any(vapply(term_vars(t), const, logical(1))), logical(1))]
  out <- character()
  if (length(main_S) && length(names(sch)) > 1)
    out <- c(out, sprintf(paste("# NOTE: %s %s tested by relabelling whole blocks with the other variables held fixed: exact when a",
                                "subject-level variable was given to the subjects at random, approximate when it is related to the other terms."),
                          and_list(main_S), if (length(main_S) > 1) "are" else "is"))
  if (length(int_S))
    out <- c(out, sprintf(paste("# NOTE: %s, an interaction of subject-level variables, is tested by relabelling their values together",
                                "among the blocks: no exact permutation test exists for an interaction, and this one is approximate."), paste(int_S, collapse = ", ")))
  if (length(int_W)) {
    wv <- unique(unlist(lapply(int_W, function(t) { v <- term_vars(t); v[!vapply(v, const, logical(1))] })))   # the within-block variables
    out <- c(out, sprintf(paste("# NOTE: %s, an interaction with a subject-level variable, is tested with permutations within blocks:",
                                "no exact permutation test exists for an interaction, and this one is approximate: its p-value can come out",
                                "too small when %s also differs between the blocks."), paste(int_W, collapse = ", "), paste(wv, collapse = " or ")))
  }
  out
}

# vegan's heading, without the permutation lines (the header above gives the scheme and the count actually used)
keep_heading <- function(a) {
  h <- unlist(strsplit(attr(a, "heading"), "\n"))
  h[grepl("^(Terms added sequentially|Marginal effects of terms|Forward tests for axes)", h)]
}
# vegan's forward axis tests stop after an axis with p = 1 and leave the later axes NA
axis_note <- function(p) {
  hit <- which(!is.na(p) & p >= 1)
  if (length(hit) && any(is.na(p[-seq_len(hit[1])]))) "# NOTE: vegan stops testing axes once one has p = 1, so the later axes show NA." else character()
}
# vegan before 2.7-8 overstates F by axis for the axes after the first that it tests, in the statistic and in its
# permutations alike, so its p-values are right (vegan 2.7-8 NEWS). vp: vegan's own p-values by axis (NA from where it
# stopped testing), so the NOTE comes when it tested two or more axes; shown = FALSE when the table's p-values are NA
axis_F_note <- function(vp, shown = TRUE, vegan_version = utils::packageVersion("vegan")) {
  if (as.package_version(vegan_version) >= "2.7.8" || sum(!is.na(vp)) < 2) return(character())
  paste0("# NOTE: vegan before 2.7-8 overstates F for the axes after the first that it tests",
         if (shown) "; its permutations overstate them alike, so the p-values by axis are right." else ".")
}

# NA, with a WARNING line, for rows whose permuted statistic never changes (the test cannot reject). Rows with no finite
# observed F (aliased, see whole_check) and rows in `skip` are left to the caller.
constant_rows <- function(Fp, F0, labels, why, skip = rep(FALSE, length(F0))) {
  dead <- vapply(seq_along(F0), function(j) !skip[j] && is.finite(F0[j]) && isTRUE(all(abs(Fp[, j] - F0[j]) <= 1e-8 * max(1, abs(F0[j])))), logical(1))
  list(dead = dead, lines = if (any(dead)) sprintf("# WARNING: %s cannot be tested: %s never change its statistic, so its p-value is NA.", labels[dead], why) else character())
}

# The Permutation column: the scheme that gave each row its p-value (free, within or whole), none when the row has no
# p-value, empty for Residual and Total
perm_column <- function(rows, scheme, p) {
  out <- ifelse(rows %in% c("Residual", "Total"), "", scheme)
  out[out != "" & is.na(p)] <- "none"
  out
}

# ---- whole-block statistic: projections on a fixed Gram matrix ------------------------------------------------------
# Relabelling changes only the design, so the response enters once, as an n x n Gram matrix G: the Gower-centred
# -D^2/2 for adonis2 and dbrda, Yc Yc' (column-centred Y) for rda, Qbar Qbar' (chi-square residuals, rows scaled by the
# square root of their weights) for cca, with row weights w (1, or cca's row sums). The pseudo-F of a row is then
# (SS_term / df) / (RSS_full / df_res), with SS from projections: the formulas of adonis2 and anova.cca, checked against
# vegan's table on the observed design in every run (whole_check).
gram <- function(method, Y = NULL, D = NULL) {
  if (method %in% c("adonis2", "dbrda")) { A <- as.matrix(D)^2; n <- nrow(A); A <- sweep(A, 1, rowMeans(A)); A <- sweep(A, 2, colMeans(A))
    return(list(G = -A / 2, w = rep(1, n))) }
  if (method == "rda") { Yc <- scale(as.matrix(Y), scale = FALSE); return(list(G = tcrossprod(Yc), w = rep(1, nrow(Yc)))) }
  P <- as.matrix(Y) / sum(Y); r <- rowSums(P); k <- colSums(P)                      # cca
  Qb <- (P - outer(r, k)) / sqrt(outer(r, k))
  list(G = tcrossprod(Qb), w = r)
}
design_of <- function(rhs, map) {                # the model matrix as adonis2 fits it (its onedf rows), every column but the
  mm <- model_matrix(rhs, map); a <- attr(mm, "assign")   # intercept: proj_ss centres them, as vegan's ordinations do even with - 1
  list(X = mm[, a > 0, drop = FALSE], assign = a[a > 0], labels = model_terms(rhs))
}
proj_ss <- function(g, X) {                       # SS explained by the columns of X (weighted-centred), and its rank
  if (!ncol(X)) return(c(0, 0))
  Xc <- sweep(X, 2, colSums(X * g$w) / sum(g$w)) * sqrt(g$w)
  q <- qr(Xc); Q <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
  c(sum(Q * (g$G %*% Q)), q$rank)
}
# F of the rows `rows` (vegan's row names) of a table by = terms | margin | onedf | none, for the design of map
engine_F <- function(g, rhs, map, by, rows) {
  d <- design_of(rhs, map); X <- d$X; a <- d$assign
  full <- proj_ss(g, X); n <- length(g$w); rss <- sum(diag(g$G)) - full[1]; dfr <- n - full[2] - 1
  f1 <- function(ss, df) if (df < 1) 0 else (ss / df) / (rss / dfr)
  if (by == "none") return(f1(full[1], full[2]))
  vapply(rows, function(row) {
    if (by == "onedf") { j <- match(row, colnames(X)); hi <- proj_ss(g, X[, seq_len(j), drop = FALSE]); lo <- proj_ss(g, X[, seq_len(j - 1), drop = FALSE]) }
    else { t <- match(row, d$labels)
      if (by == "terms") { hi <- proj_ss(g, X[, a <= t, drop = FALSE]); lo <- proj_ss(g, X[, a < t, drop = FALSE]) }
      else { hi <- full; lo <- proj_ss(g, X[, a != t, drop = FALSE]) } }
    f1(hi[1] - lo[1], hi[2] - lo[2])
  }, 1)
}

# The engine must give vegan's F on the observed design; rows where it does not get NA (and a WARNING), never a p-value.
# A row to which vegan gives no finite F (NA or -Inf with 0 Df: a term aliased with the others) gets NA too.
whole_check <- function(Fe, Fv, labels) {
  nofit <- !is.finite(Fv)
  bad <- nofit | is.na(Fe) | abs(Fe - Fv) > 1e-8 * pmax(1, abs(Fv))
  mism <- bad & !nofit
  list(bad = bad, lines = c(
    if (any(mism)) sprintf("# WARNING: %s: the whole-block statistic (F = %s) does not reproduce vegan's (F = %s), so its p-value is NA.",
                           labels[mism], signif(Fe[mism], 6), signif(Fv[mism], 6)),
    if (any(nofit)) sprintf("# WARNING: %s cannot be tested: vegan gives it no F (a term aliased with the others, or no residual degrees of freedom), so its p-value is NA.",
                            labels[nofit])))
}

# adonis2 drops model-matrix column 1 whatever it is (vegan 2.7-5 adonis0; research D1). Without an intercept (- 1, + 0)
# that column is a term's: dropping it can change the model (depth + condition - 1 fits condition alone), by terms the
# other columns then go to the wrong terms (condition + visit - 1: condition gets 3 df), and by margin vegan stops. With
# blocks every row of such a formula is NA, with this WARNING; character() for a formula with an intercept.
noint_line <- function(rhs, map) {
  if (attr(stats::terms(stats::as.formula(paste("~", rhs))), "intercept") == 1) return(character())
  sprintf(paste("# WARNING: adonis2 drops the first model-matrix column (%s) of a formula without an intercept (- 1 or + 0), as if it were",
                "the intercept, which can change the model and, by terms, the columns of each term; every p-value is NA. Remove - 1 (or + 0)",
                "from the formula."), colnames(model_matrix(rhs, map))[1])
}

# Whole-block p-values of the rows `rows` of a table (by = terms | margin | onedf | none) for the relabelled variables
# `vars`: list(p, R, lines) with p NA where the statistic cannot change or does not match vegan's
whole_test <- function(g, rhs, map, by, rows, F_obs, vars, b, nperm, R = whole_relabellings(map, vars, b, nperm),
                       why = "relabellings of whole blocks") {
  first <- attr(R, "blocks_first")
  chk <- whole_check(engine_F(g, rhs, map, by, rows), F_obs, rows)
  Fp <- matrix(0, nrow(R), length(rows))
  for (i in seq_len(nrow(R))) Fp[i, ] <- engine_F(g, rhs, relabel_map(map, vars, b, R[i, ], first), by, rows)
  cr <- constant_rows(Fp, F_obs, rows, why, skip = chk$bad)
  p <- vapply(seq_along(rows), function(j) (1 + sum(Fp[, j] >= F_obs[j] - sqrt(.Machine$double.eps))) / (nrow(R) + 1), 1)
  p[chk$bad | cr$dead] <- NA
  list(p = p, R = R, lines = c(chk$lines, cr$lines))
}
