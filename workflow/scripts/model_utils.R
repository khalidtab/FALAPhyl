# Helpers shared by the analysis scripts (sourced, not run directly): the mapping file, permutation blocks and schemes,
# model formulas, and config key reference_levels

# Variables used by a model formula (right-hand side only), e.g. "condition + age" -> c("condition", "age")
model_vars <- function(rhs) all.vars(stats::as.formula(paste("~", rhs)))

# Read the mapping file. The first column holds the sample IDs, which stay text as the file has them (001, 1.10, 1e5);
# it gets the name `id` (NULL: the file's own). Rows below the header whose first cell begins with # (comments, QIIME 2's
# #q2:types row) and other columns without a name (left behind by a spreadsheet) are not read. Every other column gets its
# type from its values, as read.delim() gives it; the columns named in `text` stay text (levels such as 01 or T). Those in
# `groups` hold names, such as subjects: where their type would give other groups than the names (1.1 and 1.10 are the same
# number, and "p7" and "p7 " two texts), they have the names instead. rules/mapping_file.py finds the same (subjects_changed()).
read_mapping <- function(file, id = "SampleID", text = character(), groups = character()) {
  map <- read.delim(file, check.names = FALSE, colClasses = "character", na.strings = c("NA", ""))
  map <- mapping_utf8(map, file)
  if (!is.null(id)) colnames(map)[1] <- id
  map <- map[!startsWith(map[[1]], "#") %in% TRUE, c(TRUE, nzchar(trimws(colnames(map)))[-1]), drop = FALSE]
  rownames(map) <- NULL
  named <- colnames(map) %in% groups | make.names(colnames(map)) %in% make.names(setdiff(groups, c(colnames(map), "")))   # blocks can have R's spelling of a name
  for (v in seq_along(map)[-1]) if (!colnames(map)[v] %in% text) {
    x <- utils::type.convert(map[[v]], as.is = TRUE, na.strings = character())
    name <- if (named[v]) replace(trimmed_names(map[[v]]), is.na(x), NA)   # NaN in a column of numbers is a missing one
    map[[v]] <- if (named[v] && !(same_groups(name, as.character(x)) && identical(is.na(name), is.na(x)))) name else x
  }
  map
}
# Names, such as those of subjects, without the spaces around them, also the ones that do not break a line (text from Word or
# a web page has these); nothing and NA are no name
trimmed_names <- function(x) {
  Encoding(x) <- "UTF-8"   # without this mark, \h finds a space in the bytes of an accented letter when R runs in the C locale
  x <- trimws(x, whitespace = "[\\h\\v]"); Encoding(x) <- "unknown"
  replace(x, x %in% c("", "NA"), NA)
}
# The columns of a mapping file (all of them text) and their names in UTF-8, with a NOTE when the file is not in UTF-8
mapping_utf8 <- function(map, file) {
  if (all(validUTF8(c(colnames(map), unlist(map, use.names = FALSE))))) return(map)
  message("NOTE: ", file, " is not in UTF-8, so it was read as Windows-1252, which Excel on Windows uses for Western European languages. ",
          "If the results have wrong letters, save the file as UTF-8 in a text editor.")
  map[] <- lapply(map, utf8_text); colnames(map) <- utf8_text(colnames(map))
  map
}
# Excel on Windows saves text files in Windows-1252, and R stops on their accented letters. This turns text that is not UTF-8
# from Windows-1252 into UTF-8, so that the file gives what the same file in UTF-8 gives. A byte that Windows-1252 does not
# use becomes its code (<90>).
utf8_text <- function(x) {
  other <- which(!validUTF8(x))
  x[other] <- iconv(x[other], "CP1252", "UTF-8", sub = "byte", mark = FALSE)
  x
}

# Read a distance matrix or PhILR coordinates (sample IDs in the first column, which stay text) as a numeric matrix
read_matrix <- function(file) {
  n <- length(strsplit(readLines(file, n = 1), "\t", fixed = TRUE)[[1]])
  as.matrix(read.table(file, sep = "\t", header = TRUE, row.names = 1, quote = "", comment.char = "", check.names = FALSE,
                       colClasses = c("character", rep(NA, n - 1))))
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
# The blocks column of a beta model (-k), as the mapping file spells it: "" for free permutations. The make.names()
# spelling of a column name is accepted too (subject.ID for "subject ID").
# blocks_key (-K) says which config key gave the column: beta_models (the model's own blocks), beta_blocks, or unset
# (neither is set: free permutations).
blocks_where <- function(blocks_key, name)
  if (identical(blocks_key, "beta_blocks")) "config key beta_blocks" else
    paste0("config key beta_models", if (nzchar(name)) paste0(" (model '", name, "')"), if (identical(blocks_key, "formula")) ": formula" else ": blocks")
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
term_vars <- function(t, map = NULL) {          # with map: its columns only, not R's constants (pi) or contrast names (contr.sum)
  v <- all.vars(str2lang(t))
  if (is.null(map)) v else v[v %in% colnames(map)]
}
term_factors <- function(t) rownames(attr(stats::terms(stats::as.formula(paste("~", t))), "factors"))   # as written: arm, log(age)
# The model matrix as adonis2 builds it: from update(formula, ~ .), which writes an interaction's variables in the order
# they first appear (conditionA:smokingyes for smoking:condition), on the model frame. Its columns are adonis2's rows by
# onedf; its terms come in the order of model_terms().
model_matrix <- function(rhs, map) {
  tt <- stats::terms(stats::as.formula(paste("~", rhs)))
  stats::model.matrix(stats::update(tt, ~ .), stats::model.frame(tt, map))
}
and_list <- function(x) if (length(x) < 2) paste(x) else paste(paste(head(x, -1), collapse = ", "), "and", tail(x, 1))   # "a, b and c"
# Names of taxa for a picture: the last `least` ranks of a lineage that have a name ("g__Treponema; s__denticola"), and as many more as tell it from
# the others in x ("f__A; g__uncultured; s__bacterium"). Lineages that are the same in all ranks get numbers. Other names stay as they are
short_names <- function(x, least = 2) {
  ranks <- lapply(strsplit(x, ";(?!\\w+=)|[|](?=[a-z]+__)", perl = TRUE), function(r) { r <- trimws(r); r[nzchar(r) & !grepl("^[A-Za-z0-9_]*__$", r)] })   # a | only before a rank, and no ; before a size: other names have them too (OTU_3;size=67)
  n <- rep(least, length(x))
  repeat {
    lab <- vapply(seq_along(x), function(i) paste(tail(ranks[[i]], n[i]), collapse = "; "), "")
    more <- lab %in% lab[duplicated(lab)] & n < lengths(ranks)
    if (!any(more)) break
    n[more] <- n[more] + 1
  }
  lab[!nzchar(lab)] <- x[!nzchar(lab)]
  make.unique(lab, sep = " #")
}
# The NOTE on columns that repeat others, which the fits leave out
aliased_columns_note <- function(x) {
  many <- length(x) > 1
  sprintf("# NOTE: %s %s a combination of other columns of the model (aliased), so %s nothing to the fit and %s no test of %s own.",
          and_list(x), if (many) "are" else "is", if (many) "they add" else "it adds", if (many) "get" else "gets", if (many) "their" else "its")
}
# TRUE for a variable that is constant within every block
constant_within <- function(map, v, b) all(tapply(as.character(map[[v]]), b, function(x) length(unique(x)) <= 1))

# ---- permutation schemes (free, within, whole) ----------------------------------------------------------------------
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
    v <- term_vars(t, map); v <- v[!vapply(v, constant_within, logical(1), map = map, b = b)]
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
  v <- term_vars(t, map); f <- term_factors(t)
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
hidden_terms <- function(map, rhs, b, sch, by, Z = NULL) {   # Z: the Condition() columns, held by every model
  W <- names(sch)[sch == "within"]
  if (is.null(b) || !length(W)) return(character())
  mm <- stats::model.matrix(stats::as.formula(paste("~", rhs)), map); a <- attr(mm, "assign"); B <- stats::model.matrix(~ factor(b) - 1)
  rk <- function(X) qr(X)$rank
  X1 <- function(keep) cbind(1, Z, mm[, a %in% keep, drop = FALSE])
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
entangled_terms <- function(sch, der = list(), map = NULL) {
  S <- setdiff(names(sch)[sch == "whole"], names(der)); W <- c(names(sch)[sch == "within"], names(der))
  out <- list()
  for (s in S) {
    with <- W[vapply(W, function(w) any(term_vars(s, map) %in% term_vars(w, map)), logical(1))]
    if (length(with)) out[[s]] <- with
  }
  out
}
entangled_line <- function(term, with, blocks, map = NULL) {
  tv <- term_vars(term, map); shared <- intersect(tv, unlist(lapply(with, term_vars, map = map))); many <- length(with) > 1
  sprintf(paste("# WARNING: %s has no p-value (NA): relabelling %s among the blocks of %s would also scramble %s, which %s %s with %s",
                "within the blocks, so the test would reject too often when %s real. Read the test of %s, or fit the model without",
                "%s for a test of %s."),
          term, and_list(tv), blocks, and_list(with), if (many) "pair" else "pairs", and_list(shared),
          if (many) "variables that vary" else "a variable that varies", if (many) "those interactions are" else "the interaction is",
          and_list(with), if (many) "them" else "it", term)
}

# A WARNING line for a variable that is constant within some blocks of two or more samples and varies within others.
# The variables of the terms: one only in offset() is left out (vegan ignores offsets).
mixed_warnings <- function(map, rhs, b, blocks) {
  if (is.null(b)) return(character())
  n <- table(b); multi <- names(n)[n >= 2]
  out <- character()
  for (v in unique(unlist(lapply(model_terms(rhs), term_vars, map = map)))) {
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
overall_note <- function(blocks, W, S, parts = character())
  if (length(S)) sprintf("# NOTE: the overall test, with permutations within blocks of %s, tests only %s, given %s: permutations within blocks never move a subject-level term.",
                         blocks, and_list(W), and_list(S)) else if (length(parts))
  sprintf(paste("# NOTE: the overall test, with permutations within blocks of %s, tests only the part of the model that varies within blocks, given its",
                "subject-level part (%s): permutations within blocks never move a subject-level part."), blocks, and_list(parts)) else character()
# The subject-level variables of the within-block terms when the columns of the model span a direction that is constant
# within every block although no term is constant within the blocks (condition:smoking alone): the overall test within
# blocks does not test that part (item 19). character() otherwise.
overall_parts <- function(map, rhs, b, Z = NULL) {
  if (is.null(b)) return(character())
  mm <- stats::model.matrix(stats::as.formula(paste("~", rhs)), map); B <- stats::model.matrix(~ factor(b) - 1)
  rk <- function(X) qr(X)$rank; X <- cbind(1, Z, mm[, -1, drop = FALSE]); X0 <- cbind(1, Z, mm[, 0, drop = FALSE])
  if (rk(X) + ncol(B) - rk(cbind(X, B)) <= rk(X0) + ncol(B) - rk(cbind(X0, B))) return(character())
  v <- unique(unlist(lapply(model_terms(rhs), term_vars, map = map)))
  v[vapply(v, constant_within, logical(1), map = map, b = b)]
}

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
# with identical counts; with several variables the count is an upper bound.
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
  int_W <- W[vapply(W, function(t) length(term_vars(t, map)) > 1 && any(vapply(term_vars(t, map), const, logical(1))), logical(1))]
  out <- character()
  if (length(main_S) && length(names(sch)) > 1)
    out <- c(out, sprintf(paste("# NOTE: %s %s tested by relabelling whole blocks with the other variables held fixed: exact when a",
                                "subject-level variable was given to the subjects at random, approximate when it is related to the other terms."),
                          and_list(main_S), if (length(main_S) > 1) "are" else "is"))
  if (length(int_S))
    out <- c(out, sprintf(paste("# NOTE: %s, an interaction of subject-level variables, is tested by relabelling their values together",
                                "among the blocks: no exact permutation test exists for an interaction, and this one is approximate."), paste(int_S, collapse = ", ")))
  if (length(int_W)) {
    wv <- unique(unlist(lapply(int_W, function(t) { v <- term_vars(t, map); v[!vapply(v, const, logical(1))] })))   # the within-block variables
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
design_of <- function(rhs, map, keep = NULL) {    # the model matrix as adonis2 fits it (its onedf rows), every column but the
  mm <- model_matrix(rhs, map); a <- attr(mm, "assign")   # intercept: proj_ss centres them, as vegan's ordinations do even with - 1
  X <- mm[, a > 0, drop = FALSE]; a <- a[a > 0]           # keep: the columns a partial model keeps (partial_design())
  if (!is.null(keep)) { X <- X[, keep, drop = FALSE]; a <- a[keep] }
  list(X = X, assign = a, labels = model_terms(rhs))
}
proj_ss <- function(g, X) {                       # SS explained by the columns of X (weighted-centred), and its rank
  if (!ncol(X)) return(c(0, 0))
  Xc <- sweep(X, 2, colSums(X * g$w) / sum(g$w)) * sqrt(g$w)
  q <- qr(Xc); Q <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
  c(sum(Q * (g$G %*% Q)), q$rank)
}
# F of the rows `rows` (vegan's row names) of a table by = terms | margin | onedf | none, for the design of map. A partial
# model's conditions Z enter every projection (vegan's F of a partial model: SS(X_t | Z, the others) over the residual
# of Z and X), and keep says which columns of X it keeps (partial_design()).
engine_F <- function(g, rhs, map, by, rows, Z = NULL, keep = NULL) {
  d <- design_of(rhs, map, keep); X <- d$X; a <- d$assign
  ZX <- function(M) cbind(Z, M)
  full <- proj_ss(g, ZX(X)); z0 <- proj_ss(g, ZX(X[, 0, drop = FALSE])); n <- length(g$w); rss <- sum(diag(g$G)) - full[1]; dfr <- n - full[2] - 1
  f1 <- function(ss, df) if (df < 1) 0 else (ss / df) / (rss / dfr)
  if (by == "none") return(f1(full[1] - z0[1], full[2] - z0[2]))
  vapply(rows, function(row) {
    if (by == "onedf") { j <- match(row, colnames(X)); hi <- proj_ss(g, ZX(X[, seq_len(j), drop = FALSE])); lo <- proj_ss(g, ZX(X[, seq_len(j - 1), drop = FALSE])) }
    else { t <- match(row, d$labels)
      if (by == "terms") { hi <- proj_ss(g, ZX(X[, a <= t, drop = FALSE])); lo <- proj_ss(g, ZX(X[, a < t, drop = FALSE])) }
      else { hi <- full; lo <- proj_ss(g, ZX(X[, a != t, drop = FALSE])) } }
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
                       why = "relabellings of whole blocks", Z = NULL, keep = NULL) {   # Z, keep: a partial model (engine_F)
  first <- attr(R, "blocks_first")
  chk <- whole_check(engine_F(g, rhs, map, by, rows, Z, keep), F_obs, rows)
  Fp <- matrix(0, nrow(R), length(rows))
  for (i in seq_len(nrow(R))) Fp[i, ] <- engine_F(g, rhs, relabel_map(map, vars, b, R[i, ], first), by, rows, Z, keep)
  cr <- constant_rows(Fp, F_obs, rows, why, skip = chk$bad)
  p <- vapply(seq_along(rows), function(j) (1 + sum(Fp[, j] >= F_obs[j] - sqrt(.Machine$double.eps))) / (nrow(R) + 1), 1)
  p[chk$bad | cr$dead] <- NA
  list(p = p, R = R, lines = c(chk$lines, cr$lines))
}

# ---- model formulas (Task 11d) -------------------------------------------------------------------------------------
# validate_formula() reads a user-written right-hand side once, for one consumer: adonis2 (beta_models.R), dbrda, rda
# and cca (constrained_ordination.R), alpha (alpha_lmm.R: lm or lmer), maaslin3 (clinical_association.R), and Task 12's
# ancombc2_fix, ancombc2_rand and abc2_covariates. It refuses what no consumer can fit, and what its consumer cannot fit,
# with a message that ends " (<where>)."; it returns the parts of the formula, the complete cases and R's model matrix.
# Base R, stats, utils and splines only, and no code outside functions: the scripts that source this file run in
# several envs, one of them on R 4.3.3 (so no %||%, no \(x) and no |>).

formula_consumers <- function() c("adonis2", "dbrda", "rda", "cca", "alpha", "maaslin3", "ancombc2_fix", "ancombc2_rand", "abc2_covariates")
# Functions that do more than compute a value from the columns
formula_denied <- function() c("assign", "attach", "browser", "detach", "do.call", "eval", "evalq", "get", "get0", "library", "load",
  "local", "mget", "parse", "q", "quit", "readline", "readRDS", "require", "requireNamespace", "rm", "save", "saveRDS", "setwd",
  "sink", "source", "str2expression", "str2lang", "Sys.setenv", "Sys.setlocale", "system", "system2", "unlink", "file.remove",
  "file.rename", "file.create", "file.copy", "writeLines", "cat", "print", "message", "warning", "stop", "options", "set.seed",
  "Recall", "on.exit", "invisible", "environment", "sys.call", "sys.function", "match.call", "makeActiveBinding", "lockBinding",
  "unlockBinding", "Sys.sleep", "Sys.time", "Sys.Date", "date", "runif", "rnorm", "sample", "sample.int")
# Terms read by name at the top level of a formula: the specials of vegan (Condition), aov (Error), survival (strata,
# cluster), mgcv and gam (smooths) and MaAsLin 3 (group, ordered, strata). ordered() is MaAsLin 3's special only in a
# clinical_association formula; everywhere else it is base R's ordered().
formula_specials <- function(consumer) c("Condition", "offset", "strata", "cluster", "Error", "group", "s", "te", "ti", "t2", "lo",
                                         if (identical(consumer, "maaslin3")) "ordered")
formula_functions <- function() {
  b <- ls(baseenv(), all.names = TRUE)
  b <- b[vapply(b, function(f) is.function(get(f, envir = baseenv())), logical(1))]
  st <- getNamespaceExports("stats"); st <- st[vapply(st, function(f) is.function(getExportedValue("stats", f)), logical(1))]
  list(base = setdiff(b, formula_denied()), stats = setdiff(st, formula_denied()), splines = getNamespaceExports("splines"))
}
# Names bound in base to a value that is not a function (pi, T, F, LETTERS, month.abb): R's constants, unless a column has the name
formula_constant <- function(x) exists(x, envir = baseenv(), inherits = FALSE) && !is.function(get(x, envir = baseenv()))
# Formulas are evaluated in a child of the splines namespace: ns() and bs() are found without splines::, then the stats
# functions (splines imports stats) and base. The global environment comes after base, but no formula reaches it with a
# call: every function outside base, stats and splines is refused before anything is evaluated.
formula_env <- function() new.env(parent = asNamespace("splines"))

fml_stop <- function(where, ...) {
  options(warning.length = 8170)                 # R cuts the text of a stop at 1,000 letters, and the config key is at its end
  stop(paste0(..., " (", where, ")."), call. = FALSE)
}
fml_is_call <- function(e, f) is.call(e) && is.name(e[[1]]) && as.character(e[[1]]) %in% f
fml_dep <- function(e) paste(trimws(deparse(e, width.cutoff = 500L, backtick = TRUE)), collapse = " ")
fml_head <- function(e) {                       # the head of a call as written: "log", "splines::ns"; NA for (f)(x)
  h <- e[[1]]
  if (is.name(h)) return(as.character(h))
  if (is.character(h) && length(h) == 1) return(h)   # "log"(age): R calls log
  if (fml_is_call(h, c("::", ":::")) && length(h) == 3) return(paste0(as.character(h[[2]]), as.character(h[[1]]), as.character(h[[3]])))
  NA_character_
}
fml_special <- function(e, specials) {          # Condition, offset, ... also written vegan::Condition, stats::offset
  if (!is.call(e)) return(NA_character_)
  h <- fml_head(e); if (is.na(h)) return(NA_character_)
  nm <- sub("^.*:::?", "", h)
  if (nm %in% specials) nm else NA_character_
}
fml_is_bar <- function(e) fml_is_call(e, "(") && length(e) == 2 && fml_is_call(e[[2]], c("|", "||"))
fml_int0 <- function(o) is.numeric(o) && length(o) == 1 && o %in% c(0, 1)
fml_split <- function(e, sign = 1) {            # the top-level operands of + and -, with their sign
  if (fml_is_call(e, "+") && length(e) == 3) return(c(fml_split(e[[2]], sign), fml_split(e[[3]], sign)))
  if (fml_is_call(e, "+") && length(e) == 2) return(fml_split(e[[2]], sign))
  if (fml_is_call(e, "-") && length(e) == 3) return(c(fml_split(e[[2]], sign), fml_split(e[[3]], -sign)))
  if (fml_is_call(e, "-") && length(e) == 2) return(fml_split(e[[2]], -sign))
  if (fml_is_call(e, "(") && length(e) == 2 && !fml_is_call(e[[2]], c("|", "||")) && (fml_is_call(e[[2]], c("+", "-")))) return(fml_split(e[[2]], sign))
  list(list(e = e, sign = sign))
}
fml_skeleton <- function(e) {                   # the parts of a term reached through formula operators (not the exponent of ^)
  if (fml_is_call(e, "^") && length(e) == 3) return(fml_skeleton(e[[2]]))
  if (fml_is_call(e, c("+", "-", "*", ":", "/", "%in%", "(")) && !fml_is_bar(e)) return(unlist(lapply(as.list(e)[-1], fml_skeleton), recursive = FALSE))
  list(e)
}
fml_ops <- function(e) {                        # the formula-operator calls of a term, not those inside a function
  if (fml_is_call(e, c("+", "-", "*", ":", "/", "^", "%in%", "("))) return(c(list(e), unlist(lapply(as.list(e)[-1], fml_ops), recursive = FALSE)))
  list()
}
fml_calls <- function(e) if (!is.call(e)) list() else c(list(e), unlist(lapply(as.list(e)[-1], fml_calls), recursive = FALSE))
fml_groups <- function(g) {                     # the grouping terms of a bar as lme4 expands them: a/b -> a, a:b
  if (fml_is_call(g, "/") && length(g) == 3) { l <- fml_groups(g[[2]]); return(c(l, paste0(l[length(l)], ":", fml_dep(g[[3]])))) }
  fml_dep(g)
}
grouping_parts <- function(e) {                 # the factors of a grouping a:b as expressions: split at the operator, not at the colon in the name of a column (`Patient: ID`)
  split <- function(e) if (fml_is_call(e, ":") && length(e) == 3) c(split(e[[2]]), split(e[[3]])) else list(e)   # a part in quotes (a:'patient no') stays a text: one label for all samples
  split(if (is.character(e)) str2lang(e) else e)
}
fml_terms <- function(txt) stats::terms(stats::as.formula(paste("~", txt), env = formula_env()))
consumer_text <- function(consumer) switch(consumer,
  adonis2 = , dbrda = , rda = , cca = list(a = "a beta_models formula", fits = "adonis2 and the constrained ordinations"),
  alpha = list(a = "an alpha_models formula", fits = "lm and lmer"),
  maaslin3 = list(a = "a clinical_association formula", fits = "MaAsLin 3"),
  list(a = "an ANCOM-BC2 formula", fits = "ANCOM-BC2"))
# The columns '.' could stand for, for the message that refuses it: every column but the sample IDs, colours, columns
# with one value and text columns with a different value in every sample (IDs, free text)
formula_usable <- function(map, exclude = character()) {
  if (is.null(map)) return(character())
  ok <- vapply(names(map)[-1], function(v) { x <- map[[v]]; x <- x[!is.na(x)]
    !(v %in% exclude) && !grepl("_colou?r$", v) && length(unique(x)) >= 2 && !((is.character(x) || is.factor(x)) && length(unique(x)) == length(x)) }, logical(1))
  names(map)[-1][ok]
}

# One line: line breaks outside quotes and backticks become spaces; a '#' outside them (a comment) is refused.
# Reads strings, backticked names and raw strings as R's parser does. ASCII delimiters never occur inside multi-byte characters.
formula_text <- function(rhs, where) {
  s <- if (is.null(rhs) || length(rhs) != 1 || is.na(rhs)) "" else as.character(rhs)
  if (!nzchar(trimws(s))) fml_stop(where, "No model formula given")
  ch <- strsplit(s, "")[[1]]; n <- length(ch); i <- 1L
  while (i <= n) {
    c1 <- ch[i]
    if (c1 %in% c("\"", "'", "`")) {
      j <- i + 1L
      while (j <= n && ch[j] != c1) j <- j + if (ch[j] == "\\") 2L else 1L
      i <- j + 1L; next
    }
    if (c1 %in% c("r", "R") && (i == 1L || !grepl("[[:alnum:]._]", ch[i - 1L]))) {
      rest <- paste(ch[i:n], collapse = "")
      m <- regmatches(rest, regexec("^[rR]([\"'])(-*)([([{])", rest))[[1]]
      if (length(m)) {
        close <- paste0(c(")", "]", "}")[match(m[4], c("(", "[", "{"))], m[3], m[2])
        k <- regexpr(close, substring(rest, nchar(m[1]) + 1L), fixed = TRUE)
        i <- if (k < 0) n + 1L else i + nchar(m[1]) + k + nchar(close) - 1L
        next
      }
    }
    if (c1 == "#") {
      j <- i; while (j <= n && !ch[j] %in% c("\n", "\r")) j <- j + 1L
      fml_stop(where, sprintf("The formula contains '#', and R ignores everything after it ('%s'). Remove the comment from the formula",
                              trimws(paste(ch[i:(j - 1L)], collapse = ""))))
    }
    if (c1 %in% c("\n", "\r", "\t")) ch[i] <- " "
    i <- i + 1L
  }
  trimws(paste(ch, collapse = ""))
}

# ---- stage 1: the text ----------------------------------------------------------------------------------------------
# The parts of the formula for one consumer (see validate_formula() for what it returns). map (optional) is only used to
# list the usable columns when '.' is refused.
parse_formula <- function(rhs, columns, consumer, where, map = NULL) {
  if (!consumer %in% formula_consumers()) stop("Unknown formula consumer '", consumer, "'.", call. = FALSE)
  one <- formula_text(rhs, where)
  p <- tryCatch(parse(text = one, keep.source = TRUE), error = function(e) e)
  if (inherits(p, "error")) {
    m <- sub("^<text>:[0-9]+:[0-9]+: ", "", strsplit(conditionMessage(p), "\n")[[1]][1])
    fml_stop(where, sprintf("The formula '%s' is not valid R: %s. Put backticks around a column name with spaces or symbols, e.g. `probing depth` + age", one, m))
  }
  if (length(p) != 1)
    fml_stop(where, sprintf("The formula '%s' is not valid R: it holds %d expressions separated by ';'. Write one formula, e.g. condition + age", one, length(p)))
  e <- p[[1]]
  tok <- utils::getParseData(p); tok <- tok[tok$terminal, , drop = FALSE]; tok <- tok[order(tok$line1, tok$col1), , drop = FALSE]
  for (i in seq_len(max(0L, nrow(tok) - 1L)))                     # R decodes `Cond\x69tion`(x): the text would hide the call
    if (tok$token[i] %in% c("SYMBOL_FUNCTION_CALL", "STR_CONST") && tok$token[i + 1L] == "'('" && grepl("\\", tok$text[i], fixed = TRUE))
      fml_stop(where, sprintf("%s(...) names a function with an escape; write the function's name without escapes, e.g. log(age)", tok$text[i]))
  if (any(vapply(c(list(e), fml_calls(e)), function(x) fml_is_call(x, "~"), logical(1))))
    fml_stop(where, "Give only the right-hand side of the formula, without '~' or a response, e.g. condition + age")
  if ("." %in% all.vars(e)) {
    sug <- setdiff(formula_usable(map), all.vars(e))
    fml_stop(where, sprintf("'.' would stand for every other column of the mapping file, sample IDs, colours and free text included, which no model can use. List the columns instead, e.g. %s",
                            if (length(sug)) paste(sprintf("`%s`", sug), collapse = " + ") else "condition + age"))
  }
  ct <- consumer_text(consumer); spn <- formula_specials(consumer)
  vegan <- consumer %in% c("adonis2", "dbrda", "rda", "cca"); t12 <- consumer %in% c("ancombc2_fix", "ancombc2_rand", "abc2_covariates")
  # g: a random effect's grouping, as an expression. blocks takes one mapping column, so the vegan hint names the grouping
  # only when it is one column, as it is written under blocks (without backticks); formula_scan.py gives the same advice
  random_hint <- function(g) {
    if (!vegan) return(sprintf("write (1 | %s) for a random intercept", fml_dep(g)))
    if (is.name(g)) return(sprintf("For repeated measures set blocks: %s instead", as.character(g)))
    gv <- all.vars(g)
    sprintf("For repeated measures set blocks instead, which takes one mapping column%s", if (length(gv) > 1) sprintf(": e.g. a column that combines %s, made in the mapping file", and_list(gv))
            else if (length(gv)) sprintf(": e.g. a column made from %s in the mapping file", gv) else "")
  }
  ops <- fml_split(e); it <- list()
  for (k in seq_along(ops)) {
    o <- ops[[k]]$e; s <- ops[[k]]$sign
    if (fml_int0(o)) {
      it[[k]] <- list(kind = "intercept", sign = s, value = o, e = o,
                      text = if (o == 0 && s > 0) "0" else if (o == 1 && s < 0) (if (k == 1) "-1" else "- 1") else if (o == 0) "- 0" else "+ 1")
      next
    }
    if (is.numeric(o)) fml_stop(where, sprintf("The number %s cannot be a term of a formula; only 1 (keep the intercept) and 0 or - 1 (remove it) can", fml_dep(o)))
    if (fml_is_call(o, c("|", "||"))) {
      if (vegan) fml_stop(where, sprintf("'%s' is a random effect (lme4 syntax), which %s cannot fit. %s; for the logical 'or' of two conditions write I(%s)",
                                         fml_dep(o), ct$fits, random_hint(o[[3]]), fml_dep(o)))
      fml_stop(where, sprintf("'%s' is a random effect without its brackets; write it as (%s), and for the logical 'or' of two conditions write I(%s)", fml_dep(o), fml_dep(o), fml_dep(o)))
    }
    sp <- if (fml_is_bar(o)) "bar" else fml_special(o, spn)
    if (!is.na(sp) && s < 0) fml_stop(where, sprintf("'- %s' cannot be used in a model formula: leave the term out instead", fml_dep(o)))
    if (identical(sp, "bar")) {
      b <- o[[2]]
      it[[k]] <- list(kind = "bar", sign = s, e = o, text = fml_dep(o), lhs = fml_dep(b[[2]]), group = fml_dep(b[[3]]), double = fml_is_call(b, "||"),
                      lhs_vars = all.vars(b[[2]]), group_vars = all.vars(b[[3]]), groups = fml_groups(b[[3]]),
                      has_int = attr(fml_terms(fml_dep(b[[2]])), "intercept") == 1, source = fml_dep(o))
      next
    }
    if (!is.na(sp)) {
      oo <- as.call(c(as.name(sp), as.list(o)[-1]))
      it[[k]] <- list(kind = "special", name = sp, sign = s, e = oo, text = fml_dep(oo), written = fml_dep(o),
                      inner = if (length(o) >= 2) fml_dep(o[[2]]) else "", inner_e = if (length(o) >= 2) o[[2]], nargs = length(o) - 1L)
      next
    }
    it[[k]] <- list(kind = "fixed", sign = s, e = o, text = fml_dep(o))
  }
  kinds <- vapply(it, `[[`, "", "kind"); of <- function(kd) it[kinds %in% kd]
  for (f in of("fixed")) for (part in c(fml_skeleton(f$e), Filter(fml_is_bar, fml_calls(f$e)))) {   # specials and bars must be terms of their own
    if (fml_is_bar(part)) {
      if (vegan) fml_stop(where, sprintf("'%s' is a random effect (lme4 syntax), which %s cannot fit. %s", fml_dep(part), ct$fits, random_hint(part[[2]][[3]])))
      fml_stop(where, sprintf("The random effect '%s' must be a term of its own (added with +), not part of '%s'", fml_dep(part), f$text))
    }
    sp <- fml_special(part, spn)
    if (!is.na(sp)) fml_stop(where, sprintf("%s() must be a term of its own (added with +), not part of '%s'", sp, f$text))
    if (fml_int0(part)) fml_stop(where, sprintf("'%s' inside '%s' adds or removes the intercept; write - 1 (or 0 +) as a term of its own", fml_dep(part), f$text))
  }
  for (b in of("bar")) for (part in c(fml_calls(b$e[[2]][[2]]), fml_calls(b$e[[2]][[3]]))) {
    sp <- fml_special(part, spn)
    if (fml_is_call(part, c("|", "||")) || !is.na(sp))
      fml_stop(where, sprintf("'%s' holds %s; write each random effect in its own brackets, and special terms on their own", b$text, if (is.na(sp)) "another '|'" else paste0(sp, "()")))
  }
  for (x in it[kinds == "special"]) if (!is.null(x$inner_e)) for (part in fml_calls(x$inner_e))
    if (fml_is_bar(part) || !is.na(fml_special(part, spn)))
      fml_stop(where, sprintf("'%s' holds a random effect or another special term; write each as a term of its own, added with +", x$written))
  # what each consumer makes of the special terms
  notes <- character(); blocks_from <- list(); covariates <- character(); specials <- list()
  for (k in which(kinds == "special")) {
    x <- it[[k]]; nm <- x$name; one_col <- x$nargs == 1 && is.name(x$inner_e)
    if (nm %in% c("s", "te", "ti", "t2", "lo"))
      fml_stop(where, sprintf("%s is a smooth term of mgcv, which %s cannot fit; use a spline basis such as splines::ns(%s, 3), or poly(%s, 2)", x$written, ct$fits, x$inner, x$inner))
    if (nm == "offset") {
      if (vegan) fml_stop(where, sprintf("%s has no effect in adonis2, dbRDA, RDA or CCA (vegan ignores offsets); remove it from the formula", x$text))
      if (consumer == "maaslin3")
        fml_stop(where, sprintf("%s cannot be used in a clinical_association formula: MaAsLin 3 adds the same offset to its abundance model (log2 scale) and its prevalence model (log-odds scale), so it cannot mean the same thing in both. Put %s in as a covariate", x$text, x$inner))
      if (x$nargs != 1) fml_stop(where, sprintf("%s must hold one column or expression, e.g. offset(log(depth))", x$text))
      it[[k]]$kind <- "offset"; next
    }
    if (nm == "Condition") {
      if (t12) fml_stop(where, sprintf("%s is vegan's partial-model term, which %s cannot fit; put the covariate in as a term", x$text, ct$fits))
      if (x$nargs != 1) fml_stop(where, sprintf("%s must hold one expression of columns, e.g. Condition(age + smoking)", x$written))
      zs <- fml_split(x$inner_e); z0 <- vapply(zs, function(o) fml_int0(o$e), logical(1))
      if (any(z0)) {                                # an intercept token inside Condition(): vegan ignores it, and so does every consumer here
        if (all(z0)) fml_stop(where, sprintf("%s holds no column; write the covariates inside it, e.g. Condition(age)", x$written))
        rest <- zs[!z0]
        inner <- paste(vapply(seq_along(rest), function(i) paste0(if (i == 1) (if (rest[[i]]$sign < 0) "-" else "") else if (rest[[i]]$sign < 0) " - " else " + ",
                                                                  fml_dep(rest[[i]]$e)), ""), collapse = "")
        tk <- vapply(zs[z0], function(o) if (o$e == 0 && o$sign > 0) "0" else if (o$e == 1 && o$sign < 0) "- 1" else if (o$e == 0) "- 0" else "+ 1", "")
        oo <- call("Condition", str2lang(inner))
        notes <- c(notes, sprintf("# NOTE: '%s' inside %s has no effect: Condition() terms are always fitted together with the intercept (vegan ignores such a token), so it was read as %s.",
                                  paste(tk, collapse = "' and '"), x$written, fml_dep(oo)))
        x$e <- oo; x$text <- fml_dep(oo); x$inner_e <- oo[[2]]; x$inner <- fml_dep(oo[[2]])
        it[[k]]$e <- x$e; it[[k]]$text <- x$text; it[[k]]$inner_e <- x$inner_e; it[[k]]$inner <- x$inner
      }
      for (part in fml_skeleton(x$inner_e)) if (fml_int0(part))
        fml_stop(where, sprintf("'%s' inside '%s' adds or removes the intercept, which a Condition() term cannot do; write the covariates alone, e.g. Condition(age)", fml_dep(part), x$written))
      if (vegan) { it[[k]]$kind <- "condition"; next }
      it[[k]] <- list(kind = "fixed", sign = 1, e = x$inner_e, text = x$inner, condition = TRUE)     # alpha, maaslin3: covariates
      covariates <- c(covariates, attr(fml_terms(x$inner), "term.labels"))
      notes <- c(notes, sprintf("# NOTE: %s is fitted as covariates (%s): this model adjusts every term for all the others, which is what Condition() asks; their rows are left out of the tests.",
                                x$text, x$inner))
      next
    }
    if (nm %in% c("strata", "Error", "cluster")) {
      if (!one_col && nm == "Error" && fml_is_call(x$inner_e, "/") && is.name(x$inner_e[[2]]))   # aov's Error(subject/visit)
        fml_stop(where, sprintf("%s must hold one column of the mapping file; with one sample per %s and %s, write Error(%s), which is the same model",
                                x$written, fml_dep(x$inner_e[[2]]), fml_dep(x$inner_e[[3]]), fml_dep(x$inner_e[[2]])))
      if (!one_col) fml_stop(where, sprintf("%s must hold one column of the mapping file, e.g. %s(subject_ID)", x$written, nm))
      g <- x$inner
      if (t12) fml_stop(where, sprintf("%s is not supported in %s; for repeated measures use a random effect in rand_formula, e.g. (1 | %s)", x$text, ct$a, g))
      if (vegan) {
        blocks_from[[length(blocks_from) + 1]] <- list(column = g, text = x$text)
        notes <- c(notes, sprintf("# NOTE: %s is read as blocks: %s (permutations within %s, and whole %s relabelled for the terms constant within them), as vegan's permutation strata; it is not a term of the model.",
                                  x$text, g, g, g))
        it[[k]]$kind <- "blocks"; next
      }
      if (nm == "cluster")
        fml_stop(where, sprintf("%s asks for cluster-robust standard errors, which %s do not give; for repeated measures write (1 | %s)", x$text, if (consumer == "alpha") "lm and lmer" else "MaAsLin 3's models", g))
      if (nm == "strata" && consumer == "alpha")
        fml_stop(where, sprintf("%s has no single meaning in lm or lmer: for a random intercept write (1 | %s); for a test within each %s (fixed %s effects) add %s as a term", x$text, g, g, g, g))
      if (nm == "Error") {                                                   # alpha, maaslin3: a random intercept
        it[[k]] <- list(kind = "bar", sign = 1, e = str2lang(sprintf("(1 | %s)", g)), text = sprintf("(1 | %s)", g), lhs = "1", group = g, double = FALSE,
                        lhs_vars = character(), group_vars = g, groups = g, has_int = TRUE, source = x$text)
        notes <- c(notes, if (consumer == "alpha") sprintf(paste("# NOTE: %s is fitted as the random intercept (1 | %s). Its tests equal those of aov() with that error stratum only in a balanced",
                                                                   "design in which each term varies only between or only within the levels of %s, and when the variance of %s is estimated",
                                                                   "above 0 (the header says when the fit is singular); otherwise lmer's REML tests with Satterthwaite df differ from aov()'s,",
                                                                   "which tests a term that varies at both levels in each stratum."), x$text, g, g, g)
                          else sprintf("# NOTE: %s is fitted as the random intercept (1 | %s).", x$text, g))
        next
      }
    }
    if (nm %in% c("group", "ordered") && consumer == "maaslin3") {
      if (x$nargs != 1) fml_stop(where, sprintf("%s must hold one column or expression, e.g. %s(condition)", x$text, nm))
    }
    if (nm == "group" && consumer != "maaslin3") {
      if (t12) fml_stop(where, "group() cannot be used in a model formula: only functions of base R, stats and splines can")
      if (x$nargs != 1) fml_stop(where, sprintf("%s must hold one column or expression, e.g. group(condition)", x$text))
      it[[k]] <- list(kind = "fixed", sign = 1, e = call("factor", x$inner_e), text = fml_dep(call("factor", x$inner_e)))
      notes <- c(notes, sprintf("# NOTE: %s is MaAsLin 3's syntax; here it is fitted as factor(%s), whose levels each term tests jointly anyway.", x$text, x$inner))
      next
    }
    specials[[length(specials) + 1]] <- list(name = nm, text = x$text, inner = x$inner, vars = all.vars(x$e))   # maaslin3: strata, group, ordered
    it[[k]]$kind <- "mspecial"
  }
  kinds <- vapply(it, `[[`, "", "kind")
  bars <- it[kinds == "bar"]; fixed_it <- it[kinds == "fixed"]
  if (length(bars) && vegan)
    fml_stop(where, sprintf("'%s' is a random effect (lme4 syntax), which %s cannot fit. %s", bars[[1]]$text, ct$fits, random_hint(bars[[1]]$e[[2]][[3]])))
  if (length(blocks_from) > 1 && length(unique(vapply(blocks_from, `[[`, "", "column"))) > 1)
    fml_stop(where, sprintf("The formula asks for two blocks columns (%s); vegan permutes within one blocks column: keep one", paste(vapply(blocks_from, `[[`, "", "text"), collapse = " and ")))
  if (consumer == "maaslin3") {
    st <- Filter(function(x) x$name == "strata", specials); go <- Filter(function(x) x$name %in% c("group", "ordered"), specials)
    if (length(st) > 1 || (length(st) && length(bars)))
      fml_stop(where, sprintf("MaAsLin 3 takes one strata() term at most, and none next to random effects; write %s alone, or use (1 | %s)", st[[1]]$text, st[[1]]$inner))
    gg <- Filter(function(x) x$name == "group", go)
    if (length(gg) && length(st))
      fml_stop(where, sprintf("%s cannot be combined with %s in a clinical_association formula: MaAsLin 3 1.2.0 stops on that combination ('arguments imply differing number of rows'). Use %s without group(), or (1 | %s) instead of %s",
                              gg[[1]]$text, st[[1]]$text, gg[[1]]$inner, st[[1]]$inner, st[[1]]$text))
    for (x in go) {
      xv <- all.vars(str2lang(x$inner))
      other <- c(lapply(fixed_it, function(f) list(text = f$text, v = all.vars(f$e))), lapply(Filter(function(y) !identical(y, x), specials), function(y) list(text = y$text, v = y$vars)))
      hit <- vapply(other, function(o) any(xv %in% o$v), logical(1))
      if (any(hit)) fml_stop(where, sprintf("%s must stand alone: no other term of a clinical_association formula may use %s (found %s), because MaAsLin 3 1.2.0 cuts %s() terms out of the formula",
                                            x$text, paste(xv, collapse = ", "), paste(vapply(other[hit], `[[`, "", "text"), collapse = ", "), x$name))
    }
  }
  # functions: base, stats and splines only
  fns <- formula_functions()
  sp_args <- unlist(lapply(it[kinds %in% c("offset", "condition", "blocks", "mspecial")], function(x) as.list(x$e)[-1]), recursive = FALSE)
  exprs <- c(lapply(fixed_it, `[[`, "e"), unlist(lapply(bars, function(b) list(b$e[[2]][[2]], b$e[[2]][[3]])), recursive = FALSE), sp_args)
  for (x in exprs) for (cl in fml_calls(x)) {
    if (fml_is_call(cl, c("|", "||"))) next
    h <- fml_head(cl)
    if (is.na(h)) fml_stop(where, sprintf("'%s' cannot be used in a model formula: call functions by their name, e.g. log(age)", fml_dep(cl)))
    if (grepl("\\", h, fixed = TRUE)) fml_stop(where, sprintf("'%s' cannot be used in a model formula: write the function's name without escapes", fml_dep(cl)))
    nm <- sub("^.*:::?", "", h); pkg <- if (grepl("::", h, fixed = TRUE)) sub(":.*$", "", h) else NA_character_
    if (nm == "C" && is.na(pkg) || identical(pkg, "stats") && nm == "C") next      # C(x, contr.sum): its second argument names a contrast
    ok <- if (grepl(":::", h, fixed = TRUE)) FALSE else if (is.na(pkg)) nm %in% c(fns$base, fns$stats, fns$splines) else pkg %in% c("base", "stats", "splines") && nm %in% fns[[pkg]]
    if (!ok) {
      if (nm %in% formula_denied()) fml_stop(where, sprintf("%s() cannot be used in a model formula: it does more than compute a value from the columns", nm))
      if (nm == "dummy" && length(cl) >= 3)                        # lme4's dummy(x, "level"): base R writes the same column
        fml_stop(where, sprintf("%s() cannot be used in a model formula: only functions of base R, stats and splines can; for the same 0/1 column write as.numeric(%s == %s)",
                                h, fml_dep(cl[[2]]), fml_dep(cl[[3]])))
      fml_stop(where, sprintf("%s() cannot be used in a model formula: only functions of base R, stats and splines can", h))
    }
  }
  # C(x, contrast): the contrast may be named by a function of stats (contr.sum) or a number of contrasts; it is not a column
  contrast_names <- unique(unlist(lapply(exprs, function(x) unlist(lapply(Filter(function(cl) fml_is_call(cl, c("C")) && length(cl) >= 3, fml_calls(x)),
    function(cl) if (is.name(cl[[3]]) && as.character(cl[[3]]) %in% c("poly", "helmert", "sum", "treatment", "SAS", fns$stats, fns$base) &&
                     !(as.character(cl[[3]]) %in% columns)) as.character(cl[[3]]))))))
  # columns and R's constants (kept as written: I(2 * pi * x))
  syms <- setdiff(unique(unlist(lapply(exprs, all.vars))), contrast_names)
  consts <- syms[!syms %in% columns & vapply(syms, formula_constant, logical(1))]
  absent <- setdiff(syms, c(columns, consts))
  if (length(absent)) fml_stop(where, sprintf("Column '%s' is not in the mapping file", paste(absent, collapse = "', '")))
  for (x in c(fixed_it, it[kinds %in% c("condition", "blocks", "mspecial")])) for (part in fml_skeleton(if (identical(x$kind, "fixed")) x$e else x$e[[2]]))
    if (is.name(part) && as.character(part) %in% consts)
      fml_stop(where, sprintf("%s is a constant of base R, not a column of the mapping file, so it cannot be a term of its own; use it inside I(), e.g. I(2 * pi * x)", as.character(part)))
  join <- function(x) {
    if (!length(x)) return("")
    out <- paste(vapply(seq_along(x), function(i) {
      t <- if (x[[i]]$kind == "intercept") as.character(x[[i]]$value) else fml_dep(x[[i]]$e)
      if (x[[i]]$kind != "intercept" && fml_is_call(x[[i]]$e, c("+", "-"))) t <- paste0("(", t, ")")
      paste0(if (i == 1) (if (x[[i]]$sign < 0) "-" else "") else if (x[[i]]$sign < 0) " - " else " + ", t)
    }, ""), collapse = "")
    sub("^-", "- ", out)
  }
  kinds <- vapply(it, `[[`, "", "kind")
  fixed <- join(it[kinds == "fixed"]); fixed <- sub("^- ", "1 - ", fixed)
  skel <- join(it[kinds %in% c("fixed", "intercept")]); skel <- sub("^- ", "1 - ", skel)
  tt0 <- tryCatch(fml_terms(if (nzchar(skel)) skel else "1"),
                  error = function(e) fml_stop(where, sprintf("The formula '%s' is not a valid model formula: %s", one, conditionMessage(e))))
  if (nzchar(fixed) && !length(attr(fml_terms(fixed), "term.labels"))) fixed <- ""
  removing <- Filter(function(t) (t$value == 0 && t$sign > 0) || (t$value == 1 && t$sign < 0), it[kinds == "intercept"])
  fx <- it[kinds == "fixed"]; plus <- Filter(function(f) f$sign > 0, fx)
  if (length(covariates)) {                                        # alpha, maaslin3: a term that is tested and inside Condition() too
    own <- Filter(function(f) !isTRUE(f$condition), plus)
    dup <- intersect(covariates, if (length(own)) attr(fml_terms(join(own)), "term.labels") else character())
    if (length(dup)) fml_stop(where, sprintf("%s is both a term of the formula and inside Condition(); write it once: as a term to test it, or inside Condition() to adjust for it without a test",
                                             and_list(dup)))
  }
  for (f in Filter(function(f) f$sign < 0, fx)) {                  # a '- term' that removes nothing
    lab_with <- if (length(plus)) attr(fml_terms(join(plus)), "term.labels") else character()
    lab_without <- attr(fml_terms(join(c(plus, list(f)))), "term.labels")
    if (identical(sort(lab_with), sort(lab_without))) notes <- c(notes, sprintf("# NOTE: '- %s' removes nothing: the formula has no term %s.", fml_dep(f$e), fml_dep(f$e)))
  }
  for (f in fx) for (cl in fml_ops(f$e)) if (fml_is_call(cl, "^") && length(attr(fml_terms(fml_dep(cl[[2]])), "term.labels")) == 1)
    notes <- c(notes, sprintf("# WARNING: %s in a formula means %s (crossing a term with itself adds nothing), so it was fitted as %s; for the square write I(%s), or poly(%s, 2).",
                              fml_dep(cl), fml_dep(cl[[2]]), fml_dep(cl[[2]]), fml_dep(cl), fml_dep(cl[[2]])))
  bars_out <- lapply(bars, function(b) b[c("text", "lhs", "group", "double", "lhs_vars", "group_vars", "groups", "has_int", "source")])
  vars <- unique(setdiff(unlist(lapply(it[!kinds %in% c("intercept", "blocks")], function(x) all.vars(x$e))), contrast_names))   # blocks columns: see check_block_values()
  list(rhs = fml_dep(e), fixed = fixed, intercept = attr(tt0, "intercept") == 1, removed = vapply(removing, `[[`, "", "text"),
       offsets = vapply(it[kinds == "offset"], `[[`, "", "text"), conditions = vapply(it[kinds == "condition"], `[[`, "", "text"),
       covariates = covariates, bars = bars_out, specials = specials, blocks_from = blocks_from, vars = vars[vars %in% columns],
       constants = consts, contrasts = contrast_names, notes = unique(notes), written = one, consumer = consumer, where = where)
}

# ---- stage 2: the data ----------------------------------------------------------------------------------------------
# Level order for text columns, the same on every machine: for ASCII text, the order of ICU's root collation, which the
# image's R uses (LANG=C.UTF-8): spaces and punctuation first (in ICU's order, _ - , ; : ! ? . and so on), then digits,
# then letters; letters compared without case first, then lower case first at the first difference in case (10 9 a A ab
# aB Ab b B). Bytes outside ASCII come after the ASCII letters, in byte order (code-point order for UTF-8). A C locale
# would put every capital first, and a Mac's UTF-8 locale sorts punctuation differently.
formula_levels <- function(x) {
  u <- unique(as.character(x[!is.na(x)]))
  if (!length(u)) return(u)
  icu <- utf8ToInt(paste0(" _-,;:!?.'\"()[]{}@*/\\&#%`^+<=>|~$", "0123456789", "abcdefghijklmnopqrstuvwxyz"))
  rank <- rep(NA_integer_, 255); rank[icu] <- seq_along(icu); rank[65:90] <- rank[97:122]   # a capital ranks as its lower case
  key <- function(s) {
    b <- as.integer(charToRaw(s)); r <- rank[b]; r[is.na(r)] <- 1000L + b[is.na(r)]
    c(paste(sprintf("%04d", r), collapse = ""), paste(as.integer(b >= 65 & b <= 90), collapse = ""))
  }
  k <- vapply(u, key, character(2), USE.NAMES = FALSE)
  u[order(k[1, ], k[2, ], method = "radix")]
}
# Stops when a sample that is used has several rows in the mapping file (`map_ids`: its ID column): which one counts?
one_row_each <- function(ids, map_ids) {
  several <- intersect(ids, map_ids[duplicated(map_ids)])
  if (length(several)) stop("Samples with more than one row in the mapping file: ", paste(head(several, 5), collapse = ", "), if (length(several) > 5) paste(" and", length(several) - 5, "more"), ". Keep one row for each sample.", call. = FALSE)
}
# The mapping rows of `ids`, in that order (prepare_model's check of unknown samples, same message)
formula_samples <- function(map, ids) {
  unknown <- setdiff(ids, map$SampleID)
  if (length(unknown)) stop("Samples not found in the mapping file: ", paste(head(unknown, 5), collapse = ", "), call. = FALSE)
  one_row_each(ids, map$SampleID)
  out <- map[match(ids, map$SampleID), , drop = FALSE]; rownames(out) <- out$SampleID; out
}
# The samples without any reads in a feature table (data/tsv/{sample}.tsv: features x samples), by their IDs; none without
# a file. The models leave them out: such a sample has no community, but its alpha diversity (Shannon 0) and its distances
# (Bray-Curtis 1 to every other sample) would count as data.
empty_samples <- function(file) {
  if (!nzchar(file)) return(character())
  l <- readLines(file, warn = FALSE)
  x <- utils::read.delim(text = l[!grepl("^# ", l)], quote = "", comment.char = "", check.names = FALSE)[-1]
  names(x)[colSums(x) == 0]
}
# "n = 57 (1 with zero counts: S12; 2 dropped: missing age)": the number of samples used; those left out because they have
# no reads (`empty`, their IDs, which `ids = FALSE` leaves out); and how many (`dropped`) were left out for a missing value
# in one of the columns `miss`
n_line <- function(n, dropped, miss, empty = character(), ids = TRUE) {
  out <- c(if (length(empty)) paste0(length(empty), " with zero counts", if (ids) paste0(": ", paste(empty, collapse = ", "))),
           if (dropped) sprintf("%d dropped: missing %s", dropped, paste(miss, collapse = ", ")))
  if (length(out)) sprintf("n = %d (%s)", n, paste(out, collapse = "; ")) else sprintf("n = %d", n)
}
# The columns that a model uses only as names of groups, for read_mapping(): `also` (permutation blocks, the column of a
# random intercept) and the groupings in its formulas: of random effects, strata(x), Error(x) and cluster(x), also where these
# put names together, as interaction(x, y) does. A column that a formula also uses in another way keeps its type: the visit in
# visit + (1 | subject_ID/visit) is a number. A formula that is not valid R is left to parse_formula(), which says so.
group_columns <- function(formulas, also = character()) {
  groups <- also[nzchar(also)]; own <- character()
  grouping <- function(e)
    if (is.name(e)) groups <<- c(groups, as.character(e)) else
      if (fml_is_call(e, c("/", ":", "(", "interaction", "paste", "paste0", "as.character")) || fml_is_call(e, c("factor", "as.factor")) && length(e) == 2) for (x in as.list(e)[-1]) grouping(x) else own <<- c(own, all.vars(e))
  for (f in formulas) for (o in tryCatch(fml_split(str2lang(f)), error = function(e) list())) {
    if (fml_is_bar(o$e)) { own <- c(own, all.vars(o$e[[2]][[2]])); grouping(o$e[[2]][[3]]) }
    else if (length(o$e) == 2 && !is.na(fml_special(o$e, c("strata", "Error", "cluster")))) grouping(o$e[[2]])
    else own <- c(own, all.vars(o$e))
  }
  setdiff(groups, own)
}
# ---- config key reference_levels (Task 11e) -----------------------------------------------------------------------
# The rules pass the key as --reference_levels='<column>=<level>&...': each column and level URL-encoded (Python's
# urllib.parse.quote(safe="")), every pair followed by '&' (optparse drops a trailing '='), only the listed columns the
# job uses; "" passes none. Returns a named character vector: column -> level.
reference_levels_arg <- function(text) {
  if (is.null(text) || is.na(text) || !nzchar(text)) return(stats::setNames(character(), character()))
  kv <- strsplit(strsplit(text, "&", fixed = TRUE)[[1]], "=", fixed = TRUE)
  if (!all(lengths(kv) == 2)) stop("--reference_levels takes URL-encoded <column>=<level>& pairs, got '", text, "'.", call. = FALSE)
  dec <- function(i) vapply(kv, function(p) utils::URLdecode(p[i]), "")   # URLdecode() is not vectorised in R <= 4.0.5
  stats::setNames(dec(2), dec(1))
}
# The value of x that the reference level `ref` (text) names, as text; NA when x has none. Text matches exactly, a
# number by value ("2" and "02" name 2), TRUE/FALSE as R reads it ("T", "true" and "TRUE" name TRUE), a factor by its
# levels in use.
reference_value <- function(x, ref) {
  u <- if (is.factor(x)) levels(droplevels(x)) else unique(x[!is.na(x)])
  hit <- if (is.numeric(u)) { r <- suppressWarnings(as.numeric(ref)); !is.na(r) & u == r }
         else if (is.logical(u)) { r <- as.logical(ref); !is.na(r) & u == r }
         else as.character(u) == ref
  as.character(u[hit])[1]
}
# The levels of x (a column in the samples used) in the order the analyses use: formula_levels(), with the reference
# level that refs (reference_levels_arg()) names for `column` first; formula_levels(x) when the column is not listed.
# A reference that is not a value of x stops (absent = "stop": the message names the key, the column and its values in
# `within`, then `why`; `where` ends it) or gives formula_levels(x) (absent = "skip").
reference_order <- function(x, column, refs, where = "config key reference_levels", absent = c("stop", "skip"),
                            within = sprintf("the %d samples used", sum(!is.na(x))), why = "") {
  absent <- match.arg(absent)
  lv <- formula_levels(x)
  if (!column %in% names(refs)) return(lv)
  ref <- refs[[column]]; hit <- reference_value(x, ref)
  if (!is.na(hit)) return(c(hit, setdiff(lv, hit)))
  if (absent == "skip") return(lv)
  vals <- if (is.numeric(x)) as.character(sort(unique(x[!is.na(x)]))) else lv
  near <- vals[tolower(trimws(vals)) == tolower(trimws(ref))]
  fml_stop(where, sprintf("The reference level '%s' of column '%s' (config key reference_levels) is not among its values in %s: %s%s%s%s",
                          ref, column, within, paste(utils::head(vals, 20), collapse = ", "), if (length(vals) > 20) ", ..." else "", why,
                          if (length(near)) sprintf("; did you mean '%s'?", near[1]) else ""))
}
# The clause that reference_order()'s stop adds when every sample with the reference level was left out for missing
# values ("" when none was): all, the column in every sample; keep, the samples used; map, the model's columns in every
# sample (where the values are missing).
reference_left_out <- function(all, ref, keep, map) {
  r <- reference_value(all, ref)
  sel <- !keep & !is.na(all) & as.character(all) %in% r
  if (is.na(r) || !any(sel)) return("")
  cols <- colnames(map)[vapply(map, function(m) any(is.na(m[sel])), logical(1))]
  sprintf("; its %d sample%s left out for missing values in %s", sum(sel), if (sum(sel) == 1) " was" else "s were", paste(cols, collapse = ", "))
}
# The columns a model (pf: parse_formula()) uses other than only as a grouping (of a random effect, or MaAsLin 3's strata())
own_columns <- function(pf) unique(c(if (nzchar(pf$fixed)) all.vars(str2lang(pf$fixed)), unlist(lapply(pf$bars, `[[`, "lhs_vars")),
                                     unlist(lapply(Filter(function(x) x$name != "strata", pf$specials), `[[`, "vars")),
                                     unlist(lapply(c(pf$conditions, pf$offsets), function(t) all.vars(str2lang(t))))))
# A WARNING line for each column of `vars` that is text in `map` although more than half of its values are numbers: one
# value that is not (unknown, <5, 45,5 with a decimal comma) makes R read the whole column as text, and a model then
# compares its values as groups. It names up to 3 of these values; none are in `map` when another sample's row holds them.
stray_text <- function(map, vars) unlist(lapply(vars, function(v) {
  x <- map[[v]]; if (!is.character(x)) return(NULL)
  x <- x[!is.na(x)]; is_number <- function(x) !is.na(suppressWarnings(as.numeric(x)))
  if (!isTRUE(mean(is_number(sub(",", ".", x, fixed = TRUE))) > 0.5)) return(NULL)
  odd <- unique(x[!is_number(x)])
  shown <- if (length(odd)) paste0(paste0("'", utils::head(odd, 3), "'", collapse = ", "), if (length(odd) > 3) ", ...") else "in the row of another sample"
  sprintf("# WARNING: column '%s' is mostly numbers but also holds text (%s), so the model compares its values as groups. If it is meant as a number, correct these values in the mapping file (decimals take a point) or leave the cells empty.", v, shown)
}))
# The listed columns (refs) whose levels a model (pf: parse_formula()) takes in the key's order: the columns it uses
# other than only as a grouping (of a random effect, or MaAsLin 3's strata()), and not inside ordered(), as.ordered() or
# C(), which code the levels themselves, nor inside a function that reads the order of their levels: as.numeric(),
# as.double(), as.integer(), unclass(), xtfrm(), rank(), order(), sort(), levels(), factor(x, labels = ...) without
# levels, ifelse() with it as yes or no (its codes), as.vector() with mode "numeric", "double" or "integer", and an index
# (c(0, 1, 5)[x]: the codes), of the column or of a factor in its order (factor(x), as.factor(), droplevels(), addNA(),
# I(), relevel(), interaction()), also inside the first argument of relevel(). Rulings 3 and 8: such a column keeps the
# usual order in the whole formula, with a NOTE. A comparison, %in%, paste(), nchar(), grepl(), as.vector() of the text
# or an index by the text (as.character(x)) reads the text, not the order: no NOTE, and the key still applies to the
# column's other uses. Other functions that read the codes are not seen. The order rule applies to the columns that are
# text (or factors) in map, the samples used: a number has no levels (validate_formula() writes its NOTE), and a
# TRUE/FALSE column is TRUE and FALSE inside a function. Without map, to every column. A column that the formula uses
# only inside relevel() (own) is checked and named like the others, but keeps the usual order of its other levels, so
# that the model is the one fitted without the key. Returns list(refs, notes, own).
reference_in_formula <- function(pf, refs, map = NULL) {
  refs <- refs[names(refs) %in% pf$vars]
  if (!length(refs)) return(list(refs = refs, notes = character(), own = character()))
  grp <- unique(c(unlist(lapply(pf$bars, `[[`, "group_vars")), unlist(lapply(Filter(function(x) x$name == "strata", pf$specials), `[[`, "vars"))))
  refs <- refs[!names(refs) %in% setdiff(grp, own_columns(pf))]
  notes <- character(); coded <- character(); relevelled <- character(); outside <- character()
  levelled <- function(v) is.null(map) || !(is.numeric(map[[v]]) || is.logical(map[[v]]))
  arg_x <- function(e) {                                         # the argument x of a call: named x, else the first one not named
    a <- as.list(e)[-1]; nm <- names(a); if (is.null(nm)) nm <- rep("", length(a))
    i <- c(which(nm == "x"), which(!nzchar(nm)))[1]
    if (is.na(i)) NULL else a[[i]]
  }
  names2 <- function(x) if (is.null(names(x))) rep("", length(x)) else names(x)
  args_of <- function(fun, e) tryCatch(as.list(match.call(fun, e))[-1], error = function(err) NULL)   # a call's arguments by name
  in_order <- function(a) {                                      # the listed columns in whose level order the value of a is
    if (is.name(a)) return(intersect(as.character(a), names(refs)))
    if (!is.call(a)) return(character())
    g <- sub("^(base|stats)::", "", fml_head(a))
    if (is.na(g) || !g %in% c("(", "factor", "as.factor", "droplevels", "addNA", "I", "relevel", "interaction")) return(character())
    if (g == "interaction") return(unique(unlist(lapply(as.list(a)[-1][!nzchar(names2(as.list(a)[-1]))], in_order))))
    fa <- if (g == "factor") args_of(base::factor, a)
    if ("levels" %in% names(fa)) return(character())             # factor(x, levels = ...): the formula's order
    x <- if (!is.null(fa[["x"]])) fa[["x"]] else arg_x(a)
    if (is.null(x)) character() else in_order(x)
  }
  walk <- function(e, out = TRUE) {                              # out: a column met here is used outside relevel()
    if (is.name(e) && out) outside <<- c(outside, as.character(e))
    if (!is.call(e)) return(invisible(NULL))
    f <- sub("^(base|stats)::", "", fml_head(e))
    if (identical(f, "relevel") && length(e) > 1 && length(all.vars(e[[2]])) == 1 && all.vars(e[[2]]) %in% names(refs)) {
      relevelled <<- c(relevelled, all.vars(e[[2]]))             # its column is used inside relevel() only, but a function
      walk(e[[2]], out = FALSE)                                    # there that reads the order of its levels still counts
      lapply(as.list(e)[-(1:2)], function(a) if (!missing(a)) walk(a, out))
      return(invisible(NULL))
    }
    if (!is.na(f) && f %in% c("ordered", "as.ordered", "C") && length(e) > 1) {
      v <- all.vars(e[[2]])
      if (length(v) == 1 && v %in% names(refs)) {
        coded <<- c(coded, v)
        notes <<- c(notes, sprintf(if (f == "C") "# NOTE: %s gives %s its own contrasts, so this model keeps the usual order of its levels (README \"Model formulas\") rather than putting %s first, as config key reference_levels does elsewhere."
                                   else "# NOTE: %s treats the levels of %s as an order, so this model keeps their usual order (README \"Model formulas\") rather than putting %s first, as config key reference_levels does elsewhere.",
                                   fml_dep(e), fml_dep(as.name(v)), refs[[v]]))
      }
    }
    if (!is.na(f) && f %in% c("as.numeric", "as.double", "as.integer", "unclass", "xtfrm", "rank", "order", "sort", "levels", "factor", "ifelse", "as.vector", "[") && length(e) > 1) {
      a <- switch(f, factor = { fa <- args_of(base::factor, e); if ("labels" %in% names(fa) && !"levels" %in% names(fa)) list(fa[["x"]]) },   # labels in the order of the levels
                  ifelse = args_of(base::ifelse, e)[c("yes", "no")],   # ifelse() gives the codes of a factor; its test is read as TRUE/FALSE
                  as.vector = { av <- args_of(base::as.vector, e); if (is.character(av[["mode"]]) && any(av[["mode"]] %in% c("numeric", "double", "integer"))) list(av[["x"]]) },   # the codes; "any" and "character" give the text
                  "[" = { ix <- as.list(e)[-(1:2)]; ix[!names2(ix) %in% c("drop", "exact")] },   # a factor as an index is its codes (c(0, 1, 5)[x])
                  list(arg_x(e)))
      for (v in setdiff(Filter(levelled, unique(unlist(lapply(Filter(Negate(is.null), a), in_order)))), coded)) {   # one NOTE per column
        coded <<- c(coded, v)
        notes <<- c(notes, sprintf("# NOTE: %s depends on the order of the levels of %s, so this model keeps their usual order (README \"Model formulas\") rather than putting %s first, as config key reference_levels does elsewhere.",
                                   fml_dep(e), fml_dep(as.name(v)), refs[[v]]))
      }
    }
    lapply(as.list(e)[-1], function(a) if (!missing(a)) walk(a, out))
    invisible(NULL)
  }
  walk(str2lang(pf$rhs))
  refs <- refs[!names(refs) %in% coded]
  list(refs = refs, notes = unique(notes), own = setdiff(intersect(relevelled, names(refs)), outside))
}
# lme4's expansion of (x || g): (1 | g) + (0 + x | g), one bar per term of x (MaAsLin 3 cannot read ||)
expand_double_bars <- function(bars) unlist(lapply(bars, function(b) {
  if (!isTRUE(b$double)) return(list(b))
  tt <- fml_terms(b$lhs); labs <- attr(tt, "term.labels")
  one <- function(lhs, int) list(text = sprintf("(%s | %s)", lhs, b$group), lhs = lhs, group = b$group, double = FALSE, lhs_vars = all.vars(str2lang(lhs)),
                                 group_vars = b$group_vars, groups = b$groups, has_int = int, source = b$text)
  c(if (attr(tt, "intercept") == 1) list(one("1", TRUE)), lapply(labs, function(l) one(paste("0 +", l), FALSE)))
}), recursive = FALSE)

# Reads `rhs` for `consumer` and checks it on the samples of `map` (its first column, SampleID, holds their IDs).
# Returns list(rhs, fixed, intercept, removed, offsets, conditions, covariates, bars, specials, blocks_from, vars,
# constants, contrasts, notes, written, consumer, where; keep (logical over the rows of map: the complete cases of vars
# and extra), header ("# n = ..."), frame (the complete cases, text columns as factors, factors and TRUE/FALSE kept),
# mm (the model matrix of the fixed part, with its assign attribute; an empty fixed part gives the intercept column),
# terms (data frame: label, order, vars, class, involves_group, centrable), term_vars, formula, Z (the Condition()
# columns, without the intercept; NULL without Condition()), aliased (model-matrix columns that lm() leaves out),
# intercept_span (whether the columns span the intercept), centres). `extra`: more columns that must have a value.
# `refs`: config key reference_levels (reference_levels_arg()): a listed text column that the model uses gets that level
# first (reference_in_formula()); the result then also has references (column -> reference level of the listed columns
# whose levels the model takes with that level first) and NOTE lines that name it. `empty`: the IDs of the samples that
# the caller has left out because they have no reads (empty_samples()); the header names them.
validate_formula <- function(rhs, map, consumer, where, extra = character(), refs = character(), empty = character()) {
  pf <- parse_formula(rhs, colnames(map), consumer, where, map)
  stray <- stray_text(map, own_columns(pf)); pf$notes <- c(pf$notes, stray); done <- FALSE
  on.exit(if (!done) for (l in stray) message(sub("^# ", "", l)))   # often the reason why a check below stops
  extra <- extra[nzchar(extra)]
  absent <- setdiff(extra, colnames(map))
  if (length(absent)) fml_stop(where, sprintf("Column '%s' is not in the mapping file", paste(absent, collapse = "', '")))
  need <- unique(c(pf$vars, extra))
  keep <- if (length(need)) stats::complete.cases(map[, need, drop = FALSE]) else rep(TRUE, nrow(map))
  miss <- need[vapply(need, function(v) anyNA(map[[v]]), logical(1))]
  header <- paste("#", n_line(sum(keep), sum(!keep), miss, empty))
  if (sum(keep) < 3) {
    nm <- colSums(is.na(map[, need, drop = FALSE])); nm <- nm[nm > 0]
    fml_stop(where, sprintf("Only %d of the %d samples%s have a value in every column of the model (at least 3 are needed). Missing values: %s", sum(keep), nrow(map), if (length(empty)) " with reads" else "",
                            if (length(nm)) paste(sprintf("'%s' in %s", names(nm), ifelse(nm == nrow(map), sprintf("all %d samples", nrow(map)), nm)), collapse = ", ") else "none"))
  }
  frame <- map[keep, , drop = FALSE]
  if ("SampleID" %in% colnames(frame)) rownames(frame) <- frame$SampleID
  rif <- reference_in_formula(pf, refs, frame); refs <- rif$refs; pf$notes <- c(pf$notes, rif$notes)   # Task 11e: the listed columns the model
  for (v in names(refs))                                         # orders by the key; each level is a value in the samples used (ruling 4)
    reference_order(frame[[v]], v, refs, where, why = reference_left_out(map[[v]], refs[[v]], keep, map[, need, drop = FALSE]))
  ord <- refs[!names(refs) %in% rif$own]                         # a column only inside relevel() keeps the usual order (ruling 3)
  for (v in need) {                                              # C1: a factor keeps its levels; text becomes a factor. TRUE/FALSE stays
    x <- frame[[v]]                                              # logical, so that functions see TRUE and FALSE (as.numeric(): 1 and 0);
    if (is.character(x)) frame[[v]] <- factor(x, levels = reference_order(x, v, ord, where))   # model.matrix() codes a bare one as xTRUE, as a factor
  }
  env <- formula_env(); n <- nrow(frame)
  fx <- if (!pf$intercept) paste(if (nzchar(pf$fixed)) pf$fixed else "", "- 1") else if (nzchar(pf$fixed)) pf$fixed else "1"
  fml <- stats::as.formula(paste("~", fx), env = env); tt <- stats::terms(fml)
  vexpr <- as.list(attr(tt, "variables"))[-1]
  name_of <- function(ex) if (is.name(ex)) sprintf("Column '%s'", fml_dep(ex)) else sprintf("'%s' (column '%s')", fml_dep(ex), paste(all.vars(ex), collapse = "', '"))
  loose_hint <- function(ex) {                                   # R reads 'a + b > 4' as (a + b) > 4, and '!a + b' as !(a + b)
    if (!is.call(ex) || !is.name(ex[[1]]) || !as.character(ex[[1]]) %in% c("<", ">", "<=", ">=", "==", "!=", "!", "&", "&&")) return("")
    a <- ex[[2]]; if (!(fml_is_call(a, c("+", "-")) && length(a) == 3)) return("")
    eg <- if (length(ex) == 2) sprintf("I(%s%s) %s %s", as.character(ex[[1]]), fml_dep(a[[2]]), as.character(a[[1]]), fml_dep(a[[3]]))
          else sprintf("%s %s I(%s)", fml_dep(a[[2]]), as.character(a[[1]]), fml_dep(as.call(list(ex[[1]], a[[3]], ex[[3]]))))
    sprintf("; R reads all of '%s' as one term, because '%s' binds more loosely than + and -: write, e.g., %s", fml_dep(ex), as.character(ex[[1]]), eg)
  }
  relevel_hint <- function(ex) {                                 # relevel() of a TRUE/FALSE or numeric column: R says only "for (unordered) factors"
    if (!is.call(ex)) return("")
    if (fml_head(ex) %in% c("relevel", "stats::relevel")) {
      i <- 1 + match("x", names(as.list(ex))[-1], nomatch = 0)    # the argument x: named, or the first one not named
      if (i == 1) i <- 1 + which(!nzchar(names2(as.list(ex)[-1])))[1]
      a <- if (!is.na(i)) tryCatch(eval(ex[[i]], frame, env), error = function(e) NULL)
      if (is.logical(a) || is.numeric(a)) {
        fx <- ex; fx[[i]] <- call("factor", ex[[i]])
        return(sprintf("; %s, and relevel() needs a factor: write %s", if (is.logical(a)) sprintf("%s is TRUE/FALSE (fitted as a factor, but a function in the formula sees TRUE and FALSE)", fml_dep(ex[[i]]))
                       else sprintf("%s is numeric", fml_dep(ex[[i]])), fml_dep(fx)))
      }
    }
    for (a in as.list(ex)[-1]) { h <- relevel_hint(a); if (nzchar(h)) return(h) }   # relevel() inside another call
    ""
  }
  names2 <- function(x) if (is.null(names(x))) rep("", length(x)) else names(x)
  compute <- function(ex, label) {                               # a warning that leaves no value (e.g. '+' of two factors) is the error
    w <- character()
    x <- tryCatch(withCallingHandlers(eval(ex, frame, env), warning = function(m) { w <<- c(w, conditionMessage(m)); invokeRestart("muffleWarning") }),
                  error = function(e) fml_stop(where, sprintf("The term '%s' could not be computed: %s%s%s", label, conditionMessage(e), loose_hint(ex), relevel_hint(ex))))
    if (length(w) && length(x) && all(is.na(x))) fml_stop(where, sprintf("The term '%s' could not be computed: %s%s", label, w[1], loose_hint(ex)))
    x
  }
  check_value <- function(ex, label = fml_dep(ex), fixed_term = FALSE) {
    x <- compute(ex, label)
    if (NROW(x) != n) fml_stop(where, sprintf("The term '%s' gives %d value%s for the %d samples used; a term must give one value per sample", label, NROW(x), if (NROW(x) == 1) "" else "s", n))
    if (is.numeric(x) && any(!is.finite(x)))
      fml_stop(where, sprintf("%s is not a finite number for %d of the %d samples used", name_of(ex), sum(rowSums(!is.finite(as.matrix(x))) > 0), n))
    if (fixed_term && (is.factor(x) || is.character(x) || is.logical(x)) && length(unique(x)) < 2)
      fml_stop(where, sprintf("%s has only one level ('%s') among the %d samples used, so it cannot be a model term%s", name_of(ex), as.character(unique(x)), n, loose_hint(ex)))
    if (fixed_term && consumer == "alpha" && is.numeric(x) && NCOL(x) == 1 && length(unique(x)) < 2)
      fml_stop(where, sprintf("%s has the same value (%s) in all %d samples used, so its effect cannot be estimated", name_of(ex), format(x[1]), n))
    x
  }
  for (ex in vexpr) check_value(ex, fixed_term = TRUE)
  for (o in pf$offsets) check_value(str2lang(o)[[2]], o)
  for (b in pf$bars) for (ex in as.list(attr(fml_terms(b$lhs), "variables"))[-1]) check_value(ex, b$text, fixed_term = !is.numeric(compute(ex, b$text)))
  for (x in pf$specials) check_value(str2lang(x$inner), x$text)
  mf <- tryCatch(stats::model.frame(tt, data = frame, na.action = stats::na.pass), error = function(e) fml_stop(where, sprintf("The term '%s' could not be computed: %s", pf$fixed, conditionMessage(e))))
  mm <- tryCatch(stats::model.matrix(tt, mf), error = function(e) fml_stop(where, sprintf("The term '%s' could not be computed: %s", pf$fixed, conditionMessage(e))))
  references <- stats::setNames(character(), character())      # Task 11e, ruling 5: the outputs say which level is the reference
  for (v in names(refs)) {
    x <- frame[[v]]; r <- reference_value(x, refs[[v]]); vq <- fml_dep(as.name(v))
    uses <- Filter(function(i) v %in% all.vars(vexpr[[i]]), seq_along(vexpr))
    bare <- any(vapply(vexpr[uses], is.name, logical(1)))
    if (bare && is.logical(x) && r == "TRUE")
      fml_stop(where, sprintf("Column '%s' is TRUE/FALSE, and a TRUE/FALSE column used as it is gets FALSE as its reference level (functions in the formula see TRUE and FALSE), so the reference level TRUE that config key reference_levels names for it cannot apply here: write relevel(factor(%s), ref = \"TRUE\") instead of %s, or recode the column as text (e.g. no/yes)", v, vq, vq))
    if (is.numeric(x) && (!length(uses) || !all(vapply(uses, function(i) is.factor(mf[[i]]), logical(1)))))   # as it is, or in poly(), log() ...
      pf$notes <- c(pf$notes, sprintf("# NOTE: %s is a number in this model, so it has no reference level; config key reference_levels names %s for it, which applies where %s is a group: write relevel(factor(%s), ref = \"%s\") to fit it as groups here.", vq, r, vq, vq, r))
    first <- if (is.factor(x)) levels(droplevels(x))[1] else if (is.logical(x)) "FALSE" else NA
    agree <- (bare || v %in% unlist(lapply(pf$bars, `[[`, "lhs_vars"))) && identical(first, r)
    for (i in uses) if (!is.name(vexpr[[i]]) && is.factor(mf[[i]])) {   # a factor the formula makes: its levels win (ruling 3)
      if (length(all.vars(vexpr[[i]])) > 1) { agree <- TRUE; next }   # interaction(condition, smoking): from the key's order
      made <- levels(droplevels(mf[[i]]))[1]
      if (identical(made, r)) agree <- TRUE
      else pf$notes <- c(pf$notes, sprintf("# NOTE: %s puts %s first, and this model uses it; config key reference_levels names %s for %s.", fml_dep(vexpr[[i]]), made, r, vq))
    }
    if (agree) { references[v] <- r; pf$notes <- c(pf$notes, sprintf("# NOTE: the reference level of %s is %s (config key reference_levels).", vq, r)) }
  }
  labels <- attr(tt, "term.labels"); fac <- attr(tt, "factors")
  tv <- lapply(setNames(labels, labels), function(l) setdiff(unique(unlist(lapply(rownames(fac)[fac[, l] > 0], function(r) all.vars(str2lang(r))))), c(pf$constants, pf$contrasts)))
  cls <- vapply(seq_along(labels), function(j) {
    if (attr(tt, "order")[j] > 1) return("interaction")
    x <- mf[[which(fac[, labels[j]] > 0)[1]]]; cat_ <- is.factor(x) || is.logical(x) || is.character(x)
    if (is.name(str2lang(labels[j]))) (if (cat_) "factor" else "numeric") else if (cat_) "factor function" else "function"
  }, "")
  terms <- data.frame(label = labels, order = attr(tt, "order"), vars = vapply(tv, paste, "", collapse = ","), class = cls, stringsAsFactors = FALSE, row.names = NULL)
  gv <- unique(c(unlist(lapply(pf$bars, `[[`, "group_vars")), extra))   # C4: terms that use a grouping column
  terms$involves_group <- vapply(tv, function(t) any(t %in% gv), logical(1), USE.NAMES = FALSE)
  rk <- function(X) qr(X, tol = 1e-7)$rank
  qm <- qr(mm, tol = 1e-7); aliased <- colnames(mm)[qm$pivot[-seq_len(qm$rank)]]   # the columns lm() would leave out
  int_span <- pf$intercept || (ncol(mm) > 0 && rk(cbind(1, mm)) == rk(mm))
  if (consumer == "maaslin3") {
    for (x in pf$specials) if (x$name == "group" && is.numeric(compute(str2lang(x$inner), x$text)))
      fml_stop(where, sprintf("%s needs a categorical column (text, TRUE/FALSE or factor); '%s' is numeric. Write group(factor(%s)) to treat its values as levels", x$text, x$inner, x$inner))
    if (!pf$intercept && !int_span)
      fml_stop(where, sprintf("'%s' removes the intercept, and MaAsLin 3 cannot fit a model without one: every feature would come back 'rank deficient'. Remove '%s' from the formula",
                              paste(pf$removed, collapse = "' and '"), paste(pf$removed, collapse = "' and '")))
  }
  for (b in pf$bars) for (g in b$groups) for (ge in grouping_parts(g)) {   # each grouping: one label per sample
    if (fml_is_call(ge, c("+", "-")))
      fml_stop(where, sprintf("'%s' groups the samples by '%s', which is not a grouping; for a random effect of each, write %s", b$text, fml_dep(ge),
                              paste(sprintf("(%s | %s)", b$lhs, vapply(fml_split(ge), function(o) fml_dep(o$e), "")), collapse = " + ")))
    x <- compute(ge, b$text)
    if (NROW(x) != n || anyNA(x))
      fml_stop(where, sprintf("The grouping '%s' of the random effect '%s' gives %s for the %d samples used; a grouping must give one label per sample", fml_dep(ge), b$text,
                              if (NROW(x) != n) sprintf("%d value%s", NROW(x), if (NROW(x) == 1) "" else "s") else sprintf("no label for %d", sum(is.na(x))), n))
  }
  if (consumer %in% c("alpha", "maaslin3", "ancombc2_rand")) {     # duplicate random intercepts, by the groups they make, not by name
    rg <- random_groups(pf, frame)
    for (i in seq_along(rg)) for (j in seq_along(rg)) if (i < j && same_groups(rg[[i]]$codes, rg[[j]]$codes)) {
      a <- rg[[i]]; b <- rg[[j]]
      fml_stop(where, if (a$bar == b$bar && a$group == b$group) sprintf("'%s' is given twice, which splits the variance of %s between two random intercepts arbitrarily; keep one", a$bar, a$group)
               else if (a$bar == b$bar) sprintf("'%s' gives random intercepts to %s and %s, which group the samples alike, so their variance is split between them arbitrarily; write (1 | %s)", a$bar, a$group, b$group, a$group)
               else if (a$group == b$group) sprintf("'%s' and '%s' both give %s a random intercept, which splits its variance between them arbitrarily; keep one", a$bar, b$bar, a$group)
               else sprintf("'%s' and '%s' both give a random intercept to the same groups (%s and %s group the samples alike), which splits its variance between them arbitrarily; keep one", a$bar, b$bar, a$group, b$group))
    }
  }
  if (consumer %in% c("alpha", "maaslin3")) for (r in random_groups(pf, frame)) if (length(unique(r$codes)) < 2)
    fml_stop(where, sprintf("The random effect '%s' cannot be estimated: %s has only one level ('%s') among the %d samples used", r$bar, r$group, gsub("\r", ":", r$codes[1], fixed = TRUE), n))
  if (consumer %in% c("alpha", "maaslin3") && ncol(mm)) {           # a grouping that the fixed columns already span
    a <- attr(mm, "assign")
    for (r in random_groups(pf, frame)) {
      G <- stats::model.matrix(~ factor(r$codes) - 1)
      span <- function(cols) { X <- cbind(1, mm[, cols, drop = FALSE]); rk(cbind(X, G)) == rk(X) }
      if (span(rep(TRUE, ncol(mm)))) {
        need_t <- labels[vapply(seq_along(labels), function(t) !span(a != t), logical(1))]
        if (!length(need_t)) need_t <- labels
        fml_stop(where, sprintf("The random effect '%s' cannot be estimated: the fixed terms already hold every difference between the levels of %s (through %s). %s",
                                r$bar, r$group, paste(need_t, collapse = ", "),
                                if (r$group %in% c(need_t, unlist(tv[need_t]))) sprintf("Remove %s from the fixed terms, or remove the random effect", r$group) else "Remove the random effect"))
      }
    }
  }
  Z <- NULL
  if (length(pf$conditions)) {
    zt <- stats::terms(stats::as.formula(paste("~", paste(vapply(pf$conditions, function(z) fml_dep(str2lang(z)[[2]]), ""), collapse = " + ")), env = env))
    for (ex in as.list(attr(zt, "variables"))[-1]) check_value(ex, fixed_term = TRUE)
    Z <- stats::model.matrix(zt, stats::model.frame(zt, frame, na.action = stats::na.pass)); Z <- Z[, colnames(Z) != "(Intercept)", drop = FALSE]
  }
  if (!consumer %in% c("ancombc2_fix", "ancombc2_rand", "abc2_covariates")) {   # 11d's consumers: no residual df, and aliased columns
    p <- rk(cbind(if (pf$intercept || consumer %in% c("adonis2", "dbrda", "rda", "cca")) 1, mm, Z))
    if (p >= n) fml_stop(where, sprintf("The model has %d independent columns%s for the %d samples used, which leaves no residual degrees of freedom, so no term can be tested; remove terms or interactions",
                                        p, if (is.null(Z)) " (the intercept included)" else " (the intercept and the Condition() columns included)", n))
    if (length(aliased)) pf$notes <- c(pf$notes, aliased_columns_note(aliased))
  }
  out <- c(pf, list(keep = keep, header = header, frame = frame, mm = mm, terms = terms, term_vars = tv, formula = fml, Z = Z, aliased = aliased, intercept_span = int_span, references = references))
  cc <- centre_columns(out)
  terms$centrable <- terms$class == "numeric" & vapply(terms$label, function(l) all.vars(str2lang(l))[1] %in% names(cc$centres), logical(1), USE.NAMES = FALSE)
  out$terms <- terms; out$centres <- cc; done <- TRUE
  out
}

# C7: the numeric columns, used as they are in the fixed part, that can be centred at their mean without changing the
# model: never one in a random effect, and only while the columns of the model matrix keep their span (centring x moves
# the columns of x:f by mean(x) times those of f, which must be in the model; without an intercept, x itself moves by a
# constant), never one also used in an offset or inside a function (they would change too). Greedy in the order of the
# terms. Returns list(centres = named means, notes = NOTE lines for the others, why = slope|offset|inside|noint|span by name).
centre_columns <- function(v, vars = NULL) {
  bare <- vapply(v$terms$label[v$terms$class == "numeric"], function(l) all.vars(str2lang(l)), "", USE.NAMES = FALSE)
  inside <- unique(unlist(v$term_vars[v$terms$class %in% c("function", "factor function")]))
  inter <- v$terms$label[v$terms$class == "interaction"]
  inside <- unique(c(inside, unlist(lapply(inter, function(l) { f <- rownames(attr(fml_terms(l), "factors")); unlist(lapply(f[!vapply(f, function(x) is.name(str2lang(x)), logical(1))], function(x) all.vars(str2lang(x)))) }))))
  cand <- if (is.null(vars)) bare else intersect(vars, bare)
  slope <- unique(unlist(lapply(v$bars, `[[`, "lhs_vars")))
  offv <- unique(unlist(lapply(v$offsets, function(o) all.vars(str2lang(o)))))
  uses <- function(x) {                          # the terms that use x inside a function
    l <- v$terms$label[vapply(v$terms$label, function(l) { f <- rownames(attr(fml_terms(l), "factors"))
      any(vapply(f, function(y) !is.name(str2lang(y)) && x %in% all.vars(str2lang(y)), logical(1))) }, logical(1))]
    paste(l, collapse = ", ")
  }
  rk <- function(X) qr(X)$rank; X0 <- v$mm; r0 <- rk(X0); done <- character(); notes <- character(); why <- character()
  for (x in cand) {
    if (x %in% slope) {                          # centring x changes the fit of (0 + x | g) and (x || g), not of a correlated (x | g)
      bx <- Filter(function(b) x %in% b$lhs_vars, v$bars); unc <- Filter(function(b) !isTRUE(b$has_int) || isTRUE(b$double), bx)
      notes <- c(notes, if (length(unc)) sprintf("# NOTE: %s is not centred, because it is used in the random effect '%s', where centring changes the fit; its effects are at %s = 0.", x, unc[[1]]$text, x)
                        else sprintf("# NOTE: %s is not centred, because it is used in the random effect '%s' (random-slope columns are never centred); its effects are at %s = 0.", x, bx[[1]]$text, x))
      why[x] <- "slope"; next
    }
    if (x %in% offv) {
      o <- v$offsets[vapply(v$offsets, function(o) x %in% all.vars(str2lang(o)), logical(1))][1]
      notes <- c(notes, sprintf("# NOTE: %s is not centred, because it is used in %s, which centring would change; its effects are at %s = 0.", x, o, x))
      why[x] <- "offset"; next
    }
    if (x %in% inside) {
      notes <- c(notes, sprintf("# NOTE: %s is not centred, because it is also used in %s, which would change with it; its effects are at %s = 0.", x, uses(x), x))
      why[x] <- "inside"; next
    }
    f2 <- v$frame; for (y in c(done, x)) f2[[y]] <- f2[[y]] - mean(f2[[y]])
    X1 <- stats::model.matrix(stats::terms(v$formula), stats::model.frame(v$formula, f2, na.action = stats::na.pass))
    if (rk(X1) == r0 && rk(cbind(X0, X1)) == r0) { done <- c(done, x); next }
    with_x <- v$terms$label[vapply(v$term_vars, function(t) x %in% t, logical(1))]
    notes <- c(notes, if (!v$intercept) sprintf("# NOTE: %s is not centred: the formula has no intercept, so centring would change the fit.", x)
               else sprintf("# NOTE: %s is not centred, because centring it would change the model (the columns of %s would span a different space); its effects are at %s = 0.", x, paste(with_x, collapse = ", "), x))
    why[x] <- if (!v$intercept) "noint" else "span"
  }
  list(centres = vapply(setNames(done, done), function(x) mean(v$frame[[x]]), numeric(1)), notes = setNames(notes, names(why)), why = why)
}

# lme4's errors for random effects the data cannot support, with the config key
random_effect_errors <- function(expr, bars, where) tryCatch(expr, error = function(e) {
  m <- conditionMessage(e)
  if (grepl("number of levels of each grouping factor must be|number of observations \\(=[0-9]+\\) <= number of random effects|grouping factors must have > 1 sampled level", m))
    fml_stop(where, sprintf("The random effects '%s' need more samples per level of %s than the data have: %s", paste(vapply(bars, `[[`, "", "text"), collapse = " + "),
                            paste(unique(unlist(lapply(bars, `[[`, "groups"))), collapse = ", "), gsub("\\s+", " ", trimws(m))))
  stop(e)
})

# The grouping terms that get a random intercept, with the groups they make (a/b gives a and a:b)
random_groups <- function(pf, frame) {
  env <- formula_env(); out <- list()
  for (b in pf$bars) if (b$has_int) for (g in b$groups) {
    parts <- lapply(grouping_parts(g), function(x) as.character(eval(x, frame, env)))
    out[[length(out) + 1]] <- list(bar = b$text, group = g, codes = do.call(paste, c(parts, sep = "\r")))
  }
  out
}
# TRUE when two vectors group the samples alike (the same partition, whatever the labels)
same_groups <- function(a, b) { k <- length(unique(paste(a, b, sep = "\r"))); k == length(unique(a)) && k == length(unique(b)) }

# ---- the vegan consumers (Task 11d) ----------------------------------------------------------------------------------
# The fitted formula of a vegan model: the constraints and the conditions (blocks specials and intercept tokens left out)
vegan_rhs <- function(v) paste(c(if (nzchar(v$fixed)) v$fixed, v$conditions), collapse = " + ")
# R's term labels drop the brackets of a term such as (age > 50), so a formula rebuilt from the labels, as update() and
# vegan's adonis2 rebuild it, reads 'age > 50 + condition' as age > (50 + condition), and 'age > 50:condition' does not
# parse. vegan_terms() writes each term whose top call binds more loosely than ':' (a comparison, !, &, &&, |, || or a
# %op% other than %in%) as I((...)): the same column, under a label that survives the rebuild. It returns the constraints
# so written (rhs) and back(), which turns that text, in labels and column names, into R's label of the term as written
# (age > 50, age > 50TRUE).
vegan_terms <- function(rhs) {
  wrapped <- character()
  loose <- function(e) is.call(e) && is.name(e[[1]]) && { f <- as.character(e[[1]])
    f %in% c("<", ">", "<=", ">=", "==", "!=", "!", "&", "&&", "|", "||") || (grepl("^%.*%$", f) && f != "%in%") }
  wrap <- function(e) { w <- call("I", call("(", e)); wrapped[fml_dep(w)] <<- fml_dep(e); w }
  walk <- function(e) {
    if (loose(e)) return(wrap(e))                                            # a formula that is one such term
    if (fml_is_call(e, "(") && loose(e[[2]])) return(wrap(e[[2]]))
    if (fml_is_call(e, c("+", "-", "*", "/", ":", "^", "%in%", "("))) for (i in seq_along(e)[-1]) e[[i]] <- walk(e[[i]])   # the formula's operators
    e
  }
  out <- if (nzchar(rhs)) fml_dep(walk(str2lang(rhs))) else rhs
  list(rhs = out, back = function(x) { for (k in names(wrapped)) x <- gsub(k, wrapped[[k]], x, fixed = TRUE); x })
}
# The NOTE for an intercept token: vegan centres the response (and the constraints), so the model always has one
vegan_intercept_note <- function(v, lhs, adonis = FALSE) {
  if (v$intercept) return(character())
  sprintf("# NOTE: '%s' was removed: vegan centres the response, so the model always has an intercept%s; fitted as %s ~ %s.",
          paste(v$removed, collapse = "' and '"), if (adonis) ", and adonis2 (vegan 2.7-5) would drop the first column of a term in its place" else "",
          lhs, vegan_rhs(v))
}
# The blocks of a beta model whose formula has strata(g), Error(g) or cluster(g) (v$blocks_from): g, unless the model's
# own blocks name another column or none (an error). Returns list(blocks, key, text, notes); key "formula".
formula_blocks <- function(v, blocks, blocks_key, name, where) {
  if (!length(v$blocks_from)) return(list(blocks = blocks, key = blocks_key, text = blocks_text(blocks, blocks_key), notes = character()))
  g <- v$blocks_from[[1]]$column; sp <- v$blocks_from[[1]]$text
  own <- paste0("config key beta_models", if (nzchar(name)) paste0(" (model '", name, "')"), ": blocks")
  if (blocks_key == "beta_models" && nzchar(blocks) && blocks != g)
    fml_stop(where, sprintf("%s asks for blocks: %s, but the model's blocks are %s (%s); keep one blocks column", sp, g, blocks, own))
  if (blocks_key == "beta_models" && !nzchar(blocks))
    fml_stop(where, sprintf("%s asks for blocks: %s, but the model sets blocks: none (%s); keep one", sp, g, own))
  list(blocks = g, key = "formula", text = sprintf("%s (from %s in the formula)", g, sp),
       notes = if (blocks_key == "beta_blocks" && blocks != g) sprintf("# NOTE: %s in the formula is used instead of beta_blocks (%s).", sp, if (nzchar(blocks)) blocks else "none") else character())
}

# A partial model (Condition() in a vegan formula). vegan's permutation test of a partial model is wrong when a
# constraint column lies in the span of the conditions: vegan leaves the column out of the fit but still permutes it
# (research2 semantics E1f). Such columns (kept by the QR of the constraints alone, dropped by that of the conditions and
# constraints together) are left out here, by refitting with one matrix column per term (T1, T2, ...) that holds its
# other columns, and the conditions as one matrix ZZ. Condition() columns that add nothing to the others are left out of
# ZZ (anova.cca by terms stops on them). w: row weights (cca's row sums). Returns design_of()'s list with Z (the kept
# conditions), keep (the kept columns of X), dropped and empty (terms with no column left), zdropped, data (the refit's
# data frame), tlabels and cols (T<k> -> the term as written, and its columns), scope (by margin) and rhs.
partial_design <- function(rhs, map, Z, w = NULL) {
  d <- design_of(rhs, map); w <- if (is.null(w)) rep(1, nrow(map)) else w
  wc <- function(M) sweep(M, 2, colSums(M * w) / sum(w)) * sqrt(w)
  qz <- qr(wc(Z)); zk <- sort(qz$pivot[seq_len(qz$rank)]); zdropped <- colnames(Z)[setdiff(seq_len(ncol(Z)), zk)]; Z <- Z[, zk, drop = FALSE]
  kept <- function(M, zc) { q <- qr(wc(M)); k <- q$pivot[seq_len(q$rank)]; sort(k[k > zc] - zc) }
  drop <- setdiff(kept(d$X, 0), kept(cbind(Z, d$X), ncol(Z))); keep <- setdiff(seq_len(ncol(d$X)), drop)
  dat <- data.frame(row.names = rownames(map)); labs <- character(); cols <- list()
  for (t in seq_along(d$labels)) { j <- intersect(which(d$assign == t), keep); if (!length(j)) next
    nm <- paste0("T", t); dat[[nm]] <- d$X[, j, drop = FALSE]; labs[nm] <- d$labels[t]; cols[[nm]] <- colnames(d$X)[j] }
  dat$ZZ <- Z
  ds <- stats::drop.scope(stats::terms(stats::as.formula(paste("~", rhs))))
  c(d, list(Z = Z, keep = keep, dropped = colnames(d$X)[drop], empty = d$labels[setdiff(seq_along(d$labels), unique(d$assign[keep]))],
            zdropped = zdropped, data = dat, tlabels = labs, cols = cols, scope = names(labs)[labs %in% ds],
            rhs = paste(c(names(labs), "Condition(ZZ)"), collapse = " + ")))
}
partial_fit <- function(method, Y, pd) {
  f <- stats::as.formula(paste("Y ~", pd$rhs), env = list2env(list(Y = Y), parent = formula_env()))
  withCallingHandlers(switch(method, adonis2 = , dbrda = vegan::dbrda(f, data = pd$data), rda = vegan::rda(f, data = pd$data), cca = vegan::cca(f, data = pd$data)),
    message = function(m) {                       # vegan's note on aliased columns names T<k>: name the terms as written
      txt <- conditionMessage(m)
      for (nm in rev(names(pd$tlabels))) { for (cc in pd$cols[[nm]]) txt <- gsub(sprintf("'%s%s'", nm, cc), sprintf("'%s'", cc), txt, fixed = TRUE)
        txt <- gsub(sprintf("'%s'", nm), sprintf("'%s'", pd$tlabels[[nm]]), txt, fixed = TRUE) }
      message(txt, appendLF = FALSE); invokeRestart("muffleMessage")
    })
}
# vegan's row names of the refit (T<k> by terms and margin, T<k><column> by onedf, axes) as the terms and columns as written.
# columns: the rows are columns of the model (by onedf, and the arrows); that of a term with one column is T<k> too
partial_rows <- function(rows, pd, columns = FALSE) {
  out <- rows
  for (nm in names(pd$tlabels)) {
    cc <- pd$cols[[nm]]
    out[rows == nm] <- if (columns && length(cc) == 1) cc else pd$tlabels[[nm]]
    for (x in cc) out[rows == paste0(nm, x)] <- x
  }
  out
}
# The NOTE lines of a partial model: the conditions as fitted, the columns left out, and the terms left without a column
partial_notes <- function(pd, conds) {
  cl <- paste(conds, collapse = " + "); many <- function(x, a, b) if (length(x) > 1) a else b
  c(if (length(pd$zdropped)) sprintf("# NOTE: %s (in %s) %s nothing to the other Condition() columns, so %s left out of the conditions.",
                                     and_list(pd$zdropped), cl, many(pd$zdropped, "add", "adds"), many(pd$zdropped, "they were", "it was")),
    if (length(pd$dropped)) sprintf(paste("# NOTE: %s %s, given %s, a combination of the other columns of the model, so %s left out of the fit (vegan's test of a",
                                          "partial model is wrong with such columns)%s."), and_list(pd$dropped), many(pd$dropped, "are", "is"), cl, many(pd$dropped, "they were", "it was"),
                                    if (length(pd$empty)) sprintf("; %s %s no column left and %s not tested", and_list(pd$empty), many(pd$empty, "have", "has"), many(pd$empty, "are", "is")) else ""))
}
# adonis2 cannot fit Condition(): the partial model is fitted as a partial db-RDA (vegan::dbrda) on the same distances,
# laid out as adonis2's table (Df, SumOfSqs, R2, F, Pr(>F), rows by `by`, Residual, Total), with the F.perm attribute.
# Its sums of squares and F for each term equal adonis2's with the conditions entered first (research2 semantics E3).
# dbrda divides the dissimilarities by adjust = sqrt(n - 1) when the largest is 4 or more (Euclidean distances such as
# PhILR's and Aitchison's), which makes every inertia it reports a mean square: each sum of squares (the rows, the
# Residual, the Total and the conditions') is multiplied by adjust^2 to give adonis2's. R2, F and the p-values are ratios.
partial_adonis <- function(fit, pd, by, perms) {
  a <- if (is.null(by)) stats::anova(fit, permutations = perms) else if (by == "margin") stats::anova(fit, by = "margin", scope = pd$scope, permutations = perms)
       else stats::anova(fit, by = by, permutations = perms)
  s <- if (is.null(fit$adjust)) 1 else fit$adjust^2
  r <- rownames(a); tr <- r != "Residual"; tot <- s * fit$tot.chi; n <- nrow(pd$data)
  rows <- if (is.null(by)) "Model" else partial_rows(r[tr], pd, columns = by == "onedf")
  out <- data.frame(Df = c(a$Df[tr], a["Residual", "Df"], n - 1), SumOfSqs = c(s * a[tr, 2], s * a["Residual", 2], tot), check.names = FALSE)
  out$R2 <- out$SumOfSqs / tot; out$F <- c(a$F[tr], NA, NA); out[["Pr(>F)"]] <- c(a[["Pr(>F)"]][tr], NA, NA)
  rownames(out) <- c(rows, "Residual", "Total")
  structure(out, F.perm = attr(a, "F.perm"), condition = c(Df = if (is.null(fit$pCCA)) 0 else fit$pCCA$rank, SumOfSqs = if (is.null(fit$pCCA)) 0 else s * fit$pCCA$tot.chi))
}
# Permutations within blocks test a partial model validly only when they keep the span of the conditions: when every
# Condition() column is constant within the blocks, or the blocks lie in that span (Condition(subject_ID + age)).
# Otherwise vegan's test rejects far too often (research2 semantics S2: 0.27 to 0.31 at 0.05): the WARNING line, else NULL.
within_condition_line <- function(map, Z, b, blocks, conds) {
  if (is.null(b) || is.null(Z) || !ncol(Z)) return(NULL)
  varies <- !apply(Z, 2, function(z) all(tapply(z, b, function(y) max(y) - min(y) <= 1e-8 * max(1, abs(z)))))
  B <- stats::model.matrix(~ factor(b) - 1); rk <- function(X) qr(X)$rank
  if (!any(varies) || rk(cbind(1, Z, B)) == rk(cbind(1, Z))) return(NULL)
  sprintf(paste("# WARNING: the within-block p-values are NA: %s varies within the blocks of %s, and with permutations within blocks vegan's test of a partial",
                "model then rejects far too often when the blocks differ and a term is related to it within them. Add %s to Condition() to test within blocks."),
          paste(conds, collapse = " + "), blocks, blocks)
}
# The share of a term's variance that lies between the blocks: the one-way ANOVA estimate of the intraclass correlation,
# 0 when negative. x is a column, or the columns of a term (a factor, poly(), ns()): they are taken together, through an
# orthonormal basis of their span, whose between- and within-block sums of squares are pooled, so the share depends on the
# span only, not on the coding (reference level, contrasts, basis), and is the plain one-column share for one column. The
# pooled share is the mean of the squared canonical correlations of the span with the blocks, ANOVA-corrected as for one
# column: the part of a vegan F statistic's numerator (the projection on the span) that lies between the blocks.
between_share <- function(x, b) {
  x <- as.matrix(x); g <- factor(b); n <- nrow(x); k <- nlevels(g); ni <- tabulate(g)
  if (k < 2 || n <= k) return(0)
  q <- qr(scale(x, scale = FALSE)); r <- q$rank
  if (!r) return(0)
  w <- qr.Q(q)[, seq_len(r), drop = FALSE]                        # centred, orthonormal: total sum of squares r
  ssb <- sum(ni * (rowsum(w, g) / ni)^2); msb <- ssb / (r * (k - 1)); msw <- (r - ssb) / (r * (n - k))
  n0 <- (n - sum(ni^2) / n) / (k - 1); sb <- max(0, (msb - msw) / n0)
  if (sb + msw <= 0) 0 else sb / (sb + msw)
}
# The part of the columns X that a test uses when it adjusts for the columns A: an orthonormal basis of X residualised on
# the intercept and A, of the rank that X adds to them (NULL when it adds none). Its span is what the test projects on.
test_part <- function(X, A = NULL) {
  F <- cbind(rep(1, nrow(X)), A); r0 <- qr(F)$rank; q <- qr(cbind(F, X))$rank - r0
  if (q < 1) return(NULL)
  svd(qr.resid(qr(F), X), nu = q, nv = 0)$u
}
# Crosscheck item 18: a within-block main effect that also varies between the blocks, tested next to another within-block
# term, earlier or later in the formula: vegan's tests by terms, margin and onedf all divide by the residual of the full
# model, so the other term's effect, scrambled by permutations within blocks, inflates every permuted denominator, while the
# blocks' means, which those permutations keep, hold the between-block part of what the term's test projects on. Its test
# then rejects too often when the other term has an effect, the more so the larger that part. The share is taken of the
# part of the term that its test uses (test_part()): its columns given the Condition() columns and, by margin, every other
# column of the model; by terms, the columns of the terms before it; by onedf, each column on its own, given the columns
# before it (each column is a row of the table, with a verdict of its own). A term of several columns (a factor, poly(),
# ns()) counts the share of its columns taken together (between_share()), the same for every coding.
# Thresholds, for one column in blocks of 3 samples: NA and a WARNING from 0.5, a NOTE from 0.3 (research and
# verification of 2026-12-15, rejections at the 0.05 level: 0.01 to 0.06 below 0.3 (0.03 at 0.2), 0.09 to 0.13 from 0.3
# to 0.5, 0.26 to 0.32 at 0.7, 0.89 at 0.95). A term of q > 1 columns reaches the same error at a lower share, about as
# the cube root of q (simulations of terms of 2 to 6 columns: factors cut from a column or switching within subjects,
# poly() of degree 2, ns() of 3; revision 2, 2026-12-15), and so does a term in larger blocks, whose means keep more of
# it: the thresholds are divided by q^(1/3) and multiplied by (3 / m)^(2/3), m = sum(n_b^2) / n the mean size of the
# block a sample is in (blocks of 6: 0.63, of 4: 0.83, pairs: 1.31). Fix round 1 of 2026-12-15 replayed the stats
# review's simulations (30 cells, 45,874 data sets: 20 x 3, 20 subjects of 2 to 5 samples, 20 x 4 with a fifth of the
# samples missing, 10 x 6 and 30 x 2; 8 kinds of term; the term's within part also correlated 0.7 with the other term's;
# effect 3 of the other term, 199 permutations): rejections by margin of 0.00 to 0.04 without a line, 0.08 to 0.17 in the
# NOTE band and 0.44 to 0.80 at NA. In blocks of 6 and in pairs the NOTE band rejected 0.36 to 0.38 and 0.05 to 0.06 with
# fixed thresholds, 0.14 to 0.18 and 0.09 to 0.15 with the factor (3 / m)^(1/2), 0.11 to 0.12 and 0.12 to 0.17 with
# (3 / m)^(2/3), 0.05 to 0.07 and 0.20 to 0.29 with 3 / m. 28acf7c's shares of the term itself, not of what its test
# uses, gave up to 0.13 without a line and 0.59 in the NOTE band when the term's within part was correlated with the
# other term's. By onedf (a factor with a level held by whole subjects, or by whole subjects but for one sample of each,
# w first; 400 sets each, three simulations in blocks of 3 and three in blocks of 2 to 5) the columns rejected 0.00 to
# 0.04 without a line and 0.06 to 0.27 in the NOTE band (28acf7c, judging the rows by their term: up to 0.26 without a
# line). In beta_models.R a level held only by whole subjects makes its term NA before this (11c's check of levels held
# only by blocks with no other level). Nothing when the conditions hold the blocks. Returns list(na = the terms set to NA
# (by onedf, the columns), lines).
between_lines <- function(map, rhs, b, sch, by, blocks, tested, S = character(), Z = NULL, keep = NULL) {
  out <- list(na = character(), lines = character())
  if (is.null(b) || is.null(by) || by == "none") return(out)
  B <- stats::model.matrix(~ factor(b) - 1); rk <- function(X) qr(X)$rank
  if (!is.null(Z) && rk(cbind(1, Z, B)) == rk(cbind(1, Z))) return(out)
  d <- design_of(rhs, map, keep); W <- intersect(names(sch)[sch == "within"], tested); labs <- d$labels; X <- d$X
  ord <- attr(stats::terms(stats::as.formula(paste("~", rhs))), "order")
  if (!is.null(Z) && !ncol(Z)) Z <- NULL
  nb <- table(b); m <- sum(nb^2) / sum(nb)                            # the mean size of the block a sample is in
  size <- if (abs(m - 3) < 0.05) "" else if (length(unique(nb)) == 1) sprintf(" in blocks of %d samples", nb[[1]]) else sprintf(" in blocks of %.1f samples on average", m)
  tail_S <- if (length(S)) sprintf("; the subject-level terms (%s) could then no longer be tested", and_list(S)) else ""
  for (t in W) {
    i <- match(t, labs); j <- which(d$assign == i); others <- setdiff(W, t)
    if (ord[i] != 1 || !length(j) || !length(others)) next
    parts <- if (by == "onedf") lapply(j, function(cc) list(cols = cc, adj = seq_len(cc - 1)))
             else list(list(cols = j, adj = if (by == "margin") setdiff(seq_len(ncol(X)), j) else which(d$assign < i)))
    for (p in parts) {
      U <- test_part(X[, p$cols, drop = FALSE], cbind(Z, X[, p$adj, drop = FALSE])); if (is.null(U)) next
      q <- ncol(U); sh <- between_share(U, b); pc <- round(100 * sh); thr <- c(0.3, 0.5) / q^(1/3) * (3 / m)^(2/3)
      if (sh < thr[1]) next
      lab <- if (by == "onedf" && length(j) > 1) sprintf("%s (a column of %s)", colnames(X)[p$cols], t) else t
      adj <- unique(ifelse(d$assign[p$adj] == i, colnames(X)[p$adj], labs[d$assign[p$adj]]))
      adj <- c(if (!is.null(Z)) "the conditions", if (length(adj) > 6) sprintf("%d %s", length(adj), switch(by, margin = "other terms", terms = "terms before it", "columns before it")) else adj)
      of <- paste0(if (q > 1) sprintf("the variance of its %d columns taken together", q) else "its variance", if (length(adj)) paste(" after", and_list(adj)) else "")
      from <- function(k, what) if (q == 1 && !nzchar(size)) "" else
        sprintf("%s from %d%% for %s%s, from %d%% for one column in blocks of 3 samples", what, round(100 * thr[k]), if (q > 1) sprintf("a term of %d columns", q) else "one column", size, c(30, 50)[k])
      if (sh >= thr[2]) {
        out$na <- c(out$na, if (by == "onedf") colnames(X)[p$cols] else t)
        out$lines <- c(out$lines, sprintf(paste("# WARNING: %s has no p-value (NA): an estimated %d%% of %s lies between the blocks of %s%s, and next to another",
                                                "term that varies within blocks (%s) its test by %s with permutations within blocks rejects far too often when that term has an effect.",
                                                "Add Condition(%s) to the formula to test the part of %s that varies within blocks%s."), lab, pc, of, blocks,
                                          if (nzchar(f <- from(2, "NA"))) sprintf(" (%s)", f) else "", and_list(others), by, blocks, t, tail_S))
      } else {
        risk <- if (by == "onedf" && length(j) > 1) c("five", "0.06 to 0.27", "of the columns of factors tested by onedf") else c("three", "0.08 to 0.17", "with blocks of 2 to 6 samples")
        out$lines <- c(out$lines, sprintf(paste("# NOTE: %s varies between the blocks of %s as well as within them (an estimated %d%% of %s lies between blocks%s),",
                                                "so its within-block test by %s can reject up to about %s times as often as it should (%s at the 0.05 level in simulations %s)",
                                                "when another term that varies within blocks (%s) has a strong effect. Adding Condition(%s) to the formula tests only the",
                                                "part of %s that varies within blocks%s."), lab, blocks, pc, of, if (nzchar(f <- from(1, "this NOTE"))) paste0("; ", f) else "",
                                          by, risk[1], risk[2], risk[3], and_list(others), blocks, t, tail_S))
      }
    }
  }
  out
}
