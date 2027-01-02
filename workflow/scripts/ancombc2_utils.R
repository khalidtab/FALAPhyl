# ANCOM-BC2 module (Task 12): the helpers of ancombc2_fit.R, ancombc2_output.R and ancombc2_check.R.
# Sourced after model_utils.R (read_mapping) and ancombc2_formula.R (abc2_formula: the shared formula validator).
# ANCOMBC 2.16.0 (env ancombc2).
#
# What the module adds around ANCOMBC::ancombc2() (the README's section ANCOM-BC2 says why):
#   - every term of fix_formula is computed into a numeric column with a safe name (c1_, c2_, ...), the group into the
#     factor g1_ with levels L1_ (reference) ... Lk_, random-effect columns into b1_ (grouping) and r1_ (slopes), samples
#     into S1.., features into F1.., taxa into T1..; fix_formula reaches ancombc2() as "1 + c1_ + ... + g1_" (group last)
#   - rows are ordered so that ANCOMBC 2.16.0 does not stop on taxa that the random effects cannot fit
#   - coefficients that a taxon's non-zero samples cannot estimate are set to NA (pseudo = 0)
#   - the global test of a fixed-effects model gets upper-tail F columns next to the package's own
#   - every name in the output, and in ANCOM-BC2's messages, is translated back

suppressPackageStartupMessages(library(ggplot2))

ABC2M_RANKS <- c(kingdom = "k|d", phylum = "p", class = "c", order = "o", family = "f", genus = "g", species = "s")

abc2m_where <- function(name, key) sprintf("config key ancombc2 (analysis '%s'): %s", name, key)
# R cuts the text of a stop at 1,000 letters without the option, and what to do and the config key stand at its end
abc2m_stop <- function(name, key, ...) { options(warning.length = 8170); stop(paste0(..., " (", abc2m_where(name, key), ")."), call. = FALSE) }
abc2m_and <- function(x) if (length(x) <= 1) x else paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
abc2m_show <- function(x, n = 8) paste0(paste(utils::head(x, n), collapse = ", "), if (length(x) > n) sprintf(", ... (%d in all)", length(x)) else "")
# byte order for names (levels, coefficients): the same in every locale (R's radix sort stops on native non-ASCII text)
abc2m_bytes <- function(x) { b <- as.character(x); Encoding(b) <- "bytes"; b }
abc2m_bsort <- function(x) { x <- unique(as.character(x[!is.na(x)])); x[order(abc2m_bytes(x), method = "radix")] }

# ---- inputs ----------------------------------------------------------------------------------------------------------
# data/tsv/{sample}.tsv (features x samples; filter_biom writes it with a '#OTU ID' header)
abc2m_read_counts <- function(file) {
  l <- readLines(file, warn = FALSE)
  x <- utils::read.delim(text = l[!grepl("^# ", l)], quote = "", comment.char = "", check.names = FALSE, row.names = 1)
  m <- as.matrix(x)
  storage.mode(m) <- "numeric"
  m
}

# data/ancombc2/{sample}/taxonomy.tsv (ancombc2_taxonomy.py: "#OTU ID" and "taxonomy" columns; the older
# biom convert --to-tsv --header-key taxonomy layout, with the counts between them, reads too): feature ID -> taxonomy text, "" if none
abc2m_read_taxonomy <- function(file, features) {
  out <- stats::setNames(rep("", length(features)), features)
  if (!nzchar(file)) return(out)
  l <- readLines(file, warn = FALSE)
  x <- utils::read.delim(text = l[!grepl("^# ", l)], quote = "", comment.char = "", check.names = FALSE,
                         colClasses = "character")
  if (!"taxonomy" %in% colnames(x)) return(out)
  hit <- match(features, x[[1]])
  out[!is.na(hit)] <- x$taxonomy[hit[!is.na(hit)]]
  out[is.na(out) | out %in% c("None", "NA")] <- ""
  out
}

# Lineage of each taxonomy text down to `level` ("k__Bacteria; p__Firmicutes; ...; f__Lactobacillaceae"), or NA when it
# names nothing at that rank. Ranks are read from the k__/d__, p__, c__, o__, f__, g__, s__ prefixes.
abc2m_lineage <- function(text, level) {
  want <- names(ABC2M_RANKS)[seq_len(match(level, names(ABC2M_RANKS)))]
  vapply(text, function(t) {
    parts <- trimws(unlist(strsplit(t, "[;|]")))
    rank <- sub("^([A-Za-z])__.*$", "\\1", parts)
    rank[!grepl("^[A-Za-z]__", parts)] <- ""
    name <- sub("^[A-Za-z]__", "", parts)
    pick <- vapply(want, function(r) {
      i <- which(grepl(paste0("^(", ABC2M_RANKS[[r]], ")$"), tolower(rank)))
      if (length(i) && nzchar(name[i[1]])) parts[i[1]] else NA_character_
    }, "")
    if (is.na(pick[length(pick)])) NA_character_ else paste(pick[!is.na(pick)], collapse = "; ")
  }, "", USE.NAMES = FALSE)
}

# ---- names -----------------------------------------------------------------------------------------------------------
# Safe token -> name in the output, in one pass (a name in the output may itself look like a token). Coefficients are
# named as R names model-matrix columns (conditionB, age, conditionB:age, poly(age, 2)1); a pairwise column <a>_<b>
# (a minus b) keeps the package's layout.
abc2m_translate <- function(x, tokens) {
  if (!length(tokens) || !length(x)) return(x)
  keys <- names(tokens)[order(-nchar(names(tokens)))]
  pat <- paste0("(", paste(gsub("([][{}()+*^$|\\\\.?])", "\\\\\\1", keys), collapse = "|"), ")")
  m <- gregexpr(pat, x, perl = TRUE)
  regmatches(x, m) <- lapply(regmatches(x, m), function(z) unname(tokens[z]))
  x
}
# Whole names (samples, features, taxa): exact lookup
abc2m_lookup <- function(x, map) { i <- match(x, names(map)); ifelse(is.na(i), x, unname(map[i])) }

# The row of a validator result's terms that is the mapping-file column col on its own, or NA. R labels a column whose
# name has spaces or symbols with backticks (`smoking status`), so the label is parsed, not compared as text.
abc2m_term_of <- function(terms, col) {
  hit <- vapply(terms$label, function(l) { e <- tryCatch(str2lang(l), error = function(err) NULL); is.name(e) && identical(as.character(e), col) }, NA)
  if (any(hit)) which(hit)[1] else NA_integer_
}

# ---- the model -------------------------------------------------------------------------------------------------------
# The columns of a fixed-effects model matrix X that its samples cannot separate (ANCOMBC 2.16.0 stops on them with
# "Estimation failed for the following covariates"): a QR with the rank check's tolerance (1e-7, as lm and lme4) keeps
# the columns in the formula's order and pivots out each column that has one value on the samples or that the columns
# before it give. Returns "" when every column can be estimated, else the reasons, e.g. "smokingyes has one value in
# them; conditionC is a combination of the intercept, visit and conditionB" (in X's column names).
abc2m_aliased <- function(X) {
  q <- qr(X, tol = 1e-7, LAPACK = FALSE)
  if (q$rank == ncol(X)) return("")
  nm <- ifelse(colnames(X) == "(Intercept)", "the intercept", colnames(X))
  kept <- sort(q$pivot[seq_len(q$rank)])
  why <- vapply(sort(q$pivot[-seq_len(q$rank)]), function(j) {
    x <- X[, j]
    if (diff(range(x)) == 0) return(paste(nm[j], "has one value in them"))
    before <- kept[kept < j]
    b <- qr.coef(qr(X[, before, drop = FALSE], tol = 1e-7, LAPACK = FALSE), x)
    b[is.na(b)] <- 0
    by <- nm[before][abs(b) > 1e-8 * max(abs(b))]
    if (length(by) > 12) by <- c(by[1:12], paste(length(by) - 12, "more"))
    paste(nm[j], if (length(by) == 1) "is a multiple of" else "is a combination of", abc2m_and(by))
  }, "")
  paste(why, collapse = "; ")
}

# Parses the analysis' formulas and data into what ancombc2() gets. counts: features x samples (sample IDs as column
# names); map: read_mapping(); tax: taxonomy text per feature (abc2m_read_taxonomy); s: the analysis settings (the rule's
# JSON); refs: config key reference_levels for the analysis' columns (reference_levels_arg()). Returns a list with data,
# aggregate_data, meta_data, the formula strings, the names and the notes.
abc2m_prepare <- function(counts, map, tax, s, refs = character()) {
  name <- s$name
  notes <- character()
  note <- function(...) notes <<- c(notes, paste0(...))
  ids <- colnames(counts)
  if (!length(ids)) stop("No sample of the feature table is in the mapping file (the biom file's sample IDs and the mapping file's ",
                         "SampleID column have none in common), so analysis '", name, "' has no samples.", call. = FALSE)
  unknown <- setdiff(ids, map$SampleID)
  if (length(unknown)) stop("Samples of the feature table are not in the mapping file: ", abc2m_show(unknown), call. = FALSE)
  map <- map[match(ids, map$SampleID), , drop = FALSE]
  rownames(map) <- map$SampleID
  n0 <- nrow(map)
  group <- s$group
  lv <- NULL
  # The group is a factor before the validator sees it, so it is ordered here: levels as given; else README "Model
  # formulas" order with config key reference_levels' level first (Task 11e). The validator gets the other columns' keys.
  vrefs <- refs[names(refs) != group]
  ref_from <- ""
  if (nzchar(group)) {
    if (!group %in% colnames(map)) abc2m_stop(name, "group", "Column '", group, "' is not in the mapping file")
    g <- map[[group]]
    keyed <- group %in% names(refs)
    if (length(s$levels)) {
      lv <- vapply(s$levels, as.character, "")
      absent <- setdiff(lv, as.character(g))
      if (length(absent)) {
        n <- if (is.numeric(g)) suppressWarnings(as.numeric(absent)) else NA       # 010 and 1.0 are the numbers 10 and 1 there
        same <- !is.na(n) & n %in% g
        abc2m_stop(name, "levels", "level(s) ", abc2m_and(paste0("'", absent, "'")), " of ", group,
                   " are not in the mapping file (its values: ", abc2m_show(formula_levels(g)), ")",
                   if (any(same)) paste0(". The column is read as numbers, so write ", abc2m_and(paste0(n[same], " for '", absent[same], "'"))))
      }
      if (keyed && !identical(reference_value(g, refs[[group]]), lv[1]))
        note(sprintf("NOTE: levels (config key ancombc2 (analysis '%s')) puts %s first, and this analysis uses it; config key reference_levels names %s for %s.",
                     name, lv[1], refs[[group]], group))
      ref_from <- "levels"
      out <- !is.na(g) & !as.character(g) %in% lv
      if (any(out)) {
        note(sprintf("NOTE: %d sample(s) with %s not in levels (%s) are left out: %s.", sum(out), group, paste(lv, collapse = ", "), abc2m_show(ids[out])))
        map <- map[!out, , drop = FALSE]
      }
    } else {
      if (is.numeric(g)) abc2m_stop(name, "group", "group ", group, " is numeric; ANCOM-BC2 compares the levels of a categorical column. List its values under levels (e.g. levels: [", paste(utils::head(sort(unique(g)), 3), collapse = ", "), "]) to compare them as categories")
      lv <- reference_order(g, group, refs, abc2m_where(name, "group"), within = sprintf("the %d samples of analysis '%s'", sum(!is.na(g)), name))
      if (keyed) note(sprintf("NOTE: the reference level of %s is %s (config key reference_levels).", group, lv[1]))
      ref_from <- if (keyed) "reference_levels" else "order"
    }
    map[[group]] <- factor(as.character(map[[group]]), levels = lv)
  }
  one_level <- function(m) {       # before each validator call, which would otherwise refuse the one-level group itself
    if (!nzchar(group)) return(invisible())
    left <- levels(droplevels(m[[group]]))
    if (length(left) < 2) abc2m_stop(name, "group", "group ", group, " has ", length(left), if (length(left) == 1) " level" else " levels", " left",
                                     if (length(left)) paste0(" (", paste(left, collapse = ", "), ")"), "; ANCOM-BC2 needs 2 or more")
  }
  x <- counts[, rownames(map), drop = FALSE]
  zero_lib <- colSums(x) == 0
  if (any(zero_lib)) {
    note(sprintf("NOTE: %d sample(s) with no reads are left out: %s.", sum(zero_lib), abc2m_show(colnames(x)[zero_lib])))
    map <- map[!zero_lib, , drop = FALSE]
    x <- x[, !zero_lib, drop = FALSE]
  }
  one_level(map)
  # formulas: the shared validator through abc2_formula() (ancombc2_formula.R), then the ANCOM-BC2 checks
  wf <- abc2m_where(name, "fix_formula")
  wr <- abc2m_where(name, "rand_formula")
  v1 <- abc2_formula(s$fix_formula, map, "ancombc2_fix", wf, refs = vrefs)
  r1 <- if (nzchar(s$rand_formula)) abc2_formula(s$rand_formula, map, "ancombc2_rand", wr, refs = vrefs) else NULL
  for (l in unique(c(v1$notes, if (!is.null(r1)) r1$notes))) note(l)       # the validator's NOTE lines (e.g. a term it rewrote)
  if (length(v1$bars)) abc2m_stop(name, "fix_formula", "'", v1$bars[[1]]$text, "' is a random effect; put random effects in rand_formula, e.g. rand_formula: \"", v1$bars[[1]]$text, "\"")
  if (length(v1$offsets)) abc2m_stop(name, "fix_formula", v1$offsets[1], " cannot be used: ANCOM-BC2 has no offset (its sampling fractions already adjust for library size)")
  if (!v1$intercept) abc2m_stop(name, "fix_formula", abc2_removed(v1), " the intercept, which ANCOM-BC2's bias correction needs; remove ", if (length(v1$removed) > 1) "them" else "it")
  if (!nzchar(v1$fixed) || !length(v1$terms$label)) abc2m_stop(name, "fix_formula", "fix_formula has no term to test")
  if (!is.null(r1)) {
    if (nzchar(r1$fixed) || length(r1$offsets) || !length(r1$bars))
      abc2m_stop(name, "rand_formula", "rand_formula takes only random-effect terms in parentheses, e.g. \"(1 | subject_ID)\" or \"(1 + visit | subject_ID)\"; fixed terms go in fix_formula")
  }
  if (nzchar(group)) {
    if (is.na(abc2m_term_of(v1$terms, group)))
      abc2m_stop(name, "group", "group ", group, " must be a term of its own in fix_formula (", s$fix_formula, "), e.g. fix_formula: \"", s$fix_formula, " + ",
                 deparse(as.name(group), backtick = TRUE), "\"")
    if (!is.null(r1) && group %in% unlist(lapply(r1$bars, `[[`, "group_vars")))
      abc2m_stop(name, "group", "group ", group, " is a grouping factor of rand_formula; ANCOM-BC2 compares the levels of a fixed effect")
  }
  keep <- v1$keep & (if (is.null(r1)) TRUE else r1$keep)
  if (any(!keep)) {
    miss <- unique(c(v1$vars, if (!is.null(r1)) r1$vars))
    miss <- miss[vapply(miss, function(v) any(is.na(map[[v]])), logical(1))]
    note(sprintf("NOTE: %d sample(s) with a missing value in %s are left out: %s.", sum(!keep), paste(miss, collapse = ", "), abc2m_show(rownames(map)[!keep])))
  }
  before <- map[, unique(c(group[nzchar(group)], v1$vars, if (!is.null(r1)) r1$vars)), drop = FALSE]
  map <- map[keep, , drop = FALSE]
  x <- x[, keep, drop = FALSE]
  one_level(map)
  # a reference that levels or reference_levels names must keep a sample; droplevels() would otherwise make the next
  # level the reference without a word
  if (ref_from == "reference_levels")
    reference_order(map[[group]], group, stats::setNames(lv[1], group), abc2m_where(name, "group"), within = sprintf("the %d samples analysed", nrow(map)),
                    why = reference_left_out(before[[group]], lv[1], keep, before))
  if (ref_from == "levels" && !lv[1] %in% as.character(map[[group]]))
    abc2m_stop(name, "levels", "the reference level '", lv[1], "' of ", group, " (the first of levels) has no sample among the ", nrow(map), " samples analysed",
               reference_left_out(before[[group]], lv[1], keep, before), "; list another level first")
  if (nzchar(group)) map[[group]] <- droplevels(map[[group]])
  v <- abc2_formula(s$fix_formula, map, "ancombc2_fix", wf, refs = vrefs)       # the matrix on the samples analysed
  mm <- v$mm
  al <- abc2m_aliased(mm)
  if (nzchar(al)) abc2m_stop(name, "fix_formula", "fix_formula cannot be estimated on the ", nrow(mm), " samples analysed: ", al,
                             ". ANCOM-BC2 needs every column of fix_formula to be separable from the others; leave out the term or the samples that cause this")
  assign <- attr(mm, "assign")
  labs <- v$terms$label
  # group main-effect columns; the other columns (but the intercept) become c1_, c2_, ...
  gi <- if (nzchar(group)) which(assign == abc2m_term_of(v$terms, group)) else integer()
  ci <- setdiff(which(assign > 0), gi)
  c_names <- if (length(ci)) paste0("c", seq_along(ci), "_") else character()
  tokens <- stats::setNames(colnames(mm)[ci], c_names)
  meta <- data.frame(sid_ = paste0("S", seq_len(nrow(map))), row.names = paste0("S", seq_len(nrow(map))), check.names = FALSE)
  meta[["1"]] <- 1
  for (j in seq_along(ci)) meta[[c_names[j]]] <- as.numeric(mm[, ci[j]])
  k <- 0
  if (nzchar(group)) {
    lv <- levels(map[[group]])
    k <- length(lv)
    tests <- c("global", "pairwise", "dunnet", "trend")[c(s$global, s$pairwise, s$dunnet, s$trend)]
    if (k < 3 && length(tests)) abc2m_stop(name, "group", "the ", abc2m_and(tests), " test", if (length(tests) > 1) "s need" else " needs", " 3 or more levels of ", group, "; it has ", k, " (", paste(lv, collapse = ", "), ")")
    small <- table(map[[group]])
    small <- small[small < 2]
    if (length(small)) abc2m_stop(name, "group", "level(s) ", abc2m_and(paste0("'", names(small), "' (", small, ")")), " of ", group, " have fewer than 2 samples after samples were left out (see the NOTE lines); ANCOM-BC2 needs at least 2 per level")
    lcodes <- paste0("L", seq_len(k), "_")
    meta$g1_ <- factor(lcodes[as.integer(map[[group]])], levels = lcodes)
    gcols <- colnames(mm)[gi]
    if (length(gcols) != k - 1) abc2m_stop(name, "group", "group ", group, " gives ", length(gcols), " model-matrix columns for ", k, " levels")
    tokens <- c(tokens, stats::setNames(paste0(group, lv[-1]), paste0("g1_", lcodes[-1])))
  }
  # random effects: grouping columns b1_.., slope variables r1_.., the bars re-written in parentheses
  rand <- ""
  if (!is.null(r1)) {
    gv <- unique(unlist(lapply(r1$bars, `[[`, "group_vars")))
    sv <- setdiff(unique(unlist(lapply(r1$bars, `[[`, "lhs_vars"))), gv)
    rn <- c(stats::setNames(paste0("b", seq_along(gv), "_"), gv), if (length(sv)) stats::setNames(paste0("r", seq_along(sv), "_"), sv))
    for (g0 in gv) meta[[rn[[g0]]]] <- factor(as.character(map[[g0]]), levels = abc2m_bsort(map[[g0]]))
    for (s0 in sv) meta[[rn[[s0]]]] <- if (is.character(map[[s0]])) factor(map[[s0]], levels = reference_order(map[[s0]], s0, r1$references, wr, within = sprintf("the %d samples analysed", nrow(map)))) else map[[s0]]
    rename <- function(e) {
      if (is.name(e) && as.character(e) %in% names(rn)) return(as.name(rn[[as.character(e)]]))
      if (is.call(e)) for (i in seq_along(e)[-1]) if (!is.null(e[[i]])) e[[i]] <- rename(e[[i]])
      e
    }
    # each bar from its text, which is R code (backticks around names with spaces or symbols), in the safe names
    bar_of <- function(b) {
      e <- str2lang(b$text)
      if (!(is.call(e) && identical(e[[1]], as.name("(")))) e <- call("(", e)
      if (identical(e[[2]][[1]], as.name("||")) && identical(e[[2]][[2]], 1)) {     # lme4 2.0.1 cannot expand (1 || g)
        e[[2]][[1]] <- as.name("|")
        note(sprintf("NOTE: rand_formula: %s has only an intercept, so it is the same model as %s, which is what ancombc2() gets (lme4 2.0.1 cannot expand an intercept-only ||).",
                     b$text, paste(deparse(e, width.cutoff = 500L, backtick = TRUE), collapse = "")))
      }
      paste(deparse(rename(e), width.cutoff = 500L), collapse = "")
    }
    bars <- vapply(r1$bars, bar_of, "")
    rand <- paste(bars, collapse = " + ")
    for (g0 in gv) {
      nl <- nlevels(meta[[rn[[g0]]]])
      if (nl < 2) abc2m_stop(name, "rand_formula", "the grouping column ", g0, " has ", nl, " level in the samples analysed; a random effect needs 2 or more")
    }
    tokens <- c(tokens, stats::setNames(names(rn), unname(rn)))
  }
  fix <- paste(c("1", c_names, if (nzchar(group)) "g1_"), collapse = " + ")
  # features and taxa
  feats <- rownames(x)
  allzero <- rowSums(x) == 0
  not_tested <- data.frame(taxon = character(), coefficient = character(), reason = character(), stringsAsFactors = FALSE)
  if (any(allzero)) {
    note(sprintf("NOTE: %d feature(s) with no reads in the samples analysed are left out.", sum(allzero)))
  }
  x <- x[!allzero, , drop = FALSE]
  feats <- feats[!allzero]
  fsafe <- paste0("F", seq_len(nrow(x)))
  dimnames(x) <- list(fsafe, rownames(meta))
  agg <- NULL
  taxa <- feats
  tsafe <- fsafe
  if (s$tax_level != "feature") {
    text <- tax[feats]
    text[!nzchar(text)] <- feats[!nzchar(text)]      # no biom taxonomy: the feature ID itself
    lin <- abc2m_lineage(text, s$tax_level)
    if (all(is.na(lin))) abc2m_stop(name, "tax_level", "no feature has a ", s$tax_level, " name (looked in the biom file's taxonomy and in the feature IDs, for prefixes such as ", substr(ABC2M_RANKS[[s$tax_level]], 1, 1), "__)")
    if (any(is.na(lin))) note(sprintf("NOTE: %d of %d features have no %s name; they are summed into the taxon 'Unassigned'.", sum(is.na(lin)), length(lin), s$tax_level))
    lin[is.na(lin)] <- "Unassigned"
    taxa <- unique(lin)
    tsafe <- paste0("T", seq_along(taxa))
    agg <- rowsum(x, tsafe[match(lin, taxa)], reorder = FALSE)
    agg <- agg[tsafe, colnames(x), drop = FALSE]       # same column order as data (ancombc2() assumes it)
  }
  names_map <- c(stats::setNames(taxa, tsafe), stats::setNames(feats, fsafe), stats::setNames(rownames(map), rownames(meta)))
  list(name = name, data = x, aggregate_data = agg, meta = meta, fix = fix, rand = rand, group = group, levels = lv,
       k = k, tokens = tokens, names_map = names_map, c_names = c_names, c_labels = colnames(mm)[ci], mm_terms = v$terms, assign = assign[ci],
       header = sprintf("# n = %d of %d samples", nrow(meta), n0), notes = c(notes, abc2m_interaction_notes(v, map, group, vrefs)), ref_from = ref_from,
       samples = rownames(map), features = feats, taxa = taxa, tsafe = tsafe, fsafe = fsafe, map = map,
       not_tested = not_tested, rand_vars = if (is.null(r1)) character() else r1$vars,
       block = if (is.null(r1)) "" else utils::tail(r1$bars[[1]]$group_vars, 1))
}

# NOTE lines for interactions. Each part of an interaction term (the parts joined by ':') is judged by the values it
# takes on the samples analysed (map: those samples):
#   - a numeric column whose mean is not 0: the main effects of the other parts, and the group's tests when the group is
#     a part, are effects at that column = 0; the NOTE gives the centred spelling scale(x, scale = FALSE)
#   - a numeric function or basis term whose columns do not all have mean 0 (log(age), ns(age, 3); scale(x, scale =
#     FALSE) and poly() are centred and get no NOTE): the same, at that term = 0, with no advice
#   - a categorical part interacting with the group: the group's main effects and tests compare its levels at the
#     part's reference level
abc2m_interaction_notes <- function(v, map, group, vrefs = character()) {
  tt <- v$terms
  out <- character()
  env <- new.env(parent = asNamespace("splines"))
  parts <- function(e) if (is.call(e) && identical(e[[1]], as.name(":"))) c(parts(e[[2]]), parts(e[[3]])) else list(e)
  for (i in which(tt$order > 1)) {
    ps <- parts(str2lang(tt$label[i]))
    txt <- vapply(ps, function(e) paste(deparse(e), collapse = ""), "")
    with_group <- nzchar(group) && group %in% txt
    tests <- if (with_group) ", and the global, pairwise, Dunnett and trend tests of the group," else ""
    for (j in seq_along(ps)) {
      if (with_group && txt[j] == group) next
      x <- tryCatch(eval(ps[[j]], map, env), error = function(err) NULL)
      if (is.null(x)) next
      if (is.factor(x) || is.character(x) || is.logical(x)) {
        if (!with_group) next
        lv <- if (is.factor(x)) levels(droplevels(x)) else reference_order(x, txt[j], vrefs, absent = "skip")   # the validator's order
        k <- match(txt[j], tt$label)            # the reference is the level without a column of the part's main effect
        ref <- if (!is.na(k)) setdiff(lv, substring(colnames(v$mm)[attr(v$mm, "assign") == k], nchar(txt[j]) + 1)) else character()
        if (length(ref) != 1) ref <- lv[1]
        out <- c(out, sprintf("NOTE: %s interacts with the group in %s, so the group's main effects and its global, pairwise, Dunnett and trend tests compare the levels of %s at %s = %s (the reference level of %s).",
                              txt[j], tt$label[i], group, txt[j], ref, txt[j]))
        next
      }
      x <- as.matrix(x)
      if (!is.numeric(x)) next
      m <- colMeans(x, na.rm = TRUE)
      if (all(abs(m) <= 1e-8 * pmax(1, apply(x, 2, stats::sd, na.rm = TRUE)))) next      # centred
      out <- c(out, if (is.name(ps[[j]]))
        sprintf("NOTE: %s is numeric and enters the interaction %s uncentred, so the main effects of the other variables in it%s are effects at %s = 0 (write scale(%s, scale = FALSE) to have them at its mean, %s).",
                txt[j], tt$label[i], tests, txt[j], txt[j], format(signif(m, 4)))
      else sprintf("NOTE: %s enters the interaction %s and is not centred, so the main effects of the other variables in it%s are effects %s.",
                   txt[j], tt$label[i], tests, if (ncol(x) > 1) sprintf("where every column of %s is 0", txt[j]) else sprintf("at %s = 0", txt[j])))
    }
  }
  unique(out)
}

# ---- rows that ancombc2() keeps, and their order under rand_formula -----------------------------------------------------
# The package's filters (ANCOMBC 2.16.0 ancombc_prep.R .data_core and ancombc2.R): taxa with prevalence (over all samples)
# below prv_cut are dropped, then samples whose reads in the kept features are below lib_cut; at tax_level the taxa with
# structural zeros are dropped too.
abc2m_kept <- function(p, s) {
  prev <- function(m) rowSums(m != 0) / ncol(m)
  f_keep <- prev(p$data) >= s$prv_cut
  samp <- colSums(p$data[f_keep, , drop = FALSE]) >= s$lib_cut
  tab <- if (is.null(p$aggregate_data)) p$data else p$aggregate_data
  sz <- rep(FALSE, nrow(tab))
  if (isTRUE(s$struc_zero)) {
    z <- ANCOMBC:::.get_struc_zero(data = tab, meta_data = p$meta, group = "g1_", neg_lb = isTRUE(s$neg_lb))
    sz <- apply(z[, -1, drop = FALSE], 1, any)
  }
  t_keep <- !sz & prev(tab) >= s$prv_cut
  list(features = f_keep, taxa = t_keep, samples = samp, struc = sz)
}

# Can lme4 set up y ~ fix + rand on the samples where a row is non-zero? One answer per distinct pattern.
abc2m_fittable <- function(m, meta, fix, rand, ctrl, samples) {
  pat <- apply(m[, samples, drop = FALSE] != 0, 1, function(z) paste(as.integer(z), collapse = ""))
  up <- unique(pat)
  why <- stats::setNames(rep("", length(up)), up)
  for (u in up) {
    use <- samples[as.logical(as.integer(strsplit(u, "")[[1]]))]
    d <- meta[use, , drop = FALSE]
    d$y <- numeric(nrow(d))      # no sample at all when the row's reads are all in samples that lib_cut leaves out
    e <- tryCatch({ lme4::lFormula(stats::as.formula(paste("y ~", fix, "+", rand)), data = d, control = ctrl); "" },
                  error = function(err) conditionMessage(err))
    why[[u]] <- e
  }
  list(pattern = pat, why = unname(why[pat]))
}

# Row order for ancombc2() under rand_formula with pseudo = 0 (zeros are missing values): the most prevalent fittable row
# first (the package's trial fit uses row 1), then the rows lme4 cannot fit, then the other fittable rows by
# prevalence, so that the last new pattern of missing values is a fittable one (ANCOMBC 2.16.0 otherwise stops with
# "subscript out of bounds"). Rows the package drops anyway go last. When no order works, the rows that cannot be
# fitted are dropped (returned in `drop`). When no row can be fitted, none is lme4's message for the most prevalent row.
abc2m_order <- function(m, keep_rows, meta, fix, rand, ctrl, samples) {
  idx <- which(keep_rows)
  rest <- which(!keep_rows)
  if (!length(idx)) return(list(order = seq_len(nrow(m)), drop = integer(), why = character()))
  f <- abc2m_fittable(m[idx, , drop = FALSE], meta, fix, rand, ctrl, samples)
  ok <- !nzchar(f$why)
  prev <- rowSums(m[idx, samples, drop = FALSE] != 0)
  if (!any(ok)) return(list(order = seq_len(nrow(m)), drop = idx, why = stats::setNames(f$why, rownames(m)[idx]), none = f$why[which.max(prev)]))
  by_prev <- order(-prev, idx)
  fit_rows <- by_prev[ok[by_prev]]
  first <- fit_rows[1]
  bad <- by_prev[!ok[by_prev]]
  later <- fit_rows[-1]
  drop <- integer()
  if (length(bad) && !any(f$pattern[later] != f$pattern[first])) {
    drop <- idx[bad]          # every other fittable row repeats the first row's pattern: no order works
    bad <- integer()
  }
  list(order = c(idx[c(first, bad, later)], rest), drop = drop,
       why = stats::setNames(f$why[!ok], rownames(m)[idx][!ok]))
}

# ---- the fit -----------------------------------------------------------------------------------------------------------
abc2m_trend_control <- function(s, k) {
  cs <- s$trend_control$contrasts
  if (!isTRUE(s$trend) || !length(cs)) return(list(contrast = NULL, node = NULL, B = s$trend_control$B))
  m <- k - 1
  inc <- diag(m); if (m > 1) for (i in 2:m) inc[i, i - 1] <- -1
  mats <- list(); nodes <- list()
  for (nm in names(cs)) {
    c0 <- cs[[nm]]
    if (identical(c0, "increasing")) { M <- inc; node <- m }
    else if (identical(c0, "decreasing")) { M <- -inc; node <- m }
    else if (is.list(c0) && !is.null(c0$umbrella)) {
      peak <- match(as.character(c0$umbrella), s$levels_used) - 1
      if (is.na(peak) || peak < 1 || peak >= m) stop(sprintf("Trend contrast '%s': umbrella needs a level of the group between the second and the second-to-last (levels: %s) (%s).",
                                                         nm, paste(s$levels_used, collapse = ", "), abc2m_where(s$name, "trend_control")), call. = FALSE)
      M <- inc; if (peak < m) for (i in (peak + 1):m) M[i, ] <- -inc[i, ]
      node <- peak
    } else {
      M <- do.call(rbind, lapply(c0$rows, function(r) as.numeric(unlist(r))))
      node <- as.integer(c0$node)
      if (!is.matrix(M) || nrow(M) != m || ncol(M) != m)
        stop(sprintf("Trend contrast '%s' is a %dx%d matrix, but the group has %d levels in the samples analysed, so it must be %dx%d (%s).",
                     nm, NROW(M), NCOL(M), k, m, m, abc2m_where(s$name, "trend_control")), call. = FALSE)
      if (node < 1 || node > m) stop(sprintf("Trend contrast '%s': node must be between 1 and %d (%s).", nm, m, abc2m_where(s$name, "trend_control")), call. = FALSE)
    }
    key <- sprintf("c%02d", length(mats) + 1)
    mats[[key]] <- M; nodes[[key]] <- node
  }
  list(contrast = mats, node = nodes, B = s$trend_control$B, user_names = stats::setNames(names(cs), names(mats)))
}

# Does the analysis get the upper-tail columns of the global and pairwise tests? Fixed effects only (under rand_formula
# the global test is the package's likelihood-ratio test, which needs no repair).
abc2m_upper_wanted <- function(p, s) !nzchar(p$rand) && nzchar(p$group) && (isTRUE(s$global) || isTRUE(s$pairwise))

# Runs ancombc2() on a prepared analysis. Package messages and warnings go to stderr with names translated; warnings are
# also returned; an error stops with its message translated. n_cl: cores (the job's threads).
# With rand_formula, the degrees of freedom of each taxon's mixed model are placed by coefficient name while ancombc2()
# runs (abc2_dof_by_name() in ancombc2_formula.R; ANCOMBC 2.16.0 places them by position); dof_runs counts the runs of
# that repair (one per .ancombc2_core run: the main fit, and the refits of the sensitivity analysis when pseudo_sens and
# conservative are true; with conservative false the sensitivity analysis fits lm and needs no repair).
# For the upper-tail columns (abc2m_upper) the global test is switched on when pairwise is (its W is the pairwise
# screen's), and each run of ANCOMBC's internal .ancombc2_core is kept (runs: the main fit, then the refits of the
# sensitivity analysis at pseudo 0.1, 0.5 and 1 when pseudo_sens and conservative are true): trace() records what each
# run returns, so the refits are the package's own, not repeated.
# The trend test (.ancombc_trend) inverts each taxon's covariance of the group's coefficients, and stops when a taxon has
# no estimate of one of them (NA): reads in one level only, too few samples with reads to tell the group from the
# covariates, or no lme4 fit. While ancombc2() runs, such a taxon gets 0 and an identity covariance there, only so that
# the test can run for the other taxa; trend_na names these taxa, and abc2m_tables() removes what the test gave them.
abc2m_fit <- function(p, s, n_cl = 1, quiet = FALSE) {
  if (s$lib_cut > 0 && nzchar(p$group)) {     # ancombc2() counts the samples per level before lib_cut, so a level could keep 1
    left <- colSums(p$data[abc2m_kept(p, s)$features, , drop = FALSE]) >= s$lib_cut
    n <- table(factor(p$meta$g1_[left], levels = levels(p$meta$g1_)))
    small <- stats::setNames(as.integer(n), p$levels)[n < 2]
    if (length(small)) abc2m_stop(p$name, "lib_cut", "level(s) ", abc2m_and(paste0("'", names(small), "' (", small, ")")), " of ", p$group,
      " have fewer than 2 samples left after lib_cut ", s$lib_cut, " (a sample's reads in the features that pass prv_cut, as ANCOM-BC2 ",
      "counts them); ANCOM-BC2 needs at least 2 per level. Lower lib_cut, or leave the level out with levels")
  }
  msg_tokens <- c(p$tokens, p$names_map,
                  if (nzchar(p$group)) c(g1_ = p$group, stats::setNames(p$levels, paste0("L", seq_along(p$levels), "_"))))
  tr <- function(z) abc2m_translate(z, msg_tokens)
  if (s$lib_cut > 0) {                       # the samples lib_cut leaves can make fix_formula's columns inseparable
    left <- abc2m_kept(p, s)$samples
    al <- if (all(left)) "" else abc2m_aliased(stats::model.matrix(stats::as.formula(paste("~", p$fix)), p$meta[left, , drop = FALSE]))
    if (nzchar(al)) abc2m_stop(p$name, "fix_formula", "fix_formula cannot be estimated on the ", sum(left), " samples that lib_cut ", s$lib_cut,
                               " keeps: ", tr(al), ". ANCOM-BC2 needs every column of fix_formula to be separable from the others; lower lib_cut, or leave out the term")
  }
  ctrl <- tryCatch(do.call(lme4::lmerControl, s$lme_control), error = function(e) {
    m <- conditionMessage(e)
    abc2m_stop(p$name, "lme_control", "lme_control: ", m, if (grepl("unused argument", m, fixed = TRUE))
      paste0("; its keys are the arguments of lme4::lmerControl(): ", paste(names(formals(lme4::lmerControl)), collapse = ", ")))
  })
  data <- p$data
  agg <- p$aggregate_data
  dropped <- character()
  why <- character()
  if (nzchar(p$rand)) {
    kept <- abc2m_kept(p, s)
    samples <- colnames(data)[kept$samples]
    none <- function(m, where) abc2m_stop(p$name, "rand_formula", "rand_formula cannot be fitted by lme4 on ", where, " (lme4: ", tr(m), ")")
    if (s$pseudo == 0) {
      o1 <- abc2m_order(data, kept$features, p$meta, p$fix, p$rand, ctrl, samples)
      if (!is.null(o1$none)) none(o1$none, "any feature's non-zero samples")
      data <- data[setdiff(o1$order, o1$drop), , drop = FALSE]
      dropped <- c(dropped, rownames(p$data)[o1$drop]); why <- c(why, o1$why)
      if (!is.null(agg)) {
        o2 <- abc2m_order(agg, kept$taxa, p$meta, p$fix, p$rand, ctrl, samples)
        if (!is.null(o2$none)) none(o2$none, "any taxon's non-zero samples")
        agg <- agg[setdiff(o2$order, o2$drop), , drop = FALSE]
        dropped <- c(dropped, rownames(p$aggregate_data)[o2$drop]); why <- c(why, o2$why)
      }
    } else {                  # pseudo > 0: every taxon has every sample
      f1 <- abc2m_fittable(matrix(1, 1, length(samples), dimnames = list("all", samples)), p$meta, p$fix, p$rand, ctrl, samples)
      if (nzchar(f1$why)) none(f1$why, "the samples analysed")
    }
  }
  s$levels_used <- p$levels
  tc <- abc2m_trend_control(s, p$k)
  warns <- character()
  upper <- abc2m_upper_wanted(p, s)
  args <- list(data = data, taxa_are_rows = TRUE, aggregate_data = agg, meta_data = p$meta, fix_formula = p$fix,
               rand_formula = if (nzchar(p$rand)) p$rand else NULL, p_adj_method = s$p_adj_method, pseudo = s$pseudo,
               pseudo_sens = isTRUE(s$pseudo_sens), conservative = isTRUE(s$conservative), prv_cut = s$prv_cut,
               lib_cut = s$lib_cut, s0_perc = s$s0_perc, group = if (nzchar(p$group)) "g1_" else NULL,
               struc_zero = isTRUE(s$struc_zero), neg_lb = isTRUE(s$neg_lb), alpha = s$alpha, n_cl = n_cl,
               verbose = isTRUE(s$verbose), global = isTRUE(s$global) || upper, pairwise = isTRUE(s$pairwise),
               dunnet = isTRUE(s$dunnet), trend = isTRUE(s$trend),
               iter_control = list(tol = s$iter_control$tol, max_iter = s$iter_control$max_iter, verbose = isTRUE(s$iter_control$verbose)),
               em_control = list(tol = s$em_control$tol, max_iter = s$em_control$max_iter), lme_control = ctrl,
               mdfdr_control = list(fwer_ctrl_method = s$mdfdr_control$fwer_ctrl_method, B = s$mdfdr_control$B),
               trend_control = tc[c("contrast", "node", "B")])
  runs <- list()
  dof_off <- NULL
  if (nzchar(p$rand)) {
    dof_off <- abc2_dof_by_name()
    on.exit(dof_off(), add = TRUE)
  }
  ns <- asNamespace("ANCOMBC")
  if (upper) {
    keep_run <- function(r) runs[[length(runs) + 1]] <<- r[c("bias_correct_log_table", "res_global", "res_pair")]
    invisible(suppressMessages(trace(".ancombc2_core", where = ns, print = FALSE, exit = substitute(KEEP(returnValue()), list(KEEP = keep_run)))))
    on.exit(invisible(suppressMessages(untrace(".ancombc2_core", where = ns))), add = TRUE)
  }
  trend_na <- character()
  if (isTRUE(s$trend)) {
    keep_na <- function(taxa) trend_na <<- taxa
    invisible(suppressMessages(trace(".ancombc_trend", where = ns, print = FALSE, tracer = substitute({
      grp_ <- grepl(group, colnames(x)) & !grepl(":", colnames(x))       # the group's columns, as the function finds them
      na_ <- vapply(vcov_hat, function(v) anyNA(v[grp_, grp_]), NA)
      beta_hat[na_, grp_] <- 0
      vcov_hat[na_] <- lapply(vcov_hat[na_], function(v) { v[grp_, grp_] <- diag(sum(grp_)); v })
      KEEP(rownames(beta_hat)[na_])
    }, list(KEEP = keep_na)))))
    on.exit(invisible(suppressMessages(untrace(".ancombc_trend", where = ns))), add = TRUE)
  }
  set.seed(1234)
  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch(withCallingHandlers(do.call(ANCOMBC::ancombc2, args),
    warning = function(w) {
      m <- conditionMessage(w)
      if (grepl("was built under R version", m, fixed = TRUE)) { if (!quiet) message(m); invokeRestart("muffleWarning") }   # a package load, not ANCOM-BC2
      if (grepl("< 3 categories", m, fixed = TRUE)) invokeRestart("muffleWarning")   # any group of two levels; abc2m_prepare() stops when a test needs three
      warns <<- c(warns, tr(m))
      if (!quiet) message("WARNING: ANCOM-BC2: ", tr(m))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      if (!quiet) message(tr(sub("\n$", "", conditionMessage(m))))
      invokeRestart("muffleMessage")
    }),
    error = function(e) stop("ANCOM-BC2 (analysis '", p$name, "'): ", tr(conditionMessage(e)), call. = FALSE))
  if (n_cl > 1) foreach::registerDoSEQ()      # ancombc2() leaves its stopped cluster registered
  dof_runs <- if (is.null(dof_off)) 0L else dof_off()
  if (!is.null(dof_off) && dof_runs < 1)
    stop("ANCOM-BC2 (analysis '", p$name, "'): FALAPhyl's repair of the degrees of freedom under rand_formula did not run ",
         "(is tracing switched off with tracingState(FALSE)?), so the p-values would not be right.", call. = FALSE)
  list(fit = fit, warnings = unique(warns), seconds = proc.time()[["elapsed"]] - t0, dropped = dropped, why = why,
       trend = tc, trend_na = trend_na, data = data, aggregate_data = agg, runs = runs, dof_runs = dof_runs)
}

# ---- after the fit -----------------------------------------------------------------------------------------------------
# Coefficients that a taxon's non-zero samples cannot estimate (pseudo = 0 makes zeros missing values): the design on
# those samples loses rank, and the package then reports a preset 0 or a re-referenced contrast for the coefficients in
# the null space of that design. The columns that a QR with lme4's tolerance pivots out are counted too (lmer leaves them
# out of the taxon's fit, and abc2_dof_by_name() gives them 999 degrees of freedom; they are in that null space, so this
# only guards against rounding). The other coefficients keep their numbers: under rand_formula each has its own degrees
# of freedom (abc2_dof_by_name()). samples: the samples ancombc2() kept (lib_cut drops some). Returns a logical matrix
# taxa x coefficients (TRUE = set to NA) for the safe coefficient names.
abc2m_not_estimable <- function(p, s, taxa_safe, coefs, samples) {
  out <- matrix(FALSE, length(taxa_safe), length(coefs), dimnames = list(taxa_safe, coefs))
  if (s$pseudo != 0) return(out)
  X <- stats::model.matrix(stats::as.formula(paste("~", p$fix)), p$meta[samples, , drop = FALSE])
  tab <- if (is.null(p$aggregate_data)) p$data else p$aggregate_data
  for (t in taxa_safe) {
    if (!t %in% rownames(tab)) next
    Xi <- X[tab[t, samples] != 0, , drop = FALSE]
    if (!nrow(Xi)) { out[t, ] <- TRUE; next }
    q <- qr(Xi, tol = 1e-7, LAPACK = FALSE)                       # as lme4's chkRank.drop.cols
    if (q$rank == ncol(X)) next
    inv <- colnames(X)[q$pivot[-seq_len(q$rank)]]
    sv <- svd(Xi, nu = 0, nv = ncol(X))
    r <- sum(sv$d > max(dim(Xi)) * max(sv$d) * 1e-8)
    if (r < ncol(X)) inv <- union(inv, colnames(X)[apply(abs(sv$v[, (r + 1):ncol(X), drop = FALSE]) > 1e-8, 1, any)])
    out[t, intersect(inv, coefs)] <- TRUE
  }
  out
}

# Upper-tail tests of one run of ANCOMBC's .ancombc2_core under fixed effects (the main fit, or a refit of the
# sensitivity analysis). The global test: the package refers W = b' V^- b to F(k, dof) without dividing by k and doubles
# the smaller tail (ANCOMBC 2.16.0 ancombc_mult.R .ancombc_global_F); p is the Wald F test, P(F(k, dof) > W / k), and
# q its p_adj_method adjustment. The pairwise test: the package screens taxa with BH over that same two-sided p and
# then adjusts the two-sided t p-values of each taxon that passes with fwer_ctrl_method at n = comparisons x taxa / R, R
# the number of taxa that pass (utils.R .mdfdr); pair_p and pair_q repeat this with the screen BH(p) <= alpha over the upper-tail p.
# dof = the taxon's samples with a value in the run's bias_correct_log_table minus the rank of the design on them (lm's
# residual degrees of freedom), the dof that reproduces the package's own p_val (to a relative 1e-6, so that a tiny p
# must be matched too); rows where it does not are NA (unmatched). mm: the model matrix on the samples ancombc2() kept. screen_p: the p-values to screen with, in place of
# the upper-tail p (the package's own p_val reproduces its res_pair: tests/test_ancombc2.R part 2c).
abc2m_upper_run <- function(run, mm, k, s, screen_p = NULL) {
  rg <- run$res_global
  bc <- run$bias_correct_log_table[rg$taxon, rownames(mm), drop = FALSE]
  dof <- vapply(seq_len(nrow(bc)), function(i) { w <- !is.na(bc[i, ]); if (!any(w)) NA_real_ else sum(w) - qr(mm[w, , drop = FALSE])$rank }, 1)
  rep_p <- 2 * pmin(stats::pf(rg$W, k, dof), stats::pf(rg$W, k, dof, lower.tail = FALSE))
  ok <- !is.na(rg$W) & !is.na(dof) & dof > 0 & abs(rep_p - rg$p_val) <= 1e-6 * rg$p_val
  unmatched <- !ok & !is.na(rg$W)
  pu <- ifelse(ok, stats::pf(rg$W / k, k, dof, lower.tail = FALSE), NA_real_)
  out <- list(taxon = rg$taxon, p = pu, q = stats::p.adjust(pu, method = s$p_adj_method), unmatched = rg$taxon[unmatched])
  rp <- run$res_pair
  if (!is.null(rp)) {
    W <- as.matrix(rp[match(rg$taxon, rp$taxon), grep("^W_", names(rp)), drop = FALSE])
    sp <- if (is.null(screen_p)) pu else screen_p
    screen <- stats::p.adjust(ifelse(is.na(sp), 1, sp), method = "BH") <= s$alpha     # the package counts p = 1 for a missing W
    R <- sum(screen)
    pp <- 2 * stats::pt(abs(W), df = dof, lower.tail = FALSE) * screen
    pp[pp == 0 | is.na(pp)] <- 1
    pp[unmatched, ] <- NA
    qq <- if (R == 0) pp * 0 + 1 else
      t(apply(pp, 1, function(x) stats::p.adjust(x, method = s$mdfdr_control$fwer_ctrl_method, n = length(x) * nrow(pp) / R)))
    colnames(pp) <- colnames(qq) <- sub("^W_", "", colnames(W))
    out$pair_p <- pp
    out$pair_q <- qq
    out$screened <- R
  }
  out
}

# The upper-tail columns of a fit (fixed effects, global or pairwise test). Returns global (taxon, p_val_upper,
# q_val_upper, diff_abn_upper, and with pseudo_sens passed_ss_upper and diff_robust_upper), pair (taxon, then per
# comparison p_upper_, q_upper_, diff_upper_, and with pseudo_sens passed_ss_upper_ and diff_robust_upper_), the taxa
# screened (screened, and the package's screen as screened_pkg), the unmatched rows and NOTE lines.
# The sensitivity flags follow the package's own analysis, with the upper-tail p and q in place of its two-sided ones:
#   conservative TRUE   the q of the main fit and of the refits at pseudo 0.1, 0.5 and 1 (f$runs) are all above alpha or
#                       all at most alpha (ANCOMBC 2.16.0 ancombc2.R, ss_tab_global and ss_tab_pair); checked first: four
#                       runs, one of them the main fit (its q_val is the fit's), and the package's passed_ss must come out
#                       of the runs' q_val, or passed_ss_upper and diff_robust_upper are NA
#   conservative FALSE  ss_tab's share of pseudo-count runs with p above alpha is 0 and p <= alpha, or 1 and p > alpha
#                       (ancombc2.R passed_fun), with the upper-tail p of the main fit
abc2m_upper <- function(f, p, s) {
  fit <- f$fit
  k <- p$k - 1
  al <- s$alpha
  mm <- stats::model.matrix(stats::as.formula(paste("~", p$fix)), p$meta[colnames(fit$bias_correct_log_table), , drop = FALSE])
  main <- abc2m_upper_run(list(res_global = fit$res_global, res_pair = fit$res_pair, bias_correct_log_table = fit$bias_correct_log_table), mm, k, s)
  notes <- character()
  dec <- function(q) ifelse(is.na(q), NA, q <= al)
  g <- data.frame(taxon = main$taxon, p_val_upper = main$p, q_val_upper = main$q, diff_abn_upper = dec(main$q), stringsAsFactors = FALSE)
  pr <- NULL
  if (!is.null(main$pair_p)) {
    cols <- colnames(main$pair_p)
    pr <- data.frame(taxon = main$taxon, stringsAsFactors = FALSE)
    for (j in cols) { pr[[paste0("p_upper_", j)]] <- main$pair_p[, j]; pr[[paste0("q_upper_", j)]] <- main$pair_q[, j]; pr[[paste0("diff_upper_", j)]] <- dec(main$pair_q[, j]) }
  }
  if (isTRUE(s$pseudo_sens)) {
    agree <- function(m) { v <- rowMeans(m > al); ifelse(is.na(v), NA, v == 0 | v == 1) }
    sg <- NULL; sp <- NULL
    if (isTRUE(s$conservative)) {
      runs <- f$runs
      q_of <- function(r) r$res_global$q_val[match(main$taxon, r$res_global$taxon)]
      # the main fit: the run whose q_val are the fit's (a refit at the same pseudo-count as the main fit is the same fit)
      im <- which(vapply(runs, function(r) isTRUE(all.equal(q_of(r), fit$res_global$q_val, tolerance = 1e-12)), NA))[1]
      ok <- length(runs) == 4 && !is.na(im)
      if (ok) {
        runs <- c(runs[im], runs[-im])               # the main fit first, then the refits
        ok <- identical(unname(agree(sapply(runs, q_of))), unname(as.logical(fit$res_global$passed_ss)))
        if (ok && !is.null(pr)) {
          for (j in cols) {
            qj <- sapply(runs, function(r) r$res_pair[[paste0("q_", j)]][match(main$taxon, r$res_pair$taxon)])
            ok <- ok && identical(unname(agree(qj)), unname(as.logical(fit$res_pair[[paste0("passed_ss_", j)]][match(main$taxon, fit$res_pair$taxon)])))
          }
        }
      }
      if (ok) {
        ups <- c(list(main), lapply(runs[-1], abc2m_upper_run, mm = mm, k = k, s = s))
        sg <- agree(sapply(ups, function(u) u$q[match(main$taxon, u$taxon)]))
        if (!is.null(pr)) sp <- sapply(cols, function(j) agree(sapply(ups, function(u) u$pair_q[match(main$taxon, u$taxon), j])))
      } else {
        notes <- c(notes, sprintf("NOTE: the refits of the sensitivity analysis could not be matched to ANCOM-BC2's own passed_ss (%d runs recorded), so passed_ss_upper and diff_robust_upper are NA.", length(runs)))
      }
    } else {
      ss <- fit$ss_tab
      pass <- function(sv, pm) (sv == 0 & pm <= al) | (sv == 1 & pm > al)
      sgc <- names(ss)[endsWith(names(ss), "ss_global")]
      if (length(sgc) == 1) sg <- pass(ss[[sgc]][match(main$taxon, ss$taxon)], main$p)
      if (!is.null(pr)) sp <- sapply(cols, function(j) {
        cj <- names(ss)[endsWith(names(ss), paste0("ss_pair_", j))]     # ss_tab_pair.ss_pair_<comparison>
        if (length(cj) != 1) return(rep(NA, nrow(pr)))
        pass(ss[[cj]][match(main$taxon, ss$taxon)], main$pair_p[, j])
      })
    }
    robust <- function(d, ss) ifelse(is.na(ss), NA, d & ss)         # NA when the flag is NA (FALSE & NA would be FALSE)
    if (is.null(sg)) sg <- rep(NA, nrow(g))
    g$passed_ss_upper <- sg
    g$diff_robust_upper <- robust(g$diff_abn_upper, sg)
    if (!is.null(pr)) {
      if (is.null(sp)) sp <- matrix(NA, nrow(pr), length(cols), dimnames = list(NULL, cols))
      sp <- matrix(sp, nrow = nrow(pr), dimnames = list(NULL, cols))
      for (j in cols) { pr[[paste0("passed_ss_upper_", j)]] <- sp[, j]; pr[[paste0("diff_robust_upper_", j)]] <- robust(pr[[paste0("diff_upper_", j)]], sp[, j]) }
    }
  }
  screened_pkg <- if (!is.null(fit$res_global)) sum(stats::p.adjust(fit$res_global$p_val, method = "BH") <= al) else NA
  list(global = g, pair = pr, screened = main$screened, screened_pkg = screened_pkg, unmatched = main$unmatched, notes = notes)
}

# The tables of a fit, with names translated, and NA where ANCOM-BC2's numbers do not hold:
#   - coefficients that the taxon's non-zero samples, among the samples ancombc2() kept, cannot estimate
#     (abc2m_not_estimable); in res_global, res_pair, res_dunn and res_trend the whole row when a group coefficient is one
#   - every cell of a taxon that lme4 cannot fit with rand_formula on its non-zero samples (abc2m_fittable) but that
#     ancombc2() was given because a row order let it run, and of a taxon whose model lme4 can set up but not fit (all its
#     lfc are NA): the package reports p = 1 for them; these p-values stay in the package's adjustment of the other taxa
#     (as the not-estimable cells do)
#   - in res_trend, every column of a taxon that the trend test had no estimate for (trend_na, abc2m_fit()): the package
#     has no p-value for it, so the q_val of the other taxa are adjusted here without it, and diff_abn and
#     diff_robust_abn follow from them
# Each such taxon and coefficient is a row of not_tested, with the reason (one row for a taxon that is NA in every table).
# Returns a named list of data frames.
abc2m_tables <- function(p, s, f) {
  fit <- f$fit
  tok <- p$tokens
  tr <- function(z) abc2m_translate(z, tok)
  lk <- function(z) abc2m_lookup(z, p$names_map)
  out <- list()
  res <- fit$res
  coefs <- sub("^lfc_", "", grep("^lfc_", names(res), value = TRUE))
  samples <- colnames(fit$feature_table)          # the samples ancombc2() kept (lib_cut)
  ne <- abc2m_not_estimable(p, s, res$taxon, coefs, samples)
  unfit <- intersect(names(f$why), res$taxon)     # lme4 cannot fit them, but they were in the call
  lost <- setdiff(res$taxon[rowSums(!is.na(res[paste0("lfc_", coefs)])) == 0 & rowSums(!ne) > 0], unfit)     # lme4 could set up their models, but not fit them; without rand_formula: in one level of the group only
  nt <- data.frame(taxon = character(), coefficient = character(), reason = character(), stringsAsFactors = FALSE)
  masked <- which(ne & !(rownames(ne) %in% c(unfit, lost)), arr.ind = TRUE)
  if (nrow(masked)) nt <- rbind(nt, data.frame(taxon = lk(rownames(ne)[masked[, 1]]), coefficient = tr(colnames(ne)[masked[, 2]]),
    reason = "not estimable from the taxon's non-zero samples (set to NA)", stringsAsFactors = FALSE))
  if (length(unfit)) nt <- rbind(nt, data.frame(taxon = lk(unfit), coefficient = "all",
    reason = paste0("lme4 cannot fit rand_formula on the taxon's non-zero samples (lme4: ", tr(f$why[unfit]), "); ANCOM-BC2 reports p = 1 for it, set to NA"),
    stringsAsFactors = FALSE))
  if (length(lost)) nt <- rbind(nt, data.frame(taxon = lk(lost), coefficient = "all",
    reason = if (nzchar(p$rand)) "ANCOM-BC2 has no estimate for the taxon (set to NA)" else "not estimable from the taxon's non-zero samples (set to NA)", stringsAsFactors = FALSE))
  ne[c(unfit, lost), ] <- TRUE
  for (cf in coefs) {
    bad <- ne[res$taxon, cf]
    for (pre in c("lfc_", "se_", "W_", "p_", "q_", "diff_", "passed_ss_", "diff_robust_")) if (paste0(pre, cf) %in% names(res)) res[[paste0(pre, cf)]][bad] <- NA
  }
  grp_cols <- if (nzchar(p$group)) paste0("g1_L", seq_len(p$k)[-1], "_") else character()
  grp_bad <- if (length(grp_cols)) apply(ne[, intersect(grp_cols, colnames(ne)), drop = FALSE], 1, any) else rep(FALSE, nrow(ne))
  names(grp_bad) <- rownames(ne)
  mask_rows <- function(d) {
    if (is.null(d)) return(NULL)
    bad <- grp_bad[d$taxon]; bad[is.na(bad)] <- FALSE
    for (j in setdiff(names(d), "taxon")) if (is.numeric(d[[j]]) || is.logical(d[[j]])) d[[j]][bad] <- NA
    d
  }
  fin <- function(d) { d$taxon <- lk(d$taxon); names(d) <- tr(names(d)); d }
  out$res <- fin(res)
  up <- if (abc2m_upper_wanted(p, s)) abc2m_upper(f, p, s) else NULL
  if (!is.null(up)) up$unmatched <- lk(setdiff(up$unmatched, names(grp_bad)[grp_bad]))     # masked rows do not count
  if (!is.null(fit$res_global) && isTRUE(s$global)) {
    rg <- fit$res_global
    if (!is.null(up)) rg <- cbind(rg, up$global[match(rg$taxon, up$global$taxon), -1, drop = FALSE])
    out$res_global <- fin(mask_rows(rg))
  }
  if (!is.null(fit$res_pair)) {
    rp <- fit$res_pair
    if (!is.null(up$pair)) rp <- cbind(rp, up$pair[match(rp$taxon, up$pair$taxon), -1, drop = FALSE])
    out$res_pair <- fin(mask_rows(rp))
  }
  if (!is.null(fit$res_dunn)) out$res_dunn <- fin(mask_rows(fit$res_dunn))
  if (!is.null(fit$res_trend)) {
    rt <- fit$res_trend
    no_p <- rt$taxon %in% f$trend_na
    if (any(no_p)) {
      q <- stats::p.adjust(rt$p_val[!no_p], method = s$p_adj_method)
      q[is.na(q)] <- 1                                               # as the package does
      rt$q_val[!no_p] <- q
      rt$diff_abn[!no_p] <- q <= s$alpha
      if (!is.null(rt$passed_ss)) rt$diff_robust_abn <- rt$diff_abn & rt$passed_ss
      rt[no_p, -1] <- NA
      only_here <- setdiff(rt$taxon[no_p], names(grp_bad)[grp_bad])  # the others have a row in not_tested already
      if (length(only_here)) nt <- rbind(nt, data.frame(taxon = lk(only_here), coefficient = "all", reason = "ANCOM-BC2 has no estimate for the taxon (its row in res_trend is set to NA)", stringsAsFactors = FALSE))
    }
    rt <- mask_rows(rt)
    # the patterns that the taxon's own estimates (res: the group's main effects, unconstrained) satisfy; res_trend's lfc
    # are the estimates constrained to the best pattern, so they satisfy it by construction
    lfc <- as.matrix(res[match(rt$taxon, res$taxon), paste0("lfc_", grp_cols), drop = FALSE])
    tc <- f$trend
    rt$patterns_consistent <- vapply(seq_len(nrow(rt)), function(i) {
      hit <- vapply(names(tc$contrast), function(key) all(is.finite(lfc[i, ])) && all(tc$contrast[[key]] %*% lfc[i, ] >= 0), logical(1))
      paste(tc$user_names[names(tc$contrast)][hit], collapse = ", ")
    }, "")
    rt$patterns_consistent[no_p] <- NA
    out$res_trend <- fin(rt)
  }
  if (!is.null(fit$zero_ind)) {
    z <- fit$zero_ind
    for (i in seq_len(p$k)) names(z) <- sub(sprintf("(g1_ = L%d_)", i), sprintf("(%s = %s)", p$group, p$levels[i]), names(z), fixed = TRUE)
    z$taxon <- lk(z$taxon)
    out$zero_ind <- z
    zz <- z[apply(z[, -1, drop = FALSE], 1, any), , drop = FALSE]
    if (nrow(zz)) nt <- rbind(nt, data.frame(taxon = zz$taxon, coefficient = "all",
      reason = paste0("structural zero: ", apply(zz[, -1, drop = FALSE], 1, function(r) paste(sub("^structural_zero ", "", names(zz)[-1][r]), collapse = ", ")),
                      " (ANCOM-BC2 declares it differentially abundant there and leaves it out of the tests)"), stringsAsFactors = FALSE))
  }
  if (!is.null(fit$ss_tab)) { ss <- fit$ss_tab; ss$taxon <- lk(ss$taxon); names(ss) <- tr(names(ss)); out$ss_tab <- ss }
  sf <- fit$samp_frac
  out$samp_frac <- data.frame(sample = lk(names(sf)), samp_frac = unname(sf), stringsAsFactors = FALSE)
  X <- stats::model.matrix(stats::as.formula(paste("~", p$fix)), p$meta)
  cn <- tr(colnames(X))
  out$delta <- data.frame(coefficient = cn, delta_em = as.numeric(fit$delta_em), delta_wls = as.numeric(fit$delta_wls), stringsAsFactors = FALSE)
  ft <- as.data.frame(fit$feature_table, check.names = FALSE)
  out$feature_table <- data.frame(feature = lk(rownames(ft)), stats::setNames(ft, lk(colnames(ft))), check.names = FALSE, stringsAsFactors = FALSE)
  bc <- as.data.frame(fit$bias_correct_log_table, check.names = FALSE)
  out$bias_correct_log_table <- data.frame(taxon = lk(rownames(bc)), stats::setNames(bc, lk(colnames(bc))), check.names = FALSE, stringsAsFactors = FALSE)
  if (length(f$dropped)) nt <- rbind(nt, data.frame(taxon = lk(f$dropped), coefficient = "all",
    reason = paste0("cannot be fitted with rand_formula on its non-zero samples (lme4: ", tr(f$why[f$dropped]), "); left out so that ANCOMBC 2.16.0 does not stop"), stringsAsFactors = FALSE))
  kept <- abc2m_kept(p, s)
  tab <- if (is.null(p$aggregate_data)) p$data else p$aggregate_data
  low <- rownames(tab)[!kept$taxa & !kept$struc]
  if (length(low)) nt <- rbind(nt, data.frame(taxon = lk(low), coefficient = "all", reason = sprintf("prevalence below prv_cut (%g)", s$prv_cut), stringsAsFactors = FALSE))
  out$not_tested <- nt
  attr(out, "upper") <- up[c("screened", "screened_pkg", "unmatched", "notes")]
  attr(out, "unfit") <- lk(c(unfit, if (nzchar(p$rand)) lost))      # for the summary's NOTE about lme4
  out
}

# ---- summary ------------------------------------------------------------------------------------------------------------
abc2m_summary <- function(p, s, f, tabs) {
  tr <- function(z) abc2m_translate(z, p$tokens)
  pkg <- as.character(utils::packageVersion("ANCOMBC"))
  lines <- c(sprintf("# ANCOM-BC2 (ANCOMBC %s): analysis %s", pkg, s$name), p$header,
             sprintf("# fix_formula: %s", s$fix_formula), sprintf("# rand_formula: %s", if (nzchar(s$rand_formula)) s$rand_formula else "none"),
             sprintf("# group: %s", if (nzchar(p$group)) sprintf("%s (levels %s; reference %s)", p$group, paste(p$levels, collapse = ", "),
                                                                 paste0(p$levels[1], ", ", c(levels = "from levels", reference_levels = "from reference_levels", order = "first in the order of README \"Model formulas\"")[[p$ref_from]])) else "none"),
             sprintf("# tax_level: %s (%d %s tested of %d; the sampling fractions are estimated from the %d features)", s$tax_level,
                     nrow(tabs$res), if (s$tax_level == "feature") "features" else "taxa",
                     if (is.null(p$aggregate_data)) nrow(p$data) else nrow(p$aggregate_data), sum(abc2m_kept(p, s)$features)),
             sprintf("# settings: p_adj_method %s, alpha %g, prv_cut %g, lib_cut %g, s0_perc %g, pseudo %g, pseudo_sens %s, conservative %s, struc_zero %s, neg_lb %s, global %s, pairwise %s, dunnet %s, trend %s, n_cl %d",
                     s$p_adj_method, s$alpha, s$prv_cut, s$lib_cut, s$s0_perc, s$pseudo, tolower(s$pseudo_sens), tolower(s$conservative), tolower(s$struc_zero), tolower(s$neg_lb),
                     tolower(s$global), tolower(s$pairwise), tolower(s$dunnet), tolower(s$trend), as.integer(s$n_cl)),
             sprintf("# as passed to ancombc2(): fix_formula = \"%s\"%s", p$fix, if (nzchar(p$rand)) sprintf(", rand_formula = \"%s\"", p$rand) else ""),
             abc2m_names_line(p),
             sprintf("# fit: %.1f s", f$seconds))
  notes <- p$notes
  up <- attr(tabs, "upper")
  unfit <- attr(tabs, "unfit")
  cut <- setdiff(colnames(p$data), colnames(f$fit$feature_table))      # the samples lib_cut left out
  if (length(cut))
    notes <- c(notes, sprintf("NOTE: lib_cut %g leaves out %d sample(s) whose reads in the features that pass prv_cut are below it: %s.",
                              s$lib_cut, length(cut), abc2m_show(abc2m_lookup(cut, p$names_map))))
  if (nzchar(p$rand) && isTRUE(s$pseudo_sens) && !isTRUE(s$conservative))
    notes <- c(notes, "NOTE: conservative: false refits the sensitivity analysis by ordinary least squares without rand_formula (ANCOMBC 2.16.0), so passed_ss and diff_robust ignore the random effects.")
  if (nzchar(p$group) && length(p$c_names) && isTRUE(s$pseudo_sens) && !isTRUE(s$conservative) && (isTRUE(s$global) || isTRUE(s$pairwise) || isTRUE(s$trend)))
    notes <- c(notes, paste0("NOTE: the group's term is passed to ancombc2() last; with conservative: false the refits' global test (lm's sequential anova in ANCOMBC 2.16.0) therefore tests ",
                             p$group, " adjusted for every other term, so ss_global and passed_ss can differ from ancombc2() called with ", p$group, " listed first."))
  if (nzchar(p$rand) && isTRUE(s$struc_zero) && isTRUE(s$neg_lb))
    notes <- c(notes, "NOTE: neg_lb treats every sample as independent, also the repeated samples that rand_formula models.")
  if (nzchar(p$rand) && (isTRUE(s$global) || isTRUE(s$pairwise)))
    notes <- c(notes, "NOTE: with rand_formula the global test, and so the screen of the pairwise test, is ANCOM-BC2's likelihood-ratio test on the bias-corrected values: it leaves out the variance of the bias estimate that the per-coefficient tests include, and it can reject more often than alpha (null_permutations checks it on these data).")
  if (!is.null(tabs$res_global) && "p_val_upper" %in% names(tabs$res_global))
    notes <- c(notes, sprintf("NOTE: res_global: p_val is ANCOM-BC2's (two-sided: W referred to F(%d, dof) without dividing by %d); p_val_upper, q_val_upper and diff_abn_upper are the Wald F test P(F > W/%d)%s. %d of %d taxa reject at alpha with p_val's q, %d with q_val_upper.",
                              p$k - 1, p$k - 1, p$k - 1,
                              if ("passed_ss_upper" %in% names(tabs$res_global)) ", and passed_ss_upper and diff_robust_upper its sensitivity analysis (passed_ss and diff_robust_abn are the package's, from p_val)" else "",
                              sum(tabs$res_global$diff_abn, na.rm = TRUE), nrow(tabs$res_global), sum(tabs$res_global$diff_abn_upper, na.rm = TRUE)))
  if (isTRUE(s$pairwise) || isTRUE(s$dunnet))
    notes <- c(notes, paste0("NOTE: res_pair and res_dunn (ANCOM-BC2's mixed directional FDR): p is the two-sided t p-value of a taxon that passes the screen and 1 for the others; ",
                             "q adjusts each taxon's p-values with fwer_ctrl_method at n = comparisons x taxa / R, where R is the number of taxa that pass the screen. ",
                             "res_pair's screen is BH over the global test's p at alpha, res_dunn's BH over a simulated Dunnett-type test."))
  if (isTRUE(s$pairwise) && !is.null(up$screened))
    notes <- c(notes, sprintf("NOTE: res_pair: with fixed effects ANCOM-BC2 screens with its two-sided global p (see res_global): %d taxa pass. p_upper_, q_upper_ and diff_upper_ (and passed_ss_upper_, diff_robust_upper_) screen with the upper-tail p instead: %d taxa pass.",
                              up$screened_pkg, up$screened))
  if (isTRUE(s$pairwise) && !is.null(up) && !isTRUE(s$global))
    notes <- c(notes, "NOTE: the global test ran for the upper-tail screen of res_pair only; res_global is not written (global: false).")
  if (length(up$unmatched))
    notes <- c(notes, sprintf("NOTE: for %d taxa the degrees of freedom did not reproduce ANCOM-BC2's own global p_val, so their upper-tail columns are NA: %s.", length(up$unmatched), abc2m_show(up$unmatched)))
  for (l in up$notes) notes <- c(notes, l)
  if (!is.null(tabs$res_trend))
    notes <- c(notes, paste0("NOTE: res_trend: lfc are the estimates constrained to the best pattern, so they always fit it; patterns_consistent lists the patterns that the taxon's own estimates (res) fit. ",
                             "passed_ss uses the global test's sensitivity analysis (ANCOM-BC2 has none of its own for the trend test): ",
                             if (isTRUE(s$conservative)) "with conservative: true it is the global test's flag." else "with conservative: false it is ANCOM-BC2's ss_tab rule applied to ss_global and the trend test's own p_val."))
  n <- length(f$trend_na)
  if (n) notes <- c(notes, sprintf("NOTE: res_trend: %d %s without an estimate of one of the group's coefficients %s NA, and the q_val of the other taxa are adjusted without %s (ANCOM-BC2's trend test stops on such a taxon): %s.",
                                   n, if (n == 1) "taxon" else "taxa", if (n == 1) "is" else "are", if (n == 1) "it" else "them", abc2m_show(abc2m_lookup(f$trend_na, p$names_map))))
  if (length(unfit))
    notes <- c(notes, sprintf("NOTE: %d %s that lme4 cannot fit with rand_formula on %s non-zero samples %s NA in every table (ANCOM-BC2 reports p = 1): %s; see not_tested.tsv.",
                              length(unfit), if (length(unfit) == 1) "taxon" else "taxa", if (length(unfit) == 1) "its" else "their", if (length(unfit) == 1) "is" else "are", abc2m_show(unfit)))
  nt <- tabs$not_tested
  if (nrow(nt)) notes <- c(notes, sprintf("NOTE: not_tested.tsv lists %d taxon-coefficient cell(s) that were not tested or were set to NA, with the reason.", nrow(nt)))
  if (length(f$dropped)) notes <- c(notes, sprintf("NOTE: %d taxa cannot be fitted with rand_formula on their non-zero samples and were left out (no row order lets ANCOMBC 2.16.0 run with them); see not_tested.tsv.", length(f$dropped)))
  c(lines, notes, if (length(f$warnings)) paste("WARNING: ANCOM-BC2:", f$warnings))
}

# The "# names:" line: each safe name that ancombc2() sees, with the name it stands for
abc2m_names_line <- function(p) {
  k <- grepl("^(c[0-9]+|g1|b[0-9]+|r[0-9]+)_", names(p$tokens))
  sprintf("# names: %s", paste(sprintf("%s = %s", names(p$tokens)[k], p$tokens[k]), collapse = "; "))
}

# ---- the null check (ancombc2_check.R --null) ---------------------------------------------------------------------------
# What the null check permutes: v, the group or null_variable, a term of its own in fix_formula. Without rand_formula its
# values are permuted freely ("free"); with rand_formula, by the innermost grouping column of the first random-effect
# term: whole groups are relabelled when v is constant within every group ("whole"), values are permuted within each
# group when v varies within every group of 2 or more samples ("within"); otherwise no permutation keeps the structure
# and the check stops.
abc2m_null_design <- function(p0, s) {
  v <- if (nzchar(s$null_variable)) s$null_variable else s$group
  if (is.na(abc2m_term_of(p0$mm_terms, v)))
    abc2m_stop(s$name, "null_variable", "the null check permutes ", v, ", which must be a term of its own in fix_formula (", s$fix_formula, ")")
  vals <- as.character(p0$map[[v]])
  scheme <- "free"; blocks <- NULL
  if (nzchar(p0$rand)) {
    b <- as.character(p0$map[[p0$block]])
    const <- tapply(vals, b, function(z) length(unique(z)) == 1)
    sizes <- table(b)
    if (all(const)) scheme <- "whole" else if (!any(const[names(sizes)[sizes > 1]])) scheme <- "within" else
      abc2m_stop(s$name, "null_permutations", v, " is constant within some groups of ", p0$block, " (the random effect's grouping column) and varies within others, so no permutation keeps the random-effect structure; the null check cannot run")
    blocks <- b
  }
  list(v = v, ids = p0$samples, vals = vals, scheme = scheme, blocks = blocks, block = p0$block)
}

# One permutation of d$vals (abc2m_null_design)
abc2m_draw <- function(d) {
  vals <- d$vals; blocks <- d$blocks
  if (d$scheme == "free") return(vals[sample.int(length(vals))])
  if (d$scheme == "within") {
    out <- vals
    for (g in unique(blocks)) { j <- which(blocks == g); out[j] <- vals[j][sample.int(length(j))] }
    return(out)
  }
  g <- unique(blocks); bv <- vals[match(g, blocks)]
  nv <- stats::setNames(bv[sample.int(length(g))], g)
  unname(nv[blocks])
}

# R permutations, all drawn before any fit (each fit reseeds)
abc2m_null_perms <- function(d, R) { set.seed(1234); replicate(R, abc2m_draw(d), simplify = FALSE) }

# The rows of one permutation's fit for null.tsv. A taxon that struc_zero declares a structural zero is a call of
# differential abundance (ANCOM-BC2 declares it so, with no test and no sensitivity analysis): for the coefficient of
# level j it counts when the taxon is a structural zero in j or in the reference level but not in both; for the global
# test when it is one in some levels but not all. Such calls are added to p_below_alpha, diff and diff_robust;
# taxa = the taxa tested plus the taxa declared structural zeros (all that entered the tests).
abc2m_null_rows <- function(tb, p, s, v, r) {
  rows <- list(); pv <- list()
  z <- NULL
  if (v == p$group && !is.null(tb$zero_ind)) {
    z <- as.matrix(tb$zero_ind[, -1, drop = FALSE]); z[is.na(z)] <- FALSE
    z <- z[rowSums(z) > 0, , drop = FALSE]
  }
  add <- function(test, pvals, d, dr, sz_calls) {
    n_sz <- if (is.null(z)) 0L else nrow(z)
    rows[[length(rows) + 1]] <<- data.frame(permutation = r, test = test, taxa = sum(!is.na(pvals)) + n_sz, structural_zero = sum(sz_calls),
                                            p_below_alpha = sum(pvals < s$alpha, na.rm = TRUE) + sum(sz_calls),
                                            diff = sum(d %in% TRUE) + sum(sz_calls),
                                            diff_robust = if (is.null(dr) || (length(dr) && all(is.na(dr)))) NA else sum(dr %in% TRUE) + sum(sz_calls), stringsAsFactors = FALSE)
    pv[[test]] <<- pvals[!is.na(pvals)]
  }
  coef_names <- if (v == p$group) paste0(v, p$levels[-1]) else p$c_labels[p$assign == abc2m_term_of(p$mm_terms, v)]
  for (j in seq_along(coef_names)) {
    cf <- coef_names[j]
    sz <- if (is.null(z)) logical() else xor(z[, j + 1], z[, 1])
    add(cf, tb$res[[paste0("p_", cf)]], tb$res[[paste0("diff_", cf)]], tb$res[[paste0("diff_robust_", cf)]], sz)
  }
  if (!is.null(tb$res_global) && v == p$group) {
    sz <- if (is.null(z)) logical() else rowSums(z) < ncol(z)
    add("global", tb$res_global$p_val, tb$res_global$diff_abn, tb$res_global$diff_robust_abn, sz)
    if ("p_val_upper" %in% names(tb$res_global))
      add("global (upper tail)", tb$res_global$p_val_upper, tb$res_global$diff_abn_upper, tb$res_global$diff_robust_upper, sz)
  }
  list(rows = do.call(rbind, rows), p = pv, structural_zeros = if (is.null(z)) 0L else nrow(z))
}

# null.tsv: the rows of every permutation (abc2m_null_rows()), then one row per test summed over the permutations
# (permutation "all"), and each row's share of p below alpha. The "all" rows keep the tests in the order of each
# permutation's rows (the permuted variable's coefficients, then the global tests), whatever the locale's collation
# (ruling R1). Returns the table and the "all" rows.
abc2m_null_table <- function(rows) {
  out <- do.call(rbind, rows)
  all <- do.call(rbind, lapply(split(out, factor(out$test, levels = unique(out$test))), function(z) data.frame(permutation = "all", test = z$test[1],
          taxa = sum(z$taxa), structural_zero = sum(z$structural_zero), p_below_alpha = sum(z$p_below_alpha), diff = sum(z$diff),
          diff_robust = sum(z$diff_robust), stringsAsFactors = FALSE)))
  out$permutation <- as.character(out$permutation)
  out <- rbind(out, all)
  out$share_p_below_alpha <- round(out$p_below_alpha / out$taxa, 4)
  list(table = out, all = all)
}

# ---- plots ------------------------------------------------------------------------------------------------------------
abc2m_empty_plot <- function(title, text) {
  ggplot() + annotate("text", x = 0, y = 0, label = text) + theme_void() + ggtitle(title)
}

# null.svg: per test, the histogram of its p-values over the permutations (pv: the p-values of each test that has any,
# named by test, in abc2m_null_rows()'s order), one panel per test in that order, whatever the locale's collation
# (ruling R1), with the count expected per bin if the p-values were uniform (dashed)
abc2m_null_plot <- function(pv, title) {
  h <- do.call(rbind, lapply(names(pv), function(t) data.frame(test = t, p = pv[[t]], stringsAsFactors = FALSE)))
  h$test <- factor(h$test, levels = names(pv))
  ggplot(h, aes(x = p)) + geom_histogram(breaks = seq(0, 1, 0.05), fill = "grey55", colour = "white") +
    geom_hline(data = data.frame(test = factor(names(pv), levels = names(pv)), y = vapply(pv, length, 1) / 20), aes(yintercept = y), linetype = "dashed") +
    facet_wrap(~ test, scales = "free_y") +
    labs(x = "p-value with permuted labels", y = "p-values", title = title, subtitle = "dashed: the count expected per bin if the p-values were uniform") +
    theme_minimal()
}

# Fill scale with white at 0 and symmetric limits (the vignette puts white at the middle of the range instead)
abc2m_fill <- function(v) {
  lim <- max(abs(v), na.rm = TRUE); if (!is.finite(lim) || lim == 0) lim <- 1
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-lim, lim), na.value = "grey90", name = "LFC")
}

abc2m_heat <- function(df, title, xlab) {
  df$label <- ifelse(is.na(df$value), "", paste0(sprintf("%.2f", df$value), ifelse(df$robust == "TRUE", "", " *")))
  ggplot(df, aes(x = column, y = taxon, fill = value)) + geom_tile(colour = "white") +
    geom_text(aes(label = label), size = 3) +
    abc2m_fill(df$value) +
    labs(x = xlab, y = NULL, title = title,
         caption = if (any(df$robust != "TRUE")) "* significant, but the taxon did not pass the pseudo-count sensitivity analysis (passed_ss FALSE)" else NULL) +
    theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

# One heatmap per family: res (the group's or every coefficient), res_global, res_pair, res_dunn, res_trend. Cells are
# log fold changes of taxa significant in the family (diff); " *" after a value marks a taxon that did not pass the
# sensitivity analysis (diff_robust FALSE).
abc2m_heatmap <- function(tabs, family, p, s) {
  sig_col <- function(d, stem) {
    a <- paste0("diff_robust_", stem); b <- paste0("diff_", stem)
    if (a %in% names(d)) d[[a]] else d[[b]]
  }
  lab <- c(res = "primary analysis", res_global = "global test", res_pair = "pairwise tests", res_dunn = "Dunnett-type tests", res_trend = "trend test")[[family]]
  title <- sprintf("ANCOM-BC2 %s: %s", lab, s$name)
  d <- tabs[[family]]
  if (is.null(d)) return(abc2m_empty_plot(title, "not run"))
  rows <- list()
  if (family %in% c("res", "res_pair", "res_dunn")) {
    stems <- sub("^lfc_", "", grep("^lfc_", names(d), value = TRUE))
    if (family == "res") stems <- if (nzchar(p$group)) paste0(p$group, p$levels[-1]) else setdiff(stems, "(Intercept)")
    for (st in stems) {
      sig <- sig_col(d, st); dif <- d[[paste0("diff_", st)]]
      use <- !is.na(dif) & dif
      if (any(use)) rows[[st]] <- data.frame(taxon = d$taxon[use], column = st, value = d[[paste0("lfc_", st)]][use],
                                             robust = as.character(!is.na(sig[use]) & sig[use]), stringsAsFactors = FALSE)
    }
  } else if (family == "res_global") {
    sig <- if ("diff_robust_abn" %in% names(d)) d$diff_robust_abn else d$diff_abn
    use <- !is.na(d$diff_abn) & d$diff_abn
    st <- paste0(p$group, p$levels[-1])
    r <- tabs$res
    for (c0 in st) if (any(use)) rows[[c0]] <- data.frame(taxon = d$taxon[use], column = c0, value = r[[paste0("lfc_", c0)]][match(d$taxon[use], r$taxon)],
                                                         robust = as.character(!is.na(sig[use]) & sig[use]), stringsAsFactors = FALSE)
  } else {
    sig <- if ("diff_robust_abn" %in% names(d)) d$diff_robust_abn else d$diff_abn
    use <- !is.na(d$diff_abn) & d$diff_abn
    for (c0 in grep("^lfc_", names(d), value = TRUE)) if (any(use)) rows[[c0]] <- data.frame(taxon = d$taxon[use], column = sub("^lfc_", "", c0),
                                                         value = d[[c0]][use], robust = as.character(!is.na(sig[use]) & sig[use]), stringsAsFactors = FALSE)
  }
  df <- do.call(rbind, rows)
  if (is.null(df) || !nrow(df)) return(abc2m_empty_plot(title, sprintf("no taxon with q <= %g", s$alpha)))
  df$taxon <- factor(df$taxon, levels = rev(unique(df$taxon[order(abc2m_bytes(df$column), df$value, method = "radix")])))
  df$column <- factor(df$column, levels = abc2m_bsort(df$column))
  abc2m_heat(df, title, if (family == "res_trend") "level (log fold change against the reference)" else "coefficient")
}

# Waterfall plot (vignette 5.4): per coefficient but the intercept, the log fold changes of the significant taxa (diff)
# with +-SE bars; " *" after a taxon that did not pass the sensitivity analysis (the vignette colours the robust ones)
abc2m_waterfall <- function(tabs, s) {
  d <- tabs$res
  stems <- setdiff(sub("^lfc_", "", grep("^lfc_", names(d), value = TRUE)), "(Intercept)")
  rows <- lapply(stems, function(st) {
    use <- !is.na(d[[paste0("diff_", st)]]) & d[[paste0("diff_", st)]]
    if (!any(use)) return(NULL)
    ss <- d[[paste0("passed_ss_", st)]]
    weak <- if (is.null(ss)) rep(FALSE, sum(use)) else !is.na(ss[use]) & !ss[use]
    data.frame(coefficient = st, taxon = paste0(d$taxon[use], ifelse(weak, " *", "")), lfc = d[[paste0("lfc_", st)]][use],
               se = d[[paste0("se_", st)]][use], weak = weak, stringsAsFactors = FALSE)
  })
  df <- do.call(rbind, rows)
  title <- sprintf("ANCOM-BC2 log fold changes of the taxa with q <= %g: %s", s$alpha, s$name)
  if (is.null(df)) return(abc2m_empty_plot(title, sprintf("no taxon with q <= %g", s$alpha)))
  df$key <- paste(df$coefficient, df$taxon, sep = "\r")
  df$key <- factor(df$key, levels = df$key[order(abc2m_bytes(df$coefficient), -df$lfc, method = "radix")])
  df$coefficient <- factor(df$coefficient, levels = abc2m_bsort(df$coefficient))
  # a turned name starts far to the left of its bar: the left margin is as wide as the longest name, so none is cut
  room <- grid::grobWidth(grid::textGrob(df$taxon, rot = 60, gp = grid::gpar(fontsize = 7)))
  ggplot(df, aes(x = key, y = lfc, fill = lfc > 0)) + geom_col(colour = "black", width = 0.7) +
    geom_errorbar(aes(ymin = lfc - se, ymax = lfc + se), width = 0.2) +
    scale_x_discrete(labels = function(z) sub("^.*\r", "", z)) +
    scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#2166AC"), labels = c(`TRUE` = "positive", `FALSE` = "negative"), name = NULL) +
    facet_wrap(~ coefficient, scales = "free_x") +
    labs(x = NULL, y = "log fold change (natural log) +- SE", title = title,
         caption = if (any(df$weak)) "* significant, but the taxon did not pass the pseudo-count sensitivity analysis (passed_ss FALSE)" else NULL) +
    theme_minimal() + theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7),
                            plot.margin = grid::unit.c(unit(rep(5.5, 3), "pt"), room))
}

abc2m_write_tsv <- function(d, file) utils::write.table(d, file, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

abc2m_save_svg <- function(plot, file, width, height) {
  ggsave(file, plot, width = width, height = height, device = svglite::svglite, limitsize = FALSE)
}
