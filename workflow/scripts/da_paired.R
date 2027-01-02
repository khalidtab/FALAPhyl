# paired_diff: which DA codes can be ranked and run with the subject pairing, the paired design of one comparison (the
# samples the methods get: one per subject and group, a subject's samples in a group summed), and the repair of DAtest's
# paired t-tests and Wilcoxon test on R >= 4.4.
#
# Sourced after da_custom_methods.R by DApair_design.R (checkpoint makeBiomForEffectSizePaired), DApair_effectsize.R
# (spike-in ranking) and DApair_test.R (real data), so the three apply the same rules to the same samples. The unpaired
# scripts do not source it. Base R only: the functions that use DAtest look it up when they are called. The checkpoint
# runs in the phyloseq_vegan_tidyverse environment (R 3.6.3), so this file and da_custom_methods.R must parse and run
# there: no |>, no \(x), no raw strings, and no R >= 4.0 functions in the design functions. tests/test_da_paired.R
# (part 4a) checks the syntax of the files the checkpoint sources.

# ---- What each code needs from a paired two-group comparison (DAtest 2.8.0 pruneTests and DA.<code>) ---------------
# Pair each subject's sample in one group with its sample in the other (paired_design() sums a subject's samples in a
# group, so they get one per subject and group):
.paired_one_per_group <- c("ttt", "ltt", "ltt2", "ttr", "tta", "ttc", "wil", "per", "sam", "adxs")
# DAtest's paired t-tests and Wilcoxon test, broken by R >= 4.4 (see paired_repair_ttests):
.paired_formula_codes <- c("ttt", "ltt", "ltt2", "ttr", "tta", "ttc", "wil")
# DAtest's methods with the subject as random effect or block; DAtest leaves them out below 5 subjects:
.paired_min_subjects <- 5
.paired_mixed <- c("lli", "lli2", "vli", "neb", "poi", "zig", "lia", "lic")
# DAtest's methods with the subject as a fixed term:
.paired_fixed <- c("ds2", "ds2x", "erq", "erq2")
# FALAPhyl's methods with the subject as random effect, in ma3p as fixed effect (they run below 5 subjects, with a WARNING):
.paired_custom_random <- c("abc2", "abc2r", "lin", "ma3a", "ma3p", "CPLM", "ZICP", "ZSCP", "ZACP")
# Codes paired_diff cannot rank, with the reason.
.paired_refused <- c(
  adx  = "DAtest has no paired version of adx (ALDEx2); adxs is FALAPhyl's ALDEx2 with a paired t-test",
  bay  = "DAtest has no paired version of bay (baySeq)",
  ere  = "DAtest has no paired version of ere (edgeR exact test); erq and erq2 take the subject into account",
  ere2 = "DAtest has no paired version of ere2 (edgeR exact test); erq and erq2 take the subject into account",
  msf  = "DAtest has no paired version of msf (metagenomeSeq fitFeatureModel); zig fits the subject as random effect",
  qpo  = "DAtest has no paired version of qpo (quasi-Poisson GLM); poi and neb fit the subject as random effect",
  znb  = "DAtest has no paired version of znb (zero-inflated negative binomial); neb fits the subject as random effect",
  zpo  = "DAtest has no paired version of zpo (zero-inflated Poisson); poi fits the subject as random effect",
  mva  = "mva needs the R package mvabund, which FALAPhyl's DAtest environment does not include",
  aov  = "aov compares more than two groups, and paired_diff compares two groups at a time",
  lao  = "lao compares more than two groups, and paired_diff compares two groups at a time",
  lao2 = "lao2 compares more than two groups, and paired_diff compares two groups at a time",
  aoa  = "aoa compares more than two groups, and paired_diff compares two groups at a time",
  aoc  = "aoc compares more than two groups, and paired_diff compares two groups at a time",
  kru  = "kru compares more than two groups, and paired_diff compares two groups at a time",
  fri  = "DAtest's spike-in leaves fri out when there are two groups, so it cannot be ranked",
  qua  = "DAtest's spike-in leaves qua out when there are two groups, so it cannot be ranked",
  llm  = "DAtest's spike-in leaves llm out when there are two groups, so it cannot be ranked",
  llm2 = "DAtest's spike-in leaves llm2 out when there are two groups, so it cannot be ranked",
  lma  = "DAtest's spike-in leaves lma out when there are two groups, so it cannot be ranked",
  lmc  = "DAtest's spike-in leaves lmc out when there are two groups, so it cannot be ranked",
  lrm  = "DAtest's spike-in leaves lrm out (it needs raw counts, relative = FALSE), so it cannot be ranked",
  lim  = "DAtest's spike-in leaves lim out (it needs raw counts, relative = FALSE), so it cannot be ranked",
  spe  = "spe correlates abundance with a numeric variable, and paired_diff compares two groups",
  pea  = "pea correlates abundance with a numeric variable, and paired_diff compares two groups"
)
# Those with which paired_diff does not start, as with .removed_codes and with a code that does not exist (check_da_codes() in
# rules/DAtest_pair.smk). With the other refused codes it runs, and its ranking leaves them out:
.paired_no_start <- c("kru", "lrm", "llm", "llm2")
# Refused codes that still work in DA_tests (diff compares two groups without pairing):
.paired_unpaired_ok <- c("adx", "bay", "ere", "ere2", "msf", "qpo", "znb", "zpo")
# The R package each built-in code needs (checked in the job scripts, where DAtest's environment is in use):
.paired_packages <- c(ds2 = "DESeq2", ds2x = "DESeq2", erq = "edgeR", erq2 = "edgeR", vli = "edgeR", zig = "metagenomeSeq",
                      lli = "limma", lli2 = "limma", lia = "limma", lic = "limma", sam = "samr", neb = "lme4", poi = "lme4")

# Byte order (the C locale's), in any locale and on R 3.6 (the checkpoint's environment) as on R 4.5: sort(method =
# "radix") stops on non-ASCII text in a non-UTF-8 locale, and the default sort follows the locale.
.sort_bytes <- function(x) {
  b <- x
  Encoding(b) <- "bytes"
  x[order(b, method = "radix")]
}

paired_codes <- function() .sort_bytes(unique(c(.paired_one_per_group, .paired_mixed, .paired_fixed, names(falaphyl_custom_methods))))

# "subj01, subj02, ... (3 more)": the first n of a set of IDs; IDs with surrounding spaces are quoted.
.show_ids <- function(ids, n = 8) {
  ids <- ifelse(grepl("^\\s|\\s$", ids), paste0("'", ids, "'"), ids)
  if (length(ids) <= n) paste(ids, collapse = ", ") else paste0(paste(ids[seq_len(n)], collapse = ", "), ", ... (", length(ids) - n, " more)")
}
.and_list <- function(x) if (length(x) <= 1) x else paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])

# ---- The paired design of one comparison --------------------------------------------------------------------------
# The column of `map` for a config key: the exact name, else its make.names() spelling (read.csv renames "subject ID").
.paired_column <- function(map, name, key, mapping_file) {
  i <- which(colnames(map) == name)
  if (!length(i)) i <- which(colnames(map) == make.names(name))
  if (length(i) != 1) stop("Column '", name, "' (config key ", key, ") is not in the mapping file ", mapping_file,
                           ". Its columns are: ", paste(colnames(map), collapse = ", "), ".", call. = FALSE)
  i
}

# map: the comparison's mapping ({A}!{B}.txt from pairwise_biom.R, as read.csv(sep = "\t") reads it; column 1 = sample
# ID). totals: the read total of each sample of the count table, named by sample ID, in the table's sample order.
# Left out, for every code and in both steps: samples with no subject ID or no reads, and subjects with samples in only
# one of the two groups (they have no within-subject difference).
paired_design <- function(map, totals, group_col, subject_col, comparison, mapping_file = comparison) {
  if (is.null(subject_col) || is.na(subject_col) || !nzchar(subject_col)) {
    stop("paired_diff needs the subject column: set subjectID in the config to the mapping-file column that names ",
         "the subject (for example the patient).", call. = FALSE)
  }
  subject_i <- .paired_column(map, subject_col, "subjectID", mapping_file)
  group_i <- .paired_column(map, group_col, "group", mapping_file)
  ids_map <- trimws(as.character(map[[1]]))
  ids_tab <- names(totals)
  notes <- character()
  if (!identical(ids_map, ids_tab)) {
    dup <- unique(c(ids_map[duplicated(ids_map)], ids_tab[duplicated(ids_tab)]))
    if (length(dup) || !setequal(ids_map, ids_tab)) {
      or_none <- function(ids) if (length(ids)) .show_ids(ids) else "none"
      stop("The samples of the table and of the mapping file ", mapping_file, " differ (only in the table: ",
           or_none(setdiff(ids_tab, ids_map)), "; only in the mapping file: ", or_none(setdiff(ids_map, ids_tab)),
           "; listed more than once: ", or_none(dup), ").", call. = FALSE)
    }
    map <- map[match(ids_tab, ids_map), , drop = FALSE]
    notes <- paste0("NOTE: the rows of ", basename(mapping_file), " were put in the order of the table's samples.")
  }
  group <- as.character(map[[group_i]])
  no_group <- is.na(group) | !nzchar(trimws(group))
  lev <- unique(group[!no_group])          # pairwise_biom.R writes the samples of the first level, then the second
  if (length(lev) != 2 || any(no_group)) {
    stop("The mapping file ", mapping_file, " has ", length(lev), " group(s) in '", group_col, "'",
         if (any(no_group)) paste0(" and ", sum(no_group), " sample(s) with no value there: ", .show_ids(ids_tab[no_group])) else "",
         "; a pairwise comparison has 2 groups.", call. = FALSE)
  }
  subject <- trimws(as.character(map[[subject_i]]))
  subject[is.na(subject)] <- ""
  no_id <- !nzchar(subject)
  no_reads <- !no_id & totals == 0
  ok <- !no_id & !no_reads
  tab <- table(factor(subject[ok], levels = .sort_bytes(unique(subject[ok]))), factor(group[ok], levels = lev))
  both <- rownames(tab)[tab[, 1] > 0 & tab[, 2] > 0]
  keep <- ok & subject %in% both
  repeated <- both[tab[both, 1] > 1 | tab[both, 2] > 1]
  one_group <- setdiff(rownames(tab), both)
  # The methods get one sample per subject and group: a subject's kept samples in a group are summed (paired_counts).
  # unit numbers these subject-and-group units in the order of their first sample, so with one sample each nothing moves.
  key <- paste(match(subject[keep], both), match(group[keep], lev))
  unit <- match(key, unique(key))
  first <- !duplicated(unit)
  structure(list(
    comparison = comparison, group_col = group_col, subject_col = subject_col, levels = lev,
    samples = ids_tab, keep = keep, unit = unit,
    unit_ids = vapply(split(ids_tab[keep], unit), paste, character(1), collapse = "+", USE.NAMES = FALSE),
    group = as.factor(group[keep][first]),         # one per unit; as.factor, as both scripts built the predictor before
    subject = factor(subject[keep][first], levels = .sort_bytes(unique(subject[keep][first]))),
    n_samples = length(keep), n_subjects = nrow(tab), n_paired = length(both), n_units = sum(first),
    one_group = one_group, one_group_level = vapply(one_group, function(s) lev[tab[s, ] > 0][1], character(1)),
    repeated = repeated,
    no_id = ids_tab[no_id], no_reads = ids_tab[no_reads], notes = notes),
    class = "paired_design")
}

# The mapping of one comparison. The sample IDs stay text, and so does a column in which two different texts would become the
# same number: 1.1 and 1.10 are two samples, or two subjects.
.paired_map <- function(mapping_file) {
  map <- utils::read.csv(mapping_file, sep = "\t", stringsAsFactors = FALSE)
  text <- utils::read.csv(mapping_file, sep = "\t", stringsAsFactors = FALSE, colClasses = "character")
  for (v in seq_along(map)) if (v == 1 || length(unique(as.character(map[[v]]))) < length(unique(text[[v]]))) map[[v]] <- text[[v]]
  map
}

# Reads one comparison with base R (no DAtest, no tidyverse) and returns its paired_design.
paired_read_design <- function(table_file, mapping_file, group_col, subject_col) {
  n <- length(strsplit(readLines(table_file, n = 1), "\t", fixed = TRUE)[[1]])
  counts <- utils::read.delim(table_file, check.names = FALSE, row.names = 1, colClasses = c("character", rep(NA, n - 1)))   # samples x features, as pairwise_biom.R writes
  totals <- stats::setNames(rowSums(as.matrix(counts)), trimws(rownames(counts)))
  map <- .paired_map(mapping_file)
  paired_design(map, totals, group_col, subject_col, sub("\\.txt$", "", basename(mapping_file)), mapping_file)
}

# The samples of a comparison with no value in the group column (pairwise_biom.R makes comparisons such as "A!" of them).
paired_no_group <- function(mapping_file, group_col) {
  map <- .paired_map(mapping_file)
  group <- as.character(map[[.paired_column(map, group_col, "group", mapping_file)]])
  trimws(as.character(map[[1]]))[is.na(group) | !nzchar(trimws(group))]
}

# The count table the methods get (features x samples, from the comparison's table): the kept samples, in the table's
# order, with a subject's samples in a group summed into one sample named by their sample IDs joined with "+".
paired_counts <- function(df, d) {
  df <- df[, d$keep, drop = FALSE]
  if (!anyDuplicated(d$unit)) return(df)
  summed <- t(rowsum(t(as.matrix(df)), d$unit, reorder = FALSE))
  colnames(summed) <- d$unit_ids
  as.data.frame(summed)
}

# The design in a few lines, for the logs and paired_design.txt.
format.paired_design <- function(x, ...) {
  reps <- if (x$n_paired == 0) "" else if (length(x$repeated) == 0) "; one sample per subject in each group" else
    paste0("; several samples in a group for ", length(x$repeated), " of them (", .show_ids(x$repeated), "), whose counts ",
           "are summed per group, so the methods get ", x$n_units, " samples, one per subject in each group")
  lines <- c(x$notes, paste0("Paired design of ", x$comparison, " (subject column ", x$subject_col, "): ", sum(x$keep), " of ",
                             x$n_samples, " samples, from the ", x$n_paired, " of ", x$n_subjects,
                             " subjects with samples in both ", x$levels[1], " and ", x$levels[2], reps, "."))
  for (l in x$levels) {
    s <- x$one_group[x$one_group_level == l]
    if (length(s)) lines <- c(lines, paste0("  Left out: ", length(s), " subject(s) with samples in ", l,
                                           " only, so with no within-subject difference: ", .show_ids(s), "."))
  }
  lines <- c(lines, paired_left_out_samples(x))
  if (x$n_paired >= 2 && x$n_paired < .paired_min_subjects) {
    lines <- c(lines, paste0("  WARNING: only ", x$n_paired, " subjects have samples in both ", x$levels[1], " and ",
                             x$levels[2], ". The spike-in shuffles the group labels within each subject, so in 1 of every ",
                             2^(x$n_paired - 1), " runs, on average, it gives back the real labels or the two groups ",
                             "swapped. If ", x$levels[1], " and ", x$levels[2], " really differ, those runs count the real ",
                             "differences as false positives, and every method's FPR and FDR read higher, and its AUC lower, ",
                             "than they should."))
  }
  lines
}

# The "Left out" lines of the samples with no subject or no reads (none: NULL). format() prints them; the checkpoint also
# prints them under a comparison it does not analyse, since they may be why too few subjects have samples in both groups.
paired_left_out_samples <- function(x) {
  c(if (length(x$no_id)) paste0("  Left out: ", length(x$no_id), " sample(s) with no value in the subject column ",
                                x$subject_col, ": ", .show_ids(x$no_id), "."),
    if (length(x$no_reads)) paste0("  Left out: ", length(x$no_reads), " sample(s) with no reads: ", .show_ids(x$no_reads), "."))
}

# Why `code` cannot be ranked (or run) on this design: a character vector, empty when it can.
paired_problems <- function(code, d) {
  if (code %in% names(.removed_codes)) return(.removed_codes[[code]])
  if (code %in% names(.paired_refused)) return(.paired_refused[[code]])
  if (!code %in% paired_codes()) {
    return(paste0("'", code, "' is not a method code that paired_diff knows. Its codes are: ", paste(paired_codes(), collapse = ", ")))
  }
  if (d$n_paired < 2) {
    return(paste0(d$n_paired, " subject(s) have samples in both ", d$levels[1], " and ", d$levels[2],
                  ", so there is no within-subject difference to test"))
  }
  out <- character()
  if (code %in% .paired_mixed && d$n_paired < .paired_min_subjects) {
    out <- c(out, paste0("DAtest evaluates ", code, ", which takes the subject as random effect or block, only with at least ",
                         .paired_min_subjects, " subjects, and ", d$n_paired, " subjects have samples in both ",
                         d$levels[1], " and ", d$levels[2]))
  }
  out
}

# Things the log should say about a design that `code` can run on (WARNING lines; they do not stop the job).
paired_notes <- function(code, d) {
  out <- character()
  if (code %in% .paired_custom_random && d$n_paired < .paired_min_subjects) {
    fixed <- code == "ma3p"
    out <- c(out, paste0(d$n_paired, " subjects have samples in both groups. ", code, " fits the subject as ", if (fixed) "fixed" else "random",
                         " effect, and DAtest leaves its own mixed models out below ", .paired_min_subjects, " subjects: with this ",
                         "few, the ", if (fixed) "model" else "random effect", " is poorly estimated, so treat ", code, "'s p-values with care"))
  }
  if (code == "wil" && d$n_paired <= 5) {
    out <- c(out, paste0("with ", d$n_paired, " pairs, the exact Wilcoxon signed-rank test cannot give a p-value below ",
                         signif(2 / 2^d$n_paired, 3), ", so wil may find little or nothing whatever the data. Tied or zero ",
                         "differences make R use a normal approximation, whose smallest p-value differs (with 5 pairs: ",
                         "0.037 when every difference has the same size, 0.1 with one zero difference)"))
  }
  out
}

# The text of the stop() for `code`, or NULL when problems is empty.
paired_stop_message <- function(code, d, problems) {
  if (!length(problems)) return(NULL)
  if (code %in% names(.removed_codes) || code %in% names(.paired_refused) || !code %in% paired_codes()) {
    todo <- paste0("remove ", code, " from paired_DA_tests",
                   if (code %in% .paired_unpaired_ok) ". It can stay in DA_tests: diff compares the groups without pairing" else "")
  } else if (d$n_paired < 2) {
    todo <- paste0("paired_diff analyses only comparisons with at least 2 such subjects; the checkpoint ",
                   "makeBiomForEffectSizePaired leaves the others out (see paired_design.txt)")
  } else {
    todo <- paste0("remove ", code, " from paired_DA_tests, with ", .and_list(setdiff(.paired_mixed, code)),
                   " if they are listed (DAtest leaves them out the same way)")
  }
  paste0("paired_diff cannot use ", code, " for ", d$group_col, " ", d$comparison, ":\n  - ",
         paste(problems, collapse = ".\n  - "), ".\nWhat to do: ", todo, ".")
}

# In the job scripts, after the design lines: stop with the reason, or print the WARNING lines. In the spike-in step (scoring),
# DAtest leaves a method out that it does not run with pairs or on so few subjects, and ranks the others: there, such a method
# cannot be scored (stop_unscored()), which is no error. An unknown code, or too few pairs for any method, is one.
paired_check_job <- function(code, d, scoring = FALSE) {
  problems <- paired_problems(code, d)
  if (scoring && length(problems) && (code %in% names(.paired_refused) || code %in% .paired_mixed && d$n_paired >= 2)) stop_unscored(paste(problems, collapse = "; "))
  msg <- paired_stop_message(code, d, problems)
  if (!is.null(msg)) stop(msg, call. = FALSE)
  for (note in paired_notes(code, d)) message("WARNING: ", note, ".")
  invisible(TRUE)
}

# In the job scripts only (the checkpoint's environment does not have DAtest's packages).
paired_check_packages <- function(code) {
  pkg <- .paired_packages[code]
  if (!is.na(pkg) && !nzchar(system.file(package = pkg))) {
    stop(code, " needs the R package ", pkg, ", which is not installed in the DAtest environment. Remove ", code,
         " from paired_DA_tests.", call. = FALSE)
  }
  invisible(TRUE)
}

paired_runs <- function(x) {
  n <- suppressWarnings(as.numeric(x))
  if (length(n) != 1 || is.na(n) || n < 1 || n != round(n))
    stop("--runs must be a whole number of at least 1 (config key paired_DA_runs), not '", x, "'.", call. = FALSE)
  as.integer(n)
}

# ---- DAtest's paired t-tests and Wilcoxon test on R >= 4.4 ---------------------------------------------------------
.paired_formula_call <- function(code) paste0(if (code == "wil") "wilcox.test" else "t.test", "(x ~ predictor, paired = TRUE, ...)")

paired_check_datest <- function() {
  ns <- asNamespace("DAtest")
  what <- character()
  if (!identical(environmentName(parent.env(ns)), "imports:DAtest")) what <- "its namespace has no imports environment"
  for (code in .paired_formula_codes) {
    f <- get0(paste0("DA.", code), envir = ns, inherits = FALSE)
    body_text <- if (is.function(f)) gsub("\\s+", " ", paste(deparse(body(f)), collapse = " ")) else ""
    if (!grepl(.paired_formula_call(code), body_text, fixed = TRUE)) {
      what <- c(what, paste0("DA.", code, " no longer calls ", .paired_formula_call(code)))
    }
  }
  if (length(what)) {
    stop("FALAPhyl's repair of DAtest's paired t-tests and Wilcoxon test (da_paired.R) was written for DAtest 2.8.0, ",
         "and this DAtest (", as.character(utils::packageVersion("DAtest")), ") differs: ", paste(what, collapse = "; "),
         ". The repair must be checked against this DAtest before paired_diff can run.", call. = FALSE)
  }
  invisible(TRUE)
}

.paired_split_test <- function(test_fun) {
  force(test_fun)
  function(formula, ...) {
    mf <- stats::model.frame(formula, na.action = stats::na.omit)
    if (ncol(mf) != 2L) stop("paired formula test: expected <response> ~ <group>")
    g <- factor(mf[[2L]])
    if (nlevels(g) != 2L) stop("grouping factor must have exactly 2 levels")
    parts <- split(mf[[1L]], g)
    test_fun(x = parts[[1L]], y = parts[[2L]], ...)
  }
}

paired_restore_formula_tests <- function() {
  ns <- asNamespace("DAtest")
  imp <- parent.env(ns)
  if (!identical(environmentName(imp), "imports:DAtest")) return(FALSE)
  for (test in c("t.test", "wilcox.test")) {
    if (!exists(test, envir = imp, inherits = FALSE)) return(FALSE)
    current <- get(test, envir = imp, inherits = FALSE)
    if (isTRUE(attr(current, "falaphyl_paired_formula"))) next
    generic <- get(test, envir = asNamespace("stats"))
    if (!identical(current, generic)) return(FALSE)
    wrapper <- function(x, ...) {
      if (inherits(x, "formula") && "paired" %in% names(list(...))) paired_test(x, ...) else generic(x, ...)
    }
    environment(wrapper) <- list2env(list(generic = generic, paired_test = .paired_split_test(generic)), parent = ns)
    attr(wrapper, "falaphyl_paired_formula") <- TRUE
    done <- tryCatch({ unlockBinding(test, imp); assign(test, wrapper, envir = imp); lockBinding(test, imp); TRUE },
                     error = function(e) FALSE)
    if (!done) return(FALSE)
  }
  TRUE
}

paired_selftest <- function(installed) {
  force(installed)
  subj <- c("s3", "s1", "s2", "s4", "s5", "s3", "s6", "s1", "s2", "s6", "s4", "s5")
  grp  <- c("A",  "B",  "A",  "B",  "A",  "B",  "A",  "A",  "B",  "B",  "A",  "B")
  ct <- rbind(f1 = c(11, 24, 13, 31, 17, 29, 12, 10, 26, 33, 14, 40),
              f2 = c(50, 41, 47, 52, 44, 35, 60, 58, 43, 48, 39, 51))
  colnames(ct) <- paste0("x", seq_len(ncol(ct)))
  by_subject <- function(v, g) v[grp == g][order(subj[grp == g])]
  expected <- t(apply(ct, 1, function(v) {
    d <- by_subject(v, "A") - by_subject(v, "B"); n <- length(d)
    V <- sum(rank(abs(d))[d > 0])
    c(ttt = 2 * stats::pt(-abs(mean(d) / (stats::sd(d) / sqrt(n))), n - 1),
      wil = min(1, 2 * (if (V > n * (n + 1) / 4) stats::psignrank(V - 1, n, lower.tail = FALSE) else stats::psignrank(V, n))),
      welch = stats::t.test(v[grp == "A"], v[grp == "B"])$p.value)
  }))
  versions <- paste0(" with DAtest ", as.character(utils::packageVersion("DAtest")), " on ", R.version.string)
  copies <- list(namespace = asNamespace("DAtest"))
  if ("package:DAtest" %in% search()) copies$attached <- as.environment("package:DAtest")
  for (where in names(copies)) for (leg in c("ttt", "wil", "welch")) {
    code <- if (leg == "welch") "ttt" else leg
    f <- get(paste0("DA.", code), envir = copies[[where]])
    got <- if (leg == "welch") suppressWarnings(f(ct, predictor = factor(grp), relative = FALSE)) else
      suppressWarnings(f(ct, predictor = factor(grp), paired = factor(subj, levels = unique(subj)), relative = FALSE))
    got <- got$pval[match(rownames(ct), got$Feature)]
    if (anyNA(got) || max(abs(got - expected[, leg])) > 1e-10) {
      if (leg == "welch") {
        stop("Self-check failed: DAtest's unpaired ttt (", where, " copy) gave p = ", paste(signif(got, 6), collapse = ", "),
             " where Welch's t-test gives ", paste(signif(expected[, leg], 6), collapse = ", "), ". FALAPhyl's repair of ",
             "DAtest's paired tests must leave its unpaired tests unchanged, and does not", versions, ", so the paired ",
             paste(.paired_formula_codes, collapse = ", "), " codes cannot be trusted. Remove them from paired_DA_tests, ",
             "and report this to the FALAPhyl maintainers.", call. = FALSE)
      }
      stop("Self-check failed: DAtest's paired ", code, " (", where, " copy) gave p = ", paste(signif(got, 6), collapse = ", "),
           " where a paired ", if (code == "wil") "Wilcoxon signed-rank" else "t", " test gives ",
           paste(signif(expected[, leg], 6), collapse = ", "), ". ",
           if (installed) "FALAPhyl's repair of DAtest's paired tests was installed but does not work" else
             "FALAPhyl's repair of DAtest's paired tests could not be installed (DAtest's imports differ from 2.8.0)",
           versions, ", so the paired ", paste(.paired_formula_codes, collapse = ", "), " codes cannot be trusted. ",
           "Remove them from paired_DA_tests, or use the DAtest and R versions of the FALAPhyl environment.", call. = FALSE)
    }
  }
  message("Self-check passed: DAtest's paired ttt and wil give the paired t-test and Wilcoxon signed-rank p-values, and ",
          "its unpaired ttt Welch's (", if (installed) "with FALAPhyl's repair of the paired formula tests" else
            "without FALAPhyl's repair", "; DAtest ", as.character(utils::packageVersion("DAtest")), ", ", R.version.string, ").")
  invisible(TRUE)
}

paired_repair_ttests <- function() {
  paired_check_datest()
  installed <- paired_restore_formula_tests()
  paired_selftest(installed)
}

# ---- Checks on the spike-in output before it is written -------------------------------------------------------------
paired_check_results <- function(res, code) {
  if (!code %in% .paired_formula_codes) return(invisible(TRUE))
  flat <- vapply(res$results, function(r) !is.null(r[[code]]) && isTRUE(all(r[[code]]$pval == 1)), logical(1))
  if (any(flat)) stop("Paired ", code, " gave no p-value in ", sum(flat), " of ", length(flat), " spike-in runs (every ",
                      "feature had p = 1): DAtest's paired t.test()/wilcox.test() calls failed (see da_paired.R).", call. = FALSE)
  invisible(TRUE)
}

paired_check_table <- function(tab, code, runs, effect_size = NA) {
  tab <- as.data.frame(tab)
  need <- c("Method", "AUC", "FPR", "FDR", "Power", "Run")
  if (!all(need %in% colnames(tab)) || nrow(tab) == 0)
    stop("The spike-in table of ", code, " has no rows or lacks ", paste(setdiff(need, colnames(tab)), collapse = ", "), ".", call. = FALSE)
  if (nrow(tab) < runs) message("WARNING: ", code, " gave results in ", nrow(tab), " of ", runs,
                                " spike-in runs; DAtest dropped the others (see the log above).")
  if (length(unique(tab$Method)) > 1) message("WARNING: ", code, " has more than one Method label (",
                                             paste(unique(tab$Method), collapse = "; "), "); the plots show each label as a method.")
  flat <- tab$AUC == 0.5 & tab$Power == 0 & tab$FPR == 0 & tab$FDR == 0
  if (isTRUE(all(flat)) && !isTRUE(effect_size == 1)) {   # with the effect size 1 nothing is spiked, and a method that finds nothing is right
    msg <- paste0(code, " gave the same p-value for every feature in all ", nrow(tab), " spike-in runs (AUC 0.5, Power 0, ",
                  "FPR 0, FDR 0): it tested nothing, and its score of 0 would rank above methods that work.")
    if (code %in% .paired_formula_codes) stop(msg, " The paired t-test repair did not reach DAtest's tests (they must run ",
                                              "with cores = 1).", call. = FALSE)
    message("WARNING: ", msg, " Check the log for its errors.")
  }
  message(code, ": ", nrow(tab), " of ", runs, " spike-in runs scored.")
  tab
}

paired_no_tests_message <- function(code) {
  paste0("DAtest left ", code, " out of this comparison (\"No tests to run!\") although FALAPhyl's paired checks passed, so ",
         "the code lists in da_paired.R do not match DAtest ", as.character(utils::packageVersion("DAtest")), ". Remove ",
         code, " from paired_DA_tests.")
}
