# Task 4: QC report (qc_report.R) and decontam (decontam.R)
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))
.libPaths(c(test_lib, .libPaths()))

tsv  <- file.path(root, "tests", "data", "test.tsv")
map  <- file.path(root, "tests", "data", "test.txt")
dtsv <- file.path(root, "tests", "data", "test_decontam.tsv")
dmap <- file.path(root, "tests", "data", "test_decontam.txt")
qc   <- file.path(root, "workflow", "scripts", "qc_report.R")
dc   <- file.path(root, "workflow", "scripts", "decontam.R")
tmp  <- tempfile("qcdecontam"); dir.create(tmp)

read_counts <- function(f) {   # features x samples, `biom convert --to-tsv` layout (comment line optional)
  l <- readLines(f, warn = FALSE)
  as.matrix(read.delim(text = l[!grepl("^# ", l)], check.names = FALSE, row.names = 1, quote = "", comment.char = ""))
}
write_counts <- function(m, f) {
  writeLines("# Constructed from biom file", f)
  suppressWarnings(write.table(cbind(`#OTU ID` = rownames(m), as.data.frame(m, check.names = FALSE)), f, sep = "\t",
                               quote = FALSE, row.names = FALSE, append = TRUE))
}
read_out <- function(f) read.delim(f, check.names = FALSE, quote = "", comment.char = "", stringsAsFactors = FALSE)
err_of <- function(r) paste(c(r$stderr, r$stdout), collapse = " ")

# ---- QC report ----------------------------------------------------------------
abund <- c("0", "0.001"); reads <- c("0", "1", "5", "1000"); samples <- c("0", "2", "50", "61")
qc_files <- file.path(tmp, c("depth_summary.tsv", "DA_filter_effect.tsv", "depth_histogram.svg", "rarefaction_curves.svg"))
run_qc <- function(input = tsv, groups = "condition", mapping = map) {
  unlink(qc_files)
  run_script(qc, c("-i", shQuote(input), "-m", shQuote(mapping), "-g", shQuote(groups), "-n", "20",
                   "-a", paste(abund, collapse = ","), "-r", paste(reads, collapse = ","), "-s", paste(samples, collapse = ","),
                   "-d", shQuote(qc_files[1]), "-f", shQuote(qc_files[2]), "-p", shQuote(qc_files[3]), "-c", shQuote(qc_files[4]),
                   "-x", "8", "-y", "5"))
}

r <- run_qc(groups = "condition,batch")
expect(r$status == 0, paste("qc_report.R failed:", err_of(r)))
counts <- read_counts(tsv)

# 1. depth summary: one row per sample (60) with reads, observed features and Good's coverage
ds <- read_out(qc_files[1])
expect(nrow(ds) == 60, paste("depth_summary should have 60 rows, has", nrow(ds)))
expect(identical(colnames(ds), c("SampleID", "reads", "observed_features", "goods_coverage")), "depth_summary columns")
expect(identical(ds$SampleID, colnames(counts)), "depth_summary must list the samples in table order")
expect(all(ds$reads == colSums(counts)), "reads must be the column sums")
expect(all(ds$observed_features == colSums(counts > 0)), "observed_features must count the non-zero features")
expect(isTRUE(all.equal(ds$goods_coverage, unname(1 - colSums(counts == 1) / colSums(counts)), tolerance = 1e-6)),
       "Good's coverage must be 1 - singletons / reads")

# 2. plots written
for (f in qc_files[3:4]) {
  expect(file.exists(f) && file.size(f) > 5000, paste(basename(f), "not written"))
  expect(any(grepl("<svg", readLines(f, n = 5, warn = FALSE))), paste(basename(f), "is not an svg"))
}

# 3. DA filter effect: one row per DA_minabund x DA_minread x DA_minsample, numbers identical to DAtest::preDA
fe <- read_out(qc_files[2])
expect(nrow(fe) == length(abund) * length(reads) * length(samples), paste("DA_filter_effect should have one row per combination, has", nrow(fe)))
expect(identical(colnames(fe), c("minabund", "minread", "minsample", "features_total", "features_kept", "features_in_Others",
                                 "pct_reads_retained", "note")), "DA_filter_effect columns")
combos <- unique(paste(fe$minabund, fe$minread, fe$minsample))
expect(length(combos) == nrow(fe), "duplicated combinations in DA_filter_effect")
expect(setequal(combos, apply(expand.grid(abund, reads, samples, stringsAsFactors = FALSE), 1, paste, collapse = " ")),
       "DA_filter_effect must cover every combination as given in the config")
suppressWarnings(suppressMessages(requireNamespace("DAtest", quietly = TRUE)))
df <- as.data.frame(counts)                       # DA_test.R hands preDA a features x samples data.frame
branches <- character()
for (i in seq_len(nrow(fe))) {
  a <- as.numeric(fe$minabund[i]); rd <- as.numeric(fe$minread[i]); s <- as.numeric(fe$minsample[i])
  lab <- paste("combination", fe$minabund[i], fe$minread[i], fe$minsample[i])
  expect(fe$features_total[i] == nrow(counts), paste(lab, "features_total"))
  if (a == 0 && rd == 0 && s == 0) {             # DA_test.R skips preDA when all three are 0
    expect(fe$features_kept[i] == nrow(counts) && fe$features_in_Others[i] == 0 && fe$pct_reads_retained[i] == 100,
           paste(lab, "all-zero shortcut keeps everything"))
    expect(grepl("skips preDA", fe$note[i]), paste(lab, "note must say preDA is skipped"))
    branches <- c(branches, "skip"); next
  }
  res <- tryCatch(suppressMessages(DAtest::preDA(df, min.samples = s, min.reads = rd, min.abundance = a)), error = function(e) e)
  if (inherits(res, "error")) {
    expect(grepl(conditionMessage(res), fe$note[i], fixed = TRUE), paste(lab, "note must carry preDA's error:", conditionMessage(res)))
    branches <- c(branches, conditionMessage(res))
    if (grepl("No features", conditionMessage(res))) expect(fe$features_kept[i] == nrow(counts) && fe$features_in_Others[i] == 0, paste(lab, "no exclusion"))
    if (grepl("All features", conditionMessage(res))) expect(fe$features_kept[i] == 0 && fe$pct_reads_retained[i] == 0, paste(lab, "all excluded"))
  } else {
    kept <- setdiff(rownames(res), "Others")
    expect(fe$features_kept[i] == length(kept), paste(lab, "features_kept differs from preDA:", fe$features_kept[i], "vs", length(kept)))
    expect(fe$features_in_Others[i] == nrow(counts) - length(kept), paste(lab, "features_in_Others differs from preDA"))
    pct <- 100 * sum(res[kept, ]) / sum(counts)
    expect(abs(fe$pct_reads_retained[i] - pct) < 1e-3, paste(lab, "pct_reads_retained differs from preDA:", fe$pct_reads_retained[i], "vs", pct))
    expect(is.na(fe$note[i]) || fe$note[i] == "", paste(lab, "ok row should have no note"))
    branches <- c(branches, "ok")
  }
}
expect(all(c("skip", "ok", "No features to group!", "All features would be grouped as 'Others'!") %in% branches),
       "the test grid must exercise every preDA branch")

# 4. a feature already named "Others" makes preDA stop; the table says so
oth <- counts; rownames(oth)[1] <- "Others"
othf <- file.path(tmp, "others.tsv"); write_counts(oth, othf)
r <- run_qc(input = othf)
expect(r$status == 0, paste("qc_report.R failed on a table with an 'Others' feature:", err_of(r)))
fe <- read_out(qc_files[2])
nz <- !(fe$minabund == "0" & fe$minread == "0" & fe$minsample == "0")
expect(all(grepl("already a feature named 'Others'", fe$note[nz])), "the 'Others' clash must be reported for every filtering combination")

# 5. a group column that is not in the mapping file stops with the column and the config key
r <- run_qc(groups = "condition,not_a_col")
expect(r$status != 0, "an unknown group column must fail")
expect(grepl("not_a_col", err_of(r)) && grepl("group", err_of(r)), "error must name the column and the config key group")
expect(!any(file.exists(qc_files)), "no QC output on error")

# 5b. a value that is not a number names its config key, also when another list is empty ('' = DA_minabund: [])
r <- run_script(qc, c("-i", shQuote(tsv), "-m", shQuote(map), "-g", "condition", "-n", "20", "-a", "''", "-r", "5,abc", "-s", "2",
                      "-d", shQuote(qc_files[1]), "-f", shQuote(qc_files[2]), "-p", shQuote(qc_files[3]), "-c", shQuote(qc_files[4])))
expect(r$status != 0 && grepl("DA_minread", err_of(r)) && grepl("'abc'", err_of(r)), paste("a non-numeric DA_minread must name the key:", err_of(r)))
expect(!any(file.exists(qc_files)), "no QC output on a non-numeric DA value")

# ---- decontam -----------------------------------------------------------------
dcounts <- read_counts(dtsv)
contam <- rownames(dcounts)[11:12]                # planted contaminants
blanks <- grep("^BLANK", colnames(dcounts), value = TRUE)
run_dc <- function(method, input = dtsv, mapping = dmap, neg = "neg_control", conc = "dna_conc", tag = method, value = "yes") {
  out <- file.path(tmp, paste0(tag, c("_scores.tsv", "_clean.tsv", "_clean.txt")))
  unlink(out)
  r <- run_script(dc, c("-i", shQuote(input), "-m", shQuote(mapping), "-t", method, "-n", shQuote(neg), "-v", value,
                        "-c", shQuote(conc), "-p", "0.1", "-s", shQuote(out[1]), "-o", shQuote(out[2]), "-b", shQuote(out[3])))
  r$files <- out
  r
}
flagged_ok <- function(r, label) {
  expect(r$status == 0, paste(label, "failed:", err_of(r)))
  sc <- read_out(r$files[1])
  expect(identical(colnames(sc), c("Feature", "p", "contaminant", "prev_neg", "prev_pos")), paste(label, "score columns"))
  expect(nrow(sc) == nrow(dcounts), paste(label, "must score every feature"))
  hit <- sc$Feature[sc$contaminant]
  expect(all(contam %in% hit), paste(label, "must flag both planted contaminants; flagged:", paste(hit, collapse = " | ")))
  expect(length(setdiff(hit, contam)) <= 2, paste(label, "flags more than 2 other features"))
  expect(all(sc$prev_neg[sc$Feature %in% contam] == length(blanks)), paste(label, "contaminants are in every blank"))
  invisible(sc)
}

# 6. prevalence flags both planted contaminants and at most 2 other features. In the fixture the contaminants are in
#    all 60 true samples as well as the 4 blanks, and decontam's prevalence test cannot separate a feature found in
#    every sample (it scores p = 0.5), so here they are kept in 20 of the 60 true samples only (absent from S21-S60).
prev_counts <- dcounts; prev_counts[contam, sprintf("S%02d", 21:60)] <- 0
prevf <- file.path(tmp, "prevalence.tsv"); write_counts(prev_counts, prevf)
sc <- flagged_ok(run_dc("prevalence", input = prevf), "prevalence")
expect(all(sc$prev_pos[sc$Feature %in% contam] == 20), "prev_pos counts the true samples with the feature")

# 7. frequency and combined flag both planted contaminants (and at most 2 others) on the unchanged fixture
flagged_ok(run_dc("frequency"), "frequency")
r <- run_dc("combined"); sc <- flagged_ok(r, "combined")

# 7b. frequency without negative controls (neg_column ""): runs on the 60-sample fixture, keeps every sample and the mapping
rf <- run_dc("frequency", input = tsv, mapping = map, neg = "", tag = "noblank")
expect(rf$status == 0, paste("frequency without neg_column failed:", err_of(rf)))
scf <- read_out(rf$files[1])
expect(all(is.na(scf$prev_neg)) && all(contam %in% scf$Feature[scf$contaminant]), "frequency without blanks: prev_neg NA and both contaminants flagged")
expect(ncol(read_counts(rf$files[2])) == 60 && identical(readLines(rf$files[3]), readLines(map)), "frequency without blanks keeps every sample")

# 8. the cleaned table has no blanks and no contaminants; the cleaned mapping has no blanks and is otherwise unchanged
clean <- read_counts(r$files[2])
expect(!any(blanks %in% colnames(clean)), "the cleaned table still has blank samples")
expect(ncol(clean) == 60 && setequal(colnames(clean), setdiff(colnames(dcounts), blanks)), "the cleaned table must keep the 60 true samples")
expect(!any(sc$Feature[sc$contaminant] %in% rownames(clean)), "the cleaned table still has contaminants")
expect(all(rowSums(clean) > 0), "the cleaned table must not keep features with no reads")
expect(all(clean == dcounts[rownames(clean), colnames(clean)]), "counts must not change")
orig_lines <- readLines(dmap); clean_lines <- readLines(r$files[3])
expect(identical(clean_lines, orig_lines[!grepl("^BLANK", orig_lines)]), "the cleaned mapping must be the original without the blank rows")

# 9. config errors stop with the column and the config key, and write nothing
r <- run_dc("prevalence", neg = "not_a_col", tag = "e1")
expect(r$status != 0 && grepl("not_a_col", err_of(r)) && grepl("neg_column", err_of(r)), "unknown neg_column must name the column and the key")
r <- run_dc("frequency", conc = "nope", tag = "e2")
expect(r$status != 0 && grepl("nope", err_of(r)) && grepl("conc_column", err_of(r)), "unknown conc_column must name the column and the key")
nmap <- file.path(tmp, "na_conc.txt"); m <- readLines(dmap)
b1 <- startsWith(m, "BLANK1\t"); v <- strsplit(m[b1], "\t")[[1]]; v[match("dna_conc", strsplit(m[1], "\t")[[1]])] <- "NA"
m[b1] <- paste(v, collapse = "\t"); writeLines(m, nmap)   # BLANK1 loses its dna_conc
r <- run_dc("combined", mapping = nmap, tag = "e3")
expect(r$status != 0 && grepl("BLANK1", err_of(r)) && grepl("conc_column", err_of(r)), "a missing concentration must name the sample and the key")
r <- run_dc("prevalence", input = tsv, mapping = map, tag = "e4")
expect(r$status != 0 && grepl("negative control", err_of(r)), "prevalence without negative controls must fail clearly")
r <- run_dc("bogus", tag = "e5")
expect(r$status != 0 && grepl("method", err_of(r)), "an unknown method must fail")
zb <- dcounts; zb[, blanks] <- 0; zbf <- file.path(tmp, "zero_blanks.tsv"); write_counts(zb, zbf)
r <- run_dc("prevalence", input = zbf, tag = "e6")   # blanks without reads would silently flag nothing
expect(r$status != 0 && grepl("negative control", err_of(r)), "negative controls without reads must fail clearly")
for (t in paste0("e", 1:6)) expect(!any(file.exists(file.path(tmp, paste0(t, c("_scores.tsv", "_clean.tsv", "_clean.txt"))))),
                                     paste("no decontam output on error", t))

# 10. a true sample whose reads are all contaminants (S07 keeps only the two planted contaminants) is dropped from the
#     cleaned table and the cleaned mapping, and the log names it; it used to stay in both with 0 reads, and the
#     pipeline then analysed an empty sample (Observed 0, InvSimpson Inf)
s07 <- dcounts; s07[setdiff(rownames(s07), contam), "S07"] <- 0
s07f <- file.path(tmp, "s07.tsv"); write_counts(s07, s07f)
r <- run_dc("frequency", input = s07f, tag = "s07")
flagged_ok(r, "frequency with S07 all contaminants")
cl <- read_counts(r$files[2])
expect(!"S07" %in% colnames(cl) && ncol(cl) == 59, "a sample left with no reads must be dropped from the cleaned table")
expect(all(colSums(cl) > 0), "the cleaned table must not keep samples with no reads")
expect(identical(readLines(r$files[3]), orig_lines[!grepl("^(BLANK|S07\t)", orig_lines)]),
       "the cleaned mapping must lose the blanks and S07, and nothing else")
expect(any(grepl("S07", r$stderr)), "the log must name the sample left with no reads")

# 11. when no true sample has reads left, decontam stops instead of writing an empty table
tiny <- matrix(0, 2, 10, dimnames = list(c("C1", "C2"), c(paste0("B", 1:4), paste0("T", 1:6))))
tiny[, 1:4] <- 50; tiny["C1", paste0("T", 1:3)] <- 100; tiny["C2", paste0("T", 4:6)] <- 100   # both in every blank
tinyf <- file.path(tmp, "tiny.tsv"); write_counts(tiny, tinyf)
tinym <- file.path(tmp, "tiny.txt")
writeLines(c("#SampleID\tneg_control\tdna_conc", paste0(colnames(tiny), "\t", rep(c("yes", "no"), c(4, 6)), "\t1")), tinym)
r <- run_dc("prevalence", input = tinyf, mapping = tinym, tag = "e7")
expect(r$status != 0 && grepl("No true sample has reads left", err_of(r)), paste("no sample left with reads must fail clearly:", err_of(r)))
expect(!any(file.exists(r$files)), "no decontam output when no sample is left")

# 11b. frequency needs no negative controls, but when neg_column marks some, they leave the table. A neg_value that no
#      sample has (YES for yes) stops the run and names the values: the blanks would stay in the cleaned table. When the
#      column has one value only (no blanks at all; QIIME 2's row of column types is no value), a warning is enough.
r <- run_dc("frequency", value = "YES", tag = "e8")
expect(r$status != 0 && grepl("No sample has neg_control = 'YES' (config keys decontam: neg_column, neg_value); the column has: no, yes.", err_of(r), fixed = TRUE) &&
       !any(file.exists(r$files)), paste("frequency with a neg_value that no sample has:", err_of(r)))
l <- readLines(map); typed <- file.path(tmp, "typed.txt")
writeLines(append(l, paste(c("#q2:types", rep("categorical", lengths(strsplit(l[1], "\t")) - 1)), collapse = "\t"), 1), typed)
r <- run_dc("frequency", input = tsv, mapping = typed, tag = "no_blanks")
expect(r$status == 0 && any(grepl("WARNING: No sample has neg_control = 'yes' (config keys decontam: neg_column, neg_value); the column has: no.", r$stderr, fixed = TRUE)) &&
       ncol(read_counts(r$files[2])) == 60, paste("frequency without blanks and with neg_column must warn:", err_of(r)))

# 11c. IDs that look like numbers stay as the files have them (samples 1.1 and 1.10, features 0001, 0002 ...), a row of
#      column types (QIIME 2's #q2:types) is no sample, and column names may have a space or brackets: the results are those
#      of the plain files with the IDs exchanged
num <- setNames(sprintf("%d.%d", (seq_along(colnames(dcounts)) - 1) %/% 10 + 1, (seq_along(colnames(dcounts)) - 1) %% 10 + 1), colnames(dcounts))
code <- setNames(sprintf("%04d", seq_len(nrow(dcounts))), rownames(dcounts))
odd <- dcounts; dimnames(odd) <- list(code, num); oddf <- file.path(tmp, "odd.tsv"); write_counts(odd, oddf)
cells <- strsplit(readLines(dmap), "\t"); types <- c("#q2:types", rep("categorical", length(cells[[1]]) - 1))
cells[[1]][match(c("condition", "neg_control", "dna_conc"), cells[[1]])] <- c("study arm", "neg control", "DNA conc (ng)")
oddm <- file.path(tmp, "odd.txt")
writeLines(vapply(c(cells[1], list(types), lapply(cells[-1], function(x) c(num[[x[1]]], x[-1]))), paste, "", collapse = "\t"), oddm)
expect(run_qc(input = dtsv, mapping = dmap)$status == 0, "qc_report.R failed on the table with blanks"); plain <- list(read_out(qc_files[1]), read_out(qc_files[2]))
r <- run_qc(input = oddf, mapping = oddm, groups = "study arm")
expect(r$status == 0, paste("qc_report.R failed on IDs like 1.10:", err_of(r)))
got <- read.delim(qc_files[1], colClasses = c(SampleID = "character")); plain[[1]]$SampleID <- unname(num[plain[[1]]$SampleID])
expect(identical(got, plain[[1]]) && identical(read_out(qc_files[2]), plain[[2]]), "the QC tables must have the same numbers for IDs like 1.10")
ref <- run_dc("combined"); r <- run_dc("combined", input = oddf, mapping = oddm, neg = "neg control", conc = "DNA conc (ng)", tag = "odd")
expect(r$status == 0, paste("decontam.R failed on IDs like 1.10:", err_of(r)))
got <- read.delim(r$files[1], colClasses = c(Feature = "character")); want <- read_out(ref$files[1]); want$Feature <- unname(code[want$Feature])
expect(isTRUE(all.equal(got[order(got$Feature), ], want[order(want$Feature), ], check.attributes = FALSE)), "the scores must be the same, with the features named as in the table (0001, not 1)")
cl <- strsplit(readLines(r$files[2]), "\t"); clean <- read_counts(ref$files[2])
expect(identical(cl[[1]][-1], unname(num[colnames(clean)])) && identical(vapply(cl[-1], `[`, "", 1), unname(code[rownames(clean)])),
       "the cleaned table must have the IDs of the table, for its samples and its features")
expect(identical(readLines(r$files[3]), readLines(oddm)[!sub("\t.*", "", readLines(oddm)) %in% num[blanks]]), "the cleaned mapping file must lose the rows of the blanks only")

# 11d. a cell in double quotes can have line ends in it (Alt+Enter in Excel), in the row of a blank and in that of a sample:
#      all lines of a row are left out or stay together. The IDs are in double quotes, as R's write.table() writes them
rows <- readLines(dmap); id <- sub("\t.*", "", rows); notes <- ifelse(seq_along(rows) == 1, "\"note\n(free text)\"", "standard"); notes[id %in% c(blanks[1], "S05")] <- "\"first line\n\nthird \"\"line\"\"\""
rows <- sub("^([^\t]*)", "\"\\1\"", rows); cellm <- file.path(tmp, "cells.txt"); writeLines(paste(rows, notes, sep = "\t"), cellm)
r <- run_dc("prevalence", mapping = cellm, tag = "cells")
expect(r$status == 0, paste("decontam.R failed on cells with line ends:", err_of(r)))
expect(identical(readLines(r$files[3]), unlist(strsplit(paste(rows, notes, sep = "\t")[!id %in% blanks], "\n"))), "the cleaned mapping file must lose the whole rows of the blanks, and keep the others whole")

#      The same file as Excel on Windows saves it (Windows-1252), with accents in the names and the values of the columns in use, in a column that no setting names, and in the ID of a
#      sample that is not in the table: the results are those of the file in UTF-8, the cleaned mapping file is in UTF-8, as the targets after it need it, and the log has a NOTE
saved_as <- function(enc, lines) { f <- file.path(tmp, paste0(enc, ".txt")); writeLines(iconv(lines, "UTF-8", enc), f, useBytes = TRUE); f }
noted <- function(r, enc) sum(grepl("^NOTE: .* is not in UTF-8, so it was read as Windows-1252", r$stderr)) == (enc != "UTF-8")
accented <- c(gsub("\tno\t", "\tno \u2013 r\u00e9plicat\t", gsub("standard", "Crohn\u2019s", readLines(cellm), fixed = TRUE), fixed = TRUE), "Contr\u00f4le\tA")
accented[1] <- sub("dna_conc", "DNA (ng/\u00b5l)", sub("neg_control", "contr\u00f4le", accented[1], fixed = TRUE), fixed = TRUE)
got <- lapply(c("UTF-8", "CP1252"), function(enc) {
  w <- run_dc("combined", mapping = saved_as(enc, accented), neg = "contr\u00f4le", conc = "DNA (ng/\u00b5l)", tag = enc)
  expect(w$status == 0 && noted(w, enc), paste("decontam.R on a file with accents in", enc, "failed:", err_of(w)))
  lapply(w$files, readLines)
})
expect(identical(got[[1]][1:2], lapply(ref$files[1:2], readLines)) && all(iconv(c("Contr\u00f4le\tA", "(free text)\""), "UTF-8", "UTF-8", mark = FALSE) %in% got[[1]][[3]]), "accents in the mapping file must not change the results of decontam")
expect(identical(got[[2]], got[[1]]), "decontam.R on a file in Windows-1252 must give the results of the file in UTF-8")
#      Another encoding gives wrong letters, so neg_value is not found. The blanks must not stay in the cleaned files then, also when their value is the only one of the column. (Mac Roman's
#      \u00e8 is a byte that Windows-1252 does not use.) A value without accents is right in every encoding: when it is the only one, there are no blanks, and the log has a WARNING
m <- read.delim(dmap, check.names = FALSE, colClasses = "character"); is_blank <- m$neg_control == "yes"; m$note <- c("Crohn\u2019s", rep("standard", nrow(m) - 1))
for (enc in c("UTF-8", "CP1252", "macintosh")) for (value in c("t\u00e9moin", "premi\u00e8re", "no")) {
  m$neg_control <- if (value == "no") "no" else ifelse(is_blank, value, "")
  w <- run_dc("frequency", mapping = saved_as(enc, c(paste(names(m), collapse = "\t"), do.call(paste, c(unname(m), sep = "\t")))), value = if (value == "no") "yes" else value, tag = "only"); err <- err_of(w)
  expect(noted(w, enc) && if (enc == "macintosh" && value != "no") w$status != 0 && !any(file.exists(w$files)) && grepl("No sample has neg_control = ", err) && grepl("is not in UTF-8, so its letters can be wrong: save it as UTF-8 in a text editor first.", err, fixed = TRUE)
         else w$status == 0 && ncol(read_counts(w$files[2])) == (if (value == "no") length(is_blank) else 60) && grepl("WARNING: No sample has neg_control = 'yes'", err, fixed = TRUE) == (value == "no"),
         paste("frequency with", value, "as the only value of neg_column, from a file in", enc, ":", err))
}
#      The QC report draws the names of the groups
stages <- sub("\tA\t", "\t\u00c9tape 1\t", readLines(map), fixed = TRUE)
got <- lapply(c("UTF-8", "CP1252"), function(enc) {
  r <- run_qc(mapping = saved_as(enc, stages)); expect(r$status == 0 && noted(r, enc), paste("qc_report.R on a file with accents in", enc, "failed:", err_of(r)))
  lapply(qc_files, readLines)
})
expect(identical(got[[2]], got[[1]]), "qc_report.R on a file in Windows-1252 must give the results of the file in UTF-8")

# 11e. a sample that is not in the mapping file stops the QC report; it would be drawn in a group called NA
short <- file.path(tmp, "short.txt"); writeLines(readLines(map)[-6], short)
r <- run_qc(mapping = short)
expect(r$status != 0 && grepl("Samples in the feature table but not in the mapping file: S05", err_of(r)) && !any(file.exists(qc_files)), paste("qc without S05 in the mapping file:", err_of(r)))

# ---- pipeline checks: Snakemake 7.32.4 with local R, no conda ------------------------
# Each check runs in its own scratch directory holding a copy of workflow/ and the data files it needs. A filtered
# table placed in data/tsv/ is used as it is (its biom file is absent), so no biom CLI is needed.
smk <- find_program("FALAPHYL_SNAKEMAKE", "snakemake")
if (!nzchar(smk)) skip_rest("test_qc_decontam.R parts 12 to 16 (the rules and the biom file)", "snakemake", "FALAPHYL_SNAKEMAKE")
cfg_lines <- readLines(file.path(root, "tests", "falaphyl_test.yaml"))
set_top <- function(l, key, value) {   # top-level key: replace its line and its list items with "key: value"
  i <- grep(paste0("^", key, ":"), l); stopifnot(length(i) == 1)
  j <- i; while (j < length(l) && grepl("^\\s+- ", l[j + 1])) j <- j + 1
  c(l[seq_len(i - 1)], paste0(key, ": ", value), l[-seq_len(j)])
}
set_in <- function(l, block, key, value) {   # key inside a top-level block, e.g. decontam: enabled
  i <- grep(paste0("^", block, ":"), l); stopifnot(length(i) == 1)
  repeat { i <- i + 1; stopifnot(i <= length(l), grepl("^\\s", l[i])); if (grepl(paste0("^\\s+", key, ":"), l[i])) break }
  l[i] <- sub(":.*$", paste0(": ", value), l[i]); l
}
drop_block <- function(l, title = "QC report and decontam") {   # the config without this module's blocks, like a falaphyl.yaml from before it
  s <- grep(paste("^# ===", title, "==="), l); stopifnot(length(s) == 1)
  e <- grep("^# === ", l); e <- c(e[e > s], length(l) + 1)[1] - 1
  l[-(s:e)]
}
pipe_dir <- function(files) {   # files: c("<path under data/>" = "<source file>", ...); "" makes an empty placeholder
  d <- tempfile("pipe", tmpdir = tmp); dir.create(file.path(d, "data", "tsv"), recursive = TRUE)
  file.copy(file.path(root, "workflow"), d, recursive = TRUE)
  for (n in names(files)) if (nzchar(files[[n]])) file.copy(files[[n]], file.path(d, "data", n)) else file.create(file.path(d, "data", n))
  d
}
run_smk <- function(d, cfg, args, first = character(), libs = character(), snakefile = "workflow/snakefile") {   # targets before --configfile, which takes several values; first: folders that go first in PATH
  cf <- file.path(d, "config.yaml"); writeLines(cfg, cf); out <- file.path(d, "snakemake.out")
  status <- system2(smk, c("-s", shQuote(file.path(d, snakefile)), "-d", shQuote(d), "--cores", "1", args,
                           "--configfile", shQuote(cf)), stdout = out, stderr = out,
                    env = c(r_libs_env(libs), paste0("PATH=", shQuote(paste(c(first, R.home("bin"), Sys.getenv("PATH")), collapse = ":")))))
  list(status = status, out = readLines(out, warn = FALSE))
}
job_counts <- function(out) {   # the "Job stats" table of a dry run
  m <- Filter(length, regmatches(out, regexec("^([A-Za-z0-9_]+)\\s+([0-9]+)$", out)))
  jc <- setNames(as.integer(vapply(m, `[`, "", 3)), vapply(m, `[`, "", 2)); jc[!duplicated(names(jc))]
}
log_of <- function(d, name) { f <- file.path(d, "data", "logs", name); if (file.exists(f)) readLines(f, warn = FALSE) else character() }
smk_err <- function(r, d, logname) paste(c(tail(r$out, 15), log_of(d, logname)), collapse = "\n")

# 12. decontam off (enabled: false, or no decontam block, as in a falaphyl.yaml from before this module): its rules
#     do not exist, so a raw data/test_decontam.* next to a newer data/test.* is never rebuilt from test. With decontam
#     on, the same layout is rebuilt (the documented {sample}_decontam chain), which shows the check can see the jobs.
raw_pair <- c("test.txt" = map, "test.biom" = "", "test_decontam.txt" = dmap, "test_decontam.biom" = "")
older <- function(d) Sys.setFileTime(file.path(d, "data", c("test_decontam.txt", "test_decontam.biom")), Sys.time() - 3600)
td <- set_top(cfg_lines, "mysample", "[test_decontam]")
for (case in list(list(cfg = drop_block(td), args = c("-n", "alpha"), what = "no decontam block, dry run of alpha"),
                  list(cfg = set_in(td, "decontam", "enabled", "false"), args = c("-n", "-p", "qc"), what = "enabled: false, dry run of qc"))) {
  d <- pipe_dir(raw_pair); older(d)
  r <- run_smk(d, case$cfg, case$args); jc <- job_counts(r$out)
  expect(r$status == 0 && "biom_to_tsv" %in% names(jc), paste(case$what, "failed:", smk_err(r, d, "")))
  expect(!any(c("decontam_", "decontam_biom") %in% names(jc)) && !any(grepl("decontam\\.R|data/tmp/decontam", r$out)),
         paste(case$what, "plans to rebuild the raw data/test_decontam.* from test while decontam is off"))
}
d <- pipe_dir(raw_pair); older(d)
r <- run_smk(d, td, c("-n", "alpha")); jc <- job_counts(r$out)
expect(r$status == 0 && all(c("decontam_", "decontam_biom") %in% names(jc)), "decontam on: Snakemake must rebuild data/test_decontam.* from test")

# 13. empty config values reach the scripts as '' (Snakemake's {x:q} turns "" into nothing, so the option lost its
#     argument and optparse stopped): frequency with neg_column "" and prevalence with conc_column "" run,
#     DA_minabund: [] gives a filter table with no rows, and group: [] stops with qc_report.R's own message. The column of
#     the negative controls and the group column of part 14 have a space in their names.
dlog <- "decontam–test.txt"; qlog <- "qc–test.txt"
d <- pipe_dir(c("test.txt" = map, "tsv/test.tsv" = tsv))
r <- run_smk(d, set_in(cfg_lines, "decontam", "neg_column", '""'), "data/qc/test/decontam_scores.tsv")
expect(r$status == 0, paste("decontam with neg_column \"\" failed:", smk_err(r, d, dlog)))
sc <- read_out(file.path(d, "data", "qc", "test", "decontam_scores.tsv"))
expect(all(contam %in% sc$Feature[sc$contaminant]) && all(is.na(sc$prev_neg)), "neg_column \"\": both contaminants flagged, prev_neg NA")
spaced <- function(from, column, name) { l <- readLines(from); l[1] <- sub(column, name, l[1], fixed = TRUE); f <- tempfile("map", tmpdir = tmp); writeLines(l, f); f }
d <- pipe_dir(c("blanks.txt" = spaced(dmap, "neg_control", "neg control"), "tsv/blanks.tsv" = dtsv))
cfg <- set_in(set_in(set_top(cfg_lines, "mysample", "[blanks]"), "decontam", "method", "prevalence"), "decontam", "conc_column", '""')
cfg <- set_in(cfg, "decontam", "neg_column", "neg control")
r <- run_smk(d, cfg, "data/qc/blanks/decontam_scores.tsv")
expect(r$status == 0, paste("prevalence with conc_column \"\" failed:", smk_err(r, d, "decontam–blanks.txt")))
expect(!any(grepl("^BLANK", readLines(file.path(d, "data", "blanks_decontam.txt")))), "prevalence with conc_column \"\": no blanks in the cleaned mapping")
d <- pipe_dir(c("test.txt" = map, "tsv/test.tsv" = tsv))
r <- run_smk(d, set_top(cfg_lines, "DA_minabund", "[]"), "qc")
expect(r$status == 0, paste("qc with DA_minabund: [] failed:", smk_err(r, d, qlog)))
fe <- read_out(file.path(d, "data", "qc", "test", "DA_filter_effect.tsv"))
expect(nrow(fe) == 0 && "pct_reads_retained" %in% colnames(fe), "DA_minabund: [] must give a DA filter table with a header and no rows")
expect(any(grepl("empty list", log_of(d, qlog))), "DA_minabund: [] must be explained in the qc log")
expect(nrow(read_out(file.path(d, "data", "qc", "test", "depth_summary.tsv"))) == 60, "DA_minabund: [] still gives the depth summary")
d <- pipe_dir(c("test.txt" = map, "tsv/test.tsv" = tsv))
r <- run_smk(d, set_top(cfg_lines, "group", "[]"), "qc")
expect(r$status != 0 && any(grepl("No group column given (config key group)", log_of(d, qlog), fixed = TRUE)),
       paste("group: [] must stop with qc_report.R's message:", smk_err(r, d, qlog)))

# 14. a single value where the config has a list (DA_minread: 5, group: study arm) is read as a one-item list, as
#     expand() reads it: every target still parses, and qc gets the right values
cfg <- set_top(set_top(cfg_lines, "DA_minread", "5"), "group", "study arm")
cfg <- sub("^( +)condition:", "\\1study arm:", cfg)   # reference_levels names the column too
d <- pipe_dir(c("test.txt" = spaced(map, "condition", "study arm"), "tsv/test.tsv" = tsv))
r <- run_smk(d, cfg, c("-n", "alpha"))
expect(r$status == 0 && "alpha_div_calc" %in% names(job_counts(r$out)), paste("DA_minread: 5 breaks the alpha target:", smk_err(r, d, "")))
r <- run_smk(d, cfg, "qc")
expect(r$status == 0, paste("qc with DA_minread: 5 and group: study arm failed:", smk_err(r, d, qlog)))
fe <- read_out(file.path(d, "data", "qc", "test", "DA_filter_effect.tsv"))
expect(nrow(fe) == 1 && fe$minabund == 0.001 && fe$minread == 5 && fe$minsample == 2, "qc must read DA_minread: 5 as the list [5]")

# 15. The settings (dry runs): one that does not exist stops the run and is named, "false" in quotes switches decontam off,
#     and a value where the block belongs stops with the key
add_in <- function(l, block, line) append(l, paste0("     ", line), grep(paste0("^", block, ":"), l))
d <- pipe_dir(c("test.txt" = map, "test.biom" = "", "tsv/test.tsv" = tsv))
for (case in list(
    list(add_in(cfg_lines, "qc", "rarefaction_step: 20"), "Config key qc: unknown setting 'rarefaction_step' (did you mean 'rarefaction_steps'?)"),
    list(add_in(cfg_lines, "decontam", "treshold: 0.5"), "Config key decontam: unknown setting 'treshold' (did you mean 'threshold'?)"),
    list(set_in(cfg_lines, "decontam", "enabled", "maybe"), "Config key decontam: enabled must be true or false, got 'maybe'."),
    list(c(drop_block(cfg_lines), "decontam: on"), "Config key decontam must be a block of settings (enabled, method, "))) {
  r <- run_smk(d, case[[1]], c("-n", "decontam"))
  expect(r$status != 0 && any(grepl(case[[2]], r$out, fixed = TRUE)), paste("must stop with:", case[[2]], "- got:", smk_err(r, d, "")))
}
for (on in c("true", "false")) {
  r <- run_smk(d, set_in(cfg_lines, "decontam", "enabled", paste0("\"", on, "\"")), c("-n", "decontam"))
  expect(r$status == 0 && "decontam_" %in% names(job_counts(r$out)) == (on == "true"), paste0("enabled: \"", on, "\" in quotes: ", smk_err(r, d, "")))
}

# 15b. The results of both targets are part of the Snakemake report, each with a description and a caption file
writeLines(c('include: "workflow/snakefile"',
             'with open("report.tsv", "w") as out:',
             '    for r in workflow.rules:',
             '        for f in r.output:',
             '            if r.name in ("qc_report_", "decontam_") and f.flags.get("report"):',
             '                e = f.flags["report"]',
             '                print(f, e.category, e.labels["Description"], e.caption.get_path_or_uri(), sep="\\t", file=out)'), file.path(d, "report.smk"))
r <- run_smk(d, cfg_lines, c("-n", "qc"), snakefile = "report.smk")
expect(r$status == 0, paste("the list of the report entries failed:", smk_err(r, d, "")))
entries <- tryCatch(read.delim(file.path(d, "report.tsv"), header = FALSE, quote = ""), error = function(e) data.frame(V1 = character()))
expect(setequal(basename(entries$V1), c("depth_summary.tsv", "DA_filter_effect.tsv", "depth_histogram.svg", "rarefaction_curves.svg", "decontam_scores.tsv")),
       paste("report entries of qc and decontam:", paste(entries$V1, collapse = ", ")))
expect(all(nzchar(entries$V2)) && !anyDuplicated(entries$V3) && all(file.exists(entries$V4)), "each entry needs a category, its own description and a caption file")

# 16. The cleaned biom file keeps the taxonomy and the other metadata that the features have in the biom file it was made
#     from (tsv_to_biom.py, which the batch correction uses too). ANCOM-BC2 reads the names of its tax_level there: the
#     features of this table have IDs without a name (asv001 ...). Without metadata, the file is what biom convert writes.
biom <- find_program("FALAPHYL_BIOM", "biom")
biom_py <- find_program("FALAPHYL_BIOM_PYTHON", file.path(dirname(biom), "python"))
if (!nzchar(biom) || !nzchar(biom_py)) {
  skip("test_qc_decontam.R part 16 (the metadata of the biom file)", "biom, or a python with the package biom,", "FALAPHYL_BIOM and FALAPHYL_BIOM_PYTHON")
} else {
  tool <- function(cmd, ...) {
    o <- suppressWarnings(system2(cmd, shQuote(c(...)), stdout = TRUE, stderr = TRUE))
    expect(is.null(attr(o, "status")), paste(basename(cmd), "failed:", paste(tail(o, 5), collapse = " | "))); o
  }
  named <- rownames(dcounts); asv <- sprintf("asv%03d", seq_along(named)); lineage <- setNames(strsplit(named, "; ", fixed = TRUE), asv)
  hashed <- dcounts; rownames(hashed) <- asv; hf <- file.path(tmp, "hashed.tsv"); write_counts(hashed, hf)
  part <- hashed[c("asv007", "asv002", "asv030"), 5:9]; pf <- file.path(tmp, "part.tsv"); write_counts(part, pf)
  gen <- file.path(tmp, "add_metadata.py"); nf <- file.path(tmp, "names.txt"); writeLines(named, nf)
  writeLines(c("import sys", "from biom import load_table", "from biom.util import biom_open",
               "table, names = load_table(sys.argv[1]), open(sys.argv[2]).read().splitlines()",
               "table.add_metadata({i: {'taxonomy': n.split('; '), 'confidence': 0.5, 'length': 250, 'score': '0.98', 'ranks': n.split('; ')}",
               "                    for i, n in zip(table.ids(axis='observation'), names)}, axis='observation')",
               "with biom_open(sys.argv[3], 'w') as f: table.to_hdf5(f, 'test')"), gen)
  h5 <- file.path(tmp, "hashed.biom"); invisible(tool(biom_py, gen, hf, nf, h5))
  features <- function(f) { rows <- jsonlite::fromJSON(paste(readLines(f, warn = FALSE), collapse = ""), simplifyVector = FALSE)$rows
                            setNames(lapply(rows, `[[`, "metadata"), vapply(rows, `[[`, "", "id")) }
  has_lineage <- function(f) { m <- features(f); length(m) > 0 && all(mapply(function(x, id) identical(unlist(x$taxonomy), lineage[[id]]), m, names(m))) }
  script <- file.path(root, "workflow", "scripts", "tsv_to_biom.py")
  o <- tool(biom_py, script, pf, h5, file.path(tmp, "part.biom")); m <- features(file.path(tmp, "part.biom"))
  expect(identical(names(m), rownames(part)) && has_lineage(file.path(tmp, "part.biom")), "each kept feature must have its own taxonomy")
  expect(all(mapply(function(x, id) x$confidence == 0.5 && x$length == 250 && identical(x$score, "0.98") && identical(Filter(nzchar, unlist(x$ranks)), lineage[[id]]), m, names(m))),
         "...and its other metadata: numbers, text and lists of text")   # HDF5 fills short lists up with ""
  text <- tool(biom_py, "-B", "-c", "import sys; sys.path.insert(0, sys.argv[1]); from tsv_to_biom import plain; print(plain(b'0.98'))", dirname(script))
  expect(identical(text, "0.98"), paste("text that biom reads as bytes (biom-format 2.1.8, the version of the pipeline) must become text:", paste(text, collapse = " | ")))
  expect(any(grepl("3 of 3 features have the metadata of", o)), paste("the log must say how many features have metadata:", paste(o, collapse = " | ")))
  back <- file.path(tmp, "part_back.tsv"); invisible(tool(biom, "convert", "-i", file.path(tmp, "part.biom"), "-o", back, "--to-tsv"))
  expect(identical(read_counts(back) + 0, read_counts(pf) + 0), "...and the counts must not change")   # + 0: biom writes 5 as 5.0
  # the same without metadata: the same file as before, except for the time in it
  plain <- file.path(tmp, c("plain.biom", "ours.biom", "convert.biom"))
  for (i in c(1, 3)) invisible(tool(biom, "convert", "-i", c(hf, "", pf)[i], "-o", plain[i], "--to-json", "--table-type=OTU table"))
  invisible(tool(biom_py, script, pf, plain[1], plain[2]))
  untimed <- function(f) sub("\"date\": \"[^\"]*\"", "", paste(readLines(f, warn = FALSE), collapse = "\n"))
  expect(identical(untimed(plain[2]), untimed(plain[3])), "without metadata the file must be the one that biom convert writes")
  # the documented way: mysample is the cleaned table. decontam makes it, and ANCOM-BC2 finds its genera.
  ancombc_lib <- find_lib("FALAPHYL_ANCOMBC_LIB", "test-rlib-ancombc")
  v216 <- tryCatch(utils::packageVersion("ANCOMBC", lib.loc = c(ancombc_lib, test_lib)) >= "2.16.0", error = function(e) FALSE)
  if (!isTRUE(v216)) skip("test_qc_decontam.R part 16 (ANCOM-BC2 on the cleaned table)", "ANCOMBC 2.16.0 or later", "FALAPHYL_ANCOMBC_LIB")
  d <- pipe_dir(c("hashed.txt" = dmap, "hashed.biom" = h5))
  cfg <- c(set_top(drop_block(cfg_lines, "ANCOM-BC2"), "mysample", "[hashed_decontam]"),
           "ancombc2: [{name: genus, fix_formula: smoking, tax_level: genus, pseudo_sens: false}]")
  r <- run_smk(d, cfg, if (isTRUE(v216)) "ancombc2" else "data/ancombc2/hashed_decontam/taxonomy.tsv", dirname(c(biom_py, biom)), ancombc_lib)
  expect(r$status == 0, paste("ANCOM-BC2 with tax_level on the cleaned table failed:", smk_err(r, d, "ancombc2–hashed_decontam–genus.txt")))
  expect(has_lineage(file.path(d, "data", "hashed_decontam.biom")), "the biom file of the target decontam must have the taxonomy")
  if (isTRUE(v216)) {
    res <- read_out(file.path(d, "data", "ancombc2", "hashed_decontam", "genus–res.tsv"))
    expect(nrow(res) > 5 && any(grepl("g__Genus1", res$taxon)), paste("ANCOM-BC2 must test genera:", paste(head(res$taxon), collapse = ", ")))
  }
}

unlink(tmp, recursive = TRUE)
