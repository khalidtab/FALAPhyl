# Task 11b: paired_diff. The paired design and the method verdicts (da_paired.R), the repair of DAtest's paired t-tests
# and Wilcoxon test on R >= 4.4, the design check (DApair_design.R), the job scripts (DApair_test.R, DApair_effectsize.R)
# and the rules (make_tsv.smk, DAtest_pair.smk), including the R 3.6.3 syntax of the files the checkpoint sources.
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))
.libPaths(c(test_lib, .libPaths()))
scripts <- file.path(root, "workflow", "scripts")
source(file.path(scripts, "da_custom_methods.R"))
source(file.path(scripts, "da_paired.R"))
tmp <- tempfile("dapaired"); dir.create(tmp)
ref_dir <- file.path(root, "tests", "data", "r413")
fail_text <- function(r) paste(c(tail(r$stdout, 5), tail(r$stderr, 15)), collapse = "\n")
err_of <- function(expr) tryCatch({ expr; NA_character_ }, error = function(e) conditionMessage(e))

# ---- Fixtures: A vs B of tests/data, written the way pairwise_biom.R writes a comparison: A!B.tsv has the samples as
#      rows (A samples, then B, in mapping order), A!B.txt the mapping with X.SampleID first ----
counts <- read.delim(file.path(root, "tests", "data", "test.tsv"), skip = 1, check.names = FALSE, row.names = 1)
map <- read.delim(file.path(root, "tests", "data", "test.txt"), check.names = FALSE, colClasses = "character")
names(map)[1] <- "X.SampleID"
map <- map[map$condition %in% c("A", "B"), ]
map <- map[order(match(map$condition, c("A", "B"))), ]
id <- map[[1]]
cnt <- t(as.matrix(counts[, id]))
cmp_file <- function(v, ext, name = "A!B") file.path(tmp, v, paste0(name, ext))
write_cmp <- function(v, c, m, name = "A!B") {
  dir.create(file.path(tmp, v), showWarnings = FALSE)
  write.table(c, cmp_file(v, ".tsv", name), quote = FALSE, sep = "\t", col.names = NA)
  write.table(m, cmp_file(v, ".txt", name), quote = FALSE, sep = "\t", row.names = FALSE, na = "NA")
}
subj_in <- function(m, n) m$subject_ID %in% sprintf("subj%02d", n)
write_cmp("complete", cnt, map)
drop <- id[(subj_in(map, 1) & map$condition == "A") | (subj_in(map, 18:20) & map$condition == "B")]
write_cmp("missing", cnt[!id %in% drop, ], map[!id %in% drop, ])
exA <- map[subj_in(map, 1:6) & map$condition == "A", ]; exA[[1]] <- paste0(exA[[1]], "r")
exB <- map[subj_in(map, 1:3) & map$condition == "B", ]; exB[[1]] <- paste0(exB[[1]], "r")
m <- rbind(map[map$condition == "A", ], exA, map[map$condition == "B", ], exB)
c2 <- cnt[sub("r$", "", m[[1]]), ] + 1; rownames(c2) <- m[[1]]
write_cmp("repeated", c2, m)
write_cmp("four", cnt[subj_in(map, 1:4), ], map[subj_in(map, 1:4), ])
m <- map; m$subject_ID[id == "S40"] <- ""; write_cmp("noid", cnt, m)
m <- map; m$subject_ID[id == "S40"] <- NA; write_cmp("naid", cnt, m)
c5 <- cnt; c5["S05", ] <- 0; write_cmp("zero", c5, map)
write_cmp("reversed", cnt, map[nrow(map):1, ])
m <- map; m$subject_ID <- sprintf("%2d", as.integer(sub("subj", "", m$subject_ID))); write_cmp("numeric", cnt, m)
m <- map; m[[1]] <- sprintf("%03d", seq_len(nrow(m))); c9 <- cnt; rownames(c9) <- m[[1]]; write_cmp("numids", c9, m)
m <- map; m$subject_ID <- paste0("u", seq_len(nrow(m))); write_cmp("between", cnt, m)
m <- map; names(m)[names(m) == "subject_ID"] <- "subject ID"; write_cmp("spaced", cnt, m)
m <- map; m[[1]][3] <- "S99"; write_cmp("misaligned", cnt, m)
write_cmp("threeway", cnt, map)                                  # A!B, plus C samples from other subjects (c01-c20)
mc <- map; mc$condition[mc$condition == "B"] <- "C"; mc$subject_ID[mc$condition == "C"] <- sprintf("c%02d", 1:20)
write_cmp("threeway", cnt, mc, "A!C")
mb <- mc; mb$condition[mb$condition == "A"] <- "B"; write_cmp("threeway", cnt, mb, "B!C")
write_cmp("blank", cnt, map)                                     # pairwise_biom.R makes "A!" of samples with no group value
mz <- map[map$condition == "B", ][1:2, ]; mz$condition <- ""; mz <- rbind(map[map$condition == "A", ], mz)
write_cmp("blank", cnt[mz[[1]], ], mz, "A!")
m <- map; m$subject_ID <- ""; write_cmp("noids", cnt, m)        # a subject column with no value for any sample
m <- map; m$subject_ID[m$condition == "A"] <- ""; write_cmp("noidA", cnt, m)   # subjects given for the B samples only
cz <- cnt; cz[map$condition == "B", ] <- 0; write_cmp("zeroB", cz, map)        # no reads in any B sample
write_cmp("noidCD", cnt, map)                                    # A!B, plus levels C and D whose samples have no subject
mn <- mc; mn$subject_ID[mn$condition == "C"] <- ""; write_cmp("noidCD", cnt, mn, "A!C")
mn <- mb; mn$subject_ID[mn$condition == "C"] <- ""; write_cmp("noidCD", cnt, mn, "B!C")
mn <- map; mn$condition <- ifelse(mn$condition == "A", "C", "D"); mn$subject_ID <- ""; write_cmp("noidCD", cnt, mn, "C!D")
rd <- function(v, subject = "subject_ID", name = "A!B")
  paired_read_design(cmp_file(v, ".tsv", name), cmp_file(v, ".txt", name), "condition", subject)
design_line <- function(k, n, p, s, tail = "; one sample per subject in each group.")
  paste0("Paired design of A!B (subject column subject_ID): ", k, " of ", n, " samples, from the ", p, " of ", s,
         " subjects with samples in both A and B", tail)
left_one_group <- function(n, l, ids)
  paste0("  Left out: ", n, " subject(s) with samples in ", l, " only, so with no within-subject difference: ", ids, ".")
few_four <- paste0("  WARNING: only 4 subjects have samples in both A and B. The spike-in shuffles the group labels within each ",
  "subject, so in 1 of every 8 runs, on average, it gives back the real labels or the two groups swapped. If A and B really ",
  "differ, those runs count the real differences as false positives, and every method's FPR and FDR read higher, and its ",
  "AUC lower, than they should.")

# ---- 1. The paired design and the verdicts (base R, as in the checkpoint) ----
# 1a. complete pairs
d0 <- rd("complete")
expect(identical(format(d0), design_line(40, 40, 20, 20)), paste("1a design:", paste(format(d0), collapse = " | ")))
expect(all(d0$keep) && identical(levels(d0$group), c("A", "B")) && identical(head(levels(d0$subject), 3), c("subj01", "subj02", "subj03")),
       "1a: every sample kept, groups A and B, subjects in byte order")
expect(all(vapply(paired_codes(), function(code) length(paired_problems(code, d0)) == 0 && length(paired_notes(code, d0)) == 0, logical(1))),
       "1a: every paired code runs on 20 complete pairs, without a WARNING")
# 1b. incomplete pairs: one-group subjects are left out
expect(identical(format(rd("missing")), c(design_line(32, 36, 16, 20), left_one_group(3, "A", "subj18, subj19, subj20"),
                                          left_one_group(1, "B", "subj01"))), "1b: incomplete pairs")
# 1c. several samples per subject and group: summed per subject and group, so every code gets one sample of each
d2 <- rd("repeated")
expect(identical(format(d2), design_line(49, 49, 20, 20, paste0("; several samples in a group for 6 of them (subj01, subj02, ",
  "subj03, subj04, subj05, subj06), whose counts are summed per group, so the methods get 40 samples, one per subject in each group."))),
  paste("1c design:", format(d2)))
expect(identical(as.character(d2$group), rep(c("A", "B"), each = 20)) && identical(as.character(d2$subject), rep(sprintf("subj%02d", 1:20), 2)) &&
       nlevels(d2$subject) == 20 && all(table(d2$subject, d2$group) == 1), "1c: one group and subject value per subject and group")
expect(all(vapply(paired_codes(), function(code) length(paired_problems(code, d2)) + length(paired_notes(code, d2)) == 0, logical(1))),
       "1c: every paired code runs, without a WARNING, once a subject's samples in a group are summed")
s2 <- paired_counts(as.data.frame(t(c2)), d2)
expect(identical(dim(s2), c(nrow(counts), 40L)) &&
       identical(colnames(s2)[c(1, 6, 7, 21, 23, 24)], c("S01+S01r", "S06+S06r", "S07", "S21+S21r", "S23+S23r", "S24")) &&
       identical(unname(s2[["S01+S01r"]]), unname(c2["S01", ] + c2["S01r", ])) && identical(unname(s2[["S07"]]), unname(c2["S07", ])),
       "1c: paired_counts sums a subject's samples in a group, in the order of their first sample")
expect(identical(paired_counts(as.data.frame(t(cnt)), d0), as.data.frame(t(cnt))), "1c: paired_counts changes nothing with one sample each")
# 1d. fewer than 5 subjects
d3 <- rd("four")
expect(identical(format(d3), c(design_line(8, 8, 4, 4), few_four)), paste("1d: design lines:", paste(format(d3), collapse = " | ")))
expect(identical(paired_problems("lli", d3), "DAtest evaluates lli, which takes the subject as random effect or block, only with at least 5 subjects, and 4 subjects have samples in both A and B"),
       "1d: lli problem text")
expect(endsWith(paired_stop_message("lli", d3, paired_problems("lli", d3)),
                 "What to do: remove lli from paired_DA_tests, with lli2, vli, neb, poi, zig, lia and lic if they are listed (DAtest leaves them out the same way)."),
       "1d: what to do for lli")
expect(identical(paired_notes("CPLM", d3), paste0("4 subjects have samples in both groups. CPLM fits the subject as random effect, ",
  "and DAtest leaves its own mixed models out below 5 subjects: with this few, the random effect is poorly estimated, so treat ",
  "CPLM's p-values with care")) && length(paired_problems("CPLM", d3)) == 0, "1d: CPLM runs with a WARNING")
expect(identical(paired_notes("abc2r", d3), gsub("CPLM", "abc2r", paired_notes("CPLM", d3), fixed = TRUE)) && length(paired_problems("abc2r", d3)) == 0,
       "1d: abc2r runs with the same WARNING as CPLM and abc2")
expect(identical(paired_notes("ma3p", d3), gsub("CPLM", "ma3p", sub("as random effect", "as fixed effect", sub("the random effect is", "the model is", paired_notes("CPLM", d3))), fixed = TRUE)),
       "1d: ma3p fits the subject as fixed effect, and its WARNING says so")
expect(identical(paired_notes("wil", d3), paste0("with 4 pairs, the exact Wilcoxon signed-rank test cannot give a p-value below 0.125, ",
  "so wil may find little or nothing whatever the data. Tied or zero differences make R use a normal approximation, whose ",
  "smallest p-value differs (with 5 pairs: 0.037 when every difference has the same size, 0.1 with one zero difference)")),
  "1d: wil WARNING")
expect(all(vapply(c("ttt", "ds2", "erq", "zic"), function(code) length(paired_problems(code, d3)) + length(paired_notes(code, d3)) == 0, logical(1))),
       "1d: the codes without a minimum run with 4 subjects, with only the design's WARNING")
expect(!any(grepl("WARNING", c(format(d0), format(rd("missing")), format(d2)), fixed = TRUE)), "1d: no few-subjects WARNING from 5 subjects on")
# 1e. samples with no subject (blank or NA) and samples with no reads are left out
noid <- c(design_line(38, 40, 19, 20), left_one_group(1, "A", "subj20"), "  Left out: 1 sample(s) with no value in the subject column subject_ID: S40.")
expect(identical(format(rd("noid")), noid) && identical(format(rd("naid")), noid), "1e: samples with no subject")
expect(identical(format(rd("zero")), c(design_line(38, 40, 19, 20), left_one_group(1, "B", "subj05"), "  Left out: 1 sample(s) with no reads: S05.")),
       "1e: a sample with no reads")
#     no sample with a subject: still a design, which names them (the checkpoint, not paired_design, stops for it; 3d)
d9 <- rd("noids")
expect(identical(format(d9), c(design_line(0, 40, 0, 0, "."), paste0("  Left out: 40 sample(s) with no value in the subject column ",
  "subject_ID: S01, S02, S03, S04, S05, S06, S07, S08, ... (32 more)."))) && identical(paired_problems("ttt", d9),
  "0 subject(s) have samples in both A and B, so there is no within-subject difference to test"),
  paste("1e: no subject at all:", paste(format(d9), collapse = " | ")))
# 1f. mapping rows in another order than the table: reordered, with a NOTE
d6 <- rd("reversed")
expect(identical(format(d6), c("NOTE: the rows of A!B.txt were put in the order of the table's samples.", design_line(40, 40, 20, 20))) &&
       identical(d6$group, d0$group) && identical(d6$subject, d0$subject), "1f: reordered mapping")
# 1g. numeric subject IDs with a space before them, numeric sample IDs, a subject column with a space
expect(identical(format(rd("numeric")), design_line(40, 40, 20, 20)) && nlevels(rd("numeric")$subject) == 20, "1g: padded numeric subject IDs")
expect(identical(format(rd("numids")), design_line(40, 40, 20, 20)), "1g: numeric sample IDs")
expect(rd("spaced", "subject ID")$n_paired == 20, "1g: a subject column with a space is found under read.csv's name")
# 1h. subject column missing or not given; table and mapping with different samples
expect(identical(err_of(rd("complete", "")), paste0("paired_diff needs the subject column: set subjectID in the config to the ",
  "mapping-file column that names the subject (for example the patient).")), "1h: empty subject column")
expect(identical(err_of(rd("complete", "patient")), paste0("Column 'patient' (config key subjectID) is not in the mapping file ",
  cmp_file("complete", ".txt"), ". Its columns are: X.SampleID, condition, age, smoking, subject_ID, visit, batch, ",
  "probing_depth, SourceSink, Env, st_id, neg_control, dna_conc, condition_color.")), "1h: unknown subject column")
expect(identical(err_of(rd("misaligned")), paste0("The samples of the table and of the mapping file ", cmp_file("misaligned", ".txt"),
  " differ (only in the table: S03; only in the mapping file: S99; listed more than once: none).")), "1h: different samples")
# 1i. samples with no group value
expect(identical(paired_no_group(cmp_file("blank", ".txt", "A!"), "condition"), c("S21", "S22")) &&
       identical(paired_no_group(cmp_file("blank", ".txt"), "condition"), character(0)), "1i: paired_no_group")
expect(identical(err_of(rd("blank", name = "A!")), paste0("The mapping file ", cmp_file("blank", ".txt", "A!"), " has 1 group(s) ",
  "in 'condition' and 2 sample(s) with no value there: S21, S22; a pairwise comparison has 2 groups.")), "1i: blank group values")
# 1j. no subject in both groups
d8 <- rd("between")
expect(identical(format(d8), c(design_line(0, 40, 0, 40, "."),
  left_one_group(20, "A", "u1, u10, u11, u12, u13, u14, u15, u16, ... (12 more)"),
  left_one_group(20, "B", "u21, u22, u23, u24, u25, u26, u27, u28, ... (12 more)"))), "1j: between-subject design")
expect(identical(paired_stop_message("ttt", d8, paired_problems("ttt", d8)), paste0("paired_diff cannot use ttt for condition A!B:\n",
  "  - 0 subject(s) have samples in both A and B, so there is no within-subject difference to test.\n",
  "What to do: paired_diff analyses only comparisons with at least 2 such subjects; the checkpoint ",
  "makeBiomForEffectSizePaired leaves the others out (see paired_design.txt).")), "1j: stop message")
# 1k. codes paired_diff cannot use, whatever the design
stop_text <- function(code) paired_stop_message(code, d0, paired_problems(code, d0))
expect(identical(stop_text("msf"), paste0("paired_diff cannot use msf for condition A!B:\n  - DAtest has no paired version of msf ",
  "(metagenomeSeq fitFeatureModel); zig fits the subject as random effect.\nWhat to do: remove msf from paired_DA_tests. ",
  "It can stay in DA_tests: diff compares the groups without pairing.")), "1k: msf")
expect(identical(stop_text("kru"), paste0("paired_diff cannot use kru for condition A!B:\n  - kru compares more than two groups, ",
  "and paired_diff compares two groups at a time.\nWhat to do: remove kru from paired_DA_tests.")), "1k: kru")
expect(identical(stop_text("abc"), paste0("paired_diff cannot use abc for condition A!B:\n  - abc was replaced by abc2 (ANCOM-BC2).\n",
  "What to do: remove abc from paired_DA_tests.")), "1k: abc")
expect(identical(stop_text("adx"), paste0("paired_diff cannot use adx for condition A!B:\n  - DAtest has no paired version of adx ",
  "(ALDEx2); adxs is FALAPhyl's ALDEx2 with a paired t-test.\nWhat to do: remove adx from paired_DA_tests. It can stay in ",
  "DA_tests: diff compares the groups without pairing.")), "1k: adx")
expect(identical(paired_problems("foo", d0), paste0("'foo' is not a method code that paired_diff knows. Its codes are: CPLM, ",
  "ZACP, ZICP, ZSCP, abc2, abc2r, adxs, ds2, ds2x, erq, erq2, lia, lic, lin, lli, lli2, ltt, ltt2, ma3a, ma3p, neb, per, poi, sam, ",
  "tta, ttc, ttr, ttt, vli, wil, zic, zig")), "1k: unknown code")
# 1l. the job check stops with that text, or prints the WARNING lines
expect(identical(err_of(paired_check_job("msf", d0)), stop_text("msf")), "1l: paired_check_job stops with the stop message")
#     In the scoring job, a code that DAtest does not rank with pairs, or on so few subjects, is no error: the ranking goes on without it.
#     A code that does not exist, and a comparison without pairs, are errors there too
why_out <- function(code, d) tryCatch({ paired_check_job(code, d, scoring = TRUE); "scored" }, error = function(e) if (inherits(e, "da_unscored")) conditionMessage(e) else paste("stopped:", conditionMessage(e)))
for (x in c(lapply(names(.paired_refused), list, d0), lapply(.paired_mixed, list, d3)))
  expect(identical(why_out(x[[1]], x[[2]]), paste(paired_problems(x[[1]], x[[2]]), collapse = "; ")), paste("1l: the scoring job of", x[[1]], ":", why_out(x[[1]], x[[2]])))
for (x in list(list("abc", d0), list("foo", d0), list("ttt", d8), list("lli", d8)))
  expect(identical(why_out(x[[1]], x[[2]]), paste("stopped:", paired_stop_message(x[[1]], x[[2]], paired_problems(x[[1]], x[[2]])))), paste("1l: the scoring job of", x[[1]], ":", why_out(x[[1]], x[[2]])))
expect(identical(why_out("ttt", d3), "scored") && identical(why_out("lli", d0), "scored"), "1l: a method that can be ranked")
w <- character(); withCallingHandlers(paired_check_job("CPLM", d3), message = function(m) { w <<- c(w, conditionMessage(m)); invokeRestart("muffleMessage") })
expect(identical(w, paste0("WARNING: ", paired_notes("CPLM", d3), ".\n")), "1l: paired_check_job prints the WARNING")
# 1m. helpers: byte order in every locale, --runs, the package check
expect(identical(.sort_bytes(c("zed", "M\u00fcller", "B1", "a1")), c("B1", "M\u00fcller", "a1", "zed")), "1m: .sort_bytes")
expect(identical(vapply(c("5", "20", "1e2"), paired_runs, integer(1)), c(`5` = 5L, `20` = 20L, `1e2` = 100L)), "1m: paired_runs")
for (x in c("0", "-1", "2.5", "abc", ""))
  expect(identical(err_of(paired_runs(x)), paste0("--runs must be a whole number of at least 1 (config key paired_DA_runs), not '", x, "'.")),
         paste("1m: paired_runs should refuse", x))
f <- paired_check_packages
environment(f) <- list2env(list(.paired_packages = c(ttt = "falaphylNoSuchPackage")), parent = environment(paired_check_packages))
expect(identical(err_of(f("ttt")), paste0("ttt needs the R package falaphylNoSuchPackage, which is not installed in the DAtest ",
  "environment. Remove ttt from paired_DA_tests.")) && isTRUE(paired_check_packages("ttt")) && isTRUE(paired_check_packages("lin")),
  "1m: paired_check_packages")
# 1n. every DAtest code is classified once, and the verdicts equal DAtest's own pruneTests() on four designs
suppressWarnings(suppressMessages(library(DAtest)))
all_codes <- eval(formals(DAtest::testDA)$tests)
builtin_ok <- setdiff(c(.paired_one_per_group, .paired_mixed, .paired_fixed), names(falaphyl_custom_methods))
expect(all(table(c(builtin_ok, names(.paired_refused), names(.removed_codes)))[all_codes] == 1) &&
       setequal(all_codes, c(builtin_ok, setdiff(names(.paired_refused), "mva"), names(.removed_codes))),
       "1n: every code of testDA() must be accepted, refused or removed (abc), once; mva is refused although testDA does not list it")
# pruneTests() also drops the codes whose R package is not installed, which paired_problems() does not look at (the job
# script does): with a package missing, its codes are left out on both sides. `installed`: the names of the packages.
verdicts_differ <- function(installed) {
  prune <- DAtest:::pruneTests
  environment(prune) <- list2env(list(installed.packages = function(...) matrix("", length(installed), 1, dimnames = list(installed, NULL))), parent = asNamespace("DAtest"))
  left_out <- names(.paired_packages)[!.paired_packages %in% installed]
  unlist(lapply(c("complete", "missing", "repeated", "four"), function(v) {
    d <- rd(v)
    kept <- setdiff(prune(all_codes, d$group, d$subject, NULL, TRUE, FALSE, TRUE), left_out)
    ours <- setdiff(builtin_ok[vapply(builtin_ok, function(code) length(paired_problems(code, d)) == 0, logical(1))], left_out)
    if (!setequal(ours, kept)) paste0("on ", v, " (only ours: ", paste(setdiff(ours, kept), collapse = ", "), "; only DAtest: ", paste(setdiff(kept, ours), collapse = ", "), ")")
  }))
}
installed <- rownames(installed.packages())
for (p in setdiff(.paired_packages, installed)) skip(paste("test_da_paired.R 1n for", paste(names(.paired_packages)[.paired_packages == p], collapse = ", ")), paste("the R package", p), "FALAPHYL_TEST_LIB")
bad <- verdicts_differ(installed)
expect(!length(bad), paste("1n: paired_diff's verdicts differ from DAtest's pruneTests:", paste(bad, collapse = "; ")))
bad <- verdicts_differ(setdiff(installed, c("samr", "metagenomeSeq")))
expect(!length(bad), paste("1n: without the R packages samr and metagenomeSeq, paired_diff's verdicts differ from DAtest's pruneTests:", paste(bad, collapse = "; ")))
# 1o. the spike-in output checks
tab <- function(n, flat = FALSE) data.frame(Method = "t-test (ttt)", AUC = if (flat) 0.5 else 0.9, FPR = 0, FDR = 0, Power = if (flat) 0 else 0.5, Run = seq_len(n))
msgs_of <- function(expr) { w <- character(); withCallingHandlers(expr, message = function(m) { w <<- c(w, sub("\n$", "", conditionMessage(m))); invokeRestart("muffleMessage") }); w }
expect(identical(msgs_of(paired_check_table(tab(2), "ttt", 2)), "ttt: 2 of 2 spike-in runs scored."), "1o: a full table")
expect(identical(msgs_of(paired_check_table(tab(1), "ttt", 2)), c("WARNING: ttt gave results in 1 of 2 spike-in runs; DAtest dropped the others (see the log above).",
                                                              "ttt: 1 of 2 spike-in runs scored.")), "1o: runs missing")
flat_text <- "gave the same p-value for every feature in all 2 spike-in runs (AUC 0.5, Power 0, FPR 0, FDR 0): it tested nothing, and its score of 0 would rank above methods that work."
expect(identical(err_of(paired_check_table(tab(2, TRUE), "ttt", 2)), paste("ttt", flat_text, "The paired t-test repair did not reach DAtest's tests (they must run with cores = 1).")),
       "1o: a flat formula code stops")
expect(identical(msgs_of(paired_check_table(transform(tab(2, TRUE), Method = "LIMMA (lli)"), "lli", 2)),
                 c(paste("WARNING: lli", flat_text, "Check the log for its errors."), "lli: 2 of 2 spike-in runs scored.")), "1o: a flat other code warns")
expect(identical(msgs_of(paired_check_table(tab(2, TRUE), "ttt", 2, 1)), "ttt: 2 of 2 spike-in runs scored."), "1o: with the effect size 1 nothing is spiked, and a flat table is a good one")
expect(identical(err_of(paired_check_table(tab(2)[, -6], "ttt", 2)), "The spike-in table of ttt has no rows or lacks Run."), "1o: a column missing")
res <- list(results = list(list(ttt = data.frame(pval = c(1, 1))), list(ttt = data.frame(pval = c(0.2, NA)))))
expect(identical(err_of(paired_check_results(res, "ttt")), paste0("Paired ttt gave no p-value in 1 of 2 spike-in runs (every feature had p = 1): ",
  "DAtest's paired t.test()/wilcox.test() calls failed (see da_paired.R).")) && isTRUE(paired_check_results(res, "lli")), "1o: paired_check_results")

# ---- 2. The repair, in child processes (it changes DAtest's imports for the rest of a process) ----
child <- file.path(tmp, "repair_child.R")
writeLines(c(
  'args <- commandArgs(TRUE); scripts <- args[1]; mode <- args[2]; fix <- args[3]; out <- args[4]',
  'source(file.path(scripts, "da_custom_methods.R")); source(file.path(scripts, "da_paired.R"))',
  'suppressWarnings(suppressMessages(library(DAtest)))',
  'd <- paired_read_design(file.path(fix, "A!B.tsv"), file.path(fix, "A!B.txt"), "condition", "subject_ID")',
  'df <- as.data.frame(t(as.matrix(read.delim(file.path(fix, "A!B.tsv"), check.names = FALSE, row.names = 1))))[, d$keep]',
  'imp <- parent.env(asNamespace("DAtest"))',
  'tagged <- function() vapply(c("t.test", "wilcox.test"), function(f) isTRUE(attr(get(f, envir = imp), "falaphyl_paired_formula")), logical(1))',
  'codes <- c("ttt", "ltt", "ltt2", "ttr", "wil", "tta", "ttc")',
  'if (mode == "golden") {',
  '  pre <- all(is.na(DA.ttt(df, predictor = d$group, paired = d$subject)$pval))',
  '  unpaired_before <- DA.ttt(df, predictor = d$group)',
  '  paired_repair_ttests()',
  '  real <- lapply(setNames(codes, codes), function(code) get(paste0("DA.", code))(df, predictor = d$group, paired = d$subject))',
  '  spike <- lapply(setNames(codes, codes), function(code) { set.seed(1234)',
  '    testDA(df, predictor = d$group, paired = d$subject, tests = c("kru", code), effectSize = 4, R = 5, cores = 1, verbose = FALSE)$table })',
  '  unpaired_after <- DA.ttt(df, predictor = d$group)',
  '  paired_repair_ttests()',
  '  single <- vapply(c("t.test", "wilcox.test"), function(f) identical(environment(get(f, envir = imp))$generic, get(f, envir = asNamespace("stats"))), logical(1))',
  '  saveRDS(list(pre = pre, real = real, spike = spike, unpaired = identical(unpaired_before, unpaired_after), tagged = tagged(), single = single), out)',
  '} else {',
  '  if (mode == "sabotage") .paired_split_test <- function(test_fun) { force(test_fun); function(formula, ...) {',
  '    mf <- stats::model.frame(formula); parts <- split(mf[[1]], factor(mf[[2]])); test_fun(x = parts[[1]], y = rev(parts[[2]]), ...) } }',
  '  if (mode == "noinstall") { unlockBinding("t.test", imp); assign("t.test", function(x, ...) stats::t.test(x, ...), envir = imp); lockBinding("t.test", imp) }',
  '  if (mode == "guard") { ns <- asNamespace("DAtest"); f <- get("DA.ttt", envir = ns); body(f) <- quote(NULL)',
  '    unlockBinding("DA.ttt", ns); assign("DA.ttt", f, envir = ns); lockBinding("DA.ttt", ns) }',
  '  err <- tryCatch({ paired_repair_ttests(); NA_character_ }, error = function(e) conditionMessage(e))',
  '  saveRDS(list(error = err, tagged = tagged()), out)',
  '}'), child)
run_child <- function(mode, fixture = "complete") {
  out <- file.path(tmp, paste0("child_", mode, ".rds"))
  r <- run_script(child, c(shQuote(scripts), mode, shQuote(file.path(tmp, fixture)), shQuote(out)))
  expect(r$status == 0 && file.exists(out), paste("the", mode, "child failed:", fail_text(r)))
  c(readRDS(out), list(stderr = r$stderr))
}
new_r <- getRversion() >= "4.4"
versions <- paste0("DAtest ", as.character(utils::packageVersion("DAtest")), ", ", R.version.string)
# 2a-2e. golden: the repaired paired tests give DAtest 2.8.0's results on R 4.1.3, and leave the unpaired test alone
g <- run_child("golden")
expect(!new_r || isTRUE(g$pre), "2a: on R >= 4.4 the unrepaired paired ttt should give no p-value (the regression the repair is for)")
expect(paste0("Self-check passed: DAtest's paired ttt and wil give the paired t-test and Wilcoxon signed-rank p-values, and its ",
              "unpaired ttt Welch's (with FALAPhyl's repair of the paired formula tests; ", versions, ").") %in% g$stderr,
       paste("2b: the self-check line is missing:", paste(g$stderr, collapse = " | ")))
ref <- read.delim(file.path(ref_dir, "paired_real_AB.tsv"), check.names = FALSE, colClasses = c(code = "character"))
for (code in names(g$real)) {
  got <- g$real[[code]]; want <- ref[ref$code == code, ]; i <- match(want$Feature, got$Feature)
  expect(nrow(got) == nrow(want) && !anyNA(i) && max(abs(got$pval[i] - want$pval)) < 1e-12 && max(abs(got$pval.adj[i] - want$pval.adj)) < 1e-12 &&
         max(abs(got$log2FC[i] - want$log2FC)) < 1e-12 && identical(as.character(got$ordering[i]), want$ordering) &&
         identical(as.character(got$Method[i]), want$Method), paste("2c: paired", code, "differs from DAtest 2.8.0 on R 4.1.3"))
}
ref_es <- read.delim(file.path(ref_dir, "paired_testDA_AB_es4_R5.tsv"), check.names = FALSE, colClasses = c(code = "character"))
for (code in names(g$spike)) {
  got <- as.data.frame(g$spike[[code]]); want <- ref_es[ref_es$code == code, ]
  expect(nrow(got) == 5 && identical(as.character(got$Method), want$Method) && identical(as.integer(got$Run), as.integer(want$Run)) &&
         max(abs(as.matrix(got[, c("AUC", "FPR", "FDR", "Power")]) - as.matrix(want[, c("AUC", "FPR", "FDR", "Power")]))) < 1e-12,
         paste("2d: the paired", code, "spike-in differs from DAtest 2.8.0 on R 4.1.3"))
}
expect(isTRUE(g$unpaired), "2e: the repair must not change the unpaired ttt")
expect(all(g$tagged) && all(g$single), "2e: the repair is installed once for t.test and wilcox.test, also when called twice")
# 2f. installed but wrong: the self-check stops
s <- run_child("sabotage")
expect(startsWith(s$error, "Self-check failed: DAtest's paired ttt (namespace copy) gave p = ") &&
       grepl("FALAPhyl's repair of DAtest's paired tests was installed but does not work", s$error, fixed = TRUE) &&
       endsWith(s$error, paste0(", so the paired ttt, ltt, ltt2, ttr, tta, ttc, wil codes cannot be trusted. Remove them from ",
                                "paired_DA_tests, or use the DAtest and R versions of the FALAPhyl environment.")),
       paste("2f: sabotaged repair:", s$error))
# 2g. DAtest's imports differ from 2.8.0, so the repair cannot be installed
n <- run_child("noinstall")
expect(!any(n$tagged), "2g: nothing must be installed when t.test in DAtest's imports is not stats::t.test")
if (new_r) {
  expect(isTRUE(grepl("could not be installed (DAtest's imports differ from 2.8.0)", n$error, fixed = TRUE)), paste("2g:", n$error))
} else {
  expect(is.na(n$error) && any(grepl("(without FALAPhyl's repair;", n$stderr, fixed = TRUE)), paste("2g (R < 4.4):", n$error))
}
# 2h. a DAtest whose paired tests changed: stop before installing anything
h <- run_child("guard")
expect(identical(h$error, paste0("FALAPhyl's repair of DAtest's paired t-tests and Wilcoxon test (da_paired.R) was written for ",
  "DAtest 2.8.0, and this DAtest (", as.character(utils::packageVersion("DAtest")), ") differs: DA.ttt no longer calls ",
  "t.test(x ~ predictor, paired = TRUE, ...). The repair must be checked against this DAtest before paired_diff can run.")) &&
  !any(h$tagged), paste("2h:", h$error))
# 2i. the job scripts run DAtest with cores = 1 (PSOCK workers would not have the repair)
calls <- grep("testDA(", readLines(file.path(scripts, "DApair_effectsize.R")), fixed = TRUE, value = TRUE)
expect(length(calls) == 2 && all(grepl("run_(custom|datest)_testDA\\(.*R = runs", calls)), paste("2i: DApair_effectsize.R must score with run_custom_testDA and run_datest_testDA:", paste(calls, collapse = " | ")))
expect(sum(grepl("cores = 1, effectSize = effectSize, R = R)", readLines(file.path(scripts, "da_custom_methods.R")), fixed = TRUE)) == 2,
       "2i: run_custom_testDA and run_datest_testDA must pass cores = 1 and R")

# ---- 3. The scripts ----
design_run <- function(v, tests = "ttt,lli,msf,wil,CPLM,foo", subject = "subject_ID") {
  out <- file.path(tmp, paste0(v, "_design.txt")); unlink(out)
  r <- run_script(file.path(scripts, "DApair_design.R"), c("-d", shQuote(file.path(tmp, v)), "-c", "condition",
                  "-u", shQuote(subject), paste0("--tests=", tests), "-o", shQuote(out)))
  r$record <- if (file.exists(out)) readLines(out) else character()
  r
}
job_args <- function(v, code, out, extra = character()) c("-i", shQuote(cmp_file(v, ".tsv")), "-m", shQuote(cmp_file(v, ".txt")),
  "-c", "condition", "-s", "0", "-r", "0", "-a", "0", "-t", code, "-o", shQuote(out), extra)
real_run <- function(v, code, extra = character()) {
  out <- file.path(tmp, paste0(v, "_", code, "_real.tsv"))
  r <- run_script(file.path(scripts, "DApair_test.R"), job_args(v, code, out, c("-u", "subject_ID", extra)))
  r$table <- if (file.exists(out)) read.delim(out, check.names = FALSE) else NULL
  r
}
spike_run <- function(v, code, runs = "2", extra = character()) {
  out <- file.path(tmp, paste0(v, "_", code, "_es.tsv"))
  r <- run_script(file.path(scripts, "DApair_effectsize.R"), job_args(v, code, out,
                  c("-u", "subject_ID", "-e", "4", "-p", shQuote(paste0(tmp, "/")), "--runs", runs, extra)))
  r$table <- if (file.exists(out)) read.delim(out, check.names = FALSE) else NULL
  r
}
goes_on <- paste("With --keep-going, the ranking goes on without the methods that are left out of it, and its plots name them. Their own tests of your data",
                 "stop, with this reason and what to do in their logs, so paired_diff ends with an error.")
not_yet <- "paired_diff does not start before the codes marked 'Remove from paired_DA_tests' are out of that list."
# 3a. the design record of a group with one paired comparison and two between-subject ones
r <- design_run("threeway")
expect(r$status == 0, paste("3a: DApair_design.R failed:", fail_text(r)))
expect(identical(r$record, c(
  "paired_diff design for condition (subject column subject_ID)",
  "Methods (paired_DA_tests): ttt, lli, msf, wil, CPLM, foo",
  "Left out of the ranking in every comparison: msf, because DAtest has no paired version of msf (metagenomeSeq fitFeatureModel); zig fits the subject as random effect.",
  paste0("Remove from paired_DA_tests: foo, because ", paired_problems("foo", NULL), "."),
  "",
  design_line(40, 40, 20, 20),
  "",
  "Not analysed: A!C. 0 of its 40 subjects have samples in both A and C, so there is no within-subject difference to test (diff compares these groups between subjects).",
  "Not analysed: B!C. 0 of its 40 subjects have samples in both B and C, so there is no within-subject difference to test (diff compares these groups between subjects).",
  "",
  goes_on, not_yet)),
  paste("3a: record:", paste(r$record, collapse = "\n")))
expect(all(r$record[nzchar(r$record)] %in% r$stderr), "3a: the record must also be printed")
expect(identical(sort(list.files(file.path(tmp, "threeway"))), c("A!B.tsv", "A!B.txt")), "3a: A!C and B!C must be removed")
# 3b. fewer than 5 subjects: lli is left out of the ranking, wil and CPLM get a WARNING
r <- design_run("four", "ttt,lli,wil,CPLM")
expect(r$status == 0 && identical(r$record[3:9], c(
  "", design_line(8, 8, 4, 4), few_four,
  paste0("  Left out of the ranking: lli, because ", paired_problems("lli", d3), "."),
  paste0("  WARNING for wil: ", paired_notes("wil", d3), "."),
  paste0("  WARNING for CPLM: ", paired_notes("CPLM", d3), "."), "")) && identical(tail(r$record, 1), goes_on), paste("3b: record:", paste(r$record, collapse = "\n")))
r <- design_run("complete", "ttt,lli")
expect(r$status == 0 && identical(tail(r$record, 1), "Every listed method fits the design of every analysed comparison."), "3b: last line with nothing marked")
#     the codes with which paired_diff does not start (check_da_codes() in rules/DAtest_pair.smk has the same ones), and a list in which no method fits
r <- design_run("complete", "ttt,kru,lrm,abc")
expect(r$status == 0 && identical(r$record[c(3:5, length(r$record))], c(paste0("Remove from paired_DA_tests: ", c("kru", "lrm", "abc"), ", because ",
       vapply(c("kru", "lrm", "abc"), paired_problems, "", d = NULL), "."), not_yet)) && !any(grepl("ranking goes on|Left out of the ranking", r$record)), paste("3b: kru, lrm and abc:", paste(r$record, collapse = "\n")))
at_start <- sub(".*paired_DA_tests\", \\(", "", grep('check_da_codes("paired_diff"', readLines(file.path(root, "workflow", "rules", "DAtest_pair.smk")), fixed = TRUE, value = TRUE))
at_start <- regmatches(at_start, gregexpr("[a-z0-9]+", at_start))[[1]]
expect(setequal(at_start, c(names(.removed_codes), .paired_no_start)), paste("3b: the codes that stop paired_diff at its start:", paste(at_start, collapse = ", ")))
r <- design_run("four", "lli,neb,msf")
expect(r$status == 0 && identical(tail(r$record, 1), paste("None of the listed methods can be ranked, so there will be no ranking and no plots, and their own tests of your data stop.",
       "List a method that fits in paired_DA_tests, for example wil.")) && !goes_on %in% r$record, paste("3b: no method fits:", paste(r$record, collapse = "\n")))
# 3c. samples with no group value: the comparison is not analysed, and its files are removed
r <- design_run("blank")
expect(r$status == 0 && "Not analysed: A!. 2 of its samples have no value in condition (S21, S22), so it is not a comparison of two groups." %in% r$record &&
       identical(sort(list.files(file.path(tmp, "blank"))), c("A!B.tsv", "A!B.txt")), paste("3c:", fail_text(r)))
#     levels whose samples have no subject: their comparisons are not analysed, with those samples named (and without the
#     between-subject pointer), and the others run; C!D, with no subject at all, does not stop the group
not_paired <- function(cmp, a, b, s, tail = ".") paste0("Not analysed: ", cmp, ". 0 of its ", s, " subjects have samples in both ",
  a, " and ", b, ", so there is no within-subject difference to test", tail)
no_subject <- function(n, ids) paste0("  Left out: ", n, " sample(s) with no value in the subject column subject_ID: ", ids, ".")
r <- design_run("noidCD", "ttt")
expect(r$status == 0 && identical(r$record, c(
  "paired_diff design for condition (subject column subject_ID)", "Methods (paired_DA_tests): ttt", "", design_line(40, 40, 20, 20), "",
  not_paired("A!C", "A", "C", 20), no_subject(20, "S21, S22, S23, S24, S25, S26, S27, S28, ... (12 more)"),
  not_paired("B!C", "B", "C", 20), no_subject(20, "S21, S22, S23, S24, S25, S26, S27, S28, ... (12 more)"),
  not_paired("C!D", "C", "D", 0), no_subject(40, "S01, S02, S03, S04, S05, S06, S07, S08, ... (32 more)"),
  "", "Every listed method fits the design of every analysed comparison.")) &&
  identical(sort(list.files(file.path(tmp, "noidCD"))), c("A!B.tsv", "A!B.txt")),
  paste("3c: levels with no subject:", fail_text(r), "| record:", paste(r$record, collapse = "\n")))
# 3d. no comparison left: stop, and remove nothing
r <- design_run("between")
expect(r$status != 0 && any(grepl(paste0("Error: paired_diff cannot analyse condition: in none of its comparisons do 2 or more subjects ",
  "have samples in both groups, so there is no within-subject difference to test. Column 'condition' does not vary within subjects: ",
  "use the diff target for this grouping. paired_diff is for groups sampled on the same subjects (for example visits). Run it ",
  "without condition, for example with --config 'group=[\"<column>\"]' naming only such columns; diff compares condition between ",
  "subjects."), r$stderr, fixed = TRUE)) && length(list.files(file.path(tmp, "between"))) == 2 && !length(r$record), paste("3d:", fail_text(r)))
#     when samples with no subject or no reads are why, the lines name them and the stop does not blame the group column:
#     a subject column with no value for any sample stops as unusable, and missing subjects are pointed out
no_pairs <- function(middle = "") paste0("Error: paired_diff cannot analyse condition: in none of its comparisons do 2 or more ",
  "subjects have samples in both groups, so there is no within-subject difference to test.", middle, " paired_diff is for groups ",
  "sampled on the same subjects (for example visits). Run it without condition, for example with --config 'group=[\"<column>\"]' ",
  "naming only such columns; diff compares condition between subjects.")
stopped <- function(r, v, lines) r$status != 0 && all(lines %in% r$stderr) && !any(grepl("vary within subjects", r$stderr, fixed = TRUE)) &&
  length(list.files(file.path(tmp, v))) == 2 && !length(r$record)
r <- design_run("noids", "ttt")
expect(stopped(r, "noids", c(not_paired("A!B", "A", "B", 0), no_subject(40, "S01, S02, S03, S04, S05, S06, S07, S08, ... (32 more)"),
  paste0("Error: Column 'subject_ID' (config key subjectID) has no value for any sample in the comparisons of condition. paired_diff ",
         "needs the subject of each sample: fill in that column in the mapping file, or set subjectID to the column that names the ",
         "subject (for example the patient)."))), paste("3d: a subject column with no value:", fail_text(r)))
r <- design_run("noidA", "ttt")
expect(stopped(r, "noidA", c(not_paired("A!B", "A", "B", 20), no_subject(20, "S01, S02, S03, S04, S05, S06, S07, S08, ... (12 more)"),
  no_pairs(paste0(" 20 of its samples have no value in the subject column subject_ID, so they were left out: S01, S02, S03, S04, ",
                  "S05, S06, S07, S08, ... (12 more). If they come from subjects with samples in another group, fill in their ",
                  "subject in the mapping file.")))), paste("3d: no subject for the A samples:", fail_text(r)))
r <- design_run("zeroB", "ttt")
expect(stopped(r, "zeroB", c(not_paired("A!B", "A", "B", 20), "  Left out: 20 sample(s) with no reads: S21, S22, S23, S24, S25, S26, S27, S28, ... (12 more).",
  no_pairs())), paste("3d: no reads in the B samples:", fail_text(r)))
# 3e. the subject column not given, or not in the mapping file
r <- design_run("complete", subject = "")
expect(r$status != 0 && any(grepl(err_of(rd("complete", "")), r$stderr, fixed = TRUE)), paste("3e: empty -u:", fail_text(r)))
r <- design_run("complete", subject = "patient")
expect(r$status != 0 && any(grepl("Column 'patient' (config key subjectID) is not in the mapping file", r$stderr, fixed = TRUE)), paste("3e: -u patient:", fail_text(r)))
# 3e2. no method code (an empty paired_DA_tests)
for (none in c("", "' , '")) {
  r <- design_run("complete", none)
  expect(r$status != 0 && any(grepl("^Error: Config key paired_DA_tests lists no method for paired_diff", r$stderr)) && !length(r$record),
         paste("3e2: no method code must stop the design check:", fail_text(r)))
}
# 3f. non-ASCII subjects in a folder with an en dash, in the C locale (radix sort() stops there on such text)
if (nzchar(utf8_locale)) {
  old <- Sys.getlocale("LC_CTYPE"); Sys.setlocale("LC_CTYPE", utf8_locale)
  uni <- file.path(tmp, "test\u2013uni")
  dir.create(uni)
  n <- as.integer(sub("subj", "", map$subject_ID))
  m <- map; m$subject_ID <- ifelse(n %% 2 == 0, sprintf("pat\u00e9%02d", n), sprintf("\u60a3\u8005%02d", n))
  keep <- !(n %in% c(3, 4) & map$condition == "B")
  writeLines(enc2utf8(c(paste(names(m), collapse = "\t"), do.call(paste, c(m[keep, ], sep = "\t")))), file.path(uni, "A!B.txt"), useBytes = TRUE)
  write.table(cnt[keep, ], file.path(uni, "A!B.tsv"), quote = FALSE, sep = "\t", col.names = NA)
  rec <- file.path(tmp, "uni_design.txt")
  status <- system2("Rscript", c("--vanilla", shQuote(file.path(scripts, "DApair_design.R")), "-d", shQuote(uni), "-c", "condition",
                                 "-u", "subject_ID", "--tests=ttt", "-o", shQuote(rec)), stdout = FALSE, stderr = FALSE,
                    env = c(r_libs_env(), "LC_ALL=C", "LANG=C"))
  Sys.setlocale("LC_CTYPE", old)
  got <- if (file.exists(rec)) readLines(rec, encoding = "UTF-8") else character()
  expect(status == 0 && identical(got[4:5], c(
    "Paired design of A!B (subject column subject_ID): 36 of 38 samples, from the 18 of 20 subjects with samples in both A and B; one sample per subject in each group.",
    "  Left out: 2 subject(s) with samples in A only, so with no within-subject difference: pat\u00e904, \u60a3\u800503.")),
    paste("3f: the design check in the C locale:", status, paste(got, collapse = " | ")))
}
# 3g. DApair_test.R: paired ttt and wil on the real data, as DAtest 2.8.0 on R 4.1.3
for (code in c("ttt", "wil")) {
  r <- real_run("complete", code)
  want <- ref[ref$code == code, ]; i <- match(want$Feature, r$table$Feature)
  expect(r$status == 0 && !anyNA(i) && max(abs(r$table$pval[i] - want$pval)) < 1e-12 && max(abs(r$table$pval.adj[i] - want$pval.adj)) < 1e-12 &&
         identical(r$table$Method[i], want$Method) && design_line(40, 40, 20, 20) %in% r$stderr, paste("3g:", code, fail_text(r)))
}
# 3h. only the subjects in both groups reach the method: DApair_test.R on incomplete pairs equals a paired t-test by hand
r <- real_run("missing", "ttt")
dm <- rd("missing")
rel <- apply(t(cnt[!id %in% drop, ])[, dm$keep], 2, function(x) x / sum(x))
A <- which(dm$group == "A"); B <- which(dm$group == "B")
A <- A[order(as.character(dm$subject[A]))]; B <- B[order(as.character(dm$subject[B]))]
hand <- apply(rel[1:10, ], 1, function(f) t.test(f[A], f[B], paired = TRUE)$p.value)
expect(r$status == 0 && identical(as.character(dm$subject[A]), as.character(dm$subject[B])) &&
       max(abs(r$table$pval[match(names(hand), r$table$Feature)] - hand)) < 1e-12 && all(format(dm) %in% r$stderr),
       paste("3h: DApair_test.R on incomplete pairs:", fail_text(r)))
# 3i. a method that DAtest does not rank on this design: its own test of the data stops before DAtest loads and says what to do. Its scoring
#     job ends without an error, before DAtest loads too, with one row without numbers and the reason: the ranking leaves the method out
left_out <- function(r, code, why) r$status == 0 && identical(names(r$table), c("Method", "AUC", "FPR", "FDR", "Power", "Run", "left_out")) && nrow(r$table) == 1 &&
  r$table$Method == code && all(is.na(r$table[2:6])) && identical(r$table$left_out, why)
for (x in list(list("four", "lli", d3), list("complete", "msf", d0))) {
  a <- real_run(x[[1]], x[[2]]); b <- spike_run(x[[1]], x[[2]]); why <- paired_problems(x[[2]], x[[3]])
  stop_lines <- strsplit(paired_stop_message(x[[2]], x[[3]], why), "\n")[[1]]
  expect(a$status != 0 && is.null(a$table) && paste("Error:", stop_lines[1]) %in% a$stderr && all(stop_lines[-1] %in% a$stderr), paste("3i: the test of the data with", x[[2]], ":", fail_text(a)))
  expect(left_out(b, x[[2]], why) && paste0("NOTE: ", x[[2]], " is left out of the ranking: ", why, ".") %in% b$stderr && !any(grepl("The paired variable", c(b$stdout, b$stderr), fixed = TRUE)),
         paste("3i: the scoring job of", x[[2]], ":", paste(unlist(b$table), collapse = ", "), fail_text(b)))
}
#     a code that does not exist stops both
a <- real_run("complete", "foo"); b <- spike_run("complete", "foo")
expect(a$status != 0 && b$status != 0 && is.null(b$table) && any(grepl("'foo' is not a method code that paired_diff knows", b$stderr, fixed = TRUE)), paste("3i: foo:", fail_text(b)))
#     no taxon is in every sample, which erq2 needs (test_da_custom.R, part 15): its scoring job finds out in the spike-in runs
cg <- cnt; for (i in seq_len(ncol(cg))) cg[1 + i %% nrow(cg), i] <- 0
write_cmp("gaps", cg, map); b <- spike_run("gaps", "erq2")
expect(left_out(b, "erq2", "needs at least one taxon that every sample has, and the spike-in tables have none"), paste("3i: erq2 without a taxon in every sample:", fail_text(b)))
#     abc2 with a covariate that differs between the samples that are summed into one, or that leaves one sample in a group: these are
#     not mistakes in the list either. Its own test of the data stops with the same words
covariate <- function(name) { f <- file.path(tmp, "covariates.txt"); m <- utils::read.delim(cmp_file("repeated", ".txt"), check.names = FALSE, colClasses = "character")
  m$depth <- seq_len(nrow(m)); who <- as.integer(factor(m$subject_ID)); m$rare <- ifelse(m$condition == "B" | who == who[m$condition == "A"][1], who, NA); utils::write.table(m, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  c(paste0("--abc2=", shQuote(paste0('{"covariates": "', name, '", "pseudo_sens": false}'))), paste0("--abc2_mapping=", shQuote(f))) }
for (x in list(c("depth", "^abc2's covariate depth differs between .*, the samples that paired_diff sums into one sample .* \\(config key abc2: covariates\\)$"),
               c("rare", "^after leaving out samples with missing covariates, A!B has .* of A; abc2 needs at least 2 in each group \\(config key abc2: covariates\\)\\.?$"))) {
  a <- real_run("repeated", "abc2", covariate(x[1])); b <- spike_run("repeated", "abc2", extra = covariate(x[1])); why <- if (is.null(b$table)) "" else b$table$left_out
  expect(left_out(b, "abc2", why) && grepl(x[2], why) && !endsWith(why, ".") && a$status != 0 && is.null(a$table) && any(grepl(why, a$stderr, fixed = TRUE)), paste("3i: abc2 with the covariate", x[1], ":", why, "|", fail_text(b), "|", fail_text(a)))
}
# 3j. DApair_effectsize.R: the paired ttt spike-in as DAtest 2.8.0 on R 4.1.3 (5 runs, effect size 4)
r <- spike_run("complete", "ttt", "5")
want <- ref_es[ref_es$code == "ttt", ]
expect(r$status == 0 && nrow(r$table) == 5 && identical(r$table$Method, want$Method) &&
       max(abs(as.matrix(r$table[, c("AUC", "FPR", "FDR", "Power")]) - as.matrix(want[, c("AUC", "FPR", "FDR", "Power")]))) < 1e-12 &&
       all(c("The paired variable has 20 levels", "ttt: 5 of 5 spike-in runs scored.") %in% c(r$stdout, r$stderr)), paste("3j:", fail_text(r)))
#     with the effect size 1 nothing is spiked. Four pairs cannot give wil a p-value below 0.125, so it finds nothing in any run, which is right
r <- spike_run("four", "wil", extra = c("-e", "1"))
expect(r$status == 0 && nrow(r$table) == 2 && all(r$table$AUC == 0.5) && all(r$table[c("FPR", "FDR", "Power")] == 0), paste("3j: wil with the effect size 1:", paste(unlist(r$table), collapse = ", "), fail_text(r)))
# 3k. the spike-in on incomplete pairs uses the 16 subjects with samples in both groups, and prints the same design lines
r <- spike_run("missing", "ttt", "1")
expect(r$status == 0 && all(c("The paired variable has 16 levels", "ttt: 1 of 1 spike-in runs scored.", format(dm)) %in% c(r$stdout, r$stderr)),
       paste("3k:", fail_text(r)))
# 3l. a between-subject comparison stops before DAtest, and --runs must be a whole number
r <- spike_run("between", "ttt")
expect(r$status != 0 && "  - 0 subject(s) have samples in both A and B, so there is no within-subject difference to test." %in% r$stderr &&
       !any(grepl("The paired variable", c(r$stdout, r$stderr), fixed = TRUE)), paste("3l:", fail_text(r)))
r <- spike_run("complete", "ttt", "0")
expect(r$status != 0 && any(grepl("--runs must be a whole number of at least 1 (config key paired_DA_runs), not '0'.", r$stderr, fixed = TRUE)),
       paste("3l: --runs 0:", fail_text(r)))
# 3m. several samples per subject and group reach the methods summed, in both scripts: the real-data ttt equals a paired
#     t-test by hand on the summed relative abundances, and the spike-in runs ttt (DAtest leaves it out unless each subject
#     has one sample per group)
r <- real_run("repeated", "ttt")
rel2 <- apply(s2, 2, function(x) x / sum(x))
A <- which(d2$group == "A"); B <- which(d2$group == "B")
hand2 <- apply(rel2[1:10, ], 1, function(f) t.test(f[A], f[B], paired = TRUE)$p.value)
expect(r$status == 0 && identical(as.character(d2$subject[A]), as.character(d2$subject[B])) && nrow(r$table) == nrow(counts) &&
       max(abs(r$table$pval[match(names(hand2), r$table$Feature)] - hand2)) < 1e-12 && format(d2) %in% r$stderr,
       paste("3m: DApair_test.R on summed samples:", fail_text(r)))
r <- spike_run("repeated", "ttt", "1")
expect(r$status == 0 && all(c("The paired variable has 20 levels", "ttt: 1 of 1 spike-in runs scored.", format(d2)) %in% c(r$stdout, r$stderr)),
       paste("3m: DApair_effectsize.R on summed samples:", fail_text(r)))

# ---- 4. The rules ----
pair_smk <- readLines(file.path(root, "workflow", "rules", "DAtest_pair.smk"))
tsv_smk <- readLines(file.path(root, "workflow", "rules", "make_tsv.smk"))
expect("rule testDApair:" %in% pair_smk && !any(grepl("rule testDApair with", pair_smk, fixed = TRUE)), "4a: rule testDApair is named testDApair")
expect(any(grepl("--runs {params.runs}", pair_smk, fixed = TRUE)) && any(grepl("runs=PAIRED_DA_RUNS", pair_smk, fixed = TRUE)) &&
       any(grepl("DApair_design.R", tsv_smk, fixed = TRUE)), "4a: the rules pass --runs and run the design check")
# testDApair reads makeBiomForEffectSizePaired's copy of each comparison, which leaves out what paired_diff does not
# analyse, not makeBiomForDAtest's
tda <- pair_smk[seq(match("rule testDApair:", pair_smk), grep("^def ids_testDApair", pair_smk))]
expect(sum(grepl("\"data/tmp/diffPaired/EffectSize–{sample}–", tda, fixed = TRUE)) == 2 && !any(grepl("tmp/diff/DAtest", tda, fixed = TRUE)) &&
       !any(grepl("makeBiomForDAtest.get", pair_smk, fixed = TRUE)), "4a: testDApair reads the paired checkpoint's files")
# The checkpoint runs DApair_design.R, which sources da_custom_methods.R and da_paired.R, on R 3.6.3: no native pipe or
# placeholder, no backslash lambda and no raw string outside comments (R 4.0-4.2 syntax that R 3.6.3 cannot parse)
r4_syntax <- function(f) {
  pd <- utils::getParseData(parse(f, keep.source = TRUE))
  pd <- pd[pd$terminal, ]
  bad <- pd$token %in% c("PIPE", "PLACEHOLDER", "PIPEBIND") | pd$text == "\\" | (pd$token == "STR_CONST" & grepl("^[rR]", pd$text))
  if (any(bad)) paste0(basename(f), ":", pd$line1[bad], " ", pd$text[bad]) else character(0)
}
probe <- tempfile(fileext = ".R")                          # the check finds each of them, and not in a comment
writeLines(c("f <- \\(x) x |> sum()   # |> \\(x) r\"(a)\"", "g <- function(x) x |> f(y = _)", "h <- r\"(a\\b)\""), probe)
expect(identical(r4_syntax(probe), paste0(basename(probe), c(":1 \\", ":1 |>", ":2 |>", ":2 _", ":3 r\"(a\\b)\""))),
       paste("4a: the syntax check missed R >= 4.0 syntax:", paste(r4_syntax(probe), collapse = "; ")))
r4 <- unlist(lapply(file.path(scripts, c("da_paired.R", "da_custom_methods.R", "DApair_design.R")), r4_syntax))
expect(!length(r4), paste("4a: R >= 4.0 syntax in a file the checkpoint runs on R 3.6.3:", paste(r4, collapse = "; ")))
smk <- find_program("FALAPHYL_SNAKEMAKE", "snakemake")
if (!nzchar(smk)) {
  skip("test_da_paired.R part 4b (the rules)", "snakemake", "FALAPHYL_SNAKEMAKE")
} else {
  wd <- file.path(tmp, "rules"); dir.create(file.path(wd, "data"), recursive = TRUE)
  invisible(file.symlink(file.path(root, "workflow"), file.path(wd, "workflow")))
  invisible(file.copy(file.path(root, "data", "falaphyl.yaml"), file.path(wd, "data")))
  invisible(file.copy(file.path(root, "tests", "data", "test.txt"), file.path(wd, "data", "test.txt")))
  invisible(file.create(file.path(wd, "data", "test.biom")))   # a dry run needs the inputs only to exist
  dry <- function(overlay = character(), extra = character()) {
    cfg <- shQuote(file.path(root, "tests", "falaphyl_test.yaml"))
    if (length(overlay)) { f <- tempfile("overlay", wd, ".yaml"); writeLines(overlay, f); cfg <- paste(cfg, shQuote(f)) }
    out <- suppressWarnings(system(sprintf("cd %s && %s -s workflow/snakefile -n -p --cores 1 paired_diff_design --configfile %s %s 2>&1",
                                           shQuote(wd), shQuote(smk), cfg, paste(extra, collapse = " ")), intern = TRUE))
    list(status = if (is.null(attr(out, "status"))) 0 else attr(out, "status"), out = out,
         cmd = grep("DApair_design.R -d data/tmp/diffPairedtmp/test", out, value = TRUE, fixed = TRUE))
  }
  r <- dry()
  expect(r$status == 0 && length(r$cmd) == 1 && grepl(" -c condition -u subject_ID --tests=[A-Za-z0-9,]+ -o data/diffpaired/test", r$cmd),
         paste("4b: the design check command:", paste(tail(r$out, 10), collapse = " | ")))
  r <- dry("subjectID: []")
  expect(r$status == 0 && grepl(" -u '' --tests=", r$cmd, fixed = TRUE), "4b: an empty subjectID renders -u ''")
  r <- dry("subjectID: [\"subject ID\"]")
  expect(r$status == 0 && grepl(" -u 'subject ID' --tests=", r$cmd, fixed = TRUE), "4b: a subjectID with a space is quoted")
  runs_error <- "Config key paired_DA_runs must be one whole number of at least 1, for example paired_DA_runs: [20] (DAtest's default); it is "
  r <- dry(extra = "--config paired_DA_runs=5")
  expect(r$status == 0, "4b: paired_DA_runs=5 is accepted")
  for (case in list(list(character(), "--config paired_DA_runs=0", "0."), list(character(), "--config paired_DA_runs=2.5", "2.5."),
                    list("paired_DA_runs: [5, 6]", character(), "[5, 6]."), list("paired_DA_runs: [true]", character(), "[True]."),
                    list("paired_DA_runs: \"\\u00b2\"", character(), "'"))) {   # a superscript 2, which Python counts as a digit
    r <- dry(case[[1]], case[[2]])
    expect(r$status != 0 && any(grepl(paste0(runs_error, case[[3]]), r$out, fixed = TRUE)),
           paste("4b: paired_DA_runs", case[[3]], "should stop the workflow:", paste(tail(r$out, 5), collapse = " | ")))
  }
}

unlink(tmp, recursive = TRUE)
