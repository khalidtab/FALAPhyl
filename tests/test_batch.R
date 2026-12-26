# Task 6: batch-effect diagnostics and the optional MMUPHin correction (batch_effects.R)
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))
.libPaths(c(test_lib, .libPaths()))
suppressWarnings(suppressMessages(library(vegan)))

tsv <- file.path(root, "tests", "data", "test.tsv")
be  <- file.path(root, "workflow", "scripts", "batch_effects.R")
tmp <- tempfile("batch"); dir.create(tmp)

# Distance matrices from the fixture, written the way rule beta_div writes them
counts <- read.delim(tsv, skip = 1, check.names = FALSE, row.names = 1)
dists <- c("bray", "jaccard")
dist_files <- file.path(tmp, paste0("test_", dists, ".tsv"))   # ASCII names: the tests may run in a C locale
for (k in seq_along(dists))
  write.table(as.matrix(vegdist(t(counts), dists[k])), dist_files[k], sep = "\t", col.names = NA, quote = FALSE)

# Mapping file: the fixture plus batch columns with known properties
m <- read.delim(file.path(root, "tests", "data", "test.txt"), check.names = FALSE, stringsAsFactors = FALSE)
lvl <- split(seq_len(nrow(m)), m$condition)
m$batch_conf <- NA_character_                     # strongly confounded: V = 0.65, every expected count 10
m$batch_conf[lvl$A] <- rep(c("run1", "run2"), c(18, 2))
m$batch_conf[lvl$B] <- rep(c("run1", "run2"), c(2, 18))
m$batch_conf[lvl$C] <- rep(c("run1", "run2"), c(10, 10))
m$batch_full <- ifelse(m$condition == "A", "run1", "run2")     # completely confounded: no correction possible
m$batch_nested <- paste0("plate", m$condition, ave(seq_len(nrow(m)), m$condition, FUN = function(i) seq_along(i) %% 2))  # 2 plates per condition
subj <- as.integer(factor(m$subject_ID)); visit <- ave(seq_along(subj), subj, FUN = seq_along)
m$batch_block <- paste0("run", visit + 3 * (subj > 10))       # subjects 1-10 in runs 1-3, 11-20 in runs 4-6: aliased, V = 0.45
m$batch_small <- m$batch; m$batch_small[c(1, 2, 21, 41)] <- "run3"  # a 4-sample run: expected counts < 5
m$batch_na <- m$batch; m$batch_na[c(5, 30)] <- NA
m$batch_one <- m$batch; m$batch_one[5] <- "run3"               # S05 alone in run3
m$batch_same <- c(A = "run1", B = "run2", C = "run3")[m$condition]   # one batch per condition
map <- file.path(tmp, "test.txt")
write.table(m, map, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

svgs <- file.path(tmp, paste0("PCoA_batch_", dists, ".svg"))
run_diag <- function(batch, correct = FALSE, group = "condition", out = file.path(tmp, "diag.tsv")) {
  unlink(c(out, svgs))
  r <- run_script(be, c("-t", "diagnose", "-i", shQuote(paste(dist_files, collapse = ",")), "-d", paste(dists, collapse = ","),
                        "-m", shQuote(map), "-b", shQuote(batch), "-g", shQuote(group), "-c", if (correct) "TRUE" else "FALSE",
                        "-p", "99", "-o", shQuote(out), "-s", shQuote(paste(svgs, collapse = ",")), "-x", "8", "-y", "6"))
  r$file <- out
  r
}
# Diagnostics file: "# " header lines, then "## <name>" sections, each a tab-separated table
read_diag <- function(file) {
  l <- readLines(file, warn = FALSE)
  starts <- grep("^## ", l)
  ends <- c(starts[-1] - 1, length(l))
  secs <- lapply(seq_along(starts), function(k)
    read.delim(text = l[(starts[k] + 1):ends[k]], quote = "", check.names = FALSE, stringsAsFactors = FALSE))
  list(header = l[seq_len(starts[1] - 1)], sec = setNames(secs, sub("^## ", "", l[starts])))
}
quiet <- function(r) length(r$stdout) == 0 && length(r$stderr) == 0   # no stray warnings or messages

# 1. fixture batch (partially confounded with condition): contingency, association test, adonis2 rows, plots
r <- run_diag("batch")
expect(r$status == 0, paste("diagnose failed:", paste(r$stderr, collapse = " ")))
expect(quiet(r), paste("diagnose printed output:", paste(c(r$stdout, r$stderr), collapse = " ")))
d <- read_diag(r$file)
expect("# condition: n = 60" %in% d$header, "missing '# condition: n = 60' header")
expect(!any(grepl("WARNING", d$header)), "no warning expected without correction")
ct <- d$sec[["contingency: condition x batch"]]
expect(!is.null(ct), "contingency section missing")
expect(identical(ct$condition, c("A", "B", "C")) && identical(ct$run1, c(16L, 6L, 11L)) && identical(ct$run2, c(4L, 14L, 9L)),
       "contingency counts differ from the fixture (A 16/4, B 6/14, C 11/9)")
as <- d$sec[["association"]]
expect(all(c("group", "test", "p", "cramers_v", "flag") %in% colnames(as)), "association table lacks the CONFOUNDED flag field or V")
tb <- table(m$condition, m$batch)
ref <- chisq.test(tb, correct = FALSE)      # every expected count is 9 or 11
v <- sqrt(unname(ref$statistic) / sum(tb))  # min(dim) - 1 = 1
expect(nrow(as) == 1 && as$group == "condition" && as$test == "chi-square", "expected counts >= 5 must use the chi-square test")
expect(abs(as$p - ref$p.value) < 1e-8, "chi-square p differs from chisq.test(correct = FALSE)")
expect(abs(as$cramers_v - v) < 1e-8 && abs(v - 0.4103) < 1e-4, "Cramer's V must be 0.4103 on the fixture")
expect(as$flag == "none", "V = 0.41 is below 0.5 and must not be flagged CONFOUNDED")
ad <- d$sec[["adonis2"]]
expect(all(c("group", "distance", "model", "term", "R2", "Pr(>F)") %in% colnames(ad)), "adonis2 table columns missing")
mm <- m; mm$condition <- factor(mm$condition); mm$batch <- factor(mm$batch)
for (k in seq_along(dists)) {
  rows <- ad[ad$distance == dists[k], ]
  b <- rows[rows$model == "batch" & rows$term == "batch", ]
  expect(nrow(b) == 1, paste(dists[k], "lacks the R2 row of batch alone"))
  gb <- rows[rows$model == "condition + batch", ]
  expect(all(c("condition", "batch") %in% gb$term), paste(dists[k], "lacks the R2 rows of condition and batch by margin"))
  D <- as.dist(as.matrix(read.table(dist_files[k], sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)))
  r1 <- adonis2(D ~ batch, data = mm, by = "terms", permutations = 9)   # R2 does not depend on the permutations
  r2 <- adonis2(D ~ condition + batch, data = mm, by = "margin", permutations = 9)
  expect(abs(b$R2 - r1["batch", "R2"]) < 1e-10, paste(dists[k], "batch-alone R2 differs from adonis2"))
  expect(abs(gb$R2[gb$term == "condition"] - r2["condition", "R2"]) < 1e-10 &&
         abs(gb$R2[gb$term == "batch"] - r2["batch", "R2"]) < 1e-10, paste(dists[k], "margin R2 differs from adonis2"))
  pv <- c(b[["Pr(>F)"]], gb[["Pr(>F)"]][gb$term %in% c("condition", "batch")])
  expect(all(pv > 0 & pv <= 1), paste(dists[k], "adonis2 p-values must lie in (0, 1]"))
  expect(file.exists(svgs[k]) && file.size(svgs[k]) > 1000, paste(dists[k], "PCoA_batch plot not written"))
  s <- readLines(svgs[k], warn = FALSE)
  expect(any(grepl("run1", s)) && any(grepl("run2", s)), paste(dists[k], "PCoA_batch plot has no batch legend"))
}

# 1b. several groups: one block per group; the plot uses the first group (shapes only up to 6 levels)
r <- run_diag("batch", group = "subject_ID,condition")
expect(r$status == 0 && quiet(r), paste("two-group diagnose failed or printed output:", paste(r$stderr, collapse = " ")))
d <- read_diag(r$file)
expect(all(c("# subject_ID: n = 60", "# condition: n = 60") %in% d$header), "one n line per group expected")
expect(all(c("contingency: subject_ID x batch", "contingency: condition x batch") %in% names(d$sec)), "one contingency table per group expected")
expect(identical(d$sec$association$group, c("subject_ID", "condition")) && d$sec$association$test[1] == "Fisher's exact",
       "one association row per group expected (20 subjects x 2 runs: expected counts < 5)")
expect(setequal(unique(d$sec$adonis2$model), c("batch", "subject_ID + batch", "condition + batch")), "adonis2 models for both groups expected")

# 2. strongly confounded batch: flagged; with correction on, a warning in the diagnostics and the log
tb <- table(m$condition, m$batch_conf)
v <- sqrt(unname(chisq.test(tb, correct = FALSE)$statistic) / sum(tb))
r <- run_diag("batch_conf", correct = TRUE)
expect(r$status == 0, paste("confounded diagnose failed:", paste(r$stderr, collapse = " ")))
d <- read_diag(r$file)
expect(d$sec$association$flag == "CONFOUNDED" && abs(d$sec$association$cramers_v - v) < 1e-8 && v > 0.5,
       "V = 0.65 must be flagged CONFOUNDED")
expect(any(grepl("^# WARNING: condition is CONFOUNDED with batch_conf", d$header)), "the diagnostics need a CONFOUNDED warning when correction is on")
expect(any(grepl("WARNING: condition is CONFOUNDED with batch_conf", r$stderr)), "the log needs the CONFOUNDED warning")
r <- run_diag("batch_conf", correct = FALSE)
d <- read_diag(r$file)
expect(r$status == 0 && d$sec$association$flag == "CONFOUNDED", "flag must not depend on the correction switch")
expect(!any(grepl("WARNING", d$header)), "the correction warning is only for correct: true")

# 2b. complete confounding (fix round 1): with correction on, the diagnostics must say that MMUPHin cannot correct,
#     not that a corrected table is written. The design decides, not V: the block batch is aliased with subject_ID at V = 0.45.
for (case in list(c(b = "batch_full", g = "condition", flag = "CONFOUNDED"), c(b = "batch_nested", g = "condition", flag = "CONFOUNDED"),
                  c(b = "batch_block", g = "subject_ID", flag = "none"))) {
  r <- run_diag(case[["b"]], correct = TRUE, group = case[["g"]])
  expect(r$status == 0, paste(case[["b"]], "diagnose failed:", paste(r$stderr, collapse = " ")))
  d <- read_diag(r$file)
  msg <- sprintf("WARNING: MMUPHin cannot correct: %s and %s are completely confounded", case[["g"]], case[["b"]])
  expect(any(startsWith(d$header, paste("#", msg))) && any(grepl("no corrected table will be written", d$header)),
         paste(case[["b"]], "diagnostics need the 'MMUPHin cannot correct' warning"))
  expect(!any(grepl("still written", d$header)), paste(case[["b"]], "diagnostics must not claim that the corrected table is written"))
  expect(any(startsWith(r$stderr, msg)), paste(case[["b"]], "the log needs the 'MMUPHin cannot correct' warning"))
  expect(d$sec$association$flag == case[["flag"]], paste(case[["b"]], "flag must be", case[["flag"]]))
}
expect(abs(read_diag(r$file)$sec$association$cramers_v - sqrt(0.2)) < 1e-8, "the block batch has V = sqrt(1/5) = 0.447")
r <- run_diag("batch", correct = TRUE)          # the fixture batch can be corrected: no warning, no note
expect(r$status == 0 && quiet(r) && !any(grepl("WARNING|Note", read_diag(r$file)$header)), "fixture batch with correction on must be clean")

# 3. an expected count below 5 switches to Fisher's exact test
r <- run_diag("batch_small")
expect(r$status == 0, paste("small-batch diagnose failed:", paste(r$stderr, collapse = " ")))
as <- read_diag(r$file)$sec$association
expect(as$test == "Fisher's exact", "expected counts < 5 must use Fisher's exact test")
expect(abs(as$p - fisher.test(table(m$condition, m$batch_small))$p.value) < 1e-8, "Fisher p differs from fisher.test")

# 3b. a table too large for the exact algorithm (4 groups x 6 runs, 300 samples, one 2-sample run): Monte Carlo Fisher p
set.seed(1)
big <- data.frame(`#SampleID` = sprintf("X%03d", 1:300), grp = sample(LETTERS[1:4], 300, replace = TRUE),
                  run = sample(paste0("run", 1:6), 300, replace = TRUE, prob = c(1, 1, 1, 1, 1, 0.03)), check.names = FALSE)
big_tb <- table(big$grp, big$run)
expect(inherits(try(fisher.test(big_tb), silent = TRUE), "try-error"), "the 4 x 6 table no longer defeats the exact algorithm")
big_map <- file.path(tmp, "big.txt"); big_dist <- file.path(tmp, "big_euclidean.tsv"); big_out <- file.path(tmp, "big_diag.tsv")
write.table(big, big_map, sep = "\t", quote = FALSE, row.names = FALSE)
Db <- as.matrix(dist(matrix(rnorm(900), 300))); dimnames(Db) <- list(big[[1]], big[[1]])
write.table(Db, big_dist, sep = "\t", col.names = NA, quote = FALSE)
r <- run_script(be, c("-t", "diagnose", "-i", shQuote(big_dist), "-d", "euclidean", "-m", shQuote(big_map), "-b", "run", "-g", "grp",
                      "-p", "9", "-o", shQuote(big_out), "-s", shQuote(file.path(tmp, "big.svg"))))
expect(r$status == 0 && quiet(r), paste("large-table diagnose failed or printed output:", paste(r$stderr, collapse = " ")))
as <- read_diag(big_out)$sec$association
set.seed(1234); ref <- fisher.test(big_tb, simulate.p.value = TRUE, B = 1e5)$p.value
expect(as$test == "Fisher's exact (Monte Carlo, B = 100000)" && abs(as$p - ref) < 0.01, "large tables need the Monte Carlo Fisher p")

# 4. missing batch values: complete cases, and the header says how many were dropped (Review Focus 2)
r <- run_diag("batch_na")
expect(r$status == 0, paste("NA diagnose failed:", paste(r$stderr, collapse = " ")))
d <- read_diag(r$file)
expect("# condition: n = 58 (2 dropped: missing batch_na)" %in% d$header, "missing '# condition: n = 58 (2 dropped: missing batch_na)' header")
ct <- d$sec[["contingency: condition x batch_na"]]
expect(sum(ct$run1 + ct$run2) == 58, "the contingency table must hold the 58 complete samples")

# 5. a column that is not in the mapping file stops with its name and the config key (Review Focus 1)
r <- run_diag("not_a_batch")
expect(r$status != 0, "an unknown batch column must fail")
expect(any(grepl("not_a_batch", r$stderr)) && any(grepl("batch: column", r$stderr)), "error must name the column and 'batch: column'")
expect(!file.exists(r$file), "no diagnostics on error")
r <- run_diag("batch", group = "not_a_group")
expect(r$status != 0 && any(grepl("not_a_group", r$stderr)) && any(grepl("config key group", r$stderr)),
       "an unknown group column must fail naming the column and the group key")

# 6. correction: same dimensions, non-negative integer counts, zeros kept, library sizes kept, mapping unchanged
run_corr <- function(batch, group = "condition") {
  out <- file.path(tmp, "corrected.tsv"); mo <- file.path(tmp, "corrected.txt"); unlink(c(out, mo))
  r <- run_script(be, c("-t", "correct", "-i", shQuote(tsv), "-m", shQuote(map), "-b", shQuote(batch), "-g", shQuote(group),
                        "-o", shQuote(out), "-a", shQuote(mo)))
  r$tab <- if (file.exists(out)) as.matrix(read.delim(out, check.names = FALSE, row.names = 1)) else NULL
  r$map <- if (file.exists(mo)) readLines(mo, warn = FALSE) else NULL
  r
}
X <- as.matrix(counts)
r <- run_corr("batch")
expect(r$status == 0, paste("correct failed:", paste(r$stderr, collapse = " ")))
expect(quiet(r), paste("correct printed output:", paste(c(r$stdout, r$stderr), collapse = " ")))
expect(identical(dim(r$tab), dim(X)) && identical(dimnames(r$tab), dimnames(X)), "the corrected table must keep the features and samples")
expect(all(r$tab >= 0) && all(r$tab == round(r$tab)), "corrected counts must be non-negative integers")
expect(all(r$tab[X == 0] == 0), "zeros must stay zero")
expect(max(abs(colSums(r$tab) / colSums(X) - 1)) < 0.01, "library sizes must be kept")
expect(!identical(unname(r$tab), unname(X)), "the correction changed nothing")
expect(identical(r$map, readLines(map, warn = FALSE)), "the corrected mapping file must equal the input when no sample is dropped")
first <- readLines(file.path(tmp, "corrected.tsv"), n = 2)
expect(startsWith(first[1], "#OTU ID\t") && !grepl("e\\+", first[2]), "corrected table must be in biom-convert tsv layout with plain integers")

# 7. correction of a CONFOUNDED batch still writes the table, with a warning in the log
r <- run_corr("batch_conf")
expect(r$status == 0 && !is.null(r$tab) && identical(dim(r$tab), dim(X)), "a CONFOUNDED batch must still be corrected")
expect(any(grepl("WARNING: condition is CONFOUNDED with batch_conf", r$stderr)), "the log needs the CONFOUNDED warning")

# 8. a completely confounded batch cannot be separated from the group: stop naming the group, write nothing
for (case in list(c(b = "batch_full", g = "condition"), c(b = "batch_nested", g = "condition"), c(b = "batch_block", g = "subject_ID"))) {
  r <- run_corr(case[["b"]], group = case[["g"]])
  expect(r$status != 0 && any(grepl(sprintf("MMUPHin cannot correct: %s and %s are completely confounded", case[["g"]], case[["b"]]), r$stderr, fixed = TRUE)),
         paste(case[["b"]], "complete confounding must stop with a message naming the group and the batch"))
  expect(!any(grepl("still written", r$stderr)), paste(case[["b"]], "no 'still written' warning when nothing is written"))
  expect(is.null(r$tab) && is.null(r$map), paste(case[["b"]], "no corrected table on error"))
}

# 9. samples without a batch are left out of the corrected table and its mapping file, with a warning
r <- run_corr("batch_na")
expect(r$status == 0, paste("NA correct failed:", paste(r$stderr, collapse = " ")))
expect(ncol(r$tab) == 58 && !any(c("S05", "S30") %in% colnames(r$tab)), "samples with a missing batch must be dropped")
expect(length(r$map) == 59 && !any(grepl("^S05\t|^S30\t", r$map)), "the mapping file must match the corrected samples")
expect(any(grepl("WARNING: n = 58 \\(2 dropped: missing batch_na\\)", r$stderr)), "dropped samples need a warning in the log")

# 10. the batch column must exist in correct mode too
r <- run_corr("not_a_batch")
expect(r$status != 0 && any(grepl("not_a_batch", r$stderr)) && any(grepl("batch: column", r$stderr)), "correct must name the missing column")

# 11. a sample listed twice in the mapping file cannot give a matching mapping file: stop before writing anything
dup_map <- file.path(tmp, "dup.txt")
writeLines(c(readLines(map), readLines(map)[2]), dup_map)
out <- file.path(tmp, "dup_corrected.tsv"); mo <- file.path(tmp, "dup_corrected.txt")
r <- run_script(be, c("-t", "correct", "-i", shQuote(tsv), "-m", shQuote(dup_map), "-b", "batch", "-g", "condition", "-o", shQuote(out), "-a", shQuote(mo)))
expect(r$status != 0 && any(grepl("one to one", r$stderr)) && !file.exists(out) && !file.exists(mo), "duplicated sample IDs must stop the correction")

# 12. group columns that determine each other (fix round 1): every Env 'sink' sample is a SourceSink 'sink', and the batch
#     is confounded with neither (V = 0.15 and 0.10). MMUPHin stopped with "Covariates and batch are confounded!". Now the
#     redundant column adds no covariate, so the correction runs and equals the one with Env alone, in either order.
r_env <- run_corr("batch", group = "Env")
expect(r_env$status == 0 && quiet(r_env), paste("Env correction failed or printed output:", paste(r_env$stderr, collapse = " ")))
r <- run_corr("batch", group = "Env,SourceSink")
expect(r$status == 0, paste("Env,SourceSink correction failed:", paste(r$stderr, collapse = " ")))
expect(any(startsWith(r$stderr, "Note: SourceSink is determined by Env, so it adds no covariate")), "the log must say that SourceSink adds no covariate")
expect(identical(r$tab, r_env$tab), "Env,SourceSink must give the same corrected table as Env alone")
r <- run_corr("batch", group = "SourceSink,Env")
expect(r$status == 0 && any(startsWith(r$stderr, "Note: Env is partly determined by SourceSink")), paste("SourceSink,Env correction failed:", paste(r$stderr, collapse = " ")))
expect(!is.null(r$tab) && identical(dimnames(r$tab), dimnames(r_env$tab)) && max(abs(r$tab - r_env$tab)) <= 1,
       "the order of the group columns must not change the correction")
r <- run_diag("batch", correct = TRUE, group = "Env,SourceSink")
d <- read_diag(r$file)
expect(r$status == 0 && any(startsWith(d$header, "# Note: SourceSink is determined by Env")) && !any(grepl("WARNING", d$header)),
       "diagnostics with correction on must note the redundant column and give no warning")
expect(identical(d$sec$association$flag, c("none", "none")), "Env and SourceSink are not CONFOUNDED with the fixture batch")

# 12b. a batch of one sample (S05 alone in run3): the correction cannot tell the batch from the sample. With correction on,
#      the diagnostics and the log warn and name the batch and the sample; the corrected table is still written.
one <- "WARNING: Batch run3 has one sample (S05)"
r <- run_diag("batch_one", correct = TRUE)
expect(r$status == 0 && any(startsWith(read_diag(r$file)$header, paste("#", one))) && any(startsWith(r$stderr, one)), paste("diagnostics of a batch of one sample:", paste(r$stderr, collapse = " ")))
r <- run_diag("batch_one")
expect(r$status == 0 && !any(grepl("WARNING", read_diag(r$file)$header)), "without the correction there is nothing to warn about")
r <- run_corr("batch_one")
expect(r$status == 0 && !is.null(r$tab) && any(startsWith(r$stderr, one)), paste("the correction log of a batch of one sample:", paste(r$stderr, collapse = " ")))

# 12c. a group and a batch that cannot be separated: by margin, the one that the other determines has 0 Df. vegan then
#      prints rounding errors (R2 7e-16, F Inf). The row must have NA, and a note and the plot must say why.
shown <- function(f) paste(gsub("<[^>]*>", "", grep("<text", readLines(f, warn = FALSE), value = TRUE)), collapse = "\n")
for (case in list(list(b = "batch_full", none = "batch_full", why = "every level of condition is in one batch only, so batch_full adds nothing to condition"),
                  list(b = "batch_nested", none = "condition", why = "every batch has one level of condition only, so condition adds nothing to batch_nested"),
                  list(b = "batch_same", none = c("condition", "batch_same"), why = "every level of condition has a batch of its own, so neither adds anything to the other"))) {
  r <- run_diag(case$b); d <- read_diag(r$file)
  expect(r$status == 0 && sum(startsWith(d$header, "# Note: ")) == 1 && any(grepl(case$why, d$header, fixed = TRUE)), paste0(case$b, ": the note is missing: ", paste(d$header, collapse = "\n")))
  ad <- d$sec$adonis2; ad <- ad[ad$model == paste("condition +", case$b) & ad$term %in% c("condition", case$b), ]
  zero <- ad$term %in% case$none
  expect(nrow(ad) == 4 && all(ad$Df[zero] == 0) && all(is.na(ad[zero, c("SumOfSqs", "R2", "F", "Pr(>F)")])) && !anyNA(ad[!zero, ]) && all(ad$Df[!zero] > 0), paste(case$b, "rows by margin"))
  for (f in svgs) for (v in case$none)
    expect(grepl(paste(v, "no test (confounded with", setdiff(c("condition", case$b), v)), shown(f), fixed = TRUE) && !grepl("R2 = 0.000|p = NA", shown(f)), paste(case$b, "subtitle of the plot"))
}

# 12d. names as the files have them: sample IDs like 1.10, in quotes in the mapping file (as write.table() writes them),
#      features 0001, 0002 ..., batches 1.1 and 1.10 (one batch, if they were numbers), columns called "seq run" and
#      "study arm", a row of column types (QIIME 2's #q2:types), which is no sample, and line ends in cells and in the
#      name of a column (in double quotes, as Excel writes them)
ref <- run_corr("batch"); num <- sprintf("%d.%d", (seq_len(60) - 1) %/% 10 + 1, (seq_len(60) - 1) %% 10 + 1); code <- sprintf("%04d", seq_len(nrow(X)))
oddt <- file.path(tmp, "odd.tsv"); writeLines(c(paste(c("#OTU ID", num), collapse = "\t"), paste(code, apply(X, 1, paste, collapse = "\t"), sep = "\t")), oddt)
rows <- sub("^[^\t]*", "", readLines(map)); oddm <- file.path(tmp, "odd.txt")
rows <- sub("\trun2\\b", "\t1.10", sub("\trun1\\b", "\t1.1", rows)); rows <- sub("\ttongue\t", "\t\"tongue,\n\nleft side\"\t", rows)
spaced <- function(header) sub("\tbatch\t", "\tseq run\t", sub("\tcondition\t", "\tstudy arm\t", sub("\tEnv\t", "\t\"Env\n(site)\"\t", header)))
writeLines(c(spaced(readLines(map, n = 1)), paste(c("#q2:types", rep("categorical", ncol(m) - 1)), collapse = "\t"), paste0("\"", num, "\"", rows[-1])), oddm)
out <- file.path(tmp, "odd_corrected.tsv"); mo <- file.path(tmp, "odd_corrected.txt")
r <- run_script(be, c("-t", "correct", "-i", shQuote(oddt), "-m", shQuote(oddm), "-b", "'seq run'", "-g", "'study arm'", "-o", shQuote(out), "-a", shQuote(mo)))
expect(r$status == 0, paste("correct failed on IDs like 1.10:", paste(r$stderr, collapse = " ")))
got <- strsplit(readLines(out), "\t")
expect(identical(got[[1]][-1], num) && identical(vapply(got[-1], `[`, "", 1), code), "the corrected table must have the sample IDs and the feature names of the table (0001, not 1)")
expect(all(do.call(rbind, lapply(got[-1], function(x) as.numeric(x[-1]))) == ref$tab), "...and the numbers of the plain IDs")
expect(identical(readLines(mo), readLines(oddm)), "...and the mapping file keeps its lines")

# 13-14. Snakemake level (fix round 1), on a copy of the fixture: needs snakemake and the biom CLI
smk <- find_program("FALAPHYL_SNAKEMAKE", "snakemake")
biom <- find_program("FALAPHYL_BIOM", "biom")
if (!nzchar(smk) || !nzchar(biom)) {
  skip("test_batch.R parts 13 to 15 (the rules)", "snakemake or biom", "FALAPHYL_SNAKEMAKE and FALAPHYL_BIOM")
} else {
  tool_env <- c(paste0("PATH=", shQuote(paste(dirname(biom), R.home("bin"), Sys.getenv("PATH"), sep = ":"))), r_libs_env())
  setup_wd <- function(name) {   # a working directory with the workflow and the fixture as sample "test"
    wd <- file.path(tmp, name); dir.create(file.path(wd, "data"), recursive = TRUE)
    file.symlink(file.path(root, "workflow"), file.path(wd, "workflow"))
    file.copy(file.path(root, "data", "falaphyl.yaml"), file.path(wd, "data"))
    file.copy(map, file.path(wd, "data", "test.txt"))
    st <- system2(biom, c("convert", "-i", shQuote(tsv), "-o", shQuote(file.path(wd, "data", "test.biom")), "--to-json", "--table-type='OTU table'"),
                  stdout = FALSE, stderr = FALSE, env = tool_env)
    expect(st == 0, "biom convert failed")
    wd
  }
  run_smk <- function(wd, target, cfg, args = character()) {   # cfg: yaml lines read after tests/falaphyl_test.yaml
    f <- tempfile("cfg", tmpdir = wd, fileext = ".yaml")
    writeLines(c("distances:", "     - bray   # quicker than the test config's PhILR", cfg), f)
    out <- tempfile(); on.exit(unlink(out))
    status <- system2(smk, c("-s", shQuote(file.path(wd, "workflow", "snakefile")), "-d", shQuote(wd), "--cores", "4", args, target,
                             "--configfile", shQuote(file.path(root, "tests", "falaphyl_test.yaml")), shQuote(f)),
                      stdout = out, stderr = out, env = tool_env)
    list(status = status, out = readLines(out, warn = FALSE))
  }
  scheduled <- function(r, rule)   # in the job stats table or as a job of the dry run
    any(grepl(paste0("^(", rule, "[[:space:]]+[0-9]+|(local)?rule ", rule, ":)$"), r$out, useBytes = TRUE))
  node <- function(r, rule)        # node id of a rule in `--rulegraph` output
    sub("^[[:space:]]*([0-9]+)\\[label.*$", "\\1", grep(paste0("\\[label = \"", rule, "\""), r$out, value = TRUE, useBytes = TRUE))

  # 13. Findings 1 and 4: after a run with correct: true, the documented follow-on (mysample: test_batchcorrected,
  #     correct: false) must never re-run the correction, which overwrote or deleted the corrected files: (a) turning the
  #     module off (column ""), (b) adding a group column, (c) an edited data/test.txt; and a user edit of the corrected
  #     mapping file (a smoking_color column, which the plots of the group smoking need) must survive
  #     The corrected biom file keeps the taxonomy that the features have in data/test.biom. The name of the batch column
  #     has a space.
  wd <- setup_wd("smk_follow_on")
  l <- readLines(file.path(wd, "data", "test.txt")); l[1] <- sub("\tbatch\t", "\tseq run\t", l[1]); writeLines(l, file.path(wd, "data", "test.txt"))
  tax <- file.path(tmp, "taxonomy.tsv"); writeLines(c("#OTUID\ttaxonomy", paste(rownames(counts), rownames(counts), sep = "\t")), tax)
  src <- file.path(wd, "data", "test.biom")
  st <- system2(biom, c("add-metadata", "-i", shQuote(src), "-o", shQuote(src), "--observation-metadata-fp", shQuote(tax), "--sc-separated", "taxonomy", "--output-as-json"),
                stdout = FALSE, stderr = FALSE, env = tool_env)
  expect(st == 0, "biom add-metadata failed")
  r <- run_smk(wd, "batch", c("batch:", "     column: seq run", "     correct: true"))
  expect(r$status == 0, paste("snakemake batch failed:", paste(tail(r$out, 20), collapse = "\n")))
  corrected <- file.path(wd, "data", c("test_batchcorrected.biom", "test_batchcorrected.txt"))
  expect(all(file.exists(corrected)), "snakemake batch must write the corrected biom and mapping file")
  rows <- jsonlite::fromJSON(paste(readLines(corrected[1], warn = FALSE), collapse = ""), simplifyVector = FALSE)$rows
  expect(length(rows) == nrow(counts) && all(vapply(rows, function(x) identical(paste(unlist(x$metadata$taxonomy), collapse = "; "), x$id), NA)),
         "the corrected biom file must keep the taxonomy of the source")
  follow <- c("mysample:", "     - test_batchcorrected")
  r <- run_smk(wd, "beta", c(follow, "batch:", "     column: \"\"", "     correct: false"), "-n")
  expect(r$status == 0 && !scheduled(r, "batch_correct_") && !scheduled(r, "batch_corrected_biom"),
         paste("(a) module off: the correction must not be scheduled:", paste(tail(r$out, 30), collapse = "\n")))
  r <- run_smk(wd, "alpha", c(follow, "group:", "     - condition", "     - smoking", "batch:", "     column: seq run", "     correct: false"), "-n")
  expect(r$status == 0 && !scheduled(r, "batch_correct_") && !scheduled(r, "batch_corrected_biom"),
         paste("(b) new group column: the correction must not be scheduled:", paste(tail(r$out, 30), collapse = "\n")))
  add_color <- function(f) {   # a user edit: a smoking_color column
    l <- readLines(f, warn = FALSE); body <- !startsWith(l, "#")
    l[1] <- paste0(l[1], "\tsmoking_color"); l[body] <- paste0(l[body], "\t#1b9e77"); writeLines(l, f)
  }
  add_color(file.path(wd, "data", "test.txt")); add_color(corrected[2])
  r <- run_smk(wd, "beta", c(follow, "batch:", "     column: seq run", "     correct: false"), "-n")
  expect(r$status == 0 && !scheduled(r, "batch_correct_") && !scheduled(r, "batch_corrected_biom"),
         paste("(c) edited mapping file: the correction must not be scheduled:", paste(tail(r$out, 30), collapse = "\n")))
  r <- run_smk(wd, "data/tsv/test_batchcorrected.tsv", c(follow, "batch:", "     column: \"\"", "     correct: false"))
  expect(r$status == 0 && all(file.exists(corrected)), paste("(a) real run on the corrected sample failed or lost its files:", paste(tail(r$out, 30), collapse = "\n")))
  expect(file.exists(corrected[2]) && grepl("\tsmoking_color$", readLines(corrected[2], n = 1)), "the user's edit of the corrected mapping file must survive")

  # 14. Finding 2: a completely confounded batch with correct: true. The correction stopped before the diagnostics ran
  #     (they wait for beta_div), so the user never saw the flag; the diagnostics must now be written first. The job order
  #     is checked in the rule graph (a real run could pass by timing alone), then a real run shows what the user gets.
  wd <- setup_wd("smk_confounded")
  full <- c("batch:", "     column: batch_full", "     correct: true")
  r <- run_smk(wd, "batch", full, "--rulegraph")
  d_id <- node(r, "batch_diagnostics_"); c_id <- node(r, "batch_correct_")
  expect(r$status == 0 && length(d_id) == 1 && length(c_id) == 1 && any(trimws(r$out) == paste(d_id, "->", c_id)),
         paste("batch_correct_ must wait for batch_diagnostics_:", paste(grep("->|label", r$out, value = TRUE), collapse = "\n")))
  r <- run_smk(wd, "batch", full)
  expect(r$status != 0, "the correction of a completely confounded batch must fail")
  diag <- file.path(wd, "data", "batch", "test", "batch_diagnostics.tsv")
  expect(file.exists(diag), paste("the diagnostics must be written before the correction stops:", paste(tail(r$out, 30), collapse = "\n")))
  h <- read_diag(diag)
  expect(any(startsWith(h$header, "# WARNING: MMUPHin cannot correct: condition and batch_full are completely confounded")) &&
         !any(grepl("still written", h$header)) && h$sec$association$flag == "CONFOUNDED", "the diagnostics must flag the batch and say no table is written")
  clog <- list.files(file.path(wd, "data", "logs"), pattern = "^batch_correct", full.names = TRUE)
  expect(length(clog) == 1 && any(grepl("MMUPHin cannot correct: condition and batch_full", readLines(clog, warn = FALSE), fixed = TRUE)),
         "the correction log must say why it stopped")
  expect(!any(file.exists(file.path(wd, "data", c("test_batchcorrected.biom", "test_batchcorrected.txt")))), "no corrected table on error")

  # 15. The settings (dry runs): a list of one item names the batch column, and "false" in quotes switches the correction
  #     off. A longer list, a setting that does not exist, another word for the switch, or a value where the block belongs
  #     stops the run with the key.
  wd <- setup_wd("smk_settings")
  r <- run_smk(wd, "batch", c("batch:", "     column: [batch]", "     correct: \"false\""), "-n")
  expect(r$status == 0 && any(grepl("Checking the batch column batch against condition", r$out, fixed = TRUE)) && !scheduled(r, "batch_correct_"),
         paste("column: [batch] and correct: \"false\":", paste(tail(r$out, 10), collapse = "\n")))
  for (case in list(
      list(c("batch:", "     column: [batch, smoking]"), "Config key batch: column takes one value, got a list of 2 (batch, smoking)."),
      list(c("batch:", "     colum: batch"), "Config key batch: unknown setting 'colum' (did you mean 'column'?)"),
      list(c("batch:", "     correct: maybe"), "Config key batch: correct must be true or false, got 'maybe'."),
      list("batch: run", "Config key batch must be a block of settings (column, correct), got 'run'."))) {
    r <- run_smk(wd, "batch", case[[1]], "-n")
    expect(r$status != 0 && any(grepl(case[[2]], r$out, fixed = TRUE)), paste("must stop with:", case[[2]], "- got:", paste(tail(r$out, 5), collapse = "\n")))
  }
}

unlink(tmp, recursive = TRUE)
