# Task 2c: DA_plot.R assigns each DAtest result file to a method by the file's own folder name
# (<input>/effectSize–<N>–<code>/<levelA>!<levelB>.tsv), never by matching codes in the path.
# N may be any number Snakemake writes for a DA_effectSize value (2, 1.5, 2.0, 1e-05); a folder named
# effectSize–… that does not parse, or two folders for one effect size and code, stop the run.
# Task 11 (H-L): with the configured codes and effect sizes (--tests, --effect_sizes, as the rules pass them), only
# their folders are read; folders left from an earlier config are named on one WARNING line, and a missing one stops.
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))

scripts <- file.path(root, "workflow", "scripts")
plot_script <- file.path(scripts, "DA_plot.R")
dunn_script <- file.path(scripts, "DA_dunn.R")
tmp <- tempfile("daplot"); dir.create(tmp)
set.seed(1234)

codes <- c("adx", "adxs", "lin", "lli", "lli2", "per")
effect_sizes <- c(2, 5)
comparisons <- c("baseline!periodontitis", "baseline!healthy")
label <- function(code) paste0("Fake method (", code, ")")
decoy <- "DECOY (outside the layout)"
out_cols <- c("Method", "AUC", "FPR", "FDR", "Power", "Run", "comparison", "effect_size", "test_type", "score")

# One file shaped like DAtest's testDA()$table: a few runs of one method (run 3 dropped, as after a
# failed spike-in run). Returns the table with the fields DA_plot.R should add.
write_result <- function(dir, file, method, es = NA, code = NA, runs = c(1, 2, 4)) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  n <- length(runs)
  tab <- data.frame(Method = method, AUC = round(runif(n, 0.5, 1), 4), FPR = round(runif(n, 0, 0.1), 4),
                    FDR = round(runif(n, 0, 0.3), 4), Power = round(runif(n), 4), Run = runs)
  write.table(tab, file.path(dir, file), sep = "\t", quote = FALSE, row.names = FALSE)
  invisible(cbind(tab, comparison = sub("\\.tsv$", "", file), effect_size = es, test_type = code))
}
# DA_plot.R opens the effectSize–<N>–<code> folders with readr, which needs a UTF-8 locale: run_script gives it one
expect(nzchar(utf8_locale), "test_da_plot.R needs a UTF-8 locale (C.UTF-8 or en_US.UTF-8), and none is installed")
run_plot <- function(input, outdir, extra = character()) {   # extra: e.g. the --tests and --effect_sizes options
  dir.create(outdir, showWarnings = FALSE)
  paths <- file.path(outdir, c(o = "AUC_FDR_Power.txt", a = "AUC.svg", p = "Power.svg", f = "FDR.svg", s = "Score.svg"))
  names(paths) <- c("o", "a", "p", "f", "s")
  args <- unlist(lapply(names(paths), function(k) c(paste0("-", k), shQuote(paths[[k]]))))
  r <- run_script(plot_script, c("-i", shQuote(input), args, extra))
  r$paths <- paths
  r$table <- if (file.exists(paths[["o"]])) read.delim(paths[["o"]], check.names = FALSE, stringsAsFactors = FALSE)
  r
}
fail_text <- function(r) paste(tail(r$stderr, 5), collapse = " ")

# A. Every substring trap at once: the sample and group parts of the path contain codes ("per" in
#    periodontal, "sam" in samples, "lin" in baseline), so do the level names ("lin" in baseline, "per"
#    in periodontitis), and adx/adxs and lli/lli2 are prefixes of each other.
input <- file.path(tmp, "periodontal_samples–baseline_group–minAbd0minR0minS0", "AUC_FDR_Power")
expected <- NULL
for (es in effect_sizes) for (code in codes) for (comp in comparisons) {
  expected <- rbind(expected, write_result(file.path(input, paste0("effectSize–", es, "–", code)),
                                           paste0(comp, ".tsv"), label(code), es, code))
}

r <- run_plot(input, file.path(tmp, "outA"))
expect(r$status == 0, paste("DA_plot.R failed:", fail_text(r)))
out <- r$table
expect(!is.null(out), "DA_plot.R wrote no AUC_FDR_Power table")
expect(identical(colnames(out), out_cols), paste("output columns are", paste(colnames(out), collapse = ",")))
expect(nrow(out) == nrow(expected), paste("DA_plot.R wrote", nrow(out), "rows for", nrow(expected), "input rows"))
for (code in codes) {
  got <- sort(unique(out$Method[out$test_type == code]))
  expect(identical(got, label(code)), paste0("test_type ", code, " has the Method label(s) ",
                                             paste(got, collapse = " | "), "; expected only ", label(code)))
}
key <- paste(out$test_type, out$comparison, out$effect_size, out$Run)
expect(!anyDuplicated(key), paste("duplicate (test_type, comparison, effect_size, Run) rows, e.g.", key[anyDuplicated(key)]))
expect(setequal(out$test_type, codes), paste("test_types are", paste(sort(unique(out$test_type)), collapse = ",")))
expect(setequal(paste(out$test_type, out$effect_size), paste(expected$test_type, expected$effect_size)),
       "every (test_type, effect size) from the folders must appear, and no other")
expect(setequal(out$comparison, comparisons), paste("comparisons are", paste(unique(out$comparison), collapse = ",")))
# every row carries the values of its own file
both <- merge(expected, out, by = c("test_type", "comparison", "effect_size", "Run"), suffixes = c(".in", ".out"))
expect(nrow(both) == nrow(expected), "rows do not pair up one-to-one with the input rows")
for (v in c("Method", "AUC", "FPR", "FDR", "Power")) {
  expect(isTRUE(all.equal(both[[paste0(v, ".in")]], both[[paste0(v, ".out")]])), paste(v, "was not read from the row's own file"))
}
expect(isTRUE(all.equal(out$score, (out$AUC - 0.5) * out$Power - out$FDR)), "score is no longer (AUC - 0.5) * Power - FDR")
for (k in c("a", "p", "f", "s")) {
  expect(file.exists(r$paths[[k]]) && file.size(r$paths[[k]]) > 0, paste(basename(r$paths[[k]]), "is missing or empty"))
}

# DA_dunn.R compares the methods (score ~ test_type) on exactly the six codes, per comparison
dunn_out <- file.path(tmp, "nonparam_test_for_scores.txt")
d <- run_script(dunn_script, c("-i", shQuote(r$paths[["o"]]), "-o", shQuote(dunn_out)))
expect(d$status == 0, paste("DA_dunn.R failed:", fail_text(d)))
dunn <- if (file.exists(dunn_out)) readLines(dunn_out, warn = FALSE) else character()
pairs <- regmatches(dunn, regexpr("[A-Za-z0-9._]+ - [A-Za-z0-9._]+", dunn))
groups <- unique(unlist(strsplit(pairs, " - ", fixed = TRUE)))
expect(setequal(groups, codes), paste("Dunn's groups are", paste(sort(groups), collapse = ","), "; expected the six codes"))
expect(length(pairs) == length(comparisons) * choose(length(codes), 2),
       paste("Dunn's test should have", length(comparisons) * choose(length(codes), 2), "pairs, has", length(pairs)))
# Its p-values are two-sided: P is 2 * pnorm(-|Z|) of its own row. P.adjusted is the Benjamini-Hochberg adjustment of P over the
# pairs of the comparison, as from p.adjust(). dunn.test()'s own one lacks the last step, the running minimum
number <- "(-?[0-9.]+(?:e[-+][0-9]+)?)"
rows <- do.call(rbind, regmatches(dunn, regexec(paste0("^[0-9]+ +([^ ]+) +[^ ]+ - [^ ]+ +", paste(rep(number, 3), collapse = " +"), "$"), dunn, perl = TRUE)))
expect(grepl(" Z +P +P[.]adjusted$", dunn[1]) && identical(nrow(rows), length(pairs)), paste("Dunn's table must have the columns Z, P and P.adjusted in every row:", paste(head(dunn, 2), collapse = " | ")))
Z <- as.numeric(rows[, 3]); P <- as.numeric(rows[, 4]); adjusted <- as.numeric(rows[, 5])
expect(all(abs(P - 2 * pnorm(-abs(Z))) < 1e-5), paste("Dunn's P must be two-sided, 2 * pnorm(-|Z|); the first row has Z", Z[1], "and P", P[1]))
want <- ave(P, rows[, 2], FUN = function(p) p.adjust(p, "BH"))
expect(all(abs(adjusted - want) < 1e-5), paste("Dunn's P.adjusted must be the Benjamini-Hochberg adjustment of P within each comparison:", paste(which(abs(adjusted - want) >= 1e-5), collapse = ", "), "are not"))
no_last_step <- ave(P, rows[, 2], FUN = function(p) pmin(1, p * length(p) / rank(p, ties.method = "first")))
expect(any(no_last_step > want + 1e-4), "the test needs a P that the last step of this adjustment changes")

# A2. The points of the runs are spread sideways only, so each stands at its value: two methods with the same values in
#     every run give two heights in each plot, for the points and for the circles of the means
inputA2 <- file.path(tmp, "same_values", "AUC_FDR_Power")
same <- list(lin = data.frame(AUC = 0.9, FPR = 0.05, FDR = 0.1, Power = 0.8), lli = data.frame(AUC = 0.7, FPR = 0.05, FDR = 0.2, Power = 0.4))
for (es in effect_sizes) for (code in names(same)) {
  dirA2 <- file.path(inputA2, paste0("effectSize–", es, "–", code)); dir.create(dirA2, recursive = TRUE)
  write.table(cbind(Method = label(code), same[[code]], Run = 1:4), file.path(dirA2, "baseline!healthy.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
r <- run_plot(inputA2, file.path(tmp, "outA2"))
heights <- function(svg) {   # of the circles in the panel; those of the legend are the furthest to the right, one below the other
  d <- sub('.* d="', "", grep('<path fill.* C ', readLines(svg), value = TRUE))
  at <- vapply(regmatches(d, gregexpr("-?[0-9.]+", d)), function(n) apply(matrix(as.numeric(n), nrow = 2), 1, function(v) mean(range(v))), numeric(2))
  round(at[2, at[1, ] < max(at[1, ]) - 1], 1)
}
for (k in c("a", "p", "f", "s")) {
  h <- if (file.exists(r$paths[[k]])) heights(r$paths[[k]])
  expect(length(h) == 2 * 2 * (4 + 1) && length(unique(h)) == 2, paste0(basename(r$paths[[k]]), ": ", length(h), " circles of 2 values stand at ", length(unique(h)), " heights"))
}

# B. "effectSize" elsewhere is never read: the input sits under a folder whose own name has the
#    layout's form, next to a look-alike folder, a nested folder, a stray file and a non-tsv file.
inputB <- file.path(tmp, "effectSize–9–lin", "AUC_FDR_Power")
expectedB <- write_result(file.path(inputB, "effectSize–3–lli"), "baseline!healthy.tsv", label("lli"), 3, "lli")
write_result(file.path(inputB, "old_effectSize–3–lli"), "baseline!healthy.tsv", decoy)   # name only contains the form
write_result(file.path(inputB, "effectSize–3–lli", "nested"), "baseline!healthy.tsv", decoy) # parent folder is "nested"
write_result(inputB, "baseline!healthy.tsv", decoy)                                           # directly in the input folder
write_result(file.path(inputB, "effectSize–3–lli"), "notes.txt", decoy)                       # not a .tsv
r <- run_plot(inputB, file.path(tmp, "outB"))
expect(r$status == 0, paste("DA_plot.R failed on look-alike paths:", fail_text(r)))
expect(!is.null(r$table) && !any(r$table$Method == decoy), "a file outside the effectSize–<N>–<code>/*.tsv layout was read")
expect(!is.null(r$table) && nrow(r$table) == nrow(expectedB), "look-alike paths: wrong number of rows")
expect(!is.null(r$table) && all(r$table$effect_size == 3) && all(r$table$test_type == "lli"),
       "effect size and code must come from the file's own folder, not from elsewhere in the path")
expect(any(grepl("old_effectSize", r$stderr, fixed = TRUE)), "a skipped look-alike folder should be named in the log")

# C. No effectSize–<N>–<code> folder at all: stop with a message that names the input folder
inputC <- file.path(tmp, "no_layout", "AUC_FDR_Power")
write_result(file.path(inputC, "effectSize_2_lin"), "baseline!healthy.tsv", decoy)          # underscores, not EN DASH
write_result(inputC, "baseline!healthy.tsv", decoy)
r <- run_plot(inputC, file.path(tmp, "outC"))
expect(r$status != 0, "an input folder without effectSize–<N>–<code> folders must stop the run")
expect(any(grepl("No DAtest result files", r$stderr, fixed = TRUE)) && any(grepl(inputC, r$stderr, fixed = TRUE)),
       paste("the stop message should say so and name the input folder, got:", fail_text(r)))
expect(!file.exists(r$paths[["o"]]), "no table should be written when there is no input")

# D. A missing input folder stops with a message that names it
missing_dir <- file.path(tmp, "not_there")
r <- run_plot(missing_dir, file.path(tmp, "outD"))
expect(r$status != 0 && any(grepl(missing_dir, r$stderr, fixed = TRUE)),
       paste("a missing input folder should stop with its name, got:", fail_text(r)))

# E. Effect sizes that are not whole numbers. Snakemake writes each DA_effectSize value into the folder
#    name as Python prints it (1.5; 2.0 for a YAML 2.0; 1e-05 for 0.00001), and DA_effectsize.R runs
#    DAtest with as.numeric() of that text. These folders are read with that exact value: next to a whole
#    one (E1, the review's repro, where they used to be skipped with only a WARNING) and on their own
#    (E2, where the run used to stop with "No DAtest result files").
check_rows <- function(r, expected, what) {   # the table holds exactly the expected rows, each read from its own file
  expect(r$status == 0, paste0(what, ": DA_plot.R failed: ", fail_text(r)))
  out <- r$table
  expect(!is.null(out) && nrow(out) == nrow(expected), paste0(what, ": DA_plot.R wrote ",
         if (is.null(out)) "no table" else paste(nrow(out), "rows"), " for ", nrow(expected), " input rows"))
  if (is.null(out)) return(invisible())
  got <- sort(unique(paste(out$test_type, out$effect_size)))
  want <- sort(unique(paste(expected$test_type, expected$effect_size)))
  expect(identical(got, want), paste0(what, ": (code, effect size) read: ", paste(got, collapse = ", "),
                                      "; expected: ", paste(want, collapse = ", ")))
  both <- merge(expected, out, by = c("test_type", "comparison", "effect_size", "Run"), suffixes = c(".in", ".out"))
  expect(nrow(both) == nrow(expected), paste0(what, ": rows do not pair up one-to-one with the input rows"))
  for (v in c("Method", "AUC", "FPR", "FDR", "Power")) {
    expect(isTRUE(all.equal(both[[paste0(v, ".in")]], both[[paste0(v, ".out")]])),
           paste0(what, ": ", v, " was not read from the row's own file"))
  }
}
expect_read <- function(r, expected, what) {   # ... and no folder was skipped
  check_rows(r, expected, what)
  expect(!any(grepl("WARNING", r$stderr, fixed = TRUE)), paste0(what, ": no folder should be skipped, got: ",
                                                                paste(grep("WARNING", r$stderr, value = TRUE), collapse = " ")))
}
inputE1 <- file.path(tmp, "decimal_and_whole", "AUC_FDR_Power")
expectedE1 <- rbind(
  write_result(file.path(inputE1, "effectSize–1.5–lin"), "baseline!healthy.tsv", label("lin"), 1.5, "lin"),
  write_result(file.path(inputE1, "effectSize–2–lin"), "baseline!healthy.tsv", label("lin"), 2, "lin"))
expect_read(run_plot(inputE1, file.path(tmp, "outE1")), expectedE1, "decimal next to whole effect size")
inputE2 <- file.path(tmp, "decimal_only", "AUC_FDR_Power")
expectedE2 <- rbind(
  write_result(file.path(inputE2, "effectSize–2.0–lin"), "baseline!healthy.tsv", label("lin"), 2, "lin"),
  write_result(file.path(inputE2, "effectSize–0.5–lli"), "baseline!periodontitis.tsv", label("lli"), 0.5, "lli"),
  write_result(file.path(inputE2, "effectSize–1e-05–adx"), "baseline!healthy.tsv", label("adx"), 1e-05, "adx"),
  write_result(file.path(inputE2, "effectSize–1e+16–per"), "baseline!healthy.tsv", label("per"), 1e+16, "per"))
expect_read(run_plot(inputE2, file.path(tmp, "outE2")), expectedE2, "only effect sizes that are not whole numbers")

# F. A folder named effectSize–… whose name does not parse (a decimal comma; no code) is not skipped: its
#    rows would be missing from every output, so the run stops and names it.
inputF <- file.path(tmp, "malformed", "AUC_FDR_Power")
write_result(file.path(inputF, "effectSize–2–lin"), "baseline!healthy.tsv", label("lin"), 2, "lin")
write_result(file.path(inputF, "effectSize–1,5–lin"), "baseline!healthy.tsv", label("lin"))
write_result(file.path(inputF, "effectSize–2–"), "baseline!healthy.tsv", label("lin"))
r <- run_plot(inputF, file.path(tmp, "outF"))
errF <- paste(r$stderr, collapse = "\n")
expect(r$status != 0, "a folder named effectSize–… whose name does not parse must stop the run, not be skipped")
expect(grepl(inputF, errF, fixed = TRUE) && grepl("effectSize–1,5–lin", errF, fixed = TRUE) &&
         grepl("effectSize–2–", errF, fixed = TRUE) && !grepl("effectSize–2–lin", errF, fixed = TRUE),
       paste("the stop message should name the input folder and only the two bad folders, got:", fail_text(r)))
expect(!file.exists(r$paths[["o"]]), "no table should be written when a result folder's name does not parse")

# G. Two folders giving the same effect size and code (effectSize–2–lin and effectSize–2.0–lin, e.g. one
#    left over from an earlier spelling of DA_effectSize) would give rows that can't be told apart: stop,
#    naming both. The same effect size under another code is no clash.
inputG <- file.path(tmp, "clash", "AUC_FDR_Power")
write_result(file.path(inputG, "effectSize–2–lin"), "baseline!healthy.tsv", label("lin"), 2, "lin")
write_result(file.path(inputG, "effectSize–2.0–lin"), "baseline!healthy.tsv", label("lin"), 2, "lin")
write_result(file.path(inputG, "effectSize–2.0–lli"), "baseline!healthy.tsv", label("lli"), 2, "lli")
r <- run_plot(inputG, file.path(tmp, "outG"))
errG <- paste(r$stderr, collapse = "\n")
expect(r$status != 0, "two folders with the same effect size and code must stop the run")
expect(grepl(inputG, errG, fixed = TRUE) && grepl("effectSize–2–lin", errG, fixed = TRUE) &&
         grepl("effectSize–2.0–lin", errG, fixed = TRUE) && !grepl("effectSize–2.0–lli", errG, fixed = TRUE),
       paste("the stop message should name the input folder and only the two clashing folders, got:", fail_text(r)))
expect(!file.exists(r$paths[["o"]]), "no table should be written when two folders clash")

# H. The configured codes and effect sizes, as the rules pass DA_tests (paired_DA_tests) and DA_effectSize: only their
#    folders are read. Folders left from an earlier config are not, whatever their names: another effect size or code,
#    another spelling of a configured value (which would clash with it), a name that does not parse, a folder outside
#    the layout. One WARNING line names them all, and none of the configured folders.
configured <- c("effectSize–2–lin", "effectSize–1.5–lin", "effectSize–2–lli", "effectSize–1.5–lli")
inputH <- file.path(tmp, "stale", "AUC_FDR_Power")
expectedH <- rbind(
  write_result(file.path(inputH, configured[1]), "baseline!healthy.tsv", label("lin"), 2, "lin"),
  write_result(file.path(inputH, configured[2]), "baseline!healthy.tsv", label("lin"), 1.5, "lin"),
  write_result(file.path(inputH, configured[3]), "baseline!periodontitis.tsv", label("lli"), 2, "lli"),
  write_result(file.path(inputH, configured[4]), "baseline!periodontitis.tsv", label("lli"), 1.5, "lli"))
stale <- c("effectSize–5–lin", "effectSize–2–per", "effectSize–2.0–lin", "effectSize–1,5–lli", "old_results")
for (s in stale) write_result(file.path(inputH, s), "baseline!healthy.tsv", decoy)
r <- run_plot(inputH, file.path(tmp, "outH"), c("--tests=lin,lli", "--effect_sizes=2,1.5"))
check_rows(r, expectedH, "configured folders next to stale ones")
warnH <- grep("WARNING", r$stderr, value = TRUE)
expect(length(warnH) == 1, paste("the stale folders should be named on one WARNING line, got:", paste(warnH, collapse = " | ")))
expect(all(vapply(stale, grepl, TRUE, x = warnH, fixed = TRUE)) && !any(vapply(configured, grepl, TRUE, x = warnH, fixed = TRUE)),
       paste("the WARNING line should name every stale folder and no configured one:", warnH))
for (k in c("a", "p", "f", "s")) {
  expect(file.exists(r$paths[[k]]) && file.size(r$paths[[k]]) > 0, paste("configured folders:", basename(r$paths[[k]]), "is missing or empty"))
}

# H2. With nothing stale the options change nothing: the table of section A again, with the methods in folder order
#     whatever the order of the configured codes and effect sizes.
r <- run_plot(input, file.path(tmp, "outH2"), c("--tests=per,lli2,lli,lin,adxs,adx", "--effect_sizes=5,2"))
expect(r$status == 0 && !any(grepl("WARNING", r$stderr, fixed = TRUE)), paste("nothing stale: DA_plot.R failed or warned:", fail_text(r)))
expect(identical(r$table, read.delim(file.path(tmp, "outA", "AUC_FDR_Power.txt"), check.names = FALSE, stringsAsFactors = FALSE)),
       "with nothing stale, the configured codes and effect sizes must give the same table as reading every folder")

# H3. Configured effect sizes that are not whole numbers, as Snakemake writes them, are read with their value
inputH3 <- file.path(tmp, "configured_decimals", "AUC_FDR_Power")
expectedH3 <- rbind(
  write_result(file.path(inputH3, "effectSize–1.5–lin"), "baseline!healthy.tsv", label("lin"), 1.5, "lin"),
  write_result(file.path(inputH3, "effectSize–1e-05–lin"), "baseline!healthy.tsv", label("lin"), 1e-05, "lin"),
  write_result(file.path(inputH3, "effectSize–2.0–lin"), "baseline!healthy.tsv", label("lin"), 2, "lin"))
expect_read(run_plot(inputH3, file.path(tmp, "outH3"), c("--tests=lin", "--effect_sizes=1.5,1e-05,2.0")), expectedH3,
            "configured effect sizes that are not whole numbers")

# H4. The comparisons of this run, as the rules pass them: files of other comparisons in the configured folders (left from
#     an earlier mapping file: the same two groups the other way round, or a group that is gone) are not read. One WARNING
#     line names them, and none of this run's.
inputH4 <- file.path(tmp, "stale_comparisons", "AUC_FDR_Power")
now <- c("Group A!Group B", "Group A!v1.5, new"); old <- c("Group B!Group A", "Group A!Group D")
expectedH4 <- NULL
for (code in c("lin", "lli")) {
  dirH4 <- file.path(inputH4, paste0("effectSize–2–", code))
  for (comp in now) expectedH4 <- rbind(expectedH4, write_result(dirH4, paste0(comp, ".tsv"), label(code), 2, code))
  for (comp in old) write_result(dirH4, paste0(comp, ".tsv"), decoy)
}
as_rule <- c("--tests=lin,lli", "--effect_sizes=2", paste0("--comparisons=", shQuote(paste(now, collapse = "/"))))
r <- run_plot(inputH4, file.path(tmp, "outH4"), as_rule)
check_rows(r, expectedH4, "this run's comparisons next to stale ones")
expect(setequal(r$table$comparison, now), paste("comparisons read:", paste(unique(r$table$comparison), collapse = " | ")))
warnH4 <- grep("WARNING", r$stderr, value = TRUE)
expect(length(warnH4) == 1 && all(vapply(old, grepl, TRUE, x = warnH4, fixed = TRUE)) && !any(vapply(now, grepl, TRUE, x = warnH4, fixed = TRUE)),
       paste("one WARNING line should name the stale comparisons only, got:", paste(warnH4, collapse = " | ")))
for (f in list.files(inputH4, "Group B!Group A|Group D", recursive = TRUE, full.names = TRUE)) unlink(f)
r2 <- run_plot(inputH4, file.path(tmp, "outH4b"), as_rule)
expect(r2$status == 0 && identical(r2$table, r$table) && !any(grepl("WARNING", r2$stderr, fixed = TRUE)), "nothing stale: the same table, and no warning")
# The same results give the same plots: the points are spread at random, always from the same seed
for (k in c("a", "p", "f", "s")) expect(identical(readLines(r2$paths[[k]]), readLines(r$paths[[k]])), paste(basename(r$paths[[k]]), "changes from run to run"))

# I. A configured folder that is missing, or holds no .tsv file, stops the run: its rows would be missing from every
#    output. The message names the input folder, the missing folders (and no other) and the config keys.
inputI <- file.path(tmp, "missing", "AUC_FDR_Power")
write_result(file.path(inputI, "effectSize–2–lin"), "baseline!healthy.tsv", label("lin"), 2, "lin")
write_result(file.path(inputI, "effectSize–5–lin"), "notes.txt", decoy)              # there, but without a .tsv file
write_result(file.path(inputI, "effectSize–9–lin"), "baseline!healthy.tsv", decoy)   # stale
r <- run_plot(inputI, file.path(tmp, "outI"), c("--tests=lin,lli", "--effect_sizes=2,5"))
stopI <- grep("effectSize–2–lli", r$stderr, value = TRUE, fixed = TRUE)
expect(r$status != 0, "a configured folder that is missing must stop the run")
expect(length(stopI) == 1 && grepl(inputI, stopI, fixed = TRUE) &&
         all(vapply(c("effectSize–5–lin", "effectSize–5–lli", "DA_tests", "DA_effectSize"), grepl, TRUE, x = stopI, fixed = TRUE)) &&
         !grepl("effectSize–2–lin", stopI, fixed = TRUE) && !grepl("effectSize–9–lin", stopI, fixed = TRUE),
       paste("the stop message should name the input folder, the three missing folders and the config keys, got:", fail_text(r)))
expect(!file.exists(r$paths[["o"]]), "no table should be written when a configured folder is missing")

# J. A configured effect size that is not a number gives a folder name that does not parse: stop and name it
inputJ <- file.path(tmp, "bad_value", "AUC_FDR_Power")
write_result(file.path(inputJ, "effectSize–2–lin"), "baseline!healthy.tsv", label("lin"), 2, "lin")
write_result(file.path(inputJ, "effectSize–two–lin"), "baseline!healthy.tsv", label("lin"))
r <- run_plot(inputJ, file.path(tmp, "outJ"), c("--tests=lin", "--effect_sizes=2,two"))
errJ <- paste(r$stderr, collapse = "\n")
expect(r$status != 0 && grepl(inputJ, errJ, fixed = TRUE) && grepl("effectSize–two–lin", errJ, fixed = TRUE) &&
         !grepl("effectSize–2–lin", errJ, fixed = TRUE),
       paste("a configured effect size that is not a number should stop the run, naming its folder only, got:", fail_text(r)))
expect(!file.exists(r$paths[["o"]]), "no table should be written when a configured effect size is not a number")

# K. Two spellings of one configured value (DA_effectSize: [2, 2.0]) clash, as in G; the same spelling twice does not
inputK <- file.path(tmp, "clash_configured", "AUC_FDR_Power")
expectedK <- write_result(file.path(inputK, "effectSize–2–lin"), "baseline!healthy.tsv", label("lin"), 2, "lin")
write_result(file.path(inputK, "effectSize–2.0–lin"), "baseline!healthy.tsv", label("lin"), 2, "lin")
r <- run_plot(inputK, file.path(tmp, "outK"), c("--tests=lin", "--effect_sizes=2,2.0"))
errK <- paste(r$stderr, collapse = "\n")
expect(r$status != 0 && grepl("effectSize–2–lin", errK, fixed = TRUE) && grepl("effectSize–2.0–lin", errK, fixed = TRUE),
       paste("two configured spellings of one effect size should stop the run, naming both folders, got:", fail_text(r)))
expect(!file.exists(r$paths[["o"]]), "no table should be written when two configured folders clash")
check_rows(run_plot(inputK, file.path(tmp, "outK2"), c("--tests=lin,lin", "--effect_sizes=2,2")), expectedK,
           "a code and an effect size configured twice")

# L. The two options go together, and neither may be empty
r <- run_plot(inputK, file.path(tmp, "outL1"), "--tests=lin")
expect(r$status != 0 && any(grepl("--effect_sizes", r$stderr, fixed = TRUE)),
       paste("--tests without --effect_sizes should stop the run, naming the missing option, got:", fail_text(r)))
r <- run_plot(inputK, file.path(tmp, "outL2"), c("--tests=", "--effect_sizes=2"))
expect(r$status != 0 && any(grepl("DA_tests", r$stderr, fixed = TRUE)),
       paste("an empty --tests should stop the run, naming DA_tests, got:", fail_text(r)))

# N. A method that could not be scored has one row without numbers and the reason in its file (column left_out: da_custom_methods.R).
#    The ranking goes on without it, and names it. lin and adxs are scored everywhere. lli is left out of one comparison, and adx of
#    all. per has no score at one of the two effect sizes of a comparison: its mean there would be over fewer effect sizes than
#    the means of the others, so it is left out there too. In the third comparison no method could be scored
inputN <- file.path(tmp, "left_out", "AUC_FDR_Power")
compsN <- c("baseline!healthy", "baseline!periodontitis", "healthy!periodontitis"); codesN <- c("adx", "adxs", "lin", "lli", "per")
whyN <- c(adx = "failed in all 20 spike-in runs; first error: it's 'odd', isn't it", adxs = "failed (adxs)", lin = "failed (lin)",
          lli = "needs at least one taxon that every sample has, and the spike-in tables have none", per = "failed (per)")
leave_out <- function(dir, comp, code) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(c("Method\tAUC\tFPR\tFDR\tPower\tRun\tleft_out", paste0(code, strrep("\tNA", 5), "\t", whyN[[code]])), file.path(dir, paste0(comp, ".tsv")))
}
scoredN <- NULL
for (es in effect_sizes) for (code in codesN) for (comp in compsN) {
  dirN <- file.path(inputN, paste0("effectSize–", es, "–", code))
  out <- comp == compsN[3] || code == "adx" || code == "lli" && comp == compsN[2] || code == "per" && comp == compsN[1] && es == 5
  if (out) leave_out(dirN, comp, code) else scoredN <- rbind(scoredN, write_result(dirN, paste0(comp, ".tsv"), label(code), es, code))
}
r <- run_plot(inputN, file.path(tmp, "outN"), c(paste0("--tests=", paste(codesN, collapse = ",")), "--effect_sizes=2,5", paste0("--comparisons=", shQuote(paste(compsN, collapse = "/")))))
expect(r$status == 0, paste("N: the ranking must go on without the methods that could not be scored:", fail_text(r)))
expect(identical(colnames(r$table), c(out_cols, "left_out")), paste("N: columns:", paste(colnames(r$table), collapse = ",")))
t <- r$table[!is.na(r$table$AUC), ]
both <- merge(scoredN, t, by = c("test_type", "comparison", "effect_size", "Run"), suffixes = c(".in", ".out"))
expect(nrow(both) == nrow(scoredN) && nrow(t) == nrow(scoredN) && isTRUE(all.equal(both$AUC.in, both$AUC.out)) && !anyNA(t$score), "N: every score must be in the table")
t <- r$table[is.na(r$table$AUC), ]
expect(setequal(paste(t$test_type, t$comparison, t$effect_size), c(outer(paste("adx", compsN), effect_sizes, paste), outer(paste("lli", compsN[2:3]), effect_sizes, paste), outer(paste(c("adxs", "lin", "per"), compsN[3]), effect_sizes, paste),
                                                                   paste("per", compsN[1], 5))) && nrow(t) == 17 && all(is.na(t$score)) && identical(t$Method, t$test_type), paste("N: rows without a score:", nrow(t)))
# the reason stands in each row of a method that is left out of a comparison, also next to the scores of the other effect sizes, and in no other row
want <- whyN[r$table$test_type]; per1 <- r$table$test_type == "per" & r$table$comparison == compsN[1]
want[per1] <- "at effect size 5: failed (per)"
ranked <- r$table$comparison != compsN[3] & r$table$test_type != "adx" & !(r$table$test_type == "lli" & r$table$comparison == compsN[2]) & !per1
want[ranked] <- NA
expect(sum(per1) == 4 && identical(r$table$left_out, unname(want)), paste("N: the column left_out:", paste(unique(paste(r$table$test_type, r$table$comparison, r$table$left_out)), collapse = " | ")))
linesN <- c("Left out of the ranking, because they could not be scored:",
            paste0("  adx in ", paste(compsN, collapse = ", "), ": ", whyN[["adx"]]),
            paste0("  adxs in ", compsN[3], ": ", whyN[["adxs"]]),
            paste0("  lin in ", compsN[3], ": ", whyN[["lin"]]),
            paste0("  lli in ", compsN[2], ", ", compsN[3], ": ", whyN[["lli"]]),
            paste0("  per in ", compsN[1], ": at effect size 5: ", whyN[["per"]]),
            paste0("  per in ", compsN[3], ": ", whyN[["per"]]))
at <- match(paste("NOTE:", linesN[1]), r$stderr)
expect(!is.na(at) && identical(r$stderr[at + seq_along(linesN[-1])], linesN[-1]), paste("N: the log must name the methods that are left out, with the reasons:", paste(r$stderr, collapse = " | ")))
# The plots: one panel for each comparison with a score, the points and circles of the ranked methods only, and the black triangle (the
# mean over the comparisons) only for the methods that are ranked in all of these panels. The names of the methods that are left out stand below
triangles <- function(svg) length(grep('<path fill.* d="M [0-9.]+ [0-9.]+ L [0-9.]+ [0-9.]+ L [0-9.]+ [0-9.]+ Z', readLines(svg)))
tall <- function(svg) as.numeric(sub('.* height="([0-9.]+)(pt)?".*', "\\1", grep("<svg ", readLines(svg), value = TRUE)[1]))
# the letters in each line below the last empty line of the plot: 116 to 128 fit on the page with the letters of the Docker image, and
# a longer line loses its first letters, so the name of the method
note_letters <- function(svg) {
  y <- as.numeric(sub('.* y="([-0-9.]+)".*', "\\1", grep('<use [^>]*#glyph', readLines(svg), value = TRUE)))
  lines <- sort(unique(y)); below <- lines[lines > lines[max(which(diff(lines) > 1.5 * min(diff(tail(lines, 3)))))]]
  vapply(below, function(l) sum(y == l), 0)
}
drawn <- function(svg, lines) { n <- note_letters(svg); length(n) == length(lines) && all(abs(n - nchar(lines)) <= 3) }   # some fonts draw "fi" as one letter
noteN <- c(strwrap(linesN, width = 115, exdent = 4), "Only the methods that are ranked in every panel have a black triangle.")
for (k in c("a", "p", "f", "s")) {
  f <- r$paths[[k]]; points <- length(heights(f))
  expect(points == 36 + 12, paste0("N: ", basename(f), " has ", points, " circles; 36 runs and 12 means are ranked"))
  expect(triangles(f) == 2 * 2, paste0("N: ", basename(f), " has ", triangles(f), " black triangles; expected lin and adxs in two panels"))
  expect(tall(f) > 2 * 720 && tall(f) < 2 * 720 + 300, paste0("N: ", basename(f), " is ", tall(f), " pt high: two panels of 720 and the lines on the methods that are left out"))
  n <- note_letters(f)
  expect(drawn(f, noteN) && max(n) <= 115, paste0("N: ", basename(f), ": letters in the lines on the methods that are left out: ", paste(n, collapse = ", "), "; expected ", paste(nchar(noteN), collapse = ", ")))
}
expect(triangles(file.path(tmp, "outA", "AUC.svg")) == 2 * 6 && tall(file.path(tmp, "outA", "AUC.svg")) == 2 * 720 && length(note_letters(file.path(tmp, "outA", "AUC.svg"))) == 5 && !file.exists(file.path(tmp, "outA", "left_out")), "N: with every method scored, each has its triangle and nothing is added below the plots")
for (k in c("AUC", "Power", "FDR", "Score")) expect(max(note_letters(file.path(tmp, "outA", paste0(k, ".svg")))) <= 128, paste0("N: ", k, ": a line of the explanation below the plot is too long for the page: ", paste(note_letters(file.path(tmp, "outA", paste0(k, ".svg"))), collapse = ", ")))
# Dunn's test: the ranked methods of each comparison, a line for the comparison without any, and the same names and reasons below the table
d <- run_script(dunn_script, c("-i", shQuote(r$paths[["o"]]), "-o", shQuote(dunn_out)))
dunn <- if (d$status == 0) readLines(dunn_out, warn = FALSE) else character()
pairs <- regmatches(dunn, regexpr("[A-Za-z0-9._]+ - [A-Za-z0-9._]+", dunn))
expect(d$status == 0 && setequal(pairs, c("adxs - lin", "adxs - lli", "lin - lli", "adxs - per", "lin - per")) && length(pairs) == 6, paste("N: Dunn's pairs:", paste(pairs, collapse = ", "), fail_text(d)))
expect(any(grepl(paste0(compsN[3], ".*No method could be scored"), dunn)), paste("N: the comparison without a score in Dunn's table:", paste(dunn, collapse = " | ")))
expect(identical(tail(dunn, length(linesN) + 1), c("", linesN)), paste("N: below Dunn's table:", paste(tail(dunn, 9), collapse = " | ")))

# N2. When no method could be scored in any comparison there is nothing to rank: stop, with the reasons, and write nothing
inputN2 <- file.path(tmp, "none_scored", "AUC_FDR_Power")
for (code in c("lin", "lli")) leave_out(file.path(inputN2, paste0("effectSize–2–", code)), compsN[1], code)
r <- run_plot(inputN2, file.path(tmp, "outN2"))
expect(r$status != 0 && any(grepl("No method could be scored", r$stderr, fixed = TRUE)) && all(paste0("  ", c("lin", "lli"), " in ", compsN[1], ": ", whyN[c("lin", "lli")]) %in% r$stderr) && !file.exists(r$paths[["o"]]),
       paste("N2: nothing scored must stop with the reasons:", fail_text(r)))

# N3. Each method has a score at effect size 2 and none at 5: the texts must not say that no method could be scored
inputN3 <- file.path(tmp, "one_size", "AUC_FDR_Power"); every <- "No method has a score at every effect size"
for (code in c("lin", "lli")) { write_result(file.path(inputN3, paste0("effectSize–2–", code)), paste0(compsN[1], ".tsv"), label(code), 2, code); leave_out(file.path(inputN3, paste0("effectSize–5–", code)), compsN[1], code) }
r <- run_plot(inputN3, file.path(tmp, "outN3"))
expect(r$status != 0 && any(grepl(every, r$stderr, fixed = TRUE)) && !any(grepl("No method could be scored", r$stderr, fixed = TRUE)), paste("N3: scores at one effect size only:", fail_text(r)))

# N5. A method without a score at several effect sizes: the sizes of each reason, the smallest first, in the table, the log and below the plots
inputN5 <- file.path(tmp, "some_sizes", "AUC_FDR_Power")
for (es in c(2, 4, 10, 16)) {
  write_result(file.path(inputN5, paste0("effectSize–", es, "–lin")), paste0(compsN[1], ".tsv"), label("lin"), es, "lin")
  if (es == 2) write_result(file.path(inputN5, "effectSize–2–lli"), paste0(compsN[1], ".tsv"), label("lli"), 2, "lli") else leave_out(file.path(inputN5, paste0("effectSize–", es, "–lli")), compsN[1], if (es == 10) "per" else "lli")
}
for (f in list.files(file.path(inputN5, "effectSize–10–lli"), full.names = TRUE)) writeLines(sub("^per\t", "lli\t", readLines(f)), f)   # another reason at this size
r <- run_plot(inputN5, file.path(tmp, "outN5")); whyN5 <- paste0("at effect sizes 4, 16: ", whyN[["lli"]], "; at effect size 10: ", whyN[["per"]])
expect(r$status == 0 && setequal(r$table$left_out[r$table$test_type == "lli"], whyN5) && paste0("  lli in ", compsN[1], ": ", whyN5) %in% r$stderr,
       paste("N5: a method without a score at several effect sizes:", paste(unique(r$table$left_out), collapse = " | "), fail_text(r)))
# lin is the only method that is ranked, and it is ranked in the only panel: nothing to say about the black triangles
expect(drawn(r$paths[["a"]], strwrap(c(linesN[1], paste0("  lli in ", compsN[1], ": ", whyN5)), width = 115, exdent = 4)), paste("N5: letters below the plot:", paste(note_letters(r$paths[["a"]]), collapse = ", ")))

# N4. The tables of real runs are long: 16 methods, 5 effect sizes and 20 runs are 1600 rows. Dunn's test must see the reasons also when
# they stand far down. Here vli is left out of a comparison whose other methods are ranked, and both methods of the second one have only some scores
codesN4 <- c(paste0("m", 10:23), "vli", "wil")
long <- data.frame(Method = rep(codesN4, each = 100), AUC = 0.6, FPR = 0.05, FDR = 0.1, Power = 0.5, Run = rep(1:20, 80), comparison = compsN[1],
                   effect_size = rep(rep(c(2, 4, 8, 16, 32), each = 20), 16), test_type = rep(codesN4, each = 100), score = round(rnorm(1600), 4), left_out = NA)
late <- which(long$test_type == "vli"); long$left_out[late] <- "at effect size 32: failed (vli)"
long <- long[-tail(late, 19), ]; long[tail(late, 20)[1], c("AUC", "FPR", "FDR", "Power", "Run", "score")] <- NA
some <- long[long$test_type %in% c("vli", "wil"), ]; some$comparison <- compsN[2]; some$left_out <- "at effect size 32: failed"
fileN4 <- file.path(tmp, "long.txt")
for (rows in list(long, rbind(long, some))) {
  write.table(rows, fileN4, sep = "\t", quote = FALSE, row.names = FALSE)
  d <- run_script(dunn_script, c("-i", shQuote(fileN4), "-o", shQuote(dunn_out)))
  dunn <- if (d$status == 0) readLines(dunn_out, warn = FALSE) else character()
  pairs <- regmatches(dunn, regexpr("[A-Za-z0-9._]+ - [A-Za-z0-9._]+", dunn))
  expect(d$status == 0 && length(pairs) == choose(15, 2) && !any(grepl("vli", pairs)) && paste0("  vli in ", compsN[1], ": at effect size 32: failed (vli)") %in% dunn,
         paste("N4: a method that is left out far down in a long table:", length(pairs), "pairs,", sum(grepl("vli", pairs)), "of them with vli;", paste(tail(dunn, 3), collapse = " | "), fail_text(d)))
}
expect(any(grepl(paste0(compsN[2], ".*", every), dunn)) && !any(grepl("No method could be scored", dunn, fixed = TRUE)), paste("N4: a comparison whose methods have only some scores:", paste(tail(dunn, 6), collapse = " | ")))

# M. The rules pass the configured codes and effect sizes, spelled as Snakemake spells them in the folder names (2.5,
#    1e-05 for 0.00001, 4.0): DA_tests to the diff plot and paired_DA_tests to the paired_diff plot, both with
#    DA_effectSize. Seen in the commands of a dry run.
smk <- find_program("FALAPHYL_SNAKEMAKE", "snakemake")
if (!nzchar(smk)) {
  skip("test_da_plot.R part M (the rules)", "snakemake", "FALAPHYL_SNAKEMAKE")
} else {
  wd <- file.path(tmp, "rules"); dir.create(file.path(wd, "data"), recursive = TRUE)
  invisible(file.symlink(file.path(root, "workflow"), file.path(wd, "workflow")))
  invisible(file.copy(file.path(root, "data", "falaphyl.yaml"), file.path(wd, "data")))
  invisible(file.copy(file.path(root, "tests", "data", "test.txt"), file.path(wd, "data", "test.txt")))
  invisible(file.create(file.path(wd, "data", "test.biom")))   # a dry run needs the inputs only to exist
  cfg <- file.path(wd, "da.yaml")
  writeLines(c("DA_tests: [lin, lli]", "paired_DA_tests: [lin]", "DA_effectSize: [2, 2.5, 0.00001, 4.0]"), cfg)
  cmd <- sprintf("cd %s && %s -s workflow/snakefile -n -p --cores 1 diff paired_diff --configfile %s %s 2>&1", shQuote(wd),
                 shQuote(smk), shQuote(file.path(root, "tests", "falaphyl_test.yaml")), shQuote(cfg))
  dry <- suppressWarnings(system(cmd, intern = TRUE))
  expect(is.null(attr(dry, "status")), paste("the dry run of diff and paired_diff failed:", paste(tail(dry, 10), collapse = " | ")))
  plot_cmd <- function(folder) grep(paste0("DA_plot.R -i data/", folder, "/"), dry, value = TRUE, fixed = TRUE)
  expect(length(plot_cmd("diff")) == 1 && grepl("--tests=lin,lli --effect_sizes=2,2.5,1e-05,4.0 ", plot_cmd("diff"), fixed = TRUE),
         paste("the diff plot rule should pass DA_tests and DA_effectSize, got:", paste(plot_cmd("diff"), collapse = " | ")))
  expect(length(plot_cmd("diffpaired")) == 1 && grepl("--tests=lin --effect_sizes=2,2.5,1e-05,4.0 ", plot_cmd("diffpaired"), fixed = TRUE),
         paste("the paired_diff plot rule should pass paired_DA_tests and DA_effectSize, got:", paste(plot_cmd("diffpaired"), collapse = " | ")))
}

unlink(tmp, recursive = TRUE)
