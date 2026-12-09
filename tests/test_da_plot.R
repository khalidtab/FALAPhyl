# Task 2c: DA_plot.R assigns each DAtest result file to a method by the file's own folder name
# (<input>/effectSize–<N>–<code>/<levelA>!<levelB>.tsv), never by matching codes in the path.
# N may be any number Snakemake writes for a DA_effectSize value (2, 1.5, 2.0, 1e-05); a folder named
# effectSize–… that does not parse, or two folders for one effect size and code, stop the run.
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
  cbind(tab, comparison = sub("\\.tsv$", "", file), effect_size = es, test_type = code)
}
# DA_plot.R opens the effectSize–<N>–<code> folders with readr, which needs a UTF-8 locale (the pipeline
# runs in one); in the C locale it cannot open them, and system2() cannot even pass an EN DASH. So
# DA_plot.R runs in a UTF-8 locale, and this process switches LC_CTYPE to it only while launching.
utf8 <- if (isTRUE(l10n_info()[["UTF-8"]])) Sys.getlocale("LC_CTYPE") else
  Find(function(l) {
    old <- Sys.getlocale("LC_CTYPE")
    ok <- nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", l)))
    Sys.setlocale("LC_CTYPE", old)
    ok
  }, c("C.UTF-8", "en_US.UTF-8", "C.utf8", "en_US.utf8"))
expect(!is.null(utf8), "test_da_plot.R needs a UTF-8 locale (C.UTF-8 or en_US.UTF-8), and none is installed")
run_script_utf8 <- function(script, args = character()) {
  old <- Sys.getlocale("LC_CTYPE")
  on.exit(Sys.setlocale("LC_CTYPE", old), add = TRUE)
  Sys.setlocale("LC_CTYPE", utf8)
  out <- tempfile(); err <- tempfile()
  on.exit(unlink(c(out, err)), add = TRUE)
  status <- system2("Rscript", c("--vanilla", shQuote(script), args), stdout = out, stderr = err,
                    env = c(paste0("R_LIBS=", shQuote(test_lib)), paste0("LC_ALL=", utf8)))
  list(status = status, stdout = readLines(out, warn = FALSE), stderr = readLines(err, warn = FALSE))
}
run_plot <- function(input, outdir) {
  dir.create(outdir, showWarnings = FALSE)
  paths <- file.path(outdir, c(o = "AUC_FDR_Power.txt", a = "AUC.svg", p = "Power.svg", f = "FDR.svg", s = "Score.svg"))
  names(paths) <- c("o", "a", "p", "f", "s")
  args <- unlist(lapply(names(paths), function(k) c(paste0("-", k), shQuote(paths[[k]]))))
  r <- run_script_utf8(plot_script, c("-i", shQuote(input), args))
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
expect_read <- function(r, expected, what) {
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

unlink(tmp, recursive = TRUE)
