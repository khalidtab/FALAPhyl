# The rules of diff and paired_diff (make_tsv.smk, DAtest.smk, DAtest_pair.smk) in real runs of Snakemake with this
# computer's R and biom (no conda), on a small project: 16 samples (8 subjects, one sample in each of two groups), 16 taxa,
# two quick methods and one effect size.
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))
smk <- find_program("FALAPHYL_SNAKEMAKE", "snakemake")
if (!nzchar(smk)) skip_rest("test_da_rules.R (all of it)", "snakemake", "FALAPHYL_SNAKEMAKE")
biom <- find_program("FALAPHYL_BIOM", "biom")
if (!nzchar(biom)) skip_rest("test_da_rules.R (all of it)", "biom", "FALAPHYL_BIOM")
tmp <- tempfile("darules"); dir.create(tmp)
# Snakemake tells this handler the rule of each job (its own output leaves the name out for a rule with a message)
handler <- file.path(tmp, "jobs.py")
writeLines(c("def log_handler(msg):", "    if msg['level'] == 'job_info':", "        print('Rule of a job:', msg['name'], flush=True)"), handler)

in_utf8 <- function(expr) {   # an en dash reaches the shell as written only in a UTF-8 locale (helpers.R, run_script)
  if (nzchar(utf8_locale)) { old <- Sys.getlocale("LC_CTYPE"); on.exit(Sys.setlocale("LC_CTYPE", old)); Sys.setlocale("LC_CTYPE", utf8_locale) }
  expr
}
run_smk <- function(d, args, first_libs = character()) in_utf8({
  cmd <- sprintf("cd %s && PATH=%s %s %s -s workflow/snakefile --log-handler-script %s --configfile run.yaml %s 2>&1", shQuote(d),
                 shQuote(paste(c(R.home("bin"), Sys.getenv("PATH"), dirname(biom)), collapse = ":")), paste(r_libs_env(first_libs), collapse = " "), shQuote(smk), shQuote(handler), args)
  out <- suppressWarnings(system(cmd, intern = TRUE))
  list(status = if (is.null(attr(out, "status"))) 0 else attr(out, "status"), out = as.character(out))
})
show <- function(r) paste(c(grep("Error|error", r$out, value = TRUE), tail(r$out, 8)), collapse = " | ")
jobs <- function(r) {            # how often each rule ran, without the flag files (testDA_done and the like), which every call touches again
  ran <- sub("^Rule of a job: ", "", grep("^Rule of a job: ", r$out, value = TRUE))
  ran <- ran[!grepl("_done$|_done_abc2$|^(paired_)?diff$", ran)]
  table(factor(ran, sort(unique(ran), method = "radix")))   # the same order in every locale
}
count <- function(r, rule) { n <- jobs(r); if (rule %in% names(n)) n[[rule]] else 0L }
ran <- function(r) { n <- jobs(r); paste(names(n), n, collapse = ", ") }
idle <- function(r) r$status == 0 && !length(jobs(r))

# The project: the fixture's conditions A and B of subjects 1 to 8 (group names with a space and an en dash), its first 16 taxa
lines <- readLines(file.path(root, "tests", "data", "test.tsv"))
map <- read.delim(file.path(root, "tests", "data", "test.txt"), check.names = FALSE, colClasses = "character")
map <- map[map$subject_ID %in% sprintf("subj%02d", 1:8) & map$condition %in% c("A", "B"), ]
map$condition <- unname(c(A = "Group A", B = "Stage I–II")[map$condition])
cells <- strsplit(lines[2:18], "\t")
table_of <- function(ids) vapply(cells, function(v) paste(v[c(1, match(ids, cells[[1]]))], collapse = "\t"), "")
project <- function(name, config, samples = "test") {
  d <- file.path(tmp, name); dir.create(file.path(d, "data"), recursive = TRUE)
  invisible(file.symlink(file.path(root, "workflow"), file.path(d, "workflow")))
  invisible(file.copy(file.path(root, "data", "falaphyl.yaml"), file.path(d, "data")))
  f <- file.path(d, "table.tsv"); writeLines(c(lines[1], table_of(map[[1]])), f)
  for (s in samples) {
    st <- system2(biom, c("convert", "-i", shQuote(f), "-o", shQuote(file.path(d, "data", paste0(s, ".biom"))), "--to-json", "--table-type='OTU table'"), stdout = FALSE, stderr = FALSE)
    expect(st == 0, "biom convert failed")
    write_map(d, map, s)
  }
  writeLines(c(config, "DA_effectSize: [4]", "paired_DA_runs: 2", "DA_minabund: [0]", "DA_minread: [0]", "DA_minsample: [0]"), file.path(d, "run.yaml"))
  d
}
write_map <- function(d, m, sample = "test") write.table(m, file.path(d, "data", paste0(sample, ".txt")), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- 1. A first run, with group names that have a space and an en dash --------------------------------------------------
d <- project("one", c("mysample: [test]", "DA_tests: [wil, lin]", "paired_DA_tests: [wil, lin]"))
S <- "test–condition–minAbd0minR0minS0"; AB <- "Group A!Stage I–II"
diff_table <- function(code) file.path(d, "data/diff", S, paste0("diff–", AB, "–", code, ".tsv"))
paired_table <- function(code) file.path(d, "data/diffpaired", S, paste0("diffPaired–", AB, "–", code, ".tsv"))
run_both <- function(what) { r <- run_smk(d, "--cores 2 diff paired_diff"); expect(r$status == 0, paste(what, "failed:", show(r))); r }
r <- run_both("1: a first run of diff and paired_diff")
for (f in c(diff_table(c("wil", "lin")), paired_table(c("wil", "lin")),
            file.path(d, "data", c("diff", "diffpaired"), S, "nonparam_test_for_scores.txt")))
  expect(file.exists(f), paste("1: missing", f))
expect(nrow(read.delim(diff_table("wil"))) == 16 && nrow(read.delim(paired_table("lin"))) == 16, "1: every taxon in the tables")

# ---- 2. A finished run --------------------------------------------------------------------------------------------------
r <- run_both("2: a second run")
expect(idle(r), paste("2: a second run must do nothing:", ran(r)))
before <- readLines(diff_table("lin")); unlink(diff_table("lin"))
r <- run_both("2: a run after deleting a table")
expect(file.exists(diff_table("lin")) && identical(readLines(diff_table("lin")), before) && identical(ran(r), "testDA 1"),
       paste("2: a deleted table must come back, by its own job:", ran(r)))
expect(idle(run_both("2: the next run")), "2: and then nothing is left to do")

# ---- 3. A corrected mapping file ----------------------------------------------------------------------------------------
# The splits of a target must be those that pairwise_biom.R makes of the new mapping file
split_dir <- function(target, code) file.path(d, "data/tmp", if (target == "diff") "diff" else "diffPaired", paste0("EffectSize–", S, "–", code))
expect_new_split <- function(target, what) {
  now <- file.path(tmp, "split"); unlink(now, recursive = TRUE); dir.create(now)
  r <- run_script(file.path(root, "workflow/scripts/pairwise_biom.R"), c("-i", shQuote(file.path(d, "data/tsv/test.tsv")), "-m", shQuote(file.path(d, "data/test.txt")),
                                                                         "-g", "condition", "-o", shQuote(now)))
  expect(r$status == 0 && length(list.files(now)) == 2, paste(what, "pairwise_biom.R failed"))
  for (code in c("wil", "lin")) expect(identical(sort(list.files(split_dir(target, code))), sort(list.files(now))) &&
    all(vapply(list.files(now), function(f) identical(readLines(file.path(now, f)), readLines(file.path(split_dir(target, code), f))), NA)),
    paste0(what, " ", target, " must analyse the new mapping file (", code, ")"))
}
edited <- map; edited$age <- "50"; write_map(d, edited)
r <- run_both("3: a run after an edit of the age column")
expect(idle(r), paste("3: a column that neither target uses must run nothing:", ran(r)))
edited$subject_ID[1:2] <- edited$subject_ID[2:1]; write_map(d, edited)
old <- readLines(paired_table("wil"))
r <- run_both("3: a run after a corrected subject")
expect_new_split("paired_diff", "3: after a corrected subject,")
expect(!identical(readLines(paired_table("wil")), old) &&
       identical(ran(r), "DA_EffectSizePaired_plot 1, EffSizePowerTestPaired 2, EffectSizePaired_StatTest 1, makeBiomForEffectSizePaired 1, testDApair 2"),
       paste("3: a corrected subject must remake paired_diff and nothing of diff:", ran(r)))
expect(idle(run_both("3: the next run")), "3: and then nothing is left to do")
# the first sample moves to the other group, which also turns the name of the comparison round
edited$condition[1] <- edited$condition[16]; write_map(d, edited); before <- AB; AB <- "Stage I–II!Group A"
r <- run_both("3: a run after a corrected group")
expect_new_split("diff", "3: after a corrected group,"); expect_new_split("paired_diff", "3: after a corrected group,")
for (target in c("diff", "diffpaired")) {
  scores <- read.delim(file.path(d, "data", target, S, "AUC_FDR_Power.txt"), check.names = FALSE)
  expect(all(scores$comparison == AB) && nrow(scores) == 2 * (if (target == "diff") 20 else 2), paste("3: the ranking of", target, "must hold this run's comparison only:",
                                                                                            paste(names(table(scores$comparison)), table(scores$comparison), collapse = ", ")))
}
expect(all(file.exists(diff_table(c("wil", "lin")), paired_table(c("wil", "lin")))) && count(r, "testDA") == 2 && count(r, "testDApair") == 2, paste("3: every table must be made again:", ran(r)))
warned <- grep("WARNING", readLines(file.path(d, "data/logs", paste0("EffectSize_plot–", S, ".txt"))), value = TRUE)
expect(length(warned) == 1 && grepl(before, warned, fixed = TRUE) && !grepl(AB, warned, fixed = TRUE), paste("3: the log of the plots must name the comparison it leaves out:", warned))
expect(idle(run_both("3: the last run")), "3: and then nothing is left to do")
# a mistake in the mapping file, a run, the correction and a second run: Snakemake deletes the results of the jobs that stop, so the
# second run must bring all of them back, and they must follow the corrected file
made <- function() list.files(file.path(d, "data", c("diff", "diffpaired", "plots")), recursive = TRUE)
all_files <- made(); wrong <- edited; names(wrong)[names(wrong) == "condition"] <- "Condition"; write_map(d, wrong)
r <- run_smk(d, "--cores 2 --keep-going diff paired_diff")
expect(r$status != 0, "3: a group column that the mapping file does not have must stop diff and paired_diff")
edited$condition[c(3, 11)] <- edited$condition[c(11, 3)]; write_map(d, edited)   # the two samples of a subject change places
r <- run_both("3: a run after a corrected header")
expect(identical(made(), all_files), paste("3: files that are missing after the correction:", paste(setdiff(all_files, made()), collapse = ", ")))
expect_new_split("diff", "3: after a corrected header,"); expect_new_split("paired_diff", "3: after a corrected header,")
expect(count(r, "EffSizePowerTest") == 2 && count(r, "EffSizePowerTestPaired") == 2, paste("3: the spike-in runs must follow the corrected file:", ran(r)))
# the folder of temporary files deleted: the comparisons are made again, and the results stay as they are. From then on, Snakemake
# repeats Dunn's test of the scores in every run, because the folder of the comparisons is newer than the ranking
of_results <- function() lapply(list.files(file.path(d, "data", c("diff", "diffpaired", "plots")), recursive = TRUE, full.names = TRUE), readLines, warn = FALSE)
unlink(file.path(d, "data", "tmp"), recursive = TRUE); before <- of_results()
for (what in c("3: a run after data/tmp was deleted", "3: the run after it")) {
  r <- run_both(what); expect(identical(made(), all_files) && identical(of_results(), before), paste(what, "must leave all results as they are:", ran(r)))
  expect(!any(grepl("^(EffSizePower|testDA|DA_EffectSize)", names(jobs(r)))), paste(what, "must not run the methods again:", ran(r)))
}
# nor does a folder of an earlier version, whose results have no records, run the spike-ins of diff again (its longest jobs)
unlink(file.path(d, c("data/tmp", ".snakemake/metadata")), recursive = TRUE); r <- run_both("3: a run without records and without data/tmp")
expect(identical(of_results(), before), "3: without records and without data/tmp, the results must stay as they are")
expect(count(r, "EffSizePowerTest") == 0 && count(r, "DA_EffectSize_plot") == 0, paste("3: without records, a deleted data/tmp must not run the spike-ins of diff:", ran(r)))

# abc2 and its covariates: a corrected value makes the comparisons and abc2's results again (tables and spike-ins, unpaired and
# paired), and a column that abc2 does not use runs nothing. S99 is in the mapping file only: its age decides whether the column
# is numbers or text, and so changes the model of the other samples.
abc2_lib <- find_lib("FALAPHYL_ANCOMBC_LIB", "test-rlib-ancombc")
if (nzchar(abc2_lib) || requireNamespace("ANCOMBC", lib.loc = c(test_lib, .libPaths()), quietly = TRUE)) {
  d <- project("covariate", c("mysample: [test]", "DA_tests: [abc2]", "paired_DA_tests: [abc2]", "abc2: {covariates: \"age\", pseudo_sens: false}"))
  targets <- paste(shQuote(c(paste0("tmp/", c("testDA", "testDAPair"), "_test–condition–abc2–minAbd0minR0minS0–done.txt"),
                             paste0("data/", c("diff", "diffpaired"), "/", S, "/AUC_FDR_Power.txt"))), collapse = " ")
  AB <- "A!B"; tables <- c(diff_table("abc2"), paired_table("abc2"))
  edited <- rbind(map, map[16, ]); edited[[1]][17] <- "S99"
  edited$condition <- ifelse(edited$condition == "Group A", "A", "B"); edited$age <- rep_len(c("30", "40", "50"), 17); write_map(d, edited)
  run_abc2 <- function() run_smk(d, paste("--cores 2", targets), abc2_lib)
  r <- run_abc2(); expect(r$status == 0, paste("3: abc2 with a covariate failed:", show(r)))
  edited$smoking <- "no"; write_map(d, edited)
  r <- run_abc2(); expect(idle(r), paste("3: a column that abc2 does not use must run nothing:", ran(r)))
  for (k in c(3, 17)) {
    old <- lapply(tables, readLines); edited$age[k] <- if (k == 3) "30" else "unknown"; write_map(d, edited)
    r <- run_abc2()
    expect(r$status == 0 && !any(mapply(identical, lapply(tables, readLines), old)) &&
           identical(ran(r), paste("DA_EffectSizePaired_plot 1, DA_EffectSize_plot 1, EffSizePowerTestPaired_abc2 1, EffSizePowerTest_abc2 1,",
                                   "makeBiomForEffectSize 1, makeBiomForEffectSizePaired 1, testDA_abc2 1, testDApair_abc2 1")),
           paste("3: a changed value of abc2's covariate must reach its results, sample", edited[[1]][k], ":", ran(r), show(r)))
  }
} else skip("test_da_rules.R part 3 (abc2's covariates)", "an R library with ANCOMBC", "FALAPHYL_TEST_LIB")

# ---- 4. Two group columns at the same time ------------------------------------------------------------------------------
# Every job has its own temporary folder: it empties this one before it starts, and never touches another job's.
d <- project("two", c("mysample: [test]", "group: [condition, visit]", "DA_tests: [wil, lin]", "paired_DA_tests: [wil, lin]"))
temp <- function(...) file.path(d, "data/tmp", ...)
for (p in c("difftmp", "diffPairedtmp")) {
  dir.create(temp(p, "other job"), recursive = TRUE); writeLines("in use", temp(p, "other job", "A!B.tsv"))
  dir.create(temp(p, S)); for (x in c(".tsv", ".txt")) writeLines("x\ty", temp(p, S, paste0("Left!Over", x)))      # of a job that was stopped
}
extra <- map[1, ]; extra[[1]] <- "S99"; write_map(d, rbind(map, extra))   # a sample that the table does not have, so pairwise_biom.R has a note to write
groups <- c("condition", "visit"); of <- function(g) paste0("test–", g, "–minAbd0minR0minS0")
targets <- c(paste0("data/tmp/diff/EffectSize–", of(groups), "–wil"), paste0("data/diffpaired/", of(groups), "/paired_design.txt"),
             "tmp/testDA_test–condition–wil–minAbd0minR0minS0–done.txt")
r <- run_smk(d, paste("--cores 2 --", paste(shQuote(targets), collapse = " ")))
expect(r$status == 0, paste("4: the comparisons of two group columns made at the same time failed:", show(r)))
for (g in groups) for (x in c("diff", "diffPaired")) for (code in c("wil", "lin")) {
  f <- list.files(temp(x, paste0("EffectSize–", of(g), "–", code)))
  expect(length(f) == 2 && !any(grepl("Left!Over", f)), paste("4: the comparisons of", x, g, code, ":", paste(f, collapse = " ")))
}
expect(all(file.exists(temp(c("difftmp", "diffPairedtmp"), "other job", "A!B.tsv"))) && identical(list.files(temp("difftmp")), "other job") &&
       identical(list.files(temp("diffPairedtmp")), "other job"), "4: a job must remove its own temporary folder, and no other")
for (x in c(paste0("pairwiseBiom–", of(groups)), paste0("pairedDesign–", of(groups)), paste0("pairwiseBiom–", of("condition"), "–wil"))) {
  f <- file.path(d, "data/logs", paste0(x, ".txt")); said <- if (file.exists(f)) readLines(f) else "(no such file)"
  expect(any(grepl("NOTE.*S99", said)), paste0("4: the log ", x, ".txt must hold what pairwise_biom.R says: ", paste(tail(said, 3), collapse = " | ")))
}

# A mistake in one column, then one in the other, then both corrected with an edit: the results must follow the last file. The first run
# leaves the marker files of the other column, and they must not hide that its results are outdated. A second container with the same data
# folder must not delete them: it cannot know whether the first one is still at work
d <- project("mistakes", c("mysample: [test]", "group: [condition, visit]", "DA_tests: [wil]", "paired_DA_tests: [wil]"))
renamed <- function(column) { m <- map; names(m)[names(m) == column] <- toupper(column); m }
AB <- "Group A!Stage I–II"; r <- run_both("4: a first run"); all_files <- made(); old <- lapply(c(diff_table("wil"), paired_table("wil")), readLines)
stops <- function(column) { write_map(d, renamed(column)); r <- run_smk(d, "--cores 2 --keep-going diff paired_diff"); expect(r$status != 0, paste("4: the missing column", column, "must stop the run")) }
markers <- function() list.files(file.path(d, c("tmp", "data/tmp")), "^testDA", full.names = TRUE)
stops("visit"); left <- markers(); expect(length(left) == 2, paste("4: the marker files of a run that stopped:", length(left)))
second <- file.path(tmp, "second"); dir.create(second); for (x in c("data", "workflow", "run.yaml")) file.symlink(file.path(d, x), file.path(second, x))
r <- run_smk(second, "-n --cores 1 alpha"); expect(r$status == 0 && identical(markers(), left), paste("4: a second container must leave the marker files of the first:", show(r)))
rules <- unlist(lapply(list.files(file.path(root, "workflow", "rules"), "[.]smk$", full.names = TRUE), readLines, warn = FALSE))
expect(any(grepl("touch(\"tmp/", rules, fixed = TRUE)) && !any(grepl("touch(\"data/", rules, fixed = TRUE)), "4: marker files belong in tmp/, not in data/, where a second container would delete them")
stops("condition")
edited <- map; edited$condition[c(3, 11)] <- edited$condition[c(11, 3)]; write_map(d, edited); r <- run_both("4: a run after both corrections")
expect(identical(made(), all_files) && !any(mapply(identical, lapply(c(diff_table("wil"), paired_table("wil")), readLines), old)) &&
       all(vapply(c("testDA", "testDApair", "EffSizePowerTest", "EffSizePowerTestPaired"), function(rule) count(r, rule) == 1, NA)),
       paste("4: every result of the first column must follow the corrected file; missing:", paste(setdiff(all_files, made()), collapse = ", "), "; jobs:", ran(r)))
expect(idle(run_both("4: the next run")), "4: and then nothing is left to do")

# ---- 5. Methods that cannot run -----------------------------------------------------------------------------------------
# diff and paired_diff stop while Snakemake plans them, and say what to change; other targets run with the same list.
d <- project("codes", "mysample: [test]")
plan <- function(target, key, codes) run_smk(d, sprintf("-n --cores 1 %s --config %s", target, shQuote(sprintf("%s=[%s]", key, paste(codes, collapse = ",")))))
said <- function(r, text) any(grepl(text, r$out, fixed = TRUE))
for (x in list(c("diff", "DA_tests"), c("paired_diff", "paired_DA_tests"))) {
  bad <- c("wil", "abc", "wilc", "cplm", "xyz", "kru", "lrm", "llm", "llm2")
  r <- plan(x[1], x[2], bad)
  expect(r$status != 0 && said(r, paste0("config key ", x[2])) && said(r, "- abc was replaced by abc2 (ANCOM-BC2)") &&
         said(r, "- 'wilc' is not a method code (did you mean 'wil'?)") && said(r, "- 'cplm' is not a method code (did you mean 'CPLM'?)") &&
         said(r, "- 'xyz' is not a method code") && !said(r, "'xyz' is not a method code (did") && !said(r, "- wil "), paste("5:", x[1], "must refuse abc and unknown codes:", show(r)))
  for (code in c("kru", "lrm", "llm", "llm2"))
    expect(said(r, sprintf("- %s cannot be ranked: DAtest's spike-in leaves it out when two groups are compared", code)), paste("5:", x[1], "must refuse", code, show(r)))
  r <- plan("alpha", x[2], bad)
  expect(r$status == 0, paste("5: alpha must run with codes that", x[1], "refuses:", show(r)))
  r <- plan(x[1], x[2], character())
  expect(r$status != 0 && said(r, paste("Config key", x[2], "lists no method")), paste("5:", x[1], "without a method must stop:", show(r)))
}
# the method list of falaphyl.yaml: diff accepts every code in it, and paired_diff leaves the ones without a paired version to its design check
notes <- function(file) {   # what the file says above its two method lists
  l <- readLines(file.path(root, file), encoding = "UTF-8")
  l[c(grep("^# Available DA methods", l):grep("^DA_tests:", l), grep("^# paired_diff ranks", l):grep("^paired_DA_tests:", l))]
}
yaml <- notes("data/falaphyl.yaml")
expect(identical(notes("tests/falaphyl_test.yaml"), yaml), "5: tests/falaphyl_test.yaml must say the same about the methods as data/falaphyl.yaml")
listed <- sub("^#   ([A-Za-z0-9]+) += .*", "\\1", grep("^#   [A-Za-z0-9]+ += ", yaml, value = TRUE))
for (x in list(c("diff", "DA_tests"), c("paired_diff", "paired_DA_tests"))) {
  r <- plan(x[1], x[2], listed); expect(r$status == 0, paste("5:", x[1], "must accept every code that falaphyl.yaml lists:", show(r)))
}
# every code of DAtest and of FALAPhyl is known: none of them is called "not a method code"
source(file.path(root, "workflow/scripts/da_custom_methods.R"))
if (requireNamespace("DAtest", lib.loc = c(test_lib, .libPaths()), quietly = TRUE)) {
  every <- c(setdiff(eval(formals(getExportedValue("DAtest", "testDA"))$tests), "abc"), names(falaphyl_custom_methods))
  r <- plan("diff", "DA_tests", every)
  expect(r$status != 0 && !said(r, "is not a method code"), paste("5: a code that DAtest or FALAPhyl has is unknown to diff:", show(r)))
  accepted <- every[!vapply(every, function(code) said(r, paste0("- ", code, " cannot be ranked")), NA)]
  expect(setequal(accepted, listed), paste("5: falaphyl.yaml must list the codes that diff accepts; not listed:", paste(setdiff(accepted, listed), collapse = " "),
                                           "; not accepted:", paste(setdiff(listed, accepted), collapse = " ")))
} else skip("test_da_rules.R part 5 (the codes of DAtest)", "an R library with DAtest", "FALAPHYL_TEST_LIB")

# ---- 5b. A method that cannot be scored on the table ---------------------------------------------------------------------
# No taxon is in every sample, and erq2 needs one. Its own test of the data has one: "Others", the taxa below DA_minabund. The
# spike-in step uses the whole table, so erq2 has no score. diff and paired_diff go through, and the ranking names erq2.
whole <- cells; for (i in 1:16) cells[[i + 1]][match(map[[1]][i], cells[[1]])] <- "0"
d <- project("gaps", c("mysample: [test]", "DA_tests: [wil, erq2]", "paired_DA_tests: [wil, erq2]")); cells <- whole
writeLines(sub("DA_minabund: [0]", "DA_minabund: [0.04]", readLines(file.path(d, "run.yaml")), fixed = TRUE), file.path(d, "run.yaml"))
S <- "test–condition–minAbd0.04minR0minS0"; why <- "needs at least one taxon that every sample has, and the spike-in tables have none"
r <- run_both("5b: a run with a method that cannot be scored")
expect(all(file.exists(diff_table(c("wil", "erq2")), paired_table(c("wil", "erq2")))), "5b: the methods' own tests of the data")
for (x in list(c("diff", ""), c("diffpaired", "paired"))) {
  ranking <- read.delim(file.path(d, "data", x[1], S, "AUC_FDR_Power.txt"), check.names = FALSE); erq2 <- ranking$test_type == "erq2"
  expect(sum(erq2) == 1 && ranking$left_out[erq2] == why && is.na(ranking$score[erq2]) && !anyNA(ranking$score[!erq2]) && all(is.na(ranking$left_out[!erq2])) &&
         sum(!erq2) == (if (x[1] == "diff") 20 else 2), paste("5b: the table of the ranking in", x[1], ":", paste(unique(ranking$left_out), collapse = " | ")))
  dunn <- readLines(file.path(d, "data", x[1], S, "nonparam_test_for_scores.txt"))
  expect(tail(dunn, 1) == paste0("  erq2 in ", "Group A!Stage I–II", ": ", why), paste("5b: below Dunn's table in", x[1], ":", tail(dunn, 1)))
}
expect(length(list.files(file.path(d, "data/plots"), "^(AUC|FDR|Power|Score).*[.]svg$")) == 8, paste("5b: the plots:", paste(list.files(file.path(d, "data/plots")), collapse = ", ")))
expect(idle(run_both("5b: a second run")), "5b: a second run must do nothing")
# README's command to have a method scored again. Without the folder of its scores alone, nothing would be made again while the files made from it are there
again <- trimws(grep("^ *find data/diff.*erq2", readLines(file.path(root, "README.md"), encoding = "UTF-8"), value = TRUE))
expect(length(again) == 1 && in_utf8(system(paste("cd", shQuote(d), "&&", again))) == 0 && length(Sys.glob(file.path(d, "data", "diff*", S, "AUC_FDR_Power", "*", "*.tsv"))) == 2, paste("5b: README's command must delete the scores of erq2 only:", again))
r <- run_both("5b: a run that scores erq2 again")
expect(grepl("EffSizePowerTest 1", ran(r), fixed = TRUE) && grepl("EffSizePowerTestPaired 1", ran(r), fixed = TRUE), paste("5b: only erq2 is scored again:", ran(r)))
expect(length(Sys.glob(file.path(d, "data", "diff*", S, "AUC_FDR_Power", "*–erq2", "*.tsv"))) == 2 && length(Sys.glob(file.path(d, "data", "diff*", S, "nonparam_test_for_scores.txt"))) == 2, paste("5b: the files of erq2 after they were deleted:", ran(r)))

# ---- 6. include_biom_and_meta with two samples --------------------------------------------------------------------------
# Each sample gets its own table (without the samples that its mapping file does not have) and its own mapping file.
d <- project("report", "mysample: [test, second]", c("test", "second")); write_map(d, map[-1, ], "second")
r <- run_smk(d, "--cores 2 include_biom_and_meta")
shape <- function(s) {
  f <- file.path(d, "data/biom", paste0(s, "_temp.biom"))
  if (file.exists(f)) sub(".*\"shape\": *\\[([0-9]+), *([0-9]+)\\].*", "\\1 x \\2", paste(readLines(f, warn = FALSE), collapse = "")) else "missing"
}
same_map <- function(s) identical(readLines(file.path(d, "data/tmp", paste0(s, ".txt"))), readLines(file.path(d, "data", paste0(s, ".txt"))))
expect(r$status == 0 && shape("test") == "16 x 16" && shape("second") == "16 x 15" && same_map("test") && same_map("second"),
       paste("6: include_biom_and_meta with two samples: tables", shape("test"), "and", shape("second"), show(r)))
edited <- map; edited$age <- "50"; write_map(d, edited)
r <- run_smk(d, "--cores 2 include_biom_and_meta")
expect(r$status == 0 && same_map("test") && identical(ran(r), "biom_and_meta 1, include_biom_and_meta 1"), paste("6: a corrected mapping file must be copied again, and only this one:", ran(r)))

# ---- 7. Sample IDs that look like numbers, and lines and columns that are not data --------------------------------------
# The scripts behind diff and paired_diff, one after the other, on copies of the same data. The result tables hold no sample
# IDs, so a copy with other IDs must give the same tables; the comparisons must hold the same samples, by their own IDs.
chain <- function(name, ids = map[[1]], m = map, extra = character(), whole = FALSE) {
  d <- file.path(tmp, name); dir.create(file.path(d, "split"), recursive = TRUE)
  f <- function(x) shQuote(file.path(d, x))
  step <- function(script, args) {
    r <- run_script(file.path(root, "workflow/scripts", script), args)
    expect(r$status == 0, paste0("7: ", script, " stopped on ", name, ": ", paste(tail(r$stderr, 4), collapse = " | "))); r
  }
  cells[[1]] <- c(cells[[1]][1], ids[match(cells[[1]][-1], map[[1]])])   # the samples of the table that stay get their new IDs
  keep <- c(1, match(intersect(ids, cells[[1]]), cells[[1]]))
  writeLines(c(lines[1], vapply(seq_along(cells), function(i) paste(cells[[i]][keep], collapse = "\t"), "")), file.path(d, "test.tsv"))
  m[[1]] <- ids; write.table(m, file.path(d, "test.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
  if (length(extra)) { txt <- readLines(file.path(d, "test.txt")); writeLines(c(txt[1], extra, txt[-1]), file.path(d, "test.txt")) }
  step("filter_biom.R", c("-i", f("test.tsv"), "-m", f("test.txt"), "-o", f("filtered.tsv")))
  r <- step("pairwise_biom.R", c("-i", f("filtered.tsv"), "-m", f("test.txt"), "-g", "condition", "-o", f("split")))
  out <- list(files = list.files(file.path(d, "split")), said = r$stderr)
  side <- function(ext) read.delim(file.path(d, "split", paste0("A!B.", ext)), colClasses = "character", check.names = FALSE)   # as the scripts read them
  out$counts <- side("tsv"); out$map <- side("txt")
  if (whole) {
    job <- c("-i", f("split/A!B.tsv"), "-m", f("split/A!B.txt"), "-c", "condition", "-s", "0", "-r", "0", "-a", "0")
    pair <- c("-u", "subject_ID"); spike <- c("-e", "4", "-p", shQuote(d))
    design <- step("DApair_design.R", c("-d", f("split"), "-c", "condition", pair, "--tests=wil", "-o", f("design.txt")))
    out$design <- sub("^.*Paired design", "Paired design", grep("Paired design of", c(design$stdout, design$stderr), value = TRUE))
    step("DA_test.R", c(job, "-t", "lin", "-o", f("one.tsv"))); step("DA_effectsize.R", c(job, spike, "-t", "wil", "-o", f("two.tsv")))
    step("DApair_test.R", c(job, pair, "-t", "lin", "-o", f("three.tsv"))); step("DApair_effectsize.R", c(job, pair, spike, "-t", "wil", "--runs", "2", "-o", f("four.tsv")))
    out$tables <- lapply(paste0(c("one", "two", "three", "four"), ".tsv"), function(x) readLines(file.path(d, x)))
  }
  out
}
map$condition <- ifelse(map$condition == "Group A", "A", "B")
plain <- chain("plain", whole = TRUE)
expect(identical(plain$files, c("A!B.tsv", "A!B.txt")) && nrow(plain$counts) == 16 && identical(plain$counts[[1]], plain$map[[1]]), "7: the comparison of the plain copy")
same_split <- function(x, ids, what) {
  to <- setNames(ids, map[[1]]); counts <- plain$counts; counts[[1]] <- unname(to[counts[[1]]])
  expect(identical(x$counts, counts), paste("7: the counts of the comparison must be those of the plain names, for", what))
  expect(identical(x$map[[1]], counts[[1]]) && identical(x$map$condition, plain$map$condition), paste("7: the samples and groups of the comparison must be those of the plain names, for", what))
}
# 1.1 and 1.10 are two samples, and two subjects
odd <- paste0("1.", 1:16); m <- map
m$subject_ID <- c("1.1", "1.10", "1.2", "1.20", "1.3", "1.30", "1.4", "1.40")[match(m$subject_ID, sprintf("subj%02d", 1:8))]
x <- chain("decimal", odd, m, whole = TRUE)
same_split(x, odd, "the IDs 1.1 to 1.16")
expect(identical(x$design, plain$design), paste("7: the paired design must have 8 subjects, not:", paste(x$design, collapse = " | ")))
for (i in 1:4) expect(identical(x$tables[[i]], plain$tables[[i]]), paste("7: a result table differs from the one of the plain names:", c("DA_test.R", "DA_effectsize.R", "DApair_test.R", "DApair_effectsize.R")[i]))
# IDs of which only some change when they are read as numbers, and the numbers 1 to 16
odd <- c("001", "002", 103:116); same_split(chain("zeros", odd), odd, "the IDs 001, 002, 103, 104 ...")
odd <- as.character(1:16); same_split(chain("numbers", odd), odd, "the IDs 1 to 16")
# IDs that are no names in R, with QIIME 2's row of types, an apostrophe in a cell and a last column without a name
odd <- c(sprintf("S-%02d", 1:8), paste0(9:16, "A")); m <- map; m$Env[3] <- "Crohn's"; m[[" "]] <- ""
same_split(chain("hyphens", odd, m, paste(c("#q2:types", rep("categorical", ncol(m) - 1)), collapse = "\t")), odd, "the IDs S-01, S-02 ..., 9A, 10A ... with a row of types and an apostrophe")
# Cells as Excel writes them when they have a double quote, a tab or a line end in them, also in a column that no setting names
m <- map; m$Env[c(3, 7)] <- '"6"" tube"'; m$Env[5] <- '"left\nside"'; m$Env[12] <- '"left\tside"'
x <- chain("excel", m = m, whole = TRUE); same_split(x, map[[1]], "cells in double quotes")
expect(identical(x$map$Env[match(map[[1]][c(3, 5, 7, 12)], x$map[[1]])], c('6" tube', "left\nside", '6" tube', "left\tside")), paste("7: the comparison must have the values of these cells:", paste(x$map$Env, collapse = " | ")))
for (i in 1:4) expect(identical(x$tables[[i]], plain$tables[[i]]), paste("7: with cells in double quotes, a result table differs from the one of the plain copy:", c("DA_test.R", "DA_effectsize.R", "DApair_test.R", "DApair_effectsize.R")[i]))
m <- map; m$Env[5] <- '"left\nside"'; same_split(chain("line_end", m = m), map[[1]], "a cell with a line end, and no double quote in any value")
# A sample that only one of the two files has is named: with a note when it is not in the table, with a stop when it is not in the mapping file
x <- chain("absent", c(map[[1]], "S99"), rbind(map, map[16, ])); same_split(x, map[[1]], "a mapping file with a sample that the table does not have")
expect(length(grep("NOTE.*S99", x$said)) == 1 && !length(grep("NOTE", plain$said)), paste("7: a sample of the mapping file that is not in the table must be named:", paste(x$said, collapse = " | ")))
write.table(map[-5, ], file.path(tmp, "short.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
short <- function(group) run_script(file.path(root, "workflow/scripts/pairwise_biom.R"), c("-i", shQuote(file.path(tmp, "plain/filtered.tsv")), "-m", shQuote(file.path(tmp, "short.txt")), "-g", group, "-o", shQuote(tmp)))
r <- short("condition")
expect(r$status != 0 && any(grepl(paste0("not found in the mapping file.*", map[[1]][5]), r$stderr)), paste("7: a sample of the table that is not in the mapping file must stop the script:", paste(tail(r$stderr, 4), collapse = " | ")))
r <- short("treatment")
expect(r$status != 0 && any(grepl("Column 'treatment' (config key group) is not in the mapping file", r$stderr, fixed = TRUE)), paste("7: a group column that the mapping file does not have:", paste(tail(r$stderr, 4), collapse = " | ")))
writeLines(gsub("\t", ",", readLines(file.path(tmp, "short.txt")), fixed = TRUE), file.path(tmp, "short.txt")); r <- short("condition")   # one column
expect(r$status != 0 && any(grepl("Column 'condition' (config key group) is not in the mapping file", r$stderr, fixed = TRUE)), paste("7: a mapping file with commas instead of tabs:", paste(tail(r$stderr, 4), collapse = " | ")))

unlink(tmp, recursive = TRUE)
