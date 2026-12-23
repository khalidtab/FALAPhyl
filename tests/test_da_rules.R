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

run_smk <- function(d, args, first_libs = character()) {   # args: with an en dash as written, in a UTF-8 locale (helpers.R, run_script)
  if (nzchar(utf8_locale)) { old <- Sys.getlocale("LC_CTYPE"); on.exit(Sys.setlocale("LC_CTYPE", old)); Sys.setlocale("LC_CTYPE", utf8_locale) }
  cmd <- sprintf("cd %s && PATH=%s %s %s -s workflow/snakefile --log-handler-script %s --configfile run.yaml %s 2>&1", shQuote(d),
                 shQuote(paste(c(R.home("bin"), Sys.getenv("PATH"), dirname(biom)), collapse = ":")), paste(r_libs_env(first_libs), collapse = " "), shQuote(smk), shQuote(handler), args)
  out <- suppressWarnings(system(cmd, intern = TRUE))
  list(status = if (is.null(attr(out, "status"))) 0 else attr(out, "status"), out = as.character(out))
}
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

# abc2 reads its covariates in the split: a corrected value makes the split again, another column does not
abc2_lib <- find_lib("FALAPHYL_ANCOMBC_LIB", "test-rlib-ancombc")
if (nzchar(abc2_lib) || requireNamespace("ANCOMBC", lib.loc = c(test_lib, .libPaths()), quietly = TRUE)) {
  d <- project("covariate", c("mysample: [test]", "DA_tests: [abc2]", "paired_DA_tests: [wil]", "abc2: {covariates: \"age\"}"))
  done <- shQuote("data/tmp/testDA_test–condition–abc2–minAbd0minR0minS0–done.txt")
  AB <- "A!B"; edited <- map; edited$condition <- ifelse(map$condition == "Group A", "A", "B"); edited$age <- as.character(40 + seq_len(16)); write_map(d, edited)
  r <- run_smk(d, paste("--cores 2", done), abc2_lib); expect(r$status == 0, paste("3: abc2 with a covariate failed:", show(r)))
  old <- read.delim(diff_table("abc2"))
  edited$smoking <- "no"; write_map(d, edited)
  r <- run_smk(d, paste("-n --cores 2", done))
  expect(r$status == 0 && !count(r, "makeBiomForEffectSize"), paste("3: a column that abc2 does not use must not make the comparisons again:", ran(r)))
  edited$age[3] <- "75"; write_map(d, edited)
  r <- run_smk(d, paste("--cores 2", done), abc2_lib)
  expect(r$status == 0 && count(r, "makeBiomForEffectSize") == 1 && count(r, "testDA_abc2") == 1 && !isTRUE(all.equal(old$pval, read.delim(diff_table("abc2"))$pval)),
         paste("3: a corrected value of abc2's covariate must reach its results:", ran(r), show(r)))
} else skip("test_da_rules.R part 3 (abc2's covariates)", "an R library with ANCOMBC", "FALAPHYL_TEST_LIB")

# ---- 4. Two group columns at the same time ------------------------------------------------------------------------------
# Every job has its own temporary folder: it empties this one before it starts, and never touches another job's.
d <- project("two", c("mysample: [test]", "group: [condition, visit]", "DA_tests: [wil, lin]", "paired_DA_tests: [wil, lin]"))
temp <- function(...) file.path(d, "data/tmp", ...)
for (p in c("difftmp", "diffPairedtmp")) {
  dir.create(temp(p, "other job"), recursive = TRUE); writeLines("in use", temp(p, "other job", "A!B.tsv"))
  dir.create(temp(p, S)); for (x in c(".tsv", ".txt")) writeLines("x\ty", temp(p, S, paste0("Left!Over", x)))      # of a job that was stopped
}
groups <- c("condition", "visit"); of <- function(g) paste0("test–", g, "–minAbd0minR0minS0")
targets <- c(paste0("data/tmp/diff/EffectSize–", of(groups), "–wil"), paste0("data/diffpaired/", of(groups), "/paired_design.txt"))
r <- run_smk(d, paste("--cores 2 --", paste(shQuote(targets), collapse = " ")))
expect(r$status == 0, paste("4: the comparisons of two group columns made at the same time failed:", show(r)))
for (g in groups) for (x in c("diff", "diffPaired")) for (code in c("wil", "lin")) {
  f <- list.files(temp(x, paste0("EffectSize–", of(g), "–", code)))
  expect(length(f) == 2 && !any(grepl("Left!Over", f)), paste("4: the comparisons of", x, g, code, ":", paste(f, collapse = " ")))
}
expect(all(file.exists(temp(c("difftmp", "diffPairedtmp"), "other job", "A!B.tsv"))) && identical(list.files(temp("difftmp")), "other job") &&
       identical(list.files(temp("diffPairedtmp")), "other job"), "4: a job must remove its own temporary folder, and no other")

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
yaml <- readLines(file.path(root, "data", "falaphyl.yaml"), encoding = "UTF-8")
yaml <- yaml[grep("^# Available DA methods", yaml):grep("^DA_tests:", yaml)]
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

unlink(tmp, recursive = TRUE)
