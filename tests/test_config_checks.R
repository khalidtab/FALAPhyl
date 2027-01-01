# workflow/rules/config_checks.py: the shape of config values. Part 1: config_list(), config_flag() and config_block(), run
# by Snakemake as the rule files run them. Part 2: a single value works as a one-item list for every list key of the
# shipped config (dry runs of the whole workflow). Part 3: the other keys, which are the blocks of settings of the modules:
# absent, empty, given as text, and with a misspelt setting.
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))
smk <- find_program("FALAPHYL_SNAKEMAKE", "snakemake")
if (!nzchar(smk)) skip_rest("test_config_checks.R (all of it)", "snakemake", "FALAPHYL_SNAKEMAKE")
tmp <- tempfile("config"); dir.create(tmp)
run_smk <- function(d, args) {
  if (nzchar(utf8_locale)) { old <- Sys.getlocale("LC_CTYPE"); on.exit(Sys.setlocale("LC_CTYPE", old)); Sys.setlocale("LC_CTYPE", utf8_locale) }
  out <- suppressWarnings(system(sprintf("cd %s && %s --cores 1 -n %s 2>&1", shQuote(d), shQuote(smk), args), intern = TRUE))
  list(status = if (is.null(attr(out, "status"))) 0 else attr(out, "status"), out = as.character(out))
}

# ---- 1. The functions ------------------------------------------------------------------------------------------------
# Each case: a line of Python, and what it must give: the value as Python writes it, or the message of the WorkflowError
K <- '["enabled", "permutations", "min_samples"]'
cases <- list(
  c('config_list(None)', "[]"),
  c('config_list([])', "[]"),
  c('config_list(["a", "b"])', "['a', 'b']"),
  c('config_list("ab")', "['ab']"),
  c('config_list(16)', "[16]"),
  c('config_list(False)', "[False]"),
  c('config_list({"name": "x"})', "[{'name': 'x'}]"),
  c('[config_flag(v, "x") for v in (True, "true", "True", " YES ", "on")]', "[True, True, True, True, True]"),
  c('[config_flag(v, "x", default=True) for v in (False, "false", "FALSE", "no", "Off")]', "[False, False, False, False, False]"),
  c('[config_flag(v, "x") for v in (None, "", " ")]', "[False, False, False]"),
  c('[config_flag(v, "x", default=True) for v in (None, "", " ")]', "[True, True, True]"),
  c('config_flag("maybe", "Config key batch: correct")', "Config key batch: correct must be true or false, got 'maybe'."),
  c('config_flag(1, "Config key batch: correct")', "Config key batch: correct must be true or false, got '1'."),
  c('config_flag([True], "Config key batch: correct")', "Config key batch: correct must be true or false, got a list."),
  c(sprintf('config_block(None, "Config key netcomi", %s)', K), "{}"),
  c(sprintf('config_block({"enabled": "no"}, "Config key netcomi", %s)', K), "{'enabled': 'no'}"),
  c(sprintf('[config_block(b, "x", %s) is b for b in [{"enabled": True}]]', K), "[False]"),
  c(sprintf('config_block(True, "Config key netcomi", %s)', K),
    "Config key netcomi must be a block of settings (enabled, permutations, min_samples), got 'true'."),
  c(sprintf('config_block("on", "Config key netcomi", %s)', K),
    "Config key netcomi must be a block of settings (enabled, permutations, min_samples), got 'on'."),
  c(sprintf('config_block([{"enabled": True}], "Config key netcomi", %s)', K),
    "Config key netcomi must be a block of settings (enabled, permutations, min_samples), got a list."),
  c(sprintf('config_block({"enabled": True, "permutation": 100}, "Config key netcomi", %s)', K),
    "Config key netcomi: unknown setting 'permutation' (did you mean 'permutations'?). The settings are: enabled, permutations, min_samples."),
  c(sprintf('config_block({"Enabled": True, "zzz": 1}, "Config key netcomi", %s)', K),
    "Config key netcomi: unknown settings 'Enabled' (did you mean 'enabled'?), 'zzz'. The settings are: enabled, permutations, min_samples."),
  c(sprintf('config_block({True: 1}, "Config key netcomi", %s)', K),
    "Config key netcomi: unknown setting 'True'. The settings are: enabled, permutations, min_samples."),
  c('config_block({"name": "x", "random_effect": "subject_ID"}, "Config key alpha_models: model \'x\'", ("name", "formula", "random"), hints={"random_effect": "random"})',
    "Config key alpha_models: model 'x': unknown setting 'random_effect' (did you mean 'random'?). The settings are: name, formula, random."),
  # a hint comes before the nearest key, and the known keys may be the keys of a dict of defaults
  c('config_block({"block": "s"}, "Config key x", {"blocks": "", "strata": ""}, hints={"block": "strata"})',
    "Config key x: unknown setting 'block' (did you mean 'strata'?). The settings are: blocks, strata."))
d <- file.path(tmp, "functions"); dir.create(d)
writeLines(vapply(cases, `[`, "", 1), file.path(d, "cases.txt"))
writeLines(c(sprintf('include: "%s"', file.path(root, "workflow", "rules", "config_checks.py")),
             'with open("cases.txt") as cases, open("results.txt", "w") as results:',
             '    for line in cases:',
             '        try:',
             '            results.write("%r\\n" % (eval(line),))',
             '        except WorkflowError as e:',
             '            results.write("%s\\n" % e)',
             'rule all:'), file.path(d, "Snakefile"))
r <- run_smk(d, "all")
expect(r$status == 0, paste("1: Snakemake failed:", paste(tail(r$out, 5), collapse = " | ")))
got <- readLines(file.path(d, "results.txt"))
for (i in seq_along(cases)) expect(identical(got[i], cases[[i]][2]), paste0("1: ", cases[[i]][1], " gave: ", got[i]))

# ---- 2. Single values in the config ----------------------------------------------------------------------------------
# The same jobs, with the same commands, are planned from "mysample: test" as from a list with the one item, for every
# target. The modules that loop over these keys are switched on: they read a single value letter by letter before.
d <- file.path(tmp, "workflow_runs"); dir.create(file.path(d, "data"), recursive = TRUE)
invisible(file.symlink(file.path(root, "workflow"), file.path(d, "workflow")))
invisible(file.copy(file.path(root, "data", "falaphyl.yaml"), file.path(d, "data")))
invisible(file.copy(file.path(root, "tests", "data", "test.txt"), file.path(d, "data", "test.txt")))
invisible(file.create(file.path(d, "data", "test.biom")))   # a dry run needs the inputs only to exist
single <- c(mysample = "test", group = "condition", color = "_color", distances = "bray", alpha = "Shannon", subjectID = "subject_ID",
            width = "16", height = "8", threshold = "0.6", sparcc_corr = "0.1", sparcc_pvalue = "0.05", sparcc_bootstrap = "100",
            betapart_samples = "5", betapart_permutations = "100", DA_tests = "per", paired_DA_tests = "ttt", DA_effectSize = "2",
            paired_DA_runs = "20", DA_minsample = "2", DA_minread = "5", DA_minabund = "0.001")
ship <- readLines(file.path(root, "data", "falaphyl.yaml"), encoding = "UTF-8")
top <- grep("^[A-Za-z_0-9]+:", ship); is_list <- grepl("^\\s+- ", ship[top + 1])
expect(setequal(sub(":.*", "", ship[top[is_list]]), names(single)), "2: this test must know every list key of data/falaphyl.yaml")
modules <- c("beta_models: [{name: m1, formula: age}]", "constrained_ordination: {dbrda: true}", "batch: {column: batch}", "netcomi: {enabled: true}")
plan <- function(values) {
  f <- file.path(d, "values.yaml"); writeLines(c(paste0(names(single), ": ", values), modules), f)
  r <- run_smk(d, paste("-p -s workflow/snakefile alpha beta breakdown network diff paired_alpha paired_beta paired_diff qc composition",
                        "beta_models constrained_ordination batch netcomi --configfile", shQuote(f)))
  # without the time, the job numbers and the reasons (their files come in any order)
  r$plan <- sort(sub("^Job [0-9]+: ", "", grep("^(\\[| *(jobid|reason): )", r$out, ignore.case = TRUE, invert = TRUE, value = TRUE)))
  r
}
listed <- plan(paste0("[", single, "]")); plain <- plan(single)
expect(listed$status == 0 && any(grepl("scripts/constrained_ordination.R", listed$plan, fixed = TRUE)),
       paste("2: the dry run with lists failed:", paste(tail(listed$out, 5), collapse = " | ")))
expect(plain$status == 0, paste("2: the dry run with single values failed:", paste(tail(plain$out, 5), collapse = " | ")))
expect(identical(plain$plan, listed$plan), paste("2: single values must plan the same jobs as one-item lists; only with them:",
                                                 paste(utils::head(setdiff(plain$plan, listed$plan), 4), collapse = " | ")))
# A key without a value is not taken for an empty list: alpha then stops, as before, and does not end with nothing done
r <- run_smk(d, "-s workflow/snakefile alpha --config mysample=")
expect(r$status != 0, "2: a mysample without a value must stop the run")
# Without repeated measures subjectID has no value. Then the jobs of paired_alpha and paired_beta fail, and with --keep-going
# all others finish: so Snakemake must be able to plan them all.
r <- run_smk(d, "-s workflow/snakefile alpha beta breakdown network diff paired_alpha paired_beta paired_diff --configfile values.yaml --config subjectID=")
expect(r$status == 0, paste("2: a subjectID without a value must not stop the other targets:", paste(tail(r$out, 5), collapse = " | ")))
# The name of the subject column can have a space. Each script of paired_alpha and paired_beta must get it in one piece
r <- run_smk(d, "-s workflow/snakefile paired_alpha paired_beta -p --configfile values.yaml --config 'subjectID=Patient ID'")
calls <- grep("Rscript .*(subjectlevel|friedman)", r$out, value = TRUE)
expect(r$status == 0 && length(calls) == 4 && all(grepl(" -[ps] 'Patient ID' ", calls)), paste("2: a subject column with a space in its name:", paste(calls, collapse = " | ")))
# An update must make no finished result again. So the param stays the one that earlier versions recorded, for each name that bash reads as it is
writeLines(c('include: "workflow/snakefile"', 'for r in (rules.patient_level_alpha_comparison, rules.patient_level_betapart, rules.friedman): print("subject:", ascii(list(r.params.subjectID)))',
             'print("clinical:", "corrected" in rules.clinical_association.params.keys())'), file.path(d, "params.smk"))
others <- grep("^subjectID:", readLines(file.path(d, "values.yaml")), invert = TRUE, value = TRUE)
for (name in list(c("subject_ID", "subject_ID"), c("Num\u00e9ro", "Num\\xe9ro"), c("Subject#", "Subject#"), c("Patient-ID", "Patient-ID"))) {   # the name, and how Python shows it
  writeLines(enc2utf8(c(others, paste0("subjectID: ['", name[1], "']"))), file.path(d, "subject.yaml"), useBytes = TRUE)
  r <- run_smk(d, "-s params.smk --list --configfile subject.yaml")
  expect(sum(r$out == sprintf("subject: ['%s']", name[2])) == 3, paste("2: the subject column must be the param that earlier versions recorded:", name[2], paste(grep("^subject:", r$out, value = TRUE), collapse = " | ")))
}
# clinical: next to other terms, rows of the variable could be wrong in earlier versions. For every model but that of the variable alone, the param `corrected` makes the finished tables again
for (x in list(c("min_prevalence: 0.2", "False"), c("covariates: [], formula: '', random_effect: ''", "False"), c("covariates: [age]", "True"), c("formula: log(probing_depth)", "True"), c("formula: condition * age", "True"),
               c("formula: strata (subject_ID)", "True"), c("random_effect: subject_ID", "True"))) {
  writeLines(c(others, "subjectID: subject_ID", paste0("clinical_association: {variables: [smoking], ", x[1], "}")), file.path(d, "subject.yaml"))
  r <- run_smk(d, "-s params.smk --list --configfile subject.yaml")
  expect(paste("clinical:", x[2]) %in% r$out, paste0("2: clinical with ", x[1], ": ", paste(tail(r$out, 4), collapse = " | ")))
}
# A config without the key is like one with an empty key: the other targets run
f <- file.path(d, "data", "falaphyl.yaml"); writeLines(enc2utf8(ship[-(grep("^subjectID:", ship) + 0:1)]), f, useBytes = TRUE); writeLines(others, file.path(d, "others.yaml"))
r <- run_smk(d, "-s workflow/snakefile alpha beta breakdown network diff paired_alpha paired_beta paired_diff --configfile others.yaml")
expect(r$status == 0, paste("2: a config without subjectID must not stop the other targets:", paste(tail(r$out, 5), collapse = " | ")))
invisible(file.copy(file.path(root, "data", "falaphyl.yaml"), f, overwrite = TRUE))

# ---- 2b. A config file with accents that is not in UTF-8 -------------------------------------------------------------
# Snakemake itself only says that the byte 0xe9 in position 123 cannot be decoded in line 3 of the snakefile
f <- file.path(d, "data", "falaphyl.yaml"); good <- readBin(f, "raw", file.size(f))
for (accent in c("\xe9", "\xc3\xa9")) {
  writeBin(c(good, charToRaw(paste0("\n# l'", accent, "tat\n"))), f)
  r <- run_smk(d, "-s workflow/snakefile alpha --config mysample=test")
  if (nchar(accent, "bytes") == 2) expect(r$status == 0, paste("2b: a config file in UTF-8 must run:", paste(tail(r$out, 5), collapse = " | "))) else
    expect(r$status != 0 && any(startsWith(r$out, "The configuration file data/falaphyl.yaml is not in UTF-8. Save it as UTF-8 in a text editor, and check its accents and signs there.")),
           paste("2b: a config file in Windows-1252 must stop the run and say so:", paste(tail(r$out, 5), collapse = " | ")))
}
writeBin(good, f)

# ---- 3. The blocks of the modules ------------------------------------------------------------------------------------
# For each block: a target that uses it, the block with one misspelt setting, and what the message must say
blocks <- list(
  reference_levels = c("alpha_lmm", "{conditon: A}", " names column 'conditon', which is not in the mapping file"),
  beta_models = c("beta_models", "[{name: m, formula: age, permutation: 99}]", ": model 'm': unknown setting 'permutation' (did you mean 'permutations'?)"),
  constrained_ordination = c("constrained_ordination", "{dbRDA: true}", ": unknown setting 'dbRDA' (did you mean 'dbrda'?)"),
  abc2 = c("diff", "{covariate: age}", ": unknown setting 'covariate'"),
  composition = c("composition", "{topn: 5}", ": unknown setting 'topn'"),
  alpha_models = c("alpha_lmm", "[{name: m, formula: age, random_effect: subject_ID}]", ": model 'm': unknown setting 'random_effect' (did you mean 'random'?)"),
  batch = c("batch", "{column: batch, corrected: true}", ": unknown setting 'corrected' (did you mean 'correct'?)"),
  qc = c("qc", "{rarefaction_step: 10}", ": unknown setting 'rarefaction_step' (did you mean 'rarefaction_steps'?)"),
  decontam = c("decontam", "{enable: true}", ": unknown setting 'enable' (did you mean 'enabled'?)"),
  clinical_association = c("clinical", "{variables: [age], covariate: [smoking]}", ": unknown setting 'covariate' (did you mean 'covariates'?)"),
  siamcat = c("siamcat", "{label: condition}", ": unknown setting 'label'"),
  source_tracking = c("source_tracking", "{feasts: true}", ": unknown setting 'feasts' (did you mean 'feast'?)"),
  netcomi = c("netcomi", "{enabled: true, permutation: 100}", ": unknown setting 'permutation' (did you mean 'permutations'?)"),
  ancombc2 = c("ancombc2", "[{name: m, fix_formula: condition, groups: condition}]", " (analysis 'm'): unknown setting 'groups'"))
expect(setequal(sub(":.*", "", ship[top[!is_list]]), names(blocks)), "3: this test must know every block of data/falaphyl.yaml")
writeLines(paste0(names(single), ": [", single, "]"), file.path(d, "data", "falaphyl.yaml"))   # a config from before the modules
with_blocks <- function(lines, targets) {
  f <- file.path(d, "blocks.yaml"); writeLines(lines, f)
  run_smk(d, paste("-s workflow/snakefile", targets, if (length(lines)) paste("--configfile", shQuote(f))))
}
said <- function(r, text) any(startsWith(r$out, text))
# Without the blocks, and with empty ones, every target can be planned, and nothing more than qc and composition runs
planned <- function(r) { l <- grep("^[A-Za-z0-9_]+ +[0-9]+$", r$out, value = TRUE); setdiff(sub(" .*", "", l), c("total", unlist(lapply(blocks, `[`, 1)))) }
every <- paste("alpha beta breakdown network diff paired_alpha paired_beta paired_diff", paste(setdiff(unique(vapply(blocks, `[`, "", 1)), "diff"), collapse = " "))
absent <- with_blocks(character(), every)
expect(absent$status == 0 && "qc_report_" %in% planned(absent) && !any(grepl("composition|adonis2|ordination|lmm|batch|decontam|clinical|siamcat|source|netcomi|ancombc2", planned(absent))),
       paste("3: without the blocks:", paste(c(planned(absent), tail(absent$out, 5)), collapse = " | ")))
for (empty in c("", " {}")) {
  r <- with_blocks(paste0(names(blocks), ":", empty), every)
  expect(r$status == 0 && setequal(planned(r), c(planned(absent), "composition_")), paste0("3: with '", empty, "' in every block: ", paste(c(planned(r), tail(r$out, 5)), collapse = " | ")))
}
for (b in names(blocks)) {
  r <- with_blocks(paste0(b, ": run"), blocks[[b]][1])
  expect(r$status != 0 && any(grepl(paste0("^Config key ", b, "(: model 1)? must be a (block|list|mapping) of .*"), r$out)), paste("3: text in place of the block", b, "must stop the run:", paste(tail(r$out, 5), collapse = " | ")))
  r <- with_blocks(paste0(b, ": ", blocks[[b]][2]), blocks[[b]][1])
  expect(r$status != 0 && said(r, paste0("Config key ", b, blocks[[b]][3])), paste("3: a misspelt setting in the block", b, "must stop the run and be named:", paste(tail(r$out, 5), collapse = " | ")))
}

unlink(tmp, recursive = TRUE)
