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
# A block (distances: {bray, jaccard}) has the names as its keys. They count as a list does
two <- lapply(c("{bray, jaccard}", "[bray, jaccard]"), function(x) plan(replace(paste0("[", single, "]"), names(single) == "distances", x)))
expect(two[[1]]$status == 0 && identical(two[[1]]$plan, two[[2]]$plan), paste("2: a block of distances must plan the same jobs as a list:", paste(tail(two[[1]]$out, 4), collapse = " | ")))
listed <- plan(paste0("[", single, "]")); plain <- plan(single)
expect(listed$status == 0 && any(grepl("scripts/constrained_ordination.R", listed$plan, fixed = TRUE)),
       paste("2: the dry run with lists failed:", paste(tail(listed$out, 5), collapse = " | ")))
expect(plain$status == 0, paste("2: the dry run with single values failed:", paste(tail(plain$out, 5), collapse = " | ")))
# No distance at all, as when every line under `distances` has a # in front: the targets that need none are planned as with one
f <- file.path(d, "none.yaml"); writeLines(paste0(names(single), ": ", replace(single, names(single) == "distances", "")), f)
for (x in c("alpha network composition", "diff")) { r <- run_smk(d, paste("-s workflow/snakefile", x, "--configfile", shQuote(f))); expect(r$status == 0 && any(grepl("^alpha_div|^da_|^DA|^diff", r$out)), paste0("2: ", x, " without any distance: ", paste(tail(r$out, 4), collapse = " | "))) }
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
             'print("same key:", [r.params.mapping(snakemake.io.Wildcards(fromdict={"sample": "test", "group": "condition"})) == mapping_key("test", ["condition"] + config["subjectID"]) for r in (rules.patient_level_alpha_comparison, rules.patient_level_betapart, rules.friedman)])',
             'print("paired_diff:", PAIRED_SUBJECT)', 'print("clinical:", "corrected" in rules.clinical_association.params.keys())'), file.path(d, "params.smk"))
others <- grep("^subjectID:", readLines(file.path(d, "values.yaml")), invert = TRUE, value = TRUE)
for (name in list(c("subject_ID", "subject_ID"), c("Num\u00e9ro", "Num\\xe9ro"), c("Subject#", "Subject#"), c("Patient-ID", "Patient-ID"))) {   # the name, and how Python shows it
  writeLines(enc2utf8(c(others, paste0("subjectID: ['", name[1], "']"))), file.path(d, "subject.yaml"), useBytes = TRUE)
  r <- run_smk(d, "-s params.smk --list --configfile subject.yaml")
  expect(sum(r$out == sprintf("subject: ['%s']", name[2])) == 3, paste("2: the subject column must be the param that earlier versions recorded:", name[2], paste(grep("^subject:", r$out, value = TRUE), collapse = " | ")))
}
# A block (subjectID: {subject_ID}) gives its name, as before. bash takes a name that begins with # for a comment, so it is in quotes. Two names (patient and tooth) are no
# column: paired_alpha and paired_beta stop, as before, because with the first name alone they would compare samples of different teeth. A NOTE says so. An item without a name is none
for (cs in list(c("{subject_ID}", "['subject_ID']"), c("['#Subject']", "[\"'#Subject'\"]"), c("[subject_ID, batch]", "[\"'subject_ID, batch'\"]"), c("[null, subject_ID]", "['subject_ID']"))) {
  writeLines(c(others, paste("subjectID:", cs[1])), file.path(d, "subject.yaml"))
  r <- run_smk(d, "-s params.smk --list --configfile subject.yaml"); said <- grep("NOTE: config key subjectID", r$out, value = TRUE, fixed = TRUE)
  expect(sum(r$out == paste("subject:", cs[2])) == 3, paste0("2: subjectID: ", cs[1], " must give the param ", cs[2], ": ", paste(grep("^subject:", r$out, value = TRUE), collapse = " | ")))
  expect(any(r$out == paste("paired_diff:", if (cs[1] == "['#Subject']") "'#Subject'" else "subject_ID")), paste0("2: subjectID: ", cs[1], " - paired_diff takes the first name: ", paste(grep("^paired_diff:", r$out, value = TRUE), collapse = " | ")))
  expect(identical(said, if (cs[1] == "[subject_ID, batch]") "NOTE: config key subjectID names 2 columns (subject_ID, batch), but a subject is one column: paired_alpha and paired_beta stop, and paired_diff and netcomi use the first. To pair samples by all of them, add a column to the mapping file that joins them." else character()),
         paste0("2: subjectID: ", cs[1], " - the NOTE: ", paste(said, collapse = " | ")))
}
# Earlier versions read subjects as numbers, with 15 digits, and 1.1 and 1.10 were one subject. Friedman's test took `p7` and `p7 ` for two, and also `7` and `7 ` when the file has the row #q2:types.
# Only with such subjects are finished results made again: their param `mapping` is then another one
mf <- file.path(d, "data", "test.txt"); as_it_was <- readLines(mf); cells <- strsplit(as_it_was, "\t", fixed = TRUE); at <- match("subject_ID", cells[[1]]); subjects <- vapply(cells[-1], `[`, "", at)
for (x in list(c("subject_ID as it is", "%s", "", "True, True, True"), c("1.1, 1.2 ...", "1.%d", "", "False, False, False"), c("1.1, 1.2 ... and a sample without a subject", "1.%d", "NA", "False, False, False"),
               c("s1.1, s1.2 ...", "s1.%d", "", "True, True, True"), c("1.01, 1.02 ...", "1.%02d", "", "True, True, True"), c("of 16 digits", "20240101000000%02d", "", "False, False, False"),
               c("p1, p2 ... with a space behind one name", "p%d", "p1 ", "True, True, False"), c("1, 2 ... with a space behind one number", "%d", "1 ", "True, True, False"),
               c("1.1, 1.2 ... and a cell with a space only", "1.%d", " ", "False, False, False"), c("1, 2 ... and a cell with a space only", "%d", " ", "True, True, True"))) {
  new <- if (x[2] == "%s") subjects else sprintf(x[2], match(subjects, unique(subjects))); if (nzchar(x[3])) new[1] <- x[3]
  for (name in c("subject_ID", "subject ID")) {   # R's spelling of the second is subject.ID, and subjectID can have that one too
    writeLines(c(sub("subject_ID", name, as_it_was[1], fixed = TRUE), vapply(seq_along(new), function(i) paste(replace(cells[[i + 1]], at, new[i]), collapse = "\t"), "")), mf)
    r <- run_smk(d, paste0("-s params.smk --list --configfile values.yaml --config subjectID=", make.names(name)))
    expect(paste0("same key: [", x[4], "]") %in% r$out, paste0("2: the subjects ", x[1], " in the column ", name, ": ", paste(tail(r$out, 5), collapse = " | ")))
  }
}
# without the mapping file, the job says so: it does not stop the planning
invisible(file.rename(mf, paste0(mf, ".away"))); r <- run_smk(d, "-s workflow/snakefile -n paired_alpha paired_beta paired_diff --configfile values.yaml"); invisible(file.rename(paste0(mf, ".away"), mf))
expect(r$status == 0, paste("2: a missing mapping file must not stop the planning:", paste(tail(r$out, 5), collapse = " | ")))
# paired_diff reads the split file, which has R's names. `Patient ID` and `Patient-ID` are both Patient.ID there: a column with just this name keeps it, else the first one gets it. So paired_diff must
# stop when a column with the name in subjectID has other subjects than the one that it would use. The other targets read the file itself
for (x in list(c("Patient ID", "Patient-ID", "Patient-ID", "'Patient ID'"), c("Patient ID", "Patient-ID", "Patient ID", ""), c("Patient ID", "Patient.ID", "Patient.ID", ""), c("Patient ID", "Patient.ID", "Patient ID", "'Patient.ID'"),
               c("Patient.ID", "Patient ID", "Patient ID", "'Patient.ID'"), c("Patient.ID", "Patient ID", "Patient.ID", ""), c("Patient-ID", "Patient-ID", "Patient-ID", "the first"), c("same", "same", "same", ""))) {
  writeLines(vapply(cells, function(y) paste(c(y, if (identical(y, cells[[1]])) x[1:2] else c(if (x[1] == "same") y[at] else "p1", y[at])), collapse = "\t"), ""), mf)
  r <- run_smk(d, paste0("-s workflow/snakefile -n paired_diff --configfile values.yaml --config 'subjectID=", x[3], "'"))
  says <- sprintf("The mapping file data/test.txt has the columns '%s' and '%s', which have the same name for paired_diff (Patient.ID), and it would use %s. Give each of them a name of its own in the mapping file, and write the one with the subjects in subjectID.", x[1], x[2], x[4])
  expect(if (nzchar(x[4])) r$status != 0 && any(grepl(says, r$out, fixed = TRUE)) else r$status == 0, paste0("2: paired_diff with subjectID ", x[3], " and the columns ", x[1], " and ", x[2], ": ", paste(tail(r$out, 6), collapse = " | ")))
  if (x[4] == "'Patient ID'") { r <- run_smk(d, paste0("-s workflow/snakefile -n paired_alpha paired_beta diff --configfile values.yaml --config 'subjectID=", x[3], "'")); expect(r$status == 0, paste("2: and the other targets run:", paste(tail(r$out, 6), collapse = " | "))) }
}
writeLines(as_it_was, mf)
# clinical: next to other terms, rows of the variable could be wrong in earlier versions. For every model but that of the variable alone, the param `corrected` makes the finished tables again
for (x in list(c("min_prevalence: 0.2", "False"), c("covariates: [], formula: '', random_effect: ''", "False"), c("covariates: [age]", "True"), c("formula: log(probing_depth)", "True"), c("formula: condition * age", "True"),
               c("formula: strata (subject_ID)", "True"), c("random_effect: subject_ID", "True"))) {
  writeLines(c(others, "subjectID: subject_ID", paste0("clinical_association: {variables: [smoking], ", x[1], "}")), file.path(d, "subject.yaml"))
  r <- run_smk(d, "-s params.smk --list --configfile subject.yaml")
  expect(paste("clinical:", x[2]) %in% r$out, paste0("2: clinical with ", x[1], ": ", paste(tail(r$out, 4), collapse = " | ")))
}
# The models read subjects as numbers too, so 1.1 and 1.10 were one subject. A job whose model groups by such a column of such a table has a value in the param `subjects` that Snakemake records, so only
# its finished results are made again (test_mapping_file.R, part 1e). Each line has the models of these jobs, for one table
writeLines(c('include: "workflow/snakefile"', "from types import SimpleNamespace as W", "from snakemake.persistence import Persistence, UNREPRESENTABLE",
             "def marked(name, one, *rules):",
             "    found = {Persistence._serialize_param_builtin(None, r.params.subjects(W(**one))) is not UNREPRESENTABLE for r in rules}",
             '    return [name + (" in some rules" if len(found) > 1 else "")] * (True in found)',
             'for s in list(config["mysample"]):',
             '    print("subjects in %s:" % s, *[x for m in ALPHA_MODELS for x in marked(m, dict(sample=s, model=m), rules.alpha_lmm_)], *[x for m in BETA_MODELS for x in marked(m, dict(sample=s, model=m), rules.adonis2_model, rules.constrained_ordination_)],',
             '          *marked("clinical", dict(sample=s, variable="age"), rules.clinical_association), *[x for m in ANCOMBC2 for x in marked(m, dict(sample=s, analysis=m), rules.ancombc2_fit, rules.ancombc2_null, rules.ancombc2_conservative)])'), file.path(d, "subjects.smk"))
plain_models <- c("alpha_models: [{name: a, formula: age}]", "beta_models: [{name: b, formula: age}, {name: free, formula: age, blocks: none}]", "clinical_association: {variables: [age]}", "ancombc2: [{name: c, fix_formula: age}]")
grouped <- c("alpha_models: [{name: a, formula: age}, {name: a2, formula: age, random: subject_ID}]", "beta_models: [{name: b, formula: age}, {name: b2, formula: age, blocks: subject_ID}]",
             "clinical_association: {variables: [age], random_effect: subject_ID}", "ancombc2: [{name: c, fix_formula: age}, {name: c2, fix_formula: age, rand_formula: (1 | subject_ID)}]")
in_formula <- c("alpha_models: [{name: a, formula: 'age + (age | batch/subject_ID)'}]", "beta_models: [{name: b, formula: age + strata(subject_ID)}]", "clinical_association: {variables: [age], formula: 'smoking + (1 | `subject_ID`)'}", grouped[4])
tops <- "^(subjectID|alpha_models|beta_models|beta_blocks|clinical_association|ancombc2):"; others2 <- local({ v <- readLines(file.path(d, "values.yaml")); v[!grepl(tops, v)] })
subjects_in <- function(what, new, models, want, options = "", column = "subject_ID") {   # new: the subjects; want: the models of each table whose results are made again
  lines <- c(sub("subject_ID", column, as_it_was[1], fixed = TRUE), vapply(seq_along(new), function(i) paste(replace(cells[[i + 1]], at, new[i]), collapse = "\t"), ""))
  writeLines(enc2utf8(lines), mf, useBytes = TRUE)
  writeLines(c(others2, if (!any(grepl("^subjectID", models))) "subjectID: batch", models), file.path(d, "subject.yaml"))
  r <- run_smk(d, paste("-s subjects.smk --list --configfile subject.yaml", options))
  expect(identical(grep("^subjects in ", r$out, value = TRUE), trimws(paste0("subjects in ", names(want), ": ", want))), paste0("2: the models with the subjects ", what, ": ", paste(tail(r$out, 4), collapse = " | ")))
}
called <- function(pattern, first = NULL) { new <- sprintf(pattern, match(subjects, unique(subjects))); if (length(first)) new[1] <- first; new }
all4 <- c(test = "a2 b2 clinical c2"); none <- c(test = "")
subjects_in("as they are", subjects, grouped, none)
subjects_in("1.1, 1.2 ...", called("1.%d"), grouped, all4)
subjects_in("1.1, 1.2 ..., in the formulas", called("1.%d"), in_formula, c(test = "a b clinical c2"))
subjects_in("1.1, 1.2 ..., which no model uses", called("1.%d"), c(plain_models, "subjectID: batch"), none)
subjects_in("1.1, 1.2 ..., by beta_blocks", called("1.%d"), c(plain_models, "subjectID: batch", "beta_blocks: subject_ID"), c(test = "b"))
subjects_in("1.1, 1.2 ..., for the WARNING about free permutations", called("1.%d"), c(plain_models, "subjectID: subject_ID"), c(test = "b"))
subjects_in("1.1, 1.2 ..., with the column in another spelling", called("1.%d"), c(plain_models[c(1, 3, 4)], "beta_models: [{name: b, formula: age, blocks: subject-ID}, {name: b2, formula: age, blocks: batch}]"), c(test = "b"), column = "subject.ID")
subjects_in("s1.1, s1.2 ...", called("s1.%d"), grouped, none)
for (x in c("p1 ", "p1\u00a0", "NA ")) subjects_in(paste0("p1, p2 ... and '", x, "'"), called("p%d", x), grouped, all4)   # the older versions took each of these for a subject of its own
for (x in c("1 ", " ")) subjects_in(paste0("1, 2 ... and '", x, "'"), called("%d", x), grouped, none)   # R reads the number 1 and an empty cell, before and now
# only the tables with such subjects, also when mysample is a block
invisible(file.copy(mf, file.path(d, "data", "second.txt"), overwrite = TRUE)); writeLines(as_it_was, file.path(d, "data", "second.txt"))
subjects_in("1.1, 1.2 ... in one of two tables", called("1.%d"), grouped, c(all4, second = ""), "--config 'mysample=[test, second]'")
subjects_in("1.1, 1.2 ..., with mysample as a block", called("1.%d"), grouped, all4, "--config 'mysample={test}'")
# a table that FALAPhyl itself makes (test_decontam) has no mapping file yet when the first run is planned: that of the original counts, so that the next run does not make the results again
subjects_in("1.1, 1.2 ..., in a table that is not there yet", called("1.%d"), grouped, c(test_decontam = all4[[1]]), "--config mysample=test_decontam")
invisible(file.remove(file.path(d, "data", "second.txt")))
writeLines(as_it_was, mf)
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
