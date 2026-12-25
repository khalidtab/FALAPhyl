# workflow/rules/mapping_file.py: the mapping files as the rules read them while Snakemake plans the jobs.
# Part 1: mapping_table() and mapping_key(), run by Snakemake as the rule files run them; mapping_table() reads a file as
# read_mapping() (model_utils.R) does. Part 1b: the older rules (alpha, beta, breakdown, paired_alpha, paired_beta) follow the
# columns that their scripts read. Part 2: real runs. The filtered table and what is made from it follow the samples of
# the mapping file, and an edit of a column that they do not use runs nothing. Part 3: so it is in a new container too.
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))
source(file.path(root, "workflow", "scripts", "model_utils.R"))
smk <- find_program("FALAPHYL_SNAKEMAKE", "snakemake")
if (!nzchar(smk)) skip_rest("test_mapping_file.R (all of it)", "snakemake", "FALAPHYL_SNAKEMAKE")
tmp <- tempfile("mapping"); dir.create(tmp)
biom <- find_program("FALAPHYL_BIOM", "biom")
run_smk <- function(d, args) {   # args: the targets with an en dash as written, in a UTF-8 locale (helpers.R, run_script)
  if (nzchar(utf8_locale)) { old <- Sys.getlocale("LC_CTYPE"); on.exit(Sys.setlocale("LC_CTYPE", old)); Sys.setlocale("LC_CTYPE", utf8_locale) }
  cmd <- sprintf("cd %s && PATH=%s %s %s %s 2>&1", shQuote(d), shQuote(paste(c(R.home("bin"), Sys.getenv("PATH"), if (nzchar(biom)) dirname(biom)), collapse = ":")),
                 paste(r_libs_env(), collapse = " "), shQuote(smk), args)
  out <- suppressWarnings(system(cmd, intern = TRUE))
  list(status = if (is.null(attr(out, "status"))) 0 else attr(out, "status"), out = as.character(out))
}
idle <- function(r) r$status == 0 && any(grepl("Nothing to be done", r$out, fixed = TRUE))
show <- function(r) paste(tail(r$out, 12), collapse = " | ")

# ---- 1. The functions ------------------------------------------------------------------------------------------------
d <- file.path(tmp, "functions"); dir.create(file.path(d, "data"), recursive = TRUE)
map <- c("#SampleID\tcondition\tage\tnote", "001\tA\t40\tx", "1.10\tA\t41\t", "S-3\tB\tNA\ty z", "1e5\tB\t43\tNone")
bytes <- function(x) lapply(unname(x), charToRaw)
put <- function(name, lines, sep = "\n") { con <- file(file.path(d, "data", paste0(name, ".txt")), "wb"); on.exit(close(con)); invisible(writeBin(as.raw(unlist(bytes(paste0(lines, sep)))), con)) }
put("plain", map)
put("types", append(map, "#q2:types\tcategorical\tnumeric\tcategorical", 1))          # QIIME 2's row of column types
put("comment", c(map, "#S9\tC\t1\tleft out"))
put("nameless", paste0(c(map[1], map[-1]), c("\t", rep("\tz", 4))))                    # a last column without a name
put("middle", sub("^([^\t]*\t[^\t]*)", "\\1\t", map))                                  # an empty column without a name, second to last
put("crlf", map, "\r\n"); put("bom", c(paste0("\xef\xbb\xbf", map[1]), map[-1]))
put("blank_line", append(map, "", 3))
put("quoted", sub("y z", "\"y z\"", map, fixed = TRUE))
put("no_id_name", sub("#SampleID", "", map, fixed = TRUE))                             # as R's write.table() writes a table with row names
named <- sub("condition\tage", "my group\t6MWT", map, fixed = TRUE)                     # names that R's read.csv() changes: my.group, X6MWT
put("spelled", named); put("spelled_level", sub("S-3\tB", "S-3\tA", named, fixed = TRUE)); put("spelled_note", sub("y z", "y", named, fixed = TRUE))
put("age", sub("\t43\t", "\t44\t", map, fixed = TRUE))                                 # one value of a column changed
put("level", sub("S-3\tB", "S-3\tA", map, fixed = TRUE))
put("removed", map[-3]); put("added", c(map, "S-5\tB\t50\tq")); put("renamed", sub("^001\t", "1\t", map)); put("reordered", map[c(1, 3, 2, 4, 5)])
put("no_age", sub("^([^\t]*\t[^\t]*)\t[^\t]*", "\\1", map)); put("empty", "", "")
put("latin1", sub("y z", "caf\xe9", map, fixed = TRUE, useBytes = TRUE)); put("latin1_e", sub("y z", "caf\xe8", map, fixed = TRUE, useBytes = TRUE))
put("utf8", sub("y z", "caf\u00e9", map, fixed = TRUE)); put("pair", sub("y z", "\xc9\x94\xe9", map, fixed = TRUE, useBytes = TRUE)) # two of these three bytes are also a letter in UTF-8
put("mixed", sub("None", "caf\xe9", sub("y z", "caf\u00e9", map, fixed = TRUE), fixed = TRUE, useBytes = TRUE)); dir.create(file.path(d, "data", "folder.txt"))
accent <- sub("note", "Gr\xf6\xdfe", map, fixed = TRUE, useBytes = TRUE); put("latin1_name", accent); put("latin1_name_y", sub("y z", "y", accent, fixed = TRUE, useBytes = TRUE)); put("utf8_name", sub("note", "Gr\u00f6\u00dfe", map, fixed = TRUE))
put("utf8_id", sub("S-3", "S\u00fc3", map, fixed = TRUE)); put("latin1_id", sub("S-3", "S\xfc3", map, fixed = TRUE, useBytes = TRUE))
all_cols <- '["condition", "age", "note"]'
code <- c(
  'import json, os',
  sprintf('include: "%s"', file.path(root, "workflow", "rules", c("config_checks.py", "mapping_file.py"))),
  'res = {"tables": {}, "keys": {}, "ids": {}}',
  'for f in sorted(os.listdir("data")):',
  '    s = f[:-4]',
  '    if s != "folder": res["tables"][s] = mapping_table(s)',
  '    res["ids"][s] = mapping_key(s, [])',
  '    for c in (["condition"], ["age"], ["note"], ["condition", "age"]): res["keys"][s + ":" + "+".join(c)] = mapping_key(s, c)',
  'res["ids"]["missing"] = mapping_key("missing", []); res["keys"]["missing:age"] = mapping_key("missing", ["age"])',
  'res["none"] = mapping_table("missing") is None',
  'res["same"] = [mapping_key("plain", c) for c in (["age", "condition"], ("condition", "age", "age"), {"condition", "age"}, ["condition", "age", "", None])]',
  'res["text"] = [mapping_key("plain", "age"), mapping_key("plain", ["age"])]',
  'res["spelled"] = {s: [mapping_key(s, c) for c in ("my group", "my.group", "X6MWT", ["my.group", "log", "ref"])] for s in ("spelled", "spelled_level", "spelled_note")}',
  'res["accent"] = [mapping_key(s, c) for s in ("latin1_name", "latin1_name_y", "utf8_name") for c in ("Gr\\u00f6\\u00dfe", "absent")]',
  'before = mapping_table("plain")',
  'res["cached"] = mapping_table("plain") is before',
  # the same size and another time: read again
  'st = os.stat("data/plain.txt"); t = open("data/plain.txt").read(); open("data/plain.txt", "w").write(t.replace("40", "48"))',
  'os.utime("data/plain.txt", ns=(st.st_atime_ns, st.st_mtime_ns + 1)); res["reread"] = mapping_table("plain")[1][0]',
  'json.dump(res, open("results.json", "w"))',
  'rule all:')
writeLines(code, file.path(d, "Snakefile"))
r <- run_smk(d, "-n --cores 1 all")
expect(r$status == 0, paste("1: Snakemake failed:", show(r)))
res <- jsonlite::fromJSON(file.path(d, "results.json"), simplifyVector = FALSE)
as_text <- function(t) list(header = unlist(t[[1]]), rows = lapply(t[[2]], unlist))
plain <- list(header = strsplit(map[1], "\t")[[1]], rows = strsplit(paste0(map[-1], "\t"), "\t"))   # "\t" at the end keeps an empty last cell
for (s in c("plain", "types", "comment", "nameless", "middle", "crlf", "bom", "blank_line", "quoted"))
  expect(identical(as_text(res$tables[[s]]), plain), paste0("1: mapping_table(\"", s, "\"): ", paste(unlist(res$tables[[s]]), collapse = " ")))
expect(identical(as_text(res$tables$no_id_name), list(header = c("", plain$header[-1]), rows = plain$rows)), "1: the first column holds the IDs, also without a name")
expect(isTRUE(res$none) && !length(unlist(res$tables$empty)), "1: no file gives None, and an empty file an empty table")
# the scripts' reader sees the same samples and columns
for (s in setdiff(names(res$tables), c("empty", "bom", names(res$spelled)))) {
  m <- read_mapping(file.path(d, "data", paste0(s, ".txt")), id = NULL)
  expect(identical(bytes(colnames(m)), bytes(unlist(res$tables[[s]][[1]]))) && identical(bytes(m[[1]]), bytes(vapply(res$tables[[s]][[2]], `[[`, "", 1))) &&
         identical(m$condition, vapply(res$tables[[s]][[2]], `[[`, "", 2)), paste0("1: read_mapping() and mapping_table() must agree on ", s))
}
# a file that Excel saved on Windows (Windows-1252), and one in UTF-8 with a single byte that is not
notes <- function(s) vapply(res$tables[[s]][[2]], `[[`, "", 4)
letters_of <- list(latin1 = c("caf\u00e9", "None"), latin1_e = c("caf\u00e8", "None"), utf8 = c("caf\u00e9", "None"), mixed = c("caf\u00e9", "caf\u00e9"), pair = c("\u00c9\u201d\u00e9", "None"))
for (s in names(letters_of)) {
  expect(identical(bytes(notes(s)), bytes(c("x", "", letters_of[[s]]))), paste("1: the letters of", s, ":", paste(notes(s), collapse = ", ")))
  expect(identical(bytes(read_mapping(file.path(d, "data", paste0(s, ".txt")))$note[3:4]), bytes(letters_of[[s]])), paste("1: and read_mapping() gives the same:", s))
}
id <- function(s) res$ids[[s]]; key <- function(s, cols) res$keys[[paste0(s, ":", cols)]]
expect(all(grepl("^[0-9a-f]{8,}$", unlist(res$ids[setdiff(names(res$ids), c("missing", "folder"))]))), "1: a key is a short hexadecimal text")
for (s in c("types", "comment", "nameless", "middle", "crlf", "bom", "blank_line", "quoted", "no_id_name", "age", "level", "no_age", "latin1"))
  expect(identical(id(s), id("plain")), paste("1: the samples are the same, so the key must be:", s))
expect(!identical(key("latin1", "note"), key("latin1_e", "note")), "1: an edit of an accent must change the key, also in a Windows-1252 file")
expect(!identical(key("latin1", "note"), key("utf8", "note")) && !identical(id("latin1_id"), id("utf8_id")), "1: and so must saving the file as UTF-8, because the older scripts read the Windows-1252 file with wrong letters")
expect(!anyDuplicated(unlist(res$accent)[c(1, 3, 5)]) && length(unique(unlist(res$accent)[c(2, 4, 6)])) == 1, "1: an edit of a column whose name has an accent must change the key too")
for (s in c("removed", "added", "renamed", "reordered", "empty", "missing", "folder"))
  expect(!identical(id(s), id("plain")), paste("1: other samples or another order must give another key:", s))
expect(identical(key("level", "age"), key("plain", "age")) && !identical(key("level", "condition"), key("plain", "condition")) &&
       !identical(key("age", "condition+age"), key("plain", "condition+age")) && identical(key("age", "condition"), key("plain", "condition")),
       "1: a key follows the columns it is given, and no other")
expect(!identical(key("no_age", "age"), key("plain", "age")), "1: a column that is not in the file must give another key than one that is")
expect(length(unique(unlist(res$same))) == 1 && identical(res$same[[1]], key("plain", "condition+age")) && identical(res$text[[1]], res$text[[2]]),
       "1: the order of the columns, a repeated one, an empty one and a single name must not matter")
sp <- lapply(res$spelled, unlist)
expect(identical(sp$spelled_level != sp$spelled, c(TRUE, TRUE, FALSE, TRUE)) && identical(sp$spelled_note, sp$spelled),
       "1: a column can be given in R's spelling (my.group for `my group`), and a word that is no column (log, in abc2's covariates) adds nothing")
expect(identical(id("missing"), res$keys[["missing:age"]]), "1: without the file the key is a fixed text")
expect(isTRUE(res$cached) && identical(res$reread[[3]], "48"), "1: a file is read once, and again when it has changed")

# ---- 1b. The older rules: the param `mapping` holds the columns that the script reads, and no other -----------------------
# Every rule of these files whose command names data/{sample}.txt, and the edits of the file that change its param
d <- file.path(tmp, "rules"); dir.create(file.path(d, "data"), recursive = TRUE)
invisible(file.symlink(file.path(root, "workflow"), file.path(d, "workflow")))
invisible(file.copy(file.path(root, "data", "falaphyl.yaml"), file.path(d, "data")))
full <- readLines(file.path(root, "tests", "data", "test.txt"))
edit <- function(lines, column, value, rows = 2) {      # the same file with another value in a column
  cells <- strsplit(lines, "\t"); k <- match(column, cells[[1]])
  vapply(seq_along(cells), function(i) { v <- cells[[i]]; if (i %in% rows) v[k] <- value; paste(v, collapse = "\t") }, "")
}
edits <- list(before = full, age = edit(full, "age", "33"), group = edit(full, "condition", "B"), color = edit(full, "condition_color", "#000000"), subject = edit(full, "subject_ID", "subj99"), removed = full[-2])
for (e in names(edits)) writeLines(edits[[e]], file.path(d, "data", paste0(e, ".txt")))
writeLines(c(
  'include: "workflow/snakefile"', 'import json', 'from snakemake.io import Wildcards', 'found = {}',
  'for r in workflow.rules:',
  '    if os.path.basename(str(r.snakefile)) in ("alpha_diversity.smk", "beta_diversity.smk", "betapart.smk", "patient_level_analysis.smk") and "data/{wildcards.sample}.txt" in (r.shellcmd or ""):',
  sprintf('        found[r.name] = {e: r.params.mapping(Wildcards(fromdict={"sample": e, "group": "condition"})) for e in %s} if hasattr(r.params, "mapping") else {}', jsonlite::toJSON(names(edits))),
  'def reads(r, f): return f in [str(x) for x in r.input]',
  'blind = [r.name for r in workflow.rules if reads(r, "data/tsv/{sample}.tsv") and not (reads(r, "data/{sample}.txt") or reads(r, "data/source_tracking/{sample}/design.tsv") or {"samples", "mapping"} & set(r.params.keys()))]',
  'json.dump(found, open("rules.json", "w")); json.dump(blind, open("blind.json", "w"))'), file.path(d, "Snakefile"))
writeLines(c("batch: {column: smoking, correct: true}", "decontam: {enabled: true}"), file.path(d, "on.yaml"))   # the rules that are there only when the config asks for them
r <- run_smk(d, "-s Snakefile --configfile data/falaphyl.yaml on.yaml --cores 1 -n --rerun-triggers mtime --list-target-rules")
expect(file.exists(file.path(d, "rules.json")), paste("1b: Snakemake failed:", show(r)))
found <- jsonlite::fromJSON(file.path(d, "rules.json"), simplifyVector = FALSE)
blind <- unlist(jsonlite::fromJSON(file.path(d, "blind.json"), simplifyVector = FALSE))
expect(!length(blind), paste("1b: these rules read the table of filter_biom, but do not see that its samples changed (they need the param `samples`, see filter_biom):", paste(blind, collapse = ", ")))
uses <- function(...) c("group", ..., "removed")
want <- list(alpha_div_stats = uses(), nmds_ = uses("color"), pcoa_ = uses("color"), adonis_ = uses(), anosim_ = uses(), permdisp_ = uses("color"), dunns_ = uses(),
             betapart_pairwise_write = uses(), betapart_pairwise_draw = uses(), repl_anosim_betapart = uses(), norepl_anosim_betapart = uses(), group_and_category = uses(),
             betapart_plot_permutation = uses("color"), patient_level_alpha_comparison = uses("subject"), patient_level_betapart = uses("subject"), friedman = uses("subject"))
expect(setequal(names(found), names(want)), paste("1b: the rules that read the mapping file:", paste(names(found), collapse = ", ")))
for (n in names(want)) {
  keys <- unlist(found[[n]]); changed <- setdiff(names(keys)[keys != keys[["before"]]], "before")
  expect(length(keys) && identical(changed, want[[n]]), paste0("1b: ", n, " must run again after an edit of ", paste(want[[n]], collapse = ", "), "; it does after ", paste(changed, collapse = ", ")))
}

# ---- 2. Real runs (local R and biom, no conda) -----------------------------------------------------------------------
# Two samples: `test` is the fixture, and `big` its table six times, so that data/tsv/big.tsv is over 100 kB: Snakemake
# compares such files by time only, not by their content. The alpha diversity is made from the filtered table.
if (!nzchar(biom)) skip_rest("test_mapping_file.R part 2 (real runs)", "biom", "FALAPHYL_BIOM")
d <- file.path(tmp, "runs"); dir.create(file.path(d, "data"), recursive = TRUE)
invisible(file.symlink(file.path(root, "workflow"), file.path(d, "workflow")))
invisible(file.copy(file.path(root, "data", "falaphyl.yaml"), file.path(d, "data")))
fixture <- readLines(file.path(root, "tests", "data", "test.tsv"))
make_biom <- function(lines, name) {
  f <- file.path(tmp, paste0(name, ".tsv")); writeLines(lines, f)
  st <- system2(biom, c("convert", "-i", shQuote(f), "-o", shQuote(file.path(d, "data", paste0(name, ".biom"))), "--to-json", "--table-type='OTU table'"), stdout = FALSE, stderr = FALSE)
  expect(st == 0, "2: biom convert failed")
}
make_biom(fixture, "test")
make_biom(c(fixture[1:2], unlist(lapply(1:6, function(i) sub("\t", paste0("_copy", i, "\t"), fixture[-(1:2)], fixed = TRUE)))), "big")
write_maps <- function(lines) for (s in c("test", "big")) writeLines(lines, file.path(d, "data", paste0(s, ".txt")))
writeLines(c("mysample: [test, big]", "decontam: {enabled: true, method: frequency, neg_column: \"\"}"), file.path(d, "run.yaml"))
made <- function(s) file.path(d, "data", c("tsv", "alpha_div"), c(paste0(s, ".tsv"), paste0("calc_", s, "–Shannon.txt")))
run <- function(targets = c(made("test"), made("big")), must_work = TRUE) {
  r <- run_smk(d, paste("-s workflow/snakefile --configfile run.yaml --cores 1", paste(shQuote(sub(paste0(d, "/"), "", targets, fixed = TRUE)), collapse = " ")))
  if (must_work) expect(r$status == 0, paste("2: Snakemake failed:", show(r)))
  r
}
samples <- function(s) c(ncol(read.delim(made(s)[1], check.names = FALSE, quote = "", nrows = 2)) - 1, nrow(read.delim(made(s)[2], check.names = FALSE)))
write_maps(full)
r <- run()
expect(file.size(made("test")[1]) < 1e5 && file.size(made("big")[1]) > 1e5, "2: one table must be under and one over 100 kB")
expect(identical(samples("test"), c(60, 60)) && identical(samples("big"), c(60, 60)), "2: all 60 samples at first")
# a column that they do not use
age <- match("age", strsplit(full[1], "\t")[[1]])
cells <- strsplit(full, "\t"); edited <- vapply(seq_along(cells), function(i) { v <- cells[[i]]; if (i > 1) v[age] <- "33"; paste(v, collapse = "\t") }, "")
write_maps(edited)
r <- run(); expect(idle(r), paste("2: an edit of the age column must run nothing:", show(r)))
# a sample taken out of the mapping file, and put back
write_maps(edited[-6]); r <- run()
expect(identical(samples("test"), c(59, 59)) && identical(samples("big"), c(59, 59)),
       paste("2: a removed sample must leave the table and the alpha values, of a small and of a large table:", paste(samples("test"), samples("big"), collapse = " "), show(r)))
expect(idle(run()), "2: a second run must do nothing")
write_maps(edited); r <- run()
expect(identical(samples("test"), c(60, 60)) && identical(samples("big"), c(60, 60)), paste("2: an added sample must come into both:", show(r)))
# a second row for a sample that has one: the finished results are not kept, and the run stops with the name of the sample
write_maps(c(edited, edited[6])); r <- run(must_work = FALSE)
expect(r$status != 0 && any(grepl("Samples with more than one row in the mapping file: S05. Keep one row for each sample.", r$out, fixed = TRUE)), paste("2: a sample with two rows must stop the run:", show(r)))
write_maps(edited); r <- run()
# the same mistake when only results made from the table are asked for: the stop deletes the table and its record. With another list of samples,
# these results must be made again after the correction; with the same list, nothing must run
from_table <- file.path(d, "data", c("alpha_div/calc_test–Shannon.txt", "alpha_div/calc_big–Shannon.txt", "distance/beta_div/test–bray.tsv", "distance/beta_div/Repl–test–bray.tsv"))
rows_of <- function(f) lengths(lapply(f, readLines)) - 1
invisible(run(from_table)); expect(all(rows_of(from_table) == 60), "2: results made from the table, with all samples")
for (map in list(edited[-6], edited)) {
  write_maps(c(map, map[7])); r <- run(c(from_table, "--keep-going"), must_work = FALSE)
  expect(r$status != 0 && !file.exists(made("test")[1]) && !file.exists(made("big")[1]), paste("2: a sample with two rows must stop these too:", show(r)))
  write_maps(map); r <- run(from_table)
  expect(all(rows_of(from_table) == length(map) - 1), paste("2: after the correction they must have the samples of the mapping file; expected", length(map) - 1, "but got", paste(rows_of(from_table), collapse = " "), show(r)))
}
write_maps(c(edited, edited[6])); invisible(run(c(from_table, "--keep-going"), must_work = FALSE)); write_maps(edited); r <- run(from_table); expect(idle(r), paste("2: a mistake that was taken back must run nothing:", show(r)))
# the comparison of the groups (alpha_div_stats): a sample moved to another group
stats <- file.path(d, "data", "alpha_div", "stats_test–condition–Shannon.txt")
invisible(run(stats)); groups_before <- readLines(stats)
write_maps(edit(edited, "condition", "B")); r <- run(stats)
expect(any(grepl("^alpha_div_stats +1$", r$out)) && any(grepl("^total +1$", r$out)) && !identical(readLines(stats), groups_before), paste("2: only the comparison must run again, with other results:", show(r)))
expect(idle(run(stats)), "2: and a second run must do nothing")
# all samples in one group: the comparison stops, and its log says why
write_maps(edit(edited, "condition", "A", rows = seq_along(edited)[-1])); r <- run(stats, must_work = FALSE)
stats_log <- file.path(d, "data", "logs", "alpha_stats–test–condition–Shannon.txt")
expect(r$status != 0 && file.exists(stats_log) && any(grepl("grouping factor must have exactly 2 levels", readLines(stats_log), fixed = TRUE)), paste("2: the log of alpha_div_stats must say why it stops:", show(r)))
write_maps(edited); invisible(run(stats)); expect(identical(readLines(stats), groups_before), "2: the first results come back with the first groups")
# breakdown and paired_beta in one run, as in README's command: a corrected subject makes the paired results again and nothing
# of breakdown. Its plots lie in the folder that betapart_pairwise_write empties, so that rule must not run
writeLines(c("mysample: test", "distances: bray", "betapart_permutations: 2"), file.path(d, "paired.yaml"))
both <- function(edit_of = "") {
  r <- run_smk(d, "-s workflow/snakefile --configfile paired.yaml --cores 1 breakdown paired_beta")
  expect(r$status == 0, paste("2: breakdown and paired_beta must work", edit_of, show(r))); r
}
# The jobs of a run, without those that only write marker files or ask for results, which every run has
jobs <- function(r) { l <- gsub(" +", " ", grep("^[a-z_]+ +[0-9]+$", r$out, value = TRUE)); l[!grepl("^(betapart|betapart_pairwise_done|ngroup_var_done|breakdown|paired_beta|total) ", l)] }
pair_plots <- function() { f <- list.files(file.path(d, "data", "plots", "betapart_pairwise"), "[.]svg$", recursive = TRUE); paste(f, file.mtime(file.path(d, "data", "plots", "betapart_pairwise", f))) }
invisible(both()); drawn <- pair_plots(); expect(length(drawn) == 6, "2: breakdown draws 3 pairs of groups for each of its 2 distances")
write_maps(edit(edited, "subject_ID", "subj21", rows = 6)); r <- both("after an edit of a subject:")
expect(identical(pair_plots(), drawn), paste("2: a corrected subject must leave the plots of the pairs as they are;", length(pair_plots()), "of 6 are there"))
expect(setequal(jobs(r), c("friedman 1", "patient_level_betapart 2")), paste("2: only paired_beta must run again after an edit of a subject:", paste(jobs(r), collapse = ", ")))
expect(!length(jobs(both())), "2: and a second run must do nothing")
# a corrected count in the biom file makes the distances again, and betapart_pairwise_write empties the folders of the plots. Jaccard's
# tables stay the same, because it looks only at which samples have a taxon: its plots must come back too
cells <- strsplit(fixture, "\t"); s03 <- which(cells[[2]] == "S03"); row <- which(vapply(cells[-(1:2)], function(x) as.numeric(x[s03]) > 1, NA))[1] + 2
cells[[row]][s03] <- as.character(as.numeric(cells[[row]][s03]) + 5)
Sys.sleep(1.1); make_biom(vapply(cells, paste, "", collapse = "\t"), "test"); r <- both("after an edit of the biom file:")
expect(any(grepl("^betapart_pairwise_write +2$", r$out)) && length(pair_plots()) == 6, paste("2: all plots of the pairs must be there after an edit of the biom file; there are", length(pair_plots()), "of 6:", show(r)))
expect(!length(jobs(both())), "2: and a second run must do nothing")
Sys.sleep(1.1); make_biom(fixture, "test"); invisible(both()); expect(length(pair_plots()) == 6, "2: and so they must be when the count is put back")
# a mistake in the mapping file, a run, the correction and a second run: Snakemake deletes the results of the jobs that stop, and the
# second run must bring all of them back, in the same folder as the first, as in a container that stays open
results <- function() list.files(file.path(d, "data", c("betapart", "distance", "plots")), recursive = TRUE)
within <- function() { f <- list.files(file.path(d, "data", "betapart"), "ingroupdiff[.]txt$", recursive = TRUE, full.names = TRUE); setNames(lapply(f, readLines), sub(".*/condition[+](.)–.*", "\\1", f)) }
mistake <- function(from, to) { write_maps(c(sub(from, to, edited[1]), edited[-1])); run_smk(d, "-s workflow/snakefile --configfile paired.yaml --cores 1 --keep-going breakdown paired_beta") }
all_files <- results(); before <- within()
r <- mistake("\tcondition\t", "\tCondition\t"); expect(r$status != 0, "2: a group column that the mapping file does not have must stop breakdown")
write_maps(edit(edited, "condition", "B", rows = 6)); invisible(both("after a corrected header:"))
expect(identical(results(), all_files), paste("2: files that are missing after the correction of the header:", paste(setdiff(all_files, results()), collapse = ", ")))
expect(identical(names(before)[!mapply(identical, within(), before)], c("A", "B", "A", "B")), "2: the numbers within the groups must follow the corrected file: S05 is in B now, and C is as before")
write_maps(edited); invisible(both()); expect(identical(within(), before), "2: the first numbers come back with the first groups")
r <- mistake("condition_color", "condition_colour"); expect(r$status != 0, "2: a missing column of colors must stop breakdown")
write_maps(edited); invisible(both("after a corrected column of colors:"))
expect(identical(results(), all_files), paste("2: files that are missing after the correction of the colors:", paste(setdiff(all_files, results()), collapse = ", ")))
expect(!length(jobs(both())), "2: and a second run must do nothing")
# two mistakes, one after the other: the first run leaves marker files, and the second mistake deletes the plots of the pairs. The markers
# must not hide this from the run after the correction. Only while another run works in the folder (its locks are there), they stay
markers <- function() list.files(file.path(d, "tmp"))
expect(!length(markers()), paste("2: a finished run leaves no marker file:", paste(markers(), collapse = ", ")))
expect(dir.exists(file.path(d, "tmp")), "2: but it must leave the folder: in the image it is /tmp, without which R does not start")
r <- mistake("condition_color", "condition_colour"); left <- markers(); expect(r$status != 0 && length(left) > 0, "2: a run that stops leaves marker files")
plan <- function() { r <- run_smk(d, "-s workflow/snakefile --configfile paired.yaml --cores 1 -n breakdown"); expect(r$status == 0, paste("2: a dry run:", show(r))) }
lock <- file.path(d, ".snakemake", "locks", "0.input.lock"); writeLines("data/other.txt", lock); plan(); expect(identical(markers(), left), "2: the marker files of another run must stay")
unlink(lock); r <- mistake("\tcondition\t", "\tCondition\t"); expect(r$status != 0 && !length(pair_plots()), "2: the second mistake deletes the plots of the pairs")
write_maps(edited); invisible(both("after two corrected mistakes:"))
expect(identical(results(), all_files), paste("2: files that are missing after two corrected mistakes:", paste(setdiff(all_files, results()), collapse = ", ")))
expect(!length(jobs(both())), "2: and a second run must do nothing")
# a plot that was deleted, by hand or because its job stopped
violin <- file.path(d, "data", "plots", "alpha_div_test", "condition–Shannon.svg")
alpha_run <- function() { r <- run_smk(d, "-s workflow/snakefile --configfile paired.yaml --cores 1 --config alpha=[Shannon] -- alpha"); expect(r$status == 0, paste("2: alpha failed:", show(r))) }
alpha_run(); unlink(violin); alpha_run(); expect(file.exists(violin), "2: a deleted plot of alpha must come back")
# a cleaned table whose mapping file is written in the same run (after Snakemake planned the jobs)
r <- run(made("test_decontam"))
expect(any(grepl("decontam_biom", r$out)) && samples("test_decontam")[1] == 60, paste("2: decontam must run first:", show(r)))
r <- run(made("test_decontam")); expect(idle(r), paste("2: a second run on test_decontam must do nothing:", show(r)))

# ---- 3. A new container: `docker run --rm` leaves only data/. start.sh keeps Snakemake's records of the results there --------
image <- file.path(d, c("workflow", "run.yaml", "paired.yaml")); old <- file.path(d, "data")
start <- function() system(sprintf("cd %s && bash %s < /dev/null 2>&1", shQuote(d), shQuote(file.path(root, "start.sh"))), intern = TRUE)
container <- function(name, data) {      # the folder / of a new container, with `data` as /data. Returns what start.sh says; it runs twice, as in a container that is started again
  force(data); d <<- file.path(tmp, name); for (f in c("metadata", "incomplete")) dir.create(file.path(d, ".snakemake", f), recursive = TRUE)
  expect(all(file.symlink(image, file.path(d, basename(image)))) && file.rename(data, file.path(d, "data")), "3: the folder of the container")
  stats <<- file.path(d, "data", "alpha_div", "stats_test–condition–Shannon.txt")
  c(start(), start())
}
says_old <- function(out) sum(grepl("The results in this folder have no records", out, fixed = TRUE))
new <- file.path(tmp, "new"); dir.create(new); invisible(file.copy(file.path(old, c("test.biom", "big.biom", "falaphyl.yaml", "test.txt", "big.txt")), new))
expect(says_old(container("day1", new)) == 0, "3: a folder without results needs no note")
invisible(run(stats)); expect(identical(readLines(stats), groups_before), "3: the results of the first day")
expect(says_old(container("day2", file.path(d, "data"))) == 0, "3: results with records need no note")
r <- run(stats); expect(idle(r), paste("3: without an edit, nothing runs in a new container:", show(r)))
writeLines(edit(edited, "condition", "B"), file.path(d, "data", "test.txt")); invisible(container("day3", file.path(d, "data"))); r <- run(stats)
expect(any(grepl("^alpha_div_stats +1$", r$out)) && any(grepl("^total +1$", r$out)) && !identical(readLines(stats), groups_before), paste("3: a new container must see an edit of the mapping file:", show(r)))
# a container that was closed during a job: the file that the job was writing is not a result. Snakemake marks it before the job starts
unfinished <- function(files) {          # Snakemake's marks for these files (paths from the folder of the container). Their names are the paths in base64
  for (f in files) {
    writeLines(f, path <- tempfile(tmpdir = tmp), sep = ""); name <- chartr("+/", "-_", paste(system(paste("base64 <", shQuote(path)), intern = TRUE), collapse = ""))
    expect(file.exists(file.path(d, ".snakemake", "metadata", name)), paste("3: Snakemake's record of", f)); writeLines("{\"external_jobid\": null}", file.path(d, ".snakemake", "incomplete", name))
  }
}
whole <- readLines(stats); writeLines(whole[1], stats); unfinished(sub(paste0(d, "/"), "", stats, fixed = TRUE))
invisible(container("day4", file.path(d, "data"))); r <- run(stats, must_work = FALSE)
expect(r$status != 0 && any(grepl("seem to be incomplete", r$out, fixed = TRUE)), paste("3: a new container must see that a file was not finished:", show(r)))
invisible(run(c(stats, "--rerun-incomplete"))); expect(identical(readLines(stats), whole), "3: and README's command, with --rerun-incomplete, must make it again")
# after a checkpoint, Snakemake does not look at these marks: the numbers within a group, of which the job writes the first file before its
# long calculation and the second one at its end. The first one alone is not a result, also when the checkpoint runs in the same command
within_B <- file.path("data/betapart/test–bray–condition", c("ingroupdiff", "permutations"), paste0("condition+B–", c("ingroupdiff", "permutations"), ".txt"))
curve <- "data/plots/Breakdown–test–bray–condition.svg"
breakdown <- function(args = "") run_smk(d, paste("-s workflow/snakefile --configfile paired.yaml --cores 2", args, "breakdown"))
of <- function(f) lapply(file.path(d, f), function(x) if (file.exists(x)) readLines(x, warn = FALSE) else "missing")
r <- breakdown(); expect(r$status == 0, paste("3: breakdown:", show(r))); whole <- of(c(within_B, curve)); expect(all(lengths(whole) > 1), "3: the numbers within group B, and the plot")
for (x in list(c("day5", ""), c("day6", "--rerun-incomplete"), c("day7", "--rerun-incomplete", "data/tsv/test–condition"))) {
  writeLines(whole[[1]][1], file.path(d, within_B[1])); unlink(file.path(d, c(within_B[2], x[-(1:2)])), recursive = TRUE); unfinished(within_B)
  invisible(container(x[1], file.path(d, "data"))); r <- breakdown(x[2])
  expect(r$status == 0 && identical(of(c(within_B, curve)), whole), paste("3: a new container must make an unfinished file after a checkpoint again, and the plot from it:", x[1], show(r)))
  expect(!length(list.files(file.path(d, "data", ".snakemake", "incomplete"), recursive = TRUE)), paste("3: no mark is left:", x[1]))
  expect(setequal(jobs(breakdown(x[2])), character()), paste("3: and a second run must do nothing:", x[1]))
}
# the hidden folder was deleted while the container is open: Snakemake works, says once what is lost, and keeps the records of new results
unlink(file.path(d, "data", ".snakemake"), recursive = TRUE); lost <- function(r) sum(grepl("NOTE: the hidden folder data/.snakemake was deleted", r$out, fixed = TRUE))
r <- run(stats); expect(lost(r) == 1 && length(list.files(file.path(d, "data", ".snakemake"))) == 2, paste("3: a run after the hidden folder was deleted must say so:", show(r)))
unlink(stats); r <- run(stats); expect(lost(r) == 0 && length(list.files(file.path(d, "data", ".snakemake", "metadata"))) == 1, paste("3: the new result must have its record, and the note must come once:", show(r)))
expect(says_old(container("upgrade", old)) == 2, "3: start.sh must say, each time, that results of earlier versions have no records")
# in such a container, a run, then the old results taken away and `start` again: from here on the records are kept
unlink(stats); invisible(run(stats)); unlink(file.path(d, "data", "tsv"), recursive = TRUE); said <- start()
expect(says_old(said) == 0 && all(nzchar(Sys.readlink(file.path(d, ".snakemake", c("metadata", "incomplete"))))) && length(list.files(file.path(d, "data", ".snakemake", "metadata"))) > 0,
       paste("3: start.sh must keep the records from now on:", paste(tail(said, 12), collapse = " | ")))

unlink(tmp, recursive = TRUE)
