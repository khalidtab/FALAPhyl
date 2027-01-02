# workflow/rules/mapping_file.py: the mapping files as the rules read them while Snakemake plans the jobs.
# Part 1: mapping_table() and mapping_key(), run by Snakemake as the rule files run them; mapping_table() reads a file as
# read_mapping() (model_utils.R) does. Part 1b: the older rules (alpha, beta, breakdown, paired_alpha, paired_beta) follow the
# columns that their scripts read. Part 1c: a double quote that is not around a whole cell stops the run. Part 1d: a file that is
# not in UTF-8 gets a NOTE. Part 1e: which results of the models are made again because of their subjects. Part 2: real runs.
# The filtered table and what is made from it follow the samples of the mapping file, and an edit of a column that they do not
# use runs nothing. Part 3: so it is in a new container too.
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
put("wide", sub("condition\tage", "condition \t age", map, fixed = TRUE)); put("wide_age", sub("\t43\t", "\t44\t", sub("condition\tage", "condition \t age", map, fixed = TRUE), fixed = TRUE))   # spaces around the names, which R leaves out
put("level", sub("S-3\tB", "S-3\tA", map, fixed = TRUE))
put("removed", map[-3]); put("added", c(map, "S-5\tB\t50\tq")); put("renamed", sub("^001\t", "1\t", map)); put("reordered", map[c(1, 3, 2, 4, 5)])
put("no_age", sub("^([^\t]*\t[^\t]*)\t[^\t]*", "\\1", map)); put("empty", "", "")
put("latin1", sub("y z", "caf\xe9", map, fixed = TRUE, useBytes = TRUE)); put("latin1_e", sub("y z", "caf\xe8", map, fixed = TRUE, useBytes = TRUE))
put("utf8", sub("y z", "caf\u00e9", map, fixed = TRUE)); put("pair", sub("y z", "\xc9\x94\xe9", map, fixed = TRUE, useBytes = TRUE)) # two of these three bytes are also a letter in UTF-8
put("mixed", sub("None", "caf\xe9", sub("y z", "caf\u00e9", map, fixed = TRUE), fixed = TRUE, useBytes = TRUE)); dir.create(file.path(d, "data", "folder.txt"))
accent <- sub("note", "Gr\xf6\xdfe", map, fixed = TRUE, useBytes = TRUE); put("latin1_name", accent); put("latin1_name_y", sub("y z", "y", accent, fixed = TRUE, useBytes = TRUE)); put("utf8_name", sub("note", "Gr\u00f6\u00dfe", map, fixed = TRUE))
put("utf8_id", sub("S-3", "S\u00fc3", map, fixed = TRUE)); put("latin1_id", sub("S-3", "S\xfc3", map, fixed = TRUE, useBytes = TRUE))
all_cols <- '["condition", "age", "note"]'
# the names of columns that read.csv() changes, and what make.names() makes of them (the last three in a UTF-8 locale)
odd <- c("my group" = "my.group", "6MWT" = "X6MWT", "run-batch" = "run.batch", "_id" = "X_id", ".1" = "X.1", ".x" = ".x", "repeat" = "repeat.", "NA" = "NA.", "TRUE" = "TRUE.",
         "BMI (kg/m\\u00b2)" = "BMI..kg.m..", "\\u00bd cup" = "X..cup", "Gr\\u00f6\\u00dfe" = "Gr\u00f6\u00dfe")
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
  sprintf('res["odd"] = [r_spelling(name) for name in (%s)]', paste0('"', names(odd), '"', collapse = ", ")),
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
for (s in c("plain", "types", "comment", "nameless", "middle", "crlf", "bom", "blank_line", "quoted", "wide"))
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
expect(identical(key("wide", "age"), key("plain", "age")) && identical(key("wide_age", "age"), key("age", "age")), "1: a key follows a column whose name has spaces around it in the file")
expect(length(unique(unlist(res$same))) == 1 && identical(res$same[[1]], key("plain", "condition+age")) && identical(res$text[[1]], res$text[[2]]),
       "1: the order of the columns, a repeated one, an empty one and a single name must not matter")
sp <- lapply(res$spelled, unlist)
expect(identical(sp$spelled_level != sp$spelled, c(TRUE, TRUE, FALSE, TRUE)) && identical(sp$spelled_note, sp$spelled),
       "1: a column can be given in R's spelling (my.group for `my group`), and a word that is no column (log, in abc2's covariates) adds nothing")
expect(identical(make.names(names(odd)[1:9]), unname(odd[1:9])) && identical(bytes(res$odd), bytes(odd)), paste("1: r_spelling() must give R's spelling:", paste(names(odd), unlist(res$odd), sep = " -> ", collapse = ", ")))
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

# ---- 1c. Double quotes: only around a whole cell, as Excel writes them -----------------------------------------------------
# read.csv() and read.delim() take any other one as the beginning of quoted text, up to the next one: the samples in between are gone without
# a word. So stray_quotes() must find all of them, with line and cell, and Snakemake must stop. A sample is named after its line: S3 is in line 3
d <- file.path(tmp, "quotes"); dir.create(file.path(d, "data", "folder.txt"), recursive = TRUE)
sheet <- function(cells = character()) {  # the table with other cells; their names are line.column
  m <- rbind(c("#SampleID", "site", "condition", "note"), cbind(paste0("S", 2:7), "swab", c("A", "B"), "none"))
  for (n in names(cells)) { at <- as.integer(strsplit(n, ".", fixed = TRUE)[[1]]); m[at[1], at[2]] <- cells[[n]] }
  m
}
write_sheet <- function(name, m, eol = "\n", end = eol) put(name, paste0(paste(if (is.matrix(m)) apply(m, 1, paste, collapse = "\t") else m, collapse = eol), end), "")
as_r_reads <- function(name) { m <- suppressWarnings(read.delim(file.path(d, "data", paste0(name, ".txt")), header = FALSE, colClasses = "character", na.strings = character())); unname(as.matrix(m)) }
cells_at <- function(at, text) setNames(rep(text, length(at)), at)
# Cells in double quotes as a whole, and the text that they stand for, at the end and in the middle of a line
right <- c('"deep site"' = "deep site", '"6"" tube"' = '6" tube', '"""deep"" site"' = '"deep" site', '""""' = '"', '""' = "", '"deep\n(6"")\nsite"' = 'deep\n(6")\nsite', '"deep\tsite"' = "deep\tsite", '"\tdeep site"' = "\tdeep site", '"\t0012"' = "\t0012", '"6""\ttube"' = '6"\ttube', "Crohn's" = "Crohn's")
for (i in seq_along(right)) for (eol in c("\n", "\r\n")) write_sheet(paste0("right", i, if (eol != "\n") "_windows"), sheet(cells_at(c("3.4", "5.2", "5.4"), names(right)[i])), eol)
# Every other double quote, once, in two lines, in two lines that follow each other, and in two cells of one line. The one without an end
# is long: a pattern with repeats in repeats, such as (?:[^"]+|"")*, needs hours for it
wrong <- c('6" tube', 'tube 6"', 'the "deep" site', '"deep" site', 'site "deep"', '6" x 4"', '"deep site of the second visit, left', '6""', '"', ' "deep"', '"deep" ', '"6\\" tube"')
places <- list(once = "3.4", middle = "3.2", twice = c("3.4", "5.4"), below = c("3.4", "4.4"), beside = c("3.2", "3.3"))
found <- list()                           # what the check must find: a line and a cell each
for (i in seq_along(wrong)) for (p in names(places)) {
  name <- paste0("wrong", i, "_", p); m <- sheet(cells_at(places[[p]], wrong[i])); write_sheet(name, m, if (p == "twice") "\r\n" else "\n")
  expect(!identical(as_r_reads(name), m), paste("1c: R reads this file as it is meant, so it need not stop the run:", name))
  found[[name]] <- lapply(places[[p]], function(at) list(as.integer(substr(at, 1, 1)), wrong[i]))
}
other <- function(name, m, ..., eol = "\n", end = eol) { write_sheet(name, m, eol, end); found[[name]] <<- list(...) }
other("pieces", sheet(c("3.4" = '"deep', "5.4" = 'site"')), list(3L, '"deep'), list(5L, 'site"'))
other("pieces_beside", sheet(c("3.2" = '"deep', "3.3" = 'site"')), list(3L, '"deep'), list(3L, 'site"'))  # with a cell more in the line, this would be one cell with a tab in it
other("next_to_right", sheet(c("3.4" = '"6"" tube"', "5.4" = '6" tube', "6.4" = '"a, b"')), list(5L, '6" tube'))
other("over_a_right_one", sheet(c("3.4" = '"deep site', "5.4" = '"a, b"')), list(3L, '"deep site'))
other("header", sheet(c("1.4" = 'tube 6"')), list(1L, 'tube 6"'))
other("sample_id", sheet(c("3.1" = 'S"3')), list(3L, 'S"3'))
other("last_line", sheet(c("7.4" = '6" tube')), list(7L, '6" tube'), end = "")
other("old_mac", sheet(c("5.4" = '6" tube')), list(5L, '6" tube'), eol = "\r")
other("after_a_line_break", sheet(c("3.4" = '"deep\n\nsite"', "5.4" = '6" tube')), list(7L, '6" tube'))    # the line of a text editor
other("short_lines", c("#SampleID\tsite\tcondition\tnote", "S2\tswab", 'S3\t"', "S4\tswab", 'S5\t"', 'S6\t"deep\tsite"'), list(3L, '"'), list(5L, '"'), list(6L, '"deep'), list(6L, 'site"'))
other("empty_first_line", c("", apply(sheet(c("3.4" = '6" tube')), 1, paste, collapse = "\t")), list(4L, '6" tube'))
other("header_break", sheet(c("1.2" = '"site\n(mouth)"', "3.2" = '"deep', "3.3" = 'site"')), list(4L, '"deep'), list(4L, 'site"'))
other("after_a_tab", sheet(c("3.4" = '"deep\tsite" left')), list(3L, '"deep'), list(3L, 'site" left'))
other("beside_a_tab", sheet(c("3.2" = '"deep\tsite"', "3.3" = '6" x 4"', "3.4" = '"deep site of the second visit, left')), list(3L, '6" x 4"'), list(3L, '"deep site of the second visit, left'))
ditto <- apply(sheet(c("3.2" = '"', "3.3" = '"')), 1, paste, collapse = "\t")                               # no cell with a tab in it, also when the line has a cell too many
for (more in c("", "remark")) other(paste0("long_line", more), replace(ditto, 3, paste0(ditto[3], "\t", more)), list(3L, '"'), list(3L, '"'))
other("long_line_apart", sheet(c("3.2" = '"', "3.4" = '"\tremark')), list(3L, '"'), list(3L, '"'))
other("rows_or_a_cell", sheet(c("3.4" = '"a\tb\nc"')), list(3L, '"a'), list(4L, 'c"'))                    # a tab and a line end in one cell: it can also be the rest of a line and the next one
other("comment_row", append(apply(sheet(), 1, paste, collapse = "\t"), '#6" tubes from here on', 3), list(4L, '#6" tubes from here on'))   # the tables leave this row out, but R's quoted text begins in it
other("no_id_name", sheet(c("1.1" = "", "3.2" = '"deep', "3.3" = 'site"')), list(3L, '"deep'), list(3L, 'site"'))   # the header begins with a tab, as write.table(col.names = NA) writes it
other("windows_1252", sub("Z", "\xe9", c("#SampleID\tnote", 'S2\t6" cafZ'), fixed = TRUE, useBytes = TRUE), list(2L, '6" caf\u00e9'))
all_quoted <- sheet(); all_quoted[] <- paste0('"', all_quoted, '"'); write_sheet("all_quoted", all_quoted, end = "")  # as R's write.table() writes it, here without the last line end
write_sheet("all_quoted_bom", c(paste0("\xef\xbb\xbf", paste(all_quoted[1, ], collapse = "\t")), apply(all_quoted[-1, ], 1, paste, collapse = "\t")))
# what the jobs cannot use anyway: "Unicode Text" of Excel, and a file with commas (as R's write.csv() writes it), where every line looks like one cell
writeBin(as.raw(unlist(lapply(charToRaw(paste(apply(all_quoted, 1, paste, collapse = "\t"), collapse = "\n")), c, as.raw(0)))), file.path(d, "data", "utf16.txt")); write_sheet("commas", apply(all_quoted, 1, paste, collapse = ","))
writeLines(c('import json, os', sprintf('include: "%s"', file.path(root, "workflow", "rules", c("config_checks.py", "mapping_file.py"))),
             'names = [f[:-4] for f in sorted(os.listdir("data"))] + ["missing"]', 'json.dump({n: stray_quotes(n) for n in names}, open("found.json", "w"))', 'rule all:'), file.path(d, "Snakefile"))
r <- run_smk(d, "-n --cores 1 all")
expect(r$status == 0, paste("1c: Snakemake failed:", show(r)))
got <- jsonlite::fromJSON(file.path(d, "found.json"), simplifyVector = FALSE)
as_shown <- function(x) paste(vapply(x, function(l) paste0("line ", l[[1]], ": ", encodeString(l[[2]])), ""), collapse = "; ")
for (name in names(found)) expect(identical(lapply(got[[name]], function(l) list(l[[1]], enc2utf8(l[[2]]))), lapply(found[[name]], function(l) list(l[[1]], enc2utf8(l[[2]])))), paste0("1c: ", name, ": must find ", as_shown(found[[name]]), "; it found ", as_shown(got[[name]])))
passed <- setdiff(names(got), names(found)); expect(length(passed) == 2 * length(right) + 6, paste("1c: the files that must pass:", paste(passed, collapse = ", ")))
for (name in passed) expect(!length(got[[name]]), paste0("1c: ", name, " is right, but the check found ", as_shown(got[[name]])))
for (i in seq_along(right)) for (name in paste0("right", i, c("", "_windows"))) expect(identical(as_r_reads(name), sheet(cells_at(c("3.4", "5.2", "5.4"), right[[i]]))), paste("1c: R must read this cell as it is meant:", names(right)[i]))
# the whole workflow: it stops before any job, also for a column that no setting names
d <- file.path(tmp, "stop"); dir.create(file.path(d, "data"), recursive = TRUE)
invisible(file.symlink(file.path(root, "workflow"), file.path(d, "workflow"))); invisible(file.copy(file.path(root, "data", "falaphyl.yaml"), file.path(d, "data")))
with_note <- function(name, note, lines) { writeLines(paste0(full, "\t", replace(rep("standard", length(full)), c(1, lines), c("note", rep_len(note, length(lines))))), file.path(d, "data", paste0(name, ".txt"))); file.create(file.path(d, "data", paste0(name, ".biom"))) }
invisible(c(with_note("plain", "standard", 11), with_note("2024", '"6"" tube"', c(11, 15)), with_note("inch", '50% in a 6" tube', c(11, 15)), with_note("many", '"', 21:27), with_note("plain_decontam", '6" tube', 12),
            with_note("long", vapply(list(c(rep("a", 100), 'the "deep" site', rep("z", 100)), c('6" tube', rep("z", 100))), paste, "", collapse = " "), 8:9)))
stops <- function(samples, more = "") run_smk(d, sprintf("-s workflow/snakefile --configfile data/falaphyl.yaml --cores 1 --config 'mysample=[%s]' %s -- alpha", samples, more))
names_cell <- function(r, file, line, cell) any(grepl(paste0("data/", file, ".txt"), r$out, fixed = TRUE)) && any(grepl(paste0("line ", line, "\\b.*", cell), r$out))
before <- list.files(d, recursive = TRUE, include.dirs = TRUE); r <- stops("plain, inch")
expect(r$status != 0 && names_cell(r, "inch", 11, '6" tube') && names_cell(r, "inch", 15, '6" tube') && !any(grepl(" more, ", r$out, fixed = TRUE)) && identical(list.files(d, recursive = TRUE, include.dirs = TRUE), before), paste("1c: a stray double quote must stop the run before any job, with file, line and cell:", show(r)))
r <- stops("many", "'reference_levels={condition: \"C\"}'"); expect(r$status != 0 && names_cell(r, "many", 21, '"') && names_cell(r, "many", 25, '"') && !any(grepl("line 26", r$out)) && any(grepl("and 2 more, the last one in line 27", r$out, fixed = TRUE)), paste("1c: the message names five cells, and how many more there are (R would only say that the level C is not in the file):", show(r)))
r <- stops("long", "-n"); expect(r$status != 0 && names_cell(r, "long", 8, ' \\.\\.\\.[a ]+ the "deep" site [z ]+\\.\\.\\.$') && names_cell(r, "long", 9, ' 6" tube z [z ]+\\.\\.\\.$') && all(nchar(grep("line [89]:", r$out, value = TRUE)) < 120), paste("1c: of a long cell, the message shows what is around the double quote:", show(r)))
for (s in c("2024", "[plain, 2024]")) { r <- run_smk(d, sprintf("-s workflow/snakefile --configfile data/falaphyl.yaml --cores 1 -n --config 'mysample=%s' -- alpha", s))   # without [ ], 2024 is a number
  expect(r$status == 0 && any(grepl(paste0("^filter_biom +", if (s == "2024") 1 else 2, "$"), r$out)), paste("1c: cells that Excel quotes must not stop the run, nor a file that is not in mysample:", s, show(r))) }
for (s in c("inch_decontam", "plain_batchcorrected, inch_decontam_batchcorrected")) { r <- stops(s, "'decontam={enabled: true}' -n"); expect(r$status != 0 && names_cell(r, "inch", 11, '6" tube'), paste("1c: a mapping file that is made in the same run is as good as the one it is made from:", s, show(r))) }
for (s in c("plain_decontam", "plain_decontam_batchcorrected")) { r <- stops(s, "-n"); expect(r$status != 0 && names_cell(r, "plain_decontam", 12, '6" tube'), paste("1c: and it counts itself, also when the file it is made from is right:", s, show(r))) }
for (block in c("{inch}", "{inch: }")) { r <- run_smk(d, sprintf("-s workflow/snakefile --configfile data/falaphyl.yaml --cores 1 -n --config 'mysample=%s' -- alpha", block)); expect(r$status != 0 && names_cell(r, "inch", 11, '6" tube'), paste("1c: mysample as a block has the names as its keys:", block, show(r))) }
# How to make the results again, for they can lack samples, and Snakemake does not see it: from the user's own files, as a table that decontam or the batch correction made can lack them too
# There, FALAPhyl makes such a table again only while decontam (or the batch correction) is switched on, and README has the user switch the batch correction off for the runs on it
again <- function(r, own = "inch", made = "", on = "") sum(endsWith(r$out, sprintf("samples can be missing from them%s. To make them again, copy %s.biom, the corrected %s.txt and falaphyl.yaml into a new folder and start there%s.", made, own, own, on)))
switched <- function(switches, copies) sprintf(", with %s in falaphyl.yaml (otherwise FALAPhyl does not make %s again)", switches, copies)
alone <- function(r, copy, on) sum(r$out == sprintf("If FALAPhyl made data/%s.txt, do not correct it, as samples can be missing from %s.biom. Instead, start in a new folder from the biom file and the mapping file that it was made from%s. The rest of this message is for a file that you made yourself.", copy, copy, on))
r <- stops("inch", "-n"); expect(!any(grepl("make them again|has no stray double quotes|start there", r$out)), paste("1c: a folder without results and copies needs no advice on them:", show(r)))
expect(any(r$out == "Write each value in one line and without double quotes, for example 6 inch tube. Where a \" stands for the value above, write that value. Use a text editor, or correct your own spreadsheet and save it as a text file again: a spreadsheet program that opens this file can hide the samples between two of these quotes in one cell."), paste("1c: the message must say what to write, and where to correct the file, as such a program loses the hidden samples when it saves the file:", show(r)))
invisible(c(with_note("inch_decontam", '6" tube', 11), with_note("soil_decontam", '6" tube', 11), with_note("sand_decontam_batchcorrected", '6" tube', 11)))
r <- stops("inch_decontam", "-n"); expect(names_cell(r, "inch", 15, '6" tube') && again(r, made = " and from inch_decontam.biom", on = switched("enabled: true under decontam", "inch_decontam.biom")) == 1, paste("1c: with files that an earlier version made, the message must start from the user's own:", show(r)))
r <- stops("soil_decontam", "-n"); expect(names_cell(r, "soil_decontam", 11, '6" tube') && !any(grepl("make them again", r$out)) && alone(r, "soil_decontam", switched("enabled: true under decontam", "soil_decontam.biom")) == 1, paste("1c: without the file that it was made from, a file with such a name can be an old copy or the user's own:", show(r)))
r <- stops("sand_decontam_batchcorrected", "-n"); expect(alone(r, "sand_decontam_batchcorrected", switched("enabled: true under decontam and correct: true under batch", "sand_decontam_batchcorrected.biom")) == 1, paste("1c: a copy that went through both steps needs both switches:", show(r)))
invisible(c(with_note("plain_decontam_batchcorrected", "standard", 11), with_note("2024_decontam", "standard", 11), with_note("2024_decontam_batchcorrected", '6" tube', 11)))
for (s in c("plain_decontam", "plain_decontam_batchcorrected", "2024_decontam_batchcorrected")) { r <- stops(s, "-n"); dir.create(file.path(d, "data", "tsv"), showWarnings = FALSE)   # the first one without results, and the others with them
  own <- sub("_.*", "", s); copy <- sub("^plain_.*", "plain_decontam", s)
  expect(!any(grepl("the corrected", r$out)) && any(grepl(sprintf("data/%s.txt has no stray double quotes. So if FALAPhyl made data/%s.txt from it, do not correct this copy, as samples can be missing from %s.biom.", own, copy, copy), r$out, fixed = TRUE)) &&
  any(endsWith(r$out, sprintf("Instead, copy %s.biom, %s.txt and falaphyl.yaml into a new folder and start there%s.", own, own, switched(paste0("enabled: true under decontam", if (s != "plain_decontam") " and correct: true under batch"), paste0(s, ".biom"))))) &&
  any(startsWith(r$out, sprintf("If you made data/%s.txt yourself: Write each value in one line", copy))), paste("1c: an old copy of a file that is right by now can lack samples, so the message must not have the user correct the copy:", s, show(r))) }
for (s in c("inch", "soil_decontam")) { r <- stops(paste0(s, ", plain_decontam"), "-n"); expect(again(r, s) == 1, paste("1c: in a folder with results, the message says how to make them again, whatever else is in mysample:", s, show(r))) }
r <- stops("inch, inch_decontam, inch_batchcorrected, inch_decontam_genus", "-n"); expect(again(r, on = switched("enabled: true under decontam and correct: true under batch", "inch_decontam.biom and inch_batchcorrected.biom")) == 1, paste("1c: so it does when tables that FALAPhyl makes come after the user's own file in mysample, and it names these, not one that the user made:", show(r)))
r <- stops("soil_decontam_batchcorrected", "-n"); expect(again(r, "soil_decontam", on = switched("correct: true under batch", "soil_decontam_batchcorrected.biom")) == 1 &&
  alone(r, "soil_decontam", switched("enabled: true under decontam and correct: true under batch", "soil_decontam.biom and soil_decontam_batchcorrected.biom")) == 1, paste("1c: only the copies of the user's own file need a switch, whatever its name:", show(r)))
r <- stops("missing", "-n"); expect(r$status != 0 && any(grepl("Missing input files", r$out)), paste("1c: a file that is not there is for Snakemake to report:", show(r)))

# ---- 1d. A mapping file that is not in UTF-8 -------------------------------------------------------------------------
# Excel saves such files. Several targets stop at their accents and signs without a clear message, also in a column that no setting names. So the run says at its start which file it is and
# what to do, and says it again as its last words when it stops. No NOTE for a file in UTF-8, nor for one in UTF-16: there filter_biom.R stops and says the same
as_read <- function(x) iconv(enc2utf8(x), "UTF-8", "UTF-8", mark = FALSE)   # as readLines() gives it in every locale
put_map <- function(name, enc, sign = "5 \u00b5g", lines = 11:12, start = "") {
  l <- paste0(full, "\t", replace(rep("standard", length(full)), c(1, lines), c("note", rep(sign, length(lines))))); f <- file.path(d, "data", paste0(name, c(".txt", ".biom")))
  file.create(f); con <- file(f[1], "wb"); on.exit(close(con)); invisible(writeBin(unlist(iconv(paste0(start, enc2utf8(paste(l, collapse = "\n")), "\n"), "UTF-8", enc, toRaw = TRUE)), con))
}
note_at <- function(r) which(startsWith(r$out, "NOTE: the mapping file "))
note_on <- function(r, name, line, cell) sum(startsWith(r$out, as_read(sprintf("NOTE: the mapping file data/%s.txt is not in UTF-8 (line %d: %s). Excel can save a text file this way.", name, line, cell))))
put_map("excel", "CP1252"); put_map("mac", "macintosh", "\u2264 3 mm", 9); put_map("name", "CP1252", "Gr\u00f6\u00dfe", 1); put_map("wide", "CP1252", paste(strrep("a ", 60), "\u2013", strrep(" z", 60)), 11)
put_map("utf8", "UTF-8"); put_map("bom", "UTF-8", start = "\ufeff"); put_map("utf16", "UTF-16LE", start = "\ufeff")
r <- stops("plain, utf8, bom, utf16", "-n"); expect(r$status == 0 && !length(note_at(r)), paste("1d: no NOTE for these files:", show(r)))
r <- stops("utf16", "'reference_levels={condition: C}' -n"); expect(r$status != 0 && any(startsWith(r$out, "The mapping file data/utf16.txt is not in UTF-8 (Excel's \"Unicode Text\" is UTF-16). Save the file as UTF-8 in a text editor.")),
                                                                      paste("1d: reference_levels and netcomi read the file before filter_biom.R does, so they must say what it says:", show(r)))
r <- stops("excel, plain, name", "-n"); expect(r$status == 0 && length(note_at(r)) == 2 && note_on(r, "excel", 11, "5 \u00b5g") == 1 && note_on(r, "name", 1, "Gr\u00f6\u00dfe") == 1, paste("1d: a NOTE names the file, the line and the cell, and the run goes on:", show(r)))
expect(all(endsWith(r$out[note_at(r)], "Save the file as UTF-8 in a text editor, and check its accents and signs there.")), "1d: the NOTE says what to do")
r <- stops("mac, wide", "-n"); expect(r$status == 0 && length(note_at(r)) == 2 && any(grepl("data/mac.txt is not in UTF-8 (line 9: ", r$out, fixed = TRUE)) && any(grepl("data/wide.txt is not in UTF-8 \\(line 11: \\.\\.\\.[a ]+ .+ [z ]+\\.\\.\\.\\)", r$out, useBytes = TRUE)),
  paste("1d: so it is with other encodings; of a long cell, the NOTE shows what is around the sign:", show(r)))
r <- stops("excel_decontam", "'decontam={enabled: true}' -n"); expect(note_on(r, "excel", 11, "5 \u00b5g") == 1, paste("1d: the file that a cleaned one is made from counts too:", show(r)))
r <- stops("excel"); at <- note_at(r); failed <- grep("^Error in rule ", r$out)   # its biom file is empty
expect(r$status != 0 && length(at) == 2 && length(failed) && at[1] < min(failed) && at[2] == length(r$out), paste("1d: a run that stops must end with the NOTE:", show(r)))
# Snakemake itself can stop too: on Linux it does so at a file name with a letter that is not in UTF-8, which a script made from the name of a group. macOS does not allow such a name
writeLines(c('include: "workflow/snakefile"', 'rule fine:', '    shell: "true"'), file.path(d, "fine.smk"))
writeLines(c('include: "workflow/snakefile"', 'import snakemake.scheduler', 'def _stop(self): raise UnicodeEncodeError("utf-8", "\\udcf4", 0, 1, "surrogates not allowed")', 'snakemake.scheduler.JobScheduler.schedule = _stop'), file.path(d, "stop.smk"))
own <- function(file, target) run_smk(d, sprintf("-s %s --configfile data/falaphyl.yaml --cores 1 --config 'mysample=[excel]' -- %s", file, target))
r <- own("stop.smk", "alpha"); at <- note_at(r); expect(r$status != 0 && any(grepl("surrogates not allowed", r$out)) && length(at) == 2 && at[2] == length(r$out), paste("1d: so must a run in which Snakemake itself stops:", show(r)))
r <- own("fine.smk", "fine"); expect(r$status == 0 && length(note_at(r)) == 1, paste("1d: a run that ends well has the NOTE once:", show(r)))
# The folder can get another name while the run goes on
writeLines(c('include: "workflow/snakefile"', 'rule moved:', '    shell: "mv \\"$PWD\\" \\"$PWD-new\\"; false"'), file.path(d, "moved.smk"))
r <- own("moved.smk", "moved"); invisible(file.rename(paste0(d, "-new"), d)); at <- note_at(r); expect(r$status != 0 && length(at) == 2 && at[2] == length(r$out), paste("1d: so must a run whose folder gets another name:", show(r)))
elsewhere <- file.path(tmp, "elsewhere"); dir.create(elsewhere)   # Snakemake goes back to the folder where it was started before its last words
r <- run_smk(elsewhere, sprintf("--directory %s -s %s --configfile %s --cores 1 --config 'mysample=[excel]' -- alpha", shQuote(d), shQuote(file.path(d, "stop.smk")), shQuote(file.path(d, "data", "falaphyl.yaml"))))
at <- note_at(r); expect(r$status != 0 && length(at) == 2 && at[2] == length(r$out), paste("1d: a run with --directory that stops must end with the NOTE too:", show(r)))

# ---- 1e. The subjects of the models: what read_mapping() reads in another way than the older versions did is made again ----------
# subjects_changed() tells for which columns. R itself says here what the older versions made of a column: numbers, where type.convert() takes all of it for numbers
d <- file.path(tmp, "subjects"); dir.create(file.path(d, "data"), recursive = TRUE)
kinds <- c("1", "1 ", " 1", "1.1", "1.10", "01", "1e1", "10", "p1", "p1 ", "p2", "p1\u00a0", "1\u00a0", "\u0661", "", " ", "NA", "NA ", "NaN", "nan ", "NAN", "-NaN", "Mari\u00e0", "Mari\u00e0 ", "1234567890123456", "1234567890123457")
set.seed(1); table <- replicate(400, sample(sample(kinds, sample(2:5, 1)), 6, replace = TRUE)); colnames(table) <- paste0("c", 1:400)
writeLines(enc2utf8(c(paste(c("#SampleID", colnames(table)), collapse = "\t"), paste0("S", 1:6, "\t", apply(table, 1, paste, collapse = "\t")))), file.path(d, "data", "random.txt"), useBytes = TRUE)
writeLines(c("#SampleID\twho", "S1\tp1", "S2\tp2", "S3\tp1"), file.path(d, "data", "plain.txt")); writeLines(c("#SampleID\twho", "S1\t1.1", "S2\t1.10", "S3\t1.1"), file.path(d, "data", "dots.txt"))
writeLines(c(sprintf('include: "%s"', file.path(root, "workflow", "rules", c("config_checks.py", "formula_scan.py", "reference_levels.py", "mapping_file.py"))),
  'print("changed:", *[int(subjects_changed([row[i] for row in mapping_table("random")[1]])) for i in range(1, 401)])',
  '# the rule of a model, as it was in the older versions (--config older=1) and as it is now',
  'rule model:', '    input: "data/{sample}.txt"', '    output: "data/{sample}_{model}.result"',
  '    params: formula="age", **({} if config.get("older") else {"subjects": lambda w: subjects_as_text(w.sample, [{"grouped": "who", "spaced": "who "}.get(w.model)])})',   # the scripts take the name of the column without the spaces around it
  '    shell: "echo {params.formula} > {output}"'), file.path(d, "Snakefile"))
results <- "data/plain_grouped.result data/dots_grouped.result data/dots_spaced.result data/dots_free.result"
r <- run_smk(d, paste("--cores 1", results, "--config older=1")); said <- strsplit(sub("^changed: ", "", grep("^changed: ", r$out, value = TRUE)[1]), " ")[[1]] == "1"
before <- lapply(seq_len(ncol(table)), function(i) { x <- utils::type.convert(ifelse(table[, i] %in% c("", "NA"), NA, table[, i]), as.is = TRUE, na.strings = character()); if (is.numeric(x)) ifelse(is.na(x), NA, sprintf("%.17g", x)) else x })
now <- as.list(read_mapping(file.path(d, "data", "random.txt"), groups = colnames(table)))[-1]
other <- !mapply(function(a, b) same_groups(a, b) && identical(is.na(a), is.na(b)), before, now)
wrong <- which(said != other)
expect(r$status == 0 && length(said) == 400 && sum(other) > 50 && sum(!other) > 50 && !length(wrong), paste0("1e: subjects_changed() and read_mapping() must agree; they do not on ", length(wrong), " of 400 columns, such as ", paste(encodeString(table[, c(wrong, 1)[1]], quote = "'"), collapse = " "), ": ", show(r)))
# A finished result stays, unless its model groups by such a column: Snakemake does not record the param `subjects` of the others
r <- run_smk(d, paste("--cores 1", results))
expect(r$status == 0 && identical(sort(grep("^ *output: ", r$out, value = TRUE)), paste0("    output: data/dots_", c("grouped", "spaced"), ".result")) && any(grepl("Params have changed", r$out)), paste("1e: only the models that group by the subjects 1.1 and 1.10 are made again:", show(r)))
r <- run_smk(d, paste("--cores 1", results)); expect(idle(r), paste("1e: and only once:", show(r)))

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
Sys.sleep(1.1); make_biom(fixture, "test"); r <- both("after the first count again:"); expect(length(pair_plots()) == 6, paste("2: and so they must be when the count is put back; there are", length(pair_plots()), "of 6:", show(r)))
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
