# How the scripts read feature tables, mapping files, distances and PhILR coordinates: symbols in feature names, sample IDs
# that are not R names or that look like numbers, QIIME 2's #q2:types row, columns without a name, and a stray text value
# in a column of numbers
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))
.libPaths(c(test_lib, .libPaths()))
script <- function(name) file.path(root, "workflow", "scripts", name)
mu <- new.env(); sys.source(script("model_utils.R"), envir = mu)
tmp <- tempfile("reading"); dir.create(tmp)
path <- function(...) file.path(tmp, paste0(...))
run <- function(name, args, must_work = TRUE) {
  r <- run_script(script(name), shQuote(args))
  if (must_work) expect(r$status == 0, paste(name, "failed:", paste(tail(r$stderr, 15), collapse = " ")))
  r
}
lines_of <- function(f) readLines(f, warn = FALSE)

# A small part of the fixture: 24 samples (8 per condition), 40 features
counts <- read.delim(file.path(root, "tests", "data", "test.tsv"), skip = 1, check.names = FALSE, row.names = 1)
map0 <- read.delim(file.path(root, "tests", "data", "test.txt"), check.names = FALSE, colClasses = "character", na.strings = character())
pick <- c(1:8, 21:28, 41:48)
counts <- as.matrix(counts[1:40, pick]); map0 <- map0[pick, ]
rownames(counts) <- sprintf("feature%02d", 1:40)
write_table <- function(x, file) {          # as `biom convert --to-tsv` writes it
  writeLines(c("# Constructed from biom file", paste(c("#OTU ID", colnames(x)), collapse = "\t"),
               paste(rownames(x), apply(x, 1, function(r) paste(sprintf("%.1f", r), collapse = "\t")), sep = "\t")), file)
}
write_map <- function(m, file, q2 = FALSE, tab = FALSE) {   # q2: QIIME 2's row of column types; tab: every line ends in a tab
  l <- c(paste(names(m), collapse = "\t"), if (q2) paste(c("#q2:types", ifelse(names(m)[-1] %in% c("age", "visit", "probing_depth", "dna_conc"), "numeric", "categorical")), collapse = "\t"),
         do.call(paste, c(unname(m), sep = "\t")))
  writeLines(if (tab) paste0(l, "\t") else l, file)
}
plain_ids <- colnames(counts)
write_table(counts, path("plain_full.tsv")); write_map(map0, path("plain.txt"))

# ---- 1. symbols in feature names: the same richness, distances and coordinates as with plain names ----------------------
odd <- counts
rownames(odd)[c(3, 11, 12, 19, 25, 33)] <- c("5'-nucleotidase", "the \"odd\" one", "Crohn's bug", "OTU#19", "#25", "taxon@33")
write_table(odd, path("symbols_full.tsv")); write_map(map0, path("symbols.txt"))
make <- function(name, dist = c("bray", "PhILR")) {   # the rules filter_biom, alpha_div_calc and beta_div
  run("filter_biom.R", c("-i", path(name, "_full.tsv"), "-o", path(name, ".tsv"), "-m", path(name, ".txt")))
  run("alpha_generate.R", c("-i", path(name, ".tsv"), "-o", path(name, "_Observed.txt"), "-a", "Observed"))
  for (d in dist) run("beta_diversity.R", c("-i", path(name, ".tsv"), "-o", path(name, "_", d, ".tsv"), "-d", d, if (d == "PhILR") c("-c", path(name, "_coords.tsv"))))
}
made <- c("_Observed.txt", "_bray.tsv", "_PhILR.tsv", "_coords.tsv")
make("plain"); make("symbols")
expect(all(read.delim(path("plain_Observed.txt"))$Observed == colSums(counts > 0)), "1: richness of the plain table")
for (f in made) expect(identical(lines_of(path("symbols", f)), lines_of(path("plain", f))),
                       paste0("1: a ', \" or # in feature names must not change ", sub("^_", "", f)))

# ---- 2. sample IDs: every sample stays, with the ID that the table and the mapping file have ----------------------------
ids_text <- c("S-01", "1A", "P 7", "x(1)", sprintf("%03d", 5:24))                      # 005 ... 024 among them
ids_num <- paste0(rep(1:2, each = 12), ".", rep(1:12, 2)); ids_num[24] <- "1e5"       # 1.1 and 1.10 are two samples
rename <- function(name, ids, ...) {
  x <- counts; colnames(x) <- ids; m <- map0; m[[1]] <- ids
  write_table(x, path(name, "_full.tsv")); write_map(m, path(name, ".txt"), ...)
}
rename("text", ids_text, q2 = TRUE); rename("num", ids_num, tab = TRUE)
swap <- function(l, ids) { for (i in seq_along(ids)) l <- gsub(paste0("(^|\t)", plain_ids[i], "(\t|$)"), paste0("\\1", ids[i], "\\2"), l); l }   # plain IDs to ids, as whole cells
for (k in list(list("text", ids_text, "bray"), list("num", ids_num, c("bray", "PhILR")))) {
  make(k[[1]], dist = k[[3]])
  got <- strsplit(lines_of(path(k[[1]], ".tsv"))[1], "\t")[[1]][-1]
  expect(identical(got, k[[2]]), paste0("2: filter_biom.R must keep every sample with IDs like ", k[[2]][1], "; missing: ", paste(setdiff(k[[2]], got), collapse = ", ")))
  for (f in made) if (file.exists(path(k[[1]], f)))
    expect(identical(lines_of(path(k[[1]], f)), swap(lines_of(path("plain", f)), k[[2]])), paste0("2: ", sub("^_", "", f), " must have the numbers of the plain IDs, and IDs like ", k[[2]][1]))
}

# ---- 3. read_mapping() and read_matrix() --------------------------------------------------------------------------------
fixture <- file.path(root, "tests", "data", "test.txt")
old <- read.delim(fixture, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", "")); names(old)[1] <- "SampleID"
expect(identical(mu$read_mapping(fixture), old), "3: the fixture's mapping file is read as before")
messy <- c("#SampleID\tage\tcode\tempty\tnote\t \t", "\"#q2:types\"\tnumeric\tcategorical\tcategorical\tcategorical\t\t", "001\t64\t01\t\tit's\tx\t", "#a comment\t\t\t\t\t\t",
           "1.10\tNA\t02\t\t\"a b\"\t\t", "1e5\t7.5\t03\t\tT\t\ty")
writeLines(messy, path("messy.txt"))
m <- mu$read_mapping(path("messy.txt"))
expect(identical(m, data.frame(SampleID = c("001", "1.10", "1e5"), age = c(64, NA, 7.5), code = 1:3, empty = NA, note = c("it's", "a b", "T"), stringsAsFactors = FALSE)),
       paste("3: IDs as text, no # rows, no columns without a name, every other column typed as before; got", paste(utils::capture.output(str(m)), collapse = " ")))
expect(identical(names(mu$read_mapping(path("messy.txt"), id = NULL))[1], "#SampleID"), "3: id = NULL keeps the file's name of the first column")
writeLines(c("\tage", "S1\t30"), path("no_id_name.txt"))
expect(identical(unlist(mu$read_mapping(path("no_id_name.txt"), id = NULL), use.names = FALSE), c("S1", "30")), "3: the first column holds the IDs, also without a name")
# the names of subjects (groups): text only where the numbers would make one subject of two, without the spaces around them; otherwise the column is as before
writeLines(c("#SampleID\tno\tsite.no\tzero\tlong\tspace\tyes\tage", "S1\t1\t1.1\t01\t12345678901234567\tp7\tT\t64", "S2\t2\t1.10\t1\t12345678901234568\tp7 \tTRUE\t64.0", "S3\t10\t \t1\t12345678901234568\tp8\tF\t65", "S4\t\t1.1\t2\t7\tp8\tNA\t66"), path("names.txt"))
g <- mu$read_mapping(path("names.txt"), groups = c("no", "site.no", "zero", "long", "space", "yes", "not there", ""))
expect(identical(g, data.frame(SampleID = paste0("S", 1:4), no = c(1L, 2L, 10L, NA), site.no = c("1.1", "1.10", NA, "1.1"), zero = c("01", "1", "1", "2"), long = c("12345678901234567", "12345678901234568", "12345678901234568", "7"),
                              space = c("p7", "p7", "p8", "p8"), yes = c("T", "TRUE", "F", NA), age = c(64, 64, 65, 66), stringsAsFactors = FALSE)), paste("3: the names of subjects; got", paste(utils::capture.output(str(g)), collapse = " ")))
expect(identical(mu$read_mapping(path("names.txt"))[-6], replace(g, 2:8, list(g$no, c(1.1, 1.1, NA, 1.1), c(1L, 1L, 1L, 2L), c(12345678901234568, 12345678901234568, 12345678901234568, 7), g$space, c(TRUE, TRUE, FALSE, NA), g$age))[-6]), "3: without groups, every column has its type")
expect(identical(mu$read_mapping(path("names.txt"), groups = "site-no")$site.no, g$site.no), "3: blocks can have the name of the column in R's spelling")
# no subject: an empty cell, a cell with only a space, NA with a space, and NaN among numbers. Numbers stay numbers next to the first two and the last one. Word and web pages also leave spaces that do not break beside a
# name; an accent stays, in the C locale too
odd <- list(number = c("1", "", " ", "10"), nan = c("1", "NaN", "1", "2"), missing = c("1", "NA ", "1", "2"), dots = c("1.1", "NA ", "1.10", " "), nan_dots = c("1.1", "NaN", "1.10", "nan"), hard = c("p7", "p7\u00a0", "p8", "\u00a0"), accent = c("Mari\u00e0", "Mari\u00e0 ", "x", "x"))
writeLines(enc2utf8(c(paste(c("#SampleID", names(odd)), collapse = "\t"), vapply(1:4, function(i) paste(c(paste0("S", i), vapply(odd, `[`, "", i)), collapse = "\t"), ""))), path("odd.txt"), useBytes = TRUE)
want <- list(number = c(1L, NA, NA, 10L), nan = c(1, NaN, 1, 2), missing = c("1", NA, "1", "2"), dots = c("1.1", NA, "1.10", NA), nan_dots = c("1.1", NA, "1.10", NA), hard = c("p7", "p7", "p8", NA), accent = c("Mari\u00e0", "Mari\u00e0", "x", "x"))
for (l in unique(c("C", if (nzchar(utf8_locale)) utf8_locale))) {
  old <- Sys.getlocale("LC_CTYPE"); Sys.setlocale("LC_CTYPE", l); g <- as.list(mu$read_mapping(path("odd.txt"), groups = names(odd)))[-1]; Sys.setlocale("LC_CTYPE", old)
  for (k in names(odd)) expect(identical(typeof(g[[k]]), typeof(want[[k]])) && identical(is.na(g[[k]]), is.na(want[[k]])) && identical(lapply(as.character(g[[k]]), charToRaw), lapply(as.character(want[[k]]), function(x) charToRaw(enc2utf8(x)))),
    paste0("3: the subjects '", k, "' in the locale ", l, ": ", paste(encodeString(g[[k]]), collapse = ", ")))
}
# the columns that a model uses as names of groups only
for (k in list(list("condition + (1 | subject_ID)", "subject_ID"), list("age + (age | site/subject_ID) + (0 + visit || clinic)", c("site", "subject_ID", "clinic")), list("visit + (1 | subject_ID/visit)", "subject_ID"),
               list("condition + (1 | factor(subject_ID)) + (1 | cut(age, 3)) + (1 | a:`b c`)", c("subject_ID", "a", "b c")), list("I(smoker | old) + strata(subject_ID) + Error(clinic) + factor(code)", c("subject_ID", "clinic")),
               list(c("age + subject_ID", "(1 | subject_ID) + (1 | clinic)"), "clinic"), list("", character()), list("condition +", character()),
               list("(1 | interaction(subject_ID, arm, sep = '-')) + (1 | paste0('s', clinic)) + strata(as.character(code))", c("subject_ID", "arm", "clinic", "code")), list("(1 | interaction(cut(age, 3), site)) + (1 | factor(code, levels = 1:2))", "site")))
  expect(identical(mu$group_columns(k[[1]]), k[[2]]), paste("3: group_columns() of", paste(k[[1]], collapse = " and "), "gave", paste(mu$group_columns(k[[1]]), collapse = ", ")))
expect(identical(mu$group_columns("condition + visit", c("subject_ID", "", "visit")), "subject_ID"), "3: group_columns() with permutation blocks")
# names of taxa for a picture: two ranks, and the fewest more that tell two taxa apart
for (k in list(list(c("k__B; p__F; g__Treponema; s__denticola", "k__B;p__F;g__Treponema;s__", "ASV_1", "k__B", "s__"), c("g__Treponema; s__denticola", "p__F; g__Treponema", "ASV_1", "k__B", "s__")),
               list(c("o__1; f__A; g__u; s__u", "o__1; f__B; g__u; s__u", "o__2; f__B; g__u; s__u", "g__x; s__u"), c("f__A; g__u; s__u", "o__1; f__B; g__u; s__u", "o__2; f__B; g__u; s__u", "g__x; s__u")),
               list(c("k__B|f__A|g__u|s__u", "k__B|f__B|g__u|s__u", "gi|15|x", "gene__1|15|x"), c("f__A; g__u; s__u", "f__B; g__u; s__u", "gi|15|x", "gene__1|15|x")), list(c("OTU_3;size=6762", "OTU_4;size=12;"), c("OTU_3;size=6762", "OTU_4;size=12")), list(c("g__u; s__u", "f__A; g__u; s__u", "g__u; s__u"), c("g__u; s__u", "f__A; g__u; s__u", "g__u; s__u #1"))))
  expect(identical(mu$short_names(k[[1]]), k[[2]]), paste("3: short_names():", paste(mu$short_names(k[[1]]), collapse = " | ")))
writeLines("#SampleID\nS1", path("ids_only.txt"))
expect(identical(mu$read_mapping(path("ids_only.txt")), data.frame(SampleID = "S1", stringsAsFactors = FALSE)), "3: a file with sample IDs only")
con <- file(path("windows.txt"), "wb"); writeBin(c(as.raw(c(0xef, 0xbb, 0xbf)), charToRaw(paste0(messy, "\r\n", collapse = "")), charToRaw("\r\n")), con); close(con)
expect(identical(mu$read_mapping(path("windows.txt")), m), "3: a byte-order mark, Windows line ends and a blank last line")
for (f in c("_bray.tsv", "_coords.tsv")) {
  M <- mu$read_matrix(path("plain", f))
  expect(identical(M, as.matrix(read.table(path("plain", f), sep = "\t", header = TRUE, row.names = 1, check.names = FALSE))), "3: read_matrix() reads the numbers as before")
  N <- mu$read_matrix(path("num", f))
  expect(identical(rownames(N), ids_num) && identical(unname(N), unname(M)), "3: read_matrix() keeps IDs such as 1.10")
}
writeLines(c("\t1\t2", "1\t0\t0.5", "2\t0.5\t0"), path("numbers.tsv"))
expect(identical(mu$read_matrix(path("numbers.tsv")), matrix(c(0, 0.5, 0.5, 0), 2, dimnames = list(c("1", "2"), c("1", "2")))), "3: read_matrix() keeps the IDs 1, 2 ...")

# ---- 4. a stray text value in a column of numbers: the model takes the column as groups, with a WARNING that says so -----
warned <- function(age, rhs = "condition + age", ids = seq_along(age), consumer = "adonis2") {   # the WARNING lines about text in columns of numbers
  m <- map0; m$age <- age; write_map(m, path("stray.txt"), q2 = TRUE)
  v <- mu$validate_formula(rhs, mu$read_mapping(path("stray.txt"))[ids, ], consumer, "W")
  list(notes = grep("also holds text", v$notes, value = TRUE), class = v$terms$class[v$terms$label == "age"])
}
age <- as.character(rep(c(30, 42, 55, 61), 6))
w <- warned(age); expect(!length(w$notes) && w$class == "numeric", "4: a #q2:types row must keep age numeric, without a WARNING")
w <- warned(replace(age, 5, "unknown"))
expect(identical(w$notes, paste("# WARNING: column 'age' is mostly numbers but also holds text ('unknown'), so the model compares its values as groups. If it is meant",
                                "as a number, correct these values in the mapping file (decimals take a point) or leave the cells empty.")) && w$class == "factor", paste("4: the WARNING; got", w$notes))
expect(grepl("('unknown', '<5', '42,5', ...)", warned(replace(age, c(5, 9, 14, 20), c("unknown", "<5", "42,5", "n/a")))$notes, fixed = TRUE), "4: up to 3 of the values")
expect(length(warned(sub("$", ",5", age))$notes) == 1, "4: decimal commas")
expect(grepl("(in the row of another sample)", warned(replace(age, 5, "unknown"), ids = -5)$notes, fixed = TRUE), "4: the text is in a row that the model does not use")
expect(!length(warned(replace(age, 1:12, "young"))$notes), "4: half of the values are numbers: a column of groups, no WARNING")
expect(!length(warned(replace(age, 5, "unknown"), "condition + (1 | age)", consumer = "alpha")$notes) && length(warned(replace(age, 5, "unknown"), "condition + (age | subject_ID)", consumer = "ancombc2_rand")$notes) == 1,
       "4: a column that is only a grouping gives no WARNING")
said <- character()                                          # a check that stops because of such a column says why
stopped <- withCallingHandlers(tryCatch({ warned(replace(as.character(20 + seq_along(age)), 5, "unknown")); "" }, error = conditionMessage),
                               message = function(m) { said <<- c(said, conditionMessage(m)); invokeRestart("muffleMessage") })
expect(grepl("independent columns", stopped, fixed = TRUE) && length(said) == 1 && startsWith(said, "WARNING: column 'age' is mostly numbers"), "4: the WARNING comes with the stop that such a column causes")
m <- map0; m$age <- replace(as.character(20 + seq_along(age)), 5, "unknown"); write_map(m, path("stray.txt"))
r <- run("clinical_association.R", c("-i", path("plain.tsv"), "-m", path("stray.txt"), "-v", "age", "-o", path("ca.tsv"), "-s", path("ca.svg")), must_work = FALSE)
expect(r$status != 0 && any(grepl("WARNING: column 'age' is mostly numbers but also holds text ('unknown')", r$stderr, fixed = TRUE)), paste("4: clinical_association.R gives the WARNING; got", paste(r$stderr, collapse = " ")))

# A mapping file that Excel saved on Windows (Windows-1252, not UTF-8), with letters such as u-umlaut in the values, as the first letter
# of a value, in the text among numbers, in the subjects and in the names of columns: every result is the one of the same file in UTF-8
m <- map0; m$age <- age; m$city <- rep(c("M\u00fcnchen", "\u00c5rhus", "Paris"), 8); m$depth <- replace(age, 5, "gepr\u00fcft"); m$one <- replace(as.character(20 + seq_along(age)), 5, "gepr\u00fcft")
m$who <- rep(c("J\u00f6rg", "\u00c9lise", "Ana", "Zo\u00eb"), each = 6); m[["Gr\u00f6\u00dfe"]] <- as.character(1:24 %% 7); m[["DNA (ng/\u00b5l)"]] <- "7.5"
for (enc in c("UTF-8", "latin1")) writeLines(iconv(c(paste(names(m), collapse = "\t"), do.call(paste, c(unname(m), sep = "\t"))), "UTF-8", enc), path(enc, ".txt"), useBytes = TRUE)
expect(any(!validUTF8(lines_of(path("latin1.txt")))) && identical(mu$read_mapping(path("latin1.txt")), mu$read_mapping(path("UTF-8.txt"))), "4: read_mapping() gives the text of a Windows-1252 file in UTF-8")
same <- function(what, name, args) {
  noted <- vapply(c("UTF-8", "latin1"), function(enc) sum(grepl("^NOTE: .* is not in UTF-8, so it was read as Windows-1252", run(name, c(args, "-m", path(enc, ".txt"), "-o", path(enc, "_same.txt")))$stderr)), 1L)
  expect(identical(unname(noted), 0:1), paste("4: the log must say once how a file that is not in UTF-8 was read:", name, what))
  expect(identical(lines_of(path("latin1_same.txt")), lines_of(path("UTF-8_same.txt"))), paste("4: a Windows-1252 file must give the results of the UTF-8 file:", name, what))
}
for (f in c("condition + city", "condition + depth + (age > 50)", "city + Gr\u00f6\u00dfe")) same(f, "beta_models.R", c("-i", path("plain_bray.tsv"), "-f", f, "-p", "19"))
same("blocks", "beta_models.R", c("-i", path("plain_bray.tsv"), "-f", "condition", "-k", "who", "-K", "beta_models", "-p", "19"))
same("city", "constrained_ordination.R", c("-t", "dbrda", "-i", path("plain_bray.tsv"), "-f", "city + (age > 50)", "-p", "19", "-s", path("same.svg")))
for (f in c("city + I(age > 50)", "relevel(factor(city), ref = \"\u00c5rhus\") + (1 | who)")) same(f, "alpha_lmm.R", c("-i", path("plain_Observed.txt"), "-f", f))
for (enc in c("UTF-8", "latin1")) run("batch_effects.R", c("-t", "correct", "-i", path("plain.tsv"), "-m", path(enc, ".txt"), "-b", "batch", "-g", "condition", "-o", path(enc, "_corrected.tsv"), "-a", path(enc, "_corrected.txt")))
for (f in c("_corrected.tsv", "_corrected.txt")) expect(identical(lines_of(path("latin1", f)), lines_of(path("UTF-8", f))), "4: the batch correction, whose mapping file is in UTF-8")
# one byte that is not UTF-8, in a file that is: the other cells of its line stay as they are (and so do the empty cells at its end)
x <- paste0(lines_of(path("UTF-8.txt")), "\tnotes\t\t"); writeLines(sub("notes", "caf\xe9", x, fixed = TRUE, useBytes = TRUE)[c(1, 3)], path("two.txt"), useBytes = TRUE)
writeLines(replace(x, 3, lines_of(path("two.txt"))[2]), path("byte.txt"), useBytes = TRUE)
run("batch_effects.R", c("-t", "correct", "-i", path("plain.tsv"), "-m", path("byte.txt"), "-b", "batch", "-g", "condition", "-o", path("byte_corrected.tsv"), "-a", path("byte_corrected.txt")))
expect(identical(lapply(lines_of(path("byte_corrected.txt")), charToRaw), lapply(replace(x, 3, sub("notes", "caf\xc3\xa9", x[3], fixed = TRUE, useBytes = TRUE)), charToRaw)), "4: and of a file with one byte that is not UTF-8, only its cell changes")
expect(any(grepl("column 'depth' is mostly numbers but also holds text ('gepr", mu$stray_text(mu$read_mapping(path("latin1.txt")), "depth"), fixed = TRUE)), "4: and the WARNING about text among numbers")
r <- run("beta_models.R", c("-i", path("plain_bray.tsv"), "-m", path("latin1.txt"), "-f", "condition + one", "-p", "19", "-o", path("latin1_one.txt")), must_work = FALSE)
r2 <- run("clinical_association.R", c("-i", path("plain.tsv"), "-m", path("latin1.txt"), "-v", "depth", "-o", path("ca.tsv"), "-s", path("ca.svg")), must_work = FALSE)
for (s in list(r$stderr, r2$stderr)) expect(sum(grepl("^WARNING: column '(one|depth)' is mostly numbers", s)) == 1, paste("4: a script that stops because of such a column gives the WARNING; got", paste(s, collapse = " ")))
# two values that differ in a byte that Windows-1252 does not use stay two values
expect(identical(mu$utf8_text(c("p\x90che", "p\x8fche", "\xe9t\xe9", NA, "S01")), c("p<90>che", "p<8f>che", "\xc3\xa9t\xc3\xa9", NA, "S01")), "4: utf8_text()")

# ---- 5. the model scripts on the plain files and on the files of IDs like 1.10, with a #q2:types row and a nameless column
m <- map0; m[[1]] <- ids_num; write_map(m, path("num.txt"), q2 = TRUE, tab = TRUE)
both <- function(name, args, made, part = 5, ks = "num") {
  for (k in c("plain", ks)) run(name, args(k))
  for (k in ks) for (f in made) expect(identical(lines_of(path(k, "_", f)), swap(lines_of(path("plain_", f)), ids_num)), paste0(part, ": ", name, " must give the numbers of the plain files (", k, "_", f, ")"))
}
both("beta_models.R", function(k) c("-i", path(k, "_bray.tsv"), "-m", path(k, ".txt"), "-f", "condition + age", "-p", "19", "-o", path(k, "_adonis2.txt")), "adonis2.txt")
expect(any(grepl("^age\t1\t", lines_of(path("num_adonis2.txt")))), "5: age has 1 Df with a #q2:types row")
ordination <- function(type, input) both("constrained_ordination.R", function(k)
  c("-t", type, "-i", path(k, input), "-m", path(k, ".txt"), "-f", "condition + age", "-p", "19", "-o", path(k, "_", type, ".txt"), "-s", path(k, "_", type, ".svg")), paste0(type, ".txt"))
ordination("dbrda", "_bray.tsv")
for (k in c("plain", "num")) expect(file.copy(path(k, "_coords.tsv"), path(k, "_PhILR_coords.tsv")))   # the script knows them by this name
ordination("rda", "_PhILR_coords.tsv")
both("alpha_lmm.R", function(k) c("-i", path(k, "_Observed.txt"), "-m", path(k, ".txt"), "-f", "condition + age", "-n", "main", "-o", path(k, "_lmm.txt")), "lmm.txt")
both("batch_effects.R", function(k) c("-t", "diagnose", "-i", path(k, "_bray.tsv"), "-d", "bray", "-m", path(k, ".txt"), "-b", "batch", "-g", "condition", "-p", "19",
                                      "-o", path(k, "_batch.tsv"), "-s", path(k, "_batch.svg")), "batch.tsv")
both("batch_effects.R", function(k) c("-t", "correct", "-i", path(k, ".tsv"), "-m", path(k, ".txt"), "-b", "batch", "-g", "condition", "-o", path(k, "_corrected.tsv"), "-a", path(k, "_corrected.txt")), "corrected.tsv")
expect(identical(sub("\t.*", "", lines_of(path("num_corrected.txt"))), c("#SampleID", "#q2:types", ids_num)), "5: the corrected mapping file keeps every sample")
both("clinical_association.R", function(k) c("-i", path(k, ".tsv"), "-m", path(k, ".txt"), "-v", "probing_depth", "-c", "age", "-o", path(k, "_clinical.tsv"), "-s", path(k, "_clinical.svg")), "clinical.tsv")

# 5b. subjects called 1.1 and 1.10 are two subjects: as numbers they would be one. Every result is the one with subjects p1 to p8, in every way to name them
people <- list(named = paste0("p", 1:8), dots = c("1.1", "1.10", "1.2", "1.20", "1.3", "1.30", "1.4", "1.40"))   # both in the order that R sorts text
for (k in names(people)) write_map(replace(map0, "subject_ID", list(people[[k]][match(map0$subject_ID, unique(map0$subject_ID))])), path(k, ".txt"))
same_people <- function(what, name, args) {
  out <- lapply(names(people), function(k) { run(name, c(args, "-m", path(k, ".txt"), "-o", path(k, "_people.txt"))); lines_of(path(k, "_people.txt")) })
  n <- max(lengths(out)); d <- which(!mapply(identical, out[[1]][seq_len(n)], out[[2]][seq_len(n)]))[1]
  expect(identical(out[[1]], out[[2]]), paste0("5b: subjects 1.1 and 1.10 are two subjects: ", name, ", ", what, "; with p1 to p8: '", out[[1]][d], "', with 1.1 to 1.40: '", out[[2]][d], "'"))
}
for (f in c("condition + (1 | subject_ID)", "condition + age + (1 | batch/subject_ID)", "condition + (1 | interaction(subject_ID, batch))")) same_people(f, "alpha_lmm.R", c("-i", path("plain_Observed.txt"), "-f", f))
same_people("random", "alpha_lmm.R", c("-i", path("plain_Observed.txt"), "-f", "condition", "-r", "subject_ID"))
for (a in list(c("-k", "subject_ID"), c("-k", "subject_ID", "-K", "beta_blocks"))) same_people(paste(a, collapse = " "), "beta_models.R", c("-i", path("plain_bray.tsv"), "-f", "condition + smoking", "-p", "99", a))
same_people("strata()", "beta_models.R", c("-i", path("plain_bray.tsv"), "-f", "condition + strata(subject_ID)", "-p", "99", "-K", "unset"))
same_people("without blocks, for the WARNING", "beta_models.R", c("-i", path("plain_bray.tsv"), "-f", "smoking", "-p", "19", "-K", "unset", "-u", "subject_ID"))
same_people("blocks", "constrained_ordination.R", c("-t", "dbrda", "-i", path("plain_bray.tsv"), "-f", "condition", "-k", "subject_ID", "-p", "99", "-s", path("same.svg")))
same_people("random_effect", "clinical_association.R", c("-i", path("plain.tsv"), "-v", "probing_depth", "-r", "subject_ID", "-s", path("same.svg")))
same_people("formula", "clinical_association.R", c("-i", path("plain.tsv"), "-v", "probing_depth", "-f", "age + (1 | subject_ID)", "-s", path("same.svg")))

# ---- 6. the older scripts that read the alpha diversity files: 1.1 and 1.10 are two samples there too --------------------
write_map(m, path("num.txt")); write_map(setNames(m, c("sample-id", names(m)[-1])), path("named.txt"))   # named: the first column holds the sample IDs, whatever its name
file.copy(path("num_Observed.txt"), path("named_Observed.txt")); for (k in c("plain", "num", "named")) dir.create(path(k, "_pairs"))
alpha <- function(name, args, made) both(name, args, made, part = 6, ks = c("num", "named"))
alpha("alpha_div_nonparam.R", function(k) c("-i", path(k, "_Observed.txt"), "-m", path(k, ".txt"), "-g", "condition", "-o", path(k, "_stats.txt")), "stats.txt")
alpha("alpha_plot.R", function(k) c("-i", path(k, "_Observed.txt"), "-m", path(k, ".txt"), "-g", "condition", "-c", "condition_color", "-o", path(k, "_plot.svg"), "-x", "8", "-y", "8"), "plot.svg")
alpha("alpha_div_subjectlevel_nonparam.R", function(k) c("-i", path(k, "_Observed.txt"), "-m", path(k, ".txt"), "-g", "condition", "-p", "subject_ID", "-o", path(k, "_pairs")), paste0("pairs/", c("A_B", "A_C", "B_C"), ".svg"))
expect(any(grepl(">n = 8 ", lines_of(path("num_pairs/A_B.svg")), fixed = TRUE)), "6: the 8 subjects of A and B are compared")

# ---- 7. the older scripts that read distances and feature tables --------------------------------------------------------
ids <- list(num = ids_num, named = ids_num, text = ids_text, zeros = sprintf("%03d", 1:24), count = as.character(1:24), signs = paste0("S", c("'", "#"), 1:24),
            x = paste0("X", 1:24))                              # X1 is also a name that R packages give to a column without a name
write_map(m, path("num.txt"), q2 = TRUE, tab = TRUE)            # text.txt has a #q2:types row too
cat(strrep("\t", ncol(m)), "\n", sep = "", file = path("num.txt"), append = TRUE)   # and rows of empty cells under the table, as Excel can leave them
for (k in c("zeros", "count", "signs", "x")) {
  rename(k, ids[[k]])
  for (f in c(".tsv", "_bray.tsv", "_PhILR.tsv")) writeLines(swap(lines_of(path("plain", f)), ids[[k]]), path(k, f))
}
# The results of the plain names and of the names in `ks`; `made`: a file or a folder. The order of the lines (in a plot, of
# the points) follows the IDs, so the lines are sorted before they are compared.
read_all <- function(f) if (dir.exists(f)) unlist(lapply(list.files(f), function(x) paste(x, lines_of(file.path(f, x)), sep = "\t"))) else lines_of(f)
older <- function(name, args, made, ks = "num", lines = read_all) {
  for (k in c("plain", ks)) { if (!grepl(".", made, fixed = TRUE)) dir.create(path(k, "_", made)); run(name, args(k)) }
  for (k in ks) {
    got <- lines(path(k, "_", made))
    expect(length(got) && identical(sort(got), sort(swap(lines(path("plain_", made)), ids[[k]]))), paste0("7: ", name, " must give the numbers of the plain names with IDs like ", ids[[k]][1], " and ", ids[[k]][10]))
  }
}
drawn <- function(what) function(f) grep(what, read_all(f), value = TRUE)      # points and words of a plot
size <- c("-x", "8", "-y", "8")
by_group <- function(k) c("-m", path(k, ".txt"), "-g", "condition", "-c", "condition_color")
older("NMDS.R", function(k) c("-i", path(k, "_bray.tsv"), by_group(k), "-o", path(k, "_nmds.svg"), size), "nmds.svg",
      lines = function(f) sub("cx='.*' cy='.*' r=", "", drawn("<circle")(f)))      # NMDS starts at random: the points and their colors, not their places
older("PCoA.R", function(k) c("-i", path(k, "_bray.tsv"), by_group(k), "-o", path(k, "_pcoa.svg"), size), "pcoa.svg", ks = c("num", "zeros"), lines = drawn("<circle|<text"))
for (f in c("num_nmds.svg", "num_pcoa.svg")) for (i in ids_num) expect(any(grepl(paste0(">", i, "</text>"), lines_of(path(f, "withnames.svg")), fixed = TRUE)), paste("7: the plot with names shows sample", i, "in", f))
older("adonis_anosim_betadisper.R", function(k) c("-i", path(k, "_bray.tsv"), "-m", path(k, ".txt"), "-g", "condition", "-c", "_color", "-t", "adonis", "-o", path(k, "_adonis.txt"), size), "adonis.txt", ks = c("num", "signs"),
      lines = function(f) sub("\t[^\t]*$", "", lines_of(f)))                          # without the p-value of the random permutations
older("Dunn.R", function(k) c("-i", path(k, "_bray.tsv"), "-m", path(k, ".txt"), "-c", "condition", "-o", path(k, "_dunn.txt")), "dunn.txt", ks = c("num", "text"))
older("friedman.R", function(k) c("-i", path(k, "_bray.tsv"), "-m", path(k, ".txt"), "-c", "condition", "-s", "subject_ID", "-o", path(k, "_friedman.txt")), "friedman.txt", ks = c("num", "text"))
parts <- function(k) c("-i", path(k, "_bray.tsv"), "-r", path(k, "_bray.tsv"), "-n", path(k, "_PhILR.tsv"), "-d", "bray", "-m", path(k, ".txt"), "-c", "condition")
older("betapart_pairwise_write.R", function(k) c(parts(k), "-o", path(k, "_pairwise")), "pairwise", ks = c("num", "x"))
older("betapart_subjectlevel.R", function(k) c(parts(k), "-p", "subject_ID", "-o", path(k, "_subjects")), "subjects", ks = c("num", "x"),
      lines = function(f) sub("^[^\t]*\t", "", drawn("<circle|n =|P-value")(f)))        # the IDs decide which group of a pair comes first
older("separate_bioms.R", function(k) c("-i", path(k, ".tsv"), "-m", path(k, ".txt"), "-g", "condition", "-o", path(k, "_groups")), "groups", ks = c("num", "count"))
f <- path("num_groups/condition+A.tsv"); writeLines(sub("^1[.]8\t", "1.20\t", lines_of(f)), f)         # 1.2 and 1.20 in one group
older("betapart_per_id.R", function(k) c("-i", path(k, "_groups/condition+A.tsv"), "-z", path(k, "_ingroup.txt"), "-o", path(k, "_perm.txt"), "-r", "3", "-p", "5", "-d", "bray"), "ingroup.txt")
# the plot of such permutations has the groups in one panel: its title names the distance and the column of the groups
dir.create(path("permutations")); for (g in c("A", "B", "C")) expect(file.copy(path("plain_perm.txt"), path("permutations/condition+", g, "–permutations.txt")))
for (d in c("bray", "jaccard")) {
  run("betapart_plot_permutation.R", c("-i", path("permutations/"), "-m", path("plain.txt"), "-b", "plain", "-c", "_color", "-d", d, "-o", path("breakdown.svg"), size))
  title <- grep("Breakdown", lines_of(path("breakdown.svg")), value = TRUE); want <- paste(c(bray = "Bray-Curtis", jaccard = "Jaccard")[[d]], "Breakdown for condition")
  expect(length(title) == 1 && grepl(paste0(">", want, "<"), title, fixed = TRUE), paste0("7: the title of the breakdown plot must be '", want, "': ", paste(title, collapse = " | ")))
}
for (k in c("plain", "num", "named")) biomformat::write_biom(biomformat::make_biom(`colnames<-`(counts, if (k == "plain") plain_ids else ids_num)), path(k, ".biom"))
older("make_core.R", function(k) c("-i", path(k, ".biom"), "-m", path(k, ".txt"), "-c", "condition", "-t", "0.6", "-o", paste0(path(k, "_core"), "/")), "core", ks = c("num", "named"))

# ---- 8. filter_biom.R, which writes the table of every target, says what it cannot read and which samples it leaves out ----
filter_biom <- function(table, map, must_work = TRUE) {
  unlink(path("filtered.tsv"))
  r <- run("filter_biom.R", c("-i", path(table, "_full.tsv"), "-o", path("filtered.tsv"), "-m", path(map, ".txt")), must_work)
  r$said <- grep("^(Error|NOTE)", c(r$stdout, r$stderr), value = TRUE)
  r
}
says <- function(r, ...) all(vapply(c(...), grepl, TRUE, x = paste(r$said, collapse = " "), fixed = TRUE))
got <- function(r) paste0("; got: ", paste(tail(c(r$stdout, r$stderr), 6), collapse = " | "))
r <- filter_biom("plain", "plain")
expect(!length(r$said) && identical(lines_of(path("filtered.tsv")), lines_of(path("plain.tsv"))), paste0("8: nothing to say about the plain files", got(r)))
# a feature without a name, or called NA, which R takes for a missing one: many targets could not find it again
for (x in c("", "NA")) {
  writeLines(sub("^feature07\t", paste0(x, "\t"), lines_of(path("plain_full.tsv"))), path("nameless_full.tsv")); r <- filter_biom("nameless", "plain", must_work = FALSE)
  expect(r$status != 0 && says(r, "A feature of the table has no name, or is called NA. Give it a name in the biom file, such as Unassigned.") && !file.exists(path("filtered.tsv")), paste0("8: a feature called '", x, "' must stop the job", got(r)))
}
# a sample with two rows in the mapping file; the rows of samples that the table does not have do not count
write_map(rbind(map0, map0[3, ]), path("twice.txt")); other <- map0[c(3, 3), ]; other[[1]] <- "S99"; write_map(rbind(map0, other), path("twice_other.txt"))
r <- filter_biom("plain", "twice", must_work = FALSE)
expect(r$status != 0 && says(r, "Samples with more than one row in the mapping file: S03. Keep one row for each sample."), paste0("8: a sample with two rows must stop the job", got(r)))
expect(says(r, conditionMessage(tryCatch(mu$one_row_each("S03", c("S03", "S03")), error = identity))), "8: in the words of the models")
write_map(rbind(map0, map0), path("twice_all.txt")); r <- filter_biom("plain", "twice_all", must_work = FALSE)
expect(r$status != 0 && says(r, "S04, S05 and 19 more. Keep one row", conditionMessage(tryCatch(mu$one_row_each(plain_ids, rep(plain_ids, 2)), error = identity))), paste0("8: both name five samples and say how many more there are", got(r)))
r <- filter_biom("plain", "twice_other"); expect(identical(lines_of(path("filtered.tsv")), lines_of(path("plain.tsv"))), "8: two rows of a sample that is not in the table change nothing")
# a space before or after a sample ID in the mapping file: this script reads the ID without it, but most others do not, and would lose the sample
x <- map0; x[[1]][c(3, 7)] <- c("S03 ", " S07"); write_map(x, path("spaced.txt")); r <- filter_biom("plain", "spaced", must_work = FALSE)
expect(r$status != 0 && says(r, "Sample IDs with a space before or after them in the mapping file: \"S03 \", \" S07\". Delete these spaces.") && !file.exists(path("filtered.tsv")), paste0("8: a space around a sample ID must stop the job", got(r)))
x <- map0; x[[1]] <- paste0(x[[1]], " "); write_map(x, path("spaced_all.txt")); r <- filter_biom("plain", "spaced_all", must_work = FALSE)
expect(r$status != 0 && says(r, "\"S05 \" and 19 more. Delete these spaces."), paste0("8: and so it is for more than five of them", got(r)))
x <- map0; x[[1]][3] <- "S03 "; write_map(rbind(x, x[3, ]), path("spaced_twice.txt")); r <- filter_biom("plain", "spaced_twice", must_work = FALSE)
expect(r$status != 0 && says(r, "in the mapping file: \"S03 \". Delete"), paste0("8: a sample with two such rows is named once", got(r)))
other <- map0[1, ]; other[[1]] <- "S99 "; write_map(rbind(map0, other), path("spaced_other.txt"))
r <- filter_biom("plain", "spaced_other"); expect(!length(r$said) && identical(lines_of(path("filtered.tsv")), lines_of(path("plain.tsv"))), paste0("8: around the ID of a sample that is not in the table it changes nothing", got(r)))
# double quotes in sample IDs, as Excel writes them: the table would have them in another form than the mapping file, so many targets would lose the samples.
# Two of them, as a header with only one such ID cannot be read at all
ids <- replace(plain_ids, c(3, 7), c("S03 6\" x", "S07 6\" x")); x <- counts; write_table(x, path("quoted_full.tsv")); l <- lines_of(path("quoted_full.tsv")); writeLines(c(l[1], paste(c("#OTU ID", ids), collapse = "\t"), l[-(1:2)]), path("quoted_full.tsv"))
x <- map0; x[[1]][c(3, 7)] <- c("\"S03 6\"\" x\"", "\"S07 6\"\" x\""); write_map(x, path("quoted.txt")); r <- filter_biom("quoted", "quoted", must_work = FALSE)
expect(r$status != 0 && says(r, "Sample IDs with a double quote: S03 6\" x, S07 6\" x. Take the double quotes out in the biom file and in the mapping file.") && !file.exists(path("filtered.tsv")), paste0("8: double quotes in sample IDs must stop the job", got(r)))
r <- filter_biom("quoted", "plain"); expect(says(r, "NOTE: 2 sample(s) of the table are not in the mapping file", ": S03 6\" x, S07 6\" x"), paste0("8: when only the biom file has them, these samples are left out", got(r)))
x <- map0[1, ]; x[[1]] <- "\"S99 6\"\" x\""; write_map(rbind(map0, x), path("quoted_other.txt"))
r <- filter_biom("plain", "quoted_other"); expect(!length(r$said) && identical(lines_of(path("filtered.tsv")), lines_of(path("plain.tsv"))), paste0("8: in the ID of a sample that is not in the table it changes nothing", got(r)))
# an accent in a sample ID of a text file from Excel (Windows-1252, or Mac OS Roman on a Mac): other bytes than in the table, so the sample would be left out
write_ids <- function(ids, enc, file, twice = FALSE) {
  m <- map0; m[[1]] <- ids; if (twice) m <- rbind(m, m[3, ])
  writeLines(iconv(c(paste(names(m), collapse = "\t"), do.call(paste, c(unname(m), sep = "\t"))), "UTF-8", enc), path(file, ".txt"), useBytes = TRUE)
}
ids <- replace(plain_ids, 3, "S\u00fc03"); x <- counts; colnames(x) <- paste0("s", 1:24); write_table(x, path("accent_full.tsv"))
l <- lines_of(path("accent_full.tsv")); writeLines(c(l[1], paste(c("#OTU ID", ids), collapse = "\t"), l[-(1:2)]), path("accent_full.tsv"), useBytes = TRUE)
for (enc in c("CP1252", "MACINTOSH")) for (twice in c(FALSE, TRUE)) {
  write_ids(ids, enc, "accent", twice); r <- filter_biom("accent", "accent", must_work = FALSE)
  expect(r$status != 0 && says(r, "Sample IDs in the mapping file with letters that are not in UTF-8: S", "03. Save the file as UTF-8 in a text editor.") && !says(r, ", S") && !file.exists(path("filtered.tsv")), paste0("8: such an ID must stop the job, which names the sample once", got(r)))
}
text <- iconv(paste0(lines_of(path("plain.txt")), "\n", collapse = ""), "UTF-8", "UTF-16LE", toRaw = TRUE)[[1]] # Excel's "Unicode Text" has two bytes for each letter, so no sample would be found
for (mark in list(as.raw(c(0xff, 0xfe)), raw())) {
  writeBin(c(mark, text), path("utf16.txt")); r <- filter_biom("plain", "utf16", must_work = FALSE)
  expect(r$status != 0 && says(r, "is not in UTF-8 (Excel's \"Unicode Text\" is UTF-16). Save the file as UTF-8 in a text editor.") && !file.exists(path("filtered.tsv")), paste0("8: a file in UTF-16 must stop the job", got(r)))
}
write_ids(ids, "UTF-8", "accent"); r <- filter_biom("accent", "accent")
expect(!length(r$said) && identical(lines_of(path("filtered.tsv"))[-1], lines_of(path("plain.tsv"))[-1]), paste0("8: in UTF-8 it is an ID like any other", got(r)))
m <- map0; m[["who"]] <- "J\u00f6rg"; writeLines(iconv(c(paste(names(m), collapse = "\t"), do.call(paste, c(unname(m), sep = "\t")), "S\u00fc99"), "UTF-8", "latin1"), path("accent_other.txt"), useBytes = TRUE)
x <- counts; colnames(x)[3] <- "blank"; write_table(x, path("blank_full.tsv")); r <- filter_biom("blank", "accent_other"); expect(says(r, "NOTE: 1 sample(s) of the table are not in the mapping file", ": blank"), paste0("8: nor does such a file stop the job for a sample without an accent", got(r)))
r <- filter_biom("plain", "accent_other"); expect(!length(r$said) && identical(lines_of(path("filtered.tsv")), lines_of(path("plain.tsv"))), paste0("8: accents in other cells, or in the ID of a sample that is not in the table, change nothing", got(r)))
# a name that begins with a " and does not end with one: the reader takes what follows, also the next lines, as a part of the name
for (i in list(1, 4, 40, c(4, 20))) {
  x <- counts; rownames(x)[i] <- paste0("\"", rownames(x)[i]); write_table(x, path("lone_full.tsv")); r <- filter_biom("lone", "plain", must_work = FALSE)
  expect(r$status != 0 && says(r, "Only", "of the 40 features", paste0(": \"", rownames(counts)[i[1]], ".")) && !file.exists(path("filtered.tsv")), paste0("8: a lone \" before the name of feature ", i[1], " must stop the job, which names the feature", got(r)))
}
x <- counts; colnames(x)[3] <- "S03\""; write_table(x, path("lone_full.tsv")); r <- filter_biom("lone", "plain", must_work = FALSE)
expect(r$status != 0 && says(r, "Only 0 of the 40 features", "double quote in the names of the samples"), paste0("8: and so must one in a sample ID", got(r)))
x <- counts; rownames(x)[4] <- paste0("\"", rownames(x)[4], "\""); write_table(x, path("pair_full.tsv")); r <- filter_biom("pair", "plain")
expect(!length(r$said) && identical(lines_of(path("filtered.tsv")), lines_of(path("plain.tsv"))), paste0("8: a name in a pair of quotes is read without them", got(r)))
# samples that the mapping file does not have, and samples without reads
write_map(map0[-(1:2), ], path("less.txt")); write_map(map0[-(1:12), ], path("half.txt"))
r <- filter_biom("plain", "less"); expect(says(r, "NOTE: 2 sample(s)", ": S01, S02"), paste0("8: the samples that are left out are named", got(r)))
r <- filter_biom("plain", "half"); expect(says(r, "NOTE: 12 sample(s)", paste(plain_ids[1:10], collapse = ", ")) && !says(r, plain_ids[11]), paste0("8: at most 10 of them", got(r)))
x <- counts; x[, 5] <- 0; write_table(x, path("empty_full.tsv"))
r <- filter_biom("empty", "plain"); expect(says(r, "NOTE: 1 sample(s) have no reads: S05.", "`breakdown`", "`diff`"), paste0("8: a sample without reads is named, with the targets that stop on it", got(r)))
expect(all(read.delim(path("filtered.tsv"), check.names = FALSE)$S05 == 0), "8: and it stays in the table")

unlink(tmp, recursive = TRUE)
