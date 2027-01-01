# Task 3: source tracking. Design checks (Review Focus 5), FEAST, SourceTracker2 (only when `sourcetracker2` is on
# PATH), the summary tables, plots and comparison, and the rules (only with snakemake).
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))

tsv <- file.path(root, "tests", "data", "test.tsv")
map <- file.path(root, "tests", "data", "test.txt")
sc  <- function(f) file.path(root, "workflow", "scripts", f)
tmp <- tempfile("srctrack"); dir.create(tmp)
p   <- function(...) file.path(tmp, paste0(...))
envs <- c("plaque", "saliva", "tongue")
srcs <- c(envs, "Unknown")
caveat <- "# Shared ASVs indicate similarity to a source, not transmission."
fixture <- read.delim(map, check.names = FALSE, colClasses = "character")
read_tab <- function(f) read.delim(f, check.names = FALSE, stringsAsFactors = FALSE)
errtext <- function(r) paste(c(r$stdout, r$stderr), collapse = " ")

design <- function(out, map_file = map, id = "", ss = "SourceSink", env = "Env", table = tsv, compare_by = "")
  run_script(sc("source_tracking_design.R"), c("-i", shQuote(table), "-m", shQuote(map_file), "-s", shQuote(ss),
                                               "-e", shQuote(env), "-d", shQuote(id), if (nzchar(compare_by)) c("-c", shQuote(compare_by)), "-o", shQuote(out)))
feast <- function(des, analysis, run, out, iters = 100, table = tsv)
  run_script(sc("source_tracking_feast.R"), c("-i", shQuote(table), "-g", shQuote(des), "-a", analysis, "-n", run,
                                              "-t", iters, "-o", shQuote(out)))
summarise_runs <- function(engine, des, runs, prefix, compare_by = "", depth = 0, map_file = map) {
  o <- list(p = p(prefix, "_proportions.tsv"), l = p(prefix, "_loo.tsv"), s = p(prefix, "_summary.txt"),
            b = p(prefix, "_stacked.svg"), t = p(prefix, "_heatmap.svg"), k = p(prefix, "_by.tsv"))
  r <- run_script(sc("source_tracking_summary.R"),
                  c("-e", engine, "-g", shQuote(des), "-m", shQuote(map_file), "-c", shQuote(compare_by), "-r", depth,
                    "-p", shQuote(o$p), "-l", shQuote(o$l), "-s", shQuote(o$s), "-b", shQuote(o$b), "-t", shQuote(o$t),
                    if (nzchar(compare_by)) c("-k", shQuote(o$k)), "-x", "8", "-y", "6", shQuote(runs)))
  c(r, o)
}
with_mapping <- function(edit, name) {   # a copy of the fixture mapping with one edit, for the failure cases
  m <- edit(fixture); f <- p(name, ".txt")
  write.table(m, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"); f
}

# Shape checks shared by both engines (proportions sum to 1, Unknown column, LOO one row per source env, caveat, plots)
check_outputs <- function(r, label) {
  expect(r$status == 0, paste(label, "summary failed:", errtext(r)))
  prop <- read_tab(r$p)
  expect(nrow(prop) == 30 && setequal(prop$sample, fixture$`#SampleID`[fixture$SourceSink == "sink"]), paste(label, ": one row per sink"))
  expect(all(c(srcs, paste0(srcs, "_sd")) %in% names(prop)), paste(label, ": source, Unknown and _sd columns expected"))
  expect(all(abs(rowSums(prop[, srcs]) - 1) < 1e-6), paste(label, ": proportions must sum to 1 per sink"))
  loo <- read_tab(r$l)
  expect(nrow(loo) == 3 && setequal(loo$env, envs), paste(label, ": the LOO table needs one row per source env"))
  expect(all(c("n", "own_mean", "own_sd", "n_assigned_back", srcs) %in% names(loo)), paste(label, ": LOO columns"))
  expect(identical(readLines(r$s, n = 1), caveat), paste(label, ": the summary must start with the caveat line"))
  expect(file.exists(r$b) && file.size(r$b) > 1000 && file.exists(r$t) && file.size(r$t) > 1000, paste(label, ": plots not written"))
  list(prop = prop, loo = loo)
}

# ---- 1. design: one row per source/sink sample, id "all" without id_column ----------------------------------------
des_all <- p("design_all.tsv")
r <- design(des_all)
expect(r$status == 0, paste("design failed:", errtext(r)))
d <- read_tab(des_all)
expect(identical(names(d), c("#SampleID", "SourceSink", "Env", "id", "depth")), "design columns")
expect(sum(d$SourceSink == "sink") == 30 && sum(d$SourceSink == "source") == 30, "30 sinks and 30 sources")
expect(all(d$id == "all"), "without id_column every sample is in group 'all'")
des_id <- p("design_id.tsv")
r <- design(des_id, id = "st_id")
expect(r$status == 0, paste("design with id_column failed:", errtext(r)))
expect(all(read_tab(des_id)$id %in% sprintf("st%02d", 1:10)), "design id must be the st_id value")

# ---- 2. Review Focus 5: orphan sink, single-sample env, missing columns stop with clear messages ----------------
sink1 <- fixture$`#SampleID`[fixture$SourceSink == "sink"][1]
orphan <- with_mapping(function(m) { m$st_id[m$`#SampleID` == sink1] <- "st99"; m }, "orphan")
r <- design(p("x.tsv"), orphan, id = "st_id")
expect(r$status != 0, "an orphan sink must stop the run")
expect(any(grepl("no sources for sink", r$stderr)) && any(grepl(sink1, r$stderr)), paste("orphan message:", errtext(r)))
expect(!file.exists(p("x.tsv")), "no design on error")

nosid <- with_mapping(function(m) { m$st_id[m$`#SampleID` == sink1] <- NA; m }, "nosid")
r <- design(p("x.tsv"), nosid, id = "st_id")
expect(r$status != 0 && any(grepl("no sources for sink", r$stderr)), paste("a sink with no id must stop:", errtext(r)))

src1 <- fixture$`#SampleID`[fixture$SourceSink == "source"][1]
single <- with_mapping(function(m) { m$Env[m$`#SampleID` == src1] <- "gut"; m }, "single")
r <- design(p("x.tsv"), single)
expect(r$status != 0, "a source env with a single sample must stop the run")
expect(any(grepl("'gut' has only 1 sample", r$stderr)) && any(grepl("env_column", r$stderr)), paste("single-env message:", errtext(r)))

# Cells holding only spaces count as missing. The design must have no empty field: the SourceTracker2 wrapper reads it
# with bash, where tab is IFS whitespace, so an empty field would shift the fields after it.
src2 <- fixture$`#SampleID`[fixture$SourceSink == "source"][2]
blank <- with_mapping(function(m) { m$Env[m$`#SampleID` == sink1] <- " "; m$st_id[m$`#SampleID` == src2] <- "  "; m }, "blank")
r <- design(p("design_blank.tsv"), blank, id = "st_id")
expect(r$status == 0, paste("design with space-only cells failed:", errtext(r)))
l <- readLines(p("design_blank.tsv"))
expect(!any(grepl("\t\t|\t$", l)), paste("the design must have no empty field:", paste(grep("\t\t|\t$", l, value = TRUE), collapse = " | ")))
r <- design(p("x.tsv"), with_mapping(function(m) { m$Env[m$`#SampleID` == src1] <- " "; m }, "blank_env"))
expect(r$status != 0 && any(grepl("no value in column 'Env'", r$stderr)), paste("a source with a space-only Env must stop:", errtext(r)))

r <- design(p("x.tsv"), ss = "not_a_col")
expect(r$status != 0 && any(grepl("not_a_col", r$stderr)) && any(grepl("source_tracking: sourcesink_column", r$stderr)),
       paste("missing sourcesink column message:", errtext(r)))
r <- design(p("x.tsv"), id = "not_an_id")
expect(r$status != 0 && any(grepl("not_an_id", r$stderr)) && any(grepl("source_tracking: id_column", r$stderr)),
       paste("missing id column message:", errtext(r)))

# compare_by is for the summary, which comes after hours of engine runs. So the design checks it as well: the column must be
# there and give the sinks at least 2 groups. A column of measurements gets a warning. The design itself stays the same.
has <- function(lines, text) grepl(text, paste(lines, collapse = " "), fixed = TRUE)
r <- design(p("x.tsv"), compare_by = "conditon")
expect(r$status != 0 && has(r$stderr, "Column 'conditon' is not in the mapping file (config key source_tracking: compare_by)."),
       paste("a misspelt compare_by must stop the design:", errtext(r)))
r <- design(p("x.tsv"), compare_by = "SourceSink")   # every sink has the value sink
expect(r$status != 0 && has(r$stderr, "Column 'SourceSink' (config key source_tracking: compare_by) has fewer than 2 groups among the sinks."),
       paste("one group among the sinks must stop the design:", errtext(r)))
expect(!file.exists(p("x.tsv")), "no design on error")
measured <- "WARNING: Column 'age' (config key source_tracking: compare_by) has 16 different values among 29 sinks"
r <- design(p("design_age.tsv"), compare_by = "age")
expect(r$status == 0 && has(r$stdout, measured), paste("a column of measurements must give a warning:", errtext(r)))
r <- design(p("design_condition.tsv"), compare_by = "condition")
expect(r$status == 0 && !has(r$stdout, "WARNING"), paste("a column of groups must give no warning:", errtext(r)))
for (f in c("design_age.tsv", "design_condition.tsv")) expect(identical(readLines(p(f)), readLines(des_all)), "compare_by must not change the design")

# ---- 3. FEAST, every sink against all sources: shape and sanity ---------------------------------------------------
fs1 <- p("feast_sink_1.tsv"); fl1 <- p("feast_loo_1.tsv")
for (a in list(c("sink", fs1), c("loo", fl1))) {
  r <- feast(des_all, a[1], 1, a[2])
  expect(r$status == 0, paste("FEAST", a[1], "failed:", errtext(r)))
  expect(!any(grepl("WARNING", r$stdout)), paste("no COVERAGE warning on the fixture (lowest depth 8965 reads):", errtext(r)))
}
raw <- read_tab(fs1)
expect(identical(names(raw), c("analysis", "run", "sample", "source", "proportion")), "raw run columns")
expect(all(raw$analysis == "sink") && all(raw$run == 1), "raw run labels")
res <- check_outputs(summarise_runs("feast", des_all, c(fs1, fl1), "feast_all", compare_by = "condition"), "FEAST")
expect(!any(grepl("WARNING", readLines(p("feast_all_summary.txt")))), "no COVERAGE warning in the summary of the fixture")
expect(mean(res$prop$Unknown) < 0.5, sprintf("FEAST: mean Unknown share %.2f should be below 0.5 (sinks are planted mixtures)", mean(res$prop$Unknown)))
expect(all(res$loo$n_assigned_back > res$loo$n / 2), "FEAST LOO: each env should get most of its own samples assigned back")
expect(all(res$loo$own_mean > 0.5), "FEAST LOO: own-env share should dominate")
# n_assigned_back asks whether the sources are distinct: the own environment must be the largest share among the source
# environments, while Unknown has its own column. Shrinking every known share 0.3-fold (the rest to Unknown) keeps it.
x <- read_tab(fl1); k <- x$source != "Unknown"
x$proportion[k] <- x$proportion[k] * 0.3
x$proportion[!k] <- 1 - tapply(x$proportion[k], x$sample[k], sum)[x$sample[!k]]
write.table(x, p("feast_loo_shrunk.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
r <- summarise_runs("feast", des_all, c(fs1, p("feast_loo_shrunk.tsv")), "shrunk")
expect(r$status == 0, paste("summary of the shrunk LOO run failed:", errtext(r)))
shrunk <- read_tab(r$l)
expect(all(shrunk$Unknown > 0.5) && identical(shrunk$n_assigned_back, res$loo$n_assigned_back),
       paste("n_assigned_back must not count Unknown as an environment:", paste(shrunk$n_assigned_back, collapse = "/")))
by <- read_tab(p("feast_all_by.tsv"))
expect(setequal(by$source, srcs) && all(by$test == "Kruskal-Wallis"), "compare_by condition: one Kruskal-Wallis row per source")
expect(all(by$p.adj >= 0 & by$p.adj <= 1) && all(by$p.adj >= by$p.value - 1e-12), "BH-adjusted p-values in [0, 1]")
expect(all(c("median_A", "median_B", "median_C") %in% names(by)), "group medians in the comparison table")

r <- summarise_runs("feast", des_all, c(fs1, fl1), "age", compare_by = "age")
expect(r$status == 0 && has(readLines(r$s), measured), paste("the summary must warn about a column of measurements:", errtext(r)))
expect(!has(readLines(p("feast_all_summary.txt")), "WARNING: Column"), "no such warning for condition")
# The settings runs: 1 and rarefaction_depth: 0 are allowed. The summary must say what they mean.
expect(has(readLines(r$s), "# 1 run (seed 1): there is no SD over runs, so the sd columns are NA."), paste("one run:", paste(head(readLines(r$s), 6), collapse = " | ")))
r <- summarise_runs("sourcetracker2", des_all, c(fs1, fl1), "depth0", depth = 0)
expect(r$status == 0 && has(readLines(r$s), "# SourceTracker2 used all reads of each sink and of each collapsed source environment (rarefaction_depth: 0)") &&
       !has(readLines(r$s), "rarefied"), paste("no rarefaction:", paste(head(readLines(r$s), 6), collapse = " | ")))
r <- summarise_runs("sourcetracker2", des_all, c(fs1, fl1), "depth500", depth = 500)
expect(r$status == 0 && has(readLines(r$s), "rarefied each sink and each collapsed source environment to 500 reads (rarefaction_depth)"), "the depth of the rarefaction")
# An environment in two lines and with a double quote in its name, as Excel writes it. The design and the runs have it in one line, with the double quote as
# it is, so the next script must read it so.
# The runs of FEAST above get the new name here; it is the first of the three, as plaque is
named <- function(l) gsub("\tplaque\\b", "\t6\" pocket", l); excel <- p("excel.txt"); writeLines(gsub("\tplaque\\b", "\t\"6\"\"\npocket\"", readLines(map)), excel)
r <- design(p("design_excel.tsv"), excel); expect(r$status == 0 && identical(readLines(p("design_excel.tsv")), named(readLines(des_all))), paste("design with a double quote in an environment:", errtext(r)))
for (f in c(fs1, fl1)) writeLines(named(readLines(f)), sub("feast", "excel", f, fixed = TRUE))
r <- summarise_runs("feast", p("design_excel.tsv"), sub("feast", "excel", c(fs1, fl1), fixed = TRUE), "excel", map_file = excel)
expect(r$status == 0, paste("summary with a double quote in an environment failed:", errtext(r)))
expect(identical(readLines(r$p), gsub("plaque", "6\" pocket", readLines(p("feast_all_proportions.tsv")), fixed = TRUE)) && identical(readLines(r$l), gsub("plaque", "6\" pocket", readLines(p("feast_all_loo.tsv")), fixed = TRUE)),
       "the summary must give the shares of plaque under the new name")
# A text file from Excel on Windows (Windows-1252) gives what the same file in UTF-8 gives, also with an accent in a column that no setting names, and the log says how it was read
rows <- sub("$", "\tCrohn\u2019s disease", sub("\tplaque\\b", "\tl\u00e8vre", readLines(map)))
for (enc in c("UTF-8", "CP1252")) {
  writeLines(iconv(rows, "UTF-8", enc), p(enc, ".txt"), useBytes = TRUE); r <- design(p(enc, ".tsv"), p(enc, ".txt"))
  expect(r$status == 0 && sum(grepl("^NOTE: .* is not in UTF-8, so it was read as Windows-1252", r$stderr)) == (enc == "CP1252"), paste("design from a file in", enc, ":", errtext(r)))
}
expect(identical(readLines(p("CP1252.tsv")), readLines(p("UTF-8.tsv"))) && any(grepl("l\u00e8vre", readLines(p("UTF-8.tsv"), encoding = "UTF-8"), fixed = TRUE)), "design from a file in Windows-1252")
# So it is in every column: a tab would give the design a cell too many, and a line end in a group of compare_by would cut the header of its table
st <- new.env(); for (f in c("model_utils.R", "source_tracking_utils.R")) sys.source(sc(f), envir = st); writeLines(c("#SampleID\tEnv\tcondition", "S01\t\"6\"\"\tpocket\"\t\"B\nx\""), p("cells.txt"))
expect(identical(unlist(st$read_map(p("cells.txt")), use.names = FALSE), c("S01", "6\" pocket", "B x")), "read_map() must give each value in one line and without tabs")

# ---- 4. FEAST with id_column: two runs give _sd values; a run is reproducible with its seed -------------------------
# The leave-one-out check ignores id (it pools all sources), so LOO run 1 from section 3 is reused here
runs_id <- c(p("feast_sink_1_id.tsv"), p("feast_sink_2_id.tsv"), fl1, p("feast_loo_2.tsv"))
for (x in list(c("sink", 1, runs_id[1]), c("sink", 2, runs_id[2]), c("loo", 2, runs_id[4]))) {
  r <- feast(des_id, x[1], x[2], x[3])
  expect(r$status == 0, paste("FEAST id", x[1], x[2], "failed:", errtext(r)))
}
r <- feast(des_id, "sink", 1, p("again.tsv"))
expect(r$status == 0 && identical(readLines(p("again.tsv")), readLines(runs_id[1])), "FEAST run 1 must be reproducible")
res <- check_outputs(summarise_runs("feast", des_id, runs_id, "feast_id", compare_by = "smoking"), "FEAST id_column")
expect(all(!is.na(res$prop$Unknown_sd)) && any(res$prop$Unknown_sd > 0), "two runs must give SD values")
expect(all(!is.na(res$loo$own_sd)), "two LOO runs must give an SD")
expect(has(readLines(p("feast_id_summary.txt")), "# 2 runs (seeds 1, 2): values are means over runs, with the SD over runs."), "two runs in the summary")
by <- read_tab(p("feast_id_by.tsv"))
expect(all(by$test == "Wilcoxon rank-sum") && nrow(by) == 4, "compare_by smoking: one Wilcoxon row per source")

r <- summarise_runs("feast", des_all, c(fs1, fl1), "bad", compare_by = "not_a_col")
expect(r$status != 0 && any(grepl("not_a_col", r$stderr)) && any(grepl("source_tracking: compare_by", r$stderr)),
       paste("missing compare_by column message:", errtext(r)))

# Engine output whose shares do not sum to 1 (e.g. SourceTracker2 run with --delay 1 takes no draw) must not be summarised
x <- read_tab(fs1); x$proportion[1] <- x$proportion[1] + 0.1
write.table(x, p("feast_sink_bad.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
r <- summarise_runs("feast", des_all, c(p("feast_sink_bad.tsv"), fl1), "bad_sum")
expect(r$status != 0 && any(grepl("do not sum to 1", r$stderr)) && any(grepl(x$sample[1], r$stderr)),
       paste("shares that do not sum to 1 must stop:", errtext(r)))

# ---- 5. FEAST needs at least 2 source samples per sink --------------------------------------------------------------
# With 1, FEAST seeds its Unknown profile only from the taxa that sample lacks, so it gives nearly all of the sink to it:
# with st03 reduced to its plaque source, its sinks got plaque 0.99 / 0.99 / 0.81 against planted weights 0.42 / 0.33 /
# 0.39. FEAST must stop and name the sinks; with 2 source samples it runs and Unknown takes up the missing tongue share.
st03_sinks <- fixture$`#SampleID`[fixture$SourceSink == "sink" & fixture$st_id == "st03"]
move_st03 <- function(envs_moved, name) with_mapping(function(m) {
  m$st_id[m$SourceSink == "source" & m$st_id == "st03" & m$Env %in% envs_moved] <- "st04"; m }, name)
des_one <- p("design_one.tsv")
r <- design(des_one, move_st03(c("saliva", "tongue"), "one_source"), id = "st_id")
expect(r$status == 0, paste("design with one source sample for st03 failed:", errtext(r)))
r <- feast(des_one, "sink", 1, p("feast_one.tsv"))
expect(r$status != 0 && !file.exists(p("feast_one.tsv")), "FEAST must stop when a sink has a single source sample")
expect(any(grepl("at least 2 source samples", r$stderr)) && all(vapply(st03_sinks, function(s) any(grepl(s, r$stderr)), TRUE)) &&
       any(grepl("source_tracking: id_column", r$stderr)), paste("the single-source message must name the sinks:", errtext(r)))
des_two <- p("design_two.tsv")
r <- design(des_two, move_st03("tongue", "two_sources"), id = "st_id")
expect(r$status == 0, paste("design with two source samples for st03 failed:", errtext(r)))
r <- feast(des_two, "sink", 1, p("feast_two.tsv"))
expect(r$status == 0, paste("FEAST with 2 source samples per sink must run:", errtext(r)))
x <- read_tab(p("feast_two.tsv"))
u <- x$proportion[x$sample %in% st03_sinks & x$source == "Unknown"]
expect(length(u) == 3 && mean(u) > 0.3, sprintf("with 2 source samples Unknown must be estimated (planted tongue 0.50 / 0.28 / 0.36): %s",
                                                paste(round(u, 3), collapse = " / ")))
# The leave-one-out check classifies each source sample against the others: with 2 source samples that is 1
pair <- with_mapping(function(m) {
  keep <- m$`#SampleID`[m$SourceSink == "source" & m$Env == "plaque"][1:2]
  m$SourceSink[m$SourceSink == "source" & !m$`#SampleID` %in% keep] <- "none"; m }, "pair")
des_pair <- p("design_pair.tsv")
r <- design(des_pair, pair)
expect(r$status == 0, paste("design with 2 source samples failed:", errtext(r)))
r <- feast(des_pair, "loo", 1, p("feast_pair.tsv"))
expect(r$status != 0 && any(grepl("at least 2 source samples", r$stderr)) && !file.exists(p("feast_pair.tsv")),
       paste("FEAST leave-one-out with 2 source samples must stop:", errtext(r)))

# ---- 6. One shallow sample sets FEAST's COVERAGE for every sample: the log, summary and plots must warn -------------
# FEAST rarefies every sample to the lowest depth, and its Unknown share shrinks as COVERAGE falls: cutting S01 to 986
# reads took the mean sink Unknown share from 0.24 to 0.04 (EM 1000), and only the COVERAGE number in the summary showed it.
shallow <- p("shallow.tsv")
z <- read.delim(text = readLines(tsv)[-1], check.names = FALSE, quote = "", comment.char = "")
z$S01 <- round(z$S01 / 19)
write.table(z, shallow, sep = "\t", quote = FALSE, row.names = FALSE)
des_shallow <- p("design_shallow.tsv")
r <- design(des_shallow, table = shallow)
expect(r$status == 0, paste("design of the shallow table failed:", errtext(r)))
low_warning <- function(txt) grepl("WARNING: COVERAGE", txt) && grepl("S01 (986 reads)", txt, fixed = TRUE) &&
  grepl("Without them COVERAGE would be 8965 reads", txt, fixed = TRUE)
r <- feast(des_shallow, "sink", 1, p("feast_shallow.tsv"), table = shallow)
expect(r$status == 0 && low_warning(paste(r$stdout, collapse = " ")), paste("the FEAST log must warn about the shallow sample:", errtext(r)))
# The summary reads the depths from the design, so the runs of section 3 (the same samples) are enough here
r <- summarise_runs("feast", des_shallow, c(fs1, fl1), "shallow")
expect(r$status == 0, paste("summary with a shallow sample failed:", errtext(r)))
s <- readLines(r$s)
expect(identical(s[1], caveat) && low_warning(paste(sub("^# ", "", s), collapse = " ")),
       paste("the FEAST summary must warn about the shallow sample:", paste(head(s, 10), collapse = " | ")))
expect(all(vapply(c(r$b, r$t), function(f) any(grepl("WARNING", readLines(f, warn = FALSE))), TRUE)), "the FEAST plots must carry the warning")
r <- summarise_runs("sourcetracker2", des_shallow, c(fs1, fl1), "shallow_st2", depth = 500)
expect(r$status == 0 && !any(grepl("WARNING", readLines(r$s))), "SourceTracker2 rarefies to rarefaction_depth: no COVERAGE warning")

# ---- 7. Names as the files have them ---------------------------------------------------------------------------------
# Sample IDs 1.1 to 6.10 and features 1.1 to 12.10 (as numbers, 1.1 and 1.10 would be the same name), a row of column
# types (QIIME 2's #q2:types), which is no sample, and a tab at the end of every line, which makes a column without a name.
# The results are those of the plain names. FEAST and SourceTracker2 get the samples in the same order, so the random
# numbers are the same too.
odd_name <- function(i) sprintf("%d.%d", (i - 1) %/% 10 + 1, (i - 1) %% 10 + 1)
l <- strsplit(readLines(tsv)[-1], "\t", fixed = TRUE); ids <- l[[1]][-1]; new_id <- setNames(odd_name(seq_along(ids)), ids)
odd_tsv <- p("odd.tsv"); odd_map <- p("odd.txt")
writeLines(vapply(c(list(c("#OTU ID", new_id)), Map(function(x, i) c(odd_name(i), x[-1]), l[-1], seq_along(l[-1]))), paste, "", collapse = "\t"), odd_tsv)
l <- readLines(map); types <- paste(c("#q2:types", rep("categorical", ncol(fixture) - 1)), collapse = "\t")
writeLines(paste0(c(l[1], types, paste0(new_id[sub("\t.*", "", l[-1])], sub("^[^\t]*", "", l[-1]))), "\t"), odd_map)
plain_ids <- function(x) { hit <- match(x, new_id); ifelse(is.na(hit), x, names(new_id)[hit]) }
same_but_ids <- function(odd, plain, column, any_order = FALSE) {   # the same text table once the IDs in `column` are the plain ones again
  a <- read.delim(odd, check.names = FALSE, colClasses = "character"); b <- read.delim(plain, check.names = FALSE, colClasses = "character")
  a[[column]] <- plain_ids(a[[column]])
  if (any_order) { a <- a[do.call(order, a), ]; b <- b[do.call(order, b), ]; rownames(a) <- rownames(b) <- NULL }
  identical(a, b)
}
r <- design(p("design_odd.tsv"), odd_map, table = odd_tsv, compare_by = "condition")
expect(r$status == 0, paste("design with odd names failed:", errtext(r)))
expect(!has(r$stdout, "Left out"), paste("a row of column types is no sample that is left out:", paste(r$stdout, collapse = " ")))
expect(same_but_ids(p("design_odd.tsv"), des_all, "#SampleID"), "odd names: the design of the plain names")
r <- feast(p("design_odd.tsv"), "sink", 1, p("feast_sink_odd.tsv"), table = odd_tsv)
expect(r$status == 0 && same_but_ids(p("feast_sink_odd.tsv"), fs1, "sample"), paste("odd names: the FEAST shares of the plain names:", errtext(r)))
r <- feast(p("design_odd.tsv"), "loo", 1, p("feast_loo_odd.tsv"), table = odd_tsv)
expect(r$status == 0 && same_but_ids(p("feast_loo_odd.tsv"), fl1, "sample"), paste("odd names: the FEAST leave-one-out shares of the plain names:", errtext(r)))
r <- summarise_runs("feast", p("design_odd.tsv"), p(c("feast_sink_odd.tsv", "feast_loo_odd.tsv")), "odd", compare_by = "condition", map_file = odd_map)
expect(r$status == 0 && same_but_ids(r$p, p("feast_all_proportions.tsv"), "sample"), paste("odd names: the proportions of the plain names:", errtext(r)))
for (x in c("_loo.tsv", "_by.tsv", "_summary.txt")) expect(identical(readLines(p("odd", x)), readLines(p("feast_all", x))), paste("odd names: the plain", x))

# ---- 8. SourceTracker2: the same shape checks, only when sourcetracker2 is installed -------------------------------
run_sh <- function(args) {
  out <- tempfile(); err <- tempfile(); on.exit(unlink(c(out, err)))
  status <- system2("bash", c(shQuote(sc("source_tracking_st2.sh")), args), stdout = out, stderr = err)
  list(status = status, stdout = readLines(out, warn = FALSE), stderr = readLines(err, warn = FALSE))
}
st2 <- function(analysis, run, out, depth = 1000, gibbs = "--restarts 2 --burnin 10 --delay 2", table = tsv, des = des_all)
  run_sh(c("-i", shQuote(table), "-g", shQuote(des), "-a", analysis, "-n", run, "-r", depth, "-o", shQuote(out), "-x", shQuote(gibbs)))
if (nzchar(Sys.which("sourcetracker2"))) {
  ss1 <- p("st2_sink_1.tsv"); sl1 <- p("st2_loo_1.tsv")
  for (a in list(c("sink", ss1), c("loo", sl1))) {
    r <- st2(a[1], 1, a[2])
    expect(r$status == 0, paste("SourceTracker2", a[1], "failed:", errtext(r)))
  }
  res <- check_outputs(summarise_runs("sourcetracker2", des_all, c(ss1, sl1), "st2", depth = 1000), "SourceTracker2")
  expect(all(res$loo$n_assigned_back > res$loo$n / 2), "SourceTracker2 LOO: each env should get most of its own samples assigned back")
  # ST2 pools each environment into one profile rarefied to 1000 reads, so more of each sample is Unknown than with
  # FEAST (about 0.49 for the sinks here, against 0.22): only a loose bound
  expect(mean(res$prop$Unknown) < 0.7, sprintf("SourceTracker2: mean Unknown share %.2f should be below 0.7", mean(res$prop$Unknown)))
  fast <- "--restarts 2 --burnin 2 --delay 2"  # ST2 2.0.1 takes no draw with delay 1
  r1 <- st2("sink", 7, p("st2_a.tsv"), gibbs = fast); r2 <- st2("sink", 7, p("st2_b.tsv"), gibbs = fast)
  expect(r1$status == 0 && r2$status == 0 && identical(readLines(p("st2_a.tsv")), readLines(p("st2_b.tsv"))),
         "SourceTracker2 runs with the same seed must be identical")
  r <- st2("sink", 7, p("st2_odd.tsv"), gibbs = fast, table = odd_tsv, des = p("design_odd.tsv"))
  expect(r$status == 0 && same_but_ids(p("st2_odd.tsv"), p("st2_a.tsv"), "sample", any_order = TRUE),   # it lists the samples in the order of its files
         paste("odd names: the SourceTracker2 shares of the plain names:", errtext(r)))
  r <- st2("sink", 1, p("x.tsv"), depth = 50000)
  expect(r$status != 0 && any(grepl("rarefaction_depth", r$stderr)), paste("too-high rarefaction depth must stop:", errtext(r)))
} else {
  cat("SKIP SourceTracker2 checks: sourcetracker2 is not on PATH\n")
}

# ---- 9. The rules, on 6 sinks and 6 source samples of the test data --------------------------------------------------
smk <- find_program("FALAPHYL_SNAKEMAKE", "snakemake")
if (!nzchar(smk)) {
  skip("test_source_tracking.R part 9 (the rules)", "snakemake", "FALAPHYL_SNAKEMAKE")
} else {
  wd <- p("rules"); dir.create(file.path(wd, "data", "tsv"), recursive = TRUE); invisible(file.symlink(file.path(root, "workflow"), file.path(wd, "workflow")))
  few <- c(unlist(lapply(envs, function(e) head(fixture[fixture$SourceSink == "source" & fixture$Env == e, 1], 2))),
           unlist(lapply(c("A", "B", "C"), function(x) head(fixture[fixture$SourceSink == "sink" & fixture$condition == x, 1], 2))))
  write.table(fixture[fixture[[1]] %in% few, ], file.path(wd, "data", "test.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
  z <- read.delim(text = readLines(tsv)[-1], check.names = FALSE, quote = "", comment.char = "")
  write.table(z[c(1, which(names(z) %in% few))], file.path(wd, "data", "tsv", "test.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  st <- function(..., dry = "-n") {   # snakemake source_tracking with these settings; after tests/falaphyl_test.yaml
    writeLines(c("source_tracking:", paste0("     ", c("sourcetracker2: false", "id_column: \"\"", "runs: 1", ...))), file.path(wd, "c.yaml")); log <- file.path(wd, "snakemake.out")
    status <- system2(smk, c("-s", shQuote(file.path(wd, "workflow", "snakefile")), "-d", shQuote(wd), dry, "--cores", "1", "--keep-going", "source_tracking",
                             "--configfile", shQuote(file.path(root, "tests", "falaphyl_test.yaml")), shQuote(file.path(wd, "c.yaml"))),
                      stdout = log, stderr = log, env = c(r_libs_env(), paste0("PATH=", shQuote(paste(R.home("bin"), Sys.getenv("PATH"), sep = ":")))))
    out <- readLines(log, warn = FALSE)
    list(status = status, out = out, jobs = sort(unique(sub("^Job [0-9]+: Source tracking: ", "", grep("^Job [0-9]+: Source tracking", out, value = TRUE)))))
  }
  end <- function(r) paste(tail(r$out, 8), collapse = " | ")
  # A setting that does not exist stops the run, and so does a depth that is not a plain number. "no" in quotes counts as false.
  for (case in list(c("run: 20", "Config key source_tracking: unknown setting 'run' (did you mean 'runs'?)"),
                    c("feast: maybe", "Config key source_tracking: feast must be true or false, got 'maybe'."),
                    c("rarefaction_depth: \"\\u00b2\"", "Config key source_tracking: rarefaction_depth must be a whole number of at least 0"))) {
    r <- st(case[1])
    expect(r$status != 0 && has(r$out, case[2]) && !has(r$out, "ValueError"), paste("must stop with:", case[2], "- got:", end(r)))
  }
  r <- st("feast: \"no\"")
  expect(r$status == 0 && !length(r$jobs), paste("feast \"no\" switches the engine off:", end(r)))
  # A misspelt compare_by stops at the design, before any FEAST run
  r <- st("compare_by: conditon", dry = character())
  log <- list.files(file.path(wd, "data", "logs"), pattern = "design", full.names = TRUE)
  expect(r$status != 0 && length(log) == 1 && has(readLines(log), "Column 'conditon' is not in the mapping file (config key source_tracking: compare_by)."),
         paste("a misspelt compare_by must stop at the design:", end(r)))
  expect(!length(list.files(file.path(wd, "data", "source_tracking"), recursive = TRUE)), "...and no engine may run")
  # Another compare_by after a finished run makes the summary again. The FEAST runs, which can take hours, stay.
  r <- st("compare_by: condition", dry = character())
  expect(r$status == 0 && file.exists(file.path(wd, "data", "source_tracking", "test", "feast_by_condition.tsv")), paste("the run failed:", end(r)))
  r <- st("compare_by: condition")
  expect(r$status == 0 && !length(r$jobs), paste("nothing is left to do after the run:", paste(r$jobs, collapse = "; ")))
  r <- st("compare_by: smoking")
  expect(r$status == 0 && identical(r$jobs, "summarising the feast runs for test"), paste("another compare_by must plan the summary only:", paste(r$jobs, collapse = "; "), end(r)))
}

unlink(tmp, recursive = TRUE)
