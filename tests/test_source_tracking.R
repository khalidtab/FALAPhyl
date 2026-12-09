# Task 3: source tracking. Design checks (Review Focus 5), FEAST, SourceTracker2 (only when `sourcetracker2` is on
# PATH) and the summary tables, plots and comparison.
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

design <- function(out, map_file = map, id = "", ss = "SourceSink", env = "Env", table = tsv)
  run_script(sc("source_tracking_design.R"), c("-i", shQuote(table), "-m", shQuote(map_file), "-s", shQuote(ss),
                                               "-e", shQuote(env), "-d", shQuote(id), "-o", shQuote(out)))
feast <- function(des, analysis, run, out, iters = 100, table = tsv)
  run_script(sc("source_tracking_feast.R"), c("-i", shQuote(table), "-g", shQuote(des), "-a", analysis, "-n", run,
                                              "-t", iters, "-o", shQuote(out)))
summarise_runs <- function(engine, des, runs, prefix, compare_by = "", depth = 0) {
  o <- list(p = p(prefix, "_proportions.tsv"), l = p(prefix, "_loo.tsv"), s = p(prefix, "_summary.txt"),
            b = p(prefix, "_stacked.svg"), t = p(prefix, "_heatmap.svg"), k = p(prefix, "_by.tsv"))
  r <- run_script(sc("source_tracking_summary.R"),
                  c("-e", engine, "-g", shQuote(des), "-m", shQuote(map), "-c", shQuote(compare_by), "-r", depth,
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

# ---- 7. SourceTracker2: the same shape checks, only when sourcetracker2 is installed -------------------------------
run_sh <- function(args) {
  out <- tempfile(); err <- tempfile(); on.exit(unlink(c(out, err)))
  status <- system2("bash", c(shQuote(sc("source_tracking_st2.sh")), args), stdout = out, stderr = err)
  list(status = status, stdout = readLines(out, warn = FALSE), stderr = readLines(err, warn = FALSE))
}
st2 <- function(analysis, run, out, depth = 1000, gibbs = "--restarts 2 --burnin 10 --delay 2")
  run_sh(c("-i", shQuote(tsv), "-g", shQuote(des_all), "-a", analysis, "-n", run, "-r", depth, "-o", shQuote(out), "-x", shQuote(gibbs)))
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
  r <- st2("sink", 1, p("x.tsv"), depth = 50000)
  expect(r$status != 0 && any(grepl("rarefaction_depth", r$stderr)), paste("too-high rarefaction depth must stop:", errtext(r)))
} else {
  cat("SKIP SourceTracker2 checks: sourcetracker2 is not on PATH\n")
}

unlink(tmp, recursive = TRUE)
