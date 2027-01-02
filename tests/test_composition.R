# Task 5: composition, core microbiome and UpSet plots (composition.R)
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))

tsv    <- file.path(root, "tests", "data", "test.tsv")
map    <- file.path(root, "tests", "data", "test.txt")
script <- file.path(root, "workflow", "scripts", "composition.R")
tmp    <- tempfile("composition"); dir.create(tmp)

run_comp <- function(level = "genus", group = "condition", top_n = 15, prevalence = 0.8, detection = 0.001,
                     input = tsv, mapping = map, tag = "run") {
  f <- function(x) file.path(tmp, tag, x)
  out <- list(stacked = f("stacked.svg"), stacked_mean = f("stacked_mean.svg"), heatmap = f("heatmap.svg"),
              upset = f("upset_core.svg"), core = f("core.tsv"), table = f("stacked.tsv"))
  unlink(file.path(tmp, tag), recursive = TRUE)
  r <- run_script(script, c("-i", shQuote(input), "-m", shQuote(mapping), "-g", shQuote(group), "-l", level,
                            "-n", top_n, "-p", prevalence, "-d", detection,
                            "--stacked", shQuote(out$stacked), "--stacked_mean", shQuote(out$stacked_mean),
                            "--heatmap", shQuote(out$heatmap), "--upset", shQuote(out$upset),
                            "--core", shQuote(out$core), "--stacked_table", shQuote(out$table),
                            "-x", "10", "-y", "6"))
  r$out <- out
  r
}
fail_msg <- function(r) paste(c(r$stdout, r$stderr), collapse = "\n")
read_out <- function(f) read.delim(f, check.names = FALSE, stringsAsFactors = FALSE, quote = "", comment.char = "")
svg_ok   <- function(f) file.exists(f) && file.size(f) > 1000
clean    <- function(r) !any(grepl("warning", r$stderr, ignore.case = TRUE) & !grepl("^WARNING: ", r$stderr))

# ---- independent reference computation from the fixture -----------------------------------------
counts <- read.delim(tsv, skip = 1, check.names = FALSE, row.names = 1, quote = "", comment.char = "")
mapping <- read.delim(map, check.names = FALSE, stringsAsFactors = FALSE)
genus <- ifelse(grepl("g__", rownames(counts)), sub(".*g__", "", rownames(counts)), "Unassigned")
rel_of <- function(m) sweep(m, 2, colSums(m), "/")
rel_genus <- rel_of(rowsum(as.matrix(counts), genus))           # aggregated at genus level first
top15 <- names(sort(rowMeans(rel_genus), decreasing = TRUE))[1:15]
cond <- setNames(mapping$condition, mapping[[1]])

# 1. genus level on the fixture: every output is written and the run is clean
r <- run_comp()
expect(r$status == 0, paste("composition.R failed:", fail_msg(r)))
for (k in c("stacked", "stacked_mean", "heatmap", "upset")) expect(svg_ok(r$out[[k]]), paste(k, "svg not written"))
expect(file.exists(r$out$core) && file.exists(r$out$table), "core or stacked table not written")
expect(clean(r), paste("stray warnings on stderr:", paste(r$stderr, collapse = " ")))

# 2. stacked plot data: at most top_n + 1 taxa per sample, with "Other" present (brief), genus names parsed,
#    counts aggregated at genus level before the top 15 are chosen, compositions sum to 1
st <- read_out(r$out$table)
expect(identical(colnames(st), c("sample", "group", "taxon", "relative_abundance")), "stacked table columns")
per_sample <- tapply(st$taxon, st$sample, function(x) length(unique(x)))
expect(all(per_sample <= 15 + 1), "more than top_n + 1 taxa for a sample")
expect(all(tapply(st$taxon, st$sample, function(x) "Other" %in% x)), "'Other' missing for a sample")
expect(setequal(unique(st$taxon), c(top15, "Other")), "the top 15 genera differ from the reference")
expect(all(abs(tapply(st$relative_abundance, st$sample, sum) - 1) < 1e-9), "relative abundances do not sum to 1")
expect(setequal(unique(st$sample), colnames(counts)), "samples missing from the stacked data")
expect(all(st$group == cond[st$sample]), "group level does not match the mapping file")
s01 <- st[st$sample == "S01", ]
expect(abs(s01$relative_abundance[s01$taxon == "Unassigned"] - rel_genus["Unassigned", "S01"]) < 1e-12,
       "Unassigned must be the summed relative abundance of the features without a taxonomy string")
other_ref <- sum(rel_genus[setdiff(rownames(rel_genus), top15), "S01"])
expect(abs(s01$relative_abundance[s01$taxon == "Other"] - other_ref) < 1e-12, "Other is not the sum of the remaining genera")

# 3. core tables: prevalence >= 0.8 everywhere (brief), and they match the definition
#    prevalence = fraction of the samples of a group level with relative abundance > core_detection
core <- read_out(r$out$core)
expect(identical(colnames(core), c("group", "taxon", "prevalence", "mean_relative_abundance", "n_samples")), "core table columns")
expect(nrow(core) > 0, "the fixture should have core genera")
expect(all(core$prevalence >= 0.8), "a core row has prevalence < 0.8")
for (lv in c("A", "B", "C")) {
  ids <- names(cond)[cond == lv]
  prev <- rowMeans(rel_genus[, ids] > 0.001)
  ref <- names(prev)[prev >= 0.8]
  got <- core[core$group == lv, ]
  expect(setequal(got$taxon, ref), paste("core genera of", lv, "differ from the reference"))
  expect(all(abs(got$prevalence - prev[got$taxon]) < 1e-12), paste("core prevalence of", lv, "is wrong"))
  expect(all(got$n_samples == length(ids)), paste("n_samples of", lv, "is wrong"))
}

# 4. the UpSet SVG exists and shows the group levels as sets (brief)
expect(svg_ok(r$out$upset), "UpSet svg not written")
up <- paste(readLines(r$out$upset, warn = FALSE), collapse = "\n")
expect(all(vapply(c(">A<", ">B<", ">C<"), grepl, logical(1), x = up, fixed = TRUE)), "UpSet svg must label the sets A, B and C")
# ... and there is room for the title left of the bars. The letters of the image (DejaVu Sans) are about 15 % wider than those of most computers:
# "Intersection size" lost its first letter there
l <- grep(">Intersection<", readLines(r$out$upset, warn = FALSE), value = TRUE, fixed = TRUE)
num <- function(k) as.numeric(sub(paste0(".* ", k, "='([-0-9.]+)(px)?'.*"), "\\1", l))
expect(length(l) == 1 && num("x") - 1.2 * num("textLength") >= 0, paste("UpSet: the title left of the bars ends at", num("x"), "points from the border and is", num("textLength"), "points long"))

# 5. feature level: feature IDs are kept as they are
r <- run_comp(level = "feature", tag = "feature")
expect(r$status == 0, paste("feature level failed:", fail_msg(r)))
st <- read_out(r$out$table)
expect(all(setdiff(st$taxon, "Other") %in% rownames(counts)), "feature level must use the feature IDs")
expect(all(tapply(st$taxon, st$sample, function(x) length(unique(x))) <= 15 + 1), "feature level: more than top_n + 1 taxa")
expect(all(read_out(r$out$core)$prevalence >= 0.8), "feature level: core prevalence < 0.8")

# 6. fewer taxa than top_n: no empty "Other" (phylum level = Firmicutes + Unassigned)
r <- run_comp(level = "phylum", tag = "phylum")
expect(r$status == 0, paste("phylum level failed:", fail_msg(r)))
expect(setequal(unique(read_out(r$out$table)$taxon), c("Firmicutes", "Unassigned")), "phylum level should give Firmicutes and Unassigned only")

# 7. a missing group column stops with a message naming the column and the config key
r <- run_comp(group = "not_a_col", tag = "badcol")
expect(r$status != 0, "an unknown group column should fail")
expect(any(grepl("not_a_col", r$stderr)) && any(grepl("config key group", r$stderr, fixed = TRUE)), "error must name the column and the config key group")
expect(!any(file.exists(unlist(r$out))), "no outputs on error")

# 8. invalid settings stop with a message naming the config key
for (bad in list(list(level = "species", key = "taxonomic_level"), list(top_n = 0, key = "top_n"),
                 list(top_n = 17, key = "top_n"), list(prevalence = 1.5, key = "core_prevalence"),
                 list(detection = 1, key = "core_detection"))) {
  key <- bad$key; bad$key <- NULL; bad$tag <- "badsetting"
  r <- do.call(run_comp, bad)
  expect(r$status != 0, paste("invalid", key, "should fail"))
  expect(any(grepl(paste0("composition: ", key), r$stderr, fixed = TRUE)), paste("error must name composition:", key))
}

# 9. no feature carries a taxonomy string: genus level falls back to the feature IDs, with a warning
plain <- file.path(tmp, "plain.tsv")
pl <- readLines(tsv)
pl[-(1:2)] <- sub("^[^\t]*", "", pl[-(1:2)])
pl[-(1:2)] <- paste0(sprintf("OTU%03d", seq_along(pl[-(1:2)])), pl[-(1:2)])
writeLines(pl, plain)
r <- run_comp(input = plain, tag = "plain")
expect(r$status == 0, paste("plain feature IDs failed:", fail_msg(r)))
expect(any(grepl("^WARNING: .*taxonomy.*feature", r$stderr)), "the fallback to feature level must be announced with a WARNING")
expect(all(grepl("^OTU[0-9]{3}$|^Other$", read_out(r$out$table)$taxon)), "the fallback must use the feature IDs")

# 10. no core taxa at all: empty core table (header only) and an UpSet placeholder, still exit 0
r <- run_comp(prevalence = 1, detection = 0.99, tag = "nocore")
expect(r$status == 0, paste("no-core run failed:", fail_msg(r)))
expect(nrow(read_out(r$out$core)) == 0 && length(readLines(r$out$core)) == 1, "core table should have the header only")
expect(svg_ok(r$out$upset), "UpSet placeholder not written")
expect(any(grepl("No core", readLines(r$out$upset, warn = FALSE))), "the placeholder must say there is no core")

# 11. samples with a missing group value are left out and counted; a level with a single sample still plots
m2 <- mapping
m2$condition[m2[[1]] %in% c("S01", "S02")] <- NA
m2$condition[m2[[1]] == "S03"] <- "D"
map2 <- file.path(tmp, "map_na.txt")
write.table(m2, map2, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
r <- run_comp(mapping = map2, tag = "na")
expect(r$status == 0, paste("NA group run failed:", fail_msg(r)))
st <- read_out(r$out$table)
expect(!any(c("S01", "S02") %in% st$sample) && length(unique(st$sample)) == 58, "samples with a missing group must be left out")
expect(any(grepl("2 samples dropped: missing condition", r$stdout, fixed = TRUE)), "the number of dropped samples must be reported")
expect("D" %in% read_out(r$out$core)$group, "the single-sample level D should have core taxa")
expect(clean(r), paste("stray warnings on stderr:", paste(r$stderr, collapse = " ")))

# 12. output names with an en dash, as the rule writes them, are created as given even under a C locale
#     (svglite converts paths to UTF-8 and would otherwise write "<e2><80><93>" into the name).
#     The shell makes the en dash, as it does in the rule, so the R command string stays ASCII.
opts <- c(stacked = "stacked", stacked_mean = "stacked_mean", heatmap = "heatmap", upset = "upset_core", core = "core", stacked_table = "stacked")
ext <- c(".svg", ".svg", ".svg", ".svg", ".tsv", ".tsv")
outs <- file.path(tmp, paste0(opts, rawToChar(as.raw(c(0xe2, 0x80, 0x93))), "condition", ext))
cmd <- paste0("DASH=$(printf '\\342\\200\\223'); ", paste(c("LC_ALL=C LANG=C", r_libs_env(), "Rscript"), collapse = " "), " --vanilla ", shQuote(script),
              " -i ", shQuote(tsv), " -m ", shQuote(map), " -g condition ",
              paste0("--", names(opts), "=\"", tmp, "/", opts, "${DASH}condition", ext, "\"", collapse = " "), " >/dev/null 2>&1")
expect(system(cmd) == 0 && all(file.exists(outs)), "en dash output names must be written as given under a C locale")

# 13. taxa that share a name in different lineages are not merged (review finding, fix round 1): with Genus1..Genus10
#     renamed g__uncultured (SILVA's placeholder) but still in Family1..Family10, there are still 10 taxa, shown as
#     "uncultured (f__FamilyN)", with the sums, top taxa and core of the original genera.
unc <- file.path(tmp, "uncultured.tsv")
ul <- readLines(tsv)
expect(all(grepl("f__Family([1-9]|10); g__Genus([1-9]|10)\t", ul[3:12])), "fixture: lines 3-12 should be Genus1..Genus10")
ul[3:12] <- sub("g__Genus[0-9]+\t", "g__uncultured\t", ul[3:12])
writeLines(ul, unc)
r <- run_comp(input = unc, tag = "uncultured")
expect(r$status == 0, paste("same-named genera failed:", fail_msg(r)))
expect(clean(r), paste("stray warnings on stderr:", paste(r$stderr, collapse = " ")))
lab  <- setNames(sprintf("uncultured (f__Family%d)", 1:10), sprintf("Genus%d", 1:10))
back <- setNames(names(lab), lab)
relabel <- function(x) unname(ifelse(x %in% names(lab), lab[x], x))
st <- read_out(r$out$table)
expect(!"uncultured" %in% st$taxon, "same-named genera of different families must not be merged into one 'uncultured'")
expect(setequal(unique(st$taxon), c(relabel(top15), "Other")), "top taxa must be the original genera, labelled with their family")
core <- read_out(r$out$core)
expect(!"uncultured" %in% core$taxon, "core: same-named genera must not be merged")
for (lv in c("A", "B", "C")) {
  ids <- names(cond)[cond == lv]
  prev <- rowMeans(rel_genus[, ids] > 0.001)
  got <- core[core$group == lv, ]
  expect(setequal(got$taxon, relabel(names(prev)[prev >= 0.8])), paste("core of", lv, "differs from the per-lineage reference"))
  orig <- ifelse(got$taxon %in% names(back), back[got$taxon], got$taxon)
  expect(all(abs(got$prevalence - prev[orig]) < 1e-12), paste("core prevalence of", lv, "differs from the per-lineage reference"))
}
expect(any(grepl("120 features -> 21 taxa at genus level", r$stdout, fixed = TRUE)), "the 10 lineages must stay 10 taxa (21 in all)")
expect(any(grepl("shared by taxa of different lineages.*uncultured \\(10 taxa\\)", r$stdout)), "the log must name the shared name")

# 14. lineage edge cases, checked through the per-level means in the core table (detection 0, prevalence 1%: every taxon):
#     parents that share a name too get the next rank up; one lineage written with other spacing is one taxon;
#     a genus named "Other" is not merged with the Other bin; an empty g__ counts as Unassigned.
el <- readLines(tsv)
el[3] <- sub("o__Lactobacillales; f__Family1; g__Genus1\t", "o__OrderX; f__uncultured; g__uncultured\t", el[3], fixed = TRUE)
el[4] <- sub("o__Lactobacillales; f__Family2; g__Genus2\t", "o__OrderY; f__uncultured; g__uncultured\t", el[4], fixed = TRUE)
el[5] <- sub("^[^\t]*", "k__Bacteria;p__Firmicutes;c__Bacilli;o__Lactobacillales;f__Family4;g__Genus4", el[5])   # Genus3 row
el[7] <- sub("g__Genus5\t", "g__Other\t", el[7], fixed = TRUE)
el[8] <- sub("g__Genus6\t", "g__\t", el[8], fixed = TRUE)
expect(sum(grepl("uncultured|f__Family4;g__Genus4|g__Other|g__\t", el)) == 5, "fixture edit for test 14 did not apply")
edge <- file.path(tmp, "edge.tsv"); writeLines(el, edge)
r <- run_comp(input = edge, prevalence = 0.01, detection = 0, top_n = 16, tag = "edge")
expect(r$status == 0, paste("lineage edge cases failed:", fail_msg(r)))
expect(clean(r), paste("stray warnings on stderr:", paste(r$stderr, collapse = " ")))
core <- read_out(r$out$core)
a <- core[core$group == "A", ]
A <- names(cond)[cond == "A"]
frac <- function(rows) mean(colSums(as.matrix(counts)[rows, A, drop = FALSE]) / colSums(as.matrix(counts)[, A]))
mean_of <- function(taxon) a$mean_relative_abundance[a$taxon == taxon]
for (chk in list(list("uncultured (o__OrderX; f__uncultured)", 1), list("uncultured (o__OrderY; f__uncultured)", 2),
                 list("Genus4", c(3, 4)), list("Other (f__Family5)", 5), list("Unassigned", c(6, 21:120)))) {
  expect(length(mean_of(chk[[1]])) == 1 && abs(mean_of(chk[[1]]) - frac(chk[[2]])) < 1e-12,
         paste0("taxon '", chk[[1]], "' should be the sum of feature(s) ", paste(range(chk[[2]]), collapse = "-")))
}
expect(!any(c("uncultured", "Other", "Genus1", "Genus2", "Genus3", "Genus5", "Genus6") %in% core$taxon),
       "merged, renamed or emptied genera must not appear under their old or bare names")
expect(sum(read_out(r$out$table)$taxon == "Other") == 60, "the Other bin must stay one row per sample")

# 14b. Names as the files have them: samples 1.1 to 6.10 and features 1.1 to 12.10 (as numbers, 1.1 and 1.10 would be the
#      same name), a row of column types (QIIME 2's #q2:types), and a tab at the end of every line, which makes a column
#      without a name. The tables are those of the plain names (part 5).
odd_name <- function(i) sprintf("%d.%d", (i - 1) %/% 10 + 1, (i - 1) %% 10 + 1)
sample_of <- setNames(colnames(counts), odd_name(seq_along(counts))); feature_of <- setNames(rownames(counts), odd_name(seq_len(nrow(counts))))
odd_tsv <- file.path(tmp, "odd.tsv"); odd_map <- file.path(tmp, "odd.txt")
writeLines(c(paste(c("#OTU ID", names(sample_of)), collapse = "\t"), paste(names(feature_of), apply(counts, 1, paste, collapse = "\t"), sep = "\t")), odd_tsv)
ml <- readLines(map)
writeLines(paste0(c(ml[1], paste(c("#q2:types", rep("categorical", ncol(mapping) - 1)), collapse = "\t"),
                    paste0(names(sample_of)[match(sub("\t.*", "", ml[-1]), sample_of)], sub("^[^\t]*", "", ml[-1]))), "\t"), odd_map)
r <- run_comp(level = "feature", input = odd_tsv, mapping = odd_map, tag = "odd")
expect(r$status == 0, paste("odd names failed:", fail_msg(r)))
expect(!any(grepl("dropped", r$stdout)), paste("no sample may be dropped:", paste(r$stdout, collapse = " ")))
as_text <- function(f) read.delim(f, check.names = FALSE, colClasses = "character", quote = "", comment.char = "")
in_order <- function(x) { x <- x[do.call(order, x), ]; rownames(x) <- NULL; x }
for (k in c("table", "core")) {
  got <- as_text(r$out[[k]]); want <- as_text(file.path(tmp, "feature", c(table = "stacked.tsv", core = "core.tsv")[[k]]))
  got$taxon <- ifelse(got$taxon == "Other", "Other", feature_of[got$taxon]); if (k == "table") got$sample <- unname(sample_of[got$sample])
  expect(identical(in_order(got), in_order(want)), paste(k, "table with odd names: the numbers and names of the plain run"))
}

# 14c. A name of a group with an accent, the first sample's too, in a mapping file in UTF-8 and in one as Excel on Windows saves it
#      (Windows-1252): the tables are those of the plain name
named <- sub("\tA\t", "\t\u00c9tape 1\t", readLines(map), fixed = TRUE); written <- iconv("\u00c9tape 1", "UTF-8", "UTF-8", mark = FALSE)
for (enc in c("UTF-8", "CP1252")) {
  named_map <- file.path(tmp, paste0(enc, ".txt")); writeLines(iconv(named, "UTF-8", enc), named_map, useBytes = TRUE)
  r <- run_comp(level = "feature", mapping = named_map, tag = "named"); expect(r$status == 0, paste("a group name with an accent in a file in", enc, "failed:", fail_msg(r)))
  if (r$status == 0) for (k in c("table", "core")) {
    got <- as_text(r$out[[k]]); expect(written %in% got$group, paste(k, "table: the name must be as in the file")); got$group[got$group == written] <- "A"
    expect(identical(in_order(got), in_order(as_text(file.path(tmp, "feature", c(table = "stacked.tsv", core = "core.tsv")[[k]])))), paste(k, "table of a file in", enc, ": the numbers of the plain name"))
  }
}

# 15. Snakemake (review finding, fix round 1): the target composition runs whenever it is asked for, as there is no on/off
#     switch. The shipped block and the test block schedule jobs, a config file without the block schedules none and
#     says so, and an `enabled` key (or any unknown setting) stops with a message naming it. Skipped without snakemake.
smk <- find_program("FALAPHYL_SNAKEMAKE", "snakemake")
if (!nzchar(smk)) {
  skip("test_composition.R part 15 (the rules)", "snakemake", "FALAPHYL_SNAKEMAKE")
} else {
  wd <- file.path(tmp, "smk"); dir.create(file.path(wd, "data"), recursive = TRUE)
  file.copy(file.path(root, "workflow"), wd, recursive = TRUE)
  file.copy(map, file.path(wd, "data", "test.txt")); file.create(file.path(wd, "data", "test.biom"))   # a dry run needs the inputs only to exist
  test_cfg <- readLines(file.path(root, "tests", "falaphyl_test.yaml"))
  ship_cfg <- readLines(file.path(root, "data", "falaphyl.yaml"))
  without_block <- function(cfg) {   # the config file minus the "# === Composition ===" block (banner to the next blank line or banner)
    b <- grep("^# === Composition ===", cfg)
    expect(length(b) == 1, "the config file needs one '# === Composition ===' banner")
    e <- which(seq_along(cfg) > b & (cfg == "" | grepl("^# === ", cfg)))
    e <- if (length(e)) e[1] - 1 else length(cfg)
    cfg[-(b:e)]
  }
  dry <- function(cfg, extra = character()) {   # cfg becomes the default config file data/falaphyl.yaml
    writeLines(cfg, file.path(wd, "data", "falaphyl.yaml"))
    cmd <- paste("cd", shQuote(wd), "&&", shQuote(smk), "composition -n -s workflow/snakefile --cores 1",
                 paste(shQuote(extra), collapse = " "), "2>&1")
    out <- suppressWarnings(system(cmd, intern = TRUE))
    list(status = if (is.null(attr(out, "status"))) 0 else attr(out, "status"), out = out)
  }
  n_jobs <- function(d) { j <- grep("^composition_ +[0-9]+$", trimws(d$out), value = TRUE); if (length(j)) as.integer(sub(".* ", "", j[1])) else 0L }
  d <- dry(test_cfg)
  expect(d$status == 0 && n_jobs(d) >= 1, paste("test config: composition should schedule composition_ jobs:", paste(d$out, collapse = "\n")))
  d <- dry(ship_cfg, c("--config", "mysample=[test]"))
  expect(d$status == 0 && n_jobs(d) >= 1, paste("shipped config: composition should schedule composition_ jobs:", paste(d$out, collapse = "\n")))
  d <- dry(without_block(test_cfg))
  expect(d$status == 0 && n_jobs(d) == 0 && any(grepl("no composition block", d$out)),
         paste("no block: composition should schedule nothing and say so:", paste(d$out, collapse = "\n")))
  d <- dry(test_cfg, c("--config", "composition={enabled: false}"))
  expect(d$status != 0 && any(grepl("unknown setting 'enabled'", d$out, fixed = TRUE)),
         paste("an enabled key should stop with a message naming it:", paste(d$out, collapse = "\n")))

  # A real run on a column called "study arm". The space is also in the name of the log file. The tables are those of part 1.
  wd <- file.path(tmp, "space"); dir.create(file.path(wd, "data", "tsv"), recursive = TRUE)
  file.symlink(file.path(root, "workflow"), file.path(wd, "workflow")); file.copy(tsv, file.path(wd, "data", "tsv", "test.tsv"))
  l <- readLines(map); l[1] <- sub("\tcondition\t", "\tstudy arm\t", l[1]); writeLines(l, file.path(wd, "data", "test.txt"))
  writeLines(c("mysample: [test]", "group: [study arm]"), file.path(wd, "c.yaml"))
  log <- file.path(wd, "snakemake.out")
  status <- system2(smk, c("composition", "-s", shQuote(file.path(wd, "workflow", "snakefile")), "-d", shQuote(wd), "--cores", "1", "--configfile",
                           shQuote(file.path(root, "data", "falaphyl.yaml")), shQuote(file.path(wd, "c.yaml"))), stdout = log, stderr = log,
                    env = c(r_libs_env(), paste0("PATH=", shQuote(paste(R.home("bin"), Sys.getenv("PATH"), sep = ":")))))
  expect(status == 0, paste("a real run on a column name with a space failed:", paste(tail(readLines(log, warn = FALSE), 8), collapse = " | ")))
  made <- function(dir, start) list.files(file.path(wd, "data", dir), pattern = paste0("^", start, ".*study arm\\.(txt|tsv)$"), full.names = TRUE)
  expect(length(made("logs", "composition")) == 1 && any(grepl("^Done", readLines(made("logs", "composition")))), "the log must have the name of the column, with the space")
  for (k in c("core", "table"))
    expect(identical(readLines(made("composition/test", if (k == "core") "core" else "stacked")), readLines(file.path(tmp, "run", c(core = "core.tsv", table = "stacked.tsv")[[k]]))),
           paste(k, "table: the numbers of part 1"))
}

unlink(tmp, recursive = TRUE)
