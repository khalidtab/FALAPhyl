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

run_smk <- function(d, args, first_libs = character()) {   # args: with an en dash as written, in a UTF-8 locale (helpers.R, run_script)
  if (nzchar(utf8_locale)) { old <- Sys.getlocale("LC_CTYPE"); on.exit(Sys.setlocale("LC_CTYPE", old)); Sys.setlocale("LC_CTYPE", utf8_locale) }
  cmd <- sprintf("cd %s && PATH=%s %s %s -s workflow/snakefile --configfile run.yaml %s 2>&1", shQuote(d),
                 shQuote(paste(c(R.home("bin"), Sys.getenv("PATH"), dirname(biom)), collapse = ":")), paste(r_libs_env(first_libs), collapse = " "), shQuote(smk), args)
  out <- suppressWarnings(system(cmd, intern = TRUE))
  list(status = if (is.null(attr(out, "status"))) 0 else attr(out, "status"), out = as.character(out))
}
show <- function(r) paste(c(grep("Error|error", r$out, value = TRUE), tail(r$out, 8)), collapse = " | ")
jobs <- function(r) {            # how often each rule ran, without the flag files (testDA_done and the like), which every call touches again
  ran <- sub("^(rule|checkpoint|localrule) ([A-Za-z_0-9]+):$", "\\2", grep("^(rule|checkpoint|localrule) [A-Za-z_0-9]+:$", r$out, value = TRUE))
  table(ran[!grepl("_done$|^(paired_)?diff$", ran)])
}
count <- function(r, rule) { n <- jobs(r); if (rule %in% names(n)) n[[rule]] else 0L }
ran <- function(r) { n <- jobs(r); paste(names(n), n, collapse = ", ") }
idle <- function(r) r$status == 0 && !length(jobs(r))

# The project: the fixture's conditions A and B of subjects 1 to 8 (group names with a space), its first 16 taxa
lines <- readLines(file.path(root, "tests", "data", "test.tsv"))
map <- read.delim(file.path(root, "tests", "data", "test.txt"), check.names = FALSE, colClasses = "character")
map <- map[map$subject_ID %in% sprintf("subj%02d", 1:8) & map$condition %in% c("A", "B"), ]
map$condition <- paste("Group", map$condition)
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

# ---- 1. A first run, with group names that have a space ---------------------------------------------------------------
d <- project("one", c("mysample: [test]", "DA_tests: [wil, lin]", "paired_DA_tests: [wil, lin]"))
S <- "test–condition–minAbd0minR0minS0"; AB <- "Group A!Group B"
diff_table <- function(code) file.path(d, "data/diff", S, paste0("diff–", AB, "–", code, ".tsv"))
paired_table <- function(code) file.path(d, "data/diffpaired", S, paste0("diffPaired–", AB, "–", code, ".tsv"))
r <- run_smk(d, "--cores 2 diff paired_diff")
expect(r$status == 0, paste("1: diff and paired_diff failed:", show(r)))
for (f in c(diff_table(c("wil", "lin")), paired_table(c("wil", "lin")),
            file.path(d, "data", c("diff", "diffpaired"), S, "nonparam_test_for_scores.txt")))
  expect(file.exists(f), paste("1: missing", f))
expect(nrow(read.delim(diff_table("wil"))) == 16 && nrow(read.delim(paired_table("lin"))) == 16, "1: every taxon in the tables")

unlink(tmp, recursive = TRUE)
