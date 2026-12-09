# Task 1: multi-variable PERMANOVA (beta_models.R) and constrained ordination (constrained_ordination.R)
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))
.libPaths(c(test_lib, .libPaths()))
suppressMessages(library(vegan))

tsv <- file.path(root, "tests", "data", "test.tsv")
map <- file.path(root, "tests", "data", "test.txt")
bm  <- file.path(root, "workflow", "scripts", "beta_models.R")
co  <- file.path(root, "workflow", "scripts", "constrained_ordination.R")
tmp <- tempfile("betamodels"); dir.create(tmp)

# Bray-Curtis matrix from the fixture, written the way rule beta_div writes it
counts <- read.delim(tsv, skip = 1, check.names = FALSE, row.names = 1)
dist_file <- file.path(tmp, "test_bray.tsv")
write.table(as.matrix(vegdist(t(counts), "bray")), dist_file, sep = "\t", col.names = NA, quote = FALSE)

run_bm <- function(formula, by = "margin", blocks = "", out = file.path(tmp, "out.txt")) {
  unlink(out)
  r <- run_script(bm, c("-i", shQuote(dist_file), "-m", shQuote(map), "-f", shQuote(formula), "-b", by,
                        "-k", shQuote(blocks), "-p", "99", "-n", "main", "-o", shQuote(out)))
  r$out <- if (file.exists(out)) readLines(out, warn = FALSE) else character()
  r
}
table_of <- function(lines) read.delim(text = lines[!startsWith(lines, "#")], check.names = FALSE, row.names = 1)

# 1. multi-variable model by margin: output exists, R2 column, complete-case header (Review Focus 2)
r <- run_bm("condition + age + smoking")
expect(r$status == 0, paste("beta_models.R failed:", paste(r$stderr, collapse = " ")))
expect(length(r$out) > 0, "no output file written")
expect("# n = 57 (3 dropped: missing age)" %in% r$out, "missing '# n = 57 (3 dropped: missing age)' header")
tb <- table_of(r$out)
expect("R2" %in% colnames(tb), "R2 column missing")
expect(all(c("condition", "age", "smoking") %in% rownames(tb)), "a model term is missing from the table")
expect(!is.na(tb["condition", "Pr(>F)"]), "condition p-value should be defined without blocks")

# 2. unknown column stops with a message naming the column and the config key (Review Focus 1)
r <- run_bm("condition + not_a_col")
expect(r$status != 0, "unknown column should fail")
expect(any(grepl("not_a_col", r$stderr)) && any(grepl("beta_models", r$stderr)), "error must name the column and beta_models")
expect(length(r$out) == 0, "no output on error")

# 3. blocked permutations: between-subject terms get NA plus a warning (Review Focus 3)
r <- run_bm("condition + age + smoking", blocks = "subject_ID")
expect(r$status == 0, paste("blocked run failed:", paste(r$stderr, collapse = " ")))
expect(any(grepl("WARNING: smoking does not vary within blocks (subject_ID); permutation p-value not valid", r$out, fixed = TRUE)),
       "missing between-subject warning for smoking")
tb <- table_of(r$out)
expect(is.na(tb["smoking", "Pr(>F)"]), "smoking p-value must be NA when blocked by subject")
expect(!is.na(tb["condition", "Pr(>F)"]), "condition varies within subject; its p-value must be kept")

# 4. by = none: single omnibus test
r <- run_bm("condition + smoking", by = "none")
expect(r$status == 0, "by none failed")
expect(any(grepl("^Model", rownames(table_of(r$out)))), "omnibus table should contain a Model row")

# 5. constrained ordination: dbrda, rda (CLR), cca (counts)
for (m in c("dbrda", "rda", "cca")) {
  inp <- if (m == "dbrda") dist_file else tsv
  out <- file.path(tmp, paste0(m, ".txt")); svg <- file.path(tmp, paste0(m, ".svg"))
  r <- run_script(co, c("-t", m, "-i", shQuote(inp), "-m", shQuote(map), "-f", shQuote("condition + age + smoking"),
                        "-k", shQuote(""), "-p", "49", "-n", "main", "-o", shQuote(out), "-s", shQuote(svg), "-x", "8", "-y", "6"))
  expect(r$status == 0, paste(m, "failed:", paste(r$stderr, collapse = " ")))
  txt <- readLines(out, warn = FALSE)
  expect(any(grepl("anova by terms", txt)) && any(grepl("anova by margin", txt)) && any(grepl("anova by axis", txt)), paste(m, "missing anova sections"))
  expect(any(grepl("adjusted R2", txt)), paste(m, "missing adjusted R2"))
  expect("# n = 57 (3 dropped: missing age)" %in% txt, paste(m, "missing n header"))
  expect(file.exists(svg) && file.size(svg) > 1000, paste(m, "triplot not written"))
  if (m == "cca") expect(any(grepl("compositional", txt)), "cca must print the compositional-data caveat")
}
# 6. single-variable model: one constraint arrow must still be drawn, with no dropped-row warnings
for (m in c("rda", "dbrda")) {
  inp <- if (m == "dbrda") dist_file else tsv
  svg <- file.path(tmp, paste0(m, "_single.svg"))
  r <- run_script(co, c("-t", m, "-i", shQuote(inp), "-m", shQuote(map), "-f", "smoking", "-p", "19", "-n", "single",
                        "-o", shQuote(file.path(tmp, paste0(m, "_single.txt"))), "-s", shQuote(svg)))
  expect(r$status == 0, paste(m, "smoking failed:", paste(r$stderr, collapse = " ")))
  expect(!any(grepl("Removed", c(r$stderr, r$stdout))), paste(m, "single-term triplot dropped rows"))
  expect(file.exists(svg) && file.size(svg) > 1000, paste(m, "single-term triplot not written"))
  expect(any(grepl("smoking", readLines(svg, warn = FALSE))), paste(m, "arrow label missing from svg"))
}

# 7. cca: zero-count samples are removed and the n header reflects the fitted samples
zc <- file.path(tmp, "zero.tsv")
tl <- readLines(tsv); tl <- tl[-1]
zt <- read.delim(text = tl, check.names = FALSE, row.names = 1); zt[, "S10"] <- 0
zt <- cbind(`#OTU ID` = rownames(zt), zt)
write.table(zt, zc, sep = "\t", quote = FALSE, row.names = FALSE)
r <- run_script(co, c("-t", "cca", "-i", shQuote(zc), "-m", shQuote(map), "-f", shQuote("condition + age"), "-p", "19", "-n", "z",
                      "-o", shQuote(file.path(tmp, "z.txt"))))
expect(r$status == 0, paste("cca zero-count failed:", paste(r$stderr, collapse = " ")))
expect(any(grepl("^# n = 56 \\(4 dropped: missing age; 1 with zero counts\\)", readLines(file.path(tmp, "z.txt")))), "cca n header must reflect zero-count removal")

unlink(tmp, recursive = TRUE)
