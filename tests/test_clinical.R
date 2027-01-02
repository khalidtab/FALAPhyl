# Task 7: taxon association with clinical variables (clinical_association.R, MaAsLin 3)
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))

tsv <- file.path(root, "tests", "data", "test.tsv")
map <- file.path(root, "tests", "data", "test.txt")
ca  <- file.path(root, "workflow", "scripts", "clinical_association.R")
tmp <- tempfile("clinical"); dir.create(tmp)

# The plot, with each text of several lines in one piece. No line of text may run over the edge of the page or of the strip above a panel, also where the letters are as wide as a typewriter's (0.6 of the font size). ggplot2 itself makes
# room for the names beside the panels
read_plot <- function(f) {
  if (!file.exists(f)) return(NULL)
  s <- paste(readLines(f, warn = FALSE), collapse = "\n"); t <- regmatches(s, gregexpr("<text[^>]*>[^<]*", s))[[1]]; t <- t[!grepl("transform=", t, fixed = TRUE)]
  number <- function(x, k) as.numeric(sub(sprintf("(?s)^<.*? %s='([-0-9.]+).*$", k), "\\1", x, perl = TRUE)); wide <- number(regmatches(s, regexpr("<svg[^>]*>", s)), "width")
  strips <- regmatches(s, gregexpr("<rect[^>]*fill: #EFEFEF[^>]*>", s))[[1]]; room <- if (length(strips)) min(number(strips, "width")) else wide
  middle <- grepl("text-anchor='middle'", t, fixed = TRUE); end <- grepl("text-anchor='end'", t, fixed = TRUE); beside <- end & number(t, "x") < wide / 2; letters_in <- nchar(gsub("&[a-z]+;", "x", sub("^[^>]*>", "", t)))
  long <- ifelse(beside, number(t, "textLength"), pmax(number(t, "textLength"), 0.6 * letters_in * as.numeric(sub("(?s)^.*font-size: ([0-9.]+)px.*$", "\\1", t, perl = TRUE))))
  left <- number(t, "x") - long * ifelse(middle, 0.5, ifelse(end, 1, 0)); out <- left < 0 | left + long > wide | middle & grepl("fill: #1A1A1A", t, fixed = TRUE) & long > room
  expect(!any(out), paste("the plot has no room for this text:", paste(sub("^[^>]*>", "", t[out]), collapse = " | ")))
  gsub("</text>\\s*<text[^>]*>", " ", s)
}
run_ca <- function(variable, covariates = "", random = "", prev = "0.1", name = "out", mapping = map, table = tsv, run = run_script) {
  out <- file.path(tmp, paste0(name, ".tsv")); svg <- file.path(tmp, paste0(name, ".svg"))
  unlink(c(out, svg))
  r <- run(ca, c("-i", shQuote(table), "-m", shQuote(mapping), "-v", shQuote(variable), "-c", shQuote(covariates),
                        "-r", shQuote(random), "-p", prev, "-o", shQuote(out), "-s", shQuote(svg), "-x", "8", "-y", "6"))
  r$log <- c(r$stdout, r$stderr)
  r$tab <- if (file.exists(out)) read.delim(out, check.names = FALSE, quote = "", stringsAsFactors = FALSE, encoding = "UTF-8") else NULL
  r$svg <- read_plot(svg)
  r
}
failed <- function(what, r) paste(what, "failed:", paste(tail(r$stderr, 5), collapse = " | "))
genus <- function(i) sprintf("k__Bacteria; p__Firmicutes; c__Bacilli; o__Lactobacillales; f__Family%d; g__Genus%d", i, i)
planted <- genus(13:17)  # the fixture's probing_depth features
cols <- c("Feature", "model", "coef", "stderr", "pval", "qval", "N", "N_not_zero")
fixture <- read.delim(map, check.names = FALSE, stringsAsFactors = FALSE)
write_map <- function(m, name) {
  f <- file.path(tmp, name)
  write.table(m, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  f
}
# qval must be Benjamini-Hochberg over the reported rows that have one (the variable's own family), not over a family
# that also holds covariate p-values
bh_within <- function(tab) {
  k <- !is.na(tab$qval)
  any(k) && isTRUE(all.equal(tab$qval[k], p.adjust(tab$pval[k], "BH"), tolerance = 1e-6))
}
small_re_note <- "the prevalence model uses subject_ID as a fixed effect"

# 1. probing_depth with a random intercept per subject (3 samples each): planted features found, both models reported
r <- run_ca("probing_depth", random = "subject_ID", name = "pd")
expect(r$status == 0, failed("probing_depth", r))
expect(identical(colnames(r$tab)[seq_along(cols)], cols), paste("columns must start with", paste(cols, collapse = ", ")))
expect(setequal(r$tab$model, c("abundance", "prevalence")), "both abundance and prevalence rows must be present")
for (m in c("abundance", "prevalence"))
  expect(all(planted %in% r$tab$Feature[r$tab$model == m]), paste("a planted feature is missing from the", m, "rows"))
ab <- r$tab[r$tab$model == "abundance", ]
hits <- sum(ab$Feature %in% planted & ab$qval < 0.1, na.rm = TRUE)
expect(hits >= 3, sprintf("only %d of the 5 planted probing_depth features have q < 0.1 in the abundance model", hits))
expect(anyDuplicated(r$tab[, c("Feature", "model")]) == 0, "a numeric variable gives one row per feature and model")
expect(all(r$tab$N == 60), "all 60 samples should be used")
expect(all(grepl("^per SD", r$tab$contrast)), "numeric variables are standardized: contrast must read 'per SD'")
expect(all(r$tab$pval >= 0 & r$tab$pval <= r$tab$qval & r$tab$qval <= 1, na.rm = TRUE), "p and q values out of range")
expect(bh_within(r$tab), "qval must be BH over the variable's own rows")
expect(!is.null(r$svg) && nchar(r$svg) > 1000, "coefficient plot not written")
expect(grepl("Genus17", r$svg, fixed = TRUE), "the strongest planted feature must be labelled in the plot")
expect(grepl("basis columns (poly, ns) are not divided by their SD.", r$svg, fixed = TRUE), "the caption must say in which unit the columns of a basis are")
expect(!any(grepl("boundary (singular) fit", r$log, fixed = TRUE)), "singular-fit messages must be summarised, not repeated")
expect(!any(grepl("reformulas", r$log, fixed = TRUE)), "lme4's 'moved to the reformulas package' notices must be muffled")
# 3 samples per subject: the prevalence model must use subject_ID as a fixed effect, not a logistic random intercept
expect(any(grepl(small_re_note, r$log, fixed = TRUE)), "log must say that the prevalence model uses subject_ID as a fixed effect")
expect(!any(grepl("<4 average observations", r$tab$error, fixed = TRUE)), "no prevalence fit may use a random intercept with <4 samples per group")
expect(sum(!is.na(r$tab$qval[r$tab$model == "prevalence"])) > 50, "probing_depth varies within subjects: prevalence must be estimated")
pd <- r$tab

# 1b. Numeric subject IDs (1..20) are a grouping label too: same fits as the text IDs. maaslin3 z-scores numeric
#     metadata, and a numeric random effect used to crash in fitting_wrap_up ("only 0's may be mixed with negative subscripts").
#     (fix round 3) Their groups are in numeric order, as factor() and 0671b00 put them, which is the order of the text IDs
#     subj01 ... subj20: the same table byte for byte in columns 1-10 (those of 0671b00); lme4's last digits depend on it
num <- fixture
num$subject_ID <- as.integer(sub("subj", "", num$subject_ID))
r <- run_ca("probing_depth", random = "subject_ID", name = "pd_num", mapping = write_map(num, "num_ids.txt"))
expect(r$status == 0, failed("numeric subject IDs", r))
cols10 <- function(name) vapply(strsplit(readLines(file.path(tmp, paste0(name, ".tsv"))), "\t", fixed = TRUE), function(f) paste(f[1:10], collapse = "\t"), "")
expect(identical(cols10("pd_num"), cols10("pd")), "numeric subject IDs must give the table of the text IDs, byte for byte in columns 1-10")

# 2. Review Focus 2: NA in a covariate (3 missing ages) -> complete cases, and the log says how many were dropped
r <- run_ca("probing_depth", covariates = "age,smoking", random = "subject_ID", name = "cov")
expect(r$status == 0, failed("covariates", r))
expect(all(r$tab$N == 57), "samples with a missing covariate must be dropped (N = 57)")
expect(any(grepl("n = 57 (3 dropped: missing age)", r$log, fixed = TRUE)), "log must report 'n = 57 (3 dropped: missing age)'")
expect(anyDuplicated(r$tab[, c("Feature", "model")]) == 0, "covariate associations must not be reported")
expect(bh_within(r$tab), "with covariates, qval must still be BH over the variable's own rows")
# age and smoking are constant within subjects, so the per-subject fixed effects absorb them; probing_depth stays estimable
expect(sum(!is.na(r$tab$qval[r$tab$model == "prevalence"])) > 50, "subject-level covariates must not remove the prevalence estimates")

# 2b. FDR over the reported family: a pure-noise variable next to a covariate with many associations (Env) must not
#     borrow the covariate's small p-values. Pooled BH (maaslin3's qval_individual) gave 5 rows with q < 0.1 here.
set.seed(7)
noise <- fixture
noise$noise <- round(rnorm(nrow(noise)), 3)
r <- run_ca("noise", covariates = "Env", name = "noise", mapping = write_map(noise, "noise.txt"))
expect(r$status == 0, failed("noise variable", r))
expect(!any(r$tab$qval < 0.1, na.rm = TRUE), sprintf("a pure-noise variable has %d rows with q < 0.1", sum(r$tab$qval < 0.1, na.rm = TRUE)))
expect(bh_within(r$tab), "qval must be BH over the noise variable's own rows")

# 2c. Fewer than 4 samples per subject (2 subject IDs missing, n = 58): the prevalence model uses subject_ID as a fixed
#     effect. With a logistic random intercept feat022 (not planted) had prevalence coef 4.2 per SD and q = 0.011.
sna <- fixture
sna$subject_ID[c(3, 7)] <- NA
r <- run_ca("probing_depth", random = "subject_ID", name = "small_re", mapping = write_map(sna, "subj_na.txt"))
expect(r$status == 0, failed("small random-effect groups", r))
expect(all(r$tab$N == 58), "samples without a subject_ID must be dropped (N = 58)")
expect(any(grepl(small_re_note, r$log, fixed = TRUE)), "log must say that the prevalence model uses subject_ID as a fixed effect")
expect(!any(grepl("<4 average observations", r$tab$error, fixed = TRUE)), "no prevalence fit may use a random intercept with <4 samples per group")
f22 <- r$tab[r$tab$Feature == "feat022" & r$tab$model == "prevalence", ]
expect(nrow(f22) == 1 && !isTRUE(f22$qval < 0.25), "feat022 must not be a prevalence association")
expect(!grepl("feat022", r$svg, fixed = TRUE), "feat022 must not be plotted")

# 2d. A variable that is constant within subjects (smoking) has no prevalence estimate once subject_ID is a fixed
#     effect in the prevalence model; its abundance rows are still estimated with the random intercept.
r <- run_ca("smoking", random = "subject_ID", name = "subject_level")
expect(r$status == 0, failed("subject-level variable", r))
pr <- r$tab[r$tab$model == "prevalence", ]
expect(nrow(pr) > 0 && all(is.na(pr$coef) & is.na(pr$pval) & is.na(pr$qval)), "smoking must have no prevalence estimate")
expect(all(grepl("^Not estimable: smoking does not vary within subject_ID groups", pr$error)), "the error column must say why")
expect(sum(!is.na(r$tab$qval[r$tab$model == "abundance"])) > 50, "smoking abundance rows must still be estimated")
expect(any(grepl("smoking (yes vs no) does not vary within subject_ID groups", r$log, fixed = TRUE)), "the log must say that smoking has no prevalence estimate")
expect(grepl("no prevalence estimates: see the table", r$svg, fixed = TRUE), "the plot must say that smoking has no prevalence estimate")
expect(any(grepl("smoking, prevalence model: 0 features tested", r$log, fixed = TRUE)), "the log must not count untested prevalence rows")

# 2e. samples without reads are left out, and the log names them (S06 has no age either): the table is that of the input
#     without them. MaAsLin 3 keeps such a sample, and its prevalence model then takes every feature as absent from it
zt <- read.delim(tsv, skip = 1, check.names = FALSE); zt[c("S06", "S10")] <- 0
write_tsv <- function(x, name) { f <- file.path(tmp, name); write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE); f }
r <- run_ca("condition", covariates = "age", name = "zero", table = write_tsv(zt, "zero_table.tsv"))
r2 <- run_ca("condition", covariates = "age", name = "part", table = write_tsv(zt[!names(zt) %in% c("S06", "S10")], "part_table.tsv"))
expect(r$status == 0 && r2$status == 0, failed("samples without reads", if (r$status) r else r2))
expect(any(r$log == "n = 56 (2 with zero counts: S06, S10; 2 dropped: missing age)") && identical(r$tab, r2$tab),
       paste("samples without reads must be left out and named; got:", grep("^n = ", r$log, value = TRUE), "- N in the table:", paste(unique(r$tab$N), collapse = ", ")))

# 2f. a sample with two rows in the mapping file stops with its name, because nothing says which row counts
l <- readLines(map); twice <- file.path(tmp, "twice.txt"); writeLines(c(l, sub("^S02", "S01", l[3])), twice)
r <- run_ca("condition", mapping = twice, name = "twice")
expect(r$status != 0 && any(grepl("Samples with more than one row in the mapping file: S01. Keep one row for each sample.", r$stderr, fixed = TRUE)) && is.null(r$tab),
       paste("two rows for S01 must stop the job, got:", paste(tail(r$stderr, 3), collapse = " ")))

# 3. Review Focus 1: a name that is not a mapping-file column stops with the column and the config key
bad <- list(variables = c("not_a_col", "", ""), covariates = c("probing_depth", "age,not_a_col", ""),
            random_effect = c("probing_depth", "", "not_a_col"))
for (key in names(bad)) {
  a <- bad[[key]]
  r <- run_ca(a[1], covariates = a[2], random = a[3], name = "bad")
  expect(r$status != 0, paste("unknown column in", key, "should fail"))
  expect(any(grepl("not_a_col", r$stderr, fixed = TRUE)) && any(grepl(paste0("clinical_association: ", key), r$stderr, fixed = TRUE)),
         paste("error must name the column and clinical_association:", key))
  expect(is.null(r$tab) && is.null(r$svg), "no output on error")
}

# 4. categorical variable with 3 levels: one row per level against the reference (first level), planted DA found
r <- run_ca("condition", name = "cond")
expect(r$status == 0, failed("condition", r))
expect(setequal(r$tab$contrast, c("B vs A", "C vs A")), "condition rows must be 'B vs A' and 'C vs A'")
b <- r$tab[r$tab$model == "abundance" & r$tab$contrast == "B vs A", ]
expect(sum(b$Feature %in% genus(1:10) & b$qval < 0.1, na.rm = TRUE) >= 8, "features 1-10 (4x in B) should have q < 0.1 for B vs A")

# 4a. A level in two lines and one with a tab in it, each after a double quote, as Excel writes them: the rows of B and C, under the new names. MaAsLin 3
#     writes a double quote as \", also before a line end or a tab, into the table that the script reads, and the second level ends in a backslash.
#     The colon in the second level separates no terms.
#     An accent must do no harm there in a C locale either. In our own table, each row is in one line
odd <- file.path(tmp, "odd_levels.txt"); writeLines(gsub("\tC\t", "\t\"C: 1\"\"\tx\\\"\t", gsub("\tB\t", "\t\"B\u00e9 6\"\"\n\"\"x\"\"\"\t", readLines(map), fixed = TRUE), fixed = TRUE), odd, useBytes = TRUE)
in_c <- function(script, args) { f <- tempfile(); list(status = system2("Rscript", c("--vanilla", shQuote(script), args), stdout = f, stderr = f, env = c(r_libs_env(), "LC_ALL=C")), stdout = character(), stderr = readLines(f, warn = FALSE)) }
for (run in c(run_script, in_c)) {
  q <- run_ca("condition", name = "odd_levels_out", mapping = odd, run = run); expect(q$status == 0, failed("levels with double quotes", q))
  expect(identical(q$tab$contrast, unname(c("B vs A" = "B\u00e9 6\" \"x\" vs A", "C vs A" = "C: 1\" x\\ vs A")[r$tab$contrast])) && identical(q$tab[names(q$tab) != "contrast"], r$tab[names(r$tab) != "contrast"]),
         paste("levels with double quotes must give the rows of B and C", if (identical(run, in_c)) "in a C locale", ";", nrow(q$tab), "rows instead of", nrow(r$tab)))
}
# Two levels that differ only by the line end stay two levels, next to a reference level in two lines
odd <- file.path(tmp, "alike_levels.txt"); writeLines(gsub("\tC\t", "\t\"B\nx\"\t", gsub("\tB\t", "\tB x\t", gsub("\tA\t", "\t\"A\nx\"\t", readLines(map), fixed = TRUE), fixed = TRUE), fixed = TRUE), odd)
q <- run_ca("condition", name = "alike_levels_out", mapping = odd); expect(q$status == 0, failed("two levels that differ only by a line end", q))
expect(identical(q$tab$contrast, unname(c("B vs A" = "B x vs A x", "C vs A" = "B x.1 vs A x")[r$tab$contrast])) && identical(q$tab[names(q$tab) != "contrast"], r$tab[names(r$tab) != "contrast"]), "two levels that differ only by a line end must stay two levels")

# 4b. A row that MaAsLin 3 flags in the error column keeps its q-value in the table but is neither counted nor plotted.
#     feat030 is made about 17x more abundant in B and present in 16/20 B samples against 6/20 in A and in C, so its
#     prevalence row (B vs A) has q < 0.1 and the note "Prevalence association possibly induced by stronger abundance
#     association".
l <- readLines(tsv)
ids <- strsplit(l[grep("^#OTU ID", l)], "\t", fixed = TRUE)[[1]][-1]
grp <- fixture$condition[match(ids, fixture[[1]])]
i <- grep("^feat030\t", l)
v <- as.numeric(strsplit(l[i], "\t", fixed = TRUE)[[1]][-1])
inB <- which(grp == "B"); inA <- which(grp == "A"); inC <- which(grp == "C")
v[inB] <- 2000; v[inB[1:4]] <- 0; v[inA[7:20]] <- 0; v[inC[7:20]] <- 0
l[i] <- paste(c("feat030", v), collapse = "\t")
flagged_tsv <- file.path(tmp, "feat030_shifted_table.tsv")  # not "flagged.tsv": run_ca(name = "flagged") writes there
writeLines(l, flagged_tsv)
r <- run_ca("condition", name = "flagged", table = flagged_tsv)
expect(r$status == 0, failed("flagged rows", r))
fl <- r$tab[r$tab$Feature == "feat030" & r$tab$model == "prevalence" & r$tab$contrast == "B vs A", ]
expect(nrow(fl) == 1 && isTRUE(fl$qval < 0.25) && grepl("possibly induced by stronger abundance", fl$error, fixed = TRUE),
       "fixture: feat030's prevalence row (B vs A) should be flagged with q < 0.25")
expect(any(grepl("condition, prevalence model: [0-9]+ features tested; associations with q < 0.1: 0, with q < 0.25: 0 \\(1 more with q < 0.25 left out", r$log)),
       "the log must not count the flagged row, and must say that one was left out")
expect(!grepl("prevalence: B vs A", r$svg, fixed = TRUE) && grepl("abundance: B vs A", r$svg, fixed = TRUE),
       "the flagged prevalence row must not be plotted")

# 5. nothing with q < 0.25: the table and a plot with a note are still written
r <- run_ca("age", name = "age")
expect(r$status == 0, failed("age", r))
expect(all(r$tab$N == 57), "age has 3 missing values")
expect(!any(r$tab$qval < 0.25, na.rm = TRUE), "the fixture has no age association")
expect(!is.null(r$svg) && grepl("No features with q", r$svg, fixed = TRUE), "empty plot must say that no feature passed")

# 5a. Long names: the title takes two lines, with features and without, and the headings of the panels leave room for the names beside them (read_plot() looks at each line)
long <- fixture; long$condition <- c(A = "mild chronic periodontitis", B = "moderate chronic periodontitis", C = "severe chronic periodontitis")[long$condition]
names(long)[match(c("condition", "age"), names(long))] <- c("periodontal diagnosis at the first visit", "age at the first visit of the study, in whole years")
long_tsv <- file.path(tmp, "long_names_table.tsv"); writeLines(sub("g__Genus", "g__Genus_that_the_database_has_no_name_for_", readLines(tsv), fixed = TRUE), long_tsv)
for (v in c("periodontal diagnosis at the first visit", "age at the first visit of the study, in whole years")) {
  r <- run_ca(v, name = "long_names", mapping = write_map(long, "long_names.txt"), table = long_tsv); expect(r$status == 0 && !is.null(r$svg), failed(v, r))
}

# 5b. A name in the plot says which taxon is meant among all of the table, also when the other one with the same genus and species has no association
two <- sub("g__.*$", "g__uncultured; s__bacterium", genus(c(17, 40))); l <- readLines(tsv); for (i in 1:2) { at <- startsWith(l, paste0(c(genus(17), "feat040")[i], "\t")); expect(sum(at) == 1, "the table must have the two taxa"); l[at] <- sub("^[^\t]*", two[i], l[at]) }
two_tsv <- file.path(tmp, "two_names_table.tsv"); writeLines(l, two_tsv)
r <- run_ca("probing_depth", name = "two_names", table = two_tsv); q <- function(f) min(r$tab$qval[r$tab$Feature == f], na.rm = TRUE)
expect(r$status == 0 && all(two %in% r$tab$Feature) && q(two[1]) < 0.25 && q(two[2]) >= 0.25, failed("two taxa with the same genus and species", r))
expect(grepl("f__Family17; g__uncultured; s__bacterium", r$svg, fixed = TRUE), "the plot must say which of the two taxa with the same genus and species it shows")

# 6. min_prevalence filters rare features; a threshold no feature can pass stops with the config key
r <- run_ca("probing_depth", prev = "0.5", name = "prev")
expect(r$status == 0, failed("min_prevalence 0.5", r))
expect(!(genus(14) %in% r$tab$Feature) && genus(13) %in% r$tab$Feature, "feature 14 (in 22 of 60 samples) must be filtered at 0.5")
r <- run_ca("probing_depth", prev = "1", name = "prev1")
expect(r$status != 0 && any(grepl("clinical_association: min_prevalence", r$stderr, fixed = TRUE)), "min_prevalence 1 must stop")

# 7. misconfigurations stop with a message: random effect also a covariate, a constant variable, one sample per group
r <- run_ca("probing_depth", covariates = "subject_ID", random = "subject_ID", name = "dup")
expect(r$status != 0 && any(grepl("subject_ID", r$stderr, fixed = TRUE)), "random effect listed as a covariate must stop")
r <- run_ca("neg_control", name = "const")  # "no" in every sample of the main fixture
expect(r$status != 0 && any(grepl("fewer than 2 distinct values", r$stderr, fixed = TRUE)), "a constant variable must stop")
r <- run_ca("probing_depth", random = "#SampleID", name = "single")
expect(r$status != 0 && any(grepl("one sample per level", r$stderr, fixed = TRUE)), "a random effect without repeated samples must stop")

# 8. column names that are not valid R names (spaces, brackets) work: maaslin3 only sees renamed columns. The rule puts the variable's name into the names of
#    the files, where a single % was a page number to svglite; and the text of a grouping was split at the colon in a column's name
odd <- file.path(tmp, "odd_names.txt")
l <- readLines(map)
l[1] <- sub("subject_ID", "Patient: ID", sub("smoking", "smoking status", sub("probing_depth", "BOP (%)", l[1], fixed = TRUE), fixed = TRUE), fixed = TRUE)
writeLines(l, odd)
odd_names <- run_ca("BOP (%)", covariates = "age,smoking status", random = "Patient: ID", name = "BOP (%)", mapping = odd)
expect(odd_names$status == 0 && !is.null(odd_names$svg), failed("column names with spaces, a % and a colon", odd_names))
expect(nrow(odd_names$tab) == 240 && all(grepl("^per SD", odd_names$tab$contrast)), "renamed columns: expected 120 features x 2 models")

# 9. The rule itself, run by Snakemake (local R, no conda) with an empty random_effect, and for "age" (both the variable
#    and the only covariate) empty covariates too. Snakemake's :q leaves an empty value unquoted, so a "-c {...:q}"
#    command stopped with 'short flag "c" requires an argument'. Only the clinical rules run: the feature table and
#    the mapping file are put in place, as rules filter_biom and the user would.
smk <- find_program("FALAPHYL_SNAKEMAKE", "snakemake")
if (!nzchar(smk)) {
  skip("test_clinical.R part 9 (the rule)", "snakemake", "FALAPHYL_SNAKEMAKE")
} else {
  wd <- file.path(tmp, "rule")
  dir.create(file.path(wd, "data", "tsv"), recursive = TRUE)
  file.copy(file.path(root, "workflow"), wd, recursive = TRUE)
  file.copy(file.path(root, "data", "falaphyl.yaml"), file.path(wd, "data"))
  file.copy(map, file.path(wd, "data", "test.txt"))
  file.copy(tsv, file.path(wd, "data", "tsv", "test.tsv"))
  smk_out <- file.path(tmp, "snakemake.txt")
  status <- system2(smk, c("-s", shQuote(file.path(wd, "workflow", "snakefile")), "-d", shQuote(wd), "--cores", "2", "clinical",
                           "--allowed-rules", "clinical_association", "clinical",
                           "--configfile", shQuote(file.path(root, "tests", "falaphyl_test.yaml")),
                           "--config", shQuote('clinical_association={variables: [visit, age], covariates: [age], random_effect: "", formula: ""}')),   # the test config has a formula
                    stdout = smk_out, stderr = smk_out,
                    env = c(r_libs_env(), paste0("PATH=", shQuote(paste(R.home("bin"), Sys.getenv("PATH"), sep = ":")))))
  rule_log <- function(v) {
    f <- file.path(wd, "data", "logs", paste0("clinical–test–", v, ".txt"))
    if (file.exists(f)) readLines(f, warn = FALSE) else character()
  }
  expect(status == 0, paste("snakemake clinical failed:", paste(c(tail(readLines(smk_out, warn = FALSE), 8), rule_log("visit"), rule_log("age")), collapse = " | ")))
  for (v in c("visit", "age")) {
    expect(file.exists(file.path(wd, "data", "clinical", "test", paste0(v, "_associations.tsv"))) &&
           file.exists(file.path(wd, "data", "plots", "clinical_test", paste0(v, "_top.svg"))), paste("rule outputs missing for", v))
    expect(!any(grepl("requires an argument", rule_log(v), fixed = TRUE)), paste("empty option swallowed the next flag for", v))
  }
  # visit is adjusted for age (3 missing): the covariate reached the script
  expect(any(grepl("n = 57 (3 dropped: missing age)", rule_log("visit"), fixed = TRUE)), "visit must be adjusted for the covariate age")
  # (Task 11d) the formula reaches the script as --formula=...; formula next to covariates stops at parse time
  dry <- function(cfg) {
    o <- suppressWarnings(system2(smk, c("-s", shQuote(file.path(wd, "workflow", "snakefile")), "-d", shQuote(wd), "--cores", "1", "-n", "-p", "-F", "clinical",
                                       "--allowed-rules", "clinical_association", "clinical",
                                       "--configfile", shQuote(file.path(root, "tests", "falaphyl_test.yaml")), "--config", shQuote(cfg)),
                                  stdout = TRUE, stderr = TRUE, env = c(r_libs_env(), paste0("PATH=", shQuote(paste(R.home("bin"), Sys.getenv("PATH"), sep = ":"))))))
    list(status = if (is.null(attr(o, "status"))) 0 else attr(o, "status"), out = o)
  }
  d <- dry('clinical_association={variables: [visit], covariates: [], random_effect: "", formula: "age + (1 | subject_ID)"}')   # --config merges into the test config's block
  expect(d$status == 0 && any(grepl("-v visit --formula='age + (1 | subject_ID)' --covariates= --random_effect= -p", d$out, fixed = TRUE)),
         paste("the formula must reach the script:", paste(tail(d$out, 5), collapse = " | ")))
  d <- dry('clinical_association={variables: [visit], covariates: [age], formula: "smoking"}')
  expect(d$status != 0 && any(grepl('Config key clinical_association: set either formula, or covariates and random_effect, not both; e.g. formula: "age + smoking + (1 | subject_ID)".', d$out, fixed = TRUE)),
         paste("formula next to covariates must stop at parse time:", paste(tail(d$out, 5), collapse = " | ")))
  d <- dry('clinical_association={variables: [visit], covariates: [], random_effect: "", formula: "log(age) + s(age)"}')
  expect(d$status != 0 && any(grepl("Config key clinical_association: s(age) is a smooth term of mgcv, which MaAsLin 3 cannot fit", d$out, fixed = TRUE)),
         paste("s() must stop at parse time:", paste(tail(d$out, 5), collapse = " | ")))
  # an unknown setting stops too: random is the name that alpha_models uses
  known <- "The settings are: variables, covariates, formula, random_effect, min_prevalence."
  for (cs in list(c("{random: subject_ID}", "unknown setting 'random' (did you mean 'random_effect'?)."), c("{variable: [visit]}", "unknown setting 'variable' (did you mean 'variables'?)."))) {
    d <- dry(paste0("clinical_association=", cs[1]))
    expect(d$status != 0 && any(d$out == paste("Config key clinical_association:", cs[2], known)), paste(cs[1], "must stop at parse time:", paste(tail(d$out, 5), collapse = " | ")))
  }
  d <- dry("clinical_association=visit")
  expect(d$status != 0 && any(d$out == "Config key clinical_association must be a block of settings (variables, covariates, formula, random_effect, min_prevalence), got 'visit'."),
         paste("text instead of the block must stop at parse time:", paste(tail(d$out, 5), collapse = " | ")))
}

# 10. (Task 11d) the formula: the legacy keys are read as the formula `age` + `smoking` + (1 | `subject_ID`), so the
#     same formula gives the same table; the table gains a last column, term
run_cf <- function(variable, formula, name = "f", mapping = map, covariates = "", table = tsv) {
  out <- file.path(tmp, paste0(name, ".tsv")); svg <- file.path(tmp, paste0(name, ".svg")); unlink(c(out, svg))
  r <- run_script(ca, c("-i", shQuote(table), "-m", shQuote(mapping), "-v", shQuote(variable), paste0("--formula=", shQuote(formula)),
                        "-c", shQuote(covariates), "-o", shQuote(out), "-s", shQuote(svg), "-x", "8", "-y", "6"))
  r$log <- c(r$stdout, r$stderr)
  r$tab <- if (file.exists(out)) read.delim(out, check.names = FALSE, quote = "", stringsAsFactors = FALSE) else NULL
  r$svg <- read_plot(svg)
  r
}
r1 <- run_ca("probing_depth", covariates = "age,smoking", random = "subject_ID", name = "leg")
r2 <- run_cf("probing_depth", "age + smoking + (1 | subject_ID)", name = "frm")
expect(r1$status == 0 && r2$status == 0, failed("10: the legacy keys and the formula", if (r1$status) r1 else r2))
expect(identical(colnames(r2$tab), c(cols, "contrast", "error", "term")) && all(r2$tab$term == "probing_depth"), "10: 11 columns, term last")
expect(identical(r1$tab[, 1:10], r2$tab[, 1:10]), "10: the formula age + smoking + (1 | subject_ID) must give the legacy table, to the last bit")
expect(identical(r1$tab[, 1:10], odd_names$tab[, 1:10]), "10: and so must the columns with other names (part 8)")

# 11. an interaction with the variable is a term of its own: its rows, contrasts and q-values (BH within each term). A level of the partner in two lines
#     must not cut these rows, and a colon in it separates no terms
two <- file.path(tmp, "partner.txt"); writeLines(gsub("\tyes\t", "\t\"yes:\nnow\"\t", readLines(map), fixed = TRUE), two)
r <- run_cf("probing_depth", "smoking + probing_depth:smoking + (1 | subject_ID)", name = "ix", mapping = two)
expect(r$status == 0, failed("11: probing_depth:smoking", r))
expect(identical(unique(r$tab$term[r$tab$model == "abundance"]), c("probing_depth", "probing_depth:smoking")), "11: the main effect first, then the interaction")
expect(all(grepl("^per SD \\([0-9.]+\\) at smoking = no \\(reference\\)$", r$tab$contrast[r$tab$term == "probing_depth"])) &&
       all(grepl("^per SD \\([0-9.]+\\), by smoking \\(yes: now vs no\\)$", r$tab$contrast[r$tab$term == "probing_depth:smoking"])), "11: the contrasts name the reference and the partner")
expect(all(vapply(unique(r$tab$term), function(t) bh_within(r$tab[r$tab$term == t, ]), logical(1))), "11: q-values are BH within each term")
expect(any(startsWith(r$log, "probing_depth:smoking, abundance model: 120 features tested")), "11: the log counts the interaction's associations")

# 11b. a basis such as poly(age, 2) is one term of the formula and several columns of MaAsLin 3's model: the rows of an interaction must still be its own. The same
#      model with the columns of the basis in the mapping file gives the same coefficients
pm <- fixture; k <- !is.na(pm$age); pm$p1 <- pm$p2 <- NA; pm[k, c("p1", "p2")] <- poly(pm$age[k], 2)[, 1:2]; pm <- write_map(pm, "basis.txt")
rows_of <- function(r, term, by) { x <- r$tab[r$tab$term %in% term, ]; x$at <- if (is.null(by)) x$contrast else sub(by[1], by[2], x$contrast); x[order(x$model, x$Feature, x$at), c("Feature", "model", "at", "coef", "pval")] }
for (cs in list(list(v = "smoking", f = "smoking * condition + %s + batch", term = "smoking:condition", want = c("yes vs no, by condition (B vs A)", "yes vs no, by condition (C vs A)")),
                list(v = "condition", f = "condition + %s + smoking + condition:smoking", term = "condition:smoking", want = c("B vs A, by smoking (yes vs no)", "C vs A, by smoking (yes vs no)")))) {
  r1 <- run_cf(cs$v, sprintf(cs$f, "poly(age, 2)"), name = "basis", mapping = pm); r2 <- run_cf(cs$v, sprintf(cs$f, "p1 + p2"), name = "columns", mapping = pm)
  expect(r1$status == 0 && r2$status == 0, failed(paste("11b:", cs$f), if (r1$status) r1 else r2))
  expect(setequal(r1$tab$contrast[r1$tab$term == cs$term], cs$want), paste("11b: next to poly(age, 2),", cs$term, "has the rows of another term:", paste(unique(r1$tab$contrast[r1$tab$term == cs$term]), collapse = " | ")))
  expect(isTRUE(all.equal(rows_of(r1, cs$term, NULL), rows_of(r2, cs$term, NULL), check.attributes = FALSE, tolerance = 1e-5)), paste("11b: next to poly(age, 2),", cs$term, "must have the coefficients of the model with its columns"))
}
# the interaction with the basis itself: a row for each of its columns
r1 <- run_cf("condition", "condition * poly(age, 2) + smoking", name = "basis", mapping = pm); r2 <- run_cf("condition", "condition * (p1 + p2) + smoking", name = "columns", mapping = pm)
expect(r1$status == 0 && r2$status == 0, failed("11b: condition * poly(age, 2)", if (r1$status) r1 else r2))
expect(setequal(r1$tab$contrast[r1$tab$term == "condition:poly(age, 2)"], outer(c("B", "C"), 1:2, function(l, j) sprintf("%s vs A, by poly(age, 2) (basis column %d)", l, j))), paste("11b: the contrasts of condition:poly(age, 2):", paste(unique(r1$tab$contrast), collapse = " | ")))
sd_of <- vapply(1:2, function(j) stats::sd(poly(fixture$age[k], 2)[, j]), 0)   # p1 and p2 are per SD, the columns of a basis are as computed
a <- rows_of(r1, "condition:poly(age, 2)", c(", by .*basis column ([12])\\)$", " p\\1")); b <- rows_of(r2, c("condition:p1", "condition:p2"), c(", by (p[12]) .*$", " \\1"))
expect(isTRUE(all.equal(a[1:3], b[1:3], check.attributes = FALSE)), "11b: the same rows for the basis and for its columns")
expect(isTRUE(all.equal(a$coef * sd_of[as.integer(sub(".* p", "", a$at))], b$coef, tolerance = 1e-4)), "11b: condition:poly(age, 2) must have the coefficients of its columns")
# 11c. an interaction without the partner's own term: R gives each level of the variable its own effect of the partner, so these rows compare no levels
r1 <- run_cf("condition", "condition + condition:probing_depth", name = "within"); r2 <- run_cf("condition", "condition * probing_depth", name = "between")
expect(r1$status == 0 && r2$status == 0, failed("11c: condition:probing_depth", if (r1$status) r1 else r2))
by_level <- function(r, p) { x <- r$tab[r$tab$term == "condition:probing_depth" & r$tab$model == "abundance" & startsWith(r$tab$contrast, p), ]; x$coef[match(genus(1:120), x$Feature)] }
expect(identical(sort(unique(sub("\\(per SD, .*", "", r1$tab$contrast[r1$tab$term == "condition:probing_depth"]))), paste0("within ", c("A", "B", "C"), ", by probing_depth ")),
       paste("11c: the contrasts must say that these are the effects within a level:", paste(unique(r1$tab$contrast), collapse = " | ")))
expect(isTRUE(all.equal(by_level(r1, "within B") - by_level(r1, "within A"), by_level(r2, "B vs A"), tolerance = 1e-3)), "11c: the difference of two of them is the row `B vs A` of condition * probing_depth")
# 11d. with fewer than 4 samples per person, the prevalence model compares samples of the same person only (2c). A person has one age, so its effect within a level has no prevalence
#      estimate. Together these columns are age, which no person varies in: MaAsLin 3 left one of them out, and `within A` had the difference between A and C
few <- read.delim(tsv, skip = 1, check.names = FALSE); few <- few[rowMeans(few[-1] > 0) < 0.95, ][1:30, ]; write.table(few, file.path(tmp, "few.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); few <- file.path(tmp, "few.tsv")
no_estimate <- function(x) nrow(x) > 0 && all(is.na(x$coef) & is.na(x$stderr) & is.na(x$pval) & is.na(x$qval) & grepl("^Not estimable: ", x$error))
estimated <- function(x) nrow(x) > 0 && mean(!is.na(x$coef) & !is.na(x$qval)) > 0.5
shown <- function(x) paste(unique(paste(x$contrast, x$error, sep = " - ")), collapse = " | ")
r <- run_cf("condition", "condition + condition:age + (1 | subject_ID)", name = "within_age", table = few)
expect(r$status == 0, failed("11d: condition + condition:age", r))
of_age <- r$tab$term == "condition:age"; prev <- r$tab$model == "prevalence"
expect(no_estimate(r$tab[of_age & prev, ]), paste("11d: the effects of age within the levels must have no prevalence estimate:", shown(r$tab[of_age & prev, ])))
expect(estimated(r$tab[of_age & !prev, ]) && estimated(r$tab[!of_age & prev, ]) && !any(grepl("^Not estimable", r$tab$error[!(of_age & prev)])), "11d: the abundance rows, and B and C against A in the same persons, have estimates")
expect(any(startsWith(r$log, "condition:age has no prevalence estimate in 3 of its 3 rows per feature: the prevalence model compares samples within subject_ID groups only, and these rows are differences between subject_ID groups")), paste("11d: the log must say so:", paste(grep("estimate", r$log, value = TRUE), collapse = " | ")))
# 11e. an ordered partner: R codes it as trends (linear, quadratic ...), so the variable's own rows held the mean over its levels, under the text `at stage = d1`. Its levels are compared with the first one, as those of any text column
st <- fixture; st$stage <- paste0("d", 1 + seq_len(nrow(st)) %% 4); st <- write_map(st, "stage.txt")
r1 <- run_cf("condition", "condition * as.ordered(stage)", name = "ordered", mapping = st, table = few); r2 <- run_cf("condition", "condition * stage", name = "stage", mapping = st, table = few)
expect(r1$status == 0 && r2$status == 0, failed("11e: condition * as.ordered(stage)", if (r1$status) r1 else r2))
plain <- r1$tab; plain[c("contrast", "term")] <- lapply(plain[c("contrast", "term")], gsub, pattern = "as.ordered(stage)", replacement = "stage", fixed = TRUE)
expect(identical(plain, r2$tab), paste("11e: condition * as.ordered(stage) must give the table of condition * stage:", paste(unique(r1$tab$contrast), collapse = " | ")))
# 11f. with a larger interaction in the model, the rows of a smaller one hold at one value of the third column, and say so
for (cs in list(list(f = "condition * smoking * probing_depth", want = paste(c("B", "C"), "vs A, by smoking (yes vs no) at probing_depth = mean")),
                list(f = "condition:smoking + condition:smoking:probing_depth", want = paste0("within ", c("A", "B", "C"), ", by smoking (yes vs no) at probing_depth = 0")))) {
  r <- run_cf("condition", cs$f, name = "three", table = few); expect(r$status == 0, failed(paste("11f:", cs$f), r))
  got <- split(r$tab$contrast, r$tab$term)
  expect(setequal(got[["condition:smoking"]], cs$want), paste0("11f: ", cs$f, ": ", paste(unique(got[["condition:smoking"]]), collapse = " | ")))
  expect(length(got[["condition:smoking:probing_depth"]]) > 0 && !any(grepl(" at ", got[["condition:smoking:probing_depth"]], fixed = TRUE)), paste0("11f: ", cs$f, ": the largest interaction has no third column: ", paste(unique(got[["condition:smoking:probing_depth"]]), collapse = " | ")))
}
# Next to its own square in the interaction, the effect of a number is its slope at 0 only, so the row must say so, and the row of the square, which is the same everywhere, must not
for (cs in list(c("condition * (age + I(age^2))", "age", "I(age^2)", " at age = 0"), c("condition * (I(age - 50) + I((age - 50)^2))", "I(age - 50)", "I((age - 50)^2)", " at I(age - 50) = 0"), c("condition * (I(age^2) + I(age^3))", "I(age^2)", "I(age^3)", " at age = 0"))) {
  r <- run_cf("condition", cs[1], name = "square", table = few); expect(r$status == 0, failed(paste("11f:", cs[1]), r)); got <- split(r$tab$contrast, r$tab$term)
  expect(length(got[[paste0("condition:", cs[2])]]) > 0 && all(endsWith(got[[paste0("condition:", cs[2])]], paste0(")", cs[4]))) && length(got[[paste0("condition:", cs[3])]]) > 0 && !any(grepl(" at ", got[[paste0("condition:", cs[3])]], fixed = TRUE)),
         paste0("11f: ", cs[1], ": only the row of ", cs[2], " holds", cs[4], ": ", paste(unique(unlist(got[-1])), collapse = " | ")))
}
# 11g. MaAsLin 3 fits the abundance model of a feature in the samples that have it. No non-smoker of B has the features `gap`: there, B against A in non-smokers cannot be told from the
#      interaction. MaAsLin 3 left the interaction out, so the row `B vs A at smoking = no` had the number of the smokers. Such a row has no number now, and MaAsLin 3 does not count it in
#      the median coefficient against which it tests the others
gaps <- read.delim(tsv, skip = 1, check.names = FALSE); reads <- as.matrix(gaps[-1]); rownames(reads) <- gaps[[1]]; who <- fixture[match(colnames(reads), fixture[[1]]), ]; B <- who$condition == "B"
gap <- setdiff(rownames(reads), planted)[1:40]; reads[gap, B & who$smoking == "no"] <- 0; reads[gap, B & who$smoking == "yes"] <- 40 * reads[gap, B & who$smoking == "yes"]
write_reads <- function(x, name) { f <- file.path(tmp, name); write.table(data.frame(ID = rownames(x), x, check.names = FALSE), f, sep = "\t", quote = FALSE, row.names = FALSE); f }
r <- run_cf("condition", "condition * smoking", name = "gaps", table = write_reads(reads, "gaps.tsv")); expect(r$status == 0, failed("11g: condition * smoking", r))
ab <- r$tab[r$tab$model == "abundance", ]; at_no <- ab[ab$contrast == "B vs A at smoking = no (reference)", ]
expect(no_estimate(at_no[at_no$Feature %in% gap, ]), paste("11g: B vs A in non-smokers, of features that no non-smoker of B has:", shown(at_no[at_no$Feature %in% gap, ])))
share <- log2(t(t(reads) / colSums(reads))); share[!is.finite(share)] <- NA; who[c("condition", "smoking")] <- lapply(who[c("condition", "smoking")], factor)
own <- lapply(setNames(nm = unique(ab$Feature)), function(f) { fit <- summary(lm(share[f, ] ~ condition * smoking, who)); list(b = fit$coefficients, df = fit$df[2]) })
of_own <- function(x, name, what) vapply(x$Feature, function(f) if (name %in% rownames(own[[f]]$b)) own[[f]]$b[name, what] else NA_real_, 0)
right <- at_no[!at_no$Feature %in% gap, ]; C_rows <- ab[ab$contrast == "C vs A at smoking = no (reference)", ]
expect(isTRUE(all.equal(right$coef, unname(of_own(right, "conditionB", 1)), tolerance = 1e-5)) && isTRUE(all.equal(C_rows$coef, unname(of_own(C_rows, "conditionC", 1)), tolerance = 1e-5)) && !anyNA(C_rows$pval),
       "11g: the other rows keep their numbers, also C vs A of the features that no non-smoker of B has")
b <- of_own(at_no, "conditionB", 1); se <- of_own(at_no, "conditionB", 2); p_at <- function(m, k) 2 * pt(-abs(b[k] - m) / se[k], vapply(own[at_no$Feature[k]], `[[`, 0, "df")); k <- which(!at_no$Feature %in% gap)
off <- vapply(list(right = k, all = seq_along(b)), function(i) mean(abs(p_at(median(b[i][p_at(0, i) < 0.95]), k) - at_no$pval[k])), 0)
expect(off[["right"]] < 0.05 && off[["all"]] > 3 * off[["right"]], paste("11g: MaAsLin 3 must test the other rows against the median of the rows that have an estimate. Mean difference of the p-values from this median, and from that of all rows:", paste(signif(off, 2), collapse = ", ")))
expect(any(grepl("40 of 480 abundance rows have no number", r$log, fixed = TRUE)), paste("11g: the log must count them:", paste(grep("abundance rows", r$log, value = TRUE), collapse = " | ")))
# The same with a random intercept, and without an interaction: only non-smokers of A and smokers of B have the feature, so the effect of smoking is that of B
small <- reads[c(gap[1:6], setdiff(rownames(reads), gap)[1:30]), ]; small[gap[1:3], !(who$condition == "A" & who$smoking == "no" | B & who$smoking == "yes")] <- 0
small <- write_reads(small, "gaps_small.tsv")
r <- run_cf("condition", "condition * smoking + (1 | subject_ID)", name = "gaps_re", table = small); expect(r$status == 0, failed("11g: with (1 | subject_ID)", r))
at_no <- r$tab[r$tab$model == "abundance" & r$tab$contrast == "B vs A at smoking = no (reference)", ]
expect(no_estimate(at_no[at_no$Feature %in% gap[4:6], ]) && estimated(at_no[!at_no$Feature %in% gap, ]), paste("11g: with (1 | subject_ID):", shown(at_no)))
r <- run_cf("smoking", "condition", name = "gaps_plain", table = small); expect(r$status == 0, failed("11g: smoking + condition", r))
ab <- r$tab[r$tab$model == "abundance", ]
expect(no_estimate(ab[ab$Feature %in% gap[1:3], ]) && !anyNA(ab$coef[!ab$Feature %in% gap]), paste("11g: smoking next to condition:", shown(ab)))
# Only rows of the table lose their number, not those of the covariates, which nobody sees: MaAsLin 3 draws random numbers for its tests, so with fewer rows, the p-values of all others would be others (up to 7 %)
r <- run_cf("probing_depth", "condition * smoking + probing_depth * dna_conc", name = "gaps_draws", table = small); expect(r$status == 0, failed("11g: probing_depth * dna_conc next to condition * smoking", r))
alone <- file.path(tmp, "alone.R"); writeLines(c('suppressPackageStartupMessages(library(maaslin3)); a <- commandArgs(TRUE); x <- read.delim(a[1], check.names = FALSE); d <- as.data.frame(t(x[-1])); names(d) <- paste0("F", seq_along(d)); m <- read.delim(a[2], stringsAsFactors = TRUE); m <- m[match(rownames(d), m[[1]]), ]',
  'rownames(m) <- m[[1]]; for (v in c("probing_depth", "dna_conc")) m[[v]] <- as.vector(scale(m[[v]])); set.seed(1234); r <- maaslin3(input_data = d, input_metadata = m[c("probing_depth", "condition", "smoking", "dna_conc")], output = tempfile(), formula = "~ probing_depth + condition + smoking + dna_conc + condition:smoking + probing_depth:dna_conc", standardize = FALSE, min_prevalence = .1,',
  '  normalization = "TSS", transform = "LOG", plot_summary_plot = FALSE, plot_associations = FALSE, save_models = FALSE, cores = 1, verbosity = "ERROR")$fit_data_abundance$results', 'r <- r[r$name == "probing_depth:dna_conc", ]; writeLines(sprintf("%s\t%.10g", x[[1]][as.integer(sub("F", "", r$feature))], r$pval_individual), a[3])'), alone)
own <- file.path(tmp, "alone.txt"); r2 <- run_script(alone, shQuote(c(small, map, own))); expect(r2$status == 0, failed("11g: MaAsLin 3 alone", r2)); own <- read.delim(own, header = FALSE); ab <- r$tab[r$tab$model == "abundance" & r$tab$term == "probing_depth:dna_conc", ]; own <- own[match(ab$Feature, own$V1), "V2"]
expect(nrow(ab) == 36 && !anyNA(ab$pval) && isTRUE(all.equal(ab$pval, own, tolerance = 1e-5)), paste("11g: next to covariates that lose a row, the rows of probing_depth:dna_conc must have MaAsLin 3's own p-values:", paste(all.equal(ab$pval, own), collapse = " | ")))
# No sample of A, the reference level, has the features. With condition only in the interaction, R takes B as the reference there, so the row `at condition = A` had the slope in B
no_A <- reads[c(gap[1:6], setdiff(rownames(reads), gap)[1:30]), ]; no_A[gap[1:6], who$condition == "A"] <- 0; no_A <- write_reads(no_A, "gaps_no_A.tsv")
for (f in c("probing_depth:condition", "probing_depth:condition + (1 | subject_ID)")) {
  r <- run_cf("probing_depth", f, name = "gaps_ref", table = no_A); expect(r$status == 0, failed(paste("11g:", f), r)); ab <- r$tab[r$tab$model == "abundance", ]
  of_B <- ab$contrast == "per SD (0.935), by condition (B vs A)"   # the column that R leaves out: MaAsLin 3's own note
  expect(nrow(ab) == 108 && no_estimate(ab[ab$Feature %in% gap & !of_B, ]) && all(is.na(ab$coef[ab$Feature %in% gap])) && estimated(ab[!ab$Feature %in% gap, ]),
         paste0("11g: ", f, " and features that no sample of A has: ", shown(ab[ab$Feature %in% gap, ])))
}

# 12. group() is MaAsLin 3's joint test of the levels (no coefficient); ordered() compares successive levels
r <- run_cf("condition", "group(condition) + age", name = "grp")
expect(r$status == 0 && all(r$tab$term == "group(condition)") && all(is.na(r$tab$coef)) && all(r$tab$contrast == "joint test of A, B, C") &&
       grepl("joint tests of its levels", r$svg, fixed = TRUE), failed("12: group(condition)", r))
r <- run_cf("condition", "ordered(condition)", name = "ord")
expect(r$status == 0 && setequal(r$tab$contrast, c("B vs A", "C vs B")) && all(r$tab$term == "ordered(condition)"), failed("12: ordered(condition)", r))
# 12b. MaAsLin 3 puts group() and ordered() terms last and tests group() without the terms behind it: with a covariate as group(batch) or ordered(batch), the test of condition was not adjusted for it
rs <- lapply(c("batch", "group(batch)", "ordered(batch)"), function(b) run_cf("condition", paste("group(condition) +", b), name = "two", table = few))
expect(all(vapply(rs, function(r) r$status == 0 && identical(r$tab, rs[[1]]$tab), NA)), paste("12b: group(condition) + group(batch), or ordered(batch), must give the table of group(condition) + batch; the largest differences of p:",
       paste(vapply(rs, function(r) if (is.null(r$tab)) paste(tail(r$log, 1)) else format(signif(max(abs(r$tab$pval[order(r$tab$model, r$tab$Feature)] - rs[[1]]$tab$pval[order(rs[[1]]$tab$model, rs[[1]]$tab$Feature)]), na.rm = TRUE), 2)), ""), collapse = ", ")))
# R puts an interaction behind group(condition) too: next to one of two covariates, the test was not adjusted for it. It must be that of lm(), and that of the same model with the product as a column
z <- read.delim(few, check.names = FALSE); logs <- log2(t(t(as.matrix(z[-1])) / colSums(z[-1]))); logs[!is.finite(logs)] <- NA; rownames(logs) <- z[[1]]; at <- fixture[match(colnames(logs), fixture[[1]]), ]
product <- fixture; product$product <- product$probing_depth * (product$batch == "run2"); product <- write_map(product, "product.txt")
for (g in c("", " + (1 | subject_ID)")) {
  rs <- lapply(c("probing_depth * batch", "probing_depth + batch + product"), function(b) run_cf("condition", paste0("group(condition) + ", b, g), name = "two", mapping = product, table = few))
  p <- lapply(rs, function(r) if (!is.null(r$tab)) { x <- r$tab[order(r$tab$model, r$tab$Feature), ]; setNames(x$pval, paste(x$model, x$Feature)) })
  expect(all(vapply(rs, `[[`, 0L, "status") == 0) && sum(!is.na(p[[1]])) > 50 && isTRUE(all.equal(p[[1]], p[[2]], tolerance = 1e-3)),
         paste0("12b: group(condition) + probing_depth * batch", g, " must give the test of the model with the product as a column: ", paste(all.equal(p[[1]], p[[2]]), collapse = " | ")))
  if (nzchar(g)) next
  own <- vapply(rownames(logs), function(f) anova(lm(logs[f, ] ~ probing_depth * batch, at), lm(logs[f, ] ~ probing_depth * batch + condition, at))[2, "Pr(>F)"], 0)
  expect(isTRUE(all.equal(unname(own), unname(p[[1]][paste("abundance", names(own))]), tolerance = 1e-5)), paste("12b: and that of lm():", paste(all.equal(unname(own), unname(p[[1]][paste("abundance", names(own))])), collapse = " | ")))
}
# Three features are only in samples in which run2 is B. Their joint test could compare only C with A, under the name of all three
held <- which(rowSums(z[-1] > 0) > 50)[1:3]; z[held, -1][, (at$condition == "B") != (at$batch == "run2")] <- 0; write.table(z, file.path(tmp, "held.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
r <- run_cf("condition", "group(condition) + batch", name = "held_joint", table = file.path(tmp, "held.tsv")); expect(r$status == 0, failed("12b: features in which B is run2", r)); ab <- r$tab[r$tab$model == "abundance", ]
expect(no_estimate(ab[ab$Feature %in% z[[1]][held], ]) && !anyNA(ab$pval[!ab$Feature %in% z[[1]][held]]) && any(grepl("3 of 30 abundance rows have no number", r$log, fixed = TRUE)),
       paste("12b: features in which B is run2:", shown(ab[ab$Feature %in% z[[1]][held], ]), paste(grep("abundance rows", r$log, value = TRUE), collapse = " | ")))
# A row of ordered(condition) is a difference of two columns. Two features have B in the smokers of run2 only, and nobody else there: B can be compared with neither A nor C. Two others have A everywhere else, and
# B and C there: only C against B can be told, and it is the difference of their means
z <- read.delim(few, check.names = FALSE); cell <- at$smoking == "yes" & at$batch == "run2"; none <- which(rowSums(z[-1] > 0) > 50)[1:2]; only_C <- which(rowSums(z[-1] > 0) > 50)[3:4]
z[none, -1][, (at$condition == "B") != cell] <- 0; z[only_C, -1][, (at$condition != "A") != cell] <- 0; write.table(z, file.path(tmp, "steps.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
logs <- log2(t(t(as.matrix(z[-1])) / colSums(z[-1]))); logs[!is.finite(logs)] <- NA
for (g in c("", " + (1 | subject_ID)")) {
  r <- run_cf("condition", paste0("ordered(condition) + smoking * batch", g), name = "by_steps", table = file.path(tmp, "steps.tsv")); expect(r$status == 0, failed("12b: ordered(condition) + smoking * batch", r))
  ab <- r$tab[r$tab$model == "abundance", ]; C_B <- ab[ab$contrast == "C vs B" & ab$Feature %in% z[[1]][only_C], ]; k <- match(C_B$Feature, z[[1]])
  expect(no_estimate(ab[ab$Feature %in% z[[1]][none] | ab$Feature %in% z[[1]][only_C] & ab$contrast == "B vs A", ]), paste0("12b: ordered(condition) + smoking * batch", g, ", rows that cannot be told: ",
         paste(ab$contrast[ab$Feature %in% z[[1]][none]], signif(ab$coef[ab$Feature %in% z[[1]][none]], 3), collapse = ", ")))
  expect(!anyNA(C_B$pval) && (nzchar(g) || isTRUE(all.equal(C_B$coef, unname(rowMeans(logs[k, at$condition == "C"], na.rm = TRUE) - rowMeans(logs[k, at$condition == "B"], na.rm = TRUE)), tolerance = 1e-6))),
         paste0("12b: ordered(condition) + smoking * batch", g, ", C against B: ", shown(C_B)))
}

# 13. refusals: the variable inside a function (M45), formula next to the legacy keys (M47), offset(), the variable's
#     term removed, and the variable's terms aliased with the formula's (M46); none of them runs MaAsLin 3
refused <- function(r, msg, what) expect(r$status != 0 && any(grepl(msg, r$stderr, fixed = TRUE)) && is.null(r$tab), paste(what, "must stop with:", msg, "got:", paste(tail(r$stderr, 3), collapse = " ")))
refused(run_cf("probing_depth", "log(probing_depth)"), "The clinical variable probing_depth is used inside 'log(probing_depth)' in the formula.", "13: M45")
refused(run_cf("probing_depth", "smoking", covariates = "age"), "Set either formula, or covariates and random_effect, not both; e.g. formula: \"age + smoking + (1 | subject_ID)\" (config key clinical_association: formula).", "13: M47")
refused(run_cf("condition", "group(visit)"), "group(visit) needs a categorical column (text, TRUE/FALSE or factor); 'visit' is numeric. Write group(factor(visit)) to treat its values as levels", "13: group() of a number")
refused(run_cf("probing_depth", "offset(log(age))"), "offset(log(age)) cannot be used in a clinical_association formula: MaAsLin 3 adds the same offset to its abundance model (log2 scale) and its prevalence model (log-odds scale)", "13: offset()")
refused(run_cf("probing_depth", "age - probing_depth"), "The formula removes the term of clinical variable probing_depth, which is always a term of its own; remove '- probing_depth' from the formula (config key clinical_association: formula).", "13: '- variable'")
refused(run_cf("condition", "visit + condition:visit"), "The terms of clinical variable condition are aliased with other terms of the formula (conditionB:visit, conditionC:visit): MaAsLin 3 cannot estimate them.", "13: M46")

# 13b. A covariate can hold a part of the variable: clinics that each treat one group, a treatment that only patients get, the person next to smoking. R leaves one of its columns out, and
#      `B vs A` was one clinic against another, in every feature
parts <- fixture; half <- as.integer(factor(parts$subject_ID)) %% 2; parts$clinic <- paste0("clinic", 2 * match(parts$condition, c("A", "B", "C")) - half)
parts$drug <- ifelse(parts$condition == "A", "none", ifelse(half == 1, "drug", "placebo")); parts$dose <- match(parts$condition, c("A", "B", "C")) * 10
parts$rest <- (parts$condition == "B") - parts$probing_depth; parts$both <- parts$probing_depth + parts$visit; parts$run <- paste0("run", parts$condition)
parts$cond_no <- match(parts$condition, c("A", "B", "C")) - 1; parts$when <- paste0("t", parts$visit); parts$visit_age <- parts$age + 0.5 * parts$visit; parts$visit_year <- 2020 + parts$visit + as.integer(factor(parts$subject_ID)) %% 4; parts$rare <- replace(parts$smoking, 1, "a former")
parts$ward <- paste0(ifelse(parts$condition == "B", "west", "north"), half); parts$rescue <- ifelse(parts$condition == "C", c("drug", "placebo")[half + 1], "none")   # B has wards of its own, and only C gets the rescue drug
parts$ill <- ifelse(parts$condition == "A", "no", "yes"); parts$centre <- paste0("centre", 2 * (parts$smoking == "yes") + half); parts$stage <- c(A = "z healthy", B = "a mild", C = "b severe")[parts$condition]; who <- parts; parts <- write_map(parts, "parts.txt")
apart <- function(v, covs) sprintf("The effect of clinical variable %s cannot be told apart from that of %s", v, covs)
refused(run_cf("smoking", "", covariates = "age,subject_ID"), apart("smoking", "subject_ID:"), "13b: the person as a covariate of smoking")
# only patients get the drug: C can still be compared with B, but not in a joint test, and the config key does not order numbers. Of two covariates that hold the variable only together, one is enough to take out
other <- function(instead = "") paste0(". Some levels of condition can still be compared", instead, " when reference_levels names B or C as its reference level (config key")
for (cs in list(c("condition", "age + clinic", "clinic", "clinic", ""), c("condition", "group(condition) + clinic", "clinic", "clinic", ""), c("condition", "clinic + ordered(condition)", "clinic", "clinic", ""),
                c("condition", "drug * age", "drug", "drug", other()), c("condition", "group(condition) + drug", "drug", "drug", other(", with condition in place of group(condition),")),
                c("condition", "ordered(condition) + drug", "drug", "drug", other(", with condition in place of ordered(condition),")), c("cond_no", "factor(cond_no) + drug", "drug", "drug", ""),
                c("condition", "clinic + drug", "clinic and drug", "clinic and drug", ""), c("dose", "condition + age", "condition", "condition", ""),
                c("both", "probing_depth + smoking + visit", "probing_depth and visit together", "one of probing_depth and visit", ""), c("both", "probing_depth * smoking + visit", "probing_depth and visit together", "visit", ""), c("when", "visit_age + subject_ID", "visit_age and subject_ID together", "one of visit_age and subject_ID", ""),
                c("when", "visit_age + visit_year + smoking + subject_ID", "visit_year and subject_ID together", "subject_ID", ""),   # either of the first two holds it, with the persons
                c("condition", "group(condition) + run", "run", "run", "", "holds no more"), c("condition", "ordered(condition) + run + (1 | subject_ID)", "run", "run", "", "holds no more"))) {   # as a random effect, it could not be estimated either
  r <- run_cf(cs[1], cs[2], mapping = parts, table = few); refused(r, paste0(apart(cs[1], cs[3]), ":"), paste("13b:", cs[1], "with", cs[2])); said <- grep("told apart", r$log, value = TRUE)
  or <- if (length(cs) == 5) ", or, if it groups the samples as clinics and persons do, make it a random effect in the key formula, next to any that the model has, as in visit + (1 | clinic) + (1 | subject_ID)" else ""
  expect(any(grepl(sprintf(" Take %s out%s%s", cs[4], or, if (nzchar(cs[5])) cs[5] else " (config key"), said, fixed = TRUE)),
         paste0("13b: ", cs[1], " with ", cs[2], ": the advice: ", paste(sub(".*something else.", "", said), collapse = " | ")))
}
r <- run_cf("smoking", "smoking + subject_ID + strata(run)", mapping = parts, table = few); refused(r, apart("smoking", "subject_ID:"), "13b: the person next to strata()")
expect(any(grepl("Take subject_ID out, or, if it groups the samples as clinics and persons do, make it a random effect in the key formula, with (1 | run) in place of strata(run), as in visit + (1 | clinic) + (1 | subject_ID) (config key", r$log, fixed = TRUE)),
       paste("13b: MaAsLin 3 takes no random effect next to strata(), and without the person, the samples of one person would count as different persons:", paste(grep("told apart", r$log, value = TRUE), collapse = " | ")))
refused(run_cf("condition", "group(condition) + age + (1 | run)", mapping = parts, table = few), "The random effect of run cannot be estimated: group(condition) already holds every difference between the levels of run. Remove the random effect (config key", "13b: a random effect that group(condition) holds")
r <- run_cf("condition", "group(condition) + probing_depth + (0 + probing_depth | run)", name = "slope_only", mapping = parts, table = few); expect(r$status == 0, failed("13b: a random slope alone is not held by group(condition)", r))
# Such a covariate can also hold only some of the rows. These have no number, in both models, and the others keep theirs: the change over the visits is compared within the persons
z <- read.delim(few, check.names = FALSE); logs <- log2(t(t(as.matrix(z[-1])) / colSums(z[-1]))); logs[!is.finite(logs)] <- NA; rownames(logs) <- z[[1]]; who <- who[match(colnames(logs), who[[1]]), ]
for (cs in list(list("smoking", "smoking * visit + subject_ID", "yes vs no at visit = mean", "subject_ID", "smokingyes:visit"), list("smoking", "smoking * visit + centre + (1 | subject_ID)", "yes vs no at visit = mean", "centre", NA),
                list("condition", "smoking * condition + clinic + drug", c("B vs A at smoking = no (reference)", "C vs A at smoking = no (reference)"), "clinic and drug", NA),
                list("condition", "condition * smoking + ward + rescue", c("B vs A at smoking = no (reference)", "C vs A at smoking = no (reference)"), c("ward", "rescue"), NA),
                list("condition", "condition * age + drug + (1 | subject_ID)", c("B vs A at age = mean", "C vs A at age = mean"), "drug", NA),
                list("condition", "probing_depth + smoking + rest", "B vs A", "probing_depth and rest together", "conditionC"), list("stage", "drug + age", "z healthy vs a mild", "drug", "stageb severe"))) {
  r <- run_cf(cs[[1]], cs[[2]], name = "some", mapping = parts, table = few); expect(r$status == 0, failed(paste("13b:", cs[[1]], "with", cs[[2]]), r)); no <- r$tab$contrast %in% cs[[3]]; rows <- r$tab[!no, ]
  by <- cs[[4]][(match(r$tab$contrast[no], cs[[3]]) - 1) %% length(cs[[4]]) + 1]   # each row names the covariates that hold it
  expect(sum(no) == 60 * length(cs[[3]]) && no_estimate(r$tab[no, ]) && all(r$tab$error[no] == paste("Not estimable: the samples cannot tell this effect apart from that of", by)), paste0("13b: ", cs[[1]], " with ", cs[[2]], ": ", shown(r$tab[no, ])))
  expect(any(startsWith(r$log, sprintf("%s has no estimate in %d of its %d rows per feature: the samples cannot tell these effects apart from that of %s, as when", cs[[1]], length(cs[[3]]), sum(r$tab$term == cs[[1]]) / 60, paste(cs[[4]], collapse = " and "))) &
             endsWith(r$log, sprintf(" Without %s, these rows can have an estimate.", sub("(.*) together$", "one of \\1", paste(cs[[4]], collapse = " and "))))), paste0("13b: ", cs[[1]], " with ", cs[[2]], ": the log must say so: ", paste(grep("estimate", r$log, value = TRUE), collapse = " | ")))
  expect(!any(grepl("rank deficient|nothing to the fit|has no prevalence estimate in", r$log)), paste0("13b: ", cs[[1]], " with ", cs[[2]], ": the log must not contradict or repeat this, and lme4's message on every feature would hide the rest: ", paste(grep("NOTE|estimate", r$log, value = TRUE), collapse = " | ")))
  none <- all(r$tab$contrast[r$tab$term == cs[[1]]] %in% cs[[3]])
  expect(!(none && grepl("No features with q", r$svg)) && grepl(if (none) sprintf("No estimate for %s in this model, so it was not tested (see the log)", cs[[1]]) else paste("not tested:", cs[[3]]), r$svg, fixed = TRUE),
         paste0("13b: ", cs[[1]], " with ", cs[[2]], ": the plot must say what was not tested"))
  expect(all(vapply(split(rows, rows$model), estimated, NA)) && !any(grepl("cannot tell", rows$error)), paste0("13b: ", cs[[1]], " with ", cs[[2]], ": the other rows must keep their numbers: ", shown(rows)))
  if (is.na(cs[[5]])) next
  rows <- rows[rows$model == "abundance" & !is.na(rows$coef), ]
  own <- vapply(rows$Feature, function(f) coef(lm(as.formula(paste("logs[f, ] ~", cs[[1]], "+", cs[[2]])), who))[[cs[[5]]]], 0) * (if (endsWith(cs[[5]], "visit")) sd(who$visit) else 1)
  expect(length(own) > 20 && isTRUE(all.equal(unname(own), rows$coef, tolerance = 1e-5)), paste0("13b: ", cs[[1]], " with ", cs[[2]], ": and these must be those of lm(): ", paste(all.equal(unname(own), rows$coef), collapse = " | ")))
}
# Only the larger of two terms is enough to take out: without smoking, R gives smoking:ill the columns of smoking too
r <- run_cf("condition", "condition * smoking + ill * smoking", name = "larger", mapping = parts, table = few); expect(r$status == 0 && any(endsWith(r$log, " Without smoking:ill, these rows can have an estimate.")), paste("13b: the log must name the term that is enough to take out:", paste(grep("Without|rror", r$log, value = TRUE), collapse = " | ")))
r <- run_cf("smoking", "group(smoking) + visit + (1 | subject_ID)", name = "joint", table = few); expect(r$status == 0 && any(startsWith(r$log, "smoking does not vary within subject_ID groups, so it has no prevalence estimate")), paste("13b: a joint test has no pair of levels to name:", paste(grep("does not vary|rror", r$log, value = TRUE), collapse = " | ")))
r <- run_cf("centre", "ordered(centre) + visit + (1 | subject_ID)", name = "steps", mapping = parts, table = few)
expect(r$status == 0 && any(startsWith(r$log, "centre (centre1 vs centre0, centre2 vs centre1, centre3 vs centre2) does not vary within subject_ID groups")) && setequal(r$tab$contrast, c("centre1 vs centre0", "centre2 vs centre1", "centre3 vs centre2")),
       paste("13b: the log must name the rows of ordered(centre):", paste(grep("does not vary|rror", r$log, value = TRUE), collapse = " | ")))
# A covariate that only repeats the variable is left out as a whole: the numbers are those of the model without it, and the log says that they are not adjusted for it
abundance <- function(r) { x <- r$tab[r$tab$model == "abundance", c("Feature", "contrast", "coef", "stderr", "pval", "error")]; x <- x[order(x$Feature, x$contrast), ]; rownames(x) <- NULL; x }
for (cs in list(c("run + age", "age"), c("dose + age", "age"), c("run + condition * smoking", "condition * smoking"))) {
  r1 <- run_cf("condition", cs[1], name = "twin", mapping = parts, table = small); r2 <- run_cf("condition", cs[2], name = "alone", mapping = parts, table = small); expect(r1$status == 0 && r2$status == 0, failed(paste("13b:", cs[1]), if (r1$status) r1 else r2))
  expect(isTRUE(all.equal(abundance(r1), abundance(r2), tolerance = 1e-6)) && mean(!is.na(abundance(r1)$coef)) > 0.5, paste0("13b: ", cs[1], " must give the abundance rows of ", cs[2], ": ", paste(all.equal(abundance(r1), abundance(r2)), collapse = " | ")))
  expect(estimated(r1$tab[r1$tab$model == "prevalence", ]) && any(r1$log == sprintf("NOTE: %s only repeats condition, so the rows of condition are not adjusted for it.", sub(" .*", "", cs[1]))),
         paste0("13b: ", cs[1], ": the log must say it: ", paste(grep("NOTE", r1$log, value = TRUE), collapse = " | ")))
  expect(!any(grepl("nothing to the fit", r1$log)), paste0("13b: ", cs[1], ": and only once: ", paste(grep("NOTE", r1$log, value = TRUE), collapse = " | ")))
}
# In an interaction, such a covariate puts the variable at the reference level of the partner, as the variable itself does
r1 <- run_cf("condition", "run * smoking", name = "twin", mapping = parts, table = small); r2 <- run_cf("condition", "condition * smoking", name = "alone", mapping = parts, table = small); expect(r1$status == 0 && r2$status == 0, failed("13b: run * smoking", if (r1$status) r1 else r2))
x <- abundance(r2); x <- x[endsWith(x$contrast, " vs A at smoking = no (reference)"), ]; rownames(x) <- NULL
expect(nrow(x) == 72 && isTRUE(all.equal(abundance(r1), x, tolerance = 1e-6)), paste("13b: run * smoking must give the rows of condition in condition * smoking:", paste(unique(r1$tab$contrast), collapse = " | "), paste(all.equal(abundance(r1), x), collapse = " | ")))
# also when it is in the interaction only. Rows of another interaction do not hold there
r1 <- run_cf("condition", "age + run:age", name = "twin", mapping = parts, table = few); r2 <- run_cf("condition", "run * age", name = "alone", mapping = parts, table = few); expect(r1$status == 0 && r2$status == 0, failed("13b: age + run:age", if (r1$status) r1 else r2))
expect(all(endsWith(r1$tab$contrast, " vs A at age = mean")) && isTRUE(all.equal(abundance(r1), abundance(r2), tolerance = 1e-6)), paste("13b: age + run:age must give the rows and labels of run * age:", paste(unique(r1$tab$contrast), collapse = " | "), paste(all.equal(abundance(r1), abundance(r2)), collapse = " | ")))
r <- run_cf("condition", "run:age", name = "twin", mapping = parts, table = few); expect(r$status == 0 && all(endsWith(r$tab$contrast, " vs A at age = 0")), paste("13b: run:age:", paste(unique(r$tab$contrast), tail(r$log, 2), collapse = " | ")))
r <- run_cf("condition", "condition * smoking + run * age", name = "twin", mapping = parts, table = few); expect(r$status == 0 && all(c("B vs A at smoking = no (reference) and age = mean", "B vs A, by smoking (yes vs no)") %in% r$tab$contrast), paste("13b: condition * smoking + run * age:", paste(unique(r$tab$contrast), tail(r$log, 2), collapse = " | ")))
# MaAsLin 3 gives a feature no abundance rows when none of its samples has the reference level of a covariate: with one former smoker, most features
r <- run_cf("condition", "rare", name = "rare", mapping = parts, table = few); n <- sum(r$tab$model == "abundance" & grepl("No data points have the baseline factor level", r$tab$error, fixed = TRUE)); expect(r$status == 0 && n > 0, failed("13b: a covariate with one sample in its reference level", r))
expect(any(startsWith(r$log, sprintf("%d of 60 abundance rows have no number, because no sample with the feature has the reference level of condition or of a covariate", n))), paste("13b: the log must say why", n, "rows are empty:", paste(grep("abundance", r$log, value = TRUE), collapse = " | ")))

# 14. two random-effect terms with fewer than 4 samples per group: MaAsLin 3 1.2.0 stops on small_random_effects, so the
#     prevalence rows come from a second run with the groupings as fixed effects; (x || g) is (1 | g) + (0 + x | g)
r <- run_cf("probing_depth", "(1 | subject_ID) + (1 | batch)", name = "two")
expect(r$status == 0 && any(startsWith(r$log, "MaAsLin 3 1.2.0 cannot use small_random_effects with more than one random-effect term, so the prevalence model was fitted in a second MaAsLin 3 run with subject_ID and batch as fixed effects")) &&
       !any(grepl("random slope", r$log, fixed = TRUE)) && setequal(r$tab$model, c("abundance", "prevalence")), failed("14: two random intercepts", r))
# (fix round 3) with a random slope, the log says that the prevalence model has none, as it does for one random-effect term
r <- run_cf("probing_depth", "(probing_depth || subject_ID)", name = "dbar")
expect(r$status == 0 && paste("MaAsLin 3 1.2.0 cannot use small_random_effects with more than one random-effect term, so the prevalence model was fitted in a second MaAsLin 3 run with",
                              "subject_ID as a fixed effect, as small_random_effects does for one; the abundance rows come from the first run, with the random effects; the prevalence",
                              "model has no random slope of probing_depth. The flag 'Prevalence association possibly induced by stronger abundance association' on a prevalence row comes",
                              "from the second run: MaAsLin 3 sets it from an abundance re-fit of that run, which has subject_ID as a fixed effect too.") %in% r$log, failed("14: ||", r))

# 15. '- 1' is removed with a NOTE when a factor holds the intercept (the same model); strata() runs
r <- run_cf("condition", "age - 1", name = "noint")
expect(r$status == 0 && any(r$log == "NOTE: '- 1' was removed: MaAsLin 3 needs an intercept, and condition already holds it, so the fitted model is the same.") &&
       setequal(r$tab$contrast, c("B vs A", "C vs A")), failed("15: - 1", r))
r <- run_cf("probing_depth", "smoking + strata(subject_ID)", name = "strata")
expect(r$status == 0 && nrow(r$tab) == 240 && all(r$tab$term == "probing_depth"), failed("15: strata(subject_ID)", r))

# 15b. controls, and patients who give two kinds of sites: with fewer than 4 samples per person, or with strata(), neither kind has a prevalence estimate against the controls, who are other
#      persons. Each of the two columns varies within a patient, but not both together: MaAsLin 3 left one out, and `deep vs control` had the number of deep vs shallow
sites <- fixture; sites$site <- ifelse(sites$subject_ID %in% unique(sites$subject_ID)[1:8], "control", ifelse(sites$condition == "C", "deep", "shallow"))
sites$kind <- c(shallow = "a shallow", deep = "b deep", control = "c control")[sites$site]; sites <- write_map(sites, "sites.txt")
for (f in c("(1 | subject_ID)", "strata(subject_ID)", "group(site) + (1 | subject_ID)")) {
  r <- run_cf("site", f, name = "sites", mapping = sites, table = few); expect(r$status == 0, failed(paste("15b: site with", f), r)); prev <- r$tab$model == "prevalence"
  expect(no_estimate(r$tab[prev, ]), paste0("15b: site with ", f, ": the controls are other persons, so there is no prevalence estimate: ", shown(r$tab[prev, ])))
  expect(mean(!is.na(r$tab$qval[!prev])) > 0.5 && !any(grepl("^Not estimable", r$tab$error[!prev])), paste0("15b: site with ", f, ": the abundance rows have estimates"))
}
# with shallow as the reference, or in the order shallow, deep, control, the patients' own comparison is a row of its own, and only that with the controls has no estimate
for (f in c("(1 | subject_ID)", "strata(subject_ID)", "ordered(kind) + (1 | subject_ID)")) {
  r <- run_cf("kind", f, name = "kinds", mapping = sites, table = few); expect(r$status == 0, failed(paste("15b: kind with", f), r)); prev <- r$tab[r$tab$model == "prevalence", ]
  own <- prev[prev$contrast == "b deep vs a shallow", ]   # with ordered(), MaAsLin 3 1.2.0 itself gives no number in any row, as soon as it leaves a person's column out
  if (!startsWith(f, "ordered")) expect(!grepl("no prevalence estimates", r$svg, fixed = TRUE), paste("15b: one comparison of kind has prevalence estimates, so the plot must not say that there are none:", f))
  expect((if (startsWith(f, "ordered")) nrow(own) > 0 && !any(grepl("^Not estimable", own$error)) else estimated(own)) && no_estimate(prev[startsWith(prev$contrast, "c control vs"), ]), paste0("15b: kind with ", f, ": ", shown(prev)))
}
r <- run_cf("smoking", "smoking * probing_depth + (1 | subject_ID)", name = "two", table = few); prev <- r$tab[r$tab$model == "prevalence", ]
expect(r$status == 0 && any(!is.na(prev$pval)) && all(is.na(prev$pval[prev$term == "smoking"])) && grepl("no prevalence estimates: see the table", r$svg, fixed = TRUE), paste("15b: smoking itself has no prevalence estimate, though its interaction has:", if (r$status) failed("", r) else shown(prev)))
# poly() gives a person's samples ages that differ in the last digit: they are the same age
r <- run_cf("smoking", "smoking * poly(age, 2) + (1 | subject_ID)", name = "same_age", table = few)
expect(r$status == 0 && no_estimate(r$tab[r$tab$model == "prevalence", ]), paste("15b: smoking and age are the same in all samples of a person:", if (r$status) failed("", r) else shown(r$tab[r$tab$model == "prevalence", ])))
# but small values are not the same value: the columns of a basis are used as computed
small <- fixture; small$dose <- small$probing_depth * 1e-5; small <- write_map(small, "small.txt")
r <- run_cf("condition", "condition * poly(dose, 2, raw = TRUE) + (1 | subject_ID)", name = "small", mapping = small, table = few)
prev <- r$tab[r$tab$model == "prevalence", ]
expect(r$status == 0 && length(unique(prev$contrast)) == 6 && all(vapply(split(prev, prev$contrast), estimated, NA)), paste("15b: a dose that varies within a person, of about 1e-5:", if (r$status) failed("", r) else shown(prev)))
# a formula of more than 60 letters: MaAsLin 3 1.2.0 stops at it with small_random_effects ("unexpected symbol"), so the prevalence model is a second run, as in 14
r <- run_cf("condition", "condition * ns(age, 3) + smoking + batch + (1 | subject_ID)", name = "long", table = few)
expect(r$status == 0 && any(startsWith(r$log, "MaAsLin 3 1.2.0 cannot use small_random_effects with a formula this long, so the prevalence model was fitted in a second MaAsLin 3 run with subject_ID as a fixed effect")), failed("15b: a long formula", r))
expect(estimated(r$tab[r$tab$model == "prevalence", ]) && estimated(r$tab[r$tab$model == "abundance", ]), "15b: a long formula has the rows of both models")

# 15c. Next to the persons: a covariate that only repeats the variable takes no row away. One that changes with the variable in each person does (the age at each visit), and the note does not call that a difference between persons
aged <- fixture; aged$run <- paste0("run", aged$condition); aged$visit_age <- aged$age + 0.5 * aged$visit; aged <- write_map(aged, "aged.txt")
for (f in c("run + (1 | subject_ID)", "run + strata(subject_ID)")) {
  r <- run_cf("condition", f, name = "run", mapping = aged, table = few); expect(r$status == 0, failed(paste("15c: condition with", f), r)); prev <- r$tab[r$tab$model == "prevalence", ]
  expect(estimated(prev) && !any(grepl("^Not estimable", prev$error)), paste0("15c: condition with ", f, ": every person has every condition: ", shown(prev)))
}
r <- run_cf("visit", "visit_age + (1 | subject_ID)", name = "aged", mapping = aged, table = few); expect(r$status == 0, failed("15c: visit with visit_age", r)); prev <- r$tab[r$tab$model == "prevalence", ]
expect(no_estimate(prev) && all(grepl("subject_ID groups only, and there this effect changes together with visit_age$", prev$error)) && !any(grepl("one sample per group", r$log, fixed = TRUE)) &&
       any(grepl("Without visit_age, these rows have an estimate.", r$log, fixed = TRUE)), paste("15c: visit next to the age at each visit:", shown(prev), "| log:", paste(grep("prevalence estimate", r$log, value = TRUE), collapse = " | ")))

# 15d. A number far from 0 for its spread, such as a calendar year, is almost the same number as the intercept, and its square almost the same as itself. Next to a random effect, p-values then were wrong (up to 60 times), mostly
# without a note, and with a few years lm() left columns out in some taxa. The table must be, row by row, that of the same model with this number counted from its mean in the mapping file (year_mid), and say that its rows hold there
years <- fixture; subject <- as.integer(factor(years$subject_ID)); years$year <- 2015 + years$visit + subject %% 4; years$since <- years$year - 2019; years$three <- 2020 + subject %% 3; years$third <- years$three - 2020; years$six <- paste0("six", rep(1:10, each = 6))
set.seed(4); years$short <- sample(rep(2020:2022, c(5, 50, 5))); years$first <- years$short - 2020; years$four <- sample(rep(2019:2022, c(4, 26, 25, 5))); years$smokers <- 2020 + (years$smoking == "yes"); years$visit_year <- 2019 + years$visit; years$season <- ifelse(years$smoking == "yes" | years$visit == 1, "summer", "winter")
years$pH <- 7 + round(rnorm(60, 0, .2), 2); years$temp <- 36.8 + round(rnorm(60, 0, .4), 1); years$height <- 170 + round(rnorm(60, 0, 10)); years$sbp_like <- 130 + round(rnorm(60, 0, 11)); years$depth_again <- years$probing_depth + years$dna_conc / 3000; years$depth_same <- years$probing_depth + years$dna_conc / 3e6
years$sun <- ifelse(years$condition == "C", "summer", years$season); years$grade <- ifelse(years$condition == "A", "mild", c("mild", "severe")[subject %% 2 + 1]); years$depth_near <- years$probing_depth + years$dna_conc / 3e8; years$both <- years$smoking == "yes" & years$batch == "run2"
middle <- function(x) x - mean(x); for (x in c("year", "short", "three", "four", "height", "temp", "visit", "pH")) years[[paste0(x, "_mid")]] <- middle(years[[x]])
years$square <- middle(years$year^2); years$root <- middle(sqrt(years$height)); years$log_mid <- middle(log(years$year)); years$run2 <- (years$batch == "run2") * years$year; years$first_sq <- (years$short - 2020)^2
years[paste0("ns", 1:3)] <- as.data.frame(apply(splines::ns(years$height, 3), 2, middle)); years$rescue <- ifelse(years$condition == "C", c("drug", "placebo")[subject %% 2 + 1], "none"); years$smoked <- years$smoking == "yes" & years$condition != "A"
held_by <- function(f) as.data.frame(qr.Q(qr(apply(model.matrix(f, years)[, -1], 2, middle)))); years[paste0("q", 1:6)] <- held_by(~ season:temp + year:season + year:season:temp); years[paste0("r", 1:4)] <- held_by(~ season:year + season:since:temp); years$kit <- paste("extraction kit of the second shipment, lot", sample(rep(1:20, 3))); years$age_month <- round(30 + 2.1 * subject + sin(subject) + years$visit / 12, 6)
map15 <- years; years <- write_map(years, "years.txt")
in_order <- function(r, model = c("abundance", "prevalence")) { x <- r$tab[r$tab$model %in% model, ]; x[order(x$model, x$Feature, x$contrast), ] }
# Two such tables of the model with formula f must agree row by row; all.equal() would compare the means, and there a small p-value counts for nothing. lme4 gives the p-values of the same mixed model within a few percent only, and
# those of a mixed logistic model not even so for a feature that nearly every sample has, or that all samples of a group have or lack (a standard error above 10 in both), or with three random effects in groups of 6
off <- function(a, b, f) {
  if (nrow(a) != nrow(b)) return(sprintf("%d and %d rows", nrow(a), nrow(b))); logistic <- a$model == "prevalence" & grepl("| six)", f, fixed = TRUE); loose <- logistic | a$model == "abundance" & grepl("[|]|strata", f)
  d <- list(coef = abs(a$coef - b$coef) / b$stderr, stderr = abs(a$stderr / b$stderr - 1), pval = abs(a$pval - b$pval) / pmin(a$pval, b$pval)); most <- list(coef = ifelse(loose, .1, 1e-3), stderr = ifelse(loose, .1, 1e-3), pval = ifelse(loose, .15, 1e-3))
  skip <- logistic & (!a$N_not_zero %in% 15:45 | (pmin(a$stderr, b$stderr) > 10) %in% TRUE | grepl("(0 + smoking", f, fixed = TRUE)) | grepl("converge", paste(a$error, b$error)); n <- vapply(names(d), function(k) sum((d[[k]] > most[[k]] & !skip) %in% TRUE | is.na(a[[k]]) != is.na(b[[k]]) & !skip), 0)
  if (any(n > 0)) paste(sprintf("%s: %d of %d rows differ, by up to %.2g", names(d), n, nrow(a), vapply(d, function(x) max(x[!skip], 0, na.rm = TRUE), 0))[n > 0], collapse = "; ")
}
at_mean <- function(x, name = "_mid", text = "") {   # what `contrast` must read, from that of the counted column
  x <- gsub("I\\((\\w+)\\^([23])\\) \\(per", "(\\1 - mean)^\\2 (per", gsub(" and I\\(\\w+\\^[23]\\) = 0", "", x)); gsub("_mid", "", gsub(name, text, gsub("(\\w+) = 0", "\\1 = mean", x), fixed = TRUE), fixed = TRUE)
}
for (p in list(c("condition", "condition * (year + I(year^2)) + (1 | subject_ID)"), c("condition", "condition / year + I(year^2) + (1 | six)"), c("probing_depth", "probing_depth * year + I(year^2) + strata(subject_ID)"),
               c("condition", "condition * (four + I(four^2))"), c("condition", "condition * (three + I(three^2)) + (1 | subject_ID)"), c("condition", "condition * smoking * year + I(year^2)"),
               c("condition", "condition * (year + I(year^2) + I(year^3)) + smoking * year + (1 | subject_ID)"),
               c("condition", "condition * year + batch:year + (1 | subject_ID)", "condition * year_mid + run2 + (1 | subject_ID)", "_mid", ""),
               c("condition", "condition * I(year^2) + year + (1 | subject_ID)", "condition * square + year_mid + (1 | subject_ID)", "square", "I(year^2)"),
               # the slopes within the groups depend on each power of the year, also on one that is a covariate, so all of them are counted from the same place
               c("smoking", "smoking / (I(year - 2016) + I((year - 2016)^2)) + I((year - 2016)^3) + (1 | six)", "smoking / (year_mid + I(year_mid^2)) + I(year_mid^3) + (1 | six)", "year_mid", "I(year - 2016)"),
               c("condition", "condition * sqrt(height) + (1 | six)", "condition * root + (1 | six)", "root", "sqrt(height)"),
               c("condition", "condition * (log(year) + I(log(year)^2)) + (1 | six)", "condition * (log_mid + I(log_mid^2)) + (1 | six)", "log_mid", "log(year)"),
               # I(height - 160) and scale(year) are the number of the square next to them, so they are counted from the same mean
               c("condition", "condition * (I(height - 160) + I(height^2)) + (1 | six)", "condition * (height_mid + I(height_mid^2)) + (1 | six)", "by height_mid", "by I(height - 160)"),
               c("smoking", "smoking * (scale(year) + I(year^2)) + (1 | six)", "smoking * (year_mid + I(year_mid^2)) + (1 | six)", "by year_mid (per SD, 1.4)", "by scale(year) (per SD, 1)"),
               # an interaction of covariates that is the variable itself (both), or that holds a column which repeats it: these stay as they are
               c("both", "smoking * batch + year + I(year^2)"), c("condition", "condition_color * I(year^2) + year + (1 | subject_ID)", "condition_color * square + year_mid + (1 | subject_ID)", "square", "I(year^2)"),
               # so does one by which R codes the variable. After smoking:height, condition:height has no column for A, though height alone is not in the formula
               c("condition", "probing_depth / height + condition / height + (1 | six)"), c("condition", "smoking / height + condition / height + (1 | six)"), c("condition", "probing_depth / year + condition / year"),
               # year:season:temp - with each number counted from its mean, it is another model, as season is not in the formula. q1 to q6 hold what these terms hold
               c("condition", "season:temp + year:season + year:season:temp", "q1 + q2 + q3 + q4 + q5 + q6", "_mid", ""),
               # since is year - 2019, but without season, season:year does not hold season:since. So the temperature of season:since:temp cannot be counted from its mean
               c("condition", "season:year + season:since:temp", "r1 + r2 + r3 + r4", "_mid", ""),
               # no sample of A is from the winter, so pH can look as if it could be centred. The row of season would change, though. I(pH * 1) is never centred
               c("condition", "pH / season + condition / season", "I(pH * 1) / season + condition / season", "_mid", ""),
               # without three:batch, R names the columns of condition:batch:smoking in another order (condition:smoking:batch), and no row may get lost by that
               c("condition", "three:batch + condition / smoking / batch + year + I(year^2)"),
               # a random slope next to its random intercept is the same model from wherever its number is counted, so the column can be centred like any other. (0 + smoking + year | six) has its intercept in the levels of smoking
               c("smoking", "smoking * visit + (visit | subject_ID)"), c("condition", "condition * height + (year | subject_ID)"), c("year", "year * condition + (year | subject_ID)"), c("condition", "(temp | subject_ID)"), c("condition", "(0 + smoking + year | six)"),
               # covariates only, also in an interaction of covariates and next to a covariate that repeats the variable (condition_color)
               c("condition", "year + I(year^2) + (year | subject_ID)"), c("condition", "short + I(short^2)"), c("condition", "group(condition) + smoking * year + I(year^2) + (1 | subject_ID)"), c("condition", "smoking * (three + I(three^2))"),
               c("condition", "condition_color * smoking + smoking * year + I(year^2) + (1 | subject_ID)"),
               # visit_year repeats the variable too, and is far from 0
               c("condition", "smoking * visit_year + (1 | six)", "smoking * visit_mid + (1 | six)", "_mid", ""))) {
  mid <- function(f) gsub("\\b(year|short|three|four|height|temp|visit)\\b", "\\1_mid", f); what <- paste0("15d: ", p[1], " ~ ", p[2])
  r1 <- run_cf(p[1], p[2], name = "years", mapping = years, table = few); r2 <- run_cf(mid(p[1]), if (length(p) > 2) p[3] else mid(p[2]), name = "years", mapping = years, table = few)
  expect(r1$status == 0 && !any(grepl("nothing to the fit|(year|height|visit|temp) is not centred", r1$log)), failed(what, r1)); expect(r2$status == 0, failed(paste(what, "with the counted column"), r2)); r2$tab$contrast <- if (length(p) > 2) at_mean(r2$tab$contrast, p[4], p[5]) else at_mean(r2$tab$contrast); a <- in_order(r1); b <- in_order(r2)
  expect(nrow(a) >= 60 && identical(a$contrast, b$contrast), paste0(what, " must have the rows ", paste(unique(b$contrast), collapse = " | "), ", got ", paste(unique(a$contrast), collapse = " | ")))
  expect(is.null(off(a, b, p[2])), paste0(what, " must give the numbers of the counted column: ", off(a, b, p[2])))
}
# The log says from where it is counted. A number that is near 0 for its spread stays as it is written, as I(height - 160) chooses a height, and so does a model in which nothing is too much alike
few3 <- file.path(tmp, "few3.tsv"); writeLines(head(readLines(few), 13), few3); of_condition <- function(r) unique(r$tab$contrast[r$tab$term == "condition"])
r <- run_cf("condition", "condition * (year + I(year^2) + I(height - 160)) + (1 | subject_ID)", name = "years", mapping = years, table = few3)
expect(r$status == 0 && sum(grepl("year", grep("^NOTE", r$log, value = TRUE))) == 1 && any(r$log == "NOTE: year is far from 0 for its spread, so it is counted from its mean (2018.5), also inside I(year^2). It is the same model, and its rows hold at year = mean.") &&
       setequal(of_condition(r), paste(c("B", "C"), "vs A at year = mean and I(height - 160) = 0")), paste("15d: next to I(height - 160):", if (r$status) failed("", r) else paste(c(of_condition(r), grep("NOTE", r$log, value = TRUE)), collapse = " | ")))
r <- run_cf("condition", "condition * (age + I(age^2)) + (1 | subject_ID)", name = "years", mapping = years, table = few3)
expect(r$status == 0 && setequal(of_condition(r), paste(c("B", "C"), "vs A at age = 0 and I(age^2) = 0")) && !any(grepl("counted from", r$log)), paste("15d: an age and its square, 3 samples per person:", if (r$status) failed("", r) else paste(of_condition(r), collapse = " | ")))
# I(year^3) only repeats the others here. qr() can take what rounding leaves of it for a column of its own, but that is no reason to count since from elsewhere
r <- run_cf("condition", "condition * I(since^3) + poly(year, 2) + I(year^3)", name = "years", mapping = years, table = few3)
expect(r$status == 0 && setequal(of_condition(r), paste(c("B", "C"), "vs A at I(since^3) = 0")) && !any(grepl("counted from", r$log)), paste("15d: a cube of the year that repeats the others:", if (r$status) failed("", r) else paste(c(of_condition(r), grep("NOTE", r$log, value = TRUE)), collapse = " | ")))
# With R's own matrix library, qr() finds 5 columns here, but the cube of the year is made of the other 4
for (e in parse(file.path(root, "workflow", "scripts", "clinical_association.R"), encoding = "UTF-8")) if (is.call(e) && identical(e[[2]], as.name("independent"))) eval(e)
cube <- rep(2016:2021, 10); cube <- cbind(1, (cube - 2018)^3, cube, cube^2, cube^3); cube <- sweep(cube, 2, sqrt(colSums(cube^2)), "/"); expect(length(independent(cube)) == 4, sprintf("15d: 4 columns, not %d, do not only repeat others", length(independent(cube))))
# A raw polynomial is a number and its powers. The columns of a spline are counted from their means one by one. A basis column is not per SD, so its coefficient and SE are those of the counted column, which is per SD, divided by that SD. Each
# entry holds the basis, the rest, the counted columns, the unit of each column of the basis in theirs, and what the rows end with
unit <- function(x) stats::sd(map15[[x]]); square <- function(x) stats::sd(map15[[x]]^2)
for (p in list(list("poly(year, 2, raw = TRUE)", "(1 | subject_ID)", c("year_mid", "I(year_mid^2)"), 1 / c(unit("year_mid"), square("year_mid")), " at year = mean", c(" at year = mean", "")),
               list("I(poly(year / 10, 2, raw = TRUE) / 100)", "(1 | six)", c("year_mid", "I(year_mid^2)"), c(1000, 10000) / c(unit("year_mid"), square("year_mid")), " at year = mean", c(" at year = mean", "")),
               list("poly(height, 2, raw = TRUE)", "(1 | six)", c("height_mid", "I(height_mid^2)"), 1 / c(unit("height_mid"), square("height_mid")), " at height = mean", c(" at height = mean", "")),
               list("ns(height, 3)", "(1 | six)", c("ns1", "ns2", "ns3"), 1 / vapply(paste0("ns", 1:3), unit, 0), " at every column of ns(height, 3) = mean", ""))) {
  rs <- lapply(c(p[[1]], sprintf("(%s)", paste(p[[3]], collapse = " + "))), function(x) run_cf("condition", sprintf("condition * %s + %s", x, p[[2]]), name = "years", mapping = years, table = few3)); for (r in rs) expect(r$status == 0 && !any(grepl("almost the same", r$log)) && !any(grepl("Rescale", r$tab$error)), failed(paste("15d: condition *", p[[1]]), r))
  x <- Map(function(r, by) { k <- vapply(sub(" at .*$", "", r$tab$contrast), function(x) sum(which(vapply(by, function(b) grepl(paste0(", by ", b), x, fixed = TRUE), NA))), 0); r$tab$k <- k; r$tab[order(r$tab$model, r$tab$Feature, k, substr(r$tab$contrast, 1, 6)), ] }, rs, list(sprintf("%s (basis column %d)", sub(" / ", "/", sub(" / ", "/", p[[1]])), seq_along(p[[3]])), paste0(p[[3]], " (")))
  in_unit <- c(1, p[[4]])[x[[2]]$k + 1]; z <- off(transform(x[[1]], coef = coef / in_unit, stderr = stderr / in_unit), x[[2]], p[[2]]); expect(nrow(x[[1]]) >= 140 && identical(x[[1]]$k, x[[2]]$k) && is.null(z), paste0("15d: condition * ", p[[1]], " must give the numbers of ", paste(p[[3]], collapse = " + "), ": ", z))
  own <- x[[1]]$term == "condition"; expect(all(x[[1]]$k[own] == 0) && all(endsWith(x[[1]]$contrast[own], paste0(" vs A", p[[5]]))) && all(endsWith(x[[1]]$contrast[!own], paste0(")", rep_len(p[[6]], length(p[[3]]))[x[[1]]$k[!own]]))), paste0("15d: condition * ", p[[1]], ": ", paste(unique(x[[1]]$contrast), collapse = " | ")))
}
# year * year is the square of the year too, and a column that is taken out again is not in the model
for (rest in c("", " + (1 | subject_ID)")) {
  rs <- lapply(c("I(year^2)", "I(year * year)"), function(x) run_cf("condition", sprintf("condition * (year + %s)%s", x, rest), name = "years", mapping = years, table = few3)); x <- lapply(rs, function(r) if (r$status == 0) in_order(r)[c("coef", "stderr", "pval")])
  expect(NROW(x[[1]]) > 0 && identical(x[[1]], x[[2]]) && setequal(gsub("year * year", "year^2", rs[[2]]$tab$contrast, fixed = TRUE), rs[[1]]$tab$contrast), paste0("15d: I(year * year) must be the square of the year", rest, ": ", if (rs[[2]]$status) failed("", rs[[2]]) else paste(unique(rs[[2]]$tab$contrast), collapse = " | ")))
}
rs <- lapply(c("smoking", "smoking + dna_conc - dna_conc"), run_cf, variable = "condition", name = "years", mapping = years, table = few3); expect(rs[[2]]$status == 0 && identical(rs[[1]]$tab, rs[[2]]$tab), failed("15d: smoking + dna_conc - dna_conc must be the model of smoking", rs[[2]]))
# Where the rows hold. A number with 0 among its values, such as the months since the first visit, was counted from a chosen place, so it stays as it is unless the p-values need more than the other numbers. Next to I((year - 2018)^2), a
# year is named by its own name
hold <- function(v, f, ends, says = character()) { r <- run_cf(v, f, name = "years", mapping = years, table = few3); x <- unique(r$tab$contrast); said <- sub("^NOTE: (.*), so it is counted from its mean \\(([-0-9.]+)\\).*$", "\\1, \\2", grep("counted from its mean", r$log, value = TRUE))
  expect(r$status == 0 && any(endsWith(x, ends)) && !any(grepl("2018 = mean|2018 - mean", x)) && identical(said, says), paste0("15d: ", f, ": ", if (r$status) failed("", r) else paste(c(x, said), collapse = " | "))); invisible(x) }
hold("smoking", "smoking * (I(year - 2016) + I((year - 2016)^2)) + (1 | six)", "yes vs no at I(year - 2016) = 0 and I((year - 2016)^2) = 0"); hold("condition", "condition * (first + I(first^2) + log(year)) + (1 | six)", " vs A at first = 0 and I(first^2) = 0 and log(year) = mean", "log(year) is far from 0 for its spread, 7.61011")
hold("smoking", "smoking * (I(year / 10) + I(year^2))", ", by (year - mean)^2 (per SD, 2.15)", "I(year/10) is far from 0 for its spread, 201.85")
hold("condition", "condition * (year + I((year - 2018)^2))", " vs A at year = mean", "year is far from 0 for its spread, 2018.5"); hold("condition", "condition * (year + I((year - 2018)^2)) + (1 | six)", ", by (year - mean)^2 (per SD, 2.15)", "year is far from 0 for its spread, 2018.5")
# 0 lies among the values of year - 2018 too, and a covariate that is alike another one does not count. With a cube, the p-values do need it
hold("smoking", "smoking * I((year - 2018)^2) + I(year / 10) + (1 | six)", "yes vs no at I((year - 2018)^2) = 0"); hold("condition", "condition * (first + I(first^2)) + probing_depth + depth_near + (1 | six)", " vs A at first = 0 and I(first^2) = 0")
hold("smoking", "smoking * (I(year - 2016) + I((year - 2016)^2)) * dna_conc + (1 | six)", "yes vs no at I(year - 2016) = 0 and I((year - 2016)^2) = 0 and dna_conc = mean")
hold("condition", "condition * (I(year - 2016) + I((year - 2016)^2) + I((year - 2016)^3)) + (1 | six)", " vs A at I(year - 2016) = mean", "I(year - 2016) and its powers rise and fall together, 2.5"); hold("condition", "condition * I(age^3) + I(age^2) + (1 | six)", " vs A at I(age^3) = mean", "I(age^3) and other columns rise and fall together, 157000")
hold("condition", "condition * (dna_conc + I(dna_conc^2) + I(dna_conc^3)) + (1 | six)", " vs A at dna_conc = mean", "dna_conc and its powers rise and fall together, 10.8")
# The temperature of condition:smoking:temp cannot be counted from its mean without condition:smoking, so its square is not either
hold("condition", "condition * (temp + I(temp^2)) + condition:smoking:temp", " vs A at temp = 0 and I(temp^2) = 0")
# In smoking / year, the slopes of the year within the groups depend on its square too, so the square stays as it is written if the year does. (Nothing is counted from its mean but for log(height), which is far from 0)
x <- hold("smoking", "smoking / I(year - 2016) + I((year - 2016)^2) + log(height) + (1 | six)", ", by I(year - 2016) (per SD, 1.4) at I(year - 2016) = 0"); expect(!any(grepl("= mean", x)), paste0("15d: two places for the year: ", paste(x, collapse = " | ")))
x <- hold("smoking", "smoking / batch / I(year - 2016) + batch * I((year - 2016)^2) + log(height) + (1 | six)", ", by batch = run2 and I(year - 2016) (per SD, 1.4) at I(year - 2016) = 0"); expect(!any(grepl("= mean", x)), paste0("15d: two places for the year: ", paste(x, collapse = " | ")))
x <- hold("smoking", "smoking / (since + I(since^2)) + I(year^3) + (1 | six)", ", by since (per SD, 1.4) at since = mean and year = mean", "since and its powers rise and fall together, -0.5"); expect(!any(grepl("= 0", x)), paste0("15d: since and year^3 have another 0: ", paste(x, collapse = " | ")))
x <- hold("smoking", "smoking / (I(year - 2016) + I((year - 2016)^2)) + I((year - 2019)^3) + (1 | six)", ") at I(year - 2016) = mean and year - 2019 = mean", "I(year - 2016) and its powers rise and fall together, 2.5"); expect(!any(grepl("= 0", x)), paste0("15d: two places for the year: ", paste(x, collapse = " | ")))
rs <- lapply(c("I(first^2)", "first_sq"), function(x) run_cf("condition", sprintf("condition / first + %s + log(height) + (1 | six)", x), name = "years", mapping = years, table = few3)); for (r in rs) expect(r$status == 0, failed("15d: condition / first", r))
x <- lapply(rs, in_order); expect(is.null(off(x[[1]], x[[2]], "(1 | six)")) && setequal(rs[[1]]$tab$contrast, sub("(, by first .*)$", "\\1 at first = 0", rs[[2]]$tab$contrast)), paste0("15d: condition / first must hold at first = 0: ", off(x[[1]], x[[2]], "(1 | six)"), " ", paste(unique(rs[[1]]$tab$contrast), collapse = " | ")))
# The variable itself holds at no value of its own
r <- run_cf("condition", "condition * age + age:smoking", name = "years", mapping = years, table = few3); expect(any(grepl("^NOTE: age is not centred, .* its effects are at age = 0\\.$", r$log)) && setequal(of_condition(r), paste(c("B", "C"), "vs A at age = 0")), paste("15d: condition * age + age:smoking:", if (r$status) failed("", r) else paste(c(of_condition(r), grep("NOTE", r$log, value = TRUE)), collapse = " | ")))
# `contrast` names each value that the number of a row depends on, and no other: each entry holds the variable, the formula, a pattern for rows, and what these rows must end with. The log names the numbers that rows hold at, and no others
for (p in list(
  # next to its own square, the effect of a number within a level is its slope at one value only, also when the square is a covariate or stands next to a covariate that repeats the variable. A difference of slopes holds at every value then
  c("condition", "condition / height + I(height^2)", "^within", ") at height = 0"), c("condition", "condition / I(height - 160) + I(height^2)", "^within", ") at height = 0"), c("condition", "condition * age + condition_color * I(age^2)", ", by age", ") at age = 0"),
  c("condition", "condition * (scale(age) + I(age^2))", ", by scale", "(per SD, 1) at age = 0"), c("condition", "condition / height + I(height^2) + I(height^3) + season * I(height^2)", "^within", ") at height = 0"),
  c("probing_depth", "probing_depth + probing_depth:height + I(height^2)", ", by height", ")"), c("condition", "condition * (height + I(pH^2))", ", by height", ")"),
  # a slope next to an interaction of covariates that holds the same number: age is I(age - 50) counted from elsewhere
  c("condition", "condition + condition:I(age / 10) + age:height", "^within", ") at height = 0"), c("condition", "condition + condition:I(age - 50) + age:height", "^within", ") at height = 0"),
  c("condition", "condition / I(year / 10) + year:temp + (1 | six)", "^within", ") at temp = mean"), c("condition", "condition / year + I(year^2) + year:sbp_like + batch", "^within", ") at sbp_like = mean and year = 0"),
  c("condition", "condition * smoking / age + I(age^2)", "^within", ") at age = 0"), c("age", "age:pH + age * I(pH^2) + (1 | six)", ", by pH", ") at pH = 0"),
  # R gives batch:year both batches next to condition / year, but the first one is the same as the others together: these slopes are those of run1
  c("condition", "condition / year + batch:year + (1 | six)", "^within", ") at batch = run1 (reference)"), c("condition", "condition * age + smoking:age", ", by age", ")"),
  # the rows of smoking depend on smoking:batch:I(year^2), which needs smoking:batch to be counted from the mean, and those of condition on condition:I(year^2)
  c("condition", "condition / (I(year^2) + smoking) + smoking:batch:I(year^2)", ", by smoking", ") at I(year^2) = 0"), c("condition", "condition / (I(year^2) + smoking) + smoking:batch:I(year^2)", " vs A", " at I(year^2) = mean and smoking = no (reference)"),
  # a cube written as height:I(height^2), without the square: its square is not counted from elsewhere without the height
  c("condition", "condition * height + condition:height:I(height^2) + strata(subject_ID)", ", by height .per SD, [0-9.]+. at", ") at I(height^2) = 0 and height = 0"),
  c("condition", "condition * height + condition:height:I(height^2) + (1 | six)", " vs A at", " vs A at height = 0 and I(height^2) = 0"),
  # two places that the formula chooses for one number
  c("condition", "condition * (I(year - 2016) + I((year - 2018)^2)) + (1 | six)", " vs A at", " vs A at I(year - 2016) = 0 and I((year - 2018)^2) = 0"),
  # the square of a whole number, which the mapping file gives as an integer. visit repeats the variable, so the difference of the slopes of age is that of non-smokers
  c("condition", "condition / I(three^2) + condition:temp:I(three^2)", " vs A", " vs A at I(three^2) = 0"), c("condition", "condition * age + smoking * age + visit:age:smoking", ", by age", ") at smoking = no (reference)"),
  # at the mean of short, condition:short:I(height - 170) is 0 at every height, so the row names one height only
  c("condition", "condition / height + condition:short:I(height - 170)", " vs A", " vs A at height = 0 and short = mean"),
  # a spline of the age holds the age too. A partner with three levels
  c("condition", "condition / ns(age, 3) + age:dna_conc", "^within", ") at dna_conc = 0"), c("smoking", "smoking * condition + (1 | six)", ", by condition", ")"), c("condition", "condition * (I(age / 10) + I(age^2))", ", by I.age/", ") at I(age/10) = 0"),
  # the main rows: only what they hold at. Covariates that no row depends on, such as year and temp here, are counted from their mean without a word, and so is one that repeats the variable (visit)
  c("condition", "condition * height + I(height^2) + (1 | six)", " vs A at", " vs A at height = mean"), c("condition", "condition * smoking / age + I(age^2)", " vs A at", " vs A at smoking = no (reference) and age = 0"),
  c("age", "age:pH + age * I(pH^2) + (1 | six)", "^per SD [^,]+$", " at pH = mean and I(pH^2) = mean"), c("condition", "condition * smoking + year + I(year^2) + batch * temp + (1 | six)", " vs A at", " vs A at smoking = no (reference)"),
  c("condition", "condition * age + I(age^2) * visit", " vs A at", " vs A at age = 0 and I(age^2) = 0"), c("condition", "condition_color * visit", " vs A", " vs A"), c("condition", "condition + (log(temp) | subject_ID)", " vs A", " vs A"),
  # visit_year has one value in each condition, so counted from its mean, it would be 0 in B, and the height would have no effect there
  c("condition", "condition + condition:height:visit_year + (1 | six)", " vs A", " vs A at height = mean and visit_year = 0"), c("condition", "condition * (I(year - 2000) + I((year - 2000)^2)) + (1 | six)", " vs A at", " vs A at I(year - 2000) = mean"),
  # height^4 cannot be counted from elsewhere without height^3, so the square is not either: the slopes hold at height = 0
  c("condition", "condition / (height + I(height^2)) + I(height^4) + (1 | six)", " vs A", " vs A at height = mean and I(height^2) = mean"), c("condition", "condition / (height + I(height^2)) + I(height^4) + (1 | six)", ", by height", ") at height = 0"),
  # smoking has no reference level here: each level has its own slopes, and at height 0 they are the same. In smoking:year, R gives the smokers alone a slope, so another reference level would be another model
  c("condition", "condition + condition:smoking:height", " vs A", " vs A at height = 0"), c("age", "age / year + smoking:year + (1 | six)", "^per SD [^,]+$", " at year = mean"), c("age", "age / year + smoking:year + (1 | six)", ", by year", ")"),
  # at pH 0, the batches are all the same. A square in one basis with its number is counted with it or not at all
  c("condition", "condition:pH + condition:batch:pH", " vs A", " vs A at pH = 0"), c("condition", "condition / poly(height, 2, raw = TRUE) + height:three + strata(subject_ID)", " vs A", " vs A at every column of poly(height, 2, raw = TRUE) = mean"),
  # next to a number, a square is counted with it only where the number itself is a covariate too
  c("probing_depth", "probing_depth / year + I(year^2) + (1 | six)", "^per SD [^,]+$", " at year = mean"), c("probing_depth", "probing_depth:I(year - 2018) + I(year^2) + (1 | six)", "^per SD [^,]+$", " at I(year - 2018) = 0"),
  c("probing_depth", "probing_depth:I(year - 2018) + I(year^2) + (1 | subject_ID)", "^per SD [^,]+$", " at I(year - 2018) = 0"),
  # covariates that no row depends on, a slope next to the square of its number in a covariate, strata(), a variable that comes after the covariate in the alphabet, and a number written as 2025 - year
  c("condition", "condition + year + season * I(year^2) + (1 | six)", " vs A", " vs A"), c("condition", "condition / temp + season:I(temp^2) + (1 | six)", "^within", ") at temp = 0"),
  c("probing_depth", "probing_depth * temp + I(temp^2) + strata(subject_ID)", "^per SD [^,]+$", " at temp = mean"), c("probing_depth", "probing_depth * pH + I(pH^2) + strata(subject_ID)", "^per SD [^,]+$", " at pH = 0"), c("year", "year * (height + I(height^2)) + (1 | six)", "^per SD [^,]+$", " at height = mean"),
  c("condition", "condition * (I(2025 - year) + I(year^2)) + (1 | six)", " vs A at", " vs A at year = mean"), c("probing_depth", "probing_depth / height", "^per SD .*, by height", ")"),
  # at height 0, the square of the age has no effect. Covariates that repeat the variable, alone (condition_color) or together (smoking:batch is both)
  c("condition", "condition / age + height + I(age^2):height + age:height", "^within", ") at height = 0"), c("condition", "condition * year + condition_color * I(year^2) + (1 | six)", ", by year", ") at year = mean"),
  c("condition", "condition + condition_color:age:height", " vs A", " vs A at age = 0 and height = 0"), c("both", "smoking * batch * height + year + I(year^2)", "^TRUE vs", " vs FALSE at height = mean"),
  c("both", "smoking * batch + smoking:batch:age:height", "^TRUE vs", " vs FALSE at age = 0 and height = 0"))) {
  r <- run_cf(p[1], p[2], name = "years", mapping = years, table = few3); x <- unique(grep(p[3], r$tab$contrast, value = TRUE)); expect(r$status == 0 && length(x) > 0 && all(endsWith(x, p[4])) && (p[4] != ")" || !any(grepl(" at ", x))), paste0("15d: ", p[2], ": ", if (r$status) failed("", r) else paste(x, collapse = " | ")))
  said <- sub("^.* and its rows hold at (.* = mean)\\.$", "\\1", grep("counted from its mean", r$log, value = TRUE)); expect(all(vapply(said, function(s) any(grepl(s, r$tab$contrast, fixed = TRUE)), NA)), paste0("15d: ", p[2], ": no row holds at one of ", paste(said, collapse = ", "), ": ", paste(unique(r$tab$contrast), collapse = " | ")))
}
# What the log says of a mean that is not a short number, of a spline, and of a square that is counted without its number
for (p in list(c("condition * (height + I(height^2) + year + I(year^2)) + (1 | six)", sprintf("NOTE: height is far from 0 for its spread, so it is counted from its mean (%s), also inside I(height^2). It is the same model, and its rows hold at height = mean.", round(mean(map15$height), 1))),
  c("condition * ns(height, 3) + (1 | six)", "NOTE: The columns of ns(height, 3) overlap, so each is counted from its mean. It is the same model, and its rows hold at every column of ns(height, 3) = mean."),
  c("condition / (height + I(height^2)) + I(height^4) + (1 | six)", sprintf("NOTE: I(height^2) is far from 0 for its spread, so it is counted from its mean (%s). It is the same model, and its rows hold at I(height^2) = mean.", round(mean(map15$height^2), -2))))) {
  r <- run_cf("condition", p[1], name = "years", mapping = years, table = few3); expect(r$status == 0 && p[2] %in% r$log, paste0("15d: ", p[1], " must say '", p[2], "': ", paste(grep("NOTE|rror", r$log, value = TRUE), collapse = " | ")))
}
# Six taxa are in samples of 2021 only. There, the column that goes in for smoking:short is 0, but for rounding, which R must not take for one more covariate
rare <- read.delim(few, check.names = FALSE); rare[1:6, -1][, map15$short[match(names(rare)[-1], map15[[1]])] != 2021] <- 0; write.table(rare, file.path(tmp, "rare.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
rs <- lapply(c("smoking * short + I(short^2)", "smoking * first + I(first^2)"), run_cf, variable = "condition", name = "years", mapping = years, table = file.path(tmp, "rare.tsv")); for (r in rs) expect(r$status == 0, failed("15d: smoking * short + I(short^2) with taxa of one year", r))
x <- lapply(rs, in_order, "abundance"); expect(sum(!is.na(x[[1]]$pval)) >= 50 && is.null(off(x[[1]], x[[2]], "")), paste("15d: smoking * short + I(short^2) must give the numbers of the counted years in taxa of one year too:", off(x[[1]], x[[2]], "")))
# A covariate that repeats others does not get in the way: R leaves it out, and only it is named in the NOTE. One that repeats the variable has a NOTE of its own
# Next to year - 2018 and its square, a year and its square only repeat these, but its cube does not
for (f in list(c("first + short + I(short^2)", "short + I(short^2)"), c("I(year - 2018) + I((year - 2018)^2) + smoking * (year + I(year^2) + I(year^3))", "smoking * (year_mid + I(year_mid^2) + I(year_mid^3))"),
               c("dna_conc + I(dna_conc / 10) + condition * (temp + I(temp^2)) + (1 | six)", "dna_conc + condition * (temp + I(temp^2)) + (1 | six)"))) {
  rs <- lapply(f, run_cf, variable = "condition", name = "years", mapping = years, table = few); for (r in rs) expect(r$status == 0 && !any(grepl("almost the same", r$log)), failed(paste("15d:", f[1]), r)); x <- lapply(rs, in_order, "abundance")   # MaAsLin 3 counts the columns of the formula for the weights of its prevalence model
  expect(nrow(x[[1]]) >= 60 && is.null(off(x[[1]], x[[2]], f[1])), paste0("15d: ", f[1], " must give the abundance rows of ", f[2], ": ", off(x[[1]], x[[2]], f[1])))
}
for (f in list(c("smoking + smokers", "smokers"), c("short + I(short^2) + smoking + smokers", "smokers"), c("smoking + smokers + condition_color", "smokers"), c("smoking * season", "smokingyes:seasonwinter"))) {   # no sample of a smoker is from the winter, which says nothing about condition
  r <- run_cf("condition", f[1], name = "years", mapping = years, table = few); twins <- grep("only repeat", r$log, value = TRUE)
  expect(r$status == 0 && sum(grepl("nothing to the fit", r$log)) == 1 && any(grepl(sprintf("NOTE: %s is a combination of other columns of the model (aliased), so it adds nothing to the fit", f[2]), r$log, fixed = TRUE)) && all(startsWith(twins, "NOTE: condition_color only repeats")),
         paste0("15d: ", f[1], ": only ", f[2], " adds nothing: ", paste(grep("NOTE", r$log, value = TRUE), collapse = " | ")))
}
# Two random slopes have columns of their own: the order of the brackets does not matter, and without the slopes the numbers are others
rs <- lapply(c("(visit | six) + (temp | subject_ID)", "(temp | subject_ID) + (visit | six)", "(1 | six) + (1 | subject_ID)"), run_cf, variable = "condition", name = "years", mapping = years, table = few3); for (r in rs) expect(r$status == 0, failed("15d: two random slopes", r)); x <- lapply(rs, in_order)
expect(sum(!is.na(x[[1]]$pval)) >= 20 && is.null(off(x[[1]], x[[2]], "|")), paste("15d: the order of two random slopes must not change the numbers:", off(x[[1]], x[[2]], "|")))
expect(!is.null(off(x[[1]], x[[3]], "|")), "15d: (visit | six) + (temp | subject_ID) gives the numbers of the random intercepts alone")
# The job stops only where counting cannot help: at a random slope without its intercept, which is another model from each value that it is counted from, at terms that repeat each other, at an interaction with combinations that no sample
# has, and at columns that are the same numbers but for a trace. When these are only much alike, the log has a NOTE. The variable itself is not one to take out
stopped <- function(f, say, v = "condition", runs = FALSE) {
  r <- run_cf(v, f, name = "years", mapping = years, table = few3); say <- paste0(if (runs) "NOTE: " else "Error: ", say)
  expect((r$status == 0) == runs && is.null(r$tab) != runs && any(startsWith(r$log, say)), paste0("15d: ", f, " must ", if (runs) "run with '" else "stop with '", say, "': ", paste(grep("NOTE|rror", r$log, value = TRUE), collapse = " | ")))
}
for (x in list(c("(year || subject_ID)", "(year | subject_ID)"), c("(0 + year || subject_ID)", "(year | subject_ID)"), c("(0 + year | subject_ID)", "(year | subject_ID)"), c("(year + height || six)", "(year + height | six)")))
  stopped(x[1], sprintf("The random slope of year in '%s' is counted from year = 0, far from the samples, so p-values can be wrong. Write %s, which is the same model from wherever year is counted (config key clinical_association: formula).", x[1], x[2]))
# next to a covariate that is counted from its mean, the slope is still counted from 0, as it is written
stopped("condition * year + (year || subject_ID)", "The random slope of year in '(year || subject_ID)' is counted from year = 0, far from the samples")
# With a random intercept of its own next to the slope, both brackets make place for one
stopped("(1 | subject_ID) + (0 + year | subject_ID)", "The random slope of year in '(0 + year | subject_ID)' is counted from year = 0, far from the samples, so p-values can be wrong. Write (year | subject_ID) in place of '(1 | subject_ID)' and '(0 + year | subject_ID)', which is the same model from wherever year is counted (")
stopped("(temp | six) + (0 + year | six)", "The random slope of year in '(0 + year | six)' is counted from year = 0, far from the samples, so p-values can be wrong. Write (temp + year | six) in place of '(temp | six)' and '(0 + year | six)', which is the same model from wherever year is counted (")
stopped("(1 | six) + (year || subject_ID)", "The random slope of year in '(year || subject_ID)' is counted from year = 0, far from the samples, so p-values can be wrong. Write (year | subject_ID), which is the same model from wherever year is counted (")
# Terms that repeat each other: it names each one that is enough to take out
aliased <- function(f, x, say, v = "condition") stopped(f, sprintf("The terms of clinical variable %s are aliased with other terms of the formula (%s): MaAsLin 3 cannot estimate them. %s (config key", v, x, say), v = v)
repeated <- function(f, x, v = "condition") aliased(f, paste0(if (v == "condition") c("conditionB", "conditionC") else v, ":", x, collapse = ", "), sprintf("Take %s:%s out of the formula", v, x), v)
repeated("condition * (year + I(since / 10)) + pH", "I(since/10)"); repeated("condition * (three + I(three * 2))", "I(three * 2)"); repeated("condition * ns(three, 2) + I(1 / three) + condition * three", "three"); repeated("condition * factor(three) + condition * third", "third"); repeated("year * (I(since / 10) + I(since^2 / 100))", "I(since/10)", v = "year")
aliased("condition * (year + since + visit_year)", "conditionB:since, conditionC:since, conditionB:visit_year, conditionC:visit_year", "Take condition:since and condition:visit_year out of the formula")   # one of them is not enough
aliased("smoking * age + subject_ID", "smokingyes:age", "Take subject_ID out of the formula. A covariate that groups the samples, as clinics and persons do, can be a random effect instead, as in (1 | subject_ID)", v = "smoking")
aliased("smoking * age + subject_ID + strata(six)", "smokingyes:age", "Take subject_ID out of the formula. A covariate that groups the samples, as clinics and persons do, can be a random effect instead, as in (1 | subject_ID), with (1 | six) in place of strata(six)", v = "smoking")
aliased("condition * smoking + smoked", "conditionC:smokingyes", "Take condition:smoking or smoked out of the formula"); aliased("condition * smoking + smoked * batch", "conditionC:smokingyes", "Take condition:smoking out of the formula")   # without smoked alone, R would give smoked:batch its columns
aliased("six * (age + I(age / 10))", paste0("six", levels(factor(map15$six))[-1], ":I(age/10)", collapse = ", "), "Take six:I(age/10) out of the formula", v = "six")   # the variable itself is not a covariate that groups the samples
aliased("condition * ns(three, 3)", "conditionB:ns(three, 3)3, conditionC:ns(three, 3)3", "Take condition:ns(three, 3) out of the formula, or try fewer degrees of freedom")
for (x in list(c("sun", "conditionB:sunwinter, conditionC:sunwinter", "A with winter or C with winter"), c("grade", "conditionC:gradesevere", "A with severe")))
  stopped(paste("condition *", x[1]), sprintf("The terms of clinical variable condition are aliased with other terms of the formula (%s): MaAsLin 3 cannot estimate them. No sample has %s, so take condition:%s out of the formula, or join levels in the mapping file (", x[2], x[3], x[1]))
stopped("condition * factor(visit_year)", "The terms of clinical variable condition are aliased with other terms of the formula (conditionB:factor(visit_year)2021, conditionC:factor(visit_year)2021, conditionB:factor(visit_year)2022, conditionC:factor(visit_year)2022): MaAsLin 3 cannot estimate them. No sample has B with 2020, C with 2020, A with 2021 or 3 more, so take ")
r <- run_cf("condition", "condition * kit + (1 | subject_ID)", name = "years", mapping = years, table = few3); said <- grep("^Error: ", r$log, value = TRUE)
expect(r$status != 0 && nchar(said[1]) > 1000 && grepl("lot 3, 5 more): MaAsLin 3 cannot estimate them. ", said[1], fixed = TRUE) && endsWith(said[1], ", so take condition:kit out of the formula, or join levels in the mapping file (config key clinical_association: formula)."), paste("15d: R cuts a stop at 1,000 letters, and what to do is at its end; of many columns it names a few:", paste(r$log, collapse = " | ")))
same_numbers <- "Some columns of this formula are almost the same numbers, so its p-values can be wrong next to a random effect or strata(): "
stopped("condition * (probing_depth + depth_same) + (1 | subject_ID)", paste0(same_numbers, "probing_depth and depth_same. Take one of them out (")); stopped("depth_same + (1 | subject_ID)", paste0(same_numbers, "probing_depth and depth_same. Take depth_same out ("), v = "probing_depth")
stopped("depth_same + strata(subject_ID)", paste0(same_numbers, "probing_depth and depth_same. Take depth_same out ("), v = "probing_depth"); stopped("condition * (log(three) + three) + (1 | six)", paste0(same_numbers, "log(three) and three. Take one of them out (")); stopped("condition * (probing_depth + depth_near)", "Some columns of this formula are almost the same numbers, so R would leave some of them out: probing_depth and depth_near. Take one of them out (")
stopped("condition * (probing_depth + depth_again) + dna_conc + (1 | six)", paste0(same_numbers, "probing_depth and depth_again. Take one of them out ("), runs = TRUE); stopped("condition:smoking:year + condition:year + I(year^2) + (1 | six)", paste0(same_numbers, "year. Add condition:smoking too, or take year out of the interaction (")); stopped("condition / year + I(year^2):smoking + (1 | six)", paste0(same_numbers, "I(year^2) and year. Take one of them out ("))
stopped("year / batch + year * dna_conc + (1 | six)", paste0(same_numbers, "year and dna_conc. Add batch too, or take year out of the interaction ("), v = "year", runs = TRUE)
stopped("year / pH + year * season + year * temp + (1 | subject_ID)", paste0(same_numbers, "year. Add pH too, or take year out of the interaction ("), v = "year", runs = TRUE)   # not "Take temp out": the trouble is that pH has no column of its own
stopped("smoking * (log(year) + I(year^2)) + (1 | six)", paste0(same_numbers, "log(year) and I(year^2). Take one of them out ("), v = "smoking")
stopped("condition + condition:sqrt(year) + year + season * short + (1 | six)", paste0(same_numbers, "year and sqrt(year). Take one of them out ("));
# It names what helps when it is taken out: not three, and not I(year^2), because I(year^3) would still be there. When no single one is enough, it says so
stopped("condition / year + I(year^2):smoking + batch * three + (1 | six)", paste0(same_numbers, "I(year^2) and year. Take one of them out (")); stopped("condition / year + I(year^2) + I(year^3) + season * I(year^2) + (1 | six)", paste0(same_numbers, "I(year^2) and year. Take year out ("))
stopped("year / (height + I(height^2) + I(height^3)) + I(height^3) + scale(height) + (1 | six)", paste0(same_numbers, "year, height and I(height^3). Take one or more of height and I(height^3) out ("), v = "year")
stopped("condition / pH + I(pH^2) + I(pH^3) + batch * I(pH^2) + (1 | six)", paste0(same_numbers, "I(pH^2), I(pH^3) and pH. Take one of them out ("))
stopped("I(visit + dna_conc / 1e5) + (1 | six)", paste0(same_numbers, "condition and I(visit + dna_conc/1e+05). Take I(visit + dna_conc/1e+05) out ("))   # almost the variable itself, which stays
stopped("ordered(condition) + year + I(visit + dna_conc / 1e5) + I(visit + age / 1e5) + (1 | six)", paste0(same_numbers, "year, I(visit + dna_conc/1e+05) and condition. Take one or more of year and I(visit + dna_conc/1e+05) out ("))
stopped("condition * I((batch == 'run2') + dna_conc / 1e5) + batch + (1 | six)", paste0(same_numbers, "I((batch == \"run2\") + dna_conc/1e+05) and batch. Take one of them out ("))
 stopped("condition * bs(height, 8) + (1 | six)", paste0(same_numbers, "bs(height, 8). Give it fewer degrees of freedom, or take it out of the interaction ("), runs = TRUE)
# No reason to stop: a combination of covariates that no sample has (smokers in winter), columns that are alike but not too much, and powers that are covariates only, also as a raw polynomial
# When only C gets the rescue drug, rescue:smoking repeats a part of condition:smoking: the rows of C have no number, but the job runs, also when the interactions of covariates go in as columns of their own
for (f in list("smoking * season", "smoking * season + (1 | subject_ID)", c("year / batch + strata(six)", "year"), "condition * (probing_depth + depth_again) + (1 | subject_ID)", "condition * (log(three) + three)", "(temp || six)", "condition * smokers + I(smokers^2)", "condition * I(1 / age) + ns(age, 2) + (1 | six)",
           "condition * smoking + rescue * smoking + year + I(year^2)", "condition / height + rescue:height + (1 | six)", "condition / ns(height, 3) + smoking:height + (1 | six)")) { r <- run_cf(c(f, "condition")[2], f[1], name = "years", mapping = years, table = few3); expect(r$status == 0 && !any(grepl("almost the same", r$log)), failed(paste("15d: no reason to stop at", f[1]), r)) }
for (f in list(c("poly(year, 2, raw = TRUE) + (1 | subject_ID)", "poly(year, 2) + (1 | subject_ID)"), c("poly(year, 2) + I(year^3) + (1 | subject_ID)", "poly(year, 3) + (1 | subject_ID)"), c("age + I(age^2) + I(age^3) + (1 | subject_ID)", "poly(age, 3) + (1 | subject_ID)"))) {
  rs <- lapply(f, run_cf, variable = "condition", name = "years", mapping = years, table = few); for (r in rs) expect(r$status == 0, failed(paste("15d:", f[1]), r)); x <- lapply(rs, in_order); expect(nrow(x[[1]]) == 120 && is.null(off(x[[1]], x[[2]], f[1])), paste0("15d: ", f[1], " must give the numbers of ", f[2], ": ", off(x[[1]], x[[2]], f[1])))
}

# 15e. The prevalence model of small groups, and that of strata(), compares samples within the groups only. Columns can be almost the same there, though not between the groups: a square of the year without the year itself, next to the
# visits. When they are the same to about five digits, its p-values can be wrong (they were 0 in place of 0.97), so no prevalence row gets a number
prevalence <- function(r) r$tab[r$tab$model == "prevalence", ]; without_note <- function(r) r$tab[r$tab$model == "abundance", ]
for (p in list(c("condition * I(year^2) + strata(subject_ID)", "condition and I(year^2)", "Take I(year^2) out"), c("condition * I(year^2) + year + (1 | subject_ID)", "condition and I(year^2)", "Take I(year^2) out"), 
               c("condition * ns(year, 2) + I(year^3) + strata(subject_ID)", "ns(year, 2) and I(year^3)", "Take one of them out"), c("condition_color + age_month + strata(subject_ID)", "condition and age_month", "Take age_month out"),
               c("condition_color + age_month + (1 | subject_ID)", "condition and age_month", "Take age_month out"))) {   # condition_color only repeats condition: it must not hide that the age is almost the month of the visit
  r <- run_cf("condition", p[1], name = "years", mapping = years, table = few3); x <- prevalence(r); x <- x[!grepl("changes together with", x$error), ]
  expect(r$status == 0 && estimated(without_note(r)) && no_estimate(prevalence(r)) && nrow(x) >= 20 && grepl("no prevalence estimates: see the table", r$svg, fixed = TRUE) && all(x$error == paste("Not estimable: the prevalence model compares samples within subject_ID groups only, and there", p[2], "are almost the same numbers")) &&
         sum(r$log == sprintf("NOTE: Within subject_ID groups, some columns of this formula are almost the same numbers: %s. The prevalence model compares samples within these groups only, so its p-values can be wrong, and its rows have no number. %s (config key clinical_association: formula).", p[2], p[3])) == 1,
         paste0("15e: ", p[1], ": ", if (r$status) failed("", r) else paste(c(shown(x), grep("within|Within", r$log, value = TRUE)), collapse = " | ")))
}
for (f in c("condition + log(year) + (1 | subject_ID)", "condition * log(year) + (1 | six)")) { r <- run_cf("condition", f, name = "years", mapping = years, table = few3); expect(r$status == 0 && estimated(prevalence(r)) && !any(grepl("almost the same", c(r$log, r$tab$error))) && !grepl("no prevalence estimates", r$svg), paste0("15e: ", f, " has prevalence estimates: ", if (r$status) failed("", r) else shown(prevalence(r)))) }
# The columns of ordered() have other names
r <- run_cf("condition", "ordered(condition) + log(year) + I(year^2) + strata(subject_ID)", name = "years", mapping = years, table = few3)
expect(r$status == 0 && no_estimate(prevalence(r)) && any(grepl("almost the same numbers: log(year) and condition. ", r$log, fixed = TRUE) & grepl(" Take log(year) out (", r$log, fixed = TRUE)), paste("15e: ordered(condition) next to log(year) and its square:", if (r$status) failed("", r) else paste(c(shown(prevalence(r)), grep("Within", r$log, value = TRUE)), collapse = " | ")))
# A row that compares persons keeps its own text next to them. When products are alike, only their number is named
r <- run_cf("smoking", "smoking * (condition * I(year^2)) + strata(subject_ID)", name = "years", mapping = years, table = few3); x <- prevalence(r)
expect(r$status == 0 && no_estimate(x) && all(endsWith(x$error, ifelse(x$term == "smoking", "and this effect is a difference between subject_ID groups", "and there the columns with I(year^2) are almost the same numbers"))), paste("15e: smoking * (condition * I(year^2)):", if (r$status) failed("", r) else shown(x)))
# For each term, the log says which others are in the way of its own rows: not year, which condition:year itself needs
r <- run_cf("condition", "condition * year + I(year^2) + (1 | subject_ID)", name = "years", mapping = years, table = few3); x <- prevalence(r)
expect(r$status == 0 && no_estimate(x) && all(endsWith(x$error, ifelse(x$term == "condition", "together with year and I(year^2)", "together with I(year^2)")) | x$term == "condition" & endsWith(x$error, "together with year")) &&
       any(grepl("^condition:year has no prevalence estimate in 2 of its 2 rows .* change together with I\\(year\\^2\\)\\. Without I\\(year\\^2\\), these rows have an estimate\\.$", r$log)) && any(grepl("^condition has no prevalence estimate in 2 of its 2 rows .* Without year", r$log)),
       paste("15e: condition * year + I(year^2):", if (r$status) failed("", r) else paste(c(shown(x), grep("prevalence estimate", r$log, value = TRUE)), collapse = " | ")))

# 15f. strata(): clogit() takes exp() of a sum that also holds the differences between the persons, though they drop out of its model. Next to something that differs much between persons and little within them, such as the age at each visit,
# this sum got larger than exp() can take, and p-values were missing, or wrong without a word (1e-190 in place of 0.35). They must be those of the same model with the age counted from each person's own mean. When the variable is alike to
# a covariate within the persons to three or four digits only, its p-values are right: those of its part that is not in the covariate. And covariates that are alike among themselves (the days, and an age computed from them) take no number away
then <- map15; s <- as.integer(factor(then$subject_ID)); then$age_then <- round(30 + 2.1 * s + 0.25 * then$visit + c(0, 0, 0, 0.01)[(s * then$visit) %% 4 + 1], 2); then$age_own <- then$age_then - ave(then$age_then, then$subject_ID)
set.seed(6); then$days <- 91 * (then$visit - 1) + sample(-5:5, 60, TRUE); then$aged <- round(30 + 2.1 * s + then$days / 365.25, 6); rest <- function(v, x) resid(lm(reformulate(c("subject_ID", x), v), then)); then$decimals <- scale(rest("aged", "days"))[, 1]
then$rest1 <- rest("visit", "log(year)"); then$rest2 <- rest("visit", "sqrt(year + 20000)"); then[c("z1", "z2")] <- qr.Q(qr(apply(cbind(then$both, !then$both) * then$year^2, 2, function(x) x - ave(x, then$subject_ID)))); then$fifth <- paste0("g", (s - 1) %/% 4); then <- write_map(then, "then.txt")
for (p in list(c("condition", "age_then + strata(subject_ID)", "condition", "age_own + strata(subject_ID)"), c("visit", "batch + age_then + strata(subject_ID)", "visit", "batch + age_own + strata(subject_ID)"), c("visit", "log(year) + strata(subject_ID)", "rest1", "log(year) + strata(subject_ID)"),
               c("visit", "sqrt(year + 20000) + strata(subject_ID)", "rest2", "sqrt(year + 20000) + strata(subject_ID)"), c("visit", "sqrt(year + 20000) + (1 | subject_ID)", "rest2", "sqrt(year + 20000) + (1 | subject_ID)"), c("condition", "days + aged + (1 | subject_ID)", "condition", "days + decimals + (1 | subject_ID)"),
               c("condition", "days + aged + strata(subject_ID)", "condition", "days + decimals + strata(subject_ID)"), c("condition", "condition + both:condition + both:I(year^2) + strata(subject_ID)", "condition", "condition + both:condition + z1 + z2 + strata(subject_ID)"),
               c("condition", "condition_color + age_then + strata(subject_ID)", "condition", "age_then + condition_color + strata(subject_ID)"),   # condition_color only repeats condition, so the rows are adjusted for the age alone, in any order
               c("condition", "poly(age, 2) + strata(subject_ID)", "condition", "age + I(age^2) + strata(subject_ID)"))) {   # one age per person: poly() gives its samples values that differ in the last digit, and this rounding is no covariate
  r <- run_cf(p[1], p[2], name = "then", mapping = then, table = few); ref <- run_cf(p[3], p[4], name = "then_ref", mapping = then, table = few); expect(r$status == 0 && ref$status == 0, failed(paste("15f:", p[2]), if (r$status) r else ref)); if (r$status || ref$status) next
  x <- in_order(r, "prevalence"); y <- in_order(ref, "prevalence"); far <- abs(log(x$pval / y$pval)) > .01
  expect(nrow(x) == nrow(y) && estimated(y) && identical(is.na(x$pval), is.na(y$pval)) && !any(far, na.rm = TRUE), sprintf("15f: %s ~ %s: of %d p-values, %d are missing and %d wrong, such as %s", p[1], p[2], sum(!is.na(y$pval)), sum(is.na(x$pval) & !is.na(y$pval)), sum(far, na.rm = TRUE),
         paste(sprintf("%.2g in place of %.2g", x$pval, y$pval)[order(-abs(log(x$pval / y$pval)))[1:2]], collapse = ", ")))
}
r <- run_cf("condition", "days + aged + strata(subject_ID)", name = "then", mapping = then, table = few); expect(r$status == 0 && estimated(prevalence(r)) && !any(grepl("Within|almost the same", r$log)), paste("15f: days + aged + strata(subject_ID):", if (r$status) failed("", r) else paste(c(shown(prevalence(r)), grep("NOTE", r$log, value = TRUE)), collapse = " | ")))
# A covariate that repeats the variable takes none of its numbers away, also after one that is the same at every visit: with five groups of persons in its place, as many columns, the variable has the same numbers
rs <- lapply(c("condition_color * dna_conc", "fifth"), function(x) run_cf("condition", paste("smoking + condition * dna_conc +", x, "+ strata(subject_ID)"), name = "then", mapping = then, table = few)); x <- lapply(rs, in_order, "prevalence"); i <- grepl(" at ", x[[1]]$contrast)
expect(sum(i) == 60 && identical(x[[1]]$contrast, x[[2]]$contrast) && isTRUE(all.equal(x[[1]]$pval[i], x[[2]]$pval[i], tolerance = 1e-6)), paste("15f: next to condition_color * dna_conc:", if (any(vapply(rs, `[[`, 0, "status") > 0)) failed("", rs[[1]]) else paste(signif(x[[1]]$pval[i], 3)[1:4], "in place of", signif(x[[2]]$pval[i], 3)[1:4], collapse = ", ")))
# The message names what is in the way of the variable, not covariates that are alike among themselves, and it knows that taking one of the two out is enough
r <- run_cf("condition", "condition * (ns(year, 2) + days) + I(year^3) + aged + strata(subject_ID)", name = "then", mapping = then, table = few3)
expect(r$status == 0 && no_estimate(prevalence(r)) && any(grepl("almost the same numbers: ns(year, 2) and I(year^3). The", r$log, fixed = TRUE) & grepl("have no number. Take one of them out (", r$log, fixed = TRUE)),
       paste("15f: condition * (ns(year, 2) + days) + I(year^3) + aged:", if (r$status) failed("", r) else paste(grep("Within", r$log, value = TRUE), collapse = " | ")))
# A taxon that only one visit has, or lacks, is the clearest association of all. The coefficients of the other visits, and those of the covariates, are 0 then. coxph.fit() warned of each one that one more step would
# still move by more than 1e-9, and this took the q-values of all rows of the taxon. With 20 persons at 3 visits and the samples that MaAsLin 3 adds, the numbers next to strata() alone are log(61) and 0, with sqrt(186 / 61) and sqrt(6)
at <- map15$condition[match(strsplit(readLines(few3, 1), "\t")[[1]][-1], map15[[1]])]; only <- function(name, visits) paste(c(name, 50 * (at %in% visits)), collapse = "\t")
lone <- file.path(tmp, "lone.tsv"); writeLines(c(readLines(few3), only("only_B", "B"), only("only_C", "C"), only("not_A", c("B", "C"))), lone)
for (f in c("strata(subject_ID)", "condition * age + batch + strata(subject_ID)", "age + smoking + dna_conc + strata(subject_ID)", "condition * batch + age + probing_depth + strata(subject_ID)")) {
  r <- run_cf("condition", f, name = "one_visit", mapping = then, table = lone); x <- if (!r$status) prevalence(r); x <- x[grepl("^(only|not)_", x$Feature), ]
  expect(r$status == 0 && nrow(x) >= 6 && !anyNA(x$pval) && !anyNA(x$qval) && all(is.na(x$error)), paste0("15f: taxa of one visit next to ", f, ": ", if (r$status) failed("", r) else sprintf("%d of %d rows have a p-value and no q-value: %s", sum(is.na(x$qval) & !is.na(x$pval)), nrow(x), x$error[is.na(x$qval)][1])))
  if (f == "strata(subject_ID)") { x <- x[x$Feature == "only_B", ]; x <- x[order(x$contrast), ]; expect(isTRUE(all.equal(c(x$coef, x$stderr, x$pval[1]), c(log(61), 0, sqrt(186 / 61), sqrt(6), 2 * pnorm(-log(61) / sqrt(186 / 61))), tolerance = 1e-5)), paste("15f: a taxon that only visit B has:", paste(signif(c(x$coef, x$stderr, x$pval), 5), collapse = ", "))) }
}
# The same warning came in large studies next to a covariate that hardly any sample has: here one of 1,800 samples, after antibiotics, lacks every taxon. The likelihood then comes to rest before the coefficient of the antibiotics does.
# The rows of the visits are right, but all of them lost their q-values
large <- data.frame(`#SampleID` = sprintf("L%d", 1:1800), person = paste0("p", rep(1:600, each = 3)), visit = c("A", "B", "C"), antibiotics = rep(c("no", "yes", "no"), c(1798, 1, 1)), check.names = FALSE)
taxa <- t(vapply(c(30, 50, 70, 90), function(k) (20 + (k * 1:1800) %% 17) * ((7 * rep(1:600, each = 3)) %% 600 < c(120, 240, 180) + k & large$antibiotics == "no"), numeric(1800))); dimnames(taxa) <- list(paste0("taxon", 1:4), large[[1]])
r <- run_cf("visit", "antibiotics + strata(person)", name = "large_study", mapping = write_map(large, "large.txt"), table = write_reads(rbind(taxa, always = 50), "large.tsv")); x <- if (!r$status) prevalence(r); x <- x[x$Feature != "always", ]
expect(r$status == 0 && nrow(x) == 8 && !anyNA(x$pval) && !anyNA(x$qval) && all(is.na(x$error)), paste("15f: 1,800 samples, one of them after antibiotics:", if (r$status) failed("", r) else shown(x)))

# 16. (Task 11d, revision 1) centring follows validate_formula() (C7): age in age + age:condition is divided by its SD but
#     not centred, with the NOTE; TRUE/FALSE columns stay logical inside functions; a formula of comparisons is joined to
#     the variable in brackets; a grouping with one sample per group stops before MaAsLin 3 runs
r <- run_cf("age", "age:condition", name = "span")
expect(r$status == 0 && any(r$log == "NOTE: age is not centred, because centring it would change the model (the columns of age, age:condition would span a different space).") && !any(grepl("its effects are at", r$log)) &&   # the rows of a number are slopes, which hold at every value of it
       all(grepl("^per SD \\([0-9.]+\\) at condition = A \\(reference\\)$", r$tab$contrast[r$tab$term == "age"])), failed("16: age + age:condition", r))
mlg <- fixture; mlg$smoker <- mlg$smoking == "yes"; lg_map <- write_map(mlg, "map_lgl.txt")
r <- run_cf("probing_depth", "I(as.numeric(smoker) * age) + smoker", name = "lgl", mapping = lg_map)
expect(r$status == 0 && all(r$tab$term == "probing_depth") && nrow(r$tab) > 0, failed("16: functions of a TRUE/FALSE column", r))
r <- run_cf("probing_depth", "age > 50", name = "loose")
expect(r$status == 0 && all(r$tab$term == "probing_depth") && nrow(r$tab) > 0, failed("16: a comparison as the whole formula", r))
refused(run_cf("probing_depth", "(1 | subject_ID:visit)"),
        "has a different value for each of the 60 samples used, so its random effect cannot be told apart from the residual; remove the random effect (config key clinical_association: formula).",
        "16: one sample per group")

# 17. (Task 11d, revision 2) C7 decides what MaAsLin 3 fits, checked on the values, with copies of age centred beforehand
#     (age_c) and named with a space (`age yrs`): age + age:condition does not centre age, so its age rows differ from
#     age_c's; with condition + age:condition the age rows are age_c's (the span is the same, and the slope and the
#     interaction do not depend on centring); smoking + age + smoking:age centres age, which only the smoking rows show
#     (they are at the mean age only if age is centred), also for `age yrs`, whose name needs backticks
mc <- fixture; mc$age_c <- mc$age - mean(mc$age, na.rm = TRUE); mc[["age yrs"]] <- mc$age; c_map <- write_map(mc, "map_centred.txt")
rows <- function(r, term) { t <- r$tab[r$tab$term == term, c("Feature", "model", "coef", "stderr", "pval", "qval")]; t[order(t$model, t$Feature), -(1:2)] }
same <- function(a, b) nrow(a) > 0 && isTRUE(all.equal(a, b, tolerance = 1e-6, check.attributes = FALSE))
ra <- run_cf("age", "age:condition", name = "c7a", mapping = c_map); rc <- run_cf("age_c", "age_c:condition", name = "c7c", mapping = c_map)
expect(ra$status == 0 && rc$status == 0 && nrow(rows(ra, "age")) == nrow(rows(rc, "age_c")) && nrow(rows(ra, "age")) > 0 &&
       !isTRUE(all.equal(rows(ra, "age")$coef, rows(rc, "age_c")$coef, tolerance = 1e-6)),
       "17: age + age:condition does not centre age (C7): its age rows must differ from those of age centred beforehand")
ra <- run_cf("age", "condition + age:condition", name = "c7b", mapping = c_map); rc <- run_cf("age_c", "condition + age_c:condition", name = "c7d", mapping = c_map)
expect(ra$status == 0 && rc$status == 0 && same(rows(ra, "age"), rows(rc, "age_c")),
       "17: age + condition + age:condition: its age rows must equal those of age centred beforehand (the same span)")
rs <- lapply(c("age", "age_c", "`age yrs`"), function(a) run_cf("smoking", sprintf("%s + smoking:%s", a, a), name = "c7s", mapping = c_map))
expect(all(vapply(rs, `[[`, 0, "status") == 0) && same(rows(rs[[1]], "smoking"), rows(rs[[2]], "smoking")) && same(rows(rs[[1]], "smoking"), rows(rs[[3]], "smoking")),
       "17: smoking + age + smoking:age centres age (C7): the smoking rows must be the same for age, age centred beforehand and `age yrs`")
expect(all(rs[[3]]$tab$contrast[rs[[3]]$tab$term == "smoking"] == "yes vs no at `age yrs` = mean"), "17: a column whose name needs backticks is centred (C7), as a plain name is")

# 18. (Task 11d, fix round 4) a numeric column that is a term and a grouping (vgrp + (1 | subject_ID/vgrp), vgrp 1, 1, 2
#     over the visits of subjects 1-10 and 2, 3, 3 over those of subjects 11-20) stays a slope: the grouping gets a factor
#     column of its own (R<k>_), so the fit is that of a copy of the column (vgrp2) as the term, differs from that of
#     factor(vgrp), and log(vgrp) can be computed (7c80147 made vgrp a factor everywhere: the table of factor(vgrp), and
#     'log' not meaningful for factors). 12 features keep it quick
mv <- fixture; s18 <- as.integer(factor(mv$subject_ID)); mv$vgrp <- ifelse(s18 <= 10, c(1, 1, 2)[mv$visit], c(2, 3, 3)[mv$visit]); mv$vgrp2 <- mv$vgrp
v_map <- write_map(mv, "map_vgrp.txt"); sub12 <- file.path(tmp, "sub12.tsv"); writeLines(head(readLines(tsv), 14), sub12)
rv <- lapply(c("vgrp", "vgrp2", "factor(vgrp)", "log(vgrp)"), function(t) run_cf("probing_depth", paste(t, "+ (1 | subject_ID/vgrp)"), name = "vg", mapping = v_map, table = sub12))
expect(all(vapply(rv, `[[`, 0, "status") == 0) && nrow(rv[[1]]$tab) > 0 && identical(rv[[1]]$tab, rv[[2]]$tab) && nrow(rv[[4]]$tab) > 0 &&
       !isTRUE(all.equal(rv[[1]]$tab$coef, rv[[3]]$tab$coef, tolerance = 1e-6)),
       "18: vgrp + (1 | subject_ID/vgrp): vgrp is a slope (the table of its copy vgrp2, not that of factor(vgrp)), and log(vgrp) runs")

unlink(tmp, recursive = TRUE)
