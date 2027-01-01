# Task 7: taxon association with clinical variables (clinical_association.R, MaAsLin 3)
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))

tsv <- file.path(root, "tests", "data", "test.tsv")
map <- file.path(root, "tests", "data", "test.txt")
ca  <- file.path(root, "workflow", "scripts", "clinical_association.R")
tmp <- tempfile("clinical"); dir.create(tmp)

run_ca <- function(variable, covariates = "", random = "", prev = "0.1", name = "out", mapping = map, table = tsv, run = run_script) {
  out <- file.path(tmp, paste0(name, ".tsv")); svg <- file.path(tmp, paste0(name, ".svg"))
  unlink(c(out, svg))
  r <- run(ca, c("-i", shQuote(table), "-m", shQuote(mapping), "-v", shQuote(variable), "-c", shQuote(covariates),
                        "-r", shQuote(random), "-p", prev, "-o", shQuote(out), "-s", shQuote(svg), "-x", "8", "-y", "6"))
  r$log <- c(r$stdout, r$stderr)
  r$tab <- if (file.exists(out)) read.delim(out, check.names = FALSE, quote = "", stringsAsFactors = FALSE, encoding = "UTF-8") else NULL
  r$svg <- if (file.exists(svg)) paste(readLines(svg, warn = FALSE), collapse = "\n") else NULL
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
  r$svg <- if (file.exists(svg)) paste(readLines(svg, warn = FALSE), collapse = "\n") else NULL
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

# 12. group() is MaAsLin 3's joint test of the levels (no coefficient); ordered() compares successive levels
r <- run_cf("condition", "group(condition) + age", name = "grp")
expect(r$status == 0 && all(r$tab$term == "group(condition)") && all(is.na(r$tab$coef)) && all(r$tab$contrast == "joint test of A, B, C") &&
       grepl("joint tests of its levels", r$svg, fixed = TRUE), failed("12: group(condition)", r))
r <- run_cf("condition", "ordered(condition)", name = "ord")
expect(r$status == 0 && setequal(r$tab$contrast, c("B vs A", "C vs B")) && all(r$tab$term == "ordered(condition)"), failed("12: ordered(condition)", r))

# 13. refusals: the variable inside a function (M45), formula next to the legacy keys (M47), offset(), the variable's
#     term removed, and the variable's terms aliased with the formula's (M46); none of them runs MaAsLin 3
refused <- function(r, msg, what) expect(r$status != 0 && any(grepl(msg, r$stderr, fixed = TRUE)) && is.null(r$tab), paste(what, "must stop with:", msg, "got:", paste(tail(r$stderr, 3), collapse = " ")))
refused(run_cf("probing_depth", "log(probing_depth)"), "The clinical variable probing_depth is used inside 'log(probing_depth)' in the formula.", "13: M45")
refused(run_cf("probing_depth", "smoking", covariates = "age"), "Set either formula, or covariates and random_effect, not both; e.g. formula: \"age + smoking + (1 | subject_ID)\" (config key clinical_association: formula).", "13: M47")
refused(run_cf("probing_depth", "offset(log(age))"), "offset(log(age)) cannot be used in a clinical_association formula: MaAsLin 3 adds the same offset to its abundance model (log2 scale) and its prevalence model (log-odds scale)", "13: offset()")
refused(run_cf("probing_depth", "age - probing_depth"), "The formula removes the term of clinical variable probing_depth, which is always a term of its own; remove '- probing_depth' from the formula (config key clinical_association: formula).", "13: '- variable'")
refused(run_cf("condition", "visit + condition:visit"), "The terms of clinical variable condition are aliased with other terms of the formula (conditionB:visit, conditionC:visit): MaAsLin 3 cannot estimate them.", "13: M46")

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

# 16. (Task 11d, revision 1) centring follows validate_formula() (C7): age in age + age:condition is divided by its SD but
#     not centred, with the NOTE; TRUE/FALSE columns stay logical inside functions; a formula of comparisons is joined to
#     the variable in brackets; a grouping with one sample per group stops before MaAsLin 3 runs
r <- run_cf("age", "age:condition", name = "span")
expect(r$status == 0 && any(r$log == "NOTE: age is not centred, because centring it would change the model (the columns of age, age:condition would span a different space); its effects are at age = 0.") &&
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
