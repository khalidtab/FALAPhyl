# Task 7: taxon association with clinical variables (clinical_association.R, MaAsLin 3)
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))

tsv <- file.path(root, "tests", "data", "test.tsv")
map <- file.path(root, "tests", "data", "test.txt")
ca  <- file.path(root, "workflow", "scripts", "clinical_association.R")
tmp <- tempfile("clinical"); dir.create(tmp)

run_ca <- function(variable, covariates = "", random = "", prev = "0.1", name = "out", mapping = map, table = tsv) {
  out <- file.path(tmp, paste0(name, ".tsv")); svg <- file.path(tmp, paste0(name, ".svg"))
  unlink(c(out, svg))
  r <- run_script(ca, c("-i", shQuote(table), "-m", shQuote(mapping), "-v", shQuote(variable), "-c", shQuote(covariates),
                        "-r", shQuote(random), "-p", prev, "-o", shQuote(out), "-s", shQuote(svg), "-x", "8", "-y", "6"))
  r$log <- c(r$stdout, r$stderr)
  r$tab <- if (file.exists(out)) read.delim(out, check.names = FALSE, quote = "", stringsAsFactors = FALSE) else NULL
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
num <- fixture
num$subject_ID <- as.integer(sub("subj", "", num$subject_ID))
r <- run_ca("probing_depth", random = "subject_ID", name = "pd_num", mapping = write_map(num, "num_ids.txt"))
expect(r$status == 0, failed("numeric subject IDs", r))
same <- function(t) { t <- t[order(t$model, t$Feature), c("Feature", "model", "coef", "pval", "qval", "N")]; rownames(t) <- NULL; t }
expect(isTRUE(all.equal(same(pd), same(r$tab), tolerance = 1e-6)), "numeric subject IDs must give the same results as text IDs")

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

# 8. column names that are not valid R names (spaces, brackets) work: maaslin3 only sees renamed columns
odd <- file.path(tmp, "odd_names.txt")
l <- readLines(map)
l[1] <- sub("smoking", "smoking status", sub("probing_depth", "probing depth (mm)", l[1], fixed = TRUE), fixed = TRUE)
writeLines(l, odd)
r <- run_ca("probing depth (mm)", covariates = "smoking status", name = "odd", mapping = odd)
expect(r$status == 0, failed("column names with spaces", r))
expect(nrow(r$tab) == 240 && all(grepl("^per SD", r$tab$contrast)), "renamed columns: expected 120 features x 2 models")

# 9. The rule itself, run by Snakemake (local R, no conda) with an empty random_effect, and for "age" (both the variable
#    and the only covariate) empty covariates too. Snakemake's :q leaves an empty value unquoted, so a "-c {...:q}"
#    command stopped with 'short flag "c" requires an argument'. Only the clinical rules run: the feature table and
#    the mapping file are put in place, as rules filter_biom and the user would.
smk <- Sys.getenv("FALAPHYL_SNAKEMAKE", "/Users/khaled/.local/share/mamba/envs/falaphyl-smk/bin/snakemake")
if (!file.exists(smk)) smk <- unname(Sys.which("snakemake"))
if (!nzchar(smk)) {
  message("SKIP test_clinical.R part 9 (the rule): snakemake not found; set FALAPHYL_SNAKEMAKE")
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
                           "--config", shQuote('clinical_association={variables: [visit, age], covariates: [age], random_effect: ""}')),
                    stdout = smk_out, stderr = smk_out,
                    env = c(paste0("R_LIBS=", shQuote(test_lib)), paste0("PATH=", shQuote(paste(R.home("bin"), Sys.getenv("PATH"), sep = ":")))))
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
}

unlink(tmp, recursive = TRUE)
