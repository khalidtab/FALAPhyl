# Task 8: mixed-model alpha diversity (alpha_lmm.R)
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))
.libPaths(c(test_lib, .libPaths()))
suppressWarnings(suppressMessages({ library(lmerTest); library(emmeans) }))

tsv <- file.path(root, "tests", "data", "test.tsv")
map <- file.path(root, "tests", "data", "test.txt")
gen <- file.path(root, "workflow", "scripts", "alpha_generate.R")
lmm <- file.path(root, "workflow", "scripts", "alpha_lmm.R")
tmp <- tempfile("alphalmm"); dir.create(tmp)

# Alpha diversity files written by the real upstream script (rule alpha_div_calc), from the layout of
# data/tsv/{sample}.tsv (the fixture's first line, "# Constructed from biom file", is not in that file)
filt <- file.path(tmp, "test.tsv")
writeLines(readLines(tsv)[-1], filt)
calc <- function(metric, input = filt) {
  out <- file.path(tmp, paste0("calc_", metric, "_", basename(input)))
  r <- run_script(gen, c("-i", shQuote(input), "-a", metric, "-o", shQuote(out)))
  expect(r$status == 0 && file.exists(out), paste("alpha_generate.R failed for", metric, paste(r$stderr, collapse = " ")))
  out
}
run_lmm <- function(input, formula = "condition + age", random = "subject_ID", mapping = map, out = file.path(tmp, "out.txt")) {
  unlink(out)
  # --random= is the form rule alpha_lmm_ uses: Snakemake's {x:q} writes nothing at all for an empty string
  r <- run_script(lmm, c("-i", shQuote(input), "-m", shQuote(mapping), "-f", shQuote(formula), paste0("--random=", shQuote(random)),
                         "-n", "main", "-o", shQuote(out)))
  r$out <- if (file.exists(out)) readLines(out, warn = FALSE) else character()
  r
}
# A section is a "## <title>" line followed by a tab-separated table that ends at the next blank line
section <- function(lines, title) {
  start <- which(startsWith(lines, paste("##", title)))
  expect(length(start) == 1, paste("section not found once:", title))
  end <- which(lines == "" & seq_along(lines) > start)[1]
  if (is.na(end)) end <- length(lines) + 1
  read.delim(text = lines[(start + 1):(end - 1)], check.names = FALSE, stringsAsFactors = FALSE)
}
near <- function(a, b, tol = 1e-4) isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tol))
ok <- function(r, what) expect(r$status == 0 && length(r$out) > 0, paste(what, "failed:", paste(r$stderr, collapse = " ")))
complete_data <- function(calc_file, metric, vars = c("condition", "age", "subject_ID"), mapping = map) {
  a <- read.delim(calc_file, check.names = FALSE)
  m <- read.delim(mapping, check.names = FALSE, stringsAsFactors = TRUE)
  d <- merge(m, a[, c("Samples", metric)], by.x = "#SampleID", by.y = "Samples")
  d[complete.cases(d[, vars]), ]
}
centring_line <- function(d) sprintf("# numeric covariates centred at their mean before fitting: age (%.6g);", mean(d$age))
write_tab <- function(x, file) { write.table(x, file, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"); file }

shannon <- calc("Shannon")
chao1 <- calc("Chao1")

# 1. lmer: ANOVA rows for condition and age, n = 57 after the NA drop (Review Focus 2), and every required section
r <- run_lmm(shannon)
ok(r, "lmer on Shannon")
expect("# n = 57 (3 dropped: missing age)" %in% r$out, "missing the '# n = 57 (3 dropped: missing age)' header")
expect(any(grepl("^# response: Shannon \\(untransformed\\)", r$out)), "the response line must say Shannon is untransformed")
expect(any(grepl("lmerTest::lmer\\(Shannon ~ condition \\+ age \\+ \\(1 \\| subject_ID\\)\\)", r$out)), "model line missing")
aov <- section(r$out, "Type III ANOVA")
expect(all(c("condition", "age") %in% aov$Term), "ANOVA rows for condition and age missing")
expect(all(aov[["Pr(>F)"]] >= 0 & aov[["Pr(>F)"]] <= 1), "ANOVA p-values outside [0, 1]")
expect(any(grepl("^## Type III ANOVA .*Satterthwaite", r$out)), "the ANOVA title must name Satterthwaite's method")
d <- complete_data(shannon, "Shannon")
expect(nrow(d) == 57, "reference data should have 57 complete samples")
expect(any(startsWith(r$out, centring_line(d))), "the header must say that age was centred at its mean, and give the mean")
d$age <- d$age - mean(d$age)   # the script centres numeric covariates; only the intercept changes in this model
fit <- lmerTest::lmer(Shannon ~ condition + age + (1 | subject_ID), data = d)
ref <- anova(fit, type = "III", ddf = "Satterthwaite")
expect(near(aov[aov$Term == "condition", "F value"], ref["condition", "F value"]) &&
       near(aov[aov$Term == "age", "DenDF"], ref["age", "DenDF"]), "ANOVA differs from a direct lmerTest fit")
cf <- section(r$out, "Fixed-effect coefficients")
expect(identical(cf$Term, c("(Intercept)", "conditionB", "conditionC", "age")), "coefficient rows wrong")
ci <- contest(fit, diag(length(fixef(fit))), joint = FALSE, confint = TRUE, level = 0.95)
expect(near(cf[["2.5 %"]], ci$lower) && near(cf[["97.5 %"]], ci$upper) && near(cf$Estimate, ci$Estimate),
       "coefficients or 95% CI differ from lmerTest::contest()")
ct <- section(r$out, "Pairwise contrasts: condition")
expect(setequal(ct$contrast, c("A - B", "A - C", "B - C")), "Tukey contrasts for condition missing")
emm <- as.data.frame(pairs(emmeans(fit, "condition", lmer.df = "satterthwaite"), adjust = "tukey"))
expect(near(ct$p.value, emm$p.value), "contrast p-values differ from emmeans (Tukey)")
expect(any(grepl("^## Pairwise contrasts: condition .*Tukey", r$out)), "the contrast title must say Tukey")
expect(!any(grepl("^## Pairwise contrasts: age", r$out)), "age is numeric and must not get pairwise contrasts")
re <- section(r$out, "Random effects")
expect(near(re[re$Group == "subject_ID", "Variance"], as.data.frame(VarCorr(fit))$vcov[1]), "random-effect variance wrong")
expect("Residual" %in% re$Group, "residual variance missing")
dg <- section(r$out, "Residual diagnostics")
expect(near(dg[dg$Test == "Shapiro-Wilk", "p.value"], shapiro.test(residuals(fit))$p.value), "Shapiro p of the residuals wrong")

# 2. Chao1 is modelled on log1p, and the output says so
r <- run_lmm(chao1)
ok(r, "lmer on Chao1")
expect(any(grepl("^# response: log1p\\(Chao1\\)", r$out)), "Chao1 must be modelled on log1p and the output must say so")
expect("# NOTE: boundary (singular) fit: see help('isSingular')" %in% r$out && any(grepl("boundary (singular) fit", r$stderr, fixed = TRUE)),
       "the singular-fit note must be in the output header and in the log")
d <- complete_data(chao1, "Chao1")
fit <- suppressMessages(lmerTest::lmer(log1p(Chao1) ~ condition + age + (1 | subject_ID), data = d))   # singular fit on this fixture
cf <- section(r$out, "Fixed-effect coefficients")
expect(near(cf[cf$Term == "conditionB", "Estimate"], fixef(fit)[["conditionB"]]), "Chao1 coefficient is not on the log1p scale")

# 3. a formula column that is not in the mapping file stops with its name and the config key (Review Focus 1)
r <- run_lmm(shannon, formula = "condition + not_a_col")
expect(r$status != 0, "unknown formula column should fail")
expect(any(grepl("not_a_col", r$stderr)) && any(grepl("alpha_models", r$stderr)), "error must name not_a_col and alpha_models")
expect(length(r$out) == 0, "no output on error")

# 4. so does an unknown random-effect column
r <- run_lmm(shannon, random = "subjectID")
expect(r$status != 0, "unknown random column should fail")
expect(any(grepl("subjectID", r$stderr)) && any(grepl("alpha_models", r$stderr)) && any(grepl("random", r$stderr)),
       "error must name subjectID, alpha_models and random")

# 5. random "" -> lm; its Type III F equals drop1() for a model without interactions
r <- run_lmm(shannon, random = "")
ok(r, "lm on Shannon")
expect(any(grepl("^# model: lm\\(Shannon ~ condition \\+ age\\)", r$out)), "empty random must fit lm")
expect("# n = 57 (3 dropped: missing age)" %in% r$out, "lm: n header wrong")
aov <- section(r$out, "Type III ANOVA")
d <- complete_data(shannon, "Shannon", c("condition", "age"))
ref <- drop1(lm(Shannon ~ condition + age, data = d), test = "F")
expect(near(aov[aov$Term == "condition", "F value"], ref["condition", "F value"]) &&
       near(aov[aov$Term == "age", "Pr(>F)"], ref["age", "Pr(>F)"]), "lm ANOVA differs from drop1()")
re <- section(r$out, "Random effects")
expect(identical(re$Group, "Residual"), "lm has no random effect, only the residual variance")
expect(nrow(section(r$out, "Pairwise contrasts: condition")) == 3, "lm: Tukey contrasts missing")

# 6. lm with an interaction: Type III tests are SAS-style (independent of contrast coding), and the emmeans note is kept
r <- run_lmm(shannon, formula = "condition * smoking", random = "")
ok(r, "lm with interaction")
aov <- section(r$out, "Type III ANOVA")
d <- complete_data(shannon, "Shannon", c("condition", "smoking"))
jt <- as.data.frame(joint_tests(lm(Shannon ~ condition * smoking, data = d)))   # its F.ratio is rounded to 3 decimals; p is not
expect(near(aov[aov$Term == "condition", "Pr(>F)"], jt[jt[["model term"]] == "condition", "p.value"]) &&
       near(aov[aov$Term == "smoking", "Pr(>F)"], jt[jt[["model term"]] == "smoking", "p.value"]),
       "lm Type III main effects must not depend on treatment coding")
expect("# n = 60" %in% r$out, "no NA in condition/smoking: n = 60")
expect(any(grepl("^# NOTE: Results may be misleading due to involvement in interactions", r$out)), "emmeans interaction note lost")

# 7. non-syntactic sample IDs: Observed comes back from phyloseq as make.names() IDs ("P-01" -> "P.01"); still matched
ids <- sprintf("P-%02d", 1:60)
tl <- readLines(filt); hdr <- strsplit(tl[1], "\t")[[1]]; hdr[-1] <- ids[match(hdr[-1], sprintf("S%02d", 1:60))]
tl[1] <- paste(hdr, collapse = "\t")
pfilt <- file.path(tmp, "pids.tsv"); writeLines(tl, pfilt)
ml <- readLines(map); ml[-1] <- sub("^S", "P-", ml[-1]); pmap <- file.path(tmp, "pids.txt"); writeLines(ml, pmap)
pobs <- calc("Observed", pfilt)
expect("P.01" %in% read.delim(pobs)$Samples, "fixture check: phyloseq should rewrite P-01 as P.01 for Observed")
r <- run_lmm(pobs, mapping = pmap)
ok(r, "lmer on Observed with non-syntactic IDs")
expect("# n = 57 (3 dropped: missing age)" %in% r$out, "non-syntactic IDs: n header wrong")
expect(any(grepl("^# response: log1p\\(Observed\\)", r$out)), "Observed must be modelled on log1p")

# 8. a non-finite value (InvSimpson of an empty sample is Inf) is left out and reported, not dropped silently
a <- read.delim(shannon, check.names = FALSE); a$Shannon[a$Samples == "S10"] <- Inf
inf_file <- file.path(tmp, "calc_inf.txt"); write.table(a, inf_file, sep = "\t", quote = FALSE, row.names = FALSE)
nested <- file.path(tmp, "models", "test", "Shannon_main.txt")   # folder does not exist yet (rule alpha_div may delete it)
r <- run_lmm(inf_file, out = nested)
ok(r, "lmer with a non-finite value, written to a new folder")
expect("# n = 56 (3 dropped: missing age)" %in% r$out, "non-finite: n header wrong")
expect(any(grepl("^# also left out: 1 sample with a non-finite Shannon value \\(S10\\)", r$out)), "non-finite sample not reported")

# 9. factor x covariate interaction: the Type III main effect of condition is at the mean age, where the Tukey contrasts
# are, not at age 0 (the data span 34-70). The planted slopes cross near the mean age, so condition differs only away from it.
m9 <- read.delim(map, check.names = FALSE, stringsAsFactors = FALSE)
set.seed(7)
age9 <- ifelse(is.na(m9$age), 55, m9$age)
planted <- write_tab(data.frame(Samples = m9[[1]], Shannon = 3 + c(A = .03, B = -.03, C = 0)[m9$condition] * (age9 - 52.1) + rnorm(60, 0, .1)),
                     file.path(tmp, "calc_slopes.txt"))
d <- complete_data(planted, "Shannon")
raw <- lmerTest::lmer(Shannon ~ condition * age + (1 | subject_ID), data = d)   # uncentred age
at_mean <- as.data.frame(joint_tests(raw, cov.reduce = mean, lmer.df = "satterthwaite"))   # condition at the mean age
r <- run_lmm(planted, formula = "condition * age")
ok(r, "lmer with condition * age")
aov <- section(r$out, "Type III ANOVA")
expect(near(aov[aov$Term == "condition", "Pr(>F)"], at_mean[at_mean[["model term"]] == "condition", "p.value"]),   # its df2 is rounded
       "lmer: the condition main effect must be tested at the mean age (emmeans joint_tests)")
ref <- anova(raw, type = "III", ddf = "Satterthwaite")
expect(near(aov[aov$Term == "age", "F value"], ref["age", "F value"]) && near(aov[aov$Term == "condition:age", "F value"], ref["condition:age", "F value"]),
       "centring must not change the tests of age and of the interaction")
ct <- section(r$out, "Pairwise contrasts: condition")
expect(aov[aov$Term == "condition", "Pr(>F)"] > 0.05 && all(ct$p.value > 0.05),
       "the Type III test of condition and its Tukey contrasts must agree (no difference at the mean age)")
expect(any(startsWith(r$out, centring_line(d))), "interaction: the centring of age must be stated")
r <- run_lmm(planted, formula = "condition * age", random = "")
ok(r, "lm with condition * age")
aov <- section(r$out, "Type III ANOVA")
at_mean <- as.data.frame(joint_tests(lm(Shannon ~ condition * age, data = d), cov.reduce = mean))
expect(near(aov[aov$Term == "condition", "Pr(>F)"], at_mean[at_mean[["model term"]] == "condition", "p.value"]),
       "lm: the condition main effect must be tested at the mean age (emmeans joint_tests)")
# a covariate that cannot be centred in the data (used inside an expression) gets a warning; scale(x, scale = FALSE) centres it
r <- run_lmm(planted, formula = "condition * log(age)", random = "")
ok(r, "lm with condition * log(age)")
expect(any(startsWith(r$out, "# WARNING: log(age) is in an interaction (condition:log(age)) but is not centred")),
       "an uncentred log(age) in an interaction must be warned about")
r <- run_lmm(planted, formula = "condition * scale(log(age), scale = FALSE)", random = "")
ok(r, "lm with a centred log(age)")
expect(!any(grepl("not centred", r$out)), "a centred expression needs no warning")

# 10. TRUE/FALSE columns (read as logical) and factor(x) terms are factors like text columns: the same Type III tests as
# a yes/no coding (sum-to-zero contrasts in lm), and pairwise contrasts of their own
mt <- read.delim(map, check.names = FALSE, stringsAsFactors = FALSE)
mt$smoker <- mt$smoking == "yes"   # written as TRUE/FALSE
mt$smoke01 <- as.integer(mt$smoking == "yes")
tf_map <- write_tab(mt, file.path(tmp, "map_tf.txt"))
expect(is.logical(read.delim(tf_map)$smoker), "fixture check: read.delim should read the TRUE/FALSE column as logical")
set.seed(1)
tf_calc <- write_tab(data.frame(Samples = mt[[1]], Shannon = 3 + rnorm(60, 0, .4) + 0.3 * (mt$condition == "B") * (mt$smoking == "yes")),
                     file.path(tmp, "calc_tf.txt"))
d <- complete_data(tf_calc, "Shannon", c("condition", "smoking"), tf_map)
jt <- as.data.frame(joint_tests(lm(Shannon ~ condition * smoking, data = d)))
for (random in c("", "subject_ID")) {
  outs <- lapply(c(smoking = "condition * smoking", smoker = "condition * smoker", smoke01 = "condition * factor(smoke01)"), function(f) {
    r <- run_lmm(tf_calc, formula = f, random = random, mapping = tf_map)
    ok(r, paste0(f, " (random '", random, "')"))
    r$out
  })
  aovs <- lapply(outs, function(o) section(o, "Type III ANOVA")[, -1])
  expect(isTRUE(all.equal(aovs$smoker, aovs$smoking)) && isTRUE(all.equal(aovs$smoke01, aovs$smoking)),
         paste0("TRUE/FALSE and factor(0/1) must give the same Type III tests as yes/no (random '", random, "')"))
  if (!nzchar(random)) expect(near(aovs$smoker[["Pr(>F)"]], jt$p.value), "lm: Type III with a TRUE/FALSE column differs from joint_tests()")
  ct <- lapply(names(outs), function(v) section(outs[[v]], paste("Pairwise contrasts:", v)))
  expect(all(vapply(ct, nrow, 1) == 1) && near(ct[[2]]$estimate, ct[[1]]$estimate) && near(ct[[3]]$p.value, ct[[1]]$p.value),
         paste0("each coding of smoking needs the same pairwise contrast (random '", random, "')"))
}
r <- run_lmm(tf_calc, formula = "smoker + age", mapping = tf_map)
ok(r, "a TRUE/FALSE column as the only factor")
expect(nrow(section(r$out, "Pairwise contrasts: smoker")) == 1, "a TRUE/FALSE column alone must get its pairwise contrast")

# 11. designs that lm/lmer cannot fit stop with the column and the config key, and write nothing
fails_with <- function(r, what, patterns) {
  err <- paste(r$stderr, collapse = " ")
  expect(r$status != 0 && length(r$out) == 0, paste(what, "should fail without output; stderr:", err))
  for (p in c(patterns, "config key alpha_models")) expect(grepl(p, err, fixed = TRUE), paste0(what, ": the error must contain \"", p, "\"; got: ", err))
}
ma <- mt[mt$condition == "A", ]
a_map <- write_tab(ma, file.path(tmp, "map_A.txt"))
sh <- read.delim(shannon, check.names = FALSE)
a_calc <- write_tab(sh[sh$Samples %in% ma[[1]], ], file.path(tmp, "calc_A.txt"))
fails_with(run_lmm(a_calc, formula = "condition", random = "", mapping = a_map), "a factor with one level",
           c("Column 'condition' has only one level ('A') among the 20 samples used", ": formula)"))
fails_with(run_lmm(a_calc, formula = "age", mapping = a_map), "one sample per subject",
           c("random-effect column 'subject_ID' has a different value for each of the 18 samples used", "random: \"\"", ": random)"))
fails_with(run_lmm(shannon, formula = "condition", random = "neg_control"), "a random column with one level",
           c("random-effect column 'neg_control' has only one level ('no')", "random: \"\"", ": random)"))
mn <- mt; mn$allNA <- NA; mn$const <- 5
na_map <- write_tab(mn, file.path(tmp, "map_na.txt"))
fails_with(run_lmm(shannon, formula = "condition + allNA", mapping = na_map), "an all-NA column",
           c("'allNA' in all 60 samples", ": formula)"))
fails_with(run_lmm(shannon, formula = "condition + const", mapping = na_map), "a constant covariate",
           c("Column 'const' has the same value (5) in all 60 samples used", ": formula)"))
fails_with(run_lmm(shannon, formula = "condition + log(age - 40)"), "a term that is not finite",
           c("'log(age - 40)' (column 'age') is not a finite number for", ": formula)"))
fails_with(run_lmm(shannon, formula = "1", random = ""), "a formula without terms", c("The formula '1' has no terms to test", ": formula)"))

# 12. a model name that is not a plain file-name word (here with a space) stops Snakemake at parse time with the key and
# the name; the unquoted shell line used to split it into a stray log file and a bad option. Needs snakemake:
# FALAPHYL_SNAKEMAKE, else the falaphyl-smk env's, else the one on the PATH.
smk <- Sys.getenv("FALAPHYL_SNAKEMAKE", "/Users/khaled/.local/share/mamba/envs/falaphyl-smk/bin/snakemake")
if (!file.exists(smk)) smk <- unname(Sys.which("snakemake"))
if (nzchar(smk) && file.exists(smk)) {
  wd <- file.path(tmp, "smk"); dir.create(file.path(wd, "data"), recursive = TRUE)
  file.symlink(file.path(root, "workflow"), file.path(wd, "workflow"))
  file.copy(file.path(root, "data", "falaphyl.yaml"), file.path(wd, "data"))
  writeLines(c("alpha_models:", "  - name: \"main model\"", "    formula: \"condition + age\"", "    random: \"subject_ID\""), file.path(wd, "space.yaml"))
  smk_list <- function(configs) {
    cmd <- sprintf("cd %s && %s -s workflow/snakefile --list --configfile %s 2>&1", shQuote(wd), shQuote(smk), paste(shQuote(configs), collapse = " "))
    out <- suppressWarnings(system2("sh", c("-c", shQuote(cmd)), stdout = TRUE))
    list(status = if (is.null(attr(out, "status"))) 0 else attr(out, "status"), out = paste(out, collapse = "\n"))
  }
  test_cfg <- file.path(root, "tests", "falaphyl_test.yaml")
  s <- smk_list(test_cfg)
  expect(s$status == 0 && grepl("alpha_lmm_", s$out), paste("snakemake --list with the test config failed:", s$out))
  s <- smk_list(c(test_cfg, file.path(wd, "space.yaml")))
  expect(s$status != 0 && grepl("alpha_models", s$out) && grepl("'main model'", s$out),
         paste("a model name with a space must stop Snakemake at parse time, naming alpha_models and the name:", s$out))
} else message("test_alpha_lmm.R: snakemake not found (set FALAPHYL_SNAKEMAKE); block 12, the model-name check, was skipped")

# 13. (Task 11c) prepare_model() in model_utils.R is shared with the beta models, which check their blocks column on their
#     own: an alpha model's sample with a blank random-effect value is still dropped and reported, not a stop
mb <- read.delim(map, check.names = FALSE, colClasses = "character"); mb$subject_ID[mb[[1]] %in% c("S05", "S07")] <- ""
r <- run_lmm(shannon, mapping = write_tab(mb, file.path(tmp, "blank_subject.txt")))
ok(r, "lmer with two blank subject_ID values")
expect("# n = 55 (5 dropped: missing age, subject_ID)" %in% r$out, "blank random-effect values must still be dropped and reported")

unlink(tmp, recursive = TRUE)
