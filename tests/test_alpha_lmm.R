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
run_lmm <- function(input, formula = "condition + age", random = "subject_ID", mapping = map, out = file.path(tmp, "out.txt"), counts = "") {
  unlink(out)
  # --random= is the form rule alpha_lmm_ uses: Snakemake's {x:q} writes nothing at all for an empty string
  r <- run_script(lmm, c("-i", shQuote(input), "-m", shQuote(mapping), "-f", shQuote(formula), paste0("--random=", shQuote(random)),
                         if (nzchar(counts)) paste0("--counts=", shQuote(counts)), "-n", "main", "-o", shQuote(out)))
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

# 6b. each note stands once in the header: emmeans' notes say whose contrasts they are about, and lme4's warning on the scales
#     (from the formula, and again from the fit) is not repeated. The warnings of summary() are in the header too
notes_of <- function(r) grep("^# (NOTE|WARNING): ", r$out, value = TRUE)
r <- run_lmm(shannon, formula = "condition * smoking - 1")
expect(r$status == 0 && !anyDuplicated(notes_of(r)) &&
       all(paste0("# NOTE: Results may be misleading due to involvement in interactions (pairwise contrasts of ", c("condition", "smoking"), ")") %in% r$out),
       paste("6b: the interaction notes must name their factor:", paste(notes_of(r), collapse = " | ")))
md <- read.delim(map, check.names = FALSE); md$depth <- 20000 + 1500 * ((seq_len(nrow(md)) * 7) %% 60)
r <- run_lmm(shannon, formula = "condition + depth", mapping = write_tab(md, file.path(tmp, "depth.txt")))
expect(r$status == 0 && sum(grepl("very different scales", r$out)) == 1, paste("6b: lme4's warning on the scales must stand once:", paste(notes_of(r), collapse = " | ")))
exact <- write_tab(data.frame(Samples = md[[1]], Shannon = ifelse(is.na(md$age), 1, md$age / 10)), file.path(tmp, "calc_exact.txt"))
r <- run_lmm(exact, formula = "age", random = "")
expect(r$status == 0 && "# WARNING: essentially perfect fit: summary may be unreliable" %in% r$out && !any(grepl("^Warning message", r$stderr)),
       paste("6b: the warning of summary() belongs in the header:", paste(notes_of(r), collapse = " | "), "- log:", paste(r$stderr, collapse = " | ")))

# 7. sample IDs that are not R names: alpha_generate.R writes them as the table has them. The alpha files of an earlier
# version hold them as make.names() rewrites them ("P-01" -> "P.01"); those are still matched
ids <- sprintf("P-%02d", 1:60)
tl <- readLines(filt); hdr <- strsplit(tl[1], "\t")[[1]]; hdr[-1] <- ids[match(hdr[-1], sprintf("S%02d", 1:60))]
tl[1] <- paste(hdr, collapse = "\t")
pfilt <- file.path(tmp, "pids.tsv"); writeLines(tl, pfilt)
ml <- readLines(map); ml[-1] <- sub("^S", "P-", ml[-1]); pmap <- file.path(tmp, "pids.txt"); writeLines(ml, pmap)
pobs <- calc("Observed", pfilt)
a <- read.delim(pobs, check.names = FALSE)
expect(identical(a$Samples, hdr[-1]), "alpha_generate.R must write the sample IDs of the table (P-01, not P.01)")
a$Samples <- make.names(a$Samples)
expect("P.01" %in% a$Samples, "fixture check: make.names() should rewrite P-01 as P.01")
for (f in c(pobs, write_tab(a, file.path(tmp, "calc_earlier_version.txt")))) {
  r <- run_lmm(f, mapping = pmap)
  ok(r, paste("lmer on Observed with IDs that are not R names,", basename(f)))
  expect("# n = 57 (3 dropped: missing age)" %in% r$out, paste("IDs that are not R names: n header wrong for", basename(f)))
  expect(any(grepl("^# response: log1p\\(Observed\\)", r$out)), "Observed must be modelled on log1p")
}

# 8. a non-finite value (InvSimpson of an empty sample is Inf) is left out and reported, not dropped silently
a <- read.delim(shannon, check.names = FALSE); a$Shannon[a$Samples == "S10"] <- Inf
inf_file <- file.path(tmp, "calc_inf.txt"); write.table(a, inf_file, sep = "\t", quote = FALSE, row.names = FALSE)
nested <- file.path(tmp, "models", "test", "Shannon_main.txt")   # folder does not exist yet (rule alpha_div may delete it)
r <- run_lmm(inf_file, out = nested)
ok(r, "lmer with a non-finite value, written to a new folder")
expect("# n = 56 (3 dropped: missing age)" %in% r$out, "non-finite: n header wrong")
expect(any(grepl("^# also left out: 1 sample with a non-finite Shannon value \\(S10\\)", r$out)), "non-finite sample not reported")

# 8b. samples without reads (--counts, the feature table) are left out, and the header names them: the output is that of the
#     alpha file without them. Their Shannon index is 0, their InvSimpson is Inf; S06 has no age either
zt <- read.delim(filt, check.names = FALSE); zt[c("S06", "S10")] <- 0
zfilt <- write_tab(zt, file.path(tmp, "zero.tsv"))
for (metric in c("Shannon", "InvSimpson")) for (random in c("subject_ID", "")) {
  zcalc <- calc(metric, zfilt); a <- read.delim(zcalc, check.names = FALSE)
  expect(all(a[a$Samples %in% c("S06", "S10"), metric] == if (metric == "Shannon") 0 else Inf), "8b: fixture check: the values of samples without reads")
  part <- write_tab(a[!a$Samples %in% c("S06", "S10"), ], file.path(tmp, "calc_part.txt"))
  r1 <- run_lmm(zcalc, random = random, counts = zfilt); r2 <- run_lmm(part, random = random)
  ok(r1, paste("8b:", metric, "with --counts")); ok(r2, paste("8b:", metric, "without the samples"))
  expect("# n = 56 (2 with zero counts: S06, S10; 2 dropped: missing age)" %in% r1$out && identical(r1$out[-2], r2$out[-2]),
         paste0("8b: ", metric, " (random '", random, "'): samples without reads must be left out and named; got: ", r1$out[2], "; other lines that differ: ", paste(setdiff(r1$out[-2], r2$out), collapse = " | ")))
}
r <- run_lmm(calc("Shannon"), formula = "condition", random = "", counts = write_tab(within(zt, S06 <- S05), file.path(tmp, "zero1.tsv")))
expect("# n = 59 (1 with zero counts: S10)" %in% r$out, paste("8b: a sample without reads and no missing value:", r$out[2]))

# 8c. a sample with two rows in the mapping file stops with its name, because nothing says which row counts
l <- readLines(map); twice <- file.path(tmp, "twice.txt"); writeLines(c(l, sub("^S02", "S01", l[3])), twice)
r <- run_lmm(calc("Shannon"), mapping = twice)
expect(r$status != 0 && any(grepl("Samples with more than one row in the mapping file: S01. Keep one row for each sample.", r$stderr, fixed = TRUE)) && !length(r$out),
       paste("8c: two rows for S01 must stop the job, got:", paste(tail(r$stderr, 3), collapse = " ")))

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

# 10. TRUE/FALSE columns (read as logical, and left logical: model.matrix() and emmeans code them as factors) and
# factor(x) terms are fitted like text columns: the same Type III tests as a yes/no coding (sum-to-zero contrasts in lm),
# and pairwise contrasts of their own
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
r <- run_lmm(shannon, formula = "1", random = "")
expect(r$status == 0 && "# model: lm(Shannon ~ 1) (no random effect)" %in% r$out &&
       "## Type III ANOVA (F tests, each term dropped from the full model with sum-to-zero contrasts): none (the formula has no tested term)" %in% r$out &&
       identical(section(r$out, "Fixed-effect coefficients")$Term, "(Intercept)") &&
       any(startsWith(r$out, "# NOTE: the formula has no tested term, so the model is fitted with the intercept only")), "11: '1' is the intercept-only model, with a NOTE")
r <- run_lmm(shannon, formula = "1 + (1 | subject_ID)", random = "")
vc <- section(r$out, "Random effects")
expect(r$status == 0 && "# model: lmerTest::lmer(Shannon ~ 1 + (1 | subject_ID)), REML; subject_ID: 20 groups" %in% r$out && identical(vc$Group, c("subject_ID", "Residual")),
       "11: 1 + (1 | subject_ID): the variance components of the null model")
r <- run_lmm(shannon, formula = "0 + (1 | subject_ID)", random = "")
fails_with(r, "a formula with nothing to estimate",
           c("The formula '0 + (1 | subject_ID)' removes the intercept and has no other fixed term, so the model has nothing to estimate; remove '0'", ": formula)"))
# (revision 2) no intercept and no tested term stops, also with an offset (its coefficient is fixed at 1) or Condition()
# terms only (the table would be empty); the intercept-only NOTE says what the intercept is after an offset or covariates
fails_with(run_lmm(shannon, formula = "offset(log(dna_conc)) - 1", random = ""), "an offset alone without the intercept",
           c("The formula 'offset(log(dna_conc)) - 1' removes the intercept and has no other fixed term (the coefficient of an offset is fixed at 1), so the model has nothing to estimate; remove '- 1', e.g. offset(log(dna_conc))", ": formula)"))
fails_with(run_lmm(shannon, formula = "0 + offset(log(dna_conc)) + (1 | subject_ID)", random = ""), "an offset and a random effect without the intercept",
           c("remove '0', e.g. offset(log(dna_conc)) + (1 | subject_ID)", ": formula)"))
for (f in c("0 + Condition(age)", "Condition(smoking) - 1"))
  fails_with(run_lmm(shannon, formula = f, random = ""), paste("Condition() terms only without the intercept:", f),
             c(sprintf("The formula '%s' removes the intercept and has no tested term (the Condition() covariates are not tested), so the coefficient table would be empty; remove '%s'", f, if (startsWith(f, "0")) "0" else "- 1"), ": formula)"))
r <- run_lmm(shannon, formula = "offset(log(dna_conc))", random = "")
expect(r$status == 0 && "# NOTE: the formula has no tested term, so the model is fitted with the intercept only and the offset log(dna_conc): the coefficient table gives the mean of Shannon minus log(dna_conc)." %in% r$out,
       "11: an offset alone: the intercept is the mean of Shannon minus the offset")
r <- run_lmm(shannon, formula = "Condition(smoking + age + log(dna_conc))", random = "")
expect(r$status == 0 && any(grepl("^# NOTE: the formula has no tested term, so the model is fitted with the intercept only, after the Condition\\(\\) covariates \\(smoking, age and log\\(dna_conc\\)\\): the intercept is the fitted value of Shannon with smoking = no, age at its mean \\([0-9.]+\\) and log\\(dna_conc\\) = 0\\.$", r$out)),
       "11: Condition() terms only: the intercept at the reference level, the mean or 0")

# 12. a model name that is not a plain file-name word (here with a space) stops Snakemake at parse time with the key and
# the name; the unquoted shell line used to split it into a stray log file and a bad option.
smk <- find_program("FALAPHYL_SNAKEMAKE", "snakemake")
if (nzchar(smk)) {
  wd <- file.path(tmp, "smk"); dir.create(file.path(wd, "data"), recursive = TRUE)
  file.symlink(file.path(root, "workflow"), file.path(wd, "workflow"))
  file.copy(file.path(root, "data", "falaphyl.yaml"), file.path(wd, "data"))
  writeLines(c("alpha_models:", "  - name: \"main model\"", "    formula: \"condition + age\"", "    random: \"subject_ID\""), file.path(wd, "space.yaml"))
  smk_list <- function(configs, args = "--list") {
    cmd <- sprintf("cd %s && %s -s workflow/snakefile %s --configfile %s 2>&1", shQuote(wd), shQuote(smk), args, paste(shQuote(configs), collapse = " "))
    out <- suppressWarnings(system2("sh", c("-c", shQuote(cmd)), stdout = TRUE))
    list(status = if (is.null(attr(out, "status"))) 0 else attr(out, "status"), out = paste(out, collapse = "\n"))
  }
  test_cfg <- file.path(root, "tests", "falaphyl_test.yaml")
  s <- smk_list(test_cfg)
  expect(s$status == 0 && grepl("alpha_lmm_", s$out), paste("snakemake --list with the test config failed:", s$out))
  s <- smk_list(c(test_cfg, file.path(wd, "space.yaml")))
  expect(s$status != 0 && grepl("Config key alpha_models: model name 'main model' may only contain the letters A-Z and a-z, digits, '_', '.' and '-'", s$out, fixed = TRUE),
         paste("a model name with a space must stop Snakemake at parse time, naming alpha_models and the name:", s$out))
  # so do an unknown setting (random_effect is the name that clinical_association uses) and an entry that is not a block
  known <- "The settings are: name, formula, random."
  over <- function(line) { f <- file.path(wd, "over.yaml"); writeLines(line, f); c(test_cfg, f) }
  for (cs in list(c("alpha_models: [{name: m, formula: age, random_effect: subject_ID}]", paste("alpha_models: model 'm': unknown setting 'random_effect' (did you mean 'random'?).", known)),
                  c("alpha_models: [{name: m, formula: age}, {nmae: n, formula: age}]", paste("alpha_models: model 2: unknown setting 'nmae' (did you mean 'name'?).", known)),
                  c("alpha_models: [{formula: age}]", "alpha_models: every model needs a name."),
                  c("alpha_models: [age]", "alpha_models: model 1 must be a block of settings (name, formula, random), got 'age'."))) {
    s <- smk_list(over(cs[1]))
    expect(s$status != 0 && grepl(paste0("\nConfig key ", cs[2]), s$out, fixed = TRUE), paste(cs[1], "must stop with:", cs[2], "got:", s$out))
  }
  # the rule passes the feature table, in which the script finds the samples without reads (8b), and the mapping file
  file.copy(map, file.path(wd, "data", "test.txt")); file.create(file.path(wd, "data", "test.biom"))
  s <- smk_list(test_cfg, "-n -p alpha_lmm"); cmd <- grep("scripts/alpha_lmm\\.R ", strsplit(s$out, "\n")[[1]], value = TRUE)
  expect(s$status == 0 && length(cmd) == 8 && all(grepl(" --counts=data/tsv/test.tsv ", cmd, fixed = TRUE)), paste("rule alpha_lmm_ must pass the feature table:", s$status, length(cmd), cmd[1]))
  s <- smk_list(over("alpha_models: {name: m, formula: age, random: subject_ID}"), "-n -p alpha_lmm")   # one model without the list
  expect(s$status == 0 && lengths(regmatches(s$out, gregexpr("--formula=age --random=subject_ID -n m ", s$out, fixed = TRUE))) == 4, paste("one model without a list must run:", s$out))
} else skip("test_alpha_lmm.R part 12 (the model name)", "snakemake", "FALAPHYL_SNAKEMAKE")

# 13. (Task 11c) prepare_model() in model_utils.R is shared with the beta models, which check their blocks column on their
#     own: an alpha model's sample with a blank random-effect value is still dropped and reported, not a stop
mb <- read.delim(map, check.names = FALSE, colClasses = "character"); mb$subject_ID[mb[[1]] %in% c("S05", "S07")] <- ""
r <- run_lmm(shannon, mapping = write_tab(mb, file.path(tmp, "blank_subject.txt")))
ok(r, "lmer with two blank subject_ID values")
expect("# n = 55 (5 dropped: missing age, subject_ID)" %in% r$out, "blank random-effect values must still be dropped and reported")

# 14. (Task 11d) random effects in the formula, as in lme4: (1 | g) is the random: column, a random slope gets its
#     covariance row, and the same random intercept given twice stops
r1 <- run_lmm(shannon, formula = "condition * age + (1 | subject_ID)", random = ""); r2 <- run_lmm(shannon, formula = "condition * age", random = "subject_ID")
ok(r1, "(1 | subject_ID) in the formula"); ok(r2, "random: subject_ID")
expect(identical(section(r1$out, "Type III ANOVA"), section(r2$out, "Type III ANOVA")) &&
       "# model: lmerTest::lmer(Shannon ~ condition * age + (1 | subject_ID)), REML; subject_ID: 20 groups" %in% r1$out &&
       "# model: lmerTest::lmer(Shannon ~ condition * age + (1 | subject_ID)), REML; subject_ID: 20 groups" %in% r2$out, "14: (1 | subject_ID) is random: subject_ID")
r <- run_lmm(shannon, formula = "condition + age + (visit | subject_ID)", random = "")
ok(r, "a random slope"); vc <- section(r$out, "Random effects")
expect("# model: lmerTest::lmer(Shannon ~ condition + age + (visit | subject_ID)), REML; subject_ID: 20 groups" %in% r$out &&
       identical(vc$Name, c("(Intercept)", "visit", "(Intercept), visit", "")) && "Corr" %in% names(vc) && is.na(vc$Variance[3]) && !is.na(vc$Corr[3]),
       "14: a random slope: its variance and the covariance row with the correlation")
r <- run_lmm(shannon, formula = "condition + (1 | subject_ID)", random = "subject_ID")
expect(r$status != 0 && any(grepl("random: subject_ID and '(1 | subject_ID)' in the formula both give subject_ID a random intercept, which splits its variance between them arbitrarily; keep one (config key alpha_models (model 'main'): random).", r$stderr, fixed = TRUE)) &&
       !length(r$out), "14: the same random intercept twice stops")
r <- run_lmm(shannon, formula = "condition + Error(subject_ID)", random = "")
expect(r$status == 0 && "# model: lmerTest::lmer(Shannon ~ condition + (1 | subject_ID)), REML; subject_ID: 20 groups" %in% r$out &&
       any(startsWith(r$out, "# NOTE: Error(subject_ID) is fitted as the random intercept (1 | subject_ID)")), "14: Error(g) is (1 | g)")
r <- run_lmm(shannon, formula = "condition + strata(subject_ID)", random = "")
expect(r$status != 0 && any(grepl("strata(subject_ID) has no single meaning in lm or lmer: for a random intercept write (1 | subject_ID)", r$stderr, fixed = TRUE)), "14: strata() stops in alpha")

# 15. (Task 11d) factors made in the formula, comparisons too, get their own pairwise contrasts, under their text; C()'s
#     contrasts and functions of base R, stats and splines are fitted as written; Condition() terms are covariates without rows
r <- run_lmm(shannon, formula = 'relevel(smoking, ref = "yes") + I(age > 50 | smoking == "yes")')
ok(r, "relevel() and I(a | b)")
expect(identical(section(r$out, 'Pairwise contrasts: relevel(smoking, ref = "yes")')$contrast, "yes - no") &&
       identical(section(r$out, 'Pairwise contrasts: I(age > 50 | smoking == "yes")')$contrast, "FALSE - TRUE") &&
       identical(sub("\t.*", "", r$out[which(startsWith(r$out, "## Type III ANOVA")) + 2:3]), c('relevel(smoking, ref = "yes")', 'I(age > 50 | smoking == "yes")')),
       "15: computed factors keep their text (read raw: read.delim() would take the quotes in the terms as quoting)")
# (fix round 1) a computed TRUE/FALSE term, a comparison, is a factor with levels FALSE and TRUE, as a TRUE/FALSE column
# is: it gets pairwise contrasts of its own, and the contrasts of a factor in an interaction with it are averaged over
# both of its sides, exactly as with the same comparison stored as a TRUE/FALSE column (old), not taken at the mean age
mo <- mt; mo$old <- mo$age > 50
old_map <- write_tab(mo, file.path(tmp, "map_old.txt"))
r <- run_lmm(shannon, formula = "I(age > 50)", random = "", mapping = old_map)
expect(r$status == 0 && identical(section(r$out, "Pairwise contrasts: I(age > 50)")$contrast, "FALSE - TRUE") && !any(grepl("no factor terms", r$out, fixed = TRUE)),
       "15: a comparison alone gets its pairwise contrasts")
for (random in c("", "subject_ID")) {
  r1 <- run_lmm(shannon, formula = "I(age > 50) * condition", random = random, mapping = old_map, out = file.path(tmp, "cmp1.txt"))
  r2 <- run_lmm(shannon, formula = "old * condition", random = random, mapping = old_map, out = file.path(tmp, "cmp2.txt"))
  ok(r1, "I(age > 50) * condition"); ok(r2, "old * condition")
  c1 <- section(r1$out, "Pairwise contrasts: condition"); c2 <- section(r2$out, "Pairwise contrasts: condition")
  expect(identical(c1$contrast, c2$contrast) && near(c1$estimate, c2$estimate, 1e-8) && near(c1$p.value, c2$p.value, 1e-8) &&
         near(section(r1$out, "Pairwise contrasts: I(age > 50)")$estimate, section(r2$out, "Pairwise contrasts: old")$estimate, 1e-8) &&
         near(section(r1$out, "Type III ANOVA")[["F value"]], section(r2$out, "Type III ANOVA")[["F value"]], 1e-8),
         paste0("15: a comparison in an interaction: the contrasts of condition are averaged over it, as for a TRUE/FALSE column (random '", random, "')"))
}
# (fix round 3) factor() of an expression is a column of its own, as a comparison is: factor(age > 50) gets the contrasts
# FALSE - TRUE, not emmeans' grid of the raw age ('age34 - age35', ...), and condition in an interaction with it is averaged
# over both of its sides: the same Type III table and contrasts as the TRUE/FALSE column old. factor() of a column keeps
# emmeans' own handling of it
r <- run_lmm(shannon, formula = "factor(age > 50)", random = "", mapping = old_map)
expect(r$status == 0 && identical(section(r$out, "Pairwise contrasts: factor(age > 50)")$contrast, "FALSE - TRUE") && sum(startsWith(r$out, "## Pairwise contrasts:")) == 1,
       "15: factor() of a comparison alone gets its own pairwise contrasts, FALSE - TRUE")
for (random in c("", "subject_ID")) {
  r1 <- run_lmm(shannon, formula = "factor(age > 50) * condition", random = random, mapping = old_map, out = file.path(tmp, "cmp1.txt"))
  r2 <- run_lmm(shannon, formula = "old * condition", random = random, mapping = old_map, out = file.path(tmp, "cmp2.txt"))
  ok(r1, "factor(age > 50) * condition"); ok(r2, "old * condition")
  a1 <- section(r1$out, "Type III ANOVA"); a2 <- section(r2$out, "Type III ANOVA")
  expect(identical(a1$Term, c("factor(age > 50)", "condition", "factor(age > 50):condition")) && identical(a2$Term, c("old", "condition", "old:condition")) &&
         identical(unname(as.list(a1[-1])), unname(as.list(a2[-1]))) &&
         identical(section(r1$out, "Pairwise contrasts: factor(age > 50)"), section(r2$out, "Pairwise contrasts: old")) &&
         identical(section(r1$out, "Pairwise contrasts: condition"), section(r2$out, "Pairwise contrasts: condition")) && sum(startsWith(r1$out, "## Pairwise contrasts:")) == 2,
         paste0("15: factor(age > 50) * condition: the Type III table and the contrasts of the TRUE/FALSE column old (random '", random, "')"))
}
r <- run_lmm(shannon, formula = "factor(visit)", random = "")
expect(r$status == 0 && identical(section(r$out, "Pairwise contrasts: visit")$contrast, c("visit1 - visit2", "visit1 - visit3", "visit2 - visit3")),
       "15: factor() of a column: emmeans' own contrasts of the column, as before")
r1 <- run_lmm(shannon, formula = "C(condition, contr.treatment) * smoking", random = ""); r2 <- run_lmm(shannon, formula = "condition * smoking", random = "")
expect(r1$status == 0 && near(section(r1$out, "Type III ANOVA")[["Pr(>F)"]], section(r2$out, "Type III ANOVA")[["Pr(>F)"]], 1e-8), "15: lm Type III does not depend on C()'s contrasts")
r <- run_lmm(shannon, formula = "condition + ns(probing_depth, 3)", random = "")
expect(r$status == 0 && "ns(probing_depth, 3)" %in% section(r$out, "Type III ANOVA")$Term, "15: ns() needs no splines:: prefix")
r <- run_lmm(shannon, formula = "condition + Condition(age)")
expect(r$status == 0 && identical(section(r$out, "Type III ANOVA")$Term, "condition") && !any(grepl("^age", section(r$out, "Fixed-effect coefficients")$Term)) &&
       any(startsWith(r$out, "# NOTE: Condition(age) is fitted as covariates (age)")), "15: Condition(age) is a covariate without rows")
r <- run_lmm(shannon, formula = "condition + offset(log(age))", random = "")
expect(r$status == 0 && "# model: lm(Shannon ~ condition + offset(log(age))) (no random effect)" %in% r$out && identical(section(r$out, "Type III ANOVA")$Term, "condition"),
       "15: offset() enters with its coefficient fixed at 1")

# 16. (Task 11d) '- 1' is fitted as written, with a NOTE; a basis in an interaction gets the WARNING
# (fix round 3) the NOTE says what the factor's coefficients and its test are with other terms in the model, as checked
# against direct fits: the fitted values of its levels where the other terms' columns are 0; lm's Type III test (the refit
# with sum-to-zero contrasts) averages them over the levels of every other factor, while lmerTest's takes every other
# factor at its first level. For a factor of order 1 that it interacts with (not one that is only part of the interaction,
# as smoking in condition + condition:smoking), it asks two things: whether the mean of the values at that first level is 0,
# and whether the differences between the levels, averaged over the levels of the other factor, are 0. When an
# interaction of factors holds the intercept, the fit is the same too, and the NOTE says so
nh <- "# NOTE: '- 1' removes the intercept, as in R: condition is then coded with one column per level, so its coefficients are "
nt <- ", not differences from a reference level, and its test asks whether these values"
nd <- ", not differences from a reference level, and its test asks whether the mean of these values"
age_mean <- sprintf("%.6g", mean(mt$age, na.rm = TRUE))
for (cs in list(list("condition - 1", "", "the means of its levels, not differences from a reference level, and its test asks whether those means are all 0, not whether they differ."),
                list("condition + offset(log(age)) - 1", "", "the means (of Shannon minus log(age)) of its levels, not differences from a reference level, and its test asks whether those means are all 0, not whether they differ."),
                list("condition + smoking - 1", "", paste0("the fitted values of its levels with smoking = no", nt, ", with smoking averaged over its levels, are all 0, not whether they differ.")),
                list("condition + smoking - 1", "subject_ID", paste0("the fitted values of its levels with smoking = no", nt, " are all 0, not whether they differ.")),
                list("condition * smoking - 1", "", paste0("the fitted values of its levels with smoking = no", nt, ", with smoking averaged over its levels, are all 0, not whether they differ.")),
                list("condition * smoking - 1", "subject_ID", paste0("the fitted values of its levels with smoking = no", nd, " is 0 and the differences between them, averaged over the levels of smoking, are 0, not only whether they differ.")),
                list("condition * smoking + ordered(batch) - 1", "subject_ID", paste0("the fitted values of its levels with smoking = no and ordered(batch) averaged over its levels", nd, ", with ordered(batch) at its first level (run1), is 0 and the differences between them, averaged over the levels of smoking, are 0, not only whether they differ.")),
                list("condition + age - 1", "", paste0("the fitted values of its levels with age at its mean (", age_mean, ")", nt, " are all 0, not whether they differ.")),
                list("condition + log(age) - 1", "subject_ID", paste0("the fitted values of its levels with log(age) = 0", nt, " are all 0, not whether they differ.")),
                list("condition + ordered(batch) - 1", "subject_ID", paste0("the fitted values of its levels with ordered(batch) averaged over its levels", nt, ", with ordered(batch) at its first level (run1), are all 0, not whether they differ.")),
                list("condition + condition:smoking - 1", "", paste0("the fitted values of its levels with smoking = no", nt, ", with smoking averaged over its levels, are all 0, not whether they differ.")),
                list("condition + condition:smoking - 1", "subject_ID", paste0("the fitted values of its levels with smoking = no", nt, " are all 0, not whether they differ.")),
                list("condition + condition:age - 1", "", paste0("the fitted values of its levels with age = 0", nt, " are all 0, not whether they differ.")))) {
  r <- run_lmm(shannon, formula = cs[[1]], random = cs[[2]])
  expect(r$status == 0 && paste0(nh, cs[[3]]) %in% r$out,
         sprintf("16: - 1 with a factor: the NOTE for %s (random '%s'); got: %s", cs[[1]], cs[[2]], paste(grep("removes the intercept", r$out, value = TRUE), collapse = " | ")))
}
r <- run_lmm(shannon, formula = "condition:smoking - 1", random = "")
expect(r$status == 0 && paste("# NOTE: '- 1' removes the intercept, as in R: condition:smoking is then coded with one column per combination of levels, so the fit is the same, but its",
                              "coefficients are the fitted values of those combinations, not differences from a reference level, and its test asks whether they are all 0, not whether they differ.") %in% r$out,
       paste("16: - 1 with an interaction of factors that holds the intercept: the NOTE; got:", paste(grep("removes the intercept", r$out, value = TRUE), collapse = " | ")))
r <- run_script(lmm, c("-i", shQuote(shannon), "-m", shQuote(map), paste0("--formula=", shQuote("-1 + age")), "--random=", "-n", "main", "-o", shQuote(file.path(tmp, "noint.txt"))))
expect(r$status == 0 && "# NOTE: '-1' removes the intercept, as in R: the model is forced through 0 where every numeric term is 0, which changes every estimate and test." %in% readLines(file.path(tmp, "noint.txt")),
       "16: a formula that starts with '-' passes as --formula=, and - 1 with numeric terms only gets its NOTE")
r <- run_lmm(shannon, formula = "condition * ns(age, 2)", random = "")
expect(r$status == 0 && any(startsWith(r$out, "# WARNING: ns(age, 2) has 2 columns and is in an interaction (condition:ns(age, 2)), so the main effects of condition are tested and estimated where every column of ns(age, 2) is 0")),
       "16: a basis in an interaction: the WARNING")

# 17. (Task 11d, revision 1) TRUE/FALSE columns stay logical inside functions; a Condition() term is not also a term; an
#     intercept token inside Condition() is dropped with a NOTE; a formula of comparisons takes the random key in
#     brackets; groupings computed from a column; C7's NOTE and the WARNING for a partner without a main effect; T and F;
#     pairwise contrasts that emmeans cannot compute leave a NOTE, not a failed job
r <- run_lmm(tf_calc, formula = "ifelse(smoker, probing_depth, 0) + I(as.numeric(smoker) * age) + condition", mapping = tf_map)
cf <- section(r$out, "Fixed-effect coefficients")
expect(r$status == 0 && all(c("ifelse(smoker, probing_depth, 0)", "I(as.numeric(smoker) * age)") %in% cf$Term), "17: functions of a TRUE/FALSE column are fitted")
fails_with(run_lmm(shannon, formula = "condition + age + Condition(age)"), "a term also inside Condition()",
           c("age is both a term of the formula and inside Condition(); write it once", ": formula)"))
r <- run_lmm(shannon, formula = "condition + Condition(age - 1)", random = "")
expect(r$status == 0 && "# model: lm(Shannon ~ condition + age) (no random effect)" %in% r$out && !any(grepl("removes the intercept", r$out, fixed = TRUE)) &&
       any(startsWith(r$out, "# NOTE: '- 1' inside Condition(age - 1) has no effect")), "17: Condition(age - 1) keeps the intercept, with a NOTE")
r <- run_lmm(shannon, formula = "probing_depth > 3")
expect(r$status == 0 && "# model: lmerTest::lmer(Shannon ~ (probing_depth > 3) + (1 | subject_ID)), REML; subject_ID: 20 groups" %in% r$out,
       "17: a comparison as the whole formula: the random key is added to it in brackets")
r <- run_lmm(shannon, formula = "probing_depth + (1 | factor(visit))", random = "")
expect(r$status == 0 && "# model: lmerTest::lmer(Shannon ~ probing_depth + (1 | factor(visit))), REML; factor(visit): 3 groups" %in% r$out &&
       "factor(visit)" %in% section(r$out, "Random effects")$Group, "17: a grouping computed from a column")
r <- run_lmm(shannon, formula = "age + age:condition")
expect(r$status == 0 && !any(startsWith(r$out, "# numeric covariates centred")) &&
       "# NOTE: age is not centred, because centring it would change the model (the columns of age, age:condition would span a different space); its effects are at age = 0." %in% r$out &&
       any(startsWith(r$out, "# WARNING: age is in an interaction (age:condition) and is not centred: condition has no main effect in the model, so its effect is forced to be 0 at age = 0")),
       "17: age + age:condition: not centred (C7), and the WARNING names condition as a partner without a main effect")
r <- run_lmm(shannon, formula = "poly(probing_depth, 2, raw = T) + condition")
expect(r$status == 0 && nrow(section(r$out, "Pairwise contrasts: condition")) == 3 && "poly(probing_depth, 2, raw = T)" %in% section(r$out, "Type III ANOVA")$Term,
       "17: R's constant T in a term: fitted, and the contrasts of condition computed")
r <- run_lmm(shannon, formula = "condition * scale(splines::ns(probing_depth, 3), scale = FALSE)", random = "")
expect(r$status == 0 && any(startsWith(r$out, "# NOTE: no pairwise contrasts of condition: emmeans could not compute them:")) &&
       "## Pairwise contrasts: none (emmeans could not compute them; see the NOTE above)" %in% r$out, "17: an emmeans failure leaves a NOTE")

# 18. (Task 11d, fix round 4) '- 1' with an offset: lm's Type III row of a model of one term is the test against the
#     offset alone (drop1()'s lm.fit() ignored the offset when no column was left, so the reduced model was 0), and the
#     NOTE says what the fitted values are of, for an interaction of factors and through the origin too. When other terms
#     hold the intercept as well, the NOTE says that lm's test is the one with the intercept (whether the levels differ)
#     and lmerTest's whether the coefficients are all 0, as direct fits give them. A column used in offset() is not
#     centred, so the fit keeps every sample (centred, log() of it would be NaN for half of them)
aov_row <- function(r, term) { a <- section(r$out, "Type III ANOVA"); a[a$Term == term, ] }
F_vs <- function(full, reduced, d) anova(lm(reduced, data = d), lm(full, data = d))$F[2]   # lm's F of full against reduced
dA <- complete_data(shannon, "Shannon", c("condition", "smoking", "age"))
r <- run_lmm(shannon, formula = "condition + offset(log(age)) - 1", random = "")
expect(r$status == 0 && aov_row(r, "condition")$NumDF == 3 &&
       near(aov_row(r, "condition")[["F value"]], F_vs(Shannon ~ condition + offset(log(age)) - 1, Shannon ~ offset(log(age)) - 1, dA)),
       "18: condition + offset(log(age)) - 1 (lm): the Type III F tests the means of Shannon minus log(age) against 0 (F 37.6, not 1055)")
dD <- complete_data(shannon, "Shannon", c("age", "dna_conc"))
r <- run_lmm(shannon, formula = "age + offset(log(dna_conc)) - 1", random = "")
cf <- section(r$out, "Fixed-effect coefficients")
expect(r$status == 0 && near(aov_row(r, "age")[["F value"]], cf$`t value`[cf$Term == "age"]^2) &&
       near(aov_row(r, "age")[["F value"]], F_vs(Shannon ~ age + offset(log(dna_conc)) - 1, Shannon ~ offset(log(dna_conc)) - 1, dD)) &&
       "# NOTE: '- 1' removes the intercept, as in R: the model of Shannon minus log(dna_conc) is forced through 0 where every numeric term is 0, which changes every estimate and test." %in% r$out,
       "18: age + offset(log(dna_conc)) - 1 (lm): one column, so its Type III F is its t squared (126.3, not 1089), and the NOTE names the offset")
ni <- paste("# NOTE: '- 1' removes the intercept, as in R: condition:smoking is then coded with one column per combination of levels, so the fit is the same, but its coefficients",
            "are the fitted values (of Shannon minus log(age)) of those combinations, not differences from a reference level, and its test asks whether they are all 0, not whether they differ.")
for (random in c("", "subject_ID")) {
  r <- run_lmm(shannon, formula = "condition:smoking + offset(log(age)) - 1", random = random)
  cf <- section(r$out, "Fixed-effect coefficients"); a <- aov_row(r, "condition:smoking")
  direct <- if (nzchar(random)) anova(suppressMessages(lmer(Shannon ~ condition:smoking + offset(log(age)) - 1 + (1 | subject_ID), data = dA)))[["F value"]]
            else F_vs(Shannon ~ condition:smoking + offset(log(age)) - 1, Shannon ~ offset(log(age)) - 1, dA)
  expect(r$status == 0 && ni %in% r$out && a$NumDF == 6 && near(a[["F value"]], direct) &&
         (nzchar(random) || near(cf$Estimate[cf$Term == "conditionA:smokingno"], with(dA, mean((Shannon - log(age))[condition == "A" & smoking == "no"])))),
         sprintf("18: condition:smoking + offset(log(age)) - 1 (random '%s'): the NOTE names the offset, and the test is against the offset alone (lm: F 18.09, not 504.6)", random))
}
sh <- paste("# NOTE: '- 1' removes the intercept, as in R: batch is then coded with one column per level, but the columns of condition:smoking hold the intercept as well, so the fit",
            "is the same as with it, and one column is aliased (see the NOTE on it). The coefficients of batch are the fitted values of its levels where the other columns left in the fit are 0,",
            "not differences from a reference level, and its test")
dB <- complete_data(shannon, "Shannon", c("condition", "smoking", "batch", "subject_ID"))
for (f in c("condition:smoking + batch - 1", "batch + condition:smoking - 1")) {
  r <- run_lmm(shannon, formula = f, random = ""); a <- aov_row(r, "batch")
  expect(r$status == 0 && paste(sh, "is the one it gets with the intercept: whether its levels differ, not whether they are all 0.") %in% r$out && a$NumDF == 1 &&
         near(a[["F value"]], F_vs(Shannon ~ condition:smoking + batch - 1, Shannon ~ condition:smoking - 1, dB)),
         paste("18: other terms hold the intercept too,", f, "(lm): the test of batch is whether its levels differ (1 df, F 0.16), and the NOTE says so"))
}
r <- run_lmm(shannon, formula = "condition:smoking + batch:factor(visit) - 1", random = ""); a <- aov_row(r, "condition:smoking")
expect(r$status == 0 && any(startsWith(r$out, paste("# NOTE: '- 1' removes the intercept, as in R: condition:smoking is then coded with one column per combination of levels, but the columns",
                                                    "of batch:factor(visit) hold the intercept as well, so the fit is the same as with it, and 3 columns are aliased (see the NOTE on them)."))) &&
       a$NumDF == 3 && near(a[["F value"]], F_vs(Shannon ~ condition:smoking + batch:factor(visit) - 1, Shannon ~ batch:factor(visit) - 1, dB)),
       "18: two interactions of factors that both hold the intercept (lm): the NOTE counts the 3 aliased columns, and the test is the one with the intercept")
r <- run_lmm(shannon, formula = "condition:smoking + batch - 1", random = "subject_ID"); a <- aov_row(r, "batch")
mm <- suppressMessages(lmer(Shannon ~ condition:smoking + batch - 1 + (1 | subject_ID), data = dB))
L <- diag(length(fixef(mm)))[startsWith(names(fixef(mm)), "batch"), , drop = FALSE]
expect(r$status == 0 && paste(sh, "asks whether these values are all 0, not whether they differ.") %in% r$out && a$NumDF == 2 &&
       near(a[["F value"]], contest(mm, L, joint = TRUE)[["F value"]]),
       "18: other terms hold the intercept too (lmer): the test of batch is whether both of its coefficients are 0 (2 df), and the NOTE says so")
r <- run_lmm(shannon, formula = "condition + smoking:age - 1", random = "")
expect(r$status == 0 && paste0(nh, "the fitted values of its levels where the columns of every other term are 0, not differences from a reference level, and its test asks whether ",
                               "fitted values of its levels are all 0 (with the other terms where the test puts them, which can differ from those), not whether they differ.") %in% r$out,
       "18: condition + smoking:age - 1: smoking is only in an interaction without condition, and the other terms do not hold the intercept: the general NOTE")
dO <- complete_data(shannon, "Shannon", c("condition", "age", "subject_ID"))
for (random in c("", "subject_ID")) {
  r <- run_lmm(shannon, formula = "condition + age + offset(log(age))", random = random); a <- aov_row(r, "age")
  direct <- if (nzchar(random)) anova(lmer(Shannon ~ condition + age + offset(log(age)) + (1 | subject_ID), data = dO), type = "III")["age", "F value"]
            else drop1(lm(Shannon ~ condition + age + offset(log(age)), data = dO), test = "F")["age", "F value"]
  expect(r$status == 0 && "# NOTE: age is not centred, because it is used in offset(log(age)), which centring would change; its effects are at age = 0." %in% r$out &&
         "# n = 57 (3 dropped: missing age)" %in% r$out && !any(grepl("NaN", r$out, fixed = TRUE)) && near(a[["F value"]], direct) &&
         (if (nzchar(random)) any(grepl("subject_ID: 20 groups", r$out, fixed = TRUE)) else a$DenDF == 53),
         sprintf("18: condition + age + offset(log(age)) (random '%s'): age is not centred, and the age row is that of the raw age (lm: F 18.26 on 53 df)", random))
}

# 19. a column whose name needs backticks (a space, a hyphen) gives the output of the same column with a plain name: the
#     pairwise contrasts too, and no message about it (for lmer, emmeans lets base R say that it is not a factor). The
#     columns of the groupings too: a colon in a name separates no groupings, and lme4 loses the backticks when it expands ||
mb <- read.delim(map, check.names = FALSE, stringsAsFactors = FALSE)
names(mb)[match(c("condition", "smoking", "subject_ID"), names(mb))] <- c("arm-group", "smoking status", "Patient: ID"); mb$"patient no" <- mb$"Patient: ID"
bt_map <- write_tab(mb, file.path(tmp, "map_backticks.txt"))
plain_names <- function(l) gsub("`?(Patient: ID|patient no)`?", "subject_ID", gsub("`?smoking status`?", "smoking", gsub("`?arm-group`?", "condition", l)))
for (cs in list(c("condition * smoking + age", "subject_ID"), c("smoking + age", ""), c("smoking + (age || subject_ID)", ""))) {
  f <- gsub("subject_ID", "`patient no`", gsub("smoking", "`smoking status`", gsub("condition", "`arm-group`", cs[1])))
  r1 <- run_lmm(shannon, formula = cs[1], random = cs[2]); r2 <- run_lmm(shannon, formula = f, random = sub("subject_ID", "Patient: ID", cs[2]), mapping = bt_map)
  ok(r1, cs[1]); ok(r2, f)
  expect(any(startsWith(r2$out, "## Pairwise contrasts: smoking status (")) && identical(plain_names(r2$out), r1$out),
         paste0("19: ", f, " must give the output of ", cs[1], "; only in it: ", paste(setdiff(plain_names(r2$out), r1$out), collapse = " | ")))
}
r1 <- run_lmm(shannon, formula = "condition + (1 | subject_ID/batch)", random = ""); r2 <- run_lmm(shannon, formula = "`arm-group` + (1 | `Patient: ID`/batch)", random = "", mapping = bt_map)
ok(r1, "(1 | subject_ID/batch)"); ok(r2, "19: (1 | `Patient: ID`/batch)")   # lme4 writes the names of nested groupings with a colon between them, and splits them there
expect(identical(plain_names(r2$out), r1$out), paste("19: (1 | `Patient: ID`/batch) must give the output of (1 | subject_ID/batch); only in it:", paste(setdiff(plain_names(r2$out), r1$out), collapse = " | ")))
mb$subj_no <- mb$"Subject: no" <- match(mb$"Patient: ID", unique(mb$"Patient: ID")); no_map <- write_tab(mb, file.path(tmp, "map_numbers.txt"))
r1 <- run_lmm(shannon, formula = "subj_no + age + (1 | subj_no)", random = "", mapping = no_map); r2 <- run_lmm(shannon, formula = "`Subject: no` + age + (1 | `Subject: no`)", random = "", mapping = no_map)
ok(r1, "subj_no as covariate and grouping"); ok(r2, "19: `Subject: no` as covariate and grouping")   # centred as a covariate only
expect(identical(gsub("`?Subject: no`?", "subj_no", r2$out), r1$out), paste("19: `Subject: no` as covariate and grouping must give the output of subj_no; only in it:", paste(setdiff(gsub("`?Subject: no`?", "subj_no", r2$out), r1$out), collapse = " | ")))

unlink(tmp, recursive = TRUE)
