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

run_bm <- function(formula, by = "margin", blocks = "", out = file.path(tmp, "out.txt"), key = "beta_models", subject = "",
                   perms = "99", dist = dist_file, mapping = map) {
  unlink(out)
  r <- run_script(bm, c("-i", shQuote(dist), "-m", shQuote(mapping), "-f", shQuote(formula), "-b", by,
                        "-k", shQuote(blocks), "-K", key, "-u", shQuote(subject), "-p", perms, "-n", "main", "-o", shQuote(out)))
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


# 3. blocks (Task 11c): condition varies within subjects and is permuted within them, as in Task 11 (same p from the same
#    seed); age and smoking are constant within every subject, so whole subjects are relabelled for them: no NA, no
#    p-value that cannot move, and a Permutation column that names the scheme of each row
p_of <- function(r, row) table_of(r$out)[row, "Pr(>F)"]
r <- run_bm("condition + age + smoking", blocks = "subject_ID")
expect(r$status == 0, paste("blocked run failed:", paste(r$stderr, collapse = " ")))
expect(any(grepl("| by = margin | blocks = subject_ID | permutations = 99", r$out, fixed = TRUE)), "model line: the model's own blocks")
expect("# permutations: 99, restricted within blocks of subject_ID, for condition" %in% r$out, "within-block header line missing")
expect(paste("# permutations: 99 of the smoking labels among the blocks of subject_ID, each keeping its samples together,",
             "as smoking is constant within them") %in% r$out, "whole-block header line for smoking missing")
expect(any(startsWith(r$out, "# permutations: 99 of the age values among the blocks of subject_ID")), "whole-block header line for age missing")
expect(any(startsWith(r$out, "# NOTE: age and smoking are tested by relabelling whole blocks with the other variables held fixed")), "relabelling note missing")
tb <- table_of(r$out)
expect(identical(tb[c("condition", "age", "smoking"), "Permutation"], c("within", "whole", "whole")), "Permutation column: within, whole, whole")
expect(all(!is.na(tb[c("condition", "age", "smoking"), "Pr(>F)"])), "every term must have a p-value under blocks")
expect(!any(grepl("WARNING", r$out)) && !any(grepl("does not vary within blocks", r$out)), "no warning expected for this model")
m57 <- read.delim(map, check.names = FALSE, stringsAsFactors = TRUE); m57 <- m57[!is.na(m57$age), ]
D57 <- as.dist(as.matrix(read.table(dist_file, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE))[m57[[1]], m57[[1]]])
set.seed(1234); a11 <- adonis2(D57 ~ condition + age + smoking, data = m57, by = "margin", permutations = how(nperm = 99, blocks = m57$subject_ID))
expect(identical(tb["condition", "Pr(>F)"], a11["condition", "Pr(>F)"]), "condition's within-block p must be Task 11's (vegan with how(blocks =), same seed)")

# 3b. E10: by onedf, the rows are model-matrix columns. smokingyes is smoking's only column and comes last, so its F and
#     its whole-block p equal smoking's by margin (same seed, same relabellings); conditionB/C are tested within blocks
r1 <- run_bm("condition + age + smoking", by = "onedf", blocks = "subject_ID")
expect(r1$status == 0, paste("onedf failed:", paste(r1$stderr, collapse = " ")))
t1 <- table_of(r1$out)
expect(all(c("conditionB", "conditionC", "age", "smokingyes") %in% rownames(t1)), "onedf rows missing")
expect(abs(t1["smokingyes", "F"] - tb["smoking", "F"]) < 1e-8 && identical(t1["smokingyes", "Pr(>F)"], tb["smoking", "Pr(>F)"]),
       "onedf smokingyes must be tested like smoking by margin")
expect(identical(t1[c("conditionB", "conditionC", "age", "smokingyes"), "Permutation"], c("within", "within", "whole", "whole")), "onedf Permutation column")
expect(all(!is.na(t1[, "Pr(>F)"][1:4])), "no onedf row may be NA")

# 3c. E11: a model of subject-level terms only. Within subjects nothing moves (p would be 1); whole subjects are relabelled
#     (3e checks the p-value against an exact randomization oracle; 5b compares dbrda's with this one)
r_e11 <- r <- run_bm("age + smoking", by = "none", blocks = "subject_ID")
expect(any(startsWith(r$out, "# permutations: 99 of the age and smoking values among the blocks of subject_ID")), "joint relabelling line missing")
expect(any(grepl("as age and smoking are constant within them", r$out, fixed = TRUE)), "plural wording")
expect(p_of(r, "Model") < 1 && table_of(r$out)["Model", "Permutation"] == "whole", "the overall p-value of a subject-level model must be able to move")

# 3d. the overall test of a model with both kinds of terms keeps vegan's p from permutations within blocks, which tests
#     condition given smoking: it equals condition's p by margin (same permutations), and a NOTE says so
r <- run_bm("condition + smoking", by = "none", blocks = "subject_ID")
rm <- run_bm("condition + smoking", by = "margin", blocks = "subject_ID", out = file.path(tmp, "out_margin.txt"))
expect(r$status == 0 && !is.na(p_of(r, "Model")) && identical(p_of(r, "Model"), p_of(rm, "condition")),
       "mixed model by none: the overall p must be condition's p by margin")
expect(paste("# NOTE: the overall test, with permutations within blocks of subject_ID, tests only condition, given smoking:",
             "permutations within blocks never move a subject-level term.") %in% r$out, "mixed overall note missing")
expect(table_of(r$out)["Model", "Permutation"] == "within" && !any(grepl("WARNING", r$out)), "mixed overall: Permutation within, no warning")

# 3e. few subjects (6, of sizes 3, 2, 3, 1, 2, 3, in a column whose name has a space): every distinct relabelling and every
#     within-block permutation is used, the floor line says how coarse the p-value is, and the p-values are the exact
#     randomization p-values computed here, without the scripts' code: arm's (adonis2 and dbrda by margin) from all 20
#     assignments of the arms to the subjects, and the overall p of the subject-level model arm + sex (E11; adonis2 by none
#     and dbrda) from all 180 distinct assignments of the (arm, sex) pairs
sizes <- c(3, 2, 3, 1, 2, 3); subj <- rep(sprintf("P%d", 1:6), sizes)
arm_of <- c(P1 = "ctrl", P2 = "test", P3 = "ctrl", P4 = "test", P5 = "ctrl", P6 = "test")
sex_of <- c(P1 = "F", P2 = "F", P3 = "M", P4 = "M", P5 = "F", P6 = "M")
six <- data.frame(SampleID = sprintf("X%02d", seq_along(subj)), `subject ID` = subj, arm = unname(arm_of[subj]),
                  visit = unlist(lapply(sizes, function(k) sprintf("v%d", seq_len(k)))), sex = unname(sex_of[subj]), check.names = FALSE)
set.seed(11); Y6 <- matrix(rnorm(nrow(six) * 5), nrow(six)); Y6[six$arm == "test", 1] <- Y6[six$arm == "test", 1] + 1.5
D6 <- as.matrix(dist(Y6)); dimnames(D6) <- list(six$SampleID, six$SampleID)
six_map <- file.path(tmp, "six.txt"); write.table(setNames(six, c("#SampleID", names(six)[-1])), six_map, sep = "\t", quote = FALSE, row.names = FALSE)
six_dist <- file.path(tmp, "six.tsv"); write.table(D6, six_dist, sep = "\t", col.names = NA, quote = FALSE)
r <- run_bm("arm + visit", blocks = "subject ID", perms = "999", dist = six_dist, mapping = six_map)
expect(r$status == 0, paste("six subjects failed:", paste(r$stderr, collapse = " ")))
expect(any(startsWith(r$out, "# permutations: all 19 possible of the arm labels among the blocks of subject ID")), "complete enumeration of the relabellings")
expect("# Only 10 distinct groupings of the samples exist, so no permutation p-value can fall below about 1/10." %in% r$out, "floor line missing")
expect("# permutations: all 863 possible, restricted within blocks of subject ID, for visit" %in% r$out, "complete enumeration within blocks")
d6 <- six; Dd <- as.dist(D6)
F_arm <- function(arms) { d6$arm <- factor(arms[d6$`subject ID`]); adonis2(Dd ~ arm + visit, data = d6, by = "margin", permutations = 2)["arm", "F"] }
asg <- combn(6, 3, function(i) { a <- rep("test", 6); a[i] <- "ctrl"; setNames(a, sprintf("P%d", 1:6)) }, simplify = FALSE)
p_exact <- mean(vapply(asg, F_arm, 1) >= F_arm(arm_of) - sqrt(.Machine$double.eps))
expect(abs(p_of(r, "arm") - p_exact) < 1e-12, sprintf("arm: p = %s, but the exact randomization p is %s", p_of(r, "arm"), p_exact))
perms6 <- function(v) if (length(v) < 2) list(v) else do.call(c, lapply(seq_along(v), function(i) lapply(perms6(v[-i]), function(r) c(v[i], r))))
pairs6 <- unique(lapply(perms6(1:6), function(i) setNames(paste(arm_of[i], sex_of[i]), names(arm_of))))   # subject j gets the pair of subject i[j]
F_as <- function(pr) { d6$arm <- factor(sub(" .*", "", pr[d6$`subject ID`])); d6$sex <- factor(sub(".* ", "", pr[d6$`subject ID`]))
  adonis2(Dd ~ arm + sex, data = d6, by = NULL, permutations = 2)["Model", "F"] }
p_exact2 <- mean(vapply(pairs6, F_as, 1) >= F_as(setNames(paste(arm_of, sex_of), names(arm_of))) - sqrt(.Machine$double.eps))
r <- run_bm("arm + sex", by = "none", blocks = "subject ID", perms = "999", dist = six_dist, mapping = six_map)
expect(length(pairs6) == 180 && any(startsWith(r$out, "# permutations: all 179 possible of the arm and sex labels among the blocks of subject ID")) &&
       table_of(r$out)["Model", "Permutation"] == "whole", "E11: every distinct relabelling of the (arm, sex) pairs")
expect(abs(p_of(r, "Model") - p_exact2) < 1e-12, sprintf("E11, arm + sex: p = %s, but the exact randomization p is %s", p_of(r, "Model"), p_exact2))
o6 <- file.path(tmp, "six_dbrda.txt")   # dbrda: the same F as adonis2 for these Euclidean distances, so the same exact p-values
for (f in c("arm + visit", "arm + sex")) {
  r <- run_script(co, c("-t", "dbrda", "-i", shQuote(six_dist), "-m", shQuote(six_map), "-f", shQuote(f), "-k", shQuote("subject ID"), "-p", "999", "-o", shQuote(o6)))
  t6 <- readLines(o6, warn = FALSE); s6 <- function(name) { i <- which(t6 == name) + 1; j <- i; while (j <= length(t6) && nzchar(t6[j])) j <- j + 1; t6[i:(j - 1)] }
  f6 <- function(lines, row) strsplit(trimws(grep(paste0("^", row, " "), lines, value = TRUE)), "\\s+")[[1]]
  got <- if (f == "arm + visit") f6(s6("## anova by margin"), "arm") else f6(s6("## anova overall"), "Model")
  want <- if (f == "arm + visit") p_exact else p_exact2
  expect(r$status == 0 && tail(got, 1) == "whole" && abs(as.numeric(got[length(got) - 1]) - want) < 1e-6,
         sprintf("dbrda, %s: p = %s (%s), but the exact randomization p is %s", f, got[length(got) - 1], tail(got, 1), want))
}

# 3f. blocks of one sample each restrict nothing: free permutations, and the output says so
r <- run_bm("condition + age", blocks = "SampleID")
expect("# permutations: 99, free" %in% r$out && "# NOTE: every block of SampleID has one sample, so the permutations are free." %in% r$out, "singleton blocks")

# 3g. blocks: a missing column, a column spelled the make.names way, and a sample with no subject
m0 <- read.delim(map, check.names = FALSE, colClasses = "character")
r <- run_script(bm, c("-i", shQuote(dist_file), "-m", shQuote(map), "-f", "condition", "-k", "subjectID", "-K", "beta_blocks", "-p", "9", "-o", shQuote(file.path(tmp, "x.txt"))))
expect(r$status != 0 && any(grepl("Column 'subjectID' (config key beta_blocks) is not in the mapping file.", r$stderr, fixed = TRUE)), "missing beta_blocks column message")
r <- run_bm("condition", blocks = "subjectID")
expect(r$status != 0 && any(grepl("Column 'subjectID' (config key beta_models (model 'main'): blocks) is not in the mapping file.", r$stderr, fixed = TRUE)), "missing model blocks column message")
sp <- m0; names(sp)[names(sp) == "subject_ID"] <- "subject ID"; sp_map <- file.path(tmp, "space.txt")
write.table(sp, sp_map, sep = "\t", quote = FALSE, row.names = FALSE)
r <- run_script(bm, c("-i", shQuote(dist_file), "-m", shQuote(sp_map), "-f", "condition", "-k", "subject.ID", "-p", "9", "-o", shQuote(file.path(tmp, "sp.txt"))))
expect(r$status == 0 && any(grepl("blocks = subject ID |", readLines(file.path(tmp, "sp.txt")), fixed = TRUE)), "make.names spelling of the blocks column")
mb <- m0; mb$subject_ID[5] <- ""; mb_map <- file.path(tmp, "noblock.txt"); write.table(mb, mb_map, sep = "\t", quote = FALSE, row.names = FALSE)
r <- run_script(bm, c("-i", shQuote(dist_file), "-m", shQuote(mb_map), "-f", "condition", "-k", "subject_ID", "-K", "beta_blocks", "-p", "9", "-o", shQuote(file.path(tmp, "nb.txt"))))
expect(r$status != 0 && any(grepl("Column 'subject_ID' (config key beta_blocks) has no value for: S05", r$stderr, fixed = TRUE)), "empty block value must stop the job")

# 3h. interactions. A subject-level term that shares a variable with an interaction with a within-block term (smoking and
#     smoking:age next to condition:smoking) gets NA with a warning under every by: relabelling its variables would rebuild
#     that interaction too, and the test would reject too often when the interaction is real. Subject-level x within
#     (condition:smoking) is permuted within blocks; subject-level x subject-level with no such link (smoking:age in
#     condition + smoking * age) is relabelled jointly
ent_txt <- function(term, vars) paste0("# WARNING: ", term, " has no p-value (NA): relabelling ", vars, " among the blocks of subject_ID would also ",
                                       "scramble condition:smoking, which pairs smoking with a variable that varies within the blocks, so the test would ",
                                       "reject too often when the interaction is real. Read the test of condition:smoking, or fit the model without it for a test of ", term, ".")
r <- run_bm("condition * smoking + age:smoking", by = "terms", blocks = "subject_ID")
expect(r$status == 0, paste("interaction model failed:", paste(r$stderr, collapse = " ")))
expect(any(startsWith(r$out, "# NOTE: condition:smoking, an interaction with a subject-level variable, is tested with permutations within blocks")), "S x W note")
expect(ent_txt("smoking", "smoking") %in% r$out && ent_txt("smoking:age", "smoking and age") %in% r$out &&
       any(grepl("smoking:age has no p-value (NA)", r$stderr, fixed = TRUE)), "entangled warnings, main effect and S x S (file and log)")
t3 <- table_of(r$out)
expect(all(is.na(t3[c("smoking", "smoking:age"), "Pr(>F)"])) && identical(t3[c("smoking", "smoking:age"), "Permutation"], c("none", "none")), "smoking and smoking:age: NA, Permutation none")
expect(all(!is.na(t3[c("condition", "condition:smoking"), "Pr(>F)"])) && identical(t3[c("condition", "condition:smoking"), "Permutation"], c("within", "within")),
       "the within rows keep their p-values")
expect(!any(grepl("an interaction of subject-level variables", r$out)), "no S x S note for an S x S row without a p-value")
r <- run_bm("condition * smoking + age:smoking", by = "margin", blocks = "subject_ID")   # vegan lists condition:smoking and smoking:age
t3 <- table_of(r$out)
expect(r$status == 0 && ent_txt("smoking:age", "smoking and age") %in% r$out && is.na(t3["smoking:age", "Pr(>F)"]) &&
       identical(t3[c("condition:smoking", "smoking:age"), "Permutation"], c("within", "none")), "by margin, the S x S row linked to condition:smoking is NA")
r <- run_bm("condition * smoking + smoking * age", by = "margin", blocks = "subject_ID")   # the same two rows, with age's main effect in the model
t3 <- table_of(r$out)
expect(r$status == 0 && ent_txt("smoking:age", "smoking and age") %in% r$out && identical(rownames(t3)[1:2], c("condition:smoking", "smoking:age")) &&
       is.na(t3["smoking:age", "Pr(>F)"]) && t3["smoking:age", "Permutation"] == "none", "by margin, condition * smoking + smoking * age: smoking:age is NA")
r <- run_bm("condition + smoking * age", by = "terms", blocks = "subject_ID")
t3 <- table_of(r$out)
expect(r$status == 0 && any(startsWith(r$out, "# NOTE: smoking:age, an interaction of subject-level variables, is tested by relabelling their values together")) &&
       identical(t3[c("smoking", "age", "smoking:age"), "Permutation"], rep("whole", 3)) && all(!is.na(t3[c("smoking", "age", "smoking:age"), "Pr(>F)"])) &&
       !any(grepl("WARNING", r$out)), "an S x S interaction with no within-block link is relabelled jointly")
r <- run_bm("condition * smoking", by = "margin", blocks = "subject_ID")
expect(r$status == 0 && !any(grepl("has no p-value", r$out)) && identical(rownames(table_of(r$out))[1], "condition:smoking"),
       "by margin, vegan tests only the interaction, so no entangled warning")

# 3i. vegan 2.7-5 cannot run one permutation (or none, by margin): at least 2
r <- run_script(bm, c("-i", shQuote(dist_file), "-m", shQuote(map), "-f", "condition", "-k", "''", "-p", "1", "-o", shQuote(file.path(tmp, "one.txt"))))
expect(r$status != 0 && any(grepl("permutations must be a whole number of at least 2", r$stderr)), "permutations: 1 must stop")

# 3j. the whole-block engine reproduces vegan's F: adonis2 (all four by) on a semimetric with negative eigenvalues,
#     dbrda/rda/cca by terms and margin, on the observed design and on relabelled designs
source(file.path(root, "workflow", "scripts", "model_utils.R"), local = TRUE)
mm <- prepare_model(read_mapping(map), colnames(counts), "condition * smoking + age", "subject_ID")
Y <- t(as.matrix(counts))[mm$ids, ]; Y <- Y[, colSums(Y) > 0]; Dk <- vegdist(Y^0.25, "kulczynski")
bk <- block_vector(mm$map, "subject_ID"); set.seed(3); R <- whole_relabellings(mm$map, c("age", "smoking"), bk, 4)
worst <- 0; rhs <- "condition * smoking + age"
for (i in 0:nrow(R)) {
  md <- if (i == 0) mm$map else relabel_map(mm$map, c("age", "smoking"), bk, R[i, ], attr(R, "blocks_first"))
  g <- gram("adonis2", D = Dk)
  for (by in c("terms", "margin", "onedf", "none")) {
    a <- adonis2(as.formula(paste("Dk ~", rhs)), data = md, by = if (by == "none") NULL else by, permutations = 9)
    rows <- if (by == "none") "Model" else head(rownames(a), -2)
    worst <- max(worst, abs(engine_F(g, rhs, md, by, rows) - a$F[seq_along(rows)]) / pmax(1, a$F[seq_along(rows)]))
  }
  L <- log(Y + 0.5)
  for (meth in c("dbrda", "rda", "cca")) {
    Yr <- switch(meth, dbrda = Dk, rda = L - rowMeans(L), cca = Y)
    fit <- switch(meth, dbrda = dbrda(as.formula(paste("Yr ~", rhs)), data = md), rda = rda(as.formula(paste("Yr ~", rhs)), data = md), cca = cca(as.formula(paste("Yr ~", rhs)), data = md))
    g <- if (meth == "dbrda") gram(meth, D = Yr) else gram(meth, Y = Yr)
    for (by in c("terms", "margin")) { a <- anova(fit, by = by, permutations = 9); rows <- head(rownames(a), -1)
      worst <- max(worst, abs(engine_F(g, rhs, md, by, rows) - a$F[seq_along(rows)]) / pmax(1, a$F[seq_along(rows)])) }
  }
}
expect(worst < 1e-8, sprintf("whole-block engine differs from vegan by %g", worst))

# 3k. blocks that allow one rearrangement only (one block of two samples, the others single): vegan needs 2 permutations,
#     so it runs on that one twice, and the within tests get NA with a warning instead of a p-value that counts it twice
pm <- m0; pm$pair <- pm[[1]]; pm$pair[pm[[1]] == "S21"] <- "S01"          # S01 (A) and S21 (B) share a block
pm_map <- file.path(tmp, "pair.txt"); write.table(pm, pm_map, sep = "\t", quote = FALSE, row.names = FALSE)
few_txt <- "# WARNING: the samples can be rearranged within the blocks of pair in only one way besides the observed one, so the tests with permutations within blocks get no p-value."
for (by in c("margin", "none")) {
  r <- run_script(bm, c("-i", shQuote(dist_file), "-m", shQuote(pm_map), "-f", "condition", "-b", by, "-k", "pair", "-p", "99", "-o", shQuote(file.path(tmp, "pair.txt.out"))))
  o <- readLines(file.path(tmp, "pair.txt.out"), warn = FALSE)
  expect(r$status == 0 && few_txt %in% o && "# permutations: all 1 possible, restricted within blocks of pair" %in% o &&
         is.na(table_of(o)[1, "Pr(>F)"]) && table_of(o)[1, "Permutation"] == "none", paste("one rearrangement, adonis2 by", by))
}
r <- run_script(co, c("-t", "dbrda", "-i", shQuote(dist_file), "-m", shQuote(pm_map), "-f", "condition", "-k", "pair", "-p", "99", "-o", shQuote(file.path(tmp, "pair_co.txt"))))
o <- readLines(file.path(tmp, "pair_co.txt"), warn = FALSE)
expect(r$status == 0 && few_txt %in% o && !any(grepl("^(Model|condition|dbRDA1) .* (within|free|whole)$", o)), "one rearrangement, dbrda: every p-value NA")

# 3l. free permutations with no blocks set at all (-K unset), while config subjectID (-u) shows repeated subjects: the
#     subject-level terms get a warning that their p-values are likely to come out too small; not when free was asked for, not without
#     subjectID, not without a subject-level term
free_txt <- paste("# WARNING: permutations are free, so every sample counts as independent, but 20 of the 20 subjects in subject_ID (config key subjectID)",
                  "have two or more samples and age and smoking are constant within subjects: their p-values are likely to come out too small.",
                  "Set beta_blocks: subject_ID (or blocks: subject_ID in this model) to test them by relabelling whole subjects.")
r <- run_bm("condition + age + smoking", key = "unset", subject = "subject_ID")
expect(r$status == 0 && free_txt %in% r$out && any(grepl("permutations are free, so every sample counts as independent", r$stderr, fixed = TRUE)),
       "free-permutation warning (file and log)")
expect(any(grepl("| blocks = none (neither this model's blocks nor beta_blocks is set) |", r$out, fixed = TRUE)) && "# permutations: 99, free" %in% r$out,
       "model line when neither key is set")
expect(identical(table_of(r$out)[c("condition", "age", "smoking"), "Permutation"], rep("free", 3)), "free Permutation column")
r <- run_bm("smoking", key = "unset", subject = "subject_ID")
expect(any(grepl("and smoking is constant within subjects: its p-value is likely to come out too small.", r$out, fixed = TRUE)), "singular wording")
for (cs in list(list("beta_models", "subject_ID", "condition + smoking"), list("beta_blocks", "subject_ID", "condition + smoking"),
                list("unset", "", "condition + smoking"), list("unset", "subject_ID", "condition"), list("unset", "no_such_column", "condition + smoking"))) {
  r <- run_bm(cs[[3]], key = cs[[1]], subject = cs[[2]])
  expect(r$status == 0 && !any(grepl("WARNING", c(r$out, r$stderr))), paste("no free-permutation warning expected for -K", cs[[1]], "-u", cs[[2]], cs[[3]]))
}
r <- run_bm("condition + smoking", key = "beta_blocks")
expect(any(grepl("| blocks = none (config key beta_blocks) |", r$out, fixed = TRUE)), "model line: free asked for by beta_blocks")

# 3m. subject-level terms aliased with each other (smoker is a copy of smoking): vegan gives them no F by margin (-Inf
#     and NA, with 0 Df), so the rows get NA with a warning instead of stopping the job; the ordination likewise. Such a
#     row holds no result: vegan's rounding errors (a sum of squares of -6e-15, an F of -Inf) print as NA too
no_row <- c("smoking\t0\tNA\tNA\tNA\tNA\tnone", "smoker\t0\tNA\tNA\tNA\tNA\tnone")
am <- m0; am$smoker <- am$smoking
am_map <- file.path(tmp, "alias.txt"); write.table(am, am_map, sep = "\t", quote = FALSE, row.names = FALSE)
alias_txt <- sprintf("# WARNING: %s cannot be tested: vegan gives it no F (a term aliased with the others, or no residual degrees of freedom), so its p-value is NA.",
                     c("smoking", "smoker"))
r <- run_bm("condition + smoking + smoker", blocks = "subject_ID", mapping = am_map, perms = "19")
tb <- table_of(r$out)
expect(r$status == 0 && all(alias_txt %in% r$out) && all(is.na(tb[c("smoking", "smoker"), "Pr(>F)"])) &&
       identical(tb[c("smoking", "smoker"), "Permutation"], c("none", "none")), "aliased subject-level terms by margin: NA with a warning, no crash")
expect(all(no_row %in% r$out), paste("a term with 0 Df must print NA for its sum of squares, R2 and F:", paste(grep("^smok", r$out, value = TRUE), collapse = " | ")))
r <- run_bm("condition + smoking + smoker", mapping = am_map, perms = "19")
expect(r$status == 0 && all(no_row %in% r$out) && any(startsWith(r$out, "# NOTE: smokeryes is a combination of other columns of the model (aliased)")), "the same without blocks, and the NOTE says why")
r <- run_script(co, c("-t", "dbrda", "-i", shQuote(dist_file), "-m", shQuote(am_map), "-f", shQuote("condition + smoking + smoker"), "-k", "subject_ID",
                      "-p", "19", "-o", shQuote(file.path(tmp, "alias_co.txt"))))
o <- readLines(file.path(tmp, "alias_co.txt"), warn = FALSE)
expect(r$status == 0 && all(alias_txt %in% o), "aliased subject-level terms, dbrda by margin: NA with a warning")
expect(sum(grepl("^smok(ing|er) +0 +NA +NA +NA +none *$", o)) == 2, paste("dbrda by margin: NA in the rows of 0 Df:", paste(grep("^smok", o, value = TRUE), collapse = " | ")))

# 3n. a variable constant within some subjects and varying within others (batch: constant within 3 of the 20) gets the mixed
#     warning; a subject-level term that no relabelling can move (two subjects: swapping their smoking labels only flips the
#     sign of its column, so its F never changes) gets NA with a warning, never p = 1; adonis2 and dbrda
mixed_txt <- "# WARNING: batch is constant within 3 of the 20 blocks of subject_ID with two or more samples and varies within the others"
r <- run_bm("condition + batch", blocks = "subject_ID", perms = "19")
expect(r$status == 0 && any(startsWith(r$out, mixed_txt)) && any(grepl("batch is constant within 3 of the 20 blocks", r$stderr, fixed = TRUE)), "mixed warning, adonis2 (file and log)")
r <- run_script(co, c("-t", "dbrda", "-i", shQuote(dist_file), "-m", shQuote(map), "-f", shQuote("condition + batch"), "-k", "subject_ID", "-p", "19",
                      "-o", shQuote(file.path(tmp, "mixed_co.txt"))))
expect(r$status == 0 && any(startsWith(readLines(file.path(tmp, "mixed_co.txt"), warn = FALSE), mixed_txt)), "mixed warning, dbrda")
m2 <- read.delim(map, check.names = FALSE); ids2 <- m2[[1]][m2$subject_ID %in% c("subj01", "subj04")]   # smoking yes and no
two_dist <- file.path(tmp, "two.tsv")
write.table(as.matrix(read.table(dist_file, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE))[ids2, ids2], two_dist, sep = "\t", col.names = NA, quote = FALSE)
const_txt <- "# WARNING: smoking cannot be tested: relabellings of whole blocks of subject_ID never change its statistic, so its p-value is NA."
r <- run_bm("condition + smoking", blocks = "subject_ID", dist = two_dist, perms = "19")
t2 <- table_of(r$out)
expect(r$status == 0 && const_txt %in% r$out && any(grepl("smoking cannot be tested", r$stderr, fixed = TRUE)) && is.na(t2["smoking", "Pr(>F)"]) &&
       t2["smoking", "Permutation"] == "none" && t2["condition", "Permutation"] == "within", "a statistic no relabelling can move, adonis2: NA with a warning")
r <- run_script(co, c("-t", "dbrda", "-i", shQuote(two_dist), "-m", shQuote(map), "-f", shQuote("condition + smoking"), "-k", "subject_ID", "-p", "19",
                      "-o", shQuote(file.path(tmp, "two_co.txt"))))
expect(r$status == 0 && const_txt %in% readLines(file.path(tmp, "two_co.txt"), warn = FALSE), "a statistic no relabelling can move, dbrda: NA with a warning")

# 3o. terms are classed by their model-matrix columns. pd (subject number + visit/10) varies within subjects but
#     I(pd > 10.5) does not, and whole blocks cannot be relabelled for it: NA with a warning (by none, for the whole
#     model), never a within-block p-value. condition:smoking alone holds smoking's subject-level effect, which
#     permutations within blocks never move: NA with a warning; so does probing_depth:smoking without smoking (its column
#     is mean(probing_depth) * smokingyes plus a within-block part), and by onedf the columns of smoking:condition, which
#     adonis2 names conditionA:smokingyes; a margin written another way (relevel(smoking, ref = "yes")) is a margin. With
#     its margins, an interaction with a numeric within-block variable keeps its within-block p-value with the
#     approximate NOTE; a subject-level interaction gets its whole-block p by onedf however it is written; a derived
#     subject-level main effect gets the main-effect NOTE; offset() stops, as vegan ignores offsets (Task 11d); a
#     continuous within-block covariate in the unbalanced 57 samples is tested within blocks; poly() of a subject-level
#     variable is subject-level although poly() rounds; a subject-level term that shares a variable with a derived term
#     is entangled; without intercept, the model is fitted with one, with a NOTE (vegan centres; Task 11d); an
#     overall test that permutations within blocks cannot move is NA
dm <- m0; dm$pd <- as.numeric(sub("subj", "", dm$subject_ID)) + as.numeric(dm$visit) / 10; dm$bnum <- as.numeric(dm$batch == "run2")
dm_map <- file.path(tmp, "derived.txt"); write.table(dm, dm_map, sep = "\t", quote = FALSE, row.names = FALSE)
der_txt <- paste("# WARNING: I(pd > 10.5) cannot be tested: it is constant within every block of subject_ID although pd is not, so permutations within",
                 "blocks never move it and whole blocks cannot be relabelled for it; its p-value is NA. Add it to the mapping file as a column to test it.")
hid_txt <- paste("# WARNING: condition:smoking cannot be tested: it holds the subject-level effect of smoking, which is not a term of its own, and",
                 "permutations within blocks of subject_ID never move that part, so the test would not be valid; its p-value is NA. Add smoking to",
                 "the formula as a term to test the rest within blocks.")
r <- run_bm("condition + I(pd > 10.5)", blocks = "subject_ID", mapping = dm_map, perms = "19")
t3 <- table_of(r$out)
expect(r$status == 0 && der_txt %in% r$out && any(grepl("I(pd > 10.5) cannot be tested", r$stderr, fixed = TRUE)) && is.na(t3["I(pd > 10.5)", "Pr(>F)"]) &&
       t3["I(pd > 10.5)", "Permutation"] == "none" && !is.na(t3["condition", "Pr(>F)"]), "a derived subject-level term: NA with a warning (file and log)")
r <- run_bm("smoking + I(pd > 10.5)", by = "none", blocks = "subject_ID", mapping = dm_map, perms = "19")
expect(r$status == 0 && sub("its p-value is NA", "the overall test has no p-value (NA)", der_txt, fixed = TRUE) %in% r$out && is.na(p_of(r, "Model")) &&
       table_of(r$out)["Model", "Permutation"] == "none", "a derived term by none: the overall test has no p-value, never p = 1")
r <- run_bm("condition:smoking", by = "terms", blocks = "subject_ID", perms = "19")
expect(r$status == 0 && hid_txt %in% r$out && any(grepl("condition:smoking cannot be tested", r$stderr, fixed = TRUE)) && is.na(p_of(r, "condition:smoking")) &&
       !any(grepl("# NOTE: condition:smoking", r$out, fixed = TRUE)), "an interaction without its subject-level margin: NA with a warning, no NOTE")
hid_pd <- sub("condition:smoking", "probing_depth:smoking", hid_txt, fixed = TRUE)
r <- run_bm("probing_depth + smoking:probing_depth", by = "terms", blocks = "subject_ID", perms = "19")
expect(r$status == 0 && hid_pd %in% r$out && any(grepl("probing_depth:smoking cannot be tested", r$stderr, fixed = TRUE)) &&
       is.na(p_of(r, "probing_depth:smoking")) && !is.na(p_of(r, "probing_depth")) && !any(grepl("# NOTE: probing_depth:smoking", r$out, fixed = TRUE)),
       "a numeric within-block variable in an interaction without its subject-level margin: NA with a warning")
r <- run_bm('relevel(smoking, ref = "yes") + smoking:probing_depth', by = "terms", blocks = "subject_ID", perms = "19")
expect(r$status == 0 && !is.na(p_of(r, "smoking:probing_depth")) && !any(grepl("cannot be tested", r$out, fixed = TRUE)),
       "an interaction whose subject-level margin is written another way (relevel()): not hidden")
r <- run_bm("smoking * probing_depth", by = "terms", blocks = "subject_ID", perms = "19")
expect(r$status == 0 && !is.na(p_of(r, "smoking:probing_depth")) &&
       paste("# NOTE: smoking:probing_depth, an interaction with a subject-level variable, is tested with permutations within blocks: no exact",
             "permutation test exists for an interaction, and this one is approximate: its p-value can come out too small when probing_depth also",
             "differs between the blocks.") %in% r$out, "a numeric within-block variable in an interaction with its margins: the approximate NOTE")
r <- run_bm("smoking * condition - smoking", by = "onedf", blocks = "subject_ID", perms = "19")
t3 <- table_of(r$out); ic <- c("conditionA:smokingyes", "conditionB:smokingyes", "conditionC:smokingyes")
expect(r$status == 0 && sub("condition:smoking", "smoking:condition", hid_txt, fixed = TRUE) %in% r$out && all(ic %in% rownames(t3)) &&
       all(is.na(t3[ic, "Pr(>F)"])) && all(t3[ic, "Permutation"] == "none") && !any(is.na(t3[c("conditionB", "conditionC"), "Pr(>F)"])),
       "by onedf, the columns adonis2 names conditionA:smokingyes belong to smoking:condition: NA with the warning, as by terms")
r1 <- run_bm("smoking:age + age + visit", by = "onedf", blocks = "subject_ID"); r2 <- run_bm("age + smoking:age + visit", by = "onedf", blocks = "subject_ID")
expect(r1$status == 0 && table_of(r1$out)["age:smokingyes", "Permutation"] == "whole" &&
       identical(p_of(r1, "age:smokingyes"), p_of(r2, "age:smokingyes")) && !is.na(p_of(r1, "age:smokingyes")),
       "by onedf, a subject-level interaction is relabelled however its variables are written")
r <- run_bm('condition + I(age > 50 | smoking == "yes")', blocks = "subject_ID", perms = "19")
expect(r$status == 0 && any(startsWith(r$out, '# NOTE: I(age > 50 | smoking == "yes") is tested by relabelling whole blocks with the other variables held fixed')) &&
       !any(grepl("an interaction of subject-level variables", r$out)), "a derived subject-level main effect: the main-effect NOTE")
r <- run_bm("condition + offset(bnum)", blocks = "subject_ID", mapping = dm_map, perms = "19")
expect(r$status != 0 && any(grepl("offset(bnum) has no effect in adonis2, dbRDA, RDA or CCA (vegan ignores offsets); remove it from the formula", r$stderr, fixed = TRUE)),
       "offset() stops: vegan ignores offsets")
r <- run_bm("condition + age + probing_depth", by = "terms", blocks = "subject_ID", perms = "19")
expect(r$status == 0 && !any(grepl("cannot be tested", r$out)) && all(!is.na(table_of(r$out)[c("condition", "probing_depth"), "Pr(>F)"])),
       "a continuous within-block covariate, unbalanced design: tested within blocks")
r <- run_bm("condition + poly(age, 2)", blocks = "subject_ID", perms = "19")
expect(r$status == 0 && table_of(r$out)["poly(age, 2)", "Permutation"] == "whole" && !is.na(p_of(r, "poly(age, 2)")),
       "poly(age, 2) is subject-level although its columns spread by about 1e-16 within subjects")
r <- run_bm("age + I(age > 50 & pd > 10.5)", blocks = "subject_ID", mapping = dm_map, perms = "19")
expect(r$status == 0 && is.na(p_of(r, "age")) && is.na(p_of(r, "I(age > 50 & pd > 10.5)")) &&
       any(startsWith(r$out, "# WARNING: age has no p-value (NA): relabelling age among the blocks of subject_ID would also scramble I(age > 50 & pd > 10.5)")),
       "a subject-level term that shares a variable with a derived term: NA (entangled)")
noint_txt <- function(rhs) paste0("# NOTE: '- 1' was removed: vegan centres the response, so the model always has an intercept, and adonis2 ",
                                  "(vegan 2.7-5) would drop the first column of a term in its place; fitted as D ~ ", rhs, ".")
r <- run_bm("age + smoking - 1", by = "none", blocks = "subject_ID", perms = "19"); r0 <- run_bm("age + smoking", by = "none", blocks = "subject_ID", perms = "19")
expect(r$status == 0 && noint_txt("age + smoking") %in% r$out && !is.na(p_of(r, "Model")) && identical(p_of(r, "Model"), p_of(r0, "Model")),
       "adonis2 without intercept: fitted with one, with a NOTE, the p-value of age + smoking")
r <- run_bm("probing_depth + smoking - 1", by = "none", blocks = "subject_ID", perms = "19")
expect(r$status == 0 && noint_txt("probing_depth + smoking") %in% r$out && !any(grepl("drops the first model-matrix column", r$stderr)),
       "adonis2 without intercept, a within-block term first: fitted with the intercept")
r <- run_bm("smoking + condition - 1", by = "terms", blocks = "subject_ID", perms = "19")
expect(r$status == 0 && all(!is.na(table_of(r$out)[c("smoking", "condition"), "Pr(>F)"])) && noint_txt("smoking + condition") %in% r$out,
       "adonis2 without intercept, by terms: each term keeps its columns")
# subjects whose samples are all alike (no distance within a subject): permutations within blocks never move the overall
# statistic, so the overall within-block test is NA with a warning (adonis2 and dbrda), never p = 1
Dsame <- as.matrix(read.table(dist_file, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)); ms <- m0[match(rownames(Dsame), m0[[1]]), ]
one <- match(ms$subject_ID, ms$subject_ID); Dsame <- Dsame[one, one]; dimnames(Dsame) <- list(ms[[1]], ms[[1]])
same_file <- file.path(tmp, "same.tsv"); write.table(Dsame, same_file, sep = "\t", col.names = NA, quote = FALSE)
same_txt <- "# WARNING: Model cannot be tested: permutations within blocks of subject_ID never change its statistic, so its p-value is NA."
r <- run_bm("condition + smoking", by = "none", blocks = "subject_ID", perms = "19", dist = same_file)
expect(r$status == 0 && is.na(p_of(r, "Model")) && same_txt %in% r$out, "an overall within-block statistic that never changes: NA with a warning")
r <- run_script(co, c("-t", "dbrda", "-i", shQuote(same_file), "-m", shQuote(map), "-f", shQuote("condition + smoking"), "-k", "subject_ID", "-p", "19",
                      "-o", shQuote(file.path(tmp, "same_co.txt"))))
txt <- readLines(file.path(tmp, "same_co.txt"), warn = FALSE)
expect(r$status == 0 && same_txt %in% txt && is.na(suppressWarnings(as.numeric(tail(strsplit(trimws(txt[startsWith(txt, "Model ")][1]), "\\s+")[[1]], 2)[1]))),
       "dbrda: an overall within-block statistic that never changes: NA with a warning")

# 3p. a within term can also hold a part that is constant within every block because of how the samples fall into the
#     blocks, with every margin in the formula: smoker S3 has both samples at t2 and no other smoker has a t2 sample, so
#     smoking:visit spans S3's mean, which permutations within blocks never move. It gets NA with a warning that names the
#     combination and its block and blames the layout, never one that asks to add smoking, which is a term (by margin,
#     terms and onedf; 5d: dbrda). So does a visit seen only in subjects with one sample. By terms, a margin that the
#     formula lists only after the term is named as such. The groups of blocks named are the smallest that account for
#     the part, and where none does (a numeric variable) the warning still blames the layout, not a missing term
lay <- data.frame(`#SampleID` = sprintf("X%02d", 1:13), subject_ID = c("S1", "S1", "S2", "S2", "S3", "S3", "N1", "N1", "N1", "N2", "N2", "N3", "N3"),
                  visit = c("t0", "t1", "t0", "t1", "t2", "t2", "t0", "t1", "t2", "t0", "t2", "t1", "t2"), check.names = FALSE)
lay$smoking <- ifelse(startsWith(lay$subject_ID, "S"), "yes", "no")
lay_file <- function(m, name, seed) {   # the mapping and a Euclidean distance matrix of random points
  f <- file.path(tmp, paste0(name, ".txt")); write.table(m, f, sep = "\t", quote = FALSE, row.names = FALSE)
  set.seed(seed); D <- as.matrix(dist(matrix(rnorm(4 * nrow(m)), nrow(m)))); dimnames(D) <- list(m[[1]], m[[1]])
  write.table(D, sub("\\.txt$", ".tsv", f), sep = "\t", col.names = NA, quote = FALSE); f
}
lay_map <- lay_file(lay, "layout", 1); lay_dist <- sub("\\.txt$", ".tsv", lay_map)
lay_txt <- paste("# WARNING: smoking:visit cannot be tested: every sample with smoking yes and visit t2 (S3) comes from a block of subject_ID that holds",
                 "no other combination of smoking and visit, so that part of smoking:visit is constant within every block and permutations within",
                 "blocks never move it; its p-value is NA. This comes from how the samples fall into the blocks, not from a missing term.")
for (by in c("margin", "terms", "onedf")) {
  r <- run_bm("smoking * visit", by = by, blocks = "subject_ID", dist = lay_dist, mapping = lay_map, perms = "19")
  tl <- table_of(r$out); ir <- grep(":", rownames(tl), value = TRUE); nir <- if (by == "onedf") 2 else 1   # smoking:visit, or by onedf its two columns
  expect(r$status == 0 && lay_txt %in% r$out && any(grepl("smoking:visit cannot be tested: every sample with smoking yes and visit t2 (S3)", r$stderr, fixed = TRUE)) &&
         length(ir) == nir && all(is.na(tl[ir, "Pr(>F)"])) && all(tl[ir, "Permutation"] == "none") &&
         !any(grepl("Add smoking", c(r$out, r$stderr), fixed = TRUE)), paste("by", by, "the layout warning names smoking yes at t2 (S3) and never asks to add smoking"))
  if (by == "terms") expect(!is.na(tl["visit", "Pr(>F)"]) && tl["visit", "Permutation"] == "within", "by terms, visit keeps its within-block p-value")
}
lay2_map <- lay_file(rbind(lay, data.frame(`#SampleID` = c("X14", "X15"), subject_ID = c("U1", "U2"), visit = "t3", smoking = c("no", "yes"), check.names = FALSE)),
                     "layout2", 2)
vis_txt <- paste("# WARNING: visit cannot be tested: every sample with visit t3 (U1, U2) comes from a block of subject_ID that holds no other level of visit,",
                 "so that part of visit is constant within every block and permutations within blocks never move it; its p-value is NA. This comes from",
                 "how the samples fall into the blocks, not from a missing term.")
r <- run_bm("smoking + visit", blocks = "subject_ID", dist = sub("\\.txt$", ".tsv", lay2_map), mapping = lay2_map, perms = "19")
expect(r$status == 0 && vis_txt %in% r$out && is.na(p_of(r, "visit")) && table_of(r$out)["visit", "Permutation"] == "none" &&
       !any(grepl("which is not a term of its own", r$out, fixed = TRUE)), "a visit seen only in subjects with one sample: the layout warning")
ko <- expand.grid(visit = c("t0", "t1", "t2"), subject_ID = sprintf("P%d", 1:8), stringsAsFactors = FALSE)
ko_map <- lay_file(data.frame(`#SampleID` = sprintf("K%02d", seq_len(nrow(ko))), ko[c("subject_ID", "visit")], arm = ifelse(ko$subject_ID %in% c("P1", "P2", "P3", "P4"), "A", "B"),
                              check.names = FALSE), "order", 3)
ord_txt <- paste("# WARNING: interaction(arm, visit) cannot be tested: it holds the subject-level effect of arm, which only later terms of the formula hold",
                 "(by terms, each term is tested given the terms before it), and permutations within blocks of subject_ID never move that part, so the",
                 "test would not be valid; its p-value is NA. Put arm before interaction(arm, visit) in the formula to test the rest within blocks.")
r <- run_bm("interaction(arm, visit) + arm", by = "terms", blocks = "subject_ID", dist = sub("\\.txt$", ".tsv", ko_map), mapping = ko_map, perms = "19")
expect(r$status == 0 && ord_txt %in% r$out && is.na(p_of(r, "interaction(arm, visit)")) && !any(grepl("Add arm", r$out, fixed = TRUE)),
       "by terms, a subject-level margin listed after the term: put it before, never add it")
r <- run_bm("arm + interaction(arm, visit)", by = "terms", blocks = "subject_ID", dist = sub("\\.txt$", ".tsv", ko_map), mapping = ko_map, perms = "19")
expect(r$status == 0 && !is.na(p_of(r, "interaction(arm, visit)")) && !any(grepl("cannot be tested", r$out, fixed = TRUE)),
       "with arm before it, interaction(arm, visit) is tested within blocks")
lw <- function(m, rhs, by = "margin") {   # hidden_terms() and hidden_line() on a mapping, blocks subject_ID
  b <- block_vector(m, "subject_ID"); h <- hidden_terms(m, rhs, b, term_schemes(m, rhs, b), by)
  setNames(vapply(as.vector(h), hidden_line, "", hid = h, blocks = "subject_ID", USE.NAMES = FALSE), as.vector(h))
}
two <- data.frame(SampleID = sprintf("T%02d", 1:16), subject_ID = rep(c("S1", "S2", "S3", "S4", "N1", "N2", "N3"), c(2, 2, 2, 2, 4, 2, 2)),
                  visit = factor(c("t0", "t1", "t0", "t1", "t2", "t3", "t2", "t3", "t0", "t1", "t2", "t3", "t0", "t2", "t1", "t3")))
two$smoking <- factor(ifelse(startsWith(two$subject_ID, "S"), "yes", "no"))
expect(identical(lw(two, "smoking * visit"), c(`smoking:visit` = sub("smoking yes and visit t2 (S3)", "smoking yes and visit t0 or t1 (S1, S2)", lay_txt, fixed = TRUE))),
       "a group of blocks with two combinations: the smallest group that accounts for the part, its combinations joined by or")
num <- data.frame(SampleID = sprintf("F%02d", 1:14), subject_ID = rep(sprintf("B%d", 1:7), each = 2), grp = factor(rep(c("g1", "g1", "g2", "g2", "g2", "g3", "g3"), each = 2)),
                  depth = c(1.1, 1.9, 2.3, 3.7, 2, 2, 3, 3, 4.5, 4.5, 1.4, 2.6, 3.1, 4.2))   # depth constant within each g2 block, varying in the others
expect(identical(lw(num, "grp * depth"), c(`grp:depth` = paste("# WARNING: grp:depth cannot be tested: with the other terms, its columns span a part that is",
                                                              "constant within every block of subject_ID, and permutations within blocks never move that part; its p-value",
                                                              "is NA. This comes from how the samples fall into the blocks, not from a missing term."))),
       "no group of blocks accounts for the part: the warning still blames the layout")

# 4. by = none: single omnibus test
r <- run_bm("condition + smoking", by = "none")
expect(r$status == 0, "by none failed")
expect(any(grepl("^Model", rownames(table_of(r$out)))), "omnibus table should contain a Model row")

# 5. constrained ordination: dbrda, rda (CLR), cca (counts). The rule puts the model's name into the names of the files, where a single % was a page number to svglite
for (m in c("dbrda", "rda", "cca")) {
  inp <- if (m == "dbrda") dist_file else tsv
  out <- file.path(tmp, paste0(m, ".txt")); svg <- file.path(tmp, paste0(m, " BOP > 50% of sites.svg"))
  r <- run_script(co, c("-t", m, "-i", shQuote(inp), "-m", shQuote(map), "-f", shQuote("condition + age + smoking"),
                        "-k", shQuote(""), "-p", "49", "-n", "main", "-o", shQuote(out), "-s", shQuote(svg), "-x", "8", "-y", "6"))
  expect(r$status == 0, paste(m, "failed:", paste(r$stderr, collapse = " ")))
  txt <- readLines(out, warn = FALSE)
  expect(any(grepl("anova by terms", txt)) && any(grepl("anova by margin", txt)) && any(grepl("anova by axis", txt)), paste(m, "missing anova sections"))
  expect(any(grepl("adjusted R2", txt)), paste(m, "missing adjusted R2"))
  expect("# n = 57 (3 dropped: missing age)" %in% txt, paste(m, "missing n header"))
  expect(file.exists(svg) && file.size(svg) > 1000, paste(m, "triplot not written"))
  if (m == "cca") expect(any(grepl("compositional", txt)), "cca must print the compositional-data caveat")
  if (packageVersion("vegan") < "2.7.8") expect(paste("# NOTE: vegan before 2.7-8 overstates F for the axes after the first that it tests; its permutations",
                                                       "overstate them alike, so the p-values by axis are right.") %in% txt, paste(m, "axis F note missing"))
}
# 5b. constrained ordination with blocks: whole-block p for age and smoking by terms and margin (one set of relabellings,
#     so smoking, last, gets the same p in both), the overall test within blocks with its NOTE, no p by axis
out <- file.path(tmp, "dbrda_blocks.txt")
r <- run_script(co, c("-t", "dbrda", "-i", shQuote(dist_file), "-m", shQuote(map), "-f", shQuote("condition + age + smoking"),
                      "-k", "subject_ID", "-K", "beta_blocks", "-p", "49", "-n", "main", "-o", shQuote(out), "-s", shQuote(file.path(tmp, "db.svg"))))
expect(r$status == 0, paste("dbrda with blocks failed:", paste(r$stderr, collapse = " ")))
txt <- readLines(out, warn = FALSE)
expect(any(grepl("| blocks = subject_ID (config key beta_blocks) |", txt, fixed = TRUE)), "model line must say where the blocks came from")
expect(any(startsWith(txt, "# WARNING: the p-values by axis are NA")), "axis warning missing")
if (packageVersion("vegan") < "2.7.8") expect("# NOTE: vegan before 2.7-8 overstates F for the axes after the first that it tests." %in% txt &&
                                              !any(grepl("p-values by axis are right", txt)), "dbrda with blocks: the axis F note must not vouch for NA p-values")
expect(paste("# NOTE: the overall test, with permutations within blocks of subject_ID, tests only condition, given age and smoking:",
             "permutations within blocks never move a subject-level term.") %in% txt, "overall note missing")
sec <- function(name) { i <- which(txt == name) + 1; j <- i; while (j <= length(txt) && nzchar(txt[j])) j <- j + 1; txt[i:(j - 1)] }
fields <- function(lines, row) strsplit(trimws(lines[startsWith(lines, paste0(row, " "))]), "\\s+")[[1]]   # row as written: I(pd > 10.5)
pv <- function(lines, row) { f <- fields(lines, row); suppressWarnings(as.numeric(f[length(f) - 1])) }   # the last field is Permutation
scheme_of <- function(lines, row) tail(fields(lines, row), 1)
expect(!is.na(pv(sec("## anova overall"), "Model")) && scheme_of(sec("## anova overall"), "Model") == "within", "the overall test keeps vegan's within-block p")
expect(all(is.na(sapply(c("dbRDA1", "dbRDA2"), function(a) pv(sec("## anova by axis"), a)))), "axis p must be NA")
expect(identical(pv(sec("## anova by terms"), "smoking"), pv(sec("## anova by margin"), "smoking")), "last term: same p by terms and margin")
expect(identical(sapply(c("condition", "age", "smoking"), function(t) scheme_of(sec("## anova by margin"), t)), c(condition = "within", age = "whole", smoking = "whole")),
       "Permutation column by margin")
expect(!any(grepl("^(Permutation:|Number of permutations:|Blocks:)", txt)), "vegan's own permutation heading must not be printed")
# the whole-block rows use adonis2's engine F, seed and relabellings (drawn in the same order after the one permutation
# matrix), so by margin age and smoking get adonis2's p-values; vegan's within-block p-values for them would differ
ra <- table_of(run_bm("condition + age + smoking", blocks = "subject_ID", perms = "49")$out)
expect(isTRUE(all.equal(unname(sapply(c("age", "smoking"), function(t) pv(sec("## anova by margin"), t))), ra[c("age", "smoking"), "Pr(>F)"], tolerance = 1e-6)),
       "dbrda by margin: age and smoking must get adonis2's whole-block p-values")
# E11: the overall test of a subject-level model relabels whole blocks, as adonis2's (3c, same seed and -p)
r <- run_script(co, c("-t", "dbrda", "-i", shQuote(dist_file), "-m", shQuote(map), "-f", shQuote("age + smoking"), "-k", "subject_ID", "-p", "99",
                      "-o", shQuote(file.path(tmp, "dbrda_e11.txt"))))
txt <- readLines(file.path(tmp, "dbrda_e11.txt"), warn = FALSE)
expect(r$status == 0 && scheme_of(sec("## anova overall"), "Model") == "whole" && isTRUE(all.equal(pv(sec("## anova overall"), "Model"), p_of(r_e11, "Model"), tolerance = 1e-6)),
       "dbrda, age + smoking: the overall p must be adonis2's E11 p")
# the entangled rule, by terms and by margin
r <- run_script(co, c("-t", "dbrda", "-i", shQuote(dist_file), "-m", shQuote(map), "-f", shQuote("condition * smoking + age:smoking"), "-k", "subject_ID",
                      "-p", "19", "-o", shQuote(file.path(tmp, "dbrda_int.txt"))))
txt <- readLines(file.path(tmp, "dbrda_int.txt"), warn = FALSE)
expect(r$status == 0 && all(c(ent_txt("smoking", "smoking"), ent_txt("smoking:age", "smoking and age")) %in% txt) &&
       any(grepl("smoking:age has no p-value (NA)", r$stderr, fixed = TRUE)), "dbrda: entangled warnings (file and log)")
expect(is.na(pv(sec("## anova by terms"), "smoking")) && is.na(pv(sec("## anova by terms"), "smoking:age")) && is.na(pv(sec("## anova by margin"), "smoking:age")) &&
       scheme_of(sec("## anova by margin"), "smoking:age") == "none" && scheme_of(sec("## anova by margin"), "condition:smoking") == "within",
       "dbrda: the entangled rows are NA by terms and by margin")

# 5c. dbrda with the column-based classes (3o): the derived term and the interaction without its subject-level margin are
#     NA by terms and margin, and so are the axes; with a derived term and no within-block term the overall test is NA; a
#     formula without intercept is fitted as with one (vegan centres), so its whole-block p-values are those of age + smoking
co_run <- function(f, out, mapping = map, perms = "19") run_script(co, c("-t", "dbrda", "-i", shQuote(dist_file), "-m", shQuote(mapping), "-f", shQuote(f),
                                                                        "-k", "subject_ID", "-p", perms, "-o", shQuote(out)))
r <- co_run("condition + I(pd > 10.5)", file.path(tmp, "dbrda_der.txt"), dm_map); txt <- readLines(file.path(tmp, "dbrda_der.txt"), warn = FALSE)
expect(r$status == 0 && der_txt %in% txt && is.na(pv(sec("## anova by terms"), "I(pd > 10.5)")) && is.na(pv(sec("## anova by margin"), "I(pd > 10.5)")) &&
       any(startsWith(txt, "# WARNING: the p-values by axis are NA: the model has subject-level terms (I(pd > 10.5))")), "dbrda: a derived term is NA, and so are the axes")
r <- co_run("condition:smoking", file.path(tmp, "dbrda_hid.txt")); txt <- readLines(file.path(tmp, "dbrda_hid.txt"), warn = FALSE)
expect(r$status == 0 && hid_txt %in% txt && is.na(pv(sec("## anova by terms"), "condition:smoking")) && !is.na(pv(sec("## anova overall"), "Model")) &&
       any(startsWith(txt, "# WARNING: the p-values by axis are NA: condition:smoking holds a subject-level part")), "dbrda: an interaction without its subject-level margin")
r <- co_run("probing_depth + smoking:probing_depth", file.path(tmp, "dbrda_hid2.txt")); txt <- readLines(file.path(tmp, "dbrda_hid2.txt"), warn = FALSE)
expect(r$status == 0 && hid_pd %in% txt && is.na(pv(sec("## anova by terms"), "probing_depth:smoking")) && is.na(pv(sec("## anova by margin"), "probing_depth:smoking")) &&
       any(startsWith(txt, "# WARNING: the p-values by axis are NA: probing_depth:smoking holds a subject-level part")),
       "dbrda: a numeric within-block variable in an interaction without its subject-level margin")
r <- co_run("smoking + I(pd > 10.5)", file.path(tmp, "dbrda_der0.txt"), dm_map); txt <- readLines(file.path(tmp, "dbrda_der0.txt"), warn = FALSE)
expect(r$status == 0 && sub("its p-value is NA", "the overall test has no p-value (NA)", der_txt, fixed = TRUE) %in% txt &&
       is.na(pv(sec("## anova overall"), "Model")) && scheme_of(sec("## anova overall"), "Model") == "none", "dbrda: a derived term and no within-block term, the overall test is NA")
p_margin <- function(f, out) { r <- co_run(f, out, perms = "99"); txt <<- readLines(out, warn = FALSE)
  list(status = r$status, p = sapply(c("age", "smoking"), function(t) pv(sec("## anova by margin"), t)), txt = txt) }
n1 <- p_margin("age + smoking - 1", file.path(tmp, "dbrda_noint.txt")); n2 <- p_margin("age + smoking", file.path(tmp, "dbrda_int.txt"))
expect(n1$status == 0 && !any(grepl("does not reproduce", n1$txt)) && all(!is.na(n1$p)) && identical(n1$p, n2$p), "dbrda without intercept: the p-values of age + smoking")

# 5d. dbrda with 3p's layout: smoking:visit is NA by terms and margin, with the warning that names smoking yes at t2 (S3)
r <- run_script(co, c("-t", "dbrda", "-i", shQuote(lay_dist), "-m", shQuote(lay_map), "-f", shQuote("smoking * visit"), "-k", "subject_ID", "-p", "19",
                      "-o", shQuote(file.path(tmp, "layout_co.txt"))))
txt <- readLines(file.path(tmp, "layout_co.txt"), warn = FALSE)
expect(r$status == 0 && lay_txt %in% txt && !any(grepl("Add smoking", txt, fixed = TRUE)) && is.na(pv(sec("## anova by terms"), "smoking:visit")) &&
       is.na(pv(sec("## anova by margin"), "smoking:visit")) && scheme_of(sec("## anova by margin"), "smoking:visit") == "none", "dbrda: the layout warning, NA by terms and margin")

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

# 6b. the arrows end within the cloud of points, also when all arrows of a color point to the same side (age and its square; one variable alone in
#     cca): the longest reaches 80% of the way to the farthest point on its side, and none goes further
picture <- function(file, n) {   # the points of the n samples (the circles after them are the legend's), and the tips of the arrows of each color, measured from the place where the arrows begin
  l <- readLines(file, warn = FALSE); num <- function(x, name) as.numeric(sub(paste0(".* ", name, "='([-0-9.]+)'.*"), "\\1", x))
  lines <- l[grepl("<line ", l) & grepl("stroke: #(B22222|595959)", l)]; x0 <- num(lines, "x1"); y0 <- num(lines, "y1"); dots <- l[grepl("<circle ", l) & grepl("cx='", l)][seq_len(n)]
  tips <- data.frame(color = ifelse(grepl("#B22222", lines), "red", "grey"), x = num(lines, "x2") - x0, y = num(lines, "y2") - y0)
  dots <- data.frame(x = num(dots, "cx") - x0[1], y = num(dots, "cy") - y0[1]); dots <- dots[abs(dots$x) > 0 | abs(dots$y) > 0, ]
  list(one_origin = diff(range(x0)) < 0.1 && diff(range(y0)) < 0.1, tips = tips, dots = dots)
}
reach <- function(tips, dots) max(vapply(c("x", "y"), function(k) max(ifelse(tips[[k]] > 0, tips[[k]] / max(dots[[k]]), tips[[k]] / min(dots[[k]]))), 1))   # 1: as far as the farthest point on that side
for (k in list(c("dbrda", "age + I(age^2)"), c("rda", "age + I(age^2)"), c("cca", "age + I(age^2)"), c("cca", "smoking"), c("cca", "condition"), c("dbrda", "condition + age + smoking"))) {
  svg <- file.path(tmp, "arrows.svg"); unlink(svg); what <- paste0("6b: ", k[1], " with ", k[2], ":")
  r <- run_script(co, c("-t", k[1], "-i", shQuote(if (k[1] == "dbrda") dist_file else tsv), "-m", shQuote(map), paste0("--formula=", shQuote(k[2])), "-p", "19", "-n", "main",
                        "-o", shQuote(file.path(tmp, "arrows.txt")), "-s", shQuote(svg)))
  expect(r$status == 0 && file.exists(svg), paste(what, paste(tail(r$stderr, 3), collapse = " "))); if (!file.exists(svg)) next
  p <- picture(svg, as.integer(sub("^# n = ([0-9]+).*", "\\1", readLines(file.path(tmp, "arrows.txt"), n = 1)))); expect(nrow(p$dots) > 50, paste(what, "the picture has", nrow(p$dots), "points"))
  for (color in unique(p$tips$color)) {
    far <- reach(p$tips[p$tips$color == color, ], p$dots)
    expect(p$one_origin && abs(far - 0.8) < 0.02, paste0(what, " the longest ", color, " arrow reaches ", round(far, 2), " of the way to the farthest point on its side, instead of 0.8"))
  }
}

# ... the gray arrows have the shortest name that no other taxon of the table has: its last rank, where an empty one (s__) is none, and those before it where two taxa share it (s__denticola)
i <- seq_len(nrow(counts)); f <- paste0("f__F", i); g <- paste0("g__G", (i + 1) %/% 2); s <- rep(c("s__", "s__", "s__one"), length.out = length(i)); two <- g[s == "s__"][duplicated(g[s == "s__"])]
ranks <- counts; rownames(ranks) <- paste("k__Bacteria", f, g, s, sep = "; "); short <- ifelse(s == "s__one", paste0(g, "; s__one"), ifelse(g %in% two, paste0(f, "; ", g), g))
write.table(cbind(`#OTU ID` = rownames(ranks), ranks), file.path(tmp, "ranks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
for (m in c("rda", "cca")) {
  r <- run_script(co, c("-t", m, "-i", shQuote(file.path(tmp, "ranks.tsv")), "-m", shQuote(map), "-f", "condition", "-p", "19", "-n", "main", "-o", shQuote(file.path(tmp, "ranks.txt")), "-s", shQuote(svg)))
  words <- sub("^.*<text[^>]*>(.*)</text>.*$", "\\1", grep("<text .*#595959", readLines(svg, warn = FALSE), value = TRUE))
  expect(r$status == 0 && length(words) == 10 && !anyDuplicated(words) && all(words %in% short), paste0("6b: ", m, ": the names of the gray arrows: ", paste(words, collapse = ", "), paste(tail(r$stderr, 2), collapse = " ")))
}
# ... and dbrda also draws the samples when Condition() leaves no column for the other terms, as rda and cca do; the text file says so
for (m in c("dbrda", "rda")) {
  unlink(svg); r <- run_script(co, c("-t", m, "-i", shQuote(if (m == "dbrda") dist_file else tsv), "-m", shQuote(map), "-f", shQuote("smoking + Condition(subject_ID)"), "-p", "19", "-n", "main", "-o", shQuote(file.path(tmp, "nothing_left.txt")), "-s", shQuote(svg)))
  expect(r$status == 0 && file.exists(svg) && sum(grepl("<circle ", readLines(svg, warn = FALSE))) > 50 && any(grepl("NOTE: .*smoking.* no column left", readLines(file.path(tmp, "nothing_left.txt")))), paste0("6b: ", m, " with nothing left to test: ", paste(tail(r$stderr, 3), collapse = " ")))
}

# 7. samples without reads are left out of both scripts, and the header names them: the output is that of the same input
#    without these samples. adonis2, dbrda and rda on PhILR coordinates see them in the feature table (--counts), cca and
#    rda on CLR counts in their own input. S06 has no age either; it counts as a sample without reads. Two such samples
#    have no Bray-Curtis distance to each other (NaN)
empty <- c("S06", "S10"); used <- setdiff(colnames(counts), empty)
zt <- counts; zt[, empty] <- 0
write_tsv <- function(x, name) { f <- file.path(tmp, name); write.table(cbind(`#OTU ID` = rownames(x), x), f, sep = "\t", quote = FALSE, row.names = FALSE); f }
write_mat <- function(x, name) { f <- file.path(tmp, name); write.table(x, f, sep = "\t", col.names = NA, quote = FALSE); f }
zc <- write_tsv(zt, "zero.tsv"); set.seed(7)
zm <- matrix(rnorm(ncol(counts) * 10), ncol(counts), 10, dimnames = list(colnames(counts), sprintf("bal_%02d", 1:10)))   # stands in for PhILR
zd <- as.matrix(suppressWarnings(vegdist(t(zt), "bray"))); expect(is.nan(zd["S06", "S10"]), "7: fixture check: two empty samples have no distance")
for (k in list(list("adonis2", zd, zd[used, used]), list("dbrda", zd, zd[used, used]), list("rda", zm, zm[used, ]), list("rda", zt, zt[used]), list("cca", zt, zt[used]))) {
  table_in <- is.data.frame(k[[2]]); id <- paste(k[[1]], if (table_in) "on counts" else "on a matrix")
  files <- if (table_in) c(zc, write_tsv(k[[3]], "part.tsv")) else c(write_mat(k[[2]], "z_all_PhILR_coords.tsv"), write_mat(k[[3]], "z_part_PhILR_coords.tsv"))
  o <- lapply(1:2, function(i) {
    out <- file.path(tmp, paste0("z", i, ".txt")); unlink(out)
    r <- run_script(if (k[[1]] == "adonis2") bm else co, c(if (k[[1]] != "adonis2") c("-t", k[[1]]), "-i", shQuote(files[i]), if (i == 1 && !table_in) paste0("--counts=", shQuote(zc)),
                                                             "-m", shQuote(map), "-f", shQuote("condition + age"), "-p", "19", "-n", "z", "-o", shQuote(out)))
    expect(r$status == 0, paste("7:", id, "failed:", paste(tail(r$stderr, 5), collapse = " ")))
    readLines(out, warn = FALSE)
  })
  expect(o[[1]][1] == "# n = 56 (2 with zero counts: S06, S10; 2 dropped: missing age)" && o[[2]][1] == "# n = 56 (2 dropped: missing age)", paste("7:", id, "- the header must name the samples without reads; got:", o[[1]][1]))
  expect(identical(o[[1]][-1], o[[2]][-1]), paste("7:", id, "must give the output of the input without these samples; it differs in:", paste(utils::head(setdiff(o[[1]][-1], o[[2]]), 3), collapse = " | ")))
}

# 7b. a sample with two rows in the mapping file stops both scripts with its name, because nothing says which row counts; two
#     rows of a sample that the input does not have change nothing
l <- readLines(map); twice <- file.path(tmp, "twice.txt"); other <- file.path(tmp, "twice_other.txt")
writeLines(c(l, sub("^S02", "S01", l[3])), twice); writeLines(c(l, sub("^S02", "S99", l[c(3, 3)])), other)
row_txt <- "Samples with more than one row in the mapping file: S01. Keep one row for each sample."
r <- run_bm("condition", mapping = twice)
expect(r$status != 0 && any(grepl(row_txt, r$stderr, fixed = TRUE)) && !length(r$out), paste("7b: adonis2 with two rows for S01 must stop, got:", paste(tail(r$stderr, 3), collapse = " ")))
r <- run_script(co, c("-t", "dbrda", "-i", shQuote(dist_file), "-m", shQuote(twice), "-f", "condition", "-p", "19", "-o", shQuote(file.path(tmp, "twice_co.txt"))))
expect(r$status != 0 && any(grepl(row_txt, r$stderr, fixed = TRUE)), paste("7b: dbrda with two rows for S01 must stop, got:", paste(tail(r$stderr, 3), collapse = " ")))
r <- run_bm("condition", mapping = other, perms = "19"); r2 <- run_bm("condition", perms = "19")
expect(r$status == 0 && identical(r$out, r2$out), "7b: two rows of a sample that is not in the distance matrix change nothing")

# 8. rda on PhILR coordinates: the balances come from a random tree, so no balance arrows are drawn and the header says why
set.seed(7)
ids <- read.delim(map, check.names = FALSE)[[1]]
coords <- matrix(rnorm(length(ids) * 10), length(ids), 10, dimnames = list(ids, sprintf("bal_%02d", 1:10)))
cf <- file.path(tmp, "x_PhILR_coords.tsv"); write.table(coords, cf, sep = "\t", col.names = NA, quote = FALSE)
out <- file.path(tmp, "philr_rda.txt"); svg <- file.path(tmp, "philr_rda.svg")
r <- run_script(co, c("-t", "rda", "-i", shQuote(cf), "-m", shQuote(map), "-f", "condition", "-p", "19", "-n", "philr",
                      "-o", shQuote(out), "-s", shQuote(svg)))
expect(r$status == 0, paste("rda on PhILR coordinates failed:", paste(r$stderr, collapse = " ")))
expect(file.exists(svg) && file.size(svg) > 1000, "PhILR triplot not written")
expect(!any(grepl("bal_0", readLines(svg, warn = FALSE))), "balances of a random tree must not be drawn as arrows")
expect("# PhILR coordinates come from a random tree: balance arrows are not drawn" %in% readLines(out, warn = FALSE),
       "the output must say why no balance arrows are drawn")

# 9. E1: the three moved rules run in envs/vegan.yaml (R 4.5, vegan 2.7_5), pinned for linux-64 and pre-built; philr_coords
#    stays. And axis_note() and axis_F_note(): vegan's forward axis tests stop after an axis with p = 1, and before vegan 2.7-8
#    they overstate F after the first axis
rule_env <- function(file, rule) {
  l <- readLines(file.path(root, "workflow", "rules", file)); i <- grep(paste0("^rule ", rule, ":"), l); stopifnot(length(i) == 1)
  j <- i + grep("^\\s+conda:", l[-seq_len(i)])[1]; basename(gsub('[" ]', "", l[j + 1]))
}
for (r in list(c("beta_models.smk", "adonis2_model"), c("beta_models.smk", "constrained_ordination_"), c("qc.smk", "qc_report_")))
  expect(identical(rule_env(r[1], r[2]), "vegan.yaml"), paste0("rule ", r[2], " (", r[1], ") must use envs/vegan.yaml"))
expect(identical(rule_env("beta_models.smk", "philr_coords"), "phyloseq_vegan_tidyverse.yaml"), "philr_coords stays in phyloseq_vegan_tidyverse.yaml")
pin <- readLines(file.path(root, "workflow", "envs", "vegan.linux-64.pin.txt"), warn = FALSE)
expect(any(grepl("/r-base-4\\.5\\.", pin)) && any(grepl("/r-vegan-2\\.7_5-", pin)) && any(grepl("/r-svglite-", pin)), "the vegan pin must hold r-base 4.5, r-vegan 2.7_5 and r-svglite")
bs <- readLines(file.path(root, "workflow", "build.snakefile"), warn = FALSE)
expect(any(grepl("^rule vegan:", bs)) && any(grepl("envs/vegan.yaml", bs, fixed = TRUE)) && any(grepl("rules.vegan.output", bs, fixed = TRUE)),
       "build.snakefile must pre-build envs/vegan.yaml")
note_txt <- "# NOTE: vegan stops testing axes once one has p = 1, so the later axes show NA."
expect(identical(axis_note(c(1, NA, NA)), note_txt) && identical(axis_note(c(0.02, 1, NA)), note_txt) &&
       !length(axis_note(c(0.02, 0.5, 0.9))) && !length(axis_note(c(NA, NA))), "axis_note()")
fnote_txt <- "# NOTE: vegan before 2.7-8 overstates F for the axes after the first that it tests"
expect(identical(axis_F_note(c(0.02, 0.4, NA), TRUE, "2.7.5"), paste0(fnote_txt, "; its permutations overstate them alike, so the p-values by axis are right.")) &&
       identical(axis_F_note(c(0.02, 0.4, NA), FALSE, "2.7.5"), paste0(fnote_txt, ".")) && !length(axis_F_note(c(0.02, 0.4, NA), TRUE, "2.7.8")) &&
       !length(axis_F_note(c(1, NA, NA), TRUE, "2.7.5")), "axis_F_note()")

# 10. blocks resolver (Snakemake dry runs): the model's blocks wins; absent, null, "" or [] falls back to beta_blocks; none or
#     false means free; the column reaches the scripts shell-quoted, with where it came from (E7: an empty value is ''), and
#     config subjectID only when neither key is set. A malformed beta_blocks stops only these jobs.
smk <- find_program("FALAPHYL_SNAKEMAKE", "snakemake")
if (!nzchar(smk)) {
  skip("test_beta_models.R parts 10 and 11 (the blocks resolver and the runs through Snakemake)", "snakemake", "FALAPHYL_SNAKEMAKE")
} else {
  cfg0 <- readLines(file.path(root, "tests", "falaphyl_test.yaml"))
  bline <- which(cfg0 == '       blocks: ""')
  expect(length(bline) == 1, 'tests/falaphyl_test.yaml: the model main must have blocks: ""')
  model_cfg <- function(blocks = NULL, beta_blocks = NULL) {   # NULL leaves the key out
    l <- if (is.null(blocks)) cfg0[-bline] else replace(cfg0, bline, paste0("       blocks: ", blocks))
    if (!is.null(beta_blocks)) l <- c(l, paste("beta_blocks:", beta_blocks))
    l
  }
  smk_dir <- function() {
    d <- tempfile("smk", tmpdir = tmp); dir.create(file.path(d, "data", "tsv"), recursive = TRUE)
    file.copy(file.path(root, "workflow"), d, recursive = TRUE)
    file.copy(map, file.path(d, "data", "test.txt")); writeLines(readLines(tsv)[-1], file.path(d, "data", "tsv", "test.tsv"))
    d
  }
  smk_run <- function(d, cfg, args) {   # targets before --configfile, which takes several values
    cf <- file.path(d, "config.yaml"); writeLines(cfg, cf); out <- file.path(d, "snakemake.out")
    if (nzchar(utf8_locale)) {   # the targets have en dashes: pass them in a UTF-8 locale, as run_script() does
      old <- Sys.getlocale("LC_CTYPE"); on.exit(Sys.setlocale("LC_CTYPE", old)); Sys.setlocale("LC_CTYPE", utf8_locale)
    }
    status <- system2(smk, c("-s", shQuote(file.path(d, "workflow", "snakefile")), "-d", shQuote(d), "--cores", "1", args,
                             "--configfile", shQuote(cf)), stdout = out, stderr = out,
                      env = c(r_libs_env(), paste0("PATH=", shQuote(paste(R.home("bin"), Sys.getenv("PATH"), sep = ":")))))
    list(status = status, out = readLines(out, warn = FALSE))
  }
  dry <- smk_dir()
  k_args <- function(out) {   # the -k, -K and -u values of every beta_models.R / constrained_ordination.R command
    cmd <- grep("scripts/(beta_models|constrained_ordination)\\.R ", out, value = TRUE)
    unique(regmatches(cmd, regexpr("-k ('[^']*'|\\S+) -K \\S+ -u ('[^']*'|\\S+)", cmd)))
  }
  unset <- "-k '' -K unset -u subject_ID"; free_m <- "-k '' -K beta_models -u ''"; own <- "-k subject_ID -K beta_models -u ''"
  shared <- "-k subject_ID -K beta_blocks -u ''"; free_b <- "-k '' -K beta_blocks -u ''"
  cases <- list(list(NULL, NULL, unset), list('""', NULL, unset), list("null", NULL, unset), list("[]", NULL, unset),
                list("none", NULL, free_m), list("NONE", NULL, free_m), list("false", NULL, free_m), list('"False"', NULL, free_m),
                list("subject_ID", NULL, own), list("[subject_ID]", NULL, own), list('"subject ID"', NULL, "-k 'subject ID' -K beta_models -u ''"),
                list(NULL, "subject_ID", shared), list('""', "subject_ID", shared), list("null", "subject_ID", shared), list("[]", "subject_ID", shared),
                list(NULL, "[subject_ID]", shared), list("none", "subject_ID", free_m), list("false", "subject_ID", free_m),
                list("batch", "subject_ID", "-k batch -K beta_models -u ''"), list(NULL, '""', unset), list(NULL, "null", unset),
                list(NULL, "none", free_b), list(NULL, "false", free_b), list(NULL, '"False"', free_b))
  for (cs in cases) {
    what <- sprintf("blocks %s, beta_blocks %s", if (is.null(cs[[1]])) "absent" else cs[[1]], if (is.null(cs[[2]])) "absent" else cs[[2]])
    r <- smk_run(dry, model_cfg(cs[[1]], cs[[2]]), c("-n", "-p", "beta_models", "constrained_ordination"))
    n <- length(grep("scripts/(beta_models|constrained_ordination)\\.R ", r$out))
    expect(r$status == 0 && n == 5 && identical(k_args(r$out), cs[[3]]),
           paste0(what, ": expected 5 commands with ", cs[[3]], ", got ", n, ": ", paste(k_args(r$out), collapse = " | "), " ", paste(tail(r$out, 5), collapse = " ")))
  }
  expect(sum(grepl("scripts/(beta_models|constrained_ordination)\\.R .* --counts=data/tsv/test\\.tsv ", r$out)) == 5, "both rules pass the feature table, in which the scripts find the samples without reads (part 7)")
  for (cs in list(list("[subject_ID, batch]", NULL, "Config key beta_models (model 'main'): blocks: give one mapping column for the permutation blocks, not ['subject_ID', 'batch']."),
                  list("true", NULL, "Config key beta_models (model 'main'): blocks: true is not a mapping column; give the column of subjects (e.g. subject_ID), or none for free permutations."),
                  list(NULL, "true", "Config key beta_blocks: true is not a mapping column; give the column of subjects (e.g. subject_ID), or none for free permutations."),
                  list(NULL, "[subject_ID, batch]", "Config key beta_blocks: give one mapping column for the permutation blocks, not ['subject_ID', 'batch']."))) {
    r <- smk_run(dry, model_cfg(cs[[1]], cs[[2]]), c("-n", "beta_models"))
    expect(r$status != 0 && any(grepl(cs[[3]], r$out, fixed = TRUE)), paste("expected the message:", cs[[3]], "got:", paste(tail(r$out, 5), collapse = " ")))
  }
  r <- smk_run(dry, model_cfg(NULL, "true"), c("-n", "alpha"))
  expect(r$status == 0, "a malformed beta_blocks must stop only the beta-model jobs, not alpha")
  # Task 11d: Condition(), strata() and the functions of base R, stats and splines pass the parse-time scan
  # (formula_scan.py); what the text alone shows cannot work stops Snakemake before any job, naming the model
  set_formula <- function(f) { l <- model_cfg(); l[l == '       formula: "condition + age + smoking"'] <- paste("       formula:", f); l }   # f as YAML
  passes <- function(f, what = f) {
    r <- smk_run(dry, set_formula(f), c("-n", "-p", "beta_models", "constrained_ordination"))
    expect(r$status == 0 && length(grep("scripts/(beta_models|constrained_ordination)\\.R ", r$out)) == 5, paste("must pass at parse time:", what, paste(tail(r$out, 3), collapse = " ")))
    r
  }
  r <- passes('"condition + Condition(age)"')
  expect(sum(grepl("--formula='condition + Condition(age)'", r$out, fixed = TRUE)) == 5, "the formula reaches every script as --formula=...")
  for (f in c('"condition + Condition (age)"', '"condition + Condition\\n(age)"', '"condition + `Condition`(age)"', "'condition + \"Condition\"(age)'",
              "'relevel(smoking, ref = r\"(a\")\") + Condition(age)'", '"condition + strata(subject_ID) + splines::ns(age, 3) + C(condition, contr.sum)"',
              '"-1 + condition"', '"condition + age %\'% smoking"', '"condition + I(offset(age))"')) passes(f)   # offset() inside a call is a function
  f <- paste('condition + I(age > 50 | smoking == "yes") + relevel(smoking, ref = "a|b") + relevel(smoking, ref = "a\\"|b") + `odd|name` +',
             'relevel(smoking, ref = "Condition(x)") + `Condition (old)` + relevel(smoking, ref = r"(a|b)") + relevel(smoking, ref = "#")')
  passes(paste0("'", f, "'"), "a | inside I(), quotes, backticks or a raw string, and # inside quotes")
  stops <- function(f, msg) {
    r <- smk_run(dry, set_formula(f), c("-n", "alpha"))
    expect(r$status != 0 && any(grepl(msg, r$out, fixed = TRUE)), paste("must stop at parse time:", f, "with:", msg, "got:", paste(tail(r$out, 3), collapse = " ")))
  }
  km <- "Config key beta_models: model 'main'"
  stops('"(1 | subject_ID) + condition"', paste0(km, ": '(1 | subject_ID)' is a random effect (lme4 syntax), which adonis2 and the constrained ordinations cannot fit. ",
                                                  "For repeated measures set blocks: subject_ID instead; for the logical 'or' of two conditions write I(a | b)."))
  stops('"condition + I(age) | smoking"', paste0(km, ": 'condition + I(age) | smoking' is a random effect (lme4 syntax)"))
  stops('"condition + age || smoking"', paste0(km, ": 'condition + age || smoking' is a random effect (lme4 syntax)"))
  # (fix round 3) blocks takes one mapping column: the scan names the grouping only when it is one column, and its advice
  # is the validator's (validate_formula() in model_utils.R) for every grouping, the last '|' of a chain included
  stops('"condition + (1 | subject_ID + batch)"', paste0(km, ": '(1 | subject_ID + batch)' is a random effect (lme4 syntax), which adonis2 and the constrained ordinations cannot fit. ",
                                                         "For repeated measures set blocks instead, which takes one mapping column: e.g. a column that combines subject_ID and batch, made in the mapping file; ",
                                                         "for the logical 'or' of two conditions write I(a | b)."))
  # a column name that starts with a letter outside ASCII is one name (the advice said "a column made from lder")
  stops('"condition + (1 | ålder)"', paste0(km, ": '(1 | ålder)' is a random effect (lme4 syntax), which adonis2 and the constrained ordinations cannot fit. ",
                                            "For repeated measures set blocks: ålder instead; for the logical 'or' of two conditions write I(a | b)."))
  # (fix round 4) a '|' in { } but in no ( ), which lme4 also reads as a random effect: the refusal names the whole
  # formula (7c80147 raised a Python IndexError while Snakemake parsed the Snakefile)
  stops('"condition + {1 | subject_ID}"', paste0(km, ": 'condition + {1 | subject_ID}' is a random effect (lme4 syntax), which adonis2 and the constrained ordinations cannot fit. ",
                                                 "For repeated measures set blocks: subject_ID instead; for the logical 'or' of two conditions write I(a | b)."))
  advice <- function(m) regmatches(m, regexpr("For repeated measures set blocks[^;]*?(?=;| \\(W\\)\\.$)", m, perl = TRUE))
  for (f in c("condition + (1 | subject_ID + batch)", "condition + (1|subject_ID:batch)", "(1 | subject_ID/visit) + condition", "condition + (1 | `subject_ID`)",
              "condition + (1 | factor(visit))", "condition + age | subject_ID * batch", "condition | smoking | subject_ID")) {
    r <- smk_run(dry, set_formula(paste0("'", f, "'")), c("-n", "alpha"))
    scan <- unique(grep("is a random effect (lme4 syntax)", r$out, value = TRUE, fixed = TRUE))
    val <- tryCatch({ validate_formula(f, read_mapping(map), "adonis2", "W"); "" }, error = conditionMessage)
    expect(r$status != 0 && length(scan) == 1 && length(advice(scan)) == 1 && identical(advice(scan), advice(val)),
           sprintf("the scan and the validator must give the same blocks advice for %s; scan: %s; validator: %s", f, paste(scan, collapse = " | "), val))
  }
  stops('"(condition # it\'s\\n + Condition(age))"', paste0(km, ": the formula contains '#', and R ignores everything after it"))
  stops("'condition + `Cond\\x69tion`(age)'", paste0(km, ": `Cond\\x69tion`(...) names a function with an escape; write the function's name without escapes, e.g. log(age)."))
  stops('"condition + s(age)"', paste0(km, ": s(age) is a smooth term of mgcv, which adonis2 and the constrained ordinations cannot fit; use a spline basis such as splines::ns(age, 3), or poly(age, 2)."))
  stops('"condition + offset(age)"', paste0(km, ": offset(age) has no effect in adonis2, dbRDA, RDA or CCA (vegan ignores offsets); remove it from the formula."))
  stops('"y ~ condition"', paste0(km, ": give only the right-hand side of the formula, without '~' or a response, e.g. condition + age."))
  stops('"condition + ."', paste0(km, ": '.' would stand for every other column of the mapping file"))
  stops("5", paste0(km, " has formula 5, which YAML read as a number; write the formula in double quotes, e.g. formula: \"condition + age\"."))
  stops('"   "', "Config key beta_models: model 'main' has no formula.")   # spaces only, as alpha_models
  for (pv in c("1", "0", "2.5", "true")) {
    r <- smk_run(dry, sub("       permutations: 199", paste("       permutations:", pv), model_cfg(), fixed = TRUE), c("-n", "beta_models"))
    expect(r$status != 0 && any(grepl(sprintf("Config key beta_models: model 'main' has permutations: %s; use a whole number of at least 2 (999 by default).",
                                              if (pv == "true") "True" else pv), r$out, fixed = TRUE)), paste("permutations:", pv, "must stop at parse time"))
  }
  r <- smk_run(dry, sub("       permutations: 199", '       permutations: "199"', model_cfg(), fixed = TRUE), c("-n", "-p", "beta_models"))
  expect(r$status == 0 && any(grepl("-u subject_ID -p 199 -n main", r$out, fixed = TRUE)), 'a quoted "199" still runs as 199 permutations')
  # An unknown setting or a value of the wrong shape stops Snakemake with the key. Each line goes to the end of the config,
  # where it replaces the key above. One model may stand without the list, and its name may be a number
  known <- "The settings are: name, formula, by, blocks, permutations."
  for (cs in list(c("beta_models: [{name: m, formula: age, block: subject_ID}]", paste("beta_models: model 'm': unknown setting 'block' (did you mean 'blocks'?).", known)),
                  c("beta_models: [{name: m, formula: age}, {nmae: n, formula: age}]", paste("beta_models: model 2: unknown setting 'nmae' (did you mean 'name'?).", known)),
                  c("beta_models: [{formula: age}]", "beta_models: every model needs a name."),
                  c("beta_models: [{name: [m], formula: age}]", "beta_models: every model needs a name."),
                  c("beta_models: [{name: 1, formula: age}, {name: '1', formula: smoking}]", "beta_models: every model needs a unique name."),
                  c("beta_models: [main]", "beta_models: model 1 must be a block of settings (name, formula, by, blocks, permutations), got 'main'."),
                  c('beta_models: [{name: m, formula: age, permutations: "²"}]', "beta_models: model 'm' has permutations: ²; use a whole number of at least 2 (999 by default)."),
                  c("constrained_ordination: {dbRDA: true}", "constrained_ordination: unknown setting 'dbRDA' (did you mean 'dbrda'?). The settings are: dbrda, rda, cca."),
                  c("constrained_ordination: {rda: maybe}", "constrained_ordination: rda must be true or false, got 'maybe'."),
                  c("constrained_ordination: [rda]", "constrained_ordination must be a block of settings (dbrda, rda, cca), got a list."))) {
    r <- smk_run(dry, c(model_cfg(), cs[1]), c("-n", "beta_models"))
    expect(r$status != 0 && any(paste("Config key", cs[2]) == r$out), paste(cs[1], "must stop with:", cs[2], "got:", paste(tail(r$out, 3), collapse = " ")))
  }
  r <- smk_run(dry, c(model_cfg(), "beta_models: {name: 1, formula: age}", 'constrained_ordination: {dbrda: "false", rda: "Yes", cca: "no"}'), c("-n", "-p", "beta_models", "constrained_ordination"))
  cmd <- grep("scripts/(beta_models|constrained_ordination)\\.R ", r$out, value = TRUE)
  expect(r$status == 0 && length(cmd) == 3 && all(grepl(" -n 1 ", cmd)) && sum(grepl("constrained_ordination.R -t rda ", cmd, fixed = TRUE)) == 2,
         paste('dbrda: "false" as text must be off, and one model named 1 must run without a list:', paste(tail(r$out, 5), collapse = " ")))

  # 11. real runs through Snakemake (local R, no conda): blocks "" (E7: the jobs stopped with 'short flag "k" requires an
  #     argument') runs free, with the subjectID warning; the beta_blocks fallback restricts the permutations; a misspelled
  #     beta_blocks fails the job with the column and the key
  d <- smk_dir(); dir.create(file.path(d, "data", "distance", "beta_div"), recursive = TRUE)
  Sys.setFileTime(file.path(d, "data", c("test.txt", "tsv/test.tsv")), Sys.time() - 3600)
  file.copy(dist_file, file.path(d, "data", "distance", "beta_div", "test–PhILR.tsv"))   # stands in for PhILR
  targets <- c("data/distance/ADONIS_models/test/adonis2–PhILR–main.txt", "data/distance/ORDINATION/test/rda–CLR–main.txt")
  r <- smk_run(d, model_cfg('""'), targets)
  expect(r$status == 0, paste("blocks \"\" through Snakemake failed:", paste(tail(r$out, 15), collapse = "\n")))
  for (t in targets) {
    o <- readLines(file.path(d, t), warn = FALSE)
    expect("# permutations: 199, free" %in% o && any(startsWith(o, "# WARNING: permutations are free, so every sample counts as independent")),
           paste(t, "must use free permutations and warn about subject_ID"))
  }
  unlink(file.path(d, targets[1])); r <- smk_run(d, model_cfg(NULL, "subject_ID"), targets[1])
  o <- readLines(file.path(d, targets[1]), warn = FALSE)
  expect(r$status == 0 && "# permutations: 199, restricted within blocks of subject_ID, for condition" %in% o &&
         any(grepl("| blocks = subject_ID (config key beta_blocks) |", o, fixed = TRUE)),
         paste("the beta_blocks fallback must restrict the permutations:", paste(tail(r$out, 10), collapse = "\n")))
  unlink(file.path(d, targets[1])); r <- smk_run(d, model_cfg(NULL, "subjct_ID"), targets[1])
  lg <- readLines(file.path(d, "data", "logs", "ADONIS2–test–PhILR–main.txt"), warn = FALSE)
  expect(r$status != 0 && any(grepl("Column 'subjct_ID' (config key beta_blocks) is not in the mapping file.", lg, fixed = TRUE)),
         paste("a misspelled beta_blocks must fail naming the column and the key:", paste(lg, collapse = " ")))
  # model names with a space, brackets, & and an apostrophe: both rules pass them, and the names of their files, whole
  odd <- c("main model", "adjusted (age)", "A&B", "crude vs. adj'd")
  cfg <- model_cfg()
  cfg <- append(cfg, unlist(lapply(odd, function(n) c(sprintf('     - name: "%s"', n), '       formula: "condition + age"', "       permutations: 19"))), which(cfg == "beta_models:"))
  named <- function(n) c(sprintf("data/distance/ADONIS_models/test/adonis2–PhILR–%s.txt", n), sprintf("data/distance/ORDINATION/test/dbrda–PhILR–%s.txt", n))
  read_out <- function(t) readLines(file.path(d, t), warn = FALSE)
  r <- smk_run(d, cfg, shQuote(unlist(lapply(odd, named))))
  logs <- file.path(d, "data", "logs", unlist(lapply(odd, function(n) sprintf(c("ADONIS2–test–PhILR–%s.txt", "ORDINATION–test–dbrda–PhILR–%s.txt"), n))))
  expect(r$status == 0 && all(vapply(unlist(lapply(odd, named)), function(t) read_out(t)[1] == "# n = 57 (3 dropped: missing age)", NA)) && all(file.exists(logs)),
         paste("model names with a space, brackets, & or an apostrophe:", paste(tail(r$out, 15), collapse = "\n")))
  # an edit of a column of the mapping file runs both again, and only them
  t <- named(odd[1]); r <- smk_run(d, cfg, shQuote(t))
  expect(r$status == 0 && any(grepl("Nothing to be done", r$out, fixed = TRUE)), paste("a second run must do nothing:", paste(tail(r$out, 10), collapse = "\n")))
  before <- lapply(t, read_out); m <- file.path(d, "data", "test.txt"); writeLines(sub("^(S01\t[^\t]*\t)64\t", "\\134\t", readLines(m)), m)
  r <- smk_run(d, cfg, shQuote(t)); after <- lapply(t, read_out)
  expect(r$status == 0 && sum(grepl("^rule |^Job [0-9]+: ", r$out)) == 2 && !identical(before[[1]], after[[1]]) && !identical(before[[2]], after[[2]]),
         paste("a changed age in the mapping file must run both models again:", paste(tail(r$out, 15), collapse = "\n")))
}

# 12. small designs: "all N possible" only when every permutation is used, the p-value floor, and the number actually
#     used when there are more (11 pairs: 999 of the 2047, which vegan's own heading would have printed)
mrow <- read.delim(map, check.names = FALSE)
pair_ids <- function(k) mrow[[1]][mrow$subject_ID %in% sort(unique(mrow$subject_ID))[1:k] & mrow$condition %in% c("A", "B")]
Dfull <- as.matrix(read.table(dist_file, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE))
small <- function(k) { f <- file.path(tmp, sprintf("pairs%d.tsv", k)); ids <- pair_ids(k)
  write.table(Dfull[ids, ids], f, sep = "\t", col.names = NA, quote = FALSE); f }
r <- run_bm("condition", blocks = "subject_ID", dist = small(9), perms = "999")
expect("# permutations: all 511 possible, restricted within blocks of subject_ID" %in% r$out, "9 pairs: all 511 permutations")
expect("# Only 256 distinct groupings of the samples exist, so no permutation p-value can fall below about 1/256." %in% r$out, "9 pairs: floor line missing")
r <- run_bm("condition", dist = small(9), perms = "999")
expect("# permutations: 999, free" %in% r$out && !any(grepl("^# Only ", r$out)), "18 samples, free: 999 permutations, no floor")
o11 <- file.path(tmp, "pairs11_dbrda.txt")
r <- run_script(co, c("-t", "dbrda", "-i", shQuote(small(11)), "-m", shQuote(map), "-f", "condition", "-k", "subject_ID", "-p", "999", "-o", shQuote(o11)))
txt <- readLines(o11, warn = FALSE)
expect(r$status == 0 && "# permutations: 999, restricted within blocks of subject_ID" %in% txt && !any(grepl("2047", txt, fixed = TRUE)),
       "11 pairs: the header must give the 999 permutations used, never the 2047 of the full set")

# 13. (Task 11d) adonis2 formulas: splines and pi need no prefix, C()'s contrasts span what the factor does, strata()
#     sets the blocks (the same p-values as blocks: subject_ID) with a NOTE, and '- 1' is removed with a NOTE
r <- run_bm("condition + ns(probing_depth, 3) + I(2 * pi * age)")
expect(r$status == 0 && all(c("ns(probing_depth, 3)", "I(2 * pi * age)") %in% rownames(table_of(r$out))), "13: ns() and pi inside I()")
r1 <- run_bm("C(condition, contr.sum) + age"); r2 <- run_bm("condition + age")
expect(r1$status == 0 && isTRUE(all.equal(table_of(r1$out)["C(condition, contr.sum)", "SumOfSqs"], table_of(r2$out)["condition", "SumOfSqs"])),
       "13: C(condition, contr.sum) spans what condition does")
r1 <- run_bm("condition + age + strata(subject_ID)", key = "unset", perms = "99"); r2 <- run_bm("condition + age", blocks = "subject_ID", perms = "99")
expect(r1$status == 0 && identical(table_of(r1$out)[, "Pr(>F)"], table_of(r2$out)[, "Pr(>F)"]) &&
       any(grepl("| blocks = subject_ID (from strata(subject_ID) in the formula) |", r1$out, fixed = TRUE)) &&
       any(startsWith(r1$out, "# NOTE: strata(subject_ID) is read as blocks: subject_ID")), "13: strata(subject_ID) is blocks: subject_ID")
r <- run_bm("condition + strata(batch)", blocks = "subject_ID")
expect(r$status != 0 && any(grepl("strata(batch) asks for blocks: batch, but the model's blocks are subject_ID (config key beta_models (model 'main'): blocks); keep one blocks column", r$stderr, fixed = TRUE)),
       "13: strata() and other blocks stop")
r <- run_bm("condition + strata(subject_ID)")   # blocks: none in the model
expect(r$status != 0 && any(grepl("strata(subject_ID) asks for blocks: subject_ID, but the model sets blocks: none (config key beta_models (model 'main'): blocks); keep one", r$stderr, fixed = TRUE)),
       "13: strata() and blocks: none stop")
r <- run_bm("condition + age^2")
expect(r$status == 0 && any(startsWith(r$out, "# WARNING: age^2 in a formula means age")), "13: age^2 gets the WARNING")

# 14. (Task 11d) Condition() in adonis2: a partial db-RDA on the same distances, laid out as adonis2's table with an
#     untested Condition() row; its sums of squares and F equal adonis2's with the conditions entered first, and a
#     condition that varies within the blocks leaves the within-block p-values NA (vegan's test would reject far too often)
D <- as.dist(as.matrix(read.table(dist_file, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)))
fx <- read.delim(map, check.names = FALSE, stringsAsFactors = TRUE); rownames(fx) <- fx[[1]]
r <- run_bm("condition + age + Condition(smoking)", perms = "99"); tb <- table_of(r$out)
ok <- complete.cases(fx$age); Dk <- as.dist(as.matrix(D)[ok, ok])
ad <- adonis2(Dk ~ smoking + condition + age, data = fx[ok, ], by = "margin", permutations = 9)
expect(r$status == 0 && identical(rownames(tb)[1:3], c("Condition(smoking)", "condition", "age")) && tb["Condition(smoking)", "Permutation"] == "none" &&
       is.na(tb["Condition(smoking)", "Pr(>F)"]) && all(!is.na(tb[c("condition", "age"), "Pr(>F)"])) &&
       isTRUE(all.equal(tb[c("condition", "age"), "SumOfSqs"], ad[c("condition", "age"), "SumOfSqs"], tolerance = 1e-8)) &&
       isTRUE(all.equal(tb[c("condition", "age"), "F"], ad[c("condition", "age"), "F"], tolerance = 1e-8)) &&
       any(startsWith(r$out, "# NOTE: Condition(smoking) makes this a partial model, which adonis2 cannot fit")), "14: the partial model's SS and F are adonis2's with smoking first")
# (fix round 1) the same on Euclidean distances whose largest is above 4 (PhILR's and Aitchison's kind), which dbrda
# divides by sqrt(n - 1): every sum of squares of the table (the terms, Residual, Total and the condition's row) is still
# adonis2's, the condition's that of smoking entered first
clr <- t(apply(as.matrix(counts) + 0.5, 2, function(v) log(v) - mean(log(v))))
Ee <- as.matrix(dist(clr)); eu_file <- file.path(tmp, "test_euclid.tsv"); write.table(Ee, eu_file, sep = "\t", col.names = NA, quote = FALSE)
r <- run_bm("condition + age + Condition(smoking)", perms = "9", dist = eu_file); tb <- table_of(r$out)
ids <- as.character(fx[[1]][ok]); De <- as.dist(Ee[ids, ids])
am <- adonis2(De ~ smoking + condition + age, data = fx[ok, ], by = "margin", permutations = 9)
at <- adonis2(De ~ smoking + condition + age, data = fx[ok, ], by = "terms", permutations = 9)
expect(r$status == 0 && max(Ee) > 4 &&
       isTRUE(all.equal(tb[c("condition", "age", "Residual", "Total"), "SumOfSqs"], am[c("condition", "age", "Residual", "Total"), "SumOfSqs"], tolerance = 1e-8)) &&
       isTRUE(all.equal(tb["Condition(smoking)", "SumOfSqs"], at["smoking", "SumOfSqs"], tolerance = 1e-8)) &&
       isTRUE(all.equal(tb[c("Condition(smoking)", "condition", "age"), "R2"], c(at["smoking", "R2"], am[c("condition", "age"), "R2"]), tolerance = 1e-8)) &&
       isTRUE(all.equal(tb[c("condition", "age"), "F"], am[c("condition", "age"), "F"], tolerance = 1e-8)),
       "14: Euclidean distances above 4 (dbrda divides them by sqrt(n - 1)): the partial table's sums of squares are still adonis2's")
r <- run_bm("condition + Condition(probing_depth)", blocks = "subject_ID", perms = "19")
expect(r$status == 0 && is.na(p_of(r, "condition")) && any(startsWith(r$out, "# WARNING: the within-block p-values are NA: Condition(probing_depth) varies within the blocks of subject_ID")),
       "14: a condition that varies within blocks: NA with the WARNING")
r <- run_bm("condition + Condition(probing_depth)", by = "none", blocks = "subject_ID", perms = "19")
expect(r$status == 0 && is.na(p_of(r, "Model")) && any(startsWith(r$out, "# WARNING: the within-block p-values are NA: Condition(probing_depth) varies within the blocks of subject_ID")),
       "14: the same for the overall test, by none")
# a column of Condition() that adds nothing to the others (age, constant within each subject, next to subject_ID) is left out
# of the fit with a NOTE: vegan stops on it by terms
for (by in c("terms", "margin")) {
  r <- run_bm("condition + Condition(subject_ID + age)", by = by, blocks = "subject_ID", perms = "19")
  expect(r$status == 0 && !is.na(p_of(r, "condition")) && any(startsWith(r$out, "# NOTE: age (in Condition(subject_ID + age)) adds nothing")),
         paste("14: Condition(subject_ID + age) by", by, "- the NOTE and a p-value; got:", paste(c(tail(r$stderr, 2), grep("NOTE", r$out, value = TRUE)), collapse = " | ")))
}
r <- run_bm("condition + Condition(subject_ID)", blocks = "subject_ID", perms = "19")
expect(r$status == 0 && !is.na(p_of(r, "condition")) && !any(grepl("WARNING", r$out)), "14: Condition(subject_ID) with blocks of subject_ID: tested within blocks")
r <- run_bm("condition + Condition(probing_depth + subject_ID)", blocks = "subject_ID", perms = "19")
expect(r$status == 0 && !is.na(p_of(r, "condition")) && !any(grepl("WARNING", r$out)), "14: conditions that hold the blocks: no WZ rule, condition tested within blocks")
r <- run_bm("condition + age + Condition(smoking)", blocks = "subject_ID", perms = "19"); tb <- table_of(r$out)
expect(r$status == 0 && !is.na(tb["age", "Pr(>F)"]) && tb["age", "Permutation"] == "whole" && tb["condition", "Permutation"] == "within" &&
       any(grepl("those of the subject-level terms from relabelling whole blocks with smoking in every fit", r$out, fixed = TRUE)),
       "14: a subject-level term next to a subject-level condition: relabelled whole blocks, with the condition in every fit")
r <- run_bm("condition + age + Condition(smoking)", by = "none", perms = "19")
expect(r$status == 0 && any(grepl("Its Model row tests the terms together, given smoking (adonis2 by = \"none\" would test smoking with them)", r$out, fixed = TRUE)),
       "14: by none, the NOTE says what the Model row tests")

# 15. (Task 11d) crosscheck item 18: a covariate tested within blocks that varies mostly between them, next to another
#     term that varies within blocks, has no p-value (NA) when at least half its variance lies between blocks
mb <- fx; mb$between <- as.numeric(factor(mb$subject_ID)) + rep(c(-0.05, 0, 0.05), length.out = nrow(mb))
mb_map <- file.path(tmp, "mostly_between.txt"); write.table(mb, mb_map, sep = "\t", quote = FALSE, row.names = FALSE)
r <- run_bm("condition + between", blocks = "subject_ID", perms = "19", mapping = mb_map)
expect(r$status == 0 && is.na(p_of(r, "between")) && !is.na(p_of(r, "condition")) &&
       any(grepl("^# WARNING: between has no p-value \\(NA\\): an estimated (99|100)% of its variance after condition lies between the blocks of subject_ID", r$out)),
       "15: a covariate with almost all its variance between blocks: NA with the WARNING")
r <- run_bm("between + condition", by = "terms", blocks = "subject_ID", perms = "19", mapping = mb_map)
expect(r$status == 0 && is.na(p_of(r, "between")) && !is.na(p_of(r, "condition")), "15: written first, by terms: NA too (vegan divides by the full model's residual)")
r <- run_bm("condition + between + Condition(subject_ID)", blocks = "subject_ID", perms = "19", mapping = mb_map)
expect(r$status == 0 && !is.na(p_of(r, "between")) && !any(grepl("has no p-value", r$out)), "15: Condition(subject_ID) holds the blocks: no NA")
s15 <- as.integer(factor(mb$subject_ID)); mb$x4 <- (s15 %% 5) * 0.7 + rep(c(-1.1, 0.2, 0.9), length.out = nrow(mb))   # 40% of its variance between subjects
write.table(mb, mb_map, sep = "\t", quote = FALSE, row.names = FALSE)
r <- run_bm("condition + x4", blocks = "subject_ID", perms = "19", mapping = mb_map)
expect(r$status == 0 && !is.na(p_of(r, "x4")) && any(startsWith(r$out, "# NOTE: x4 varies between the blocks of subject_ID as well as within them (an estimated 40% of its variance after condition lies between blocks)")),
       "15: a share from 0.3 to 0.5: the p-value with a NOTE")
# (revision 2) shares are taken after the Condition() columns: z7, constant within subjects, holds the part of x6 that
# lies between them, so x6 is NA without Condition(z7) and tested with it; a factor's verdict is the same for its codings;
# a formula with nothing to test stops
mb$z7 <- s15 %% 7; mb$x6 <- mb$z7 + rep(c(-1.2, 0, 1.2), length.out = nrow(mb)) * c(1, 0.6)[s15 %% 2 + 1]   # 79% of x6 between subjects
lv <- c("a", "b", "c"); sg <- seq(2, nrow(mb), by = 6); mb$g <- lv[s15 %% 3 + 1]; mb$g[sg] <- lv[(s15[sg] + 1) %% 3 + 1]   # 60% taken together after condition
write.table(mb, mb_map, sep = "\t", quote = FALSE, row.names = FALSE)
r1 <- run_bm("condition + x6", blocks = "subject_ID", perms = "19", mapping = mb_map); r2 <- run_bm("condition + x6 + Condition(z7)", blocks = "subject_ID", perms = "19", mapping = mb_map)
expect(r1$status == 0 && is.na(p_of(r1, "x6")) && r2$status == 0 && !is.na(p_of(r2, "x6")) && !any(grepl("x6 has no p-value|x6 varies between", r2$out)),
       "15: Condition(z7) holds the part of x6 between subjects: x6 is NA without it and tested with it")
r1 <- run_bm("condition + g", blocks = "subject_ID", perms = "19", mapping = mb_map); r2 <- run_bm("condition + C(g, contr.sum)", blocks = "subject_ID", perms = "19", mapping = mb_map)
expect(r1$status == 0 && r2$status == 0 && is.na(p_of(r1, "g")) && is.na(p_of(r2, "C(g, contr.sum)")) &&
       any(grepl("^# WARNING: g has no p-value \\(NA\\): an estimated 60% of the variance of its 2 columns taken together after condition", r1$out)) &&
       any(grepl("^# WARNING: C\\(g, contr.sum\\) has no p-value \\(NA\\): an estimated 60% of the variance of its 2 columns taken together after condition", r2$out)),
       "15: a factor of 2 columns: the same share and verdict under contr.treatment and contr.sum")
# (fix round 1, finding 5) by onedf each row is a column, with a verdict of its own: k6's level L6 is held by 3 whole
# subjects and by 1 sample of a 4th (so 11c's check of levels held only by blocks with no other level, which would make
# all of k6 NA, does not apply); k6 taken together is not between subjects (no line by margin), but its column k6L6,
# given condition and the columns before it, mostly is: that row alone is NA, the other columns of k6 keep their p-values
mb$k6 <- ifelse((s15 %% 5 == 0 & s15 != 20) | (s15 == 20 & mb$visit == 1), "L6", paste0("L", (s15 + mb$visit) %% 5 + 1))
write.table(mb, mb_map, sep = "\t", quote = FALSE, row.names = FALSE)
r1 <- run_bm("condition + k6", blocks = "subject_ID", perms = "19", mapping = mb_map); r2 <- run_bm("condition + k6", by = "onedf", blocks = "subject_ID", perms = "19", mapping = mb_map)
expect(r1$status == 0 && !is.na(p_of(r1, "k6")) && !any(grepl("k6 has no p-value|k6 varies between", r1$out)) && r2$status == 0 && is.na(p_of(r2, "k6L6")) &&
       all(!is.na(vapply(paste0("k6L", 2:5), p_of, 0, r = r2))) && !is.na(p_of(r2, "conditionB")) &&
       sum(grepl("^# WARNING: k6L6 \\(a column of k6\\) has no p-value \\(NA\\): an estimated [0-9]+% of its variance after condition, k6L2, k6L3, k6L4 and k6L5 lies between the blocks of subject_ID", r2$out)) == 1,
       "15: by onedf, the column k6L6 alone is NA, with the WARNING; k6 by margin and its other columns keep their p-values")
r <- run_bm("1")
expect(r$status != 0 && length(r$out) == 0 && any(grepl("The formula '1' has no terms to test, e.g. condition + age (config key beta_models (model 'main'): formula)", r$stderr, fixed = TRUE)),
       "15: '1' has no terms to test")

# by single columns, a variable with two groups keeps its column's name (smokingyes) next to Condition() too: under the name of the variable, the
# relabelling of whole blocks did not find it and the script stopped
for (k in c("", "subject_ID")) {
  r <- run_bm("smoking + condition + Condition(age)", by = "onedf", blocks = k, perms = "19"); tb <- if (length(r$out)) table_of(r$out)
  ad <- adonis2(Dk ~ age + smoking + condition, data = fx[ok, ], by = "onedf", permutations = 9); rows <- c("smokingyes", "conditionB", "conditionC")
  expect(r$status == 0 && identical(rownames(tb)[1:4], c("Condition(age)", rows)) && !is.na(tb["smokingyes", "Pr(>F)"]) &&
         tb["smokingyes", "Permutation"] == (if (nzchar(k)) "whole" else "free") && isTRUE(all.equal(tb[rows, "F"], ad[rows, "F"], tolerance = 1e-8)),
         paste("14: by onedf next to Condition(age), blocks '", k, "': the rows ", paste(rownames(tb), collapse = ", "), paste(tail(r$stderr, 3), collapse = " ")))
}

# 16. (Task 11d) constrained ordinations: Condition() is vegan's own partial model (the same sums of squares as vegan's
#     fit of the formula), and for cca the WZ rule makes the within-block p-values NA
pv16 <- function(lines, row) { f <- fields(lines, row); suppressWarnings(as.numeric(f[length(f) - 1])) }   # pv(), which section 10's loop variable masks
r <- co_run("condition + age + Condition(smoking)", file.path(tmp, "dbrda_cond.txt"), perms = "19"); txt <- readLines(file.path(tmp, "dbrda_cond.txt"), warn = FALSE)
vf <- anova(dbrda(Dk ~ condition + age + Condition(smoking), data = fx[ok, ]), by = "margin", permutations = 9)
expect(r$status == 0 && any(grepl("# model: D ~ condition + age + Condition(smoking) | method = dbrda", txt, fixed = TRUE)) &&
       isTRUE(all.equal(as.numeric(fields(sec("## anova by margin"), "condition")[3]), vf["condition", "SumOfSqs"], tolerance = 1e-6)), "16: dbrda with Condition(): vegan's sums of squares")
fa <- fields(sec("## anova by margin"), "age")
expect(!is.na(pv16(sec("## anova by margin"), "age")) && fa[length(fa)] == "whole", "16: dbrda: age next to Condition(smoking) is relabelled in whole blocks, with a p-value")
r <- run_script(co, c("-t", "cca", "-i", shQuote(tsv), "-m", shQuote(map), paste0("--formula=", shQuote("condition + probing_depth + Condition(visit)")), "-k", "subject_ID", "-p", "19",
                      "-o", shQuote(file.path(tmp, "cca_wz.txt")), "-s", shQuote(file.path(tmp, "cca_wz.svg"))))
txt <- readLines(file.path(tmp, "cca_wz.txt"), warn = FALSE)
expect(r$status == 0 && is.na(pv16(sec("## anova by margin"), "probing_depth")) && any(startsWith(txt, "# WARNING: the within-block p-values are NA: Condition(visit) varies within the blocks")),
       "16: cca with a condition that varies within blocks: NA with the WARNING")
svg <- file.path(tmp, "dbrda_two.svg")
r <- run_script(co, c("-t", "dbrda", "-i", shQuote(dist_file), "-m", shQuote(map), paste0("--formula=", shQuote("smoking + age + Condition(condition)")), "-p", "19", "-o", shQuote(file.path(tmp, "dbrda_two.txt")), "-s", shQuote(svg)))
txt <- readLines(file.path(tmp, "dbrda_two.txt"), warn = FALSE); red <- grep("fill: #B22222", readLines(svg, warn = FALSE), value = TRUE)
expect(r$status == 0 && setequal(gsub("<[^>]*>", "", red), c("smokingyes", "age")) && any(startsWith(txt, "smoking ")),
       paste("16: next to Condition(), the arrow of a variable with two groups names the group it points to, and the table the variable:", paste(red, collapse = " ")))
r <- co_run("1", file.path(tmp, "dbrda_one.txt"))
expect(r$status != 0 && !file.exists(file.path(tmp, "dbrda_one.txt")) && any(grepl("The formula '1' has no terms to test, e.g. condition + age (config key", r$stderr, fixed = TRUE)),
       "16: '1' has no terms to test")

# 17. (Task 11d, fix round 4) a comparison in brackets: R writes the label of (age > 50) without them, as age > 50, which
#     adonis2 (it rebuilds its formula from the labels) and the scripts' joins of labels then read as a comparison of
#     everything around it. The scripts give vegan I((age > 50)) and print the label as R writes it; the sums of squares
#     are those of I(age > 50), by every 'by', with blocks, and for dbrda (whose output equals 0671b00's)
for (by in c("terms", "margin", "onedf", "none")) {
  r <- run_bm("(age > 50) + condition", by = by, perms = "9"); tb <- table_of(r$out)
  ad <- adonis2(Dk ~ I(age > 50) + condition, data = fx[ok, ], by = if (by == "none") NULL else by, permutations = 9)
  expect(r$status == 0 && identical(rownames(tb), sub("I(age > 50)", "age > 50", rownames(ad), fixed = TRUE)) &&
         isTRUE(all.equal(tb$SumOfSqs, ad$SumOfSqs, tolerance = 1e-8)) && isTRUE(all.equal(tb$F, ad$F, tolerance = 1e-8)),
         paste("17: (age > 50) + condition by", by, "runs, with the rows, sums of squares and F of I(age > 50) + condition"))
}
r <- run_bm("(age > 50) * condition", by = "terms", blocks = "subject_ID", perms = "19"); tb <- table_of(r$out)
at <- adonis2(Dk ~ I(age > 50) * condition, data = fx[ok, ], by = "terms", permutations = 9)
expect(r$status == 0 && identical(rownames(tb)[1:3], c("age > 50", "condition", "age > 50:condition")) &&
       isTRUE(all.equal(tb$SumOfSqs, at$SumOfSqs, tolerance = 1e-8)) && is.na(p_of(r, "age > 50")) && tb["age > 50:condition", "Permutation"] == "within" &&
       any(startsWith(r$out, "# WARNING: age > 50 has no p-value (NA): relabelling age among the blocks of subject_ID would also scramble age > 50:condition")),
       "17: (age > 50) * condition with blocks: the interaction is tested within blocks, and the subject-level main effect is NA with the WARNING")
r <- co_run("(age > 50) * condition", file.path(tmp, "dbrda_loose.txt")); txt <- readLines(file.path(tmp, "dbrda_loose.txt"), warn = FALSE)
vt <- anova(dbrda(Dk ~ I(age > 50) * condition, data = fx[ok, ]), by = "terms", permutations = 9)
ss_of <- function(lines, row) { f <- fields(lines, row); as.numeric(f[length(f) - 3]) }   # Df, SumOfSqs, F, Pr(>F), Permutation
expect(r$status == 0 && isTRUE(all.equal(sapply(c("age > 50", "condition", "age > 50:condition"), ss_of, lines = sec("## anova by terms")),
                                         vt[c("I(age > 50)", "condition", "I(age > 50):condition"), "SumOfSqs"], tolerance = 1e-6, check.attributes = FALSE)) &&
       !is.na(pv16(sec("## anova by margin"), "age > 50:condition")),
       "17: dbrda, (age > 50) * condition: the rows by terms as R writes them, with vegan's sums of squares of I(age > 50) * condition")

# 18. (Task 11d, fix round 4) item 19: by none with blocks, the overall test of a model whose columns hold a part that is
#     constant within every block, although no term is (condition + condition:smoking), tests only the part that varies
#     within blocks: the NOTE names that part's subject-level variables (smoking, not condition); nothing when the model
#     has no such part (probing_depth + probing_depth:age) or the conditions hold it (Condition(age)). adonis2 and dbrda
i19 <- paste("# NOTE: the overall test, with permutations within blocks of subject_ID, tests only the part of the model that varies within blocks, given its",
             "subject-level part (smoking): permutations within blocks never move a subject-level part.")
for (f in c("condition + condition:smoking", "probing_depth + probing_depth:age", "condition + age:condition + Condition(age)")) {
  ra <- run_bm(f, by = "none", blocks = "subject_ID", perms = "19")
  rc <- co_run(f, file.path(tmp, "dbrda_i19.txt")); tc <- readLines(file.path(tmp, "dbrda_i19.txt"), warn = FALSE)
  want <- if (f == "condition + condition:smoking") i19 else character()
  expect(ra$status == 0 && rc$status == 0 && identical(grep("^# NOTE: the overall test", ra$out, value = TRUE), want) &&
         identical(grep("^# NOTE: the overall test", tc, value = TRUE), want), paste("18: item 19, the overall test's NOTE for", f, "(adonis2 by none and dbrda)"))
}

# 19. (Task 11d, fix round 4) by margin, a partial model keeps adonis2's rows: condition * age + Condition(smoking) tests
#     only condition:age (vegan's anova of the partial fit by margin would add condition and age, tested given their own
#     interaction), with adonis2's sum of squares and F for smoking + condition * age by margin
r <- run_bm("condition * age + Condition(smoking)", perms = "9"); tb <- table_of(r$out)
am <- adonis2(Dk ~ smoking + condition * age, data = fx[ok, ], by = "margin", permutations = 9)
expect(r$status == 0 && identical(rownames(tb), c("Condition(smoking)", "condition:age", "Residual", "Total")) &&
       isTRUE(all.equal(unlist(tb["condition:age", c("SumOfSqs", "F")]), unlist(am["condition:age", c("SumOfSqs", "F")]), tolerance = 1e-8, check.attributes = FALSE)),
       "19: condition * age + Condition(smoking) by margin: only condition:age, with adonis2's sum of squares and F")

unlink(tmp, recursive = TRUE)
