# The older targets (alpha, beta, breakdown, paired_alpha, paired_beta): what some of their scripts write, and what they say
# when the mapping file has no column of colors. How the scripts read sample IDs is in test_reading.R, and what is made again
# after an edit of the mapping file in test_mapping_file.R.
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))
tmp <- tempfile("older"); dir.create(tmp)
path <- function(...) file.path(tmp, paste0(...))
run <- function(name, args, must_work = TRUE) {
  r <- run_script(file.path(root, "workflow", "scripts", name), shQuote(args))
  if (must_work) expect(r$status == 0, paste(name, "failed:", paste(tail(r$stderr, 15), collapse = " ")))
  r
}
lines_of <- function(f) readLines(f, warn = FALSE)
has <- function(l, text) any(grepl(text, l, fixed = TRUE))

# 8 subjects with a sample in each of the groups A, B and C
ids <- sprintf("S%02d", 1:24)
map <- data.frame(`#SampleID` = ids, condition = rep(c("A", "B", "C"), each = 8), subject = rep(paste0("p", 1:8), 3),
                  condition_color = rep(c("#1B9E77", "#D95F02", "#7570B3"), each = 8), check.names = FALSE)
write_map <- function(m, name) write.table(m, path(name, ".txt"), sep = "\t", quote = FALSE, row.names = FALSE)
write_map(map, "map"); write_map(map[-4], "no_color")

# ---- 1. friedman.R: the result of the Friedman test is in the file, whatever it is ---------------------------------------
# AB, AC, BC: the distances between a subject's own samples; all other distances are 0.5. An NA is a pair without a distance
distances <- function(name, AB, AC, BC) {
  m <- matrix(0.5, 24, 24, dimnames = list(ids, ids)); diag(m) <- 0
  for (p in list(list(1:8, 9:16, AB), list(1:8, 17:24, AC), list(9:16, 17:24, BC))) { m[cbind(p[[1]], p[[2]])] <- p[[3]]; m[cbind(p[[2]], p[[1]])] <- p[[3]] }
  write.table(m, path(name, ".tsv"), sep = "\t", quote = FALSE, col.names = NA)
}
friedman <- function(name, map = "map", subject = "subject") {
  r <- run("friedman.R", c("-i", path(name, ".tsv"), "-m", path(map, ".txt"), "-c", "condition", "-s", subject, "-o", path(name, "_friedman.txt")))
  structure(lines_of(path(name, "_friedman.txt")), log = r$stdout)
}
u <- (1:8) / 100; v <- c(1, -1) / 100         # u rises over the subjects; v changes its sign from one subject to the next
result <- function(...) { h <- stats::friedman.test(cbind(...)); trimws(tail(utils::capture.output(print(h)), 2)[1]) }   # Friedman chi-squared = 16, df = 2, p-value = 0.0003355
distances("differ", 0.1 + u, 0.3 + u, 0.6 + u); l <- friedman("differ")
table_at <- which(startsWith(l, "Category.1\t"))
expect(has(l, result(1:8, 11:18, 21:28)), paste("1: the Friedman result must be in the file:", paste(l, collapse = " | ")))
expect(all(vapply(c("^.*B\\+A +0\\.145 ", "^.*C\\+A +0\\.345 ", "^.*C\\+B +0\\.645 "), function(p) any(grepl(p, l[seq_len(table_at - 1)])), TRUE)), paste("1: and the medians above the table:", paste(l, collapse = " | ")))
expect(length(table_at) == 1 && length(l) == table_at + 3, "1: the table of Dunn's test still follows, with one line for each pair of comparisons")
long <- c(A = "healthy_periodontium", B = "periodontitis_stage_III_grade_B", C = "periodontitis_stage_III_grade_C"); write_map(replace(map, "condition", long[map$condition]), "long")
expect(any(grepl(paste0("^[0-9]+ ", long["C"], "\\+", long["B"], " +0\\.645 "), friedman("differ", "long"))), "1: long names of groups must be whole in the lines of the medians too")
# Dunn's p-values are two-sided: P is 2 * pnorm(-|Z|) of its own row. P.adjusted is the Benjamini-Hochberg adjustment of P, as from
# p.adjust(). dunn.test()'s own one lacks the last step, the running minimum: there, two pairs with the same P can have different values
dunn_rows <- function(l) utils::read.delim(text = l[which(startsWith(l, "Category.1\t")):length(l)])
two_sided <- function(l) { d <- dunn_rows(l); isTRUE(all.equal(d$P, 2 * pnorm(-abs(d$Z)))) && isTRUE(all.equal(d$P.adjusted, p.adjust(d$P, "BH"))) }
last_step <- function(l) { P <- sort(dunn_rows(l)$P); any(P * length(P) / seq_along(P) > p.adjust(P, "BH") + 1e-6) }   # TRUE when this step changes a value of the table
expect(two_sided(l), paste("1: Dunn's P must be two-sided, and P.adjusted its adjustment:", paste(l[-seq_len(table_at - 1)], collapse = " | ")))
distances("steps", 0.3 + u, 0.28 + u, 0.26 + u); l <- friedman("steps")
expect(two_sided(l) && last_step(l), paste("1: Dunn's P.adjusted must have the last step of the Benjamini-Hochberg adjustment:", paste(l, collapse = " | ")))
distances("alike", 0.3 + v, 0.3 - v, 0.3 + rep(c(0, 0, 0.02, -0.02), 2)); l <- friedman("alike")
expect(has(l, "p-value is larger than 0.05") && has(l, result(v + 0, -v, rep(c(0, 0, 0.02, -0.02), 2))) && sum(startsWith(l, "Category.1\t")) == 1 && two_sided(l), paste("1: no difference:", paste(l, collapse = " | ")))
# two comparisons only: no table of Dunn's test
distances("two_differ", 0.1 + u, 0.3 + u, NA); l <- friedman("two_differ")
expect(has(l, "Only 2 categories are available") && has(l, result(1:8, 11:18)) && any(grepl("^.*C\\+A +0\\.345 ", l)), paste("1: two comparisons that differ:", paste(l, collapse = " | ")))
distances("two_alike", 0.3 + v, 0.3 - v, NA); l <- friedman("two_alike")
expect(has(l, "Only 2 categories are available") && has(l, result(v + 0, -v)), paste("1: two comparisons that do not differ:", paste(l, collapse = " | ")))
# nothing to test: the file says why, with the medians when there are distances within a subject, and the job ends well. With three
# or more comparisons the table of Dunn's test follows, and the first line says that it may not be correct
dunn_follows <- function(l, comparisons) sum(grepl("^[A-C]\\+[A-C]\t", l)) == choose(comparisons, 2) && two_sided(l) && has(l[1], "Dunn's test below may not be correct")
no_test <- function(name, m, why, medians) {  # m: the mapping file; the distances are those of "differ"
  d <- read.delim(path("differ.tsv"), row.names = 1); write.table(d[m[[1]], m[[1]]], path(name, ".tsv"), sep = "\t", quote = FALSE, col.names = NA)
  write_map(m, name); l <- friedman(name, name)
  expect(if (length(medians) > 2) dunn_follows(l, length(medians)) else !has(l, "Dunn") && !has(l, "Category.1"), paste0("1: ", name, " - the table of Dunn's test must follow with three comparisons only: ", paste(l, collapse = " | ")))
  expect(has(l[1], why) && !has(l, "chi-squared") && sum(grepl("^ *[1-9]+ ", l)) == length(medians) &&
         all(vapply(names(medians), function(k) any(grepl(paste0("^[ 1-3]+", k, " +", medians[[k]], " "), l)), NA)), paste0("1: ", name, " must say '", why, "': ", paste(l, collapse = " | ")))
}
no_test("two_groups", map[1:16, ], "Only 1 comparison is available (B+A).", c("B\\+A" = "0\\.145"))      # before and after, one sample of each subject
no_test("one_sample", replace(map, "subject", paste0("q", 1:24)), "No subject has 2 samples", NULL)
half <- c(1:2, 9:10, 3:4, 19:20, 13:14, 21:22)      # p1, p2: A and B; p3, p4: A and C; p5, p6: B and C; p7 in all three groups
no_test("none_complete", map[half, ], "No subject has a distance in each of the 3 comparisons.", c("B\\+A" = "0\\.115", "C\\+A" = "0\\.335", "C\\+B" = "0\\.655"))
no_test("one_complete", map[c(half, 7, 15, 23), ], "Only 1 subject has a distance in each of the 3 comparisons.", c("B\\+A" = "0\\.12", "C\\+A" = "0\\.34", "C\\+B" = "0\\.66"))
# several samples of a subject in a group: the subject has several distances in a comparison. Friedman's test takes their median, and
# the subjects that have all comparisons. The right medians are made here, with tapply(), and the right result with result()
apart <- c("A+A" = 0.1, "B+A" = 0.3, "B+B" = 0.4, "C+A" = 0.5, "C+B" = 0.7); alike <- replace(apart, 1:5, 0.3)
several <- function(name, groups, start = apart, spread = 0.1) {   # groups: the groups of the samples of each subject. The distances of a comparison go from start to start + spread
  m <- data.frame(`#SampleID` = "", condition = unlist(strsplit(groups, "")), subject = rep(paste0("p", seq_along(groups)), nchar(groups)), check.names = FALSE)
  m <- m[order(m$condition), ]; m[[1]] <- sprintf("T%02d", seq_len(nrow(m))); write_map(m, name)
  at <- which(upper.tri(diag(nrow(m))), arr.ind = TRUE); comparison <- paste0(m$condition[at[, 2]], "+", m$condition[at[, 1]])
  value <- round(start[comparison] + runif(nrow(at), 0, spread), 3)
  d <- matrix(0, nrow(m), nrow(m), dimnames = list(m[[1]], m[[1]])); d[at] <- value; write.table(d + t(d), path(name, ".tsv"), sep = "\t", quote = FALSE, col.names = NA)
  own <- m$subject[at[, 1]] == m$subject[at[, 2]]
  list(file = friedman(name, name), medians = tapply(value[own], list(m$subject[at[own, 1]], comparison[own]), median))
}
set.seed(1)
designs <- list(every_subject = rep("AABC", 8), some_subjects = rep(c("AABC", "ABC"), c(3, 5)), one_group_only = c(rep("AABC", 8), "AAA"), two_comparisons = rep("ABB", 8), no_difference = rep("AABC", 8))
complete <- c(every_subject = "8 of the 8 subjects", some_subjects = "3 of the 8 subjects", one_group_only = "8 of the 9 subjects", two_comparisons = "8 of the 8 subjects", no_difference = "8 of the 8 subjects")
for (name in names(designs)) {
  s <- several(name, designs[[name]], if (name == "no_difference") alike else apart); l <- s$file; all <- paste(l, collapse = " | ")
  right <- s$medians[stats::complete.cases(s$medians), ]; n <- ncol(right)
  expect(has(l, result(right)), paste0("1: ", name, " - the test of the medians gives ", result(right), ": ", all))
  expect(has(l[1], "median") && has(l[1], paste("each of the", n, "comparisons")) && has(l[1], complete[[name]]), paste0("1: ", name, " - the first line must say that the medians are used, and that ", complete[[name]], " have all comparisons: ", all))
  expect(sum(grepl("^[A-C]\\+[A-C]\t", l)) == (if (n > 2) choose(n, 2) else 0) && has(l, "p-value is larger than 0.05") == (name == "no_difference"), paste0("1: ", name, " - the rest of the file is as with one sample in each group: ", all))
  expect(has(attr(l, "log"), sprintf("subjects is %d and", nrow(s$medians))) && has(attr(l, "log"), sprintf("sets is %d\"", nrow(right))), paste0("1: ", name, " - the log gives the number of subjects before and after: ", paste(attr(l, "log"), collapse = " | ")))
}
l <- several("only_one", c("AABC", rep("ABC", 4)))$file
expect(has(l[1], "Only 1 subject has a distance in each of the 4 comparisons.") && !has(l, "chi-squared") && dunn_follows(l, 4), paste("1: one subject has all comparisons:", paste(l, collapse = " | ")))
l <- several("few_distances", c("AB", "AC", "BC"))$file
expect(has(l[1], "No subject has a distance in each of the 3 comparisons.") && dunn_follows(l, 3), paste("1: one distance in each comparison:", paste(l, collapse = " | ")))
l <- several("all_equal", rep("ABC", 2), alike, 0)$file     # all distances are equal, so there is nothing to rank: the job ends well
expect(has(l, "p-value is larger than 0.05") && has(l, "p-value = NA") && sum(startsWith(l, "Category.1\t")) == 1, paste("1: all distances are equal:", paste(l, collapse = " | ")))
# Dunn.R (beta) does the same with all distances between the samples, within the groups (A+A) and between them (A+B)
dunn <- function(name, place) {               # place: where each group lies; the rest of a distance is 0.10 to 0.16 in every group
  m <- outer(1:24, 1:24, function(i, j) 0.1 + abs(place[i] - place[j]) + ((i + j) %% 7) / 100); diag(m) <- 0; dimnames(m) <- list(ids, ids)
  write.table(m, path(name, ".tsv"), sep = "\t", quote = FALSE, col.names = NA)
  run("Dunn.R", c("-i", path(name, ".tsv"), "-m", path("map.txt"), "-c", "condition", "-o", path(name, "_dunn.txt")))
  lines_of(path(name, "_dunn.txt"))
}
for (name in c("groups_differ", "groups_alike")) {
  l <- dunn(name, rep(if (name == "groups_differ") c(0, 0.2, 0.6) else c(0, 0, 0), each = 8))
  table_at <- which(startsWith(l, "Category.1\t"))
  expect(has(l, "p-value is larger than 0.05") == (name == "groups_alike"), paste("1: Dunn.R,", name, "- the Kruskal-Wallis test must", if (name == "groups_alike") "not", "find a difference:", paste(l, collapse = " | ")))
  expect(length(table_at) == 1 && length(l) == table_at + choose(6, 2), paste("1: Dunn.R,", name, "- one line for each pair of the six comparisons:", paste(l, collapse = " | ")))
  expect(two_sided(l), paste("1: Dunn.R,", name, "- Dunn's P must be two-sided, and P.adjusted its adjustment:", paste(l[table_at:length(l)], collapse = " | ")))
}
# Dunn's tests need dunn.test 1.3.5: version 1.4.0 mixes up the groups when the rows are not sorted by group
env <- function(f) readLines(file.path(root, "workflow", "envs", f), warn = FALSE)
expect(any(grepl("^ *- r-dunn\\.test *= *1\\.3\\.5( |$)", env("dunn.yaml"))) && any(grepl("/r-dunn.test-1.3.5-", env("dunn.linux-64.pin.txt"), fixed = TRUE)), "1: envs/dunn.yaml and its pin file must have dunn.test 1.3.5")

# ---- 2. paired_alpha: a pair of groups without common subjects is left out, and the pairs after it are compared ----------
# A and C have the subjects p1 to p8, B and D the subjects q1 to q8
m <- data.frame(`#SampleID` = sprintf("S%02d", 1:32), condition = rep(c("A", "B", "C", "D"), each = 8), subject = rep(rep(c("p", "q"), 2), each = 8), check.names = FALSE)
m$subject <- paste0(m$subject, rep(1:8, 4)); write_map(m, "apart")
write.table(data.frame(Samples = m[[1]], Shannon = 2 + sin(1:32)), path("alpha.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
dir.create(path("pairs"))
r <- run("alpha_div_subjectlevel_nonparam.R", c("-i", path("alpha.txt"), "-m", path("apart.txt"), "-g", "condition", "-p", "subject", "-o", path("pairs")))
expect(identical(sort(list.files(path("pairs"))), c("A_C.svg", "B_D.svg")), paste("2: plots of A and C and of B and D; got", paste(list.files(path("pairs")), collapse = ", ")))
for (p in c("A and one in B", "A and one in D", "B and one in C", "C and one in D")) expect(has(r$stdout, paste("No subject has exactly one sample in", p, "so there is no plot")), paste("2: the log must name the pairs without a plot:", p))

# ---- 2b. paired_beta and paired_alpha: a sample without a subject is left out, as if the mapping file had no row for it -----
# S01 and S02 (group A) and S10 (group B) have no subject: an empty cell, a space or NA. The log names them, but not QIIME 2's #q2:types row
away <- c(1, 2, 10); cells <- c(empty = "", space = " ", missing = "NA")
write_map(map[-away, ], "rows_gone")
for (k in names(cells)) write_map(rbind(c("#q2:types", "categorical", cells[[k]], ""), replace(map, "subject", replace(map$subject, away, cells[[k]]))), k)
named <- "Samples without a subject are left out: S01, S02, S10\""
want <- friedman("differ", "rows_gone")
expect(has(want, "chi-squared") && !has(attr(want, "log"), "without a subject"), paste("2b: friedman.R with the rows deleted:", paste(want, collapse = " | ")))
write_map(setNames(map[-away, ], c("#SampleID", "condition", "Patient-ID no", "condition_color")), "named"); got <- friedman("differ", "named", "Patient-ID no")
expect(identical(as.vector(got), as.vector(want)), paste("2b: friedman.R must find a subject column with a space or a hyphen in its name:", paste(got, collapse = " | ")))
# With `Patient ID` and `Patient-ID` in one file, R gives both the same name: the one that subjectID names is taken. As before, it can also be given in R's spelling
both <- data.frame(map[-away, 1:2], `Patient ID` = rev(map$subject[-away]), `Patient-ID` = map$subject[-away], check.names = FALSE); write_map(both, "both"); write_map(both[-3], "one")
for (x in list(c("both", "Patient-ID"), c("one", "Patient.ID"))) {
  got <- friedman("differ", x[1], x[2]); expect(identical(as.vector(got), as.vector(want)), paste0("2b: friedman.R with the subject column ", x[2], ": ", paste(got, collapse = " | ")))
}
for (k in names(cells)) {
  got <- friedman("differ", k)
  expect(identical(as.vector(got), as.vector(want)), paste0("2b: friedman.R, ", k, " - the file must be the one without the rows: ", paste(got, collapse = " | ")))
  expect(has(attr(got, "log"), named), paste0("2b: friedman.R, ", k, " - the log must name the samples: ", paste(attr(got, "log"), collapse = " | ")))
}
# Subjects are text: as numbers, 1.1 and 1.10 would be one subject. Another name for each subject changes no number, and nor does a space behind one
as_numbers <- c("1.1", "1.10", "1.2", "1.20", "1.3", "1.30", "1.4", "1.40")[match(map$subject, paste0("p", 1:8))]
write_map(replace(map, "subject", replace(as_numbers, 1, paste0(as_numbers[1], " "))), "numbers")
plain <- friedman("differ"); got <- friedman("differ", "numbers")
expect(has(plain, "chi-squared") && identical(as.vector(got), as.vector(plain)), paste("2b: friedman.R with the subjects 1.1 and 1.10:", paste(got, collapse = " | ")))
times <- function(name, x) write.table(as.matrix(read.delim(path("differ.tsv"), row.names = 1)) * x, path(name, ".tsv"), sep = "\t", quote = FALSE, col.names = NA)
times("replaced", 0.6); times("rest", 0.4)
write.table(data.frame(Samples = ids, Shannon = 2 + sin(1:24)), path("alpha24.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
subject_level <- list(betapart_subjectlevel.R = c("-i", path("differ.tsv"), "-r", path("replaced.tsv"), "-n", path("rest.tsv"), "-d", "bray", "-c", "condition"),
                      alpha_div_subjectlevel_nonparam.R = c("-i", path("alpha24.txt"), "-g", "condition"))
for (s in names(subject_level)) {
  drawn <- function(m) {                       # the number of subjects and the p-value in the plot of each pair of groups (which group is first follows the rows)
    d <- path(s, "_", m); dir.create(d); r <- run(s, c(subject_level[[s]], "-m", path(m, ".txt"), "-p", "subject", "-o", d))
    f <- list.files(d); words <- vapply(f, function(x) paste(gsub("<[^>]*>", "", grep("n =|P-value", lines_of(file.path(d, x)), value = TRUE)), collapse = " "), "")
    names(words) <- vapply(strsplit(sub(".svg", "", f, fixed = TRUE), "_"), function(g) paste(sort(g), collapse = "_"), "")
    list(plots = words[order(names(words))], log = r$stdout)
  }
  want <- drawn("rows_gone"); if (startsWith(s, "betapart")) drawn_bray <- want$plots
  expect(identical(names(want$plots), c("A_B", "A_C", "B_C")) && all(grepl("^n = ?[67][ .].*P-value", want$plots)), paste0("2b: ", s, " with the rows deleted: 3 plots of 6 or 7 subjects; got ", paste(want$plots, collapse = " | ")))
  for (k in c("empty", "missing")) {
    got <- drawn(k)
    expect(identical(got$plots, want$plots), paste0("2b: ", s, ", ", k, " - the plots must have the numbers of those without the rows: ", paste(got$plots, collapse = " | ")))
    expect(has(got$log, named), paste0("2b: ", s, ", ", k, " - the log must name the samples: ", paste(got$log, collapse = " | ")))
  }
  plain <- drawn("map"); got <- drawn("numbers")
  expect(all(grepl("^n = ?8[ .].*P-value", plain$plots)) && identical(got$plots, plain$plots), paste0("2b: ", s, " with the subjects 1.1 and 1.10: ", paste(got$plots, collapse = " | "), " instead of ", paste(plain$plots, collapse = " | ")))
}

expect(all(grepl("effect size= *1$", drawn_bray)), paste("2b: the plots of betapart_subjectlevel.R must have the effect size, which is 1 when every difference has the same sign:", paste(drawn_bray, collapse = " | ")))

# a subject column that is not in the mapping file, is there twice, or is not given: the message names the config key. A column without a name is not taken for it
nameless <- readLines(path("map.txt")); writeLines(sub("\tsubject\t", "\t\t", nameless, fixed = TRUE), path("nameless.txt"))
write_map(data.frame(map[1:2], `Patient ID` = map$subject, `Patient ID` = map$subject, check.names = FALSE), "twice"); write_map(data.frame(map[1:2], subject = map$subject, subject = map$subject, check.names = FALSE), "double")
subject_level[["friedman.R"]] <- c("-i", path("differ.tsv"), "-c", "condition")
for (s in names(subject_level)) for (x in list(c("map", "Subject"), c("twice", "Patient ID"), c("double", "subject"), c("nameless", ""))) {
  o <- path("no_subject", s, x[1]); if (s != "friedman.R") dir.create(o)
  r <- run(s, c(subject_level[[s]], "-m", path(x[1], ".txt"), if (s == "friedman.R") "-s" else "-p", x[2], "-o", o), must_work = FALSE)
  says <- if (nzchar(x[2])) paste0("Column '", x[2], "' (config key subjectID) is not in the mapping file ", path(x[1], ".txt"), ", or is there more than once. Its columns are: ") else
    paste(if (s == "alpha_div_subjectlevel_nonparam.R") "paired_alpha" else "paired_beta", "needs the subject column: set subjectID in the config to the mapping-file column that names the subject (for example the patient).")
  expect(r$status != 0 && has(r$stderr, says), paste0("2b: ", s, " without the subject column '", x[2], "': ", paste(tail(r$stderr, 4), collapse = " | ")))
}

# a sample without a group (S02) and reference_levels: the pairs of groups are compared as without this sample's row
write_map(map[-2, ], "s02_gone"); write_map(replace(map, "condition", replace(map$condition, 2, NA)), "no_group")
of_b <- lapply(c("s02_gone", "no_group"), function(m) {
  d <- path("ref_", m); dir.create(d)
  run("alpha_div_subjectlevel_nonparam.R", c(subject_level[["alpha_div_subjectlevel_nonparam.R"]], "-m", path(m, ".txt"), "-p", "subject", "-o", d, "--reference_levels=condition=B&"))
  vapply(sort(list.files(d)), function(x) paste(gsub("<[^>]*>", "", grep("n =|P-value|reference", lines_of(file.path(d, x)), value = TRUE)), collapse = " "), "")
})
expect(identical(names(of_b[[1]]), c("A_B.svg", "A_C.svg", "C_B.svg")) && identical(of_b[[2]], of_b[[1]]), paste("2b: a sample without a group must not stop paired_alpha with reference_levels:", paste(names(of_b[[2]]), of_b[[2]], collapse = " | ")))

# ---- 2c. paired_beta: a pair of groups without a common subject has no plot, and the job ends well --------------------------
# In `apart` (part 2), A and C have the subjects p1 to p8, and B and D q1 to q8. `arm` is the same for all samples of a subject, and
# in `once` each sample is of another subject
m <- read.delim(path("apart.txt"), check.names = FALSE); m$arm <- ifelse(startsWith(m$subject, "p"), "drug", "placebo"); m$once <- m[[1]]
m$day <- c(A = "2026-01-05", B = "2026-02-02", C = "2026-03-02", D = "2026-04-06")[m$condition]; m$single <- ifelse(m$condition == "B", m[[1]], m$subject); write_map(m, "apart")
set.seed(2); dis <- matrix(0, 32, 32, dimnames = list(m[[1]], m[[1]])); dis[upper.tri(dis)] <- round(runif(32 * 31 / 2), 3); dis <- dis + t(dis)
part <- list(total = dis, repl = dis * 0.6, norepl = dis * 0.4)
for (k in names(part)) write.table(part[[k]], path("apart_", k, ".tsv"), sep = "\t", quote = FALSE, col.names = NA)
paired_beta <- function(column, subject, map = "apart", must_work = TRUE) {
  d <- path("beta_", map, column, subject); dir.create(d)
  r <- run("betapart_subjectlevel.R", c("-i", path("apart_total.tsv"), "-r", path("apart_repl.tsv"), "-n", path("apart_norepl.tsv"), "-d", "bray", "-m", path(map, ".txt"), "-c", column, "-p", subject, "-o", d), must_work)
  c(r, list(files = list.files(d, full.names = TRUE)))
}
r <- paired_beta("condition", "subject"); pairs <- vapply(strsplit(sub(".svg", "", basename(r$files), fixed = TRUE), "_"), function(g) paste(sort(g), collapse = "_"), "")
expect(setequal(pairs, c("A_C", "B_D")), paste("2c: plots of A and C and of B and D; got", paste(basename(r$files), collapse = ", ")))
for (p in c("A and B|B and A", "A and D|D and A", "B and C|C and B", "C and D|D and C")) expect(sum(grepl(paste0("No subject has samples in both (", p, "), so there is no plot"), r$stdout)) == 1, paste("2c: the log must name the pairs without a plot:", p, paste(r$stdout, collapse = " | ")))
for (p in c("A_C", "B_D")) {
  g <- strsplit(p, "_")[[1]]; own <- dis[cbind(match(paste(g[1], m$subject[m$condition == g[1]]), paste(m$condition, m$subject)), match(paste(g[2], m$subject[m$condition == g[1]]), paste(m$condition, m$subject)))]
  pv <- formatC(stats::wilcox.test(own * 0.6, own * 0.4, paired = TRUE, exact = FALSE)$p.value, format = "e", digits = 5)
  expect(has(gsub("<[^>]*>", "", lines_of(r$files[pairs == p])), paste0("P-value = ", pv)), paste("2c: the plot of", p, "must have the p-value of its 8 subjects,", pv))
}
r <- paired_beta("arm", "subject"); expect(!length(r$files) && any(grepl("No subject has samples in both (drug and placebo|placebo and drug), so there is no plot", r$stdout)), paste("2c: a column that is the same for all samples of a subject:", paste(r$stdout, collapse = " | ")))
r <- paired_beta("condition", "once"); expect(!length(r$files) && has(r$stdout, "No subject has samples in two groups, so there is no plot"), paste("2c: one sample of each subject:", paste(r$stdout, collapse = " | ")))
# in `single`, the subjects of B and D have one sample each, as healthy controls often do: the log names these groups too, by the names that the plots have (`day`)
r <- paired_beta("day", "single"); named <- grep("No subject has samples in both", r$stdout, value = TRUE)
expect(length(r$files) == 1 && length(named) == 5 && all(grepl("both 2026-0[1-4]-0[1-9] and 2026-0[1-4]-0[1-9], so there is no plot", named)), paste("2c: the log must also name the groups whose subjects have one sample each:", paste(r$stdout, collapse = " | ")))
# a sample without a group stops the job, as README says, and the log names it
write_map(replace(m, "condition", replace(m$condition, c(3, 20), c(NA, ""))), "apart_no_group")
r <- paired_beta("condition", "subject", "apart_no_group", must_work = FALSE)
expect(r$status != 0 && has(r$stderr, "Samples without a group (column condition): S03, S20. Delete their rows in the mapping file."), paste("2c: samples without a group:", paste(r$stderr, collapse = " | ")))

# ---- 3. breakdown: the names of the groups may have spaces and symbols --------------------------------------------------
# The groups are in the names of some files, so the commands must have these names in quotes. A dry run prints the commands.
smk <- find_program("FALAPHYL_SNAKEMAKE", "snakemake")
if (!nzchar(smk)) skip("test_older_targets.R part 3", "snakemake", "FALAPHYL_SNAKEMAKE") else {
  d <- path("groups"); dir.create(file.path(d, "data"), recursive = TRUE)
  invisible(file.symlink(file.path(root, "workflow"), file.path(d, "workflow")))
  invisible(file.copy(file.path(root, "data", "falaphyl.yaml"), file.path(d, "data")))
  old <- Sys.getlocale("LC_CTYPE"); if (nzchar(utf8_locale)) Sys.setlocale("LC_CTYPE", utf8_locale)
  draw <- "data/plots/betapart_pairwise/test–bray–condition/Healthy site–Crohn's (mild)"
  id <- "condition+Healthy site"; made <- paste0("data/betapart/test–bray–condition/", c("ingroupdiff/", "permutations/"), id, c("–ingroupdiff.txt", "–permutations.txt"))
  for (f in c(paste0(draw, ".tsv"), paste0("data/tsv/test–condition/tsv/", id, ".tsv"), paste0("data/distance/PerGroupDistCompare/test/Dunns–", c("PhILR", "bray"), "–condition.txt"))) { dir.create(file.path(d, dirname(f)), recursive = TRUE, showWarnings = FALSE); invisible(file.create(file.path(d, f))) }
  out <- suppressWarnings(system(sprintf("cd %s && %s -s workflow/snakefile --configfile data/falaphyl.yaml --config 'distances=[PhILR,bray]' --cores 1 -n -p %s 2>&1", shQuote(d), shQuote(smk), paste(shQuote(c(paste0(draw, ".svg"), made, "data/plots/betaDiv_test/Dunns_heatmap–condition.svg")), collapse = " ")), intern = TRUE))
  words <- function(script) {      # the words of the command as the shell takes it apart
    cmd <- sub("^.*Rscript --vanilla", "printf '%s\\\\n'", sub(" 2?> .*$", "", grep(script, out, fixed = TRUE, value = TRUE)))
    if (length(cmd) == 1) suppressWarnings(system(paste("bash -c", shQuote(cmd), "2>/dev/null"), intern = TRUE)) else character()
  }
  got <- list(words("betapart_pairwise_draw.R"), words("betapart_per_id.R"), words("plot_dunns_heatmap.R"))
  Sys.setlocale("LC_CTYPE", old)
  after <- function(w, opt) w[match(opt, w) + 1]
  expect(identical(after(got[[1]], c("-i", "-o")), paste0(draw, c(".tsv", ".svg"))), paste("3: betapart_pairwise_draw: the file names must be in quotes:", paste(tail(out, 25), collapse = " | ")))
  expect(identical(after(got[[2]], c("-i", "-z", "-o")), c(paste0("data/tsv/test–condition/tsv/", id, ".tsv"), made)), paste("3: ingroup_var: the file names must be in quotes:", paste(tail(out, 25), collapse = " | ")))
  expect(identical(after(got[[3]], "-d"), "PhILR,bray"), paste("3: the heatmap of Dunn's tests takes the distances of the config file:", paste(got[[3]], collapse = " ")))
  expect(sum(grepl(" 2?> 'data/logs/[^']*Healthy site.*(txt|log)' *$", out)) == 2, "3: and so must the names of the logs")
}

# ---- 4. the column with the colors of the groups: without it, a message that says which column and which config keys ------
dir.create(path("permutations"))
for (g in c("A", "B", "C")) write.table(data.frame(x = (1:20) / 40, y = (20:1) / 90, z = (1:20) / 30), path("permutations/condition+", g, "–permutations.txt"), sep = "\t", row.names = FALSE)
size <- c("-x", "8", "-y", "8")
older <- list(                                  # each script with the mapping file m and the group column g
  alpha_plot.R = function(m, g) c("-i", path("alpha.txt"), "-m", m, "-g", g, "-c", paste0(g, "_color"), "-o", path("alpha.svg"), size),
  NMDS.R = function(m, g) c("-i", path("differ.tsv"), "-m", m, "-g", g, "-c", paste0(g, "_color"), "-o", path("nmds.svg"), size),
  PCoA.R = function(m, g) c("-i", path("differ.tsv"), "-m", m, "-g", g, "-c", paste0(g, "_color"), "-o", path("pcoa.svg"), size),
  adonis_anosim_betadisper.R = function(m, g) c("-i", path("differ.tsv"), "-m", m, "-g", g, "-c", "_color", "-t", "adonis", "-o", path("adonis.txt"), size),
  betapart_plot_permutation.R = function(m, g) c("-i", path("permutations/"), "-m", m, "-b", "test", "-c", "_color", "-d", "bray", "-o", path("breakdown.svg"), size))
for (s in names(older)) {
  r <- run(s, older[[s]](path("no_color.txt"), "condition"), must_work = FALSE)
  expect(r$status != 0 && has(r$stderr, paste0("Column 'condition_color' was not found in the mapping file ", path("no_color.txt"), ".")) && has(r$stderr, "config key group") && has(r$stderr, "config key color") && has(r$stderr, "Use only letters, digits, '.' and '_' in these names, begin them with a letter, and do not take one of R's own words, such as repeat or function."),
         paste0("4: ", s, " must name the column, the file and the config keys: ", paste(tail(r$stderr, 4), collapse = " | ")))
}
r <- run("NMDS.R", older$NMDS.R(path("map.txt"), "conditon"), must_work = FALSE)
expect(r$status != 0 && has(r$stderr, "Column 'conditon' was not found"), paste("4: a misspelt group column is named itself:", paste(tail(r$stderr, 4), collapse = " | ")))
write_map(setNames(map, sub("condition", "repeat", names(map))), "own_word"); r <- run("NMDS.R", older$NMDS.R(path("own_word.txt"), "repeat"), must_work = FALSE)   # R changes this name to `repeat.`
expect(r$status != 0 && has(r$stderr, "Column 'repeat' was not found") && has(r$stderr, "R's own words, such as repeat or function."), paste("4: a group column named repeat:", paste(tail(r$stderr, 4), collapse = " | ")))
# ANOSIM of the two parts of breakdown gets no colors
invisible(run("adonis_anosim_betadisper.R", c("-i", path("differ.tsv"), "-m", path("no_color.txt"), "-g", "condition", "-t", "anosim", "-o", path("anosim.txt"))))
expect(file.exists(path("anosim_pairwise.txt")), "4: ANOSIM without -c needs no column of colors")

# ---- 4b. A group without a color, or a sample without a group: no picture, and the message says what to do in the mapping file ----------
pictures <- older; pictures$adonis_anosim_betadisper.R <- function(m, g) c("-i", path("differ.tsv"), "-m", m, "-g", g, "-c", "_color", "-t", "betadisper", "-o", path("colors.txt"), "-b", path("disper_box.svg"), "-p", path("disper_pcoa.svg"), size)
write_map(replace(map, "condition_color", replace(map$condition_color, 9:24, rep(c("", NA, " "), c(6, 2, 8)))), "a_color_only"); write_map(replace(map, "condition_color", replace(map$condition_color, c(3, 20), "")), "two_empty")
for (k in list(c("empty", ""), c("space", " "), c("missing", "NA"))) write_map(replace(map, c("condition", "condition_color"), list(replace(map$condition, c(3, 20), k[2]), if (k[1] == "space") map$condition_color else replace(map$condition_color, c(3, 20), k[2]))), paste0("no_group_", k[1]))
write_map(replace(map, "condition_color", replace(map$condition_color, 17:24, paste0(tolower(map$condition_color[9]), "ff"))), "same_color")   # the same color, written in another way
write_map(replace(map, "condition_color", replace(map$condition_color, 1:5, tolower(map$condition_color[1]))), "two_spellings"); write_map(replace(map, "condition_color", replace(map$condition_color, 1:4, "#E7298A")), "two_colors")
for (s in names(pictures)) {
  r <- run(s, pictures[[s]](path("a_color_only.txt"), "condition"), must_work = FALSE)
  expect(r$status != 0 && has(r$stderr, "The mapping file has no color for these groups (column condition_color): B, C."), paste0("4b: ", s, " with no color for B and C: ", paste(tail(r$stderr, 3), collapse = " | ")))
  r <- run(s, pictures[[s]](path("two_empty.txt"), "condition")); expect(!has(r$stdout, "color"), paste0("4b: ", s, ": a group has the color of its other samples: ", paste(r$stdout, collapse = " | ")))
  r <- run(s, pictures[[s]](path("same_color.txt"), "condition")); expect(has(r$stdout, "The groups B, C have the same color"), paste0("4b: ", s, ": the log says that two groups cannot be told apart: ", paste(r$stdout, collapse = " | ")))
  r <- run(s, pictures[[s]](path("two_spellings.txt"), "condition")); expect(!has(r$stdout, "color"), paste0("4b: ", s, ": a color in two spellings is one color: ", paste(r$stdout, collapse = " | ")))
  r <- run(s, pictures[[s]](path("two_colors.txt"), "condition")); expect(has(r$stdout, "The mapping file has more than one color for the group A: #1B9E77, #E7298A. The plot has #1B9E77"), paste0("4b: ", s, ": half of the samples of A have another color: ", paste(r$stdout, collapse = " | ")))
  for (k in c("empty", "space", if (s != "betapart_plot_permutation.R") "missing")) {   # for the density plot, older versions wrote a file of the empty cells. They stopped before that when they were NA
    nobody <- path("permutations/condition+", c(empty = "", space = " ")[k], "–permutations.txt"); invisible(file.copy(path("permutations/condition+C–permutations.txt"), nobody))
    r <- run(s, pictures[[s]](path("no_group_", k, ".txt"), "condition"), must_work = FALSE); unlink(nobody)
    expect(r$status != 0 && has(r$stderr, "Samples without a group (column condition): S03, S20. Delete their rows in the mapping file."), paste0("4b: ", s, " with samples without a group (", k, "): ", paste(tail(r$stderr, 3), collapse = " | ")))
  }
}

# A mapping file that Excel saved in Windows-1252, with an accent in the name of a group: these scripts make their results, as before
coffee <- replace(map, "condition", sub("^A$", "Caf\u00e9", map$condition)); writeLines(iconv(c(paste(names(coffee), collapse = "\t"), do.call(paste, c(unname(coffee), sep = "\t"))), "UTF-8", "latin1"), path("coffee.txt"), useBytes = TRUE)
invisible(run("alpha_plot.R", pictures$alpha_plot.R(path("coffee.txt"), "condition")))
for (x in c("adonis", "anosim")) invisible(run("adonis_anosim_betadisper.R", c("-i", path("differ.tsv"), "-m", path("coffee.txt"), "-g", "condition", "-c", "_color", "-t", x, "-o", path("coffee_", x, ".txt"))))
# ADONIS and ANOSIM stop too: they would take the empty cells for a group of their own, and go on
for (x in c("adonis", "anosim")) for (k in c("empty", "space", "missing")) {
  r <- run("adonis_anosim_betadisper.R", c("-i", path("differ.tsv"), "-m", path("no_group_", k, ".txt"), "-g", "condition", "-c", "_color", "-t", x, "-o", path("stopped.txt")), must_work = FALSE)
  expect(r$status != 0 && has(r$stderr, "Samples without a group (column condition): S03, S20. Delete their rows in the mapping file.") && !file.exists(path("stopped.txt")), paste0("4b: ", x, " with samples without a group (", k, "): ", paste(tail(r$stderr, 3), collapse = " | ")))
}
# breakdown stops in its first two steps, which take the samples of each group and compare each pair of groups. They made tables of a group without a name from the empty cells, and did not say why they
# stopped at NA. A row of a sample that the table does not have is no reason to stop
write.table(data.frame(`#OTU ID` = paste0("F", 1:6), matrix(1:6, 6, nrow(map), dimnames = list(NULL, map[[1]])), check.names = FALSE), path("first.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
whole <- as.matrix(read.delim(path("differ.tsv"), row.names = 1, check.names = FALSE)); for (x in c("repl", "norepl")) write.table(whole * c(repl = 0.6, norepl = 0.4)[x], path("differ_", x, ".tsv"), sep = "\t", quote = FALSE, col.names = NA)
write_map(rbind(replace(map[1, ], 1:2, c("S97", "C")), map, replace(map[1, ], 1:2, c("S98", "D")), replace(map[1, ], 1:2, c("S99", ""))), "no_group_other")   # the pairs keep the order of the groups in the whole file
steps <- list(separate_bioms.R = list(c("-i", path("first.tsv"), "-g", "condition"), paste0("condition+", c("A", "B", "C"), ".tsv")),
              betapart_pairwise_write.R = list(c("-i", path("differ.tsv"), "-r", path("differ_repl.tsv"), "-n", path("differ_norepl.tsv"), "-d", "bray", "-c", "condition"), paste0(c("C–A", "C–B", "A–B"), ".tsv")))
for (s in names(steps)) for (k in c("empty", "space", "missing", "other")) {
  d <- path(s, "_", k); dir.create(d); r <- run(s, c(steps[[s]][[1]], "-m", path("no_group_", k, ".txt"), "-o", d), must_work = FALSE); made <- list.files(d)
  expect(if (k == "other") r$status == 0 && setequal(made, steps[[s]][[2]]) else r$status != 0 && !length(made) && has(r$stderr, "Samples without a group (column condition): S03, S20. Delete their rows in the mapping file."),
         paste0("4b: ", s, " with samples without a group (", k, "): ", paste(c(made, tail(r$stderr, 3)), collapse = " | ")))
}

# ---- 5. breakdown: a group that was renamed or taken out of the mapping file leaves its permutations in the folder --------
gone <- "condition+Gone–permutations.txt"
invisible(file.copy(path("permutations/condition+C–permutations.txt"), path("permutations/", gone)))
r <- run("betapart_plot_permutation.R", older$betapart_plot_permutation.R(path("map.txt"), "condition"))
l <- lines_of(path("breakdown.svg"))
expect(has(l, ">C</text>") && !has(l, ">Gone</text>"), "5: the plot shows the groups of the mapping file only")
expect(has(r$stdout, "Not drawn, because the mapping file has no such group: Gone"), paste("5: the log names the group that is left out:", paste(r$stdout, collapse = " | ")))
# Groups of the mapping file that are not in the picture, as all their rows begin with # (QIIME 2's #q2:types is one of these), do not come into its legend: ggplot2 3.3.6, which the image has, shows every color that it is given
write_map(rbind(c("#q2:types", "categorical", "categorical", "categorical"), map, c("#S25", "D", "p9", "#000000"), c("#S26", "D", "p9", "#FFFFFF")), "left_out")
r <- run("betapart_plot_permutation.R", older$betapart_plot_permutation.R(path("left_out.txt"), "condition"))
expect(!has(r$stdout, "the group D"), paste("5: the colors of a group that is not drawn do not matter:", paste(r$stdout, collapse = " | ")))

# ---- 6. beta: the Kruskal-Wallis test above the table of Dunn's test -----------------------------------------------------
# Dunn.R compares the distances as numbers (as text, 9 comes after 11), and the result is in the file
write_map(transform(map, condition = rep(c("A", "B"), c(23, 1)), check.names = FALSE), "one_b")    # one sample in B: only A+A and B+A
write_map(transform(map, condition = rep(LETTERS[1:6], each = 4), check.names = FALSE), "six")    # 21 comparisons: R prints only 10 lines of a longer table than 20, unless it is told not to
# The distances within a group are near within[1] and within[2] in turn, those between two groups are near `between`
kruskal <- function(name, within, between, mapping = "map") {
  at <- which(upper.tri(diag(24)), arr.ind = TRUE); g <- utils::read.delim(path(mapping, ".txt"))$condition
  a <- g[at[, 1]]; b <- g[at[, 2]]
  d <- rep(between, nrow(at)); d[a == b] <- rep(within, length.out = sum(a == b)); d <- d + seq_along(d) %% 7 / 100
  m <- matrix(0, 24, 24, dimnames = list(ids, ids)); m[at] <- d; write.table(m + t(m), path(name, ".tsv"), sep = "\t", quote = FALSE, col.names = NA)
  run("Dunn.R", c("-i", path(name, ".tsv"), "-m", path(mapping, ".txt"), "-c", "condition", "-o", path(name, ".txt")))
  l <- lines_of(path(name, ".txt")); all <- paste(l, collapse = " | ")
  test <- stats::kruskal.test(d, paste(a, b)); differ <- test$p.value < 0.05
  above <- l[cumsum(startsWith(l, "Category.1\t")) == 0]; k <- length(unique(paste(a, b)))
  expect(differ == startsWith(name, "near_differ") && has(above, "p-value is larger than 0.05") == (!differ && k > 2), paste("6:", name, "- a warning only when the test finds no difference:", all))
  expect(has(above, trimws(tail(utils::capture.output(print(test)), 2)[1])), paste("6:", name, "- the result of the test must be above the table:", all))
  expect(any(grepl(paste0("^ *[0-9]+ B\\+A +", between), above)) == differ && sum(grepl("^ *[0-9]+ [A-F]\\+[A-F] ", above)) == if (differ) k else 0, paste("6:", name, "- and the medians of all comparisons when it finds a difference:", all))
  expect(length(l) - length(above) == if (k > 2) 1 + choose(k, 2) else 0, paste("6:", name, "- one line for each pair of the comparisons, no table for two comparisons:", all))
  if (k > 2) expect(two_sided(l) && (last_step(l) || name != "near_alike"), paste("6:", name, "- Dunn's P must be two-sided, and P.adjusted its whole Benjamini-Hochberg adjustment:", all))
}
kruskal("near_differ", within = c(9, 10), between = 11)    # as text, 9 is above 11 and 10 below it, so there is no difference
kruskal("near_alike", within = c(9, 11), between = 10)     # as text, 9 and 11 are both above 10, so there is one
long <- c(A = "healthy_periodontium", B = "periodontitis_stage_III_grade_B", C = "periodontitis_stage_III_grade_C"); write_map(replace(map, "condition", long[map$condition]), "long")
invisible(run("Dunn.R", c("-i", path("near_differ.tsv"), "-m", path("long.txt"), "-c", "condition", "-o", path("long_names.txt"))))
expect(any(grepl(paste0("^[0-9]+ ", long["C"], "\\+", long["B"], " +11"), lines_of(path("long_names.txt")))), "6: long names of groups must be whole in the lines of the medians too")
kruskal("near_differ_two", within = c(9, 10), between = 11, mapping = "one_b")
kruskal("near_alike_two", within = c(9, 11), between = 10, mapping = "one_b")
kruskal("near_differ_six", within = c(9, 10), between = 11, mapping = "six")
# The heatmap reads the table only: without the lines above it, the picture is the same
heatmap <- function(k) run("plot_dunns_heatmap.R", c("-i", path(k), "-g", "condition", "-d", "near_differ,near_alike", "-o", path(k, ".svg")))
for (k in c("all", "table")) {
  dir.create(path(k))
  for (name in c("near_differ", "near_alike")) { l <- lines_of(path(name, ".txt")); writeLines(l[k == "all" | cumsum(startsWith(l, "Category.1\t")) > 0], path(k, "/Dunns–", name, "–condition.txt")) }
  heatmap(k)
}
expect(has(lines_of(path("all.svg")), ">near_differ</text>") && identical(lines_of(path("all.svg")), lines_of(path("table.svg"))), "6: the lines above the table must not change the heatmap")
# A double quote in the name of a group: Dunn.R writes the name as it is, so the heatmap must read it so, and draw every comparison
dir.create(path("quote")); for (f in list.files(path("table"))) writeLines(gsub("B", "B 6\"", readLines(path("table/", f)), fixed = TRUE), path("quote/", f))
heatmap("quote")
drawn <- function(k) sum(lengths(regmatches(l <- readLines(path(k, ".svg")), gregexpr("<(text|rect) ", l))))
expect(drawn("quote") == drawn("table"), paste("6: with a double quote in the name of a group, the heatmap must have as many parts as without:", drawn("quote"), "and", drawn("table")))
# The files of another group column whose name ends like this one (pre_condition) belong to another heatmap, and a distance that is no longer in the config file to none
dir.create(path("two")); invisible(file.copy(list.files(path("table"), full.names = TRUE), path("two")))
for (f in list.files(path("table"))) writeLines(gsub("[ABC]([+\t]|$)", "Z\\1", readLines(path("table/", f))), path("two/", sub("–condition", "–pre_condition", f)))
invisible(file.copy(path("table/Dunns–near_alike–condition.txt"), path("two/Dunns–near–condition.txt"))); heatmap("two")
expect(identical(lines_of(path("two.svg")), lines_of(path("table.svg"))), "6: the heatmap of condition must not show the comparisons of pre_condition, nor a distance that is not listed")

# ---- 6b. The pictures: each group has its color of the mapping file, whatever its name ------------------------------------
# dplyr sorts HIV before Healthy (capitals first), ggplot2 the other way round
paint <- c("#FF0000", "#00AA00", "#0000FF"); svg_lines <- function(f, tag) grep(paste0("<", tag), lines_of(f), value = TRUE, fixed = TRUE)
status <- rep(c("Healthy", "HIV", "perio"), c(10, 6, 8)); write_map(cbind(map[1], status = status, status_color = paint[match(status, unique(status))]), "status")
for (s in c("PCoA.R", "NMDS.R")) {
  run(s, older[[s]](path("status.txt"), "status")); l <- svg_lines(path(tolower(sub(".R", "", s, fixed = TRUE)), ".svg"), "circle")
  n <- vapply(paint, function(x) sum(grepl(paste0("fill: ", x), l, fixed = TRUE)), 0)
  expect(identical(unname(n), c(10, 6, 8) + 1), paste0("6b: ", s, ": points and legend in the colors of Healthy (10 samples), HIV (6) and perio (8): ", paste(n, collapse = ", ")))
}
# the two pictures of the dispersion: betadisper() has the groups in the order of sort()
run("adonis_anosim_betadisper.R", c("-i", path("differ.tsv"), "-m", path("status.txt"), "-g", "status", "-c", "_color", "-t", "betadisper", "-o", path("disper.txt"), "-b", path("disper_box.svg"), "-p", path("disper_pcoa.svg"), size))
fills <- function(f) { x <- gsub(" ", "", unlist(regmatches(l <- lines_of(f), gregexpr('fill="rgb\\([^)]*\\)"', l))))
  x <- lapply(regmatches(x, gregexpr("[0-9.]+", x)), function(v) round(as.numeric(v) * 2.55)); unique(Filter(function(h) h %in% paint, vapply(x, function(v) sprintf("#%02X%02X%02X", v[1], v[2], v[3]), ""))) }
expect(identical(fills(path("disper_box.svg")), paint[match(sort(unique(status)), unique(status))]), paste("6b: the boxes of the dispersion have the colors", paste(fills(path("disper_box.svg")), collapse = ", "), "in the order", paste(sort(unique(status)), collapse = ", ")))
# ... and the lowest line of text in the map is the title of its axis, not a leftover of vegan (method = "")
low <- as.numeric(sub('.* y="([0-9.]+)".*', "\\1", grep("<use ", lines_of(path("disper_pcoa.svg")), value = TRUE, fixed = TRUE)))
expect(sum(low == max(low)) > 20, paste("6b: the lowest line of text in the map of the dispersion has", sum(low == max(low)), "letters; the title of the axis has more than 20"))
# breakdown's density picture takes the groups from the names of files, where perio_treated comes before perio. The curves of perio lie left of
# those of perio_treated, and those left of the curves of zero
dir.create(path("density")); three <- c("perio", "perio_treated", "zero"); write_map(cbind(map[1], condition = rep(three, each = 8), condition_color = rep(paint, each = 8)), "density")
for (i in 1:3) write.table(data.frame(x = (1:20) / 40 + i, y = (20:1) / 90 + i, z = (1:20) / 30 + i), path("density/condition+", three[i], "–permutations.txt"), sep = "\t", row.names = FALSE)
run("betapart_plot_permutation.R", c("-i", path("density/"), "-m", path("density.txt"), "-b", "test", "-c", "_color", "-d", "bray", "-o", path("density.svg"), size))
curves <- svg_lines(path("density.svg"), "polyline"); curves <- curves[nchar(curves) > 1000]   # not the grid
tops <- vapply(paint, function(x) mean(vapply(strsplit(sub(".*points='([^']*)'.*", "\\1", curves[grepl(x, curves, fixed = TRUE)]), "[ ,]+"), function(v) { v <- as.numeric(v); v[c(TRUE, FALSE)][which.min(v[c(FALSE, TRUE)])] }, 0)), 0)
expect(length(curves) == 9 && all(diff(tops) > 0), paste("6b: the density picture of breakdown has the curves of perio, perio_treated and zero at", paste(round(tops), collapse = ", ")))
# alpha: groups that are numbers stand in the order of the numbers, and the samples here in another one
stage <- rep(c("10", "9", "20"), c(10, 6, 8)); write_map(cbind(map[1], stage = stage, stage_color = paint[match(stage, unique(stage))]), "stage")
run("alpha_plot.R", older$alpha_plot.R(path("stage.txt"), "stage")); violins <- svg_lines(path("alpha.svg"), "polygon"); texts <- svg_lines(path("alpha.svg"), "text x=")   # not the title of the axis, which is turned
violins <- violins[grepl(paste0("fill: (", paste(paint, collapse = "|"), ")"), violins)]
middle <- vapply(strsplit(sub(".*points='([^']*)'.*", "\\1", violins), "[ ,]+"), function(v) mean(range(as.numeric(v[c(TRUE, FALSE)]))), 0)
below <- as.numeric(sub(".* y='([0-9.]+)'.*", "\\1", texts)); axis <- texts[below == max(below)]   # the names of the groups are the lowest texts
got <- vapply(c("10", "9", "20"), function(g) { at <- as.numeric(sub(".* x='([0-9.]+)'.*", "\\1", grep(paste0(">", g, "</text>"), axis, value = TRUE, fixed = TRUE)))
  sub(".*fill: (#[0-9A-F]{6}).*", "\\1", violins[which.min(abs(middle - at))]) }, "")
expect(identical(unname(got), paint), paste("6b: the violins of the groups 10, 9 and 20 have the colors", paste(got, collapse = ", ")))
# A group with a second color in one cell: the other groups keep theirs
two_colors <- cbind(map[1], status = status, status_color = paint[match(status, unique(status))]); two_colors$status_color[3] <- "#123456"; write_map(two_colors, "two_colors")
run("PCoA.R", older$PCoA.R(path("two_colors.txt"), "status")); l <- svg_lines(path("pcoa.svg"), "circle")
expect(sum(grepl(paint[2], l, fixed = TRUE)) == 7 && sum(grepl(paint[3], l, fixed = TRUE)) == 9, "6b: a wrong color in one group must not move the colors of the others")

# ---- 6c. The p-values in the pictures ------------------------------------------------------------------------------------
# The number is the p-value itself, so "=" stands before it. R gives 0 for one that is too small for a number: then it is not 0.0001, which would be the largest of them
pairs_of <- function(name, n) { set.seed(1); d <- path(name); dir.create(d); write.table(data.frame(`balanced variation in abundance` = runif(n, 0.5, 0.6), `abundance gradients` = runif(n, 0.1, 0.2), check.names = FALSE), file.path(d, "A–B.tsv"), sep = "\t", row.names = FALSE)
  run("betapart_pairwise_draw.R", c("-i", file.path(d, "A–B.tsv"), "-d", "bray", "-m", path("map.txt"), "-c", "condition", "-o", path(name, ".svg"))); paste(svg_lines(path(name, ".svg"), "text"), collapse = " ") }
expect(grepl("p-value =7.6e-06", pairs_of("some_pairs", 18), fixed = TRUE), "6c: the p-value of 18 pairs")
expect(grepl("p-value &lt;1e-300", pairs_of("many_pairs", 2200), fixed = TRUE), "6c: a p-value that R gives as 0")

# paired_beta has as many pairs when its 25 subjects have 9 samples in each group, and paired_alpha with 2200 subjects
m <- data.frame(`#SampleID` = sprintf("S%03d", 1:450), condition = rep(c("A", "B"), each = 225), subject = rep(paste0("p", 1:25), 18), check.names = FALSE); write_map(m, "sites")
set.seed(3); dis <- matrix(0, 450, 450, dimnames = list(m[[1]], m[[1]])); dis[upper.tri(dis)] <- round(runif(450 * 449 / 2, 0.2, 1), 3); dis <- dis + t(dis)
for (k in names(part)) write.table(dis * c(total = 1, repl = 0.6, norepl = 0.4)[[k]], path("sites_", k, ".tsv"), sep = "\t", quote = FALSE, col.names = NA)
m <- data.frame(`#SampleID` = sprintf("S%04d", 1:4400), condition = rep(c("A", "B"), each = 2200), subject = rep(paste0("p", 1:2200), 2), check.names = FALSE); write_map(m, "people")
write.table(data.frame(Samples = m[[1]], Shannon = c(runif(2200, 1, 2), runif(2200, 3, 4))), path("people_alpha.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
for (x in list(c("betapart_subjectlevel.R", "sites", "2025", "-i", path("sites_total.tsv"), "-r", path("sites_repl.tsv"), "-n", path("sites_norepl.tsv"), "-d", "bray", "-c", "condition"), c("betapart_subjectlevel.R", "sites", "2025", "-i", path("sites_total.tsv"), "-r", path("sites_repl.tsv"), "-n", path("sites_norepl.tsv"), "-d", "jaccard", "-c", "condition"),
               c("alpha_div_subjectlevel_nonparam.R", "people", "2200", "-i", path("people_alpha.txt"), "-g", "condition"))) {
  d <- path("many_", x[1]); dir.create(d, showWarnings = FALSE); run(x[1], c(x[-(1:3)], "-m", path(x[2], ".txt"), "-p", "subject", "-o", d)); l <- paste(unlist(lapply(list.files(d, full.names = TRUE), svg_lines, "text")), collapse = " ")
  expect(grepl(paste0("n = ?", x[3]), l) && grepl("P-value &lt; 1e-300", l, fixed = TRUE) && !grepl("0.00000e+00", l, fixed = TRUE), paste("6c:", x[1], "with", x[3], "pairs:", substr(gsub("<[^>]*>", "", l), 1, 300)))
}

# ---- 6d. The tables of ADONIS, ANOSIM and the beta dispersion: a heading for every column --------------------------------
# A spreadsheet put each heading one column too far to the left when the column of the names had none: pairwise_fdr_padj stood above the p-values that are not adjusted
run("adonis_anosim_betadisper.R", older$adonis_anosim_betadisper.R(path("status.txt"), "status")); invisible(run("adonis_anosim_betadisper.R", c("-i", path("differ.tsv"), "-m", path("status.txt"), "-g", "status", "-t", "anosim", "-o", path("anosim.txt"))))
for (f in c("adonis.txt", "adonis.txt_pairwise.txt", "anosim_pairwise.txt", "disper.txt")) {
  l <- strsplit(gsub("\"", "", lines_of(path(f))), "\t"); head <- l[grepl("^(|Df|pairwise_R2?|observed)$", vapply(l, `[`, "", 1))]
  expect(length(head) == (if (f == "disper.txt") 2 else 1) && all(lengths(l) == lengths(l)[1] | f == "disper.txt") && all(vapply(head, `[`, "", 1) == ""), paste("6d:", f, "- the headings:", paste(vapply(head, paste, "", collapse = ", "), collapse = " | ")))
}
l <- read.delim(path("adonis.txt_pairwise.txt"), check.names = FALSE)
expect(identical(names(l), c("", "pairwise_R2", "pairwise_p", "pairwise_fdr_padj")) && identical(l[[1]], c("Healthy_HIV", "Healthy_perio", "HIV_perio")) && max(abs(l$pairwise_fdr_padj - p.adjust(l$pairwise_p, "BH"))) < 1e-6, "6d: the columns of the pairwise table of ADONIS")

unlink(tmp, recursive = TRUE)

# ---- 7. breakdown: the values within a group come from all samples of the group ------------------------------------------
tmp <- tempfile("breakdown"); dir.create(tmp)
set.seed(1); ids <- paste0("S", 1:9); group <- c("A", "B", "A", "A", "C", "B", "A", "A", "A")    # 6 samples in A, 2 in B, 1 in C
counts <- matrix(stats::rnbinom(9 * 20, mu = 5, size = 0.4), 20, dimnames = list(paste0("F", 1:20), ids))   # a third of them are 0
write.table(data.frame(`#OTU ID` = rownames(counts), counts, check.names = FALSE), path("counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write_map(data.frame(`#SampleID` = ids, condition = group, check.names = FALSE), "map")
invisible(run("separate_bioms.R", c("-i", path("counts.tsv"), "-m", path("map.txt"), "-g", "condition", "-o", tmp)))
for (g in c("A", "B", "C")) {
  got <- as.matrix(utils::read.delim(path("condition+", g, ".tsv"), row.names = 1))
  expect(identical(got + 0, t(counts[, group == g, drop = FALSE]) + 0), paste0("7: the table of group ", g, " must have the samples ", paste(ids[group == g], collapse = ", "), "; it has ", paste(rownames(got), collapse = ", ")))
}
# betapart's values for several samples x (Baselga 2017 for bray, 2012 for jaccard): the whole, its balanced (turnover) part and its gradient (nestedness) part
parts <- function(x, dist) {
  if (dist == "jaccard") x <- (x > 0) + 0
  own <- utils::combn(nrow(x), 2, function(k) range(rowSums(x[k, ]) - sum(pmin(x[k[1], ], x[k[2], ]))))    # what two samples do not share: the smaller and the larger amount
  low <- sum(own[1, ]); high <- sum(own[2, ]); shared <- sum(x) - sum(apply(x, 2, max))
  v <- if (dist == "bray") c((low + high) / (2 * shared + low + high), low / (shared + low)) else c((low + high) / (shared + low + high), 2 * low / (shared + 2 * low))
  c(v, v[1] - v[2])
}
for (dist in c("bray", "jaccard")) {
  invisible(run("betapart_per_id.R", c("-i", path("condition+A.tsv"), "-z", path(dist, ".txt"), "-o", path(dist, "_permutations.txt"), "-r", "3", "-p", "5", "-d", dist)))
  l <- grep("Within group values", lines_of(path(dist, ".txt")), value = TRUE); right <- parts(t(counts[, group == "A"]), dist)
  expect(isTRUE(all.equal(as.numeric(regmatches(l, gregexpr("(?<=: )[0-9][0-9.e-]*", l, perl = TRUE))[[1]]), right)), paste("7: the values within group A must come from its six samples:", l, "- right:", paste(right, collapse = ", ")))
}

unlink(tmp, recursive = TRUE)

# ---- 8. network: the numbers of the Zi-Pi plot ---------------------------------------------------------------------------
# Two modules: A with B, C and D, and B with C; E, F and G with each other. One negative link between D and E. "Others", the taxa below the core,
# goes up with A and E, and would be a member of a module and change it. It is the last row of the table.
# Zi = (links within the module - their mean) / their standard deviation, each feature counted once; Pi = 1 - sum((links to a module / all links)^2)
netw <- tempfile("network"); dir.create(netw); at <- function(...) file.path(netw, paste0(...))
links <- list(c("A", "B", 0.8), c("A", "C", 0.7), c("A", "D", 0.9), c("B", "C", 0.65), c("D", "E", -0.7), c("E", "F", 0.8), c("E", "G", 0.7), c("F", "G", 0.75), c("A", "Others", 0.9), c("E", "Others", 0.95), c("B", "G", 0.3))
as_written <- function(x) ifelse(grepl("\"", x, fixed = TRUE), paste0("\"", gsub("\"", "\"\"", x, fixed = TRUE), "\""), x)   # write_tsv() in make_core.R puts such a name in quotes, and fastspar leaves it so
net_tables <- function(ids, name) {   # fastspar's two tables: the correlations, and p-values of 0.001
  m <- matrix(0.01, 8, 8, dimnames = list(c(LETTERS[1:7], "Others"), c(LETTERS[1:7], "Others"))); diag(m) <- 1
  for (l in links) m[l[1], l[2]] <- m[l[2], l[1]] <- as.numeric(l[3])
  dimnames(m) <- rep(list(as_written(c(ids, "Others"))), 2); p <- m; p[] <- 0.001
  for (x in c("corr", "p")) { write.table(data.frame(`#OTU ID` = rownames(m), get(c(corr = "m", p = "p")[[x]]), check.names = FALSE), at(name, "_", x, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE) }
  run_script(file.path(root, "workflow", "scripts", "nodes_edges.R"), c("-i", at(name, "_corr.tsv"), "-p", at(name, "_p.tsv"), "-n", at(name, "_nodes.tsv"), "-e", at(name, "_edges.tsv"), "-a", "0.6", "-b", "0.05"))
}
s3 <- sd(c(3, 2, 2, 1)); want_zi <- c(c(1, 0, 0, -1) / s3, 0, 0, 0); want_pi <- c(0, 0, 0, 1 - 1/4 - 1/4, 1 - 4/9 - 1/9, 0, 0)
for (ids in list(LETTERS[1:7], paste0("D_0__Bacteria;D_5__", LETTERS[1:7]), c("4479944", "100000", "3", "1.10", "1.1", "5", "960"), c("0012", "12", "1.10", "1.1", "g__5\" x", "p__\"Bacteroidetes\"", "TRUE"))) {
  r <- net_tables(ids, "net"); what <- paste0("8: features named like ", ids[1], ":")
  expect(r$status == 0, paste(what, paste(tail(r$stderr, 3), collapse = " | "))); if (r$status != 0) next
  n <- read.delim(at("net_nodes.tsv"), colClasses = c(Id = "character"), na.strings = character()); e <- read.delim(at("net_edges.tsv"), colClasses = c(Source = "character", Target = "character"), na.strings = character()); k <- match(ids, n$Id)
  expect(setequal(n$Id, ids) && nrow(n) == 7 && !"Others" %in% c(e$Source, e$Target), paste(what, "the nodes:", paste(n$Id, collapse = ", ")))
  expect(nrow(e) == 8 && setequal(paste(pmin(match(e$Source, ids), match(e$Target, ids)), pmax(match(e$Source, ids), match(e$Target, ids))), c("1 2", "1 3", "1 4", "2 3", "4 5", "5 6", "5 7", "6 7")), paste(what, nrow(e), "links, each once"))
  expect(length(unique(n$Community[k[1:4]])) == 1 && length(unique(n$Community[k[5:7]])) == 1 && length(unique(n$Community)) == 2, paste(what, "two modules:", paste(n$Community[k], collapse = " ")))
  expect(max(abs(n$Zi[k] - want_zi)) < 1e-9, paste(what, "Zi:", paste(round(n$Zi[k], 4), collapse = " "), "instead of", paste(round(want_zi, 4), collapse = " ")))
  expect(max(abs(n$Pi[k] - want_pi)) < 1e-9, paste(what, "Pi:", paste(round(n$Pi[k], 4), collapse = " "), "instead of", paste(round(want_pi, 4), collapse = " ")))
}
# no link is strong enough: a message that says so, and which config keys to change
r <- run_script(file.path(root, "workflow", "scripts", "nodes_edges.R"), c("-i", at("net_corr.tsv"), "-p", at("net_p.tsv"), "-n", at("no_nodes.tsv"), "-e", at("no_edges.tsv"), "-a", "0.99", "-b", "0.05"))
expect(r$status != 0 && has(r$stderr, "no two features rise and fall together") && has(r$stderr, "sparcc_corr") && has(r$stderr, "sparcc_pvalue"), paste("8: no link:", paste(tail(r$stderr, 4), collapse = " | ")))
# the plot: a feature that is a hub of its module and of the network has one dot and one label, and the title of the axis is whole
write.table(data.frame(Id = c("hub", "module", "connector", "plain"), Pi = c(0.7, 0.1, 0.65, 0.2), Zi = c(2.8, 2.6, 0, -0.4), Community = c(1, 1, 2, 2)), at("zipi.tsv"), sep = "\t", row.names = FALSE)
r <- run_script(file.path(root, "workflow", "scripts", "zipi_graph.R"), c("-i", at("zipi.tsv"), "-o", at("zipi.svg"), "-t", "0.6", "-c", "0.8", "-p", "0.05"))
l <- if (file.exists(at("zipi.svg"))) readLines(at("zipi.svg")) else character()
expect(r$status == 0 && sum(grepl("<circle", l)) == 4 && sum(grepl(">hub<", l)) == 1 && any(grepl("Within module connectivity (Zi)", l, fixed = TRUE)),
       paste("8: the Zi-Pi plot has", sum(grepl("<circle", l)), "dots for 4 features and", sum(grepl(">hub<", l)), "labels of the hub:", paste(tail(r$stderr, 2), collapse = " | ")))
# ... the labels are the last two ranks of a lineage: with whole lineages nothing of the plot can be read. Two features with the same two ranks have the rank above too
ranks <- c("k__Bacteria; p__Firmicutes; c__Bacilli; o__Lactobacillales; f__One; g__Hub; s__one", "k__Bacteria; p__Firmicutes; c__Bacilli; o__Lactobacillales; f__Two; g__Hub; s__one", "k__Bacteria; p__Firmicutes; c__Bacilli; o__Lactobacillales; f__Three; g__Three; s__", "k__Bacteria")
write.table(data.frame(Id = ranks, Pi = c(0.7, 0.1, 0.65, 0.2), Zi = c(2.8, 2.6, 0, -0.4), Community = c(1, 1, 2, 2)), at("ranks.tsv"), sep = "\t", row.names = FALSE)
drawn <- lapply(1:2, function(k) { r <- run_script(file.path(root, "workflow", "scripts", "zipi_graph.R"), c("-i", at("ranks.tsv"), "-o", at("ranks.svg"), "-t", "0.6", "-c", "0.8", "-p", "0.05")); if (r$status) tail(r$stderr, 2) else readLines(at("ranks.svg")) })
words <- sub("^.*<text[^>]*>(.*)</text>.*$", "\\1", grep("<text", drawn[[1]], value = TRUE))
expect(all(c("f__One; g__Hub; s__one", "f__Two; g__Hub; s__one", "f__Three; g__Three") %in% words) && !any(grepl("k__Bacteria", words)), paste("8: the labels of the Zi-Pi plot:", paste(words, collapse = " | ")))
expect(identical(drawn[[1]], drawn[[2]]), "8: the Zi-Pi plot must be the same each time it is drawn")
# ... every feature can have a label, and every name is as the table has it, also when all of them look like numbers
for (odd in list(c("0012", "1.10", "1.1", "g__5\" x; s__y", "TRUE"), c("0012", "12", "1.10", "1.1", "7"))) {
  write.table(data.frame(Id = odd, Pi = c(0.7, 0.66, 0.65, 0.8, 0.9), Zi = 1:5 / 5, Community = 1), at("odd.tsv"), sep = "\t", row.names = FALSE, qmethod = "double")
  r <- run_script(file.path(root, "workflow", "scripts", "zipi_graph.R"), c("-i", at("odd.tsv"), "-o", at("odd.svg"), "-t", "0.6", "-c", "0.8", "-p", "0.05")); l <- if (r$status) character() else gsub("&quot;", "\"", readLines(at("odd.svg")), fixed = TRUE)
  expect(sum(grepl("<circle", l)) == 5 && all(vapply(odd, function(x) sum(grepl(paste0(">", x, "</text>"), l, fixed = TRUE)) == 1, NA)), paste("8: five connectors, and a label for each:", paste(c(tail(r$stderr, 2), sub("^.*<text[^>]*>(.*)</text>.*$", "\\1", grep("<text", l, value = TRUE))), collapse = " | ")))
}
# ... and every dot is at its place: with few links, many features have the same Pi. Moved apart at random, some of these would lie on the other side of the line for connectors
write.table(data.frame(Id = paste0("f", 1:13), Pi = c(rep(0.5, 12), 0), Zi = 1:13 / 13, Community = 1), at("few.tsv"), sep = "\t", row.names = FALSE)
r <- run_script(file.path(root, "workflow", "scripts", "zipi_graph.R"), c("-i", at("few.tsv"), "-o", at("few.svg"), "-t", "0.6", "-c", "0.8", "-p", "0.05")); l <- readLines(at("few.svg"))
x <- sort(as.numeric(sub(".*<circle cx='([0-9.]+)'.*", "\\1", grep("<circle", l, value = TRUE)))); line <- as.numeric(sub(".*<line x1='([0-9.]+)'.*", "\\1", grep("<line .*#FFA500", l, value = TRUE)))
expect(length(x) == 13 && length(line) == 1 && max(abs((x[-1] - x[1]) / (line - x[1]) * 0.62 - 0.5)) < 0.01, paste("8: twelve dots at Pi = 0.5; they are at", paste(round((x[-1] - x[1]) / (line - x[1]) * 0.62, 2), collapse = ", ")))
unlink(netw, recursive = TRUE)
