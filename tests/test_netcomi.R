# Task 9: NetCoMi networks per level of a group column and netCompare between two levels (netcomi.R)
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))

# NetCoMi and its GitHub-only dependencies are installed in their own test library (the shared one has an rbiom
# that breaks mia). run_nc is run_script with that library, when there is one, put first on R_LIBS.
netcomi_lib <- find_lib("FALAPHYL_NETCOMI_LIB", "test-rlib-netcomi")
if (!nzchar(system.file(package = "NetCoMi", lib.loc = c(netcomi_lib, test_lib, .libPaths()))))
  skip_rest("test_netcomi.R (all of it)", "an R library with NetCoMi", "FALAPHYL_NETCOMI_LIB")
run_nc <- function(script, args = character()) run_script(script, args, first_libs = netcomi_lib)

tsv <- file.path(root, "tests", "data", "test.tsv")
map <- file.path(root, "tests", "data", "test.txt")
nc  <- file.path(root, "workflow", "scripts", "netcomi.R")
tmp <- tempfile("netcomi"); dir.create(tmp)
fast <- c("-t", "pearson", "-n", "50", "-p", "0")
base <- function(mapping = map, table = tsv) c("-i", shQuote(table), "-m", shQuote(mapping), "-g", "condition")
read_edges <- function(f) read.delim(f, quote = "", comment.char = "", check.names = FALSE, stringsAsFactors = FALSE)
m0 <- read.delim(map, check.names = FALSE, colClasses = "character")   # S01-S20 A, S21-S40 B, S41-S60 C; subj01-20 in each
write_map <- function(m, name) {
  f <- file.path(tmp, name); write.table(m, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"); f
}
has <- function(lines, s) any(grepl(s, lines, fixed = TRUE))

# The 50 most abundant features (mean relative abundance over all samples with a condition), full IDs
counts <- read.delim(tsv, skip = 1, check.names = FALSE, row.names = 1, quote = "", comment.char = "")
rel <- sweep(as.matrix(counts), 2, colSums(counts), "/")
top50 <- rownames(rel)[order(-rowMeans(rel), rownames(rel))][1:50]

# 1. one edge table per level; nodes are the top 50 features under their full feature IDs
for (lev in c("A", "B", "C")) {
  out <- file.path(tmp, paste0("edges_", lev, ".tsv"))
  r <- run_nc(nc, c(base(), "-a", lev, fast, "-e", shQuote(out)))
  expect(r$status == 0, paste("network of", lev, "failed:", paste(r$stderr, collapse = " ")))
  e <- read_edges(out)
  expect(identical(colnames(e), c("feature1", "feature2", "association", "dissimilarity", "adjacency")),
         paste("edge table columns:", paste(colnames(e), collapse = ", ")))
  expect(nrow(e) > 0, paste("no edges for level", lev))
  expect(all(c(e$feature1, e$feature2) %in% top50), "edges must only use the 50 most abundant features, by full ID")
  expect(all(abs(e$association) > 0 & abs(e$association) <= 1), "associations must be non-zero correlations")
}

# 2. netCompare A vs B: global measures, Jaccard indices (centralities, putative hubs), adjusted Rand index; plot
txt <- file.path(tmp, "A_vs_B.txt"); svg <- file.path(tmp, "A_vs_B.svg")
r <- run_nc(nc, c(base(), "-a", "A", "-b", "B", fast, "-o", shQuote(txt), "-s", shQuote(svg), "-x", "16", "-y", "8"))
expect(r$status == 0, paste("netCompare A vs B failed:", paste(r$stderr, collapse = " ")))
cmp <- readLines(txt, warn = FALSE)
for (s in c("Adjusted Rand index", "Global network properties", "Jaccard index", "condition = A", "condition = B",
            "permutation tests: none", "Putative hubs"))
  expect(has(cmp, s), paste0("netCompare file lacks '", s, "'"))
expect(any(grepl("^putative hubs +[0-9.]+", cmp)), "the Jaccard row for hubs must read 'putative hubs'")
expect(!has(cmp, "hub taxa"), "hubs must not be called 'hub taxa'")
expect(has(cmp, "g__Genus") && !any(grepl("^ *k__Bacteria;.* +[0-9.]+ +[0-9.]+", cmp)),
       "summary tables must use short labels (last taxonomy rank), not full taxonomy strings")
expect(file.exists(svg) && file.size(svg) > 1000, "network plot not written")
expect(has(readLines(svg, warn = FALSE), "putative hub"), "plot legend must name putative hubs")
expect(length(list.files(root, pattern = "^(Rplots\\.pdf|log\\.txt)$")) == 0, "stray Rplots.pdf/log.txt in the repo root")

# 3. permutation tests run when permutations > 0: the global measures get p-values. Without a subject column the
#    header says that the tests treat the samples as independent.
txt_p <- file.path(tmp, "perm.txt")
r <- run_nc(nc, c(base(), "-a", "A", "-b", "B", "-t", "pearson", "-n", "50", "-p", "5",
                  "-o", shQuote(txt_p), "-s", shQuote(file.path(tmp, "perm.svg"))))
expect(r$status == 0, paste("permutation run failed:", paste(r$stderr, collapse = " ")))
perm <- readLines(txt_p, warn = FALSE)
expect(has(perm, "permutation tests: 5 permutations; the smallest possible p-value is 1/6"), "header must state the number of permutations")
expect(has(perm, "treat the samples as independent") && has(perm, "no subject column"),
       "without a subject column the header must state the independence assumption")
expect(any(grepl("abs.diff. +p-value", perm)), "global measures must have permutation p-values")

# 4. a group column that is not in the mapping file stops, naming the column and the config key
bad <- file.path(tmp, "bad.tsv")
r <- run_nc(nc, c("-i", shQuote(tsv), "-m", shQuote(map), "-g", "not_a_col", "-a", "A", fast, "-e", shQuote(bad)))
expect(r$status != 0, "an unknown group column should fail")
expect(any(grepl("not_a_col", r$stderr)) && any(grepl("config key group", r$stderr, fixed = TRUE)),
       "error must name the column and the config key group")
expect(!file.exists(bad), "no output on error")

# a group that is not in the column
r <- run_nc(nc, c(base(), "-a", shQuote("Caf\u00e9"), fast, "-e", shQuote(bad)))
expect(r$status != 0 && has(r$stderr, "is not a value of column 'condition' in the mapping file (config key group).") && !has(r$stderr, "UTF-8"), paste("a group that is not in the column:", paste(r$stderr, collapse = " ")))
# A mapping file from Excel on Windows (Windows-1252) gives what the same file in UTF-8 gives, with a NOTE. In one from Excel for Mac the letters are others:
# a subject column that is not found for this reason must stop the permutation tests, which would not be paired
m <- m0; names(m)[names(m) == "subject_ID"] <- "Num\u00e9ro patient"; m2 <- m; m2$condition[m2$condition == "A"] <- "\u00c9t\u00e9"; names(m2)[names(m2) == "condition"] <- "\u00c9tat"
compared <- function(m, enc, group, a, o = file.path(tmp, paste0(enc, "-out.txt"))) {
  f <- file.path(tmp, paste0(enc, ".txt")); writeLines(iconv(enc2utf8(c(paste(names(m), collapse = "\t"), do.call(paste, c(unname(m), sep = "\t")))), "UTF-8", enc), f, useBytes = TRUE)
  r <- run_nc(nc, c("-i", shQuote(tsv), "-m", shQuote(f), "-g", shQuote(group), "-a", shQuote(a), "-b", "B", "-t", "pearson", "-n", "50", "-p", "5", "-u", shQuote("Num\u00e9ro patient"),
                    "-o", shQuote(o), "-s", shQuote(file.path(tmp, "enc.svg"))))
  c(r, list(text = if (file.exists(o)) readLines(o, warn = FALSE, encoding = "UTF-8")))
}
utf8 <- compared(m2, "UTF-8", "\u00c9tat", "\u00c9t\u00e9"); windows <- compared(m2, "CP1252", "\u00c9tat", "\u00c9t\u00e9"); mac <- compared(m, "MACINTOSH", "condition", "A", bad)
expect(utf8$status == 0 && has(utf8$text, "paired by 'Num\u00e9ro patient'") && !has(utf8$stderr, "NOTE:"), paste("accents in a mapping file in UTF-8:", paste(utf8$stderr, collapse = " ")))
expect(windows$status == 0 && identical(windows$text, utf8$text) && has(windows$stderr, "is not in UTF-8, so it was read as Windows-1252"), paste("a file in Windows-1252 must give the result of the file in UTF-8, with a NOTE:", paste(windows$stderr, collapse = " ")))
expect(mac$status != 0 && has(mac$stderr, "(config key subjectID) is not in the mapping file. The file is not in UTF-8. Save it as UTF-8 in a text editor."), paste("a file from Excel for Mac:", paste(mac$stderr, collapse = " ")))
for (x in list(c("no_such_column", "5"), c("Num\u00e9ro patient", "0"))) {   # only then: a plain name is found in every encoding, and without permutations there is nothing to pair
  r <- run_nc(nc, c(base(file.path(tmp, "MACINTOSH.txt")), "-a", "A", "-b", "B", "-t", "pearson", "-n", "50", "-p", x[2], "-u", shQuote(x[1]), "-o", shQuote(file.path(tmp, "mac-out.txt")), "-s", shQuote(file.path(tmp, "enc.svg"))))
  expect(r$status == 0 && has(r$stderr, "the permutation tests cannot be paired"), paste("a file from Excel for Mac, subject column", x[1], "with", x[2], "permutations:", paste(r$stderr, collapse = " ")))
}

# 5. an unknown method stops, naming the config key
r <- run_nc(nc, c(base(), "-a", "A", "-t", "magic", "-e", shQuote(bad)))
expect(r$status != 0 && any(grepl("netcomi: method", r$stderr, fixed = TRUE)), "unknown method must name netcomi: method")

# 6. missing group values are left out and reported; a level with fewer than min_samples (default 10) samples gives
#    an empty network and a comparison file that says why (no crash, no silent skip)
m <- m0; m$condition[1:3] <- NA; m$condition[4:5] <- "D"
small_map <- write_map(m, "small.txt")
out_d <- file.path(tmp, "edges_D.tsv")
r <- run_nc(nc, c(base(small_map), "-a", "D", fast, "-e", shQuote(out_d)))
expect(r$status == 0, paste("level D failed:", paste(r$stderr, collapse = " ")))
expect(nrow(read_edges(out_d)) == 0, "a level with 2 samples must have an empty edge table")
expect(any(grepl("2 samples", r$stderr, fixed = TRUE)), "the log must say why the network is empty")
txt_d <- file.path(tmp, "AD.txt"); svg_d <- file.path(tmp, "AD.svg")
r <- run_nc(nc, c(base(small_map), "-a", "A", "-b", "D", fast, "-o", shQuote(txt_d), "-s", shQuote(svg_d)))
expect(r$status == 0, paste("A vs D failed:", paste(r$stderr, collapse = " ")))
ad <- readLines(txt_d, warn = FALSE)
expect(has(ad, "not possible") && has(ad, "condition = D has 2 samples"), "comparison file must explain that D has too few samples")
expect(has(ad, "3 samples without a value in 'condition'"), "missing group values must be reported")
expect(file.exists(svg_d), "a plot file must still be written")

# 7. an empty deepest rank (QIIME's "g__" or "__") does not become the node label: the deepest named rank is used
lines <- readLines(tsv, warn = FALSE)
lines <- sub("^(k__Bacteria; [^\t]*f__Family18); g__Genus18\t", "\\1; g__\t", lines)
lines <- sub("^(k__Bacteria; [^\t]*f__Family11); g__Genus11\t", "\\1; __\t", lines)
empty_tsv <- file.path(tmp, "empty_rank.tsv")
writeLines(lines, empty_tsv)
txt_e <- file.path(tmp, "empty_rank.txt")
r <- run_nc(nc, c(base(table = empty_tsv), "-a", "A", "-b", "B", fast,
                  "-o", shQuote(txt_e), "-s", shQuote(file.path(tmp, "empty_rank.svg"))))
expect(r$status == 0, paste("empty-rank run failed:", paste(r$stderr, collapse = " ")))
lab <- readLines(txt_e, warn = FALSE)
expect(any(grepl("^f__Family18: k__Bacteria; .*; g__$", lab)) && any(grepl("^f__Family11: k__Bacteria; .*; __$", lab)),
       "a feature whose genus is empty must be labelled by its family")
expect(!any(grepl("^(g__|__)(\\.[0-9]+)?: ", lab)), "empty ranks must not be used as labels")

# 8. (fix round 1) StARS cannot judge stability with very few samples: below min_samples (default 10) a spieceasi
#    level gets an empty edge table with the reason in the log, without estimating a network; before, a level of
#    3 samples got a dense spurious network (277 edges among 50 nodes).
m <- m0; m$condition[1:3] <- "E"
e3_map <- write_map(m, "e3.txt")
out_e3 <- file.path(tmp, "edges_E3.tsv")
r <- run_nc(nc, c(base(e3_map), "-a", "E", "-t", "spieceasi", "-n", "50", "-e", shQuote(out_e3)))
expect(r$status == 0, paste("spieceasi level E failed:", paste(r$stderr, collapse = " ")))
expect(nrow(read_edges(out_e3)) == 0, "a spieceasi level with 3 samples must have an empty edge table")
expect(has(r$stderr, "condition = E has 3 samples") && has(r$stderr, "at least 10") && has(r$stderr, "netcomi: min_samples"),
       "the log must say that E has too few samples for a network, naming netcomi: min_samples")
expect(!has(r$stderr, "edges among"), "no network may be estimated below min_samples")
txt_e3 <- file.path(tmp, "AE3.txt")
r <- run_nc(nc, c(base(e3_map), "-a", "A", "-b", "E", "-t", "spieceasi", "-n", "50", "-p", "100",
                  "-o", shQuote(txt_e3), "-s", shQuote(file.path(tmp, "AE3.svg"))))
expect(r$status == 0, paste("spieceasi A vs E failed:", paste(r$stderr, collapse = " ")))
expect(has(readLines(txt_e3, warn = FALSE), "not possible: condition = E has 3 samples"), "A vs E must be 'not possible'")

# 8b. subjects with an accent in their names, the first one too: the samples keep their order, so the network is the same
sub_map <- file.path(tmp, "subjects.txt"); writeLines(sub("\tsubj([0-9])", "\t\xc3\xa9subj\\1", readLines(map), useBytes = TRUE), sub_map, useBytes = TRUE); out <- file.path(tmp, "edges_A_subjects.tsv")
r <- run_nc(nc, c(base(sub_map), "-a", "A", fast, "-u", "subject_ID", "-e", shQuote(out)))
expect(r$status == 0 && identical(readLines(out), readLines(file.path(tmp, "edges_A.tsv"))), paste("subjects with an accent in their names:", paste(r$stderr, collapse = " ")))

# 9. (fix round 1) SPIEC-EASI, the shipped default, gives a real network on the fixture (20 samples per level): StARS
#    must not pick an end of the lambda path. Before, SpiecEasi's default path made StARS pick lambda.max, leaving
#    empty networks (and a 5.6e-16 "edge"), so every comparison was "not possible".
out_se <- file.path(tmp, "edges_A_spieceasi.tsv")
r <- run_nc(nc, c(base(), "-a", "A", "-t", "spieceasi", "-n", "50", "-u", "subject_ID", "-e", shQuote(out_se)))
expect(r$status == 0, paste("spieceasi network of A failed:", paste(r$stderr, collapse = " ")))
se <- read_edges(out_se)
expect(nrow(se) > 0, "the spieceasi network of A (20 samples) must have edges")
expect(!has(r$stderr, "Optimal lambda may be") && !has(r$stderr, "no reliable network"),
       paste("StARS picked an end of the lambda path:", paste(r$stderr, collapse = " ")))
expect(all(abs(se$association) >= 1e-10), "numerically zero associations must not be edges")
#    The comparison runs netCompare; the network of A inside it is the one of its edge table (same samples, same order)
txt_se <- file.path(tmp, "AB_spieceasi.txt")
r <- run_nc(nc, c(base(), "-a", "A", "-b", "B", "-t", "spieceasi", "-n", "50", "-p", "0", "-u", "subject_ID",
                  "-o", shQuote(txt_se), "-s", shQuote(file.path(tmp, "AB_spieceasi.svg"))))
expect(r$status == 0, paste("spieceasi A vs B failed:", paste(r$stderr, collapse = " ")))
ab_se <- readLines(txt_se, warn = FALSE)
expect(!has(ab_se, "not possible") && has(ab_se, "Adjusted Rand index"), "the spieceasi comparison of A and B must be possible")
expect(has(r$stderr, sprintf("condition = A: %d edges;", nrow(se))),
       paste("A's network in the comparison differs from its edge table:", paste(r$stderr, collapse = " ")))
#    With 4 samples StARS picks lambda.max (before: written as a 1-edge network with association 1.1e-16). Such a
#    network is reported as not reliable: empty edge table with the reason, and the comparison is not possible.
m <- m0; m$condition[1:4] <- "F"; m$condition[21:24] <- "G"
fg_map <- write_map(m, "fg.txt")
out_f <- file.path(tmp, "edges_F.tsv")
r <- run_nc(nc, c(base(fg_map), "-a", "F", "-t", "spieceasi", "-n", "50", "-k", "4", "-e", shQuote(out_f)))
expect(r$status == 0, paste("spieceasi level F failed:", paste(r$stderr, collapse = " ")))
expect(nrow(read_edges(out_f)) == 0, "a network at an end of the StARS path must not be written as edges")
expect(has(r$stderr, "condition = F: no reliable network") && has(r$stderr, "StARS chose the largest penalty"),
       paste("the log must say that F's network is not reliable:", paste(r$stderr, collapse = " ")))
txt_fg <- file.path(tmp, "FG.txt")
r <- run_nc(nc, c(base(fg_map), "-a", "F", "-b", "G", "-t", "spieceasi", "-n", "50", "-k", "4", "-p", "0",
                  "-o", shQuote(txt_fg), "-s", shQuote(file.path(tmp, "FG.svg"))))
expect(r$status == 0, paste("spieceasi F vs G failed:", paste(r$stderr, collapse = " ")))
fg <- readLines(txt_fg, warn = FALSE)
expect(has(fg, "not possible") && has(fg, "network of condition = F is not reliable") && has(fg, "network of condition = G is not reliable"),
       "the comparison file must say that both networks are not reliable")
#    The other end: with 3 samples (min_samples lowered to 3) no penalty gives unstable edges and StARS picks the
#    densest network of the path (before: written as a network, 15 edges among 10 nodes)
out_e3k <- file.path(tmp, "edges_E3_k3.tsv")
r <- run_nc(nc, c(base(e3_map), "-a", "E", "-t", "spieceasi", "-n", "10", "-k", "3", "-e", shQuote(out_e3k)))
expect(r$status == 0, paste("spieceasi level E with -k 3 failed:", paste(r$stderr, collapse = " ")))
expect(nrow(read_edges(out_e3k)) == 0 && has(r$stderr, "StARS chose the smallest penalty of the path (value 100 of 100"),
       paste("a network at the dense end of the StARS path must be reported as not reliable:", paste(r$stderr, collapse = " ")))

# 10. (fix round 1) fewer distinct label permutations than `permutations`: the exact test with all of them instead of
#     NetCoMi's error ("Possible number of permutations is smaller than 'nPerm'", exit 1). Synthetic table: 12
#     features in two blocks that are near-perfectly correlated, so 3 and 4 samples give Pearson networks with edges.
synth <- function(n, seed = 1) {   # features x samples
  set.seed(seed)
  s <- exp(seq(-1.5, 1.5, length.out = n))[sample(n)]
  w <- runif(12, 0.5, 2)
  sapply(seq_len(n), function(i) round(1000 * w * c(rep(s[i], 6), rep(1 / s[i], 6))))
}
cnt <- synth(8); colnames(cnt) <- sprintf("S%02d", 1:8); rownames(cnt) <- sprintf("feat%02d", 1:12)
syn_tsv <- file.path(tmp, "synth.tsv")
writeLines(c("# Constructed from biom file", paste(c("#OTU ID", colnames(cnt)), collapse = "\t"),
             apply(cbind(rownames(cnt), format(cnt, scientific = FALSE, trim = TRUE)), 1, paste, collapse = "\t")), syn_tsv)
syn_map <- function(condition, subject, name)
  write_map(data.frame("#SampleID" = colnames(cnt), condition = condition, subject = subject, check.names = FALSE), name)
#     unpaired, 3 vs 4 samples: choose(7, 3) = 35 possible permutations
unp_map <- syn_map(c(rep("D", 3), rep("E", 4), NA), sprintf("s%d", 1:8), "syn_unpaired.txt")
txt_x <- file.path(tmp, "exact.txt")
r <- run_nc(nc, c(base(unp_map, syn_tsv), "-a", "D", "-b", "E", "-t", "pearson", "-n", "12", "-k", "3", "-p", "100",
                  "-u", "subject", "-o", shQuote(txt_x), "-s", shQuote(file.path(tmp, "exact.svg"))))
expect(r$status == 0, paste("3 vs 4 samples with 100 permutations failed:", paste(r$stderr, collapse = " ")))
ex <- readLines(txt_x, warn = FALSE)
expect(has(ex, "exact test with all 35 possible permutations") && has(ex, "1/35"), "the header must announce the exact test")
expect(has(ex, "no subject ('subject') has more than one sample"), "distinct subjects: the independence check must pass")
expect(any(grepl("abs.diff. +p-value", ex)) && !has(ex, "not possible"), "the exact test must give p-values")
#     paired, 4 subjects with one sample in each level: 2^4 = 16 possible permutations, swapped within subjects. A space behind a name does not make another subject
pair_map <- syn_map(rep(c("D", "E"), each = 4), paste0(rep(sprintf("s%d", c(3, 1, 4, 2)), 2), c("", " ", "", "", "", "", "\xc2\xa0", "")), "syn_paired.txt")
txt_y <- file.path(tmp, "exact_paired.txt")
r <- run_nc(nc, c(base(pair_map, syn_tsv), "-a", "D", "-b", "E", "-t", "pearson", "-n", "12", "-k", "3", "-p", "100",
                  "-u", "subject", "-o", shQuote(txt_y), "-s", shQuote(file.path(tmp, "exact_paired.svg"))))
expect(r$status == 0, paste("paired 4 vs 4 samples with 100 permutations failed:", paste(r$stderr, collapse = " ")))
ey <- readLines(txt_y, warn = FALSE)
expect(has(ey, "exact test with all 16 possible permutations") && has(ey, "paired by 'subject'"),
       "a paired design must use the 2^4 within-subject permutations")

# 11. (fix round 1) permutations: 1 stops with a message naming the config key (NetCoMi failed with "incorrect
#     number of dimensions")
p1 <- file.path(tmp, "p1.txt")
r <- run_nc(nc, c(base(), "-a", "A", "-b", "B", "-t", "pearson", "-n", "50", "-p", "1", "-o", shQuote(p1), "-s", shQuote(file.path(tmp, "p1.svg"))))
expect(r$status != 0 && has(r$stderr, "netcomi: permutations") && has(r$stderr, "at least 2"),
       paste("permutations 1 must be refused, naming netcomi: permutations:", paste(r$stderr, collapse = " ")))
expect(!file.exists(p1), "no output for permutations 1")

# 12. (fix round 1) repeated measures: the fixture has every subject once in A and once in B, so the permutation tests
#     are paired by subject. When the levels are not matched 1:1 but share subjects, the header says the p-values are
#     not valid (before, labels were shuffled freely across subjects without a word).
txt_pa <- file.path(tmp, "AB_paired.txt")
r <- run_nc(nc, c(base(), "-a", "A", "-b", "B", "-t", "pearson", "-n", "50", "-p", "2", "-u", "subject_ID",
                  "-o", shQuote(txt_pa), "-s", shQuote(file.path(tmp, "AB_paired.svg"))))
expect(r$status == 0, paste("paired A vs B failed:", paste(r$stderr, collapse = " ")))
pa <- readLines(txt_pa, warn = FALSE)
expect(has(pa, "paired by 'subject_ID'") && has(pa, "each of the 20 subjects has one sample in each level"),
       "A vs B must be paired by subject_ID")
m <- m0; m$condition[40] <- NA   # subj20 has no sample in B
txt_np <- file.path(tmp, "AB_unmatched.txt")
r <- run_nc(nc, c(base(write_map(m, "unmatched.txt")), "-a", "A", "-b", "B", "-t", "pearson", "-n", "50", "-p", "2",
                  "-u", "subject_ID", "-o", shQuote(txt_np), "-s", shQuote(file.path(tmp, "AB_unmatched.svg"))))
expect(r$status == 0, paste("unmatched A vs B failed:", paste(r$stderr, collapse = " ")))
np <- readLines(txt_np, warn = FALSE)
expect(has(np, "19 subjects ('subject_ID') have more than one sample") && has(np, "p-values are not valid"),
       "levels sharing subjects without a 1:1 match must be flagged")

# 13. (Task 11c) permutation tests are opt-in, as NetCoMi's own netCompare(permTest = FALSE): netcomi.R, the netcomi.smk
#     fallback and data/falaphyl.yaml default to 0, and the job message gives the count
rl <- function(f) readLines(file.path(root, f), warn = FALSE)
expect(any(grepl('make_option(c("-p", "--permutations"), type="integer", default=0,', rl("workflow/scripts/netcomi.R"), fixed = TRUE)), "netcomi.R must default to 0 permutations")
expect(any(grepl('"permutations": 0,', rl("workflow/rules/netcomi.smk"), fixed = TRUE)), "the netcomi.smk fallback must be 0 permutations")
expect(any(grepl("; permutation tests: {params.perms} (0 = none;", rl("workflow/rules/netcomi.smk"), fixed = TRUE)), "the netcomi_compare message must give the permutations")
cfg <- rl("data/falaphyl.yaml"); i <- grep("^netcomi:", cfg); blk <- cfg[(i + 1):length(cfg)]
blk <- blk[seq_len(match(TRUE, !grepl("^\\s", blk) & nzchar(blk), nomatch = length(blk) + 1) - 1)]
expect(any(grepl("^\\s+permutations:\\s*0\\b", blk)), "data/falaphyl.yaml must set netcomi permutations to 0")
txt0 <- file.path(tmp, "A_vs_B_default.txt")
r <- run_nc(nc, c(base(), "-a", "A", "-b", "B", "-t", "pearson", "-n", "50", "-o", shQuote(txt0), "-s", shQuote(file.path(tmp, "default.svg"))))
expect(r$status == 0 && has(readLines(txt0, warn = FALSE), "# permutation tests: none (permutations: 0)"), "without -p, netcomi.R must run no permutation tests")

# 14. Networks without edges, on a made-up table of 24 features and 3 levels of 15 samples: "<30%" has two blocks of
#     correlated features, and "50% dose" and ">=30%" have independent features. The comparison file says that the comparison
#     is not possible; when one of the two networks has edges, it still gives the measures of both, with the plot of both.
#     The levels have a % sign, which svglite reads as a page number in a file name. The features are called 0001, 0002 ...,
#     which are names and not the numbers 1, 2 ..., and the group column has a space in its name.
set.seed(3)
noise <- function() matrix(rnorm(24 * 15, 0, 0.25), 24)
block <- outer(rep(c(1, -1), each = 12), rnorm(15, 0, 1.2))
level <- function(x) round(exp(6 + rnorm(24, 0, 0.4) + x))
ne <- cbind(level(noise() + block), level(noise()), level(noise())); dimnames(ne) <- list(sprintf("%04d", 1:24), sprintf("N%02d", 1:45))
ne_tsv <- file.path(tmp, "no_edges.tsv"); write.table(cbind(`#OTU ID` = rownames(ne), ne), ne_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
ne_map <- write_map(data.frame(`#SampleID` = colnames(ne), `study arm` = rep(c("<30%", "50% dose", ">=30%"), each = 15), check.names = FALSE), "no_edges.txt")
no_edges <- function(a, b) {
  f <- file.path(tmp, paste0(a, "_vs_", b, c(".txt", ".svg")))
  r <- run_nc(nc, c("-i", shQuote(ne_tsv), "-m", shQuote(ne_map), "-g", "'study arm'", "-a", shQuote(a), "-b", shQuote(b), "-t", "pearson", "-n", "24", "-p", "0", "-o", shQuote(f[1]), "-s", shQuote(f[2])))
  expect(r$status == 0, paste(a, "vs", b, "failed:", paste(r$stderr, collapse = " ")))
  expect(file.exists(f[2]), paste("the plot must have the name that was asked for; the folder has:", paste(list.files(tmp, pattern = "svg$"), collapse = ", ")))
  list(txt = readLines(f[1], warn = FALSE), svg = readLines(f[2], warn = FALSE), log = r$stderr)
}
one <- no_edges("<30%", "50% dose")
expect(has(one$txt, "Network comparison not possible: the network of study arm = 50% dose has no edges."), "one network without edges must be named")
expect(any(grepl("^Edge density +1\\.0+ +0\\.0+$", one$txt)) && has(one$log, "study arm = <30%: 276 edges; study arm = 50% dose: 0 edges."), "...and the measures of both networks must be there")
expect(has(one$svg, "putative hub") && has(one$svg, ">0001<"), "...with the plot of both networks, and the names of the table (0001, not 1)")
none <- no_edges("50% dose", ">=30%")
expect(has(none$txt, "Network comparison not possible: neither network has edges.") && !has(none$txt, "Edge density"), "two networks without edges must be reported")
expect(has(none$svg, "neither network has edges"), "...in the plot file as well")

# 15. What the rule file plans (dry runs on the test data, with a group column called "study arm"): the levels come from the
#     samples of the mapping file, so a row of column types (QIIME 2's #q2:types) and a column without a name give none.
#     "false" in quotes counts as false, a setting that does not exist stops the run, and a mapping file that another target
#     makes stops with the name of that target. The memory that the rules ask for follows the method and the number of
#     permutation workers. The results are part of the Snakemake report. One real run gives the network of part 1.
smk <- find_program("FALAPHYL_SNAKEMAKE", "snakemake")
if (!nzchar(smk)) {
  skip("test_netcomi.R part 15 (the rules)", "snakemake", "FALAPHYL_SNAKEMAKE")
} else {
  wd <- file.path(tmp, "plan"); dir.create(file.path(wd, "data", "tsv"), recursive = TRUE)
  file.symlink(file.path(root, "workflow"), file.path(wd, "workflow")); file.copy(tsv, file.path(wd, "data", "tsv", "test.tsv"))
  l <- readLines(map); types <- paste(c("#q2:types", rep("categorical", length(strsplit(l[1], "\t")[[1]]) - 1)), collapse = "\t")
  writeLines(paste0(c(sub("\tcondition\t", "\tstudy arm\t", l[1]), types, l[-1]), "\t"), file.path(wd, "data", "test.txt"))
  plan <- function(..., target = "netcomi", snakefile = "workflow/snakefile", dry = "-n") {   # ...: yaml lines, read after tests/falaphyl_test.yaml
    # reference_levels is emptied: this mapping file has no column called condition
    writeLines(c("group: [study arm]", "reference_levels:", ...), file.path(wd, "c.yaml")); log <- file.path(wd, "snakemake.out")
    status <- system2(smk, c("-s", shQuote(file.path(wd, snakefile)), "-d", shQuote(wd), dry, "--cores", "4", target, "--configfile",
                             shQuote(file.path(root, "tests", "falaphyl_test.yaml")), shQuote(file.path(wd, "c.yaml"))), stdout = log, stderr = log,
                      env = c(r_libs_env(netcomi_lib), paste0("PATH=", shQuote(paste(R.home("bin"), Sys.getenv("PATH"), sep = ":")))))
    list(status = status, out = readLines(log, warn = FALSE))
  }
  jobs <- function(r) sort(sub("^Job [0-9]+: ", "", grep("^Job [0-9]+: NetCoMi", r$out, value = TRUE)))
  show <- function(r) paste(tail(r$out, 8), collapse = " | ")
  r <- plan()
  expect(r$status == 0 && length(jobs(r)) == 6 && !any(grepl("categorical", jobs(r))), paste("three levels give three networks and three comparisons:", paste(jobs(r), collapse = " | "), show(r)))
  r <- plan("netcomi:", "     compare: \"false\"")
  expect(r$status == 0 && length(jobs(r)) == 3, paste("compare \"false\" plans the networks only:", show(r)))
  r <- plan("netcomi:", "     enabled: \"false\"")
  expect(r$status == 0 && !length(jobs(r)), paste("enabled \"false\" switches the module off:", show(r)))
  r <- plan("netcomi:", "     permutation: 1000")
  expect(r$status != 0 && has(r$out, "Config key netcomi: unknown setting 'permutation' (did you mean 'permutations'?)"), paste("an unknown setting must stop:", show(r)))
  for (case in list(c("test_decontam", "The target decontam makes it"), c("test_batchcorrected", "The target batch makes it"), c("other", "data/other.txt, which does not exist"))) {
    r <- plan(sprintf("mysample: [%s]", case[1]))
    expect(r$status != 0 && has(r$out, sprintf("data/%s.txt", case[1])) && has(r$out, case[2]) && (case[1] == "other") == !has(r$out, "makes it"),
           paste("no mapping file for", case[1], "must say how to get it:", show(r)))
  }
  writeLines(c(sprintf('include: "%s"', file.path(root, "workflow", "rules", c("config_checks.py", "mapping_file.py", "netcomi.smk"))),
               'with open("mem.tsv", "w") as out:',
               '    for m, t, a in itertools.product(("pearson", "spieceasi"), (1, 4), (1, 2)):',
               '        NETCOMI["method"] = m; print("%s, %d, %d" % (m, t, a), netcomi_mem_mb(None, t, a), sep="\\t", file=out)',
               'with open("report.tsv", "w") as out:',
               '    for f in [f for r in workflow.rules for f in r.output if f.flags.get("report")]:',
               '        e = f.flags["report"]; print(f, e.category, e.labels["Description"], e.caption.get_path_or_uri(), sep="\\t", file=out)'),
             file.path(wd, "small.smk"))
  r <- plan(snakefile = "small.smk")
  expect(r$status == 0, paste("the small workflow failed:", show(r)))
  mem <- read.delim(file.path(wd, "mem.tsv"), header = FALSE); mem <- setNames(mem[[2]], mem[[1]])   # names: method, threads, attempt
  expect(mem["pearson, 1, 1"] >= 1700 && mem["pearson, 4, 1"] >= 5300 && mem["spieceasi, 4, 1"] >= 7300 && all(mem <= 16000), paste("memory:", paste(names(mem), mem, collapse = "; ")))
  expect(all(mem[c("pearson, 1, 2", "spieceasi, 4, 2")] == 2 * mem[c("pearson, 1, 1", "spieceasi, 4, 1")]), "a second attempt asks for twice the memory")
  entries <- tryCatch(read.delim(file.path(wd, "report.tsv"), header = FALSE, quote = ""), error = function(e) data.frame(V1 = character()))
  expect(length(entries$V1) == 3 && all(vapply(c("–edges\\.tsv$", "–netCompare\\.txt$", "/plots/.*\\.svg$"), function(p) sum(grepl(p, entries$V1)) == 1, NA)),
         paste("report entries of the edge table, the comparison and the plot:", paste(entries$V1, collapse = ", ")))
  expect(all(nzchar(entries$V2)) && !anyDuplicated(entries$V3) && all(file.exists(entries$V4)), "each entry needs a category, its own description and a caption file")
  net <- "data/network_netcomi/test/study arm–A–edges.tsv"
  writeLines(c('include: "workflow/snakefile"', "rule one_network:", paste0('   input: "', net, '"')), file.path(wd, "one.smk"))
  r <- plan(target = "one_network", snakefile = "one.smk", dry = character())
  expect(r$status == 0, paste("a real run on a column name with a space failed:", show(r)))
  expect(identical(readLines(file.path(wd, net)), readLines(file.path(tmp, "edges_A.tsv"))), "...it must give the network of the script")
}

unlink(tmp, recursive = TRUE)
