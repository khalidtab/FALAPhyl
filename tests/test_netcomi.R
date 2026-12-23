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
#     paired, 4 subjects with one sample in each level: 2^4 = 16 possible permutations, swapped within subjects
pair_map <- syn_map(rep(c("D", "E"), each = 4), rep(sprintf("s%d", c(3, 1, 4, 2)), 2), "syn_paired.txt")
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

unlink(tmp, recursive = TRUE)
