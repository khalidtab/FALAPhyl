# Writes the references that tests/test_da_paired.R (parts 2c and 2d) compares FALAPhyl's repaired DAtest paired tests
# with: DAtest 2.8.0's paired ttt, ltt, ltt2, ttr, wil, tta and ttc on A vs B of tests/data, on the real data (every
# feature) and in testDA (effect size 4, R = 5, set.seed(1234)). On R >= 4.4 DAtest's paired t-tests give NA (that is
# what FALAPhyl repairs), so run this in the pre-regression image khalidtab/falaphyl (R 4.1.3, DAtest 2.8.0), pinned by
# its digest, with the repository root mounted at /work (a second argument writes the two files to another folder):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work \
#     khalidtab/falaphyl@sha256:5d1214c5b39957c5f0dab4ca17b986e4e2704dd745c34df28b61dfb7204997ef sh -c \
#     '/.snakemake/conda/11d8531024fa434b0a69ffd2f474914f_/bin/Rscript --vanilla /work/tests/data/r413/make_reference.R /work'
# Then `git diff --stat tests/data/r413` must show no change: the generator rewrites both files byte for byte.
args <- commandArgs(TRUE); root <- if (length(args)) args[1] else "."
out_dir <- if (length(args) > 1) args[2] else file.path(root, "tests", "data", "r413")
suppressWarnings(suppressMessages(library(DAtest)))
cat(R.version.string, "| DAtest", as.character(utils::packageVersion("DAtest")), "\n")

# A vs B as pairwise_biom.R writes A!B (the A samples, then the B samples, in mapping order; features in file order),
# loaded as numbers, features x samples, as DApair_test.R and DApair_effectsize.R load it
counts <- read.delim(file.path(root, "tests", "data", "test.tsv"), skip = 1, check.names = FALSE, row.names = 1)
map <- read.delim(file.path(root, "tests", "data", "test.txt"), check.names = FALSE, colClasses = "character")
ab <- map[map$condition %in% c("A", "B"), ]
ab <- ab[order(match(ab$condition, c("A", "B"))), ]
df <- as.data.frame(counts[, ab[[1]]])
df[] <- lapply(df, as.numeric)
vec <- as.factor(ab$condition)
subject <- as.factor(ab$subject_ID)
stopifnot(all(table(subject, vec) == 1))

codes <- c("ttt", "ltt", "ltt2", "ttr", "wil", "tta", "ttc")
f17 <- function(x) sprintf("%.17g", x)
real <- do.call(rbind, lapply(codes, function(code) {
  r <- suppressWarnings(getExportedValue("DAtest", paste0("DA.", code))(df, predictor = vec, paired = subject))
  if (anyNA(r$pval)) stop(code, " gave NA p-values: run this on R <= 4.3 (see the header)")
  data.frame(code = code, Feature = r$Feature, pval = f17(r$pval), pval.adj = f17(r$pval.adj), log2FC = f17(r$log2FC),
             ordering = r$ordering, Method = r$Method)
}))
tabs <- do.call(rbind, lapply(codes, function(code) {
  set.seed(1234)
  t <- suppressWarnings(testDA(df, predictor = vec, paired = subject, tests = c("kru", code), effectSize = 4, R = 5,
                               cores = 1, verbose = FALSE))$table
  data.frame(code = code, Method = t$Method, AUC = f17(t$AUC), FPR = f17(t$FPR), FDR = f17(t$FDR), Power = f17(t$Power),
             Run = t$Run)
}))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.table(real, file.path(out_dir, "paired_real_AB.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(tabs, file.path(out_dir, "paired_testDA_AB_es4_R5.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("written:", nrow(real), "real-data rows,", nrow(tabs), "testDA rows, to", out_dir, "\n")
