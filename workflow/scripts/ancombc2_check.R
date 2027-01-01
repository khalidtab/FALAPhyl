#!/usr/local/bin/Rscript --vanilla
# ANCOM-BC2 module (Task 12): checks of one analysis on the user's data.
#   --null          null_permutations refits with the group (or null_variable) permuted: how often the permuted
#                   variable's coefficients and the global tests reject (table) and their null p-values (histogram). Permutations respect rand_formula's first grouping
#                   column: whole groups are relabelled when the variable is constant within them, values are permuted
#                   within them when it varies within every one of them; without rand_formula they are permuted freely.
#                   With struc_zero, a taxon declared a structural zero under permuted labels counts as a call of
#                   differential abundance (abc2m_null_rows).
#   --conservative  the fit again with conservative flipped; the taxa each sensitivity analysis keeps (res's
#                   coefficients, the global test and its upper tail), compared.
set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))
here <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
scripts <- if (length(here)) dirname(normalizePath(here)) else "workflow/scripts"
source(file.path(scripts, "model_utils.R"))
source(file.path(scripts, "ancombc2_formula.R"))
source(file.path(scripts, "ancombc2_utils.R"))
opt <- parse_args(OptionParser(option_list = list(
  make_option("--reference_levels", type = "character", default = "", help = "Config key reference_levels for the columns of the analysis, as the rule passes it: URL-encoded <column>=<level> pairs, each followed by '&' [default none]"),
  make_option("--null", action = "store_true", default = FALSE),
  make_option("--conservative", action = "store_true", default = FALSE),
  make_option(c("-i", "--input"), type = "character"), make_option(c("-m", "--mapping"), type = "character"),
  make_option("--taxonomy", type = "character", default = ""), make_option(c("-s", "--settings"), type = "character"),
  make_option(c("-t", "--threads"), type = "integer", default = 1),
  make_option("--table", type = "character"), make_option("--plot", type = "character", default = ""),
  make_option(c("-x", "--width"), type = "double", default = 10), make_option(c("-y", "--height"), type = "double", default = 8))))
s <- jsonlite::fromJSON(opt$settings, simplifyVector = FALSE)
counts <- abc2m_read_counts(opt$input)
map <- read_mapping(opt$mapping, groups = group_columns(c(s$fix_formula, s$rand_formula)))   # as numbers, the subjects 1.1 and 1.10 would be one
tax <- abc2m_read_taxonomy(opt$taxonomy, rownames(counts))
n_cl <- max(1L, opt$threads)    # the job's threads: n_cl, lowered by Snakemake to --cores
s$n_cl <- n_cl
p0 <- abc2m_prepare(counts, map, tax, s, refs = reference_levels_arg(opt$reference_levels))

if (opt$conservative) {
  s1 <- s; s1$conservative <- !isTRUE(s$conservative)
  fits <- list()
  for (cv in c(TRUE, FALSE)) {
    sx <- s; sx$conservative <- cv
    message(sprintf("fit with conservative = %s", cv))
    f <- abc2m_fit(p0, sx, n_cl, quiet = TRUE)
    fits[[as.character(cv)]] <- abc2m_tables(p0, sx, f)
  }
  rows <- list()
  one <- function(test, a, b, da, db) {
    ok <- !is.na(a) & !is.na(b)
    data.frame(test = test, taxa = sum(ok), diff = sum(da[ok] %in% TRUE),
               diff_robust_conservative_TRUE = sum(a[ok]), diff_robust_conservative_FALSE = sum(b[ok]),
               both = sum(a[ok] & b[ok]), only_conservative_TRUE = sum(a[ok] & !b[ok]), only_conservative_FALSE = sum(!a[ok] & b[ok]),
               stringsAsFactors = FALSE)
  }
  rt <- fits[["TRUE"]]$res; rf <- fits[["FALSE"]]$res
  for (cf in setdiff(sub("^diff_robust_", "", grep("^diff_robust_", names(rt), value = TRUE)), "(Intercept)"))
    rows[[cf]] <- one(cf, rt[[paste0("diff_robust_", cf)]], rf[[paste0("diff_robust_", cf)]][match(rt$taxon, rf$taxon)], rt[[paste0("diff_", cf)]], NULL)
  if (!is.null(fits[["TRUE"]]$res_global)) {
    gt <- fits[["TRUE"]]$res_global; gf <- fits[["FALSE"]]$res_global
    rows$global <- one("global", gt$diff_robust_abn, gf$diff_robust_abn[match(gt$taxon, gf$taxon)], gt$diff_abn, NULL)
    if ("diff_robust_upper" %in% names(gt))
      rows$upper <- one("global (upper tail)", gt$diff_robust_upper, gf$diff_robust_upper[match(gt$taxon, gf$taxon)], gt$diff_abn_upper, NULL)
  }
  out <- do.call(rbind, rows)
  abc2m_write_tsv(out, opt$table)
  message(paste(utils::capture.output(print(out, row.names = FALSE)), collapse = "\n"))
  quit(save = "no")
}

# ---- null check -------------------------------------------------------------------------------------------------------
d <- abc2m_null_design(p0, s)
v <- d$v
R <- as.integer(s$null_permutations)
perms <- abc2m_null_perms(d, R)
message(sprintf("null check: %d permutations of %s (%s)", R, v, d$scheme))
rows <- list(); pv <- list()
for (r in seq_len(R)) {
  m <- map
  m[[v]][match(d$ids, m$SampleID)] <- if (is.numeric(map[[v]])) as.numeric(perms[[r]]) else perms[[r]]
  pr <- abc2m_prepare(counts, m, tax, s, refs = reference_levels_arg(opt$reference_levels))
  f <- abc2m_fit(pr, s, n_cl, quiet = TRUE)
  tb <- abc2m_tables(pr, s, f)
  x <- abc2m_null_rows(tb, pr, s, v, r)
  rows[[r]] <- x$rows
  for (t in names(x$p)) pv[[t]] <- c(pv[[t]], x$p[[t]])
  message(sprintf("permutation %d of %d done%s", r, R, if (x$structural_zeros) sprintf(" (%d taxa declared structural zeros)", x$structural_zeros) else ""))
}
nt <- abc2m_null_table(rows)      # the tests in abc2m_null_rows()'s order, whatever the locale's collation
all <- nt$all
abc2m_write_tsv(nt$table, opt$table)
message(paste(utils::capture.output(print(all, row.names = FALSE)), collapse = "\n"))
if (sum(all$structural_zero)) message("structural zeros with permuted labels are counted as calls of differential abundance (in p_below_alpha, diff and diff_robust): ",
                                      paste(sprintf("%s %d", all$test, all$structural_zero), collapse = ", "))
pv <- pv[lengths(pv) > 0]          # a test with no p-value in any permutation (all NA) gets no panel
g <- if (!length(pv)) abc2m_empty_plot(sprintf("ANCOM-BC2 null check: %s", s$name), "no test gave a p-value") else
  abc2m_null_plot(pv, sprintf("ANCOM-BC2 null check: %s permuted %d times (%s): %s", v, R, d$scheme, s$name))
abc2m_save_svg(g, opt$plot, opt$width, opt$height)
