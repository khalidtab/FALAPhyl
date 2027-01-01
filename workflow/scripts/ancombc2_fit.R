#!/usr/local/bin/Rscript --vanilla
# ANCOM-BC2 module (Task 12): one ancombc2() fit of one analysis of config key ancombc2 on one sample.
# Writes <prefix>–fit.rds (everything the output and check jobs need), <prefix>–summary.txt and the tables every fit has:
# <prefix>–res.tsv, –samp_frac.tsv, –delta.tsv, –feature_table.tsv, –bias_correct_log_table.tsv and –not_tested.tsv.
set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))
here <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
scripts <- if (length(here)) dirname(normalizePath(here)) else "workflow/scripts"
source(file.path(scripts, "model_utils.R"))
source(file.path(scripts, "ancombc2_formula.R"))
source(file.path(scripts, "ancombc2_utils.R"))

opt <- parse_args(OptionParser(option_list = list(
  make_option("--reference_levels", type = "character", default = "", help = "Config key reference_levels for the columns of the analysis, as the rule passes it: URL-encoded <column>=<level> pairs, each followed by '&' [default none]"),
  make_option(c("-i", "--input"), type = "character", help = "Feature table (data/tsv/{sample}.tsv)"),
  make_option(c("-m", "--mapping"), type = "character", help = "Mapping file (data/{sample}.txt)"),
  make_option("--taxonomy", type = "character", default = "", help = "Taxonomy table from the biom file, or empty"),
  make_option(c("-s", "--settings"), type = "character", help = "The analysis settings (JSON, from the rule)"),
  make_option(c("-t", "--threads"), type = "integer", default = 1, help = "Cores for ancombc2() (n_cl)"),
  make_option(c("-p", "--prefix"), type = "character", help = "Output prefix: data/ancombc2/{sample}/{analysis}"))))

s <- jsonlite::fromJSON(opt$settings, simplifyVector = FALSE)
for (k in names(s)) if (is.list(s[[k]]) && !length(s[[k]]) && !k %in% c("levels", "lme_control")) s[[k]] <- list()
if (utils::packageVersion("ANCOMBC") < "2.16.0")
  stop("The ancombc2 module needs ANCOMBC 2.16.0 or later; this environment has ", utils::packageVersion("ANCOMBC"),
       ". Rebuild FALAPhyl's ancombc2 environment.", call. = FALSE)
counts <- abc2m_read_counts(opt$input)
map <- read_mapping(opt$mapping, groups = group_columns(c(s$fix_formula, s$rand_formula)))   # as numbers, the subjects 1.1 and 1.10 would be one
tax <- abc2m_read_taxonomy(opt$taxonomy, rownames(counts))
n_cl <- max(1L, opt$threads)    # the job's threads: n_cl, lowered by Snakemake to --cores
s$n_cl <- n_cl

p <- abc2m_prepare(counts, map, tax, s, refs = reference_levels_arg(opt$reference_levels))
message(p$header)
for (l in p$notes) message(l)
message(sprintf("ancombc2(fix_formula = \"%s\"%s), %d %s, %d samples, n_cl = %d", p$fix,
                if (nzchar(p$rand)) sprintf(", rand_formula = \"%s\"", p$rand) else "",
                if (is.null(p$aggregate_data)) nrow(p$data) else nrow(p$aggregate_data),
                if (is.null(p$aggregate_data)) "features" else "taxa", ncol(p$data), n_cl))
message(abc2m_names_line(p))      # before the fit: ANCOM-BC2's errors name these
f <- abc2m_fit(p, s, n_cl)
tabs <- abc2m_tables(p, s, f)
summary <- abc2m_summary(p, s, f, tabs)
writeLines(summary, paste0(opt$prefix, "–summary.txt"))
message(paste(summary, collapse = "\n"))
for (t in c("res", "samp_frac", "delta", "feature_table", "bias_correct_log_table", "not_tested"))
  abc2m_write_tsv(tabs[[t]], paste0(opt$prefix, "–", t, ".tsv"))
saveRDS(list(settings = s, prepared = p[setdiff(names(p), c("data", "aggregate_data"))], tables = tabs,
             fit = f[c("warnings", "seconds", "dropped", "why", "trend")], ancombc = as.character(utils::packageVersion("ANCOMBC"))),
        paste0(opt$prefix, "–fit.rds"))
