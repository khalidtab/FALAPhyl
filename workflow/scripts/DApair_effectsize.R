#!/usr/local/bin/Rscript --vanilla

set.seed(1234)

suppressWarnings(suppressMessages(library("optparse")))

# The spike-in step, FALAPhyl's own DA methods (abc2, abc2r, lin, ma3a, ma3p, zic, adxs, CPLM, ZICP, ZSCP, ZACP) and the paired-design rules
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
scripts_dir = if (length(here)) dirname(normalizePath(here)) else "workflow/scripts"
source(file.path(scripts_dir, "da_custom_methods.R"))
source(file.path(scripts_dir, "da_paired.R"))

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="Biom file", metavar="Features input file formatted as biom"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file", metavar="Input mapping file"),
  make_option(c("-c", "--category"), type="character", default=NULL, help="Category", metavar="Name of category column to compare"),
  make_option(c("-s", "--minsample"), type="character", default=NULL, help="Prefiltering number (not used by the spike-in)", metavar="Min number of samples"),
  make_option(c("-r", "--minread"), type="character", default=NULL, help="Prefiltering number (not used by the spike-in)", metavar="Min number of reads"),
  make_option(c("-a", "--minabund"), type="character", default=NULL, help="Prefiltering number (not used by the spike-in)", metavar="Min number of mean relative abundance"),
  make_option(c("-t", "--thetest"), type="character", default=NULL, help="Test to be run", metavar="Test to be run"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Output file name", metavar="Output file name"),
  make_option(c("-p", "--tmp"), type="character", default=NULL, help="Path to temporary folder", metavar="Path to temporary folder"),
  make_option(c("-u", "--subjectID"), type="character", default="", help="Column name of the subject ID in the mapping file (config key subjectID)", metavar="Subject column"),
  make_option(c("-l", "--log"), type="character", default=NULL, help="Log file name", metavar="Log file name"),
  make_option(c("-e", "--effectsize"), type="character", default=NULL, help="effect size", metavar="effect size"),
  make_option(c("--runs"), type="character", default="20", help="Spike-in runs (DAtest's R; config key paired_DA_runs)", metavar="runs"),
  make_option("--abc2", type="character", default="", help="Settings of abc2 and abc2r (config key abc2, JSON; rules testDA_abc2 and the like)", metavar="JSON"),
  make_option("--abc2_mapping", type="character", default="", help="The full mapping file, for abc2's covariates", metavar="Mapping file")
);
opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);
if (is.null(opt$input)){
  print_help(opt_parser)
  stop("At least one argument must be supplied (input file).n", call.=FALSE)
}

mymethod = opt$thetest
runs = paired_runs(opt$runs)
effectSize = as.numeric(opt$effectsize)

# Paired design (subjects with samples in both groups of this comparison) and the method's verdict, before DAtest loads. A method
# that cannot be scored on this design or table gets a file that says why, and the ranking goes on without it (da_scored())
d = paired_read_design(opt$input, opt$mapping, opt$category, opt$subjectID)
message(paste(format(d), collapse = "\n"))
da_scored(mymethod, opt$output, paired_check_job(mymethod, d, scoring = TRUE))
if (!mymethod %in% names(falaphyl_custom_methods)) paired_check_packages(mymethod)

suppressWarnings(suppressMessages(library("DAtest")))
suppressWarnings(suppressMessages(library("tidyverse")))

# Load the biom tsv file
df = opt$input
df = read_tsv(df, col_types = cols(...1 = "c"))   # the sample IDs as text: 1.1 and 1.10 are two samples
dfRows = as.data.frame(df[,1])
df = as.data.frame(df)
rownames(df) = dfRows[,1]
df[,1] = NULL
df[] = lapply(df, as.numeric)
df = t(df) %>% as.data.frame(.)
if (ncol(df) != length(d$samples)) stop("The table ", opt$input, " gave ", ncol(df), " samples to readr and ", length(d$samples), " to base R.", call. = FALSE)
df = paired_counts(df, d)   # the kept samples, with a subject's samples in a group summed
vec = d$group
subject = d$subject

if (mymethod %in% .paired_formula_codes) paired_repair_ttests()

set.seed(1234)   # the spike-ins do not depend on how many random numbers loading the packages used
tab = da_scored(mymethod, opt$output, if (mymethod %in% names(falaphyl_custom_methods)) {
  if (mymethod %in% c("abc2", "abc2r")) for (f in c("model_utils.R", "ancombc2_formula.R")) source(file.path(scripts_dir, f))   # abc2's covariates
  a = abc2_job(mymethod, opt$abc2, opt$abc2_mapping, df, vec, split(d$samples[d$keep], d$unit), opt$category, d$comparison, subject)
  run_custom_testDA(a$df, a$vec, mymethod, effectSize, paired = a$subject, R = runs, covars = a$covars, options = a$options)
} else {
  final = tryCatch(
    run_datest_testDA(df, vec, mymethod, effectSize, paired = subject, R = runs),
    error = function(e) {
      if (grepl("No tests to run", conditionMessage(e), fixed = TRUE)) stop(paired_no_tests_message(mymethod), call. = FALSE)
      stop(e)
    })
  paired_check_results(final, mymethod)
  final$table
})
tab = paired_check_table(tab, mymethod, runs, effectSize)
write_tsv(as.data.frame(tab), opt$output)
