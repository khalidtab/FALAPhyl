#!/usr/local/bin/Rscript --vanilla

set.seed(1234)

suppressWarnings(suppressMessages(library("optparse")))

# FALAPhyl custom DA methods (abc2, abc2r, lin, ma3a, ma3p, zic, adxs, CPLM, ZICP, ZSCP, ZACP) and the paired-design rules
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
scripts_dir = if (length(here)) dirname(normalizePath(here)) else "workflow/scripts"
source(file.path(scripts_dir, "da_custom_methods.R"))
source(file.path(scripts_dir, "da_paired.R"))

option_list = list(
  make_option("--reference_levels", type="character", default="", help="Config key reference_levels for the group column, as the rule passes it: URL-encoded <column>=<level>& [default none]"),
  make_option("--reference_map", type="character", default="", help="The analysis' mapping file (data/<sample>.txt), in which the reference level must be a value of the group column"),
  make_option(c("-i", "--input"), type="character", default=NULL, help="Biom file", metavar="Features input file formatted as biom"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file", metavar="Input mapping file"),
  make_option(c("-c", "--category"), type="character", default=NULL, help="Category", metavar="Name of category column to compare"),
  make_option(c("-s", "--minsample"), type="character", default=NULL, help="Prefiltering number. Minimal number of samples a feature needs to be present in", metavar="Min number of samples"),
  make_option(c("-r", "--minread"), type="character", default=NULL, help="Prefiltering number. Minimal number of reads a feature needs", metavar="Min number of reads"),
  make_option(c("-a", "--minabund"), type="character", default=NULL, help="Prefiltering number. Minimal mean relative abundance", metavar="Min mean relative abundance"),
  make_option(c("-t", "--thetest"), type="character", default=NULL, help="Test to be run", metavar="Test to be run"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Output file name", metavar="Output file name"),
  make_option(c("-u", "--pair"), type="character", default="", help="Column name of the subject ID in the mapping file (config key subjectID)", metavar="Subject column"),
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

# Paired design (subjects with samples in both groups of this comparison) and the method's verdict, before DAtest loads
d = paired_read_design(opt$input, opt$mapping, opt$category, opt$pair)
message(paste(format(d), collapse = "\n"))
paired_check_job(mymethod, d)
if (!mymethod %in% names(falaphyl_custom_methods)) paired_check_packages(mymethod)

suppressWarnings(suppressMessages(library("DAtest")))
suppressWarnings(suppressMessages(library("tidyverse")))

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
ref = da_reference(d$group, opt$category, opt$reference_levels, opt$reference_map, scripts_dir, "paired_diff")
vec = ref$vec   # config key reference_levels (Task 11e): the reference level first
subject = d$subject

# The same samples as the spike-in step, then the prefiltering (as diff does on the real data) on them
if ( as.numeric(opt$minsample)==0 && as.numeric(opt$minread)==0 && as.numeric(opt$minabund)==0){df = df}else{
  df = preDA(df, min.samples = as.numeric(opt$minsample), min.reads = as.numeric(opt$minread), min.abundance =  as.numeric(opt$minabund))
}

if (mymethod %in% .paired_formula_codes) paired_repair_ttests()
if (mymethod == "sam") da_repair_sam()

set.seed(1234)
if (mymethod %in% names(falaphyl_custom_methods)) {
  if (mymethod %in% c("abc2", "abc2r")) for (f in c("model_utils.R", "ancombc2_formula.R")) source(file.path(scripts_dir, f))   # abc2's covariates
  a = abc2_job(mymethod, opt$abc2, opt$abc2_mapping, df, vec, split(d$samples[d$keep], d$unit), opt$category, d$comparison, subject)
  final = run_custom_DA(a$df, a$vec, mymethod, paired = a$subject, covars = a$covars, options = a$options)
} else {
  final = get(paste0("DA.", mymethod), envir = asNamespace("DAtest"))(df, predictor = vec, paired = subject)
}
if (mymethod %in% .paired_formula_codes && all(is.na(final$pval))) {
  stop("Paired ", mymethod, " gave no p-value for any feature: DAtest's paired t.test()/wilcox.test() calls failed (see da_paired.R).", call. = FALSE)
}
write_tsv(da_name_reference(final, ref),opt$output)
