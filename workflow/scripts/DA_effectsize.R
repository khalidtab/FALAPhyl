#!/usr/local/bin/Rscript --vanilla

set.seed(1234)

library("DAtest")
library("tidyverse")
suppressWarnings(suppressMessages(library("optparse")))	

# FALAPhyl custom DA methods (abc2, abc2r, lin, ma3a, ma3p, zic, adxs, CPLM, ZICP, ZSCP, ZACP)
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(if (length(here)) dirname(normalizePath(here)) else "workflow/scripts", "da_custom_methods.R"))

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="Biom file", metavar="Features input file formatted as biom"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file", metavar="Input mapping file"),
  make_option(c("-c", "--category"), type="character", default=NULL, help="Category", metavar="Name of category column to compare"),
  make_option(c("-s", "--minsample"), type="character", default=NULL, help="Prefiltering number. Minimal number of samples a feature needs to be present in. Otherwise it will be filtered out, and combined as Others", metavar="Min number of samples"),
  make_option(c("-r", "--minread"), type="character", default=NULL, help="Prefiltering number. Minimal number of reads a feature needs to be present in. Otherwise it will be filtered out, and combined as Others", metavar="Min number of reads"),
  make_option(c("-a", "--minabund"), type="character", default=NULL, help="Prefiltering number. Minimal mean relative abundance a feature needs to be present in. Otherwise it will be filtered out, and combined as Others", metavar="Min number of mean relative abundance"),
  make_option(c("-t", "--thetest"), type="character", default=NULL, help="Test to be run", metavar="Test to be run"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Output file name", metavar="Output file name"),
  make_option(c("-p", "--tmp"), type="character", default=NULL, help="Path to temporary folder", metavar="Path to temporary folder"),
  make_option(c("-l", "--log"), type="character", default=NULL, help="Log file name", metavar="Log file name"),
  make_option(c("-e", "--effectsize"), type="character", default=NULL, help="effect size", metavar="effect size"),
  make_option("--abc2", type="character", default="", help="Settings of abc2 and abc2r (config key abc2, JSON; rules testDA_abc2 and the like)", metavar="JSON"),
  make_option("--abc2_mapping", type="character", default="", help="The full mapping file, for abc2's covariates", metavar="Mapping file")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);


if (is.null(opt$input)){
  print_help(opt_parser)
  stop("At least one argument must be supplied (input file).n", call.=FALSE)
}


# Load the biom tsv file
df = opt$input
df = read_tsv(df, col_types = cols(...1 = "c"))   # the sample IDs as text: 1.1 and 1.10 are two samples
dfRows = as.data.frame(df[,1])
df = as.data.frame(df)
rownames(df) = dfRows[,1]
df[,1] = NULL
df[] = lapply(df, as.numeric)
df = t(df) %>% as.data.frame(.)

# Load mapping file
map = opt$mapping
map = read.csv(map,sep="\t") %>% as.data.frame(.)

category = opt$category
catNum = which(colnames(map) == category)
working_map = cbind(as.character(map[,1]),
                    as.character(map[,catNum])) %>% as.data.frame(.)
colnames(working_map) = c("SampleID","condition")
vec = working_map$condition %>% as.factor(.)

log_file = opt$log

tmp_folder = opt$tmp

mymethod = opt$thetest
check_da_method(mymethod)

effectSize = as.numeric(opt$effectsize)

if (mymethod == "adx") {
  final=testDA(df, predictor = vec,tests=c("kru","adx"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "aov") {
  final=testDA(df, predictor = vec,tests=c("kru","aov"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "lao") {
  final=testDA(df, predictor = vec,tests=c("kru","lao"), effectSize = effectSize, cores = 1)
  
  
}  else if (mymethod == "lao2") {
  final=testDA(df, predictor = vec,tests=c("kru","lao2"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "bay") {
  final=testDA(df, predictor = vec,tests=c("kru","bay"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "pea") {
  final=testDA(df, predictor = vec,tests=c("kru","pea"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "spe") {
  final=testDA(df, predictor = vec,tests=c("kru","spe"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "ds2x") {
  final=testDA(df, predictor = vec,tests=c("kru","ds2x"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "ds2") {
  final=testDA(df, predictor = vec,tests=c("kru","ds2"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "ere") {
  final=testDA(df, predictor = vec,tests=c("kru","ere"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "ere2") {
  final=testDA(df, predictor = vec,tests=c("kru","ere2"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "erq") {
  final=testDA(df, predictor = vec,tests=c("kru","erq"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "erq2") {
  final=testDA(df, predictor = vec,tests=c("kru","erq2"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "fri") {
  final=testDA(df, predictor = vec,tests=c("kru","fri"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "neb") {
  final=testDA(df, predictor = vec,tests=c("kru","neb"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "poi") {
  final=testDA(df, predictor = vec,tests=c("kru","poi"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "qpo") {
  final=testDA(df, predictor = vec,tests=c("kru","qpo"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "znb") {
  final=testDA(df, predictor = vec,tests=c("kru","znb"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "zpo") {
  final=testDA(df, predictor = vec,tests=c("kru","zpo"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "lim") {
  final=testDA(df, predictor = vec,tests=c("kru","lim"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "lli") {
  final=testDA(df, predictor = vec,tests=c("kru","lli"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "lli2") {
  final=testDA(df, predictor = vec,tests=c("kru","lli2"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "vli") {
  final=testDA(df, predictor = vec,tests=c("kru","vli"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "lrm") {
  final=testDA(df, predictor = vec,tests=c("kru","lrm"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "llm") {
  final=testDA(df, predictor = vec,tests=c("kru","llm"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "llm2") {
  final=testDA(df, predictor = vec,tests=c("kru","llm2"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "msf") {
  final=testDA(df, predictor = vec,tests=c("kru","msf"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "zig") {
  final=testDA(df, predictor = vec,tests=c("kru","zig"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "mva") {
  final=testDA(df, predictor = vec,tests=c("kru","mva"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "per") {
  final=testDA(df, predictor = vec,tests=c("kru","per"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "qua") {
  final=testDA(df, predictor = vec,tests=c("kru","qua"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "sam") {
  final=testDA(df, predictor = vec,tests=c("kru","sam"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "ttt") {
  final=testDA(df, predictor = vec,tests=c("kru","ttt"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "ltt") {
  final=testDA(df, predictor = vec,tests=c("kru","ltt"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "ltt2") {
  final=testDA(df, predictor = vec,tests=c("kru","ltt2"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "ttr") {
  final=testDA(df, predictor = vec,tests=c("kru","ttr"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "wil") {
  final=testDA(df, predictor = vec,tests=c("kru","wil"), effectSize = effectSize, cores = 1)
  
  
}  else if (mymethod == "ttc") {
  final=testDA(df, predictor = vec,tests=c("kru","ttc"), effectSize = effectSize, cores = 1)
  
  
}  else if (mymethod == "lic") {
  final=testDA(df, predictor = vec,tests=c("kru","lic"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "tta") {
  final=testDA(df, predictor = vec,tests=c("kru","tta"), effectSize = effectSize, cores = 1)
  
  
} else if (mymethod == "lia") {
  final=testDA(df, predictor = vec,tests=c("kru","lia"), effectSize = effectSize, cores = 1)
  
} else if (mymethod %in% names(falaphyl_custom_methods)) {
  if (mymethod %in% c("abc2", "abc2r")) for (f in c("model_utils.R", "ancombc2_formula.R"))   # abc2's covariates
    source(file.path(if (length(here)) dirname(normalizePath(here)) else "workflow/scripts", f))
  a = abc2_job(mymethod, opt$abc2, opt$abc2_mapping, df, vec, as.list(colnames(df)), category, sub("\\.tsv$", "", basename(opt$input)))
  final = NULL
  final$table = run_custom_testDA(a$df, a$vec, mymethod, effectSize, covars = a$covars, options = a$options)
}

write_tsv(as.data.frame(final$table),opt$output)
