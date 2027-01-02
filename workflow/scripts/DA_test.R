#!/usr/local/bin/Rscript --vanilla

set.seed(1234)

library("DAtest")
library("tidyverse")
suppressWarnings(suppressMessages(library("optparse")))	

# FALAPhyl custom DA methods (abc2, abc2r, lin, ma3a, ma3p, zic, adxs, CPLM, ZICP, ZSCP, ZACP)
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(if (length(here)) dirname(normalizePath(here)) else "workflow/scripts", "da_custom_methods.R"))

option_list = list(
  make_option("--reference_levels", type="character", default="", help="Config key reference_levels for the group column, as the rule passes it: URL-encoded <column>=<level>& [default none]"),
  make_option("--reference_map", type="character", default="", help="The analysis' mapping file (data/<sample>.txt), in which the reference level must be a value of the group column"),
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
  make_option("--abc2", type="character", default="", help="Settings of abc2 and abc2r (config key abc2, JSON; rules testDA_abc2 and the like)", metavar="JSON"),
  make_option("--abc2_mapping", type="character", default="", help="The full mapping file, for abc2's covariates", metavar="Mapping file")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

if (is.null(opt$input)){
  print_help(opt_parser)
  stop("At least one argument must be supplied (input file).n", call.=FALSE)
}

df = opt$input
df = read_tsv(df, col_types = cols(...1 = "c"))   # the sample IDs as text: 1.1 and 1.10 are two samples
dfRows = as.data.frame(df[,1])
df = as.data.frame(df)
rownames(df) = dfRows[,1]
df[,1] = NULL
df[] = lapply(df, as.numeric)
df = t(df) %>% as.data.frame(.)

if ( as.numeric(opt$minsample)==0 && as.numeric(opt$minread)==0 && as.numeric(opt$minabund)==0){df = df}else{
  df = preDA(df, min.samples = as.numeric(opt$minsample), min.reads = as.numeric(opt$minread), min.abundance =  as.numeric(opt$minabund))
}
# Load mapping file
map = opt$mapping
map = read.csv(map,sep="\t") %>% as.data.frame(.)

category = opt$category
catNum = which(colnames(map) == category)
working_map = cbind(as.character(map[,1]), as.character(map[,catNum])) %>% as.data.frame(.)
colnames(working_map) = c("SampleID","condition")
vec = working_map$condition %>% as.factor(.)
ref = da_reference(vec, category, opt$reference_levels, opt$reference_map, if (length(here)) dirname(normalizePath(here)) else "workflow/scripts")
vec = ref$vec   # config key reference_levels (Task 11e): the reference level first

log_file = opt$log

tmp_folder = opt$tmp

mymethod = opt$thetest
check_da_method(mymethod)

if (mymethod == "lia"){
  final=DA.lia(df, predictor = vec)
 
}  else if (mymethod == "tta"){
    final=DA.tta(df, predictor = vec)
   
} else if (mymethod == "adx") {
  final=DA.adx(df, predictor = vec)
  final = da_adx_sign(final, vec)
  
} else if (mymethod == "aov") {
  final=DA.aov(df, predictor = vec)
  
} else if (mymethod == "lao") {
  final=DA.lao(df, predictor = vec)
  
}  else if (mymethod == "lao2") {
  final=DA.lao2(df, predictor = vec)
  
} else if (mymethod == "bay") {
  final=DA.bay(df, predictor = vec)
  
} else if (mymethod == "pea") {
  final=DA.pea(df, predictor = vec)
  
} else if (mymethod == "spe") {
  final=DA.spe(df, predictor = vec)
  
} else if (mymethod == "ds2x") {
  final=DA.ds2x(df, predictor = vec)
  
} else if (mymethod == "ds2") {
  final=DA.ds2(df, predictor = vec)
  
} else if (mymethod == "ere") {
  final=DA.ere(df, predictor = vec)
  
} else if (mymethod == "ere2") {
  final=DA.ere2(df, predictor = vec)
  
} else if (mymethod == "erq") {
  final=DA.erq(df, predictor = vec)
  
} else if (mymethod == "erq2") {
  final=DA.erq2(df, predictor = vec)
  
} else if (mymethod == "fri") {
  final=DA.fri(df, predictor = vec)
  
} else if (mymethod == "neb") {
  final=DA.neb(df, predictor = vec)
  
} else if (mymethod == "poi") {
  final=DA.poi(df, predictor = vec)
  
} else if (mymethod == "qpo") {
  final=DA.qpo(df, predictor = vec)
  
} else if (mymethod == "znb") {
  final=DA.znb(df, predictor = vec)
  
} else if (mymethod == "zpo") {
  final=DA.zpo(df, predictor = vec)
  
} else if (mymethod == "kru") {
  final=DA.kru(df, predictor = vec)
  
} else if (mymethod == "lim") {
  final=DA.lim(df, predictor = vec)
  
} else if (mymethod == "lli") {
  final=DA.lli(df, predictor = vec)
  
} else if (mymethod == "lli2") {
  final=DA.lli2(df, predictor = vec)
  
} else if (mymethod == "vli") {
  final=DA.vli(df, predictor = vec)
  
} else if (mymethod == "lrm") {
  final=DA.lrm(df, predictor = vec)
  
} else if (mymethod == "llm") {
  final=DA.llm(df, predictor = vec)
  
} else if (mymethod == "llm2") {
  final=DA.llm2(df, predictor = vec)
  
} else if (mymethod == "msf") {
  final=DA.msf(df, predictor = vec)
  
} else if (mymethod == "zig") {
  final=DA.zig(df, predictor = vec)
  
} else if (mymethod == "mva") {
  final=DA.mva(df, predictor = vec)

  } else if (mymethod == "lic") {
  final=DA.lic(df, predictor = vec)
  
} else if (mymethod == "per") {
  final=DA.per(df, predictor = vec)
  
} else if (mymethod == "qua") {
  final=DA.qua(df, predictor = vec)
  
} else if (mymethod == "sam") {
  da_repair_sam()
  final=DA.sam(df, predictor = vec) 
  
} else if (mymethod == "ttt") {
  final=DA.ttt(df, predictor = vec)
  
} else if (mymethod == "ttc") {
  final=DA.ttc(df, predictor = vec)
  
} else if (mymethod == "ltt") {
  final=DA.ltt(df, predictor = vec)
  
} else if (mymethod == "ltt2") {
  final=DA.ltt2(df, predictor = vec)
  
} else if (mymethod == "ttr") {
  final=DA.ttr(df, predictor = vec)
  
} else if (mymethod == "wil") {
  final=DA.wil(df, predictor = vec)
  
} else if (mymethod %in% names(falaphyl_custom_methods)) {
  if (mymethod %in% c("abc2", "abc2r")) for (f in c("model_utils.R", "ancombc2_formula.R"))   # abc2's covariates
    source(file.path(if (length(here)) dirname(normalizePath(here)) else "workflow/scripts", f))
  a = abc2_job(mymethod, opt$abc2, opt$abc2_mapping, df, vec, as.list(colnames(df)), category, sub("\\.tsv$", "", basename(opt$input)))
  final = run_custom_DA(a$df, a$vec, mymethod, covars = a$covars, options = a$options)
}

write_tsv(da_name_reference(final, ref),opt$output)

