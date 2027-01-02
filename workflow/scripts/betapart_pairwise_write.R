#!/usr/local/bin/Rscript --vanilla

set.seed(1234)

suppressWarnings(suppressMessages(library(dplyr)))
suppressWarnings(suppressMessages(require(tidyverse)))
suppressWarnings(suppressMessages(library(optparse)))


here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(if (length(here)) dirname(normalizePath(here)) else "workflow/scripts", "group_colors.R"))   # check_groups()

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="Distance matrix", metavar="Bray-Curtis or Jaccard Distance matrix that is going to be deconstructed to pairwise distances"),
  make_option(c("-d", "--distance"), type="character", default=NULL, help="Type of distance matrix. Either the string 'bray' or 'jaccard'.", metavar="Distance matrix"),
  make_option(c("-r", "--repl"), type="character", default=NULL, help="Bray Curtis (replacement) Distance matrix", metavar="Repl Bray-Curtis or Jaccard Distance matrix that is going to be deconstructed to pairwise distances"),
  make_option(c("-n", "--norepl"), type="character", default=NULL, help="Bray Curtis (no replacement) Distance matrix", metavar="Repl Bray-Curtis Distance or Jaccard matrix that is going to be deconstructed to pairwise distances"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file", metavar="Input mapping file"),
  make_option(c("-c", "--category"), type="character", default=NULL, help="Category", metavar="Column in the mapping file that is the category to be compared"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="output folder for all pairwise files", metavar="Output folder name")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

if (is.null(opt$input)){
  print_help(opt_parser)
  stop("At least one argument must be supplied (input file).n", call.=FALSE)
}

# Load variables
cond = opt$category
dist_type = opt$distance

# Load distance (the first column holds the sample IDs, which are text: as numbers, 1.1 and 1.10 are the same)
dist = opt$input 
dist = suppressWarnings(suppressMessages(read_tsv(dist,progress = FALSE,col_types = cols(`...1` = "c")))) %>% as.matrix(.)
rownames(dist) = dist[,1]

dist[upper.tri(dist)] = NA
dist = reshape2::melt(dist, na.rm = TRUE, as.is = TRUE)
colnames(dist) = c("v1","v2",dist_type)

# Load Replacement
repl = opt$repl 
repl = suppressWarnings(suppressMessages(read_tsv(repl,progress = FALSE,col_types = cols(`...1` = "c")))) %>% as.matrix(.)
rownames(repl) = repl[,1]

repl[upper.tri(repl)] = NA
repl = reshape2::melt(repl, na.rm = TRUE, as.is = TRUE)
colnames(repl) = c("v1","v2","repl")

# Load No Replacement
noRepl = opt$norepl 
noRepl = suppressWarnings(suppressMessages(read_tsv(noRepl,progress = FALSE,col_types = cols(`...1` = "c")))) %>% as.matrix(.)
rownames(noRepl) = noRepl[,1]

noRepl[upper.tri(noRepl)] = NA
noRepl = reshape2::melt(noRepl, na.rm = TRUE, as.is = TRUE)
colnames(noRepl) = c("v1","v2","noRepl")

# Load mapping file
map = opt$mapping 
map = suppressMessages(read_tsv(map))
map[[1]] = suppressMessages(read_tsv(opt$mapping, col_types = cols(.default = "c")))[[1]]
map = map[!grepl("^#", map[[1]]),] # Without QIIME 2's row of column types
inTable = map[[1]] %in% dist$v1 # The lower triangle has each sample of the table in v1
check_groups(map[[cond]][inTable], map[[1]][inTable], cond)

output = opt$output 


# Create pairwise table with all distances
distance = merge(dist,repl, all = TRUE) %>% merge(.,noRepl, all = TRUE)

sampleIDs = map[,1]
myConds = which(colnames(map) == cond) %>% map[,.] %>% as.matrix(.)
myUniqueConds = myConds[myConds %in% myConds[inTable]] %>% unique(.) # A group without samples in the table would stop the loop below

reducedMap = cbind(sampleIDs,myConds)
colnames(reducedMap) = cbind("v1","cond1")

distance = merge(distance, reducedMap, by.x=c("v1"), by.y=c("v1")) %>% merge(., reducedMap, by.x=c("v2"), by.y=c("v1"))
colnames(distance) = c("v2","v1",dist_type,"repl","noRepl","cond1","cond2")

myCombos = combn(myUniqueConds,2) %>% t(.) # Get all 2 way combinations of your variables
uniqueCond1 = myCombos[,1] %>% unique(.) # Get the first column, then iterate over myCombos

for (myCond1 in uniqueCond1) {
  
  table1 = subset(distance,cond1 == myCond1)
  table1 = data.frame(table1$v1,table1$v2,table1[,3],table1$repl,table1$noRepl,table1$cond1,table1$cond2) # Rearrange the columns
  colnames(table1) = c("v1","v2",dist_type,"repl","noRepl","cond1","cond2") # Fix the names of the columns
  
  table2 = subset(distance,cond2 == myCond1)
  colnames(table2) = c("v1","v2",dist_type,"repl","noRepl","cond2","cond1") # This makes table2 to have the same format as table1
  table2 = data.frame(table2$v1,table2$v2,table2[,3],table2$repl,table2$noRepl,table2$cond1,table2$cond2) # Rearrange the columns
  colnames(table2) = c("v1","v2",dist_type,"repl","noRepl","cond1","cond2") # Fix the names
  
  myTable = rbind(table1,table2)
  i = c(3,4,5)
  myTable[,i] = apply(myTable[,i],2, function(x) as.numeric(as.character(x)))
  rm(table1,table2)
  
  cond2s = subset(as.data.frame(myCombos),V1 == myCond1) %>% .[,2]
  
  for (myCond2 in cond2s) {
  v1v2_tables = subset(myTable,cond2 == as.character(myCond2))
  pvalue = wilcox.test(v1v2_tables$repl,v1v2_tables$noRepl, paired = TRUE) %>% .$p.value
  
  
  pd = data.frame(replacement = v1v2_tables$repl, noreplacement = v1v2_tables$noRepl)
  
  if (dist_type == "bray"){
  colnames(pd) = c("balanced variation in abundance","abundance gradients")
  } else {
    colnames(pd) = c("Turn-over","Nestedness")
  }
  
  write.table(pd,file=paste0(output,"/",myCond1,"–",myCond2,".tsv"),quote=FALSE,sep="\t",col.names = TRUE,row.names = FALSE)
  
  }
    }





