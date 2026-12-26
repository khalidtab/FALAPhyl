#!/usr/local/bin/Rscript --vanilla



set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))	
suppressWarnings(suppressMessages(require(tidyverse)))	
suppressWarnings(suppressMessages(library(dplyr)))
suppressWarnings(suppressMessages(library(phyloseq)))

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="Biom file", metavar="Features input file formatted as biom"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file", metavar="Input mapping file"),
  make_option(c("-g", "--groups"), type="character", default=NULL, help="Column name in the mapping file that indicates which grouping the samples belong to", metavar="Group indication column"),
  make_option(c("-t", "--theTest"), type="character", default=NULL, help="The DA test being done", metavar="The test being done"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="output folder to save the files", metavar="Output folder")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

if (is.null(opt$input)){
  print_help(opt_parser)
  stop("At least one argument must be supplied (input file).n", call.=FALSE)
}

biomFile = opt$input 
mappingFile = opt$mapping
condition = opt$groups 
output = opt$output 

####### Functions #######
load_phylo = function(myPhyloseqObject){
  # Load and format tables
  
  myBiomTSV = myPhyloseqObject@otu_table@.Data
  
  featureNames = row.names(myBiomTSV) %>% as.matrix()
  myBiomTSV = as.data.frame(myBiomTSV)
  row.names(myBiomTSV) = featureNames
  myBiomTSV = myBiomTSV %>% t(.) %>% as.data.frame(.)
  return(myBiomTSV)
}
#########################

# Make the phyloseq merged file


biom = suppressMessages(readr::read_tsv(biomFile)) %>% as.data.frame(.)
rownames(biom) = biom[,1]
biom[,1] = NULL

# The mapping file as text: read as numbers, the sample IDs 001 and 1.10 would be 1 and 1.1. Lines without a sample ID or with
# a # before it (QIIME 2's #q2:types) and columns without a name are left out. Only the values of the group column are read as
# numbers when they are numbers.
mapping = read.delim(mappingFile, check.names = FALSE, colClasses = "character", na.strings = "NA")
mapping = mapping[grepl("^[^#]", trimws(mapping[[1]])), c(TRUE, nzchar(trimws(colnames(mapping)))[-1]), drop = FALSE]
mapping[[1]] = trimws(mapping[[1]])
colnames(mapping) = make.names(colnames(mapping), unique = TRUE)
condNum = which(colnames(mapping)==condition)
if (length(condNum) != 1) stop("Column '", condition, "' (config key group) is not in the mapping file ", mappingFile, ". Its columns are: ", paste(colnames(mapping), collapse = ", "), ".", call. = FALSE)
mapping[[condNum]] = type.convert(mapping[[condNum]], as.is = TRUE, na.strings = character())

unknown = setdiff(colnames(biom), mapping[[1]])
if (length(unknown)) stop("Samples not found in the mapping file ", mappingFile, ": ", paste(unknown, collapse = ", "), call. = FALSE)
absent = setdiff(mapping[[1]], colnames(biom))
if (length(absent)) message("NOTE: ", length(absent), " sample(s) of the mapping file ", mappingFile, " are not in the table, so no comparison has them: ", paste(absent, collapse = ", "))

# phyloseq gives other names to samples called 1, 2, 3 ..., so it gets the IDs with a prefix
rownames(mapping) = paste0("ID_", mapping[[1]])
colnames(biom) = paste0("ID_", colnames(biom))
biom = otu_table(biom, taxa_are_rows = TRUE)
mapping = sample_data(mapping)

# Now do the required calculations on each group at a time
## First, find what the groups are
condName = mapping[,condNum][[1]] %>% unique(.) %>% as.character(.) %>% combn(.,2,simplify=FALSE)

myPhylo = merge_phyloseq(biom,mapping)
myCondPop = c()

for (myCond in condName) {
subsetPhylo = subset_samples(myPhylo, myPhylo@sam_data@.Data[[condNum]]==myCond[1])
subsetPhylo2 = subset_samples(myPhylo, myPhylo@sam_data@.Data[[condNum]]==myCond[2])

subsetTable = suppressWarnings(suppressMessages(load_phylo(subsetPhylo)))
subsetTable2 = suppressWarnings(suppressMessages(load_phylo(subsetPhylo2)))

subsetMeta  = sample_data(subsetPhylo)  %>% as.matrix(.) %>% as.data.frame(.)
subsetMeta2 = sample_data(subsetPhylo2) %>% as.matrix(.) %>% as.data.frame(.)

combinedBiom = bind_rows(subsetTable, subsetTable2)
rownames(combinedBiom) = sub("^ID_", "", rownames(combinedBiom))
combinedmeta = bind_rows(subsetMeta,subsetMeta2)

write.table(combinedBiom,file=paste0(output,"/",myCond[1],"!",myCond[2],".tsv"), 
            quote = FALSE, sep = "\t",col.names = NA)

write.table(combinedmeta,file=paste0(output,"/",myCond[1],"!",myCond[2],".txt"), 
            quote = TRUE, qmethod = "double", sep = "\t", row.names = FALSE) # In double quotes, as Excel does it: a value can have a double quote, a tab or a line end in it
}
