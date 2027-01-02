#install.packages("workflow/scripts/vegan_2.5-6.tar", repos = NULL, type="source", INSTALL_opts = '--no-lock')
library("optparse")
suppressMessages(library("dplyr"))
suppressMessages(library("tidyverse"))

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="path to tsv file of the biom file", metavar="Input biom in tsv format"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="path to output filtered file", metavar="path to output filtered file"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="The mapping file to filter against", metavar="Mapping file")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

if (is.null(opt$input)){
  print_help(opt_parser)
  stop("At least one argument must be supplied (input file)", call.=FALSE)
}

tsv = opt$input
mapping_file = opt$mapping 
output = opt$output


myTSV = read_tsv(tsv, skip = 1) %>% as.data.frame(.)

# A name that begins with a " and does not end with one: read_tsv() takes what follows, also the next lines, as a part of the name
features = sum(nzchar(readLines(tsv, warn = FALSE))) - 2 # The file has two lines above the features, then one line for each
broken = grep("[\t\n]", myTSV[,1], useBytes = TRUE)
if (nrow(myTSV) < features || (length(broken) && all(is.na(myTSV[broken[1],-1]))))
  stop("Only ", nrow(myTSV) - length(broken), " of the ", features, " features in ", tsv, " could be read. ",
       if (length(broken)) paste0("The name of this feature begins with a double quote but does not end with one: \"", sub("[\t\n].*", "", myTSV[broken[1],1], useBytes = TRUE), ". Correct it in the biom file.")
       else "Look for a double quote in the names of the samples and features, and take it out in the biom file.", call. = FALSE)

if (anyNA(myTSV[,1])) stop("A feature of the table has no name, or is called NA. Give it a name in the biom file, such as Unassigned.", call. = FALSE)

row.names(myTSV) = myTSV[,1]
myTSV[,1] = NULL

if (any(readBin(mapping_file, "raw", file.size(mapping_file)) == 0)) stop("The mapping file ", opt$mapping, " is not in UTF-8 (Excel's \"Unicode Text\" is UTF-16). Save the file as UTF-8 in a text editor.", call. = FALSE)
mapping_file = read_tsv(mapping_file, col_types = cols(.default = "c")) # As text: read as numbers, the sample IDs 1.1 and 1.10 would be the same
sampleIDs = mapping_file[,1] %>% unlist(.) %>% as.character(.)

# Every target reads the table that this script writes, so these checks of the samples are for all of them
five = function(x) paste0(paste(head(x, 5), collapse = ", "), if (length(x) > 5) paste(" and", length(x) - 5, "more")) # The messages name five samples and say how many more there are
asWritten = read_tsv(opt$mapping, col_types = cols(.default = "c"), trim_ws = FALSE)[[1]] # read_tsv() takes the spaces around a value away, which most scripts do not
spaced = unique(asWritten[which(asWritten != sampleIDs & sampleIDs %in% colnames(myTSV))])
if (length(spaced)) stop("Sample IDs with a space before or after them in the mapping file: ", five(paste0("\"", spaced, "\"")), ". Delete these spaces.", call. = FALSE)
quoted = grep("\"", intersect(colnames(myTSV), sampleIDs), fixed = TRUE, value = TRUE) # write_tsv() writes such an ID in another form than the biom file has it, and most scripts would not find it in the mapping file
if (length(quoted)) stop("Sample IDs with a double quote: ", five(quoted), ". Take the double quotes out in the biom file and in the mapping file.", call. = FALSE)
absent = setdiff(colnames(myTSV), sampleIDs)
accents = if (all(validUTF8(sampleIDs))) character() else grep("[^ -~]", absent, perl = TRUE, value = TRUE) # Excel can save a text file whose accents are other bytes than those of the biom file (Windows-1252, Mac OS Roman)
if (length(accents)) stop("Sample IDs in the mapping file with letters that are not in UTF-8: ", five(accents), ". Save the file as UTF-8 in a text editor.", call. = FALSE)
several = intersect(colnames(myTSV), sampleIDs[duplicated(sampleIDs)])
if (length(several)) stop("Samples with more than one row in the mapping file: ", five(several), ". Keep one row for each sample.", call. = FALSE)
if (length(absent)) message("NOTE: ", length(absent), " sample(s) of the table are not in the mapping file ", opt$mapping, ", so they are left out: ", paste(head(absent, 10), collapse = ", "), if (length(absent) > 10) ", ...")

myTSV = myTSV %>% .[,which(colnames(.) %in% sampleIDs)] %>% filter(rowSums(.) != 0)  # Keep samples that are in the mapping file, then keep features which the sum of the rows is not zero
empty = colnames(myTSV)[colSums(myTSV) == 0]
if (length(empty)) message("NOTE: ", length(empty), " sample(s) have no reads: ", paste(empty, collapse = ", "), ". `breakdown` and `diff` stop on such samples. To run these two targets, delete the rows of these samples in the mapping file.")
myTSV = cbind(rownames(myTSV),myTSV) # Put the rows names back as a column
colnames(myTSV)[1] = "#OTU ID" 



write_tsv(myTSV,output)

