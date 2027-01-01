#!/usr/local/bin/Rscript --vanilla

suppressWarnings(suppressMessages(library(optparse)))
suppressWarnings(suppressMessages(library(tidyverse)))
suppressWarnings(suppressMessages(library(dunn.test)))
suppressWarnings(suppressMessages(library(magrittr)))
options(width = 1000) # print() cuts its lines at 80 characters otherwise, and with them the long names of groups

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="Distance matrix", metavar="Dissimilarity matrix that is going to be deconstructed to pairwise dissimilarity"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file", metavar="Input mapping file"),
  make_option(c("-c", "--category"), type="character", default=NULL, help="Category", metavar="Column in the mapping file that is the category to be compared"),
  make_option(c("-s", "--subjectID"), type="character", default=NULL, help="Subject ID", metavar="column in mapping file that has the subject ID"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="output folder for all pairwise files", metavar="Output folder name")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

if (is.null(opt$input)){
  print_help(opt_parser)
  stop("At least one argument must be supplied (input file).n", call.=FALSE)
}

# Functions
load_and_fix_Dis = function(myInput){
  
  myDis = read.csv(myInput,comment="",sep = "\t",row.names = 1,colClasses=c(X="character")) %>% as.data.frame(.)
  colnames(myDis) = row.names(myDis) # read.csv() changes the names of samples such as S-01 or 1A
  myDis[lower.tri(myDis)] = NA
  myDis[,1] = row.names(myDis)
  colnames(myDis)[1] = "X"
  myDis = suppressMessages(reshape2::melt(myDis,na.rm = TRUE))
  colnames(myDis) = c("SampleID","SampleID2","value")
  myDis = myDis[!(myDis$SampleID == myDis$SampleID2),] # Delete distances from self
  myDis = left_join(myDis,mymap,by="SampleID") # Join by the first sample only
  colnames(myDis) = c("SampleID1","SampleID","value1","subjectID1","condition1")
  myDis = left_join(myDis,mymap,by="SampleID")
  colnames(myDis) = c("SampleID1","SampleID","value1","subjectID1","condition1","subjectID2","condition2")
  myDis = myDis[(myDis$subjectID1 == myDis$subjectID2),] # Delete distances from samples not from the same subject
  
  TorF = myDis$condition1 > myDis$condition2 # Make sure that category 1 and 2 are always in the right order so that we don't, for example, have an issue where the same 2 categories just switched placed in the two columns
  myDis = cbind(myDis,TorF)
  myDisTRUE = subset(myDis,TorF == "TRUE")
  colnames(myDisTRUE) = c("SampleID1","SampleID2","value1","subjectID1","condition1","subjectID2","condition2","TorF")
  myDisTRUE = myDisTRUE %$% data_frame(subjectID1,condition1,condition2,value1)
  colnames(myDisTRUE) = c("subjectID","condition1","condition2","value")
  
  myDisFALSE = subset(myDis,TorF == "FALSE")
  myDisFALSE = myDisFALSE %$% data_frame(subjectID1,condition2,condition1,value1)
  colnames(myDisFALSE) = c("subjectID","condition1","condition2","value")
  
  myDis = rbind(myDisFALSE,myDisTRUE)
  
  myDis = cbind(myDis,paste0(myDis$condition1,rep("+",nrow(myDis)),myDis$condition2)) # rep(): there may be no distance at all
  colnames(myDis) = c("subjectID","condition1","condition2","value","comparison")
  myDis = myDis %$% data.frame(subjectID,comparison,value)
  
  
  
  return(myDis)
}
GiveMeDunn = function(myDis){
  mycolumns = colnames(myDis)

  # Two-sided p-values, P(|Z| >= |z|). Without altp, dunn.test() gives half of them.
  # Its method="bh" leaves out the last step of the Benjamini-Hochberg adjustment, so some values are too large. p.adjust() does all of it.
  myDunn = dunn.test(myDis$value %>% as.numeric(.),
                     myDis$comparison,
                     kw=FALSE,table=FALSE,list=FALSE,altp=TRUE) %$% data.frame(comparisons,Z,P=altP,P.adjusted=p.adjust(altP,"BH"))
  myDunn[c('Category 1', 'Category 2')] = str_split_fixed(myDunn$comparison, ' - ', 2)
  DistanceInCategory1BiggerThanCategory2 = (myDunn$Z > 0)
  myDunn = cbind(myDunn,DistanceInCategory1BiggerThanCategory2) 
  myDunn = myDunn %$% data.frame(`Category 1`,`Category 2`,Z,P,P.adjusted,DistanceInCategory1BiggerThanCategory2)
  return(myDunn)
}

# Load and format mapping file
mymap = suppressMessages(read.csv(opt$mapping, skip=0, header=T, sep="\t"))
colnames(mymap)[1] = "SampleID"
as_written = read.csv(opt$mapping, header=T, sep="\t", colClasses="character", check.names=FALSE) # Sample IDs and subjects are text: as numbers, 1.1 and 1.10 are the same
mymap[,1] = as_written[,1]
catNum = which(colnames(mymap) == opt$category)
catSubject = which(colnames(as_written) == opt$subjectID) # The name as the file has it: read.csv() changes spaces and signs, so that two names can become one
if (length(catSubject) == 0) catSubject = which(colnames(mymap) == opt$subjectID) # As R changes it, which earlier versions needed
if (!nzchar(opt$subjectID) || length(catSubject) != 1) stop(if (nzchar(opt$subjectID)) paste0("Column '", opt$subjectID, "' (config key subjectID) is not in the mapping file ", opt$mapping, ", or is there more than once. Its columns are: ", paste(colnames(as_written), collapse = ", "), ".") else
  "paired_beta needs the subject column: set subjectID in the config to the mapping-file column that names the subject (for example the patient).", call. = FALSE)
mymap = cbind(mymap[,1],trimws(as_written[,catSubject]),mymap[,catNum]) %>% as.data.frame(.)
colnames(mymap) = c("SampleID","subjectID","condition")
mymap$subjectID[!nzchar(trimws(mymap$subjectID))] = NA # An empty cell is not the name of a subject
noSubject = mymap$SampleID[is.na(mymap$subjectID) & !startsWith(mymap$SampleID,"#")]
if (length(noSubject) > 0) print(paste("Samples without a subject are left out:",paste(noSubject,collapse=", ")))

myDis = load_and_fix_Dis(opt$input) # Load dissimilarity matrix, "melt" it, and make sure that category 1 and category 2 do not switch places, and deletes distances from the same person, and any subjects that we don't have complete set of their sites

myStats = myDis %>% group_by(comparison)%>% summarise(Median=median(as.numeric(value)), Max=max(as.numeric(value)), Min=min(as.numeric(value)), IQR=IQR(as.numeric(value)))

# Friedman's test needs one value for each subject and comparison. A subject with several samples in a group has several distances in a comparison: take their median
severalDistances = any(duplicated(myDis[,c("subjectID","comparison")]))
myDis2 = pivot_wider(myDis,id_cols = "subjectID", names_from = "comparison", values_from = "value", values_fn = median)
subjects = dim(myDis2)[1]

# At this point, you're done with processing the data. But, sometimes, when you don't have full datasets of the patients, you need to filter them out
myDis2 = na.omit(myDis2) %>% as.data.frame(.)
print(paste("The original number of subjects is",subjects,"and those that were retained after removal of subjects without complete sets is",dim(myDis2)[1]))
rownames(myDis2) = myDis2[,1]
myDis2[,1] = NULL

# With one comparison, or fewer than two subjects that have all comparisons, there is nothing to test. The file then says why, and gives the medians when there are distances. With three or more comparisons, the table of Dunn's test follows: it uses all distances
comparisons = unique(myDis$comparison)
whyNoTest = if (nrow(myDis) == 0) "No subject has 2 samples, so there are no distances within a subject." else
  if (length(comparisons) == 1) paste0("Only 1 comparison is available (", comparisons, ").") else
  if (nrow(myDis2) < 2) paste(if (nrow(myDis2) == 0) "No subject has" else "Only 1 subject has", "a distance in each of the", length(comparisons), "comparisons.")
if (!is.null(whyNoTest)){
  sink(opt$output)
  print(paste0(whyNoTest, " Friedman's nonparametric test cannot be done: it needs 2 or more comparisons, and 2 or more subjects that have all of them.",
               if (length(comparisons) > 2) " As such, Dunn's test below may not be correct."))
  if (nrow(myDis) > 0) print(myStats, n = Inf)
  sink()
  if (length(comparisons) > 2) suppressWarnings(write.table(GiveMeDunn(myDis),file = opt$output,append=TRUE,quote=FALSE,sep="\t",row.names = FALSE))
  quit(save = "no")
}

myFriedman =  stats::friedman.test(as.matrix(myDis2))

sink(opt$output) # This starts the file. The lines below are added to it
if (severalDistances) print(paste0("Some subjects have several samples in a group, so Friedman's test below uses the median of a subject's distances in each comparison. It uses only the subjects with a distance in each of the ",
                                   length(comparisons), " comparisons: ", dim(myDis2)[1], " of the ", subjects, " subjects with 2 or more samples."))
sink()

if (isTRUE(myFriedman$p.value < 0.05)){ # There is no p-value when the distances of each subject are all equal
if (length(unique(myDis$comparison)) == 2){

sink(opt$output, append=TRUE)
print("Only 2 categories are available. No Dunn's comparison can be done. Below is the Friedman's nonparametric test results.")  
print(myFriedman)
print(myStats, n = Inf)
sink()
}else{

sink(opt$output, append=TRUE)
print(myFriedman)
print(myStats, n = Inf)
sink()

myDunn = GiveMeDunn(myDis)
myTable = left_join(myDunn,myStats, by=c("Category.1"="comparison"))
myTable = left_join(myTable,myStats, by=c("Category.2"="comparison"))
colnames(myTable) = c("Category.1","Category.2","Z","P","P.adjusted","DistanceInCategory1BiggerThanCategory2","Median.Category1","Max.Category1","Min.Category1","IQR.Category1","Median.Category2","Max.Category2","Min.Category2","IQR.Category2")
suppressWarnings(write.table(myTable,file = opt$output,append=TRUE,quote=FALSE,sep="\t",row.names = FALSE)) # Do Dunn test and format it as a table


}} else {
  if (length(unique(myDis$comparison)) == 2){
    sink(opt$output, append=TRUE)
    print("Only 2 categories are available. No Dunn's comparison can be done. Below is the Friedman's nonparametric test results")  
    print(myFriedman)
    sink()
  }else{ sink(opt$output, append=TRUE)
  print("Friedman's nonparametric Test p-value is larger than 0.05, as such, Dunn test below may not correct.")
  print(myFriedman)
  sink()
  suppressWarnings(write.table(GiveMeDunn(myDis),file = opt$output,append=TRUE,quote=FALSE,sep="\t",row.names = FALSE)) # Do Dunn test and format it as a table
}}
