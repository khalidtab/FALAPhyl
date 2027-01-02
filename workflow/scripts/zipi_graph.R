library("optparse")
suppressWarnings(suppressMessages(library("dplyr")))
suppressWarnings(suppressMessages(library(tidyverse)))
suppressWarnings(suppressMessages(library(ggrepel)))
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "model_utils.R")) # short_names()

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="Nodes list with Zi-Pi coordinates", metavar="Zi-Pi input"),
  make_option(c("-t", "--threshold"), type="character", default=NULL, help="Correlation thershold", metavar="Correlation threshold"),
  make_option(c("-p", "--pvalue"), type="character", default=NULL, help="P-value", metavar="P-value"),
  make_option(c("-c", "--core"), type="character", default=NULL, help="The percentage (presented as a fraction of one, eg: 80% is 0.8) by which the feature needs to be present in a group to be considered as part of the core.", metavar="Core"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Path to output svg graph", metavar="Path of Output SVG")
  );

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

if (is.null(opt$input)){
  print_help(opt_parser)
  stop("At least one argument must be supplied (input file)", call.=FALSE)
}

zipiTable = opt$input 
zipiTable = suppressMessages(read.csv(zipiTable, skip=0, header=T, sep="\t", colClasses=c(Id="character"))) # the names as they are, also 1.10 and 0012

threshold = opt$threshold 
pvalue = opt$pvalue 
core = opt$core 
core = as.numeric(core)

output = opt$output

# Labels only for the points at or beyond one of the two lines. They are the last two ranks of the names: whole lineages would cover the plot
zipiTable$Label = ifelse((zipiTable$Pi >= 0.62 | zipiTable$Zi >= 2.5) %in% TRUE, short_names(zipiTable$Id), "")

#Draw scatterplot
# Write the labels of each quadrant
annotations <- data.frame(
  xpos = c(-Inf,-Inf,Inf,Inf),
  ypos =  c(-Inf, Inf,-Inf,Inf),
  annotateText = c("Peripherals","Module hubs"
                   ,"Connectors","Network hubs"),
  hjustvar = c(0,0,1,1) ,
  vjustvar = c(0,1,0,1)) #<- adjust

set.seed(1) # the places of the labels are the same each time
zipiPlot =  ggplot(zipiTable, aes(x = Pi, y = Zi, label = Label)) +
  geom_point(color = "dark blue", alpha = 0.5) + geom_hline(yintercept = 2.5, color = "dark green", size = 1) + 
  geom_vline(xintercept = 0.62, color = "orange", size = 1) + 
  labs(x = "Among modules connectivity (Pi)", y = "Within module connectivity (Zi)") +
  geom_text(data=annotations,aes(x=xpos,y=ypos,hjust=hjustvar,vjust=vjustvar,label=annotateText)) +
  geom_label_repel(max.overlaps = 50, # in a crowded plot, some labels are left out; the table of nodes has all names
                   size = 2.8, label.padding = 0.15, force = 2, max.time = Inf, max.iter = 20000) +
  labs(title = paste0("ZiPi plot. # of nodes = ", length(zipiTable$Id),", Core = " ,(core*100),"%, Threshold = ",threshold, ", p-value < ",pvalue)) +
  theme(plot.title = element_text(hjust = 0.5))


gt = ggplot_gtable(ggplot_build(zipiPlot))
gt$layout$clip[gt$layout$name == "panel"] <- "off"

ggsave(filename=output,plot=gt)