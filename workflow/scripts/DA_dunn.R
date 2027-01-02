#!/usr/local/bin/Rscript --vanilla

suppressWarnings(suppressMessages(library(optparse)))
suppressWarnings(suppressMessages(library(tidyverse)))
suppressWarnings(suppressMessages(library(dunn.test)))
suppressWarnings(suppressMessages(library(magrittr)))

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="AUC/FDR/Power text", metavar="AUC/FDR/Power text"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="output folder for all pairwise files", metavar="Output folder name")
);

here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(if (length(here)) dirname(normalizePath(here)) else "workflow/scripts", "da_custom_methods.R"))   # da_left_out_lines()

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

if (is.null(opt$input)){
  print_help(opt_parser)
  stop("At least one argument must be supplied (input file).n", call.=FALSE)
}

myFile = read_tsv(opt$input, guess_max = Inf)   # the type of a column from all rows: the first reason in left_out can stand below row 1000

all_comparisons <- unique(myFile$comparison)
# The methods that DA_plot.R left out of the ranking of a comparison are not compared there; they stand below the table, with the reasons
left_out <- da_left_out_lines(myFile)
scored <- unique(myFile$comparison[!is.na(myFile$score)])
if (!is.null(left_out)) {
  myFile <- myFile[is.na(myFile$left_out), ]
  options(width = 200)   # a comparison without a method adds a column: each row stays on one line
}
results_list <- list()

for (comp in all_comparisons) {
  sub_data <- myFile %>% filter(comparison == comp)
  n_groups <- length(unique(sub_data$test_type))
  
  if (n_groups == 0) {
    results_list[[comp]] <- data.frame(Comparison = comp, Message = if (comp %in% scored) "No method has a score at every effect size" else "No method could be scored")

  } else if (n_groups < 2) {
    message(paste("Skipping:", comp, "— only one group"))
    results_list[[comp]] <- data.frame(Comparison = comp, Message = "Only one group")
    
  } else if (n_groups == 2) {
    # Wilcoxon test
    test_result <- wilcox.test(score ~ test_type, data = sub_data)
    results_list[[comp]] <- data.frame(
      Comparison = comp,
      Method = "Wilcoxon",
      p_value = test_result$p.value
    )
    
  } else {
    # Dunn test with two-sided p-values, P(|Z| >= |z|). Without altp, dunn.test() gives half of them.
    # Its method = "bh" leaves out the last step of the Benjamini-Hochberg adjustment, so some values are too large. p.adjust() does all of it.
    dt <- dunn.test(sub_data$score, sub_data$test_type, kw = FALSE, altp = TRUE)
    df <- data.frame(
      Comparison = comp,
      ComparisonGroup = dt$comparisons,
      Z = dt$Z,
      P = dt$altP,
      P.adjusted = p.adjust(dt$altP, "BH")
    )
    results_list[[comp]] <- df
  }
}

# Combine all into a single data frame
all_results <- bind_rows(results_list)

output <- capture.output(print(all_results))
writeLines(c(output, if (!is.null(left_out)) c("", left_out)), opt$output)
