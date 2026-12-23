# Helpers shared by qc_report.R and decontam.R (sourced, not run directly; base R only, as the two run in different envs)

# Feature table in the `biom convert --to-tsv` layout: an optional "# Constructed from biom file" line, then "#OTU ID"
# and the sample IDs. Returns a features x samples matrix. The feature names are read as text: as numbers, 0001 would be 1.
read_features <- function(f) {
  l <- readLines(f, warn = FALSE); l <- l[!grepl("^# ", l)]
  n <- length(strsplit(l[1], "\t", fixed = TRUE)[[1]])
  as.matrix(read.delim(text = l, quote = "", comment.char = "", check.names = FALSE, row.names = 1,
                       colClasses = c("character", rep(NA, n - 1))))
}

# Mapping file with every column read as text; the first column is the sample ID.
read_mapping_text <- function(f) read.delim(f, check.names = FALSE, colClasses = "character", na.strings = c("NA", ""))
