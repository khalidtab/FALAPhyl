# Helpers shared by qc_report.R and decontam.R (sourced, not run directly; base R only, as the two run in different envs)

# Feature table in the `biom convert --to-tsv` layout: an optional "# Constructed from biom file" line, then "#OTU ID"
# and the sample IDs. Returns a features x samples matrix.
read_features <- function(f) {
  l <- readLines(f, warn = FALSE)
  as.matrix(read.delim(text = l[!grepl("^# ", l)], quote = "", comment.char = "", check.names = FALSE, row.names = 1))
}

# Mapping file with every column read as text; the first column is the sample ID.
read_mapping_text <- function(f) read.delim(f, check.names = FALSE, colClasses = "character", na.strings = c("NA", ""))
