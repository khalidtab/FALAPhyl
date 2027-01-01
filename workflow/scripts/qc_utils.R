# Helpers shared by qc_report.R, decontam.R and batch_effects.R (sourced after model_utils.R, not run directly; base R only, as they run in different envs)

# Feature table in the `biom convert --to-tsv` layout: an optional "# Constructed from biom file" line, then "#OTU ID"
# and the sample IDs. Returns a features x samples matrix. The feature names are read as text: as numbers, 0001 would be 1.
read_features <- function(f) {
  l <- readLines(f, warn = FALSE); l <- l[!grepl("^# ", l)]
  n <- length(strsplit(l[1], "\t", fixed = TRUE)[[1]])
  as.matrix(read.delim(text = l, quote = "", comment.char = "", check.names = FALSE, row.names = 1,
                       colClasses = c("character", rep(NA, n - 1))))
}

# Mapping file with every column read as text; the first column is the sample ID.
read_mapping_text <- function(f) mapping_utf8(read.delim(f, check.names = FALSE, colClasses = "character", na.strings = c("NA", "")), f)

# The rows of a mapping file as text in UTF-8, to copy some of them. A row can be more than one line, as a cell in double quotes can
# have line ends in it (Alt+Enter in Excel): it goes on while a double quote is open, as for read.delim().
mapping_rows <- function(f) {
  l <- readLines(f, warn = FALSE)
  open <- cumsum(nchar(gsub('[^"]', "", l, useBytes = TRUE))) %% 2 == 1   # after this line
  l <- unname(vapply(split(l, cumsum(c(TRUE, !open[-length(l)]))), paste, "", collapse = "\n"))
  for (i in which(!validUTF8(l))) {   # cell by cell, as mapping_utf8() does it: the other cells of a row can be in UTF-8
    cells <- strsplit(paste0(l[i], "\tend"), "\t", fixed = TRUE, useBytes = TRUE)[[1]]; Encoding(cells) <- "unknown"   # "end" keeps the empty cells before it
    l[i] <- paste(utf8_text(cells[-length(cells)]), collapse = "\t")
  }
  l
}
