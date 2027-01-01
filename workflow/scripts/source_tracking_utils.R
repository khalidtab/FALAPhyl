# Helpers shared by the source_tracking_*.R scripts (sourced, not run directly)

st_key <- function(key) paste0("config key source_tracking: ", key)

# Feature table written by rule filter_biom (or `biom convert --to-tsv`): optional "# " comment lines, then
# "#OTU ID" and the sample IDs, one row per feature. The feature names are read as text: as numbers, 1.1 and 1.10 would be
# the same. Returns a samples x features matrix.
read_counts <- function(file) {
  l <- readLines(file, warn = FALSE)
  l <- l[!grepl("^# ", l)]
  n <- length(strsplit(l[1], "\t", fixed = TRUE)[[1]])
  t(as.matrix(read.delim(text = l, quote = "", comment.char = "", check.names = FALSE, row.names = 1,
                         colClasses = c("character", rep(NA, n - 1)))))
}

# Mapping file with every column read as text, so that sample IDs such as 001 stay intact. Values other than the sample
# IDs are trimmed, and "", "NA" and cells holding only spaces are missing (NA): the design never gets an empty field. A value in
# two lines, as Excel writes it, gets a space there: the tables made from it have one line for each row.
# Rows below the header whose first cell begins with # (QIIME 2's #q2:types) and columns without a name are not read.
read_map <- function(file) {
  m <- mapping_utf8(read.delim(file, check.names = FALSE, colClasses = "character", na.strings = c("NA", "")), file)   # model_utils.R
  names(m)[1] <- "SampleID"
  m <- m[!startsWith(m$SampleID, "#") %in% TRUE, c(TRUE, nzchar(trimws(names(m)))[-1]), drop = FALSE]
  m[-1] <- lapply(m[-1], function(x) { x <- gsub("[\t\r\n]+", " ", trimws(x)); x[x %in% c("", "NA")] <- NA; x })
  m
}

# Design written by source_tracking_design.R: sample, SourceSink (source | sink), Env, id, depth
read_design <- function(file) {
  d <- read.delim(file, quote = "", check.names = FALSE, colClasses = "character", na.strings = "NA")
  names(d)[1] <- "sample"
  d$depth <- as.numeric(d$depth)
  rownames(d) <- d$sample
  d
}

# Up to `n` items, then "and k more"
first_n <- function(x, n = 10) {
  if (length(x) > n) paste0(paste(x[seq_len(n)], collapse = ", "), " and ", length(x) - n, " more") else paste(x, collapse = ", ")
}

# The group of each sink in the column compare_by (NA: no value). Stops when the column is not in the mapping file, or when
# it gives the sinks fewer than 2 groups.
compare_groups <- function(map, column, sinks) {
  if (!column %in% names(map)) stop("Column '", column, "' is not in the mapping file (", st_key("compare_by"), ").", call. = FALSE)
  group <- map[[column]][match(sinks, map$SampleID)]
  if (length(unique(group[!is.na(group)])) < 2) stop("Column '", column, "' (", st_key("compare_by"), ") has fewer than 2 groups among the sinks.", call. = FALSE)
  group
}

# A column of measurements, such as age, makes a group of nearly every sink. Returns a warning when the column has more than
# 10 different numbers, or fewer than 2 sinks per group on average, else "".
compare_warning <- function(group, column) {
  group <- group[!is.na(group)]; n <- length(unique(group))
  measured <- n > 10 && !anyNA(suppressWarnings(as.numeric(group)))
  if (!measured && length(group) >= 2 * n) return("")
  sprintf(paste("WARNING: Column '%s' (%s) has %d different values among %d sinks, and each value counts as a group of its own.",
                "The tests need a few groups with several sinks in each. For a measurement such as age, add a column with classes",
                "to the mapping file (for example below 50, and 50 or more) and name that column."),
          column, st_key("compare_by"), n, length(group))
}

# FEAST rarefies every sample to COVERAGE, the lowest depth among the design samples, and its Unknown share shrinks as
# COVERAGE falls: it seeds the Unknown profile from count thresholds (half the lowest count of the taxa that most
# sources share) that rarefaction lowers. On the test data, one sink cut to 986 reads took the mean Unknown share over
# all sinks from 0.24 to 0.04. Returns a warning naming the samples below a quarter of the median depth, or "".
feast_coverage_warning <- function(design) {
  depth <- setNames(design$depth, design$sample)
  cut <- median(depth) / 4
  if (min(depth) >= cut) return("")
  low <- sort(depth[depth < cut])
  sprintf(paste("WARNING: COVERAGE, the depth FEAST rarefies every sample to, is %.0f reads, below a quarter of the median",
                "depth (%.0f reads), because of %s. FEAST's Unknown share shrinks as COVERAGE falls, so these samples lower the",
                "Unknown share of every sink. Without them COVERAGE would be %.0f reads: consider leaving them out of the",
                "source/sink column (%s)."),
          min(depth), median(depth), first_n(sprintf("%s (%.0f reads)", names(low), low)), min(depth[depth >= cut]),
          st_key("sourcesink_column"))
}
