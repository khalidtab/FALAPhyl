#!/usr/local/bin/Rscript --vanilla
# decontam: score each feature as a contaminant from negative controls (prevalence), DNA concentration (frequency) or
# both (combined), then write the feature table without the contaminants and the negative-control samples, and the
# mapping file without the negative controls.
set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))
suppressWarnings(suppressMessages(library(decontam)))
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
for (f in c("model_utils.R", "qc_utils.R")) source(file.path(if (length(here)) dirname(normalizePath(here)) else ".", f))

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="Feature table tsv (features x samples, data/tsv/{sample}.tsv)"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file"),
  make_option(c("-t", "--method"), type="character", default="prevalence", help="prevalence | frequency | combined [default %default]"),
  make_option(c("-n", "--negcolumn"), type="character", default="", help="Mapping column marking the negative controls (config key decontam: neg_column)"),
  make_option(c("-v", "--negvalue"), type="character", default="yes", help="Value of that column in negative controls (config key decontam: neg_value) [default %default]"),
  make_option(c("-c", "--conccolumn"), type="character", default="", help="Mapping column with the DNA concentration (config key decontam: conc_column)"),
  make_option(c("-p", "--threshold"), type="double", default=0.1, help="Probability threshold (config key decontam: threshold) [default %default]"),
  make_option(c("-s", "--scores"), type="character", default=NULL, help="Output: scores per feature (tsv)"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Output: cleaned feature table (tsv, features x samples)"),
  make_option(c("-b", "--mapout"), type="character", default=NULL, help="Output: mapping file without the negative controls")
)
opt = parse_args(OptionParser(option_list=option_list))
for (o in c("input", "mapping", "scores", "output", "mapout"))
  if (is.null(opt[[o]])) stop("-i, -m, -s, -o and -b are required.", call.=FALSE)
if (!opt$method %in% c("prevalence", "frequency", "combined"))
  stop("method must be prevalence, frequency or combined (config key decontam: method); got '", opt$method, "'.", call.=FALSE)
if (is.na(opt$threshold) || opt$threshold < 0 || opt$threshold > 1)
  stop("threshold must be a number from 0 to 1 (config key decontam: threshold).", call.=FALSE)
use_neg = opt$method %in% c("prevalence", "combined")
use_conc = opt$method %in% c("frequency", "combined")

# ---- inputs ---------------------------------------------------------------------
x = read_features(opt$input)
ids = colnames(x)
map = read_mapping_text(opt$mapping)
idx = match(ids, map[[1]])
if (anyNA(idx)) stop("Samples in the feature table but not in the mapping file: ", paste(head(ids[is.na(idx)], 10), collapse=", "), call.=FALSE)
need_column = function(col, key) {
  if (!nzchar(col)) stop("decontam method '", opt$method, "' needs the config key decontam: ", key, ".", call.=FALSE)
  if (!col %in% colnames(map)) stop("Column '", col, "' is not in the mapping file (config key decontam: ", key, ").", call.=FALSE)
}

# negative controls: rows of the mapping file whose neg column equals neg_value (optional for frequency)
has_neg = use_neg || nzchar(opt$negcolumn)
neg_ids = character()
if (has_neg) {
  need_column(opt$negcolumn, "neg_column")
  v = trimws(map[[opt$negcolumn]])
  neg_ids = map[[1]][!is.na(v) & v == opt$negvalue]
  if (!use_neg && !length(neg_ids)) {   # frequency runs without them, but the blanks would stay in the cleaned table
    found = unique(v[!is.na(v) & nzchar(v) & !grepl("^#", map[[1]])])   # not the row of QIIME 2's #q2:types
    text = paste0("No sample has ", opt$negcolumn, " = '", opt$negvalue, "' (config keys decontam: neg_column, neg_value); the column ",
                  if (length(found)) paste0("has: ", paste(c(head(found, 5), if (length(found) > 5) "..."), collapse=", ")) else "is empty", ".")
    # One value with an accent, from a file that is not in UTF-8: it can be neg_value with wrong letters (<8f> is one that Windows-1252 does not have)
    wrong = any(grepl("[^ -~]|<[0-9a-f]{2}>", found, perl=TRUE)) && !all(validUTF8(readLines(opt$mapping, warn=FALSE)))
    if (length(found) > 1 || wrong)
      stop(text, if (wrong) " The mapping file is not in UTF-8, so its letters can be wrong: save it as UTF-8 in a text editor first.",
           " Set neg_value to the value of the negative controls, or neg_column to \"\" if there are none.", call.=FALSE)
    message("WARNING: ", text, " No sample is left out as a negative control.")
  }
}
neg = ids %in% neg_ids
scored = colSums(x) > 0   # decontam drops samples without reads; drop them here so the checks below match
if (any(!scored)) message("Not scored (no reads): ", paste(ids[!scored], collapse=", "))
if (use_neg && !any(neg & scored))
  stop("No negative controls: no sample with reads in the feature table has ", opt$negcolumn, " = '", opt$negvalue,
       "' (config keys decontam: neg_column, neg_value). The ", opt$method, " method needs them.", call.=FALSE)
if (use_neg && !any(!neg & scored)) stop("Every sample is a negative control (config keys decontam: neg_column, neg_value).", call.=FALSE)
conc = NULL
if (use_conc) {
  need_column(opt$conccolumn, "conc_column")
  conc = suppressWarnings(as.numeric(map[[opt$conccolumn]][idx]))
  bad = ids[scored & (is.na(conc) | conc <= 0)]
  if (length(bad))
    stop("Column '", opt$conccolumn, "' (config key decontam: conc_column) needs a positive number for every sample; missing or not positive in: ",
         paste(head(bad, 10), collapse=", "), if (length(bad) > 10) ", ...", ".", call.=FALSE)
  conc = conc[scored]
}
message(sprintf("decontam %s, threshold %s: %d samples (%d negative controls), %d features",
                opt$method, opt$threshold, length(ids), sum(neg), nrow(x)))

# ---- score ----------------------------------------------------------------------
res = isContaminant(t(x[, scored, drop=FALSE]), conc=conc, neg=neg[scored], method=opt$method,
                    threshold=opt$threshold, normalize=TRUE, detailed=TRUE)
res = res[rownames(x), ]
present = x > 0
scores = data.frame(Feature=rownames(x), p=res$p, contaminant=res$contaminant,
                    prev_neg=if (has_neg) rowSums(present[, neg, drop=FALSE]) else NA,
                    prev_pos=rowSums(present[, !neg, drop=FALSE]), stringsAsFactors=FALSE)
scores = scores[order(scores$p, na.last=TRUE), ]
contaminants = scores$Feature[scores$contaminant]
message(length(contaminants), " contaminant(s): ", if (length(contaminants)) paste(contaminants, collapse=" | ") else "none")

# ---- cleaned table and mapping -----------------------------------------------------
# True samples with no reads left (all their reads were contaminants, or they had none) are dropped from both files:
# kept, they would enter every analysis of {sample}_decontam as empty samples.
clean = x[!rownames(x) %in% contaminants, !neg, drop=FALSE]
no_reads = colnames(clean)[colSums(clean) == 0]
if (length(no_reads) == ncol(clean))
  stop("No true sample has reads left after removing the contaminants and the negative controls, so there is no cleaned table to write.", call.=FALSE)
if (length(no_reads))
  message("Dropped from the cleaned table and mapping file, as they have no reads left (all their reads were contaminants, or they had none): ",
          paste(no_reads, collapse=", "))
clean = clean[, !colnames(clean) %in% no_reads, drop=FALSE]
empty = rowSums(clean) == 0
clean = clean[!empty, , drop=FALSE]
message(sprintf("Cleaned table: %d features x %d samples (removed %d contaminant(s), %d negative control(s), %d sample(s) and %d feature(s) left without reads)",
                nrow(clean), ncol(clean), length(contaminants), sum(neg), length(no_reads), sum(empty)))
map_rows = mapping_rows(opt$mapping)
first_field = gsub('^"|"$', "", sub("\t.*$", "", map_rows))
drop_row = first_field %in% c(neg_ids, no_reads) & seq_along(map_rows) > 1   # row 1 is the header

write.table(scores, opt$scores, sep="\t", quote=FALSE, row.names=FALSE, na="NA")
write.table(cbind(`#OTU ID`=rownames(clean), as.data.frame(clean, check.names=FALSE)), opt$output,
            sep="\t", quote=FALSE, row.names=FALSE)
writeLines(map_rows[!drop_row], opt$mapout)
message("Wrote ", opt$scores, ", ", opt$output, " and ", opt$mapout)
