#!/usr/local/bin/Rscript --vanilla
# Source tracking design: checks the source/sink columns of the mapping file against the feature table and writes the
# design that both engines (FEAST, SourceTracker2) and the summary read. It stops with a clear message, instead of
# letting an engine crash, on: a missing column, no sources or no sinks, a source environment with a single sample, a
# sink with no source sharing its id_column value, samples without reads, non-integer counts, a compare_by column that
# gives the sinks fewer than 2 groups (only the summary uses that column, but the summary comes after every engine run).
# Columns: #SampleID, SourceSink (source | sink), Env, id (the id_column value, or "all"), depth (reads). The file is
# also a valid SourceTracker2 mapping file.
set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
for (f in c("model_utils.R", "source_tracking_utils.R")) source(file.path(if (length(here)) dirname(normalizePath(here)) else ".", f))

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="Feature table (tsv, features x samples, from rule filter_biom)"),
  make_option(c("-m", "--mapping"), type="character", default=NULL, help="Mapping file"),
  make_option(c("-s", "--sourcesink"), type="character", default="SourceSink", help="Column marking each sample as source or sink [default %default]"),
  make_option(c("-e", "--env"), type="character", default="Env", help="Column with the environment of each source sample [default %default]"),
  make_option(c("-d", "--id"), type="character", default="", help="Optional column: each sink is compared only with the sources sharing its value"),
  make_option(c("-c", "--compare_by"), type="character", default="", help="Optional column that the summary compares the sinks by; it is only checked here"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Design file (tsv)")
)
opt = parse_args(OptionParser(option_list=option_list))
if (is.null(opt$input) || is.null(opt$mapping) || is.null(opt$output)) stop("-i, -m and -o are required.", call.=FALSE)
id_col = if (is.null(opt$id) || is.na(opt$id)) "" else opt$id
compare_by = if (is.null(opt$compare_by) || is.na(opt$compare_by)) "" else opt$compare_by

map = read_map(opt$mapping)
cols = c(sourcesink_column = opt$sourcesink, env_column = opt$env, id_column = id_col)
for (k in names(cols)[nzchar(cols)])
  if (!cols[[k]] %in% names(map)) stop("Column '", cols[[k]], "' is not in the mapping file (", st_key(k), ").", call.=FALSE)

counts = read_counts(opt$input)
if (any(abs(counts - round(counts)) > 1e-8)) stop("The feature table has non-integer values; source tracking needs read counts.", call.=FALSE)

# Samples marked source or sink (any case) that are in the feature table
role = tolower(trimws(map[[opt$sourcesink]]))
used = role %in% c("source", "sink")
absent = used & !map$SampleID %in% rownames(counts)
if (any(!used)) cat(sprintf("Left out: %d samples whose %s is neither source nor sink\n", sum(!used), opt$sourcesink))
if (any(absent)) cat(sprintf("Left out: %s (not in the feature table)\n", first_n(map$SampleID[absent])))
map = map[used & !absent, , drop=FALSE]
role = role[used & !absent]
for (r in c("source", "sink")) if (!any(role == r))
  stop("No ", r, " samples: column '", opt$sourcesink, "' (", st_key("sourcesink_column"), ") has no '", r,
       "' value among the samples of the feature table.", call.=FALSE)

# Source environments: every source needs one, and each environment at least 2 samples (leave-one-out)
src = role == "source"
env = trimws(map[[opt$env]])
if (any(src & is.na(env)))
  stop("Source samples with no value in column '", opt$env, "' (", st_key("env_column"), "): ", first_n(map$SampleID[src & is.na(env)]), call.=FALSE)
if ("Unknown" %in% env[src])
  stop("A source environment is called 'Unknown', which clashes with the Unknown share; rename it (column '", opt$env, "', ", st_key("env_column"), ").", call.=FALSE)
n_env = table(env[src])
if (any(n_env < 2))
  stop(sprintf("Source environment %s has only 1 sample (column '%s', %s); each environment needs at least 2, because the leave-one-out check classifies every source sample against the other samples of its environment.",
               paste0("'", names(n_env)[n_env < 2], "'", collapse = ", "), opt$env, st_key("env_column")), call.=FALSE)

# id_column: every sink needs at least one source with the same value
if (nzchar(id_col)) {
  id = trimws(map[[id_col]])
  orphan = which(!src & (is.na(id) | !id %in% id[src & !is.na(id)]))
  if (length(orphan))
    stop(sprintf("no sources for sink %s: no source sample shares its value in column '%s' (%s).",
                 first_n(sprintf("%s (%s = %s)", map$SampleID[orphan], id_col, ifelse(is.na(id[orphan]), "missing", id[orphan]))),
                 id_col, st_key("id_column")), call.=FALSE)
  if (any(src & is.na(id)))
    cat(sprintf("Source samples with no %s (used only in the leave-one-out check): %s\n", id_col, first_n(map$SampleID[src & is.na(id)])))
} else {
  id = rep("all", nrow(map))
}

# compare_by: at least 2 groups among the sinks, and a warning for a column of measurements
if (nzchar(compare_by)) {
  warn = compare_warning(compare_groups(map, compare_by, map$SampleID[!src]), compare_by)
  if (nzchar(warn)) cat(warn, "\n", sep = "")
}

depth = rowSums(counts)[map$SampleID]
if (any(depth == 0)) stop("Samples with no reads cannot be used for source tracking: ", first_n(map$SampleID[depth == 0]), call.=FALSE)

design = data.frame(`#SampleID` = map$SampleID, SourceSink = role, Env = env, id = id, depth = sprintf("%.0f", depth), check.names = FALSE)
write.table(design, opt$output, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
# Source samples per sink (FEAST stops below 2; SourceTracker2 pools them by environment)
n_per = range(vapply(id[!src], function(v) sum(src & id %in% v), 0))
cat(sprintf("%d sinks; %d source samples (%s); %s (%s source samples per sink)\n", sum(!src), sum(src),
            paste(sprintf("%s %d", names(n_env), n_env), collapse = ", "),
            if (nzchar(id_col)) sprintf("each sink compared with the sources sharing its %s", id_col) else "each sink compared with all sources",
            if (n_per[1] == n_per[2]) n_per[1] else paste(n_per, collapse = " to ")))
