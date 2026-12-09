#!/usr/local/bin/Rscript --vanilla
# FEAST source tracking (GitHub cozygene/FEAST) for one analysis and one seeded run of the source_tracking target.
#   sink: each sink against the sources that share its design id ("all" when no id_column is set)
#   loo : each source sample left out and classified against all other source samples (id ignored)
# Output: a long table with columns analysis, run, sample, source, proportion, where source is a source environment
# or Unknown; FEAST's per-source-sample proportions are summed within each environment.
# FEAST is called once per id group (once per left-out sample for loo). Its own different_sources_flag = 1 mode needs one
# sink per id and cannot share a source between sinks, so grouping is how "only the sources sharing its id" is done.
# Every call needs at least 2 source samples: with 1, FEAST's unknown_initialize_1 seeds the Unknown profile only from the
# taxa that sample lacks, so Unknown is not estimable and the sample gets nearly all of the sink. The run stops instead.
# COVERAGE is the lowest depth among the design samples; passed explicitly, so every call rarefies to the same depth.
# FEAST's Unknown share shrinks as COVERAGE falls, so the log warns when a few shallow samples hold it far down.
set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(if (length(here)) dirname(normalizePath(here)) else ".", "source_tracking_utils.R"))

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="Feature table (tsv, features x samples, from rule filter_biom)"),
  make_option(c("-g", "--design"), type="character", default=NULL, help="Design file from source_tracking_design.R"),
  make_option(c("-a", "--analysis"), type="character", default="sink", help="sink | loo [default %default]"),
  make_option(c("-n", "--run"), type="integer", default=1, help="Run number, used as the seed [default %default]"),
  make_option(c("-t", "--em_iterations"), type="integer", default=1000, help="FEAST EM iterations [default %default]"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Output: long table of proportions")
)
opt = parse_args(OptionParser(option_list=option_list))
if (is.null(opt$input) || is.null(opt$design) || is.null(opt$output)) stop("-i, -g and -o are required.", call.=FALSE)
if (!opt$analysis %in% c("sink", "loo")) stop("-a must be sink or loo.", call.=FALSE)
invisible(suppressWarnings(suppressMessages(loadNamespace("FEAST"))))  # quiets FEAST's "replacing previous import" warning

design = read_design(opt$design)
counts = read_counts(opt$input)
missing = setdiff(design$sample, rownames(counts))
if (length(missing)) stop("Design samples not in the feature table: ", first_n(missing), call.=FALSE)
counts = counts[design$sample, , drop=FALSE]
coverage = min(design$depth)
if (nzchar(warn <- feast_coverage_warning(design))) cat(warn, "\n", sep = "")
sources = design$sample[design$SourceSink == "source"]
env = setNames(design$Env, design$sample)

too_few = "FEAST needs at least 2 source samples for each sink: with 1 it cannot estimate the Unknown share and gives nearly all of the sink to that sample."

# One FEAST call: `sinks` (each its own id 1..n) against the same `srcs`; returns long rows per sink and environment
feast = function(sinks, srcs) {
  if (length(srcs) < 2) stop(too_few, " ", first_n(sinks), ": ", length(srcs), " source sample(s).", call.=FALSE)  # checked below first
  X = counts[c(sinks, srcs), , drop=FALSE]
  meta = data.frame(Env = c(rep("sink", length(sinks)), env[srcs]),
                    SourceSink = rep(c("Sink", "Source"), c(length(sinks), length(srcs))),
                    id = c(seq_along(sinks), rep(NA, length(srcs))), row.names = rownames(X))
  wd = getwd(); dir = tempfile("feast"); dir.create(dir)
  on.exit({ setwd(wd); unlink(dir, recursive = TRUE) }, add = TRUE)  # FEAST calls setwd(dir_path) and writes a file there
  out = NULL
  invisible(capture.output(out <- FEAST::FEAST(C = X, metadata = meta, different_sources_flag = 0, EM_iterations = opt$em_iterations,
                                               COVERAGE = coverage, dir_path = dir, outfile = "feast")))
  P = do.call(cbind, out[seq_len(length(srcs) + 1)])  # sinks x (source samples, Unknown): FEAST returns its matrix's columns first
  by_env = rowsum(t(P[, seq_along(srcs), drop=FALSE]), env[srcs])   # environments x sinks
  shares = rbind(by_env, Unknown = P[, length(srcs) + 1])
  data.frame(sample = rep(sinks, each = nrow(shares)), source = rep(rownames(shares), length(sinks)), proportion = as.vector(shares))
}

set.seed(opt$run)
if (opt$analysis == "sink") {
  sinks = design$sample[design$SourceSink == "sink"]
  groups = split(sinks, design[sinks, "id"])
  n_src = vapply(names(groups), function(g) sum(design[sources, "id"] %in% g), 0)
  if (any(few <- n_src < 2))   # only possible with id_column: without it every sink has all sources, at least 2 per env
    stop(too_few, " These sinks have fewer than 2 source samples sharing their id_column value (", st_key("id_column"), "): ",
         first_n(sprintf("%s (%s: %d source sample%s)", vapply(groups[few], paste, "", collapse = ", "), names(groups)[few],
                         n_src[few], ifelse(n_src[few] == 1, "", "s"))),
         ". Give each id at least 2 source samples, leave these sinks out of the source/sink column, set id_column to \"\" to",
         " compare every sink with all source samples, or turn feast off (SourceTracker2 pools each environment and has no",
         " such limit).", call.=FALSE)
  res = do.call(rbind, lapply(names(groups), function(g) feast(groups[[g]], sources[design[sources, "id"] %in% g])))
} else {
  if (length(sources) < 3)
    stop(too_few, " The leave-one-out check classifies each source sample against the other source samples, and there are",
         " only ", length(sources), " source samples in all: add more.", call.=FALSE)
  res = do.call(rbind, lapply(sources, function(s) feast(s, setdiff(sources, s))))
}
write.table(data.frame(analysis = opt$analysis, run = opt$run, res), opt$output, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("FEAST %s, run %d: %d samples, %d EM iterations, COVERAGE %.0f reads\n", opt$analysis, opt$run,
            length(unique(res$sample)), opt$em_iterations, coverage))
