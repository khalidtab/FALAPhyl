#!/usr/local/bin/Rscript --vanilla
# ANCOM-BC2 module (Task 12): the tables and plots of one fit, from <prefix>–fit.rds (ancombc2_fit.R).
#   --plots --waterfall=<svg> --heatmap=<svg>                  the waterfall plot and the primary analysis' heatmap
#   --component=<res_global|res_pair|res_dunn|res_trend> --table=<tsv> --heatmap=<svg>
#   --component=<zero_ind|ss_tab> --table=<tsv>
set.seed(1234)
suppressWarnings(suppressMessages(library(optparse)))
here <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
scripts <- if (length(here)) dirname(normalizePath(here)) else "workflow/scripts"
source(file.path(scripts, "ancombc2_utils.R"))
opt <- parse_args(OptionParser(option_list = list(
  make_option(c("-i", "--input"), type = "character", help = "<prefix>–fit.rds"),
  make_option("--plots", action = "store_true", default = FALSE, help = "Write the waterfall plot and the primary heatmap"),
  make_option("--component", type = "character", default = "", help = "res_global, res_pair, res_dunn, res_trend, zero_ind or ss_tab"),
  make_option("--table", type = "character", default = "", help = "Output table"),
  make_option("--heatmap", type = "character", default = "", help = "Output heatmap (SVG)"),
  make_option("--waterfall", type = "character", default = "", help = "Output waterfall plot (SVG)"),
  make_option(c("-x", "--width"), type = "double", default = 10),
  make_option(c("-y", "--height"), type = "double", default = 8))))
r <- readRDS(opt$input)
tabs <- r$tables
if (opt$plots) {
  abc2m_save_svg(abc2m_waterfall(tabs, r$settings), opt$waterfall, opt$width, opt$height)
  abc2m_save_svg(abc2m_heatmap(tabs, "res", r$prepared, r$settings), opt$heatmap, opt$width, opt$height)
} else {
  d <- tabs[[opt$component]]
  if (is.null(d)) stop("The fit has no ", opt$component, " (", abc2m_where(r$settings$name, "the setting that switches it on"), ").", call. = FALSE)
  abc2m_write_tsv(d, opt$table)
  if (nzchar(opt$heatmap)) abc2m_save_svg(abc2m_heatmap(tabs, opt$component, r$prepared, r$settings), opt$heatmap, opt$width, opt$height)
}
